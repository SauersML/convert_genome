use crate::changed_sites::{ChangedSites, REFCHANGED_KEY};
use crate::cli::Sex;
use crate::reference::{ParBoundaries, RCRS_LENGTH, UCSC_HG19_CHRM_LENGTH, canonical_key};
use std::{fs, io, path::PathBuf};

use anyhow::{Context, Result, anyhow, bail};
use clap::ValueEnum;
use noodles::bcf;
use noodles::vcf::{
    self,
    header::{
        FileFormat,
        record::{
            key,
            value::{
                Collection, Map,
                map::{
                    AlternativeAllele, Contig, Filter, Format, Info as InfoMap,
                    info::{Number, Type},
                },
            },
        },
    },
    variant::{
        io::Write as VariantRecordWrite,
        record::samples::keys::key as format_key,
        record::samples::series::value::genotype::Phasing,
        record_buf::{
            RecordBuf, Samples,
            samples::sample::{Value, value::Array},
        },
    },
};
use rayon::prelude::*;

use thiserror::Error;
use time::{OffsetDateTime, macros::format_description};

use crate::{
    ConversionSummary,
    dtc::{self, Allele as DtcAllele, ReadError},
    external_sort::{RecordExternalSorter, RecordOrder, SortFormat},
    inference::{BuildDetectionResult, SexInference, UnclearBuild},
    input::{VariantFile, VariantFileSource, VariantSource},
    liftover::{ChainMap, ChainRegistry, LiftoverAdapter},
    plink::PlinkWriter,
    reference::{ReferenceError, ReferenceGenome},
    report::BuildDetection,
    source_ref::{InferredStrand, StrandInferenceError, canonical_build, load_source_reference},
    vcf_utils::remap_sample_genotypes,
};
use std::sync::Arc;

/// Supported output formats for the converter.
#[derive(Debug, Clone, Copy, Eq, PartialEq, ValueEnum)]
pub enum OutputFormat {
    /// Variant Call Format text output.
    Vcf,
    /// Binary Call Format output.
    Bcf,
    /// PLINK 1.9 binary output (.bed, .bim, .fam).
    Plink,
}

/// Default minimum number of emitted variant records below which a conversion
/// is treated as a failure rather than a silent near-empty result. A genuine
/// genotyping array or genome yields tens of thousands to millions of variant
/// sites; a handful (or zero) almost always means the input was empty, the
/// wrong file, or unparseable. Overridable via `--min-emitted-variants`.
pub const DEFAULT_MIN_EMITTED_VARIANTS: usize = 1000;

/// Default minimum build-detection confidence (0..=1, winning match rate over
/// the sum of both builds) required to trust an auto-detected genome build.
/// Below this the coordinates match neither build decisively and silently
/// assuming GRCh38 would risk scoring a genome against the wrong coordinates.
/// Overridable via `--min-build-confidence`; bypass detection entirely with
/// `--input-build`.
pub const DEFAULT_MIN_BUILD_CONFIDENCE: f64 = 0.55;

/// Default maximum fraction of input lines that may fail to parse before the
/// conversion is treated as a failure. Above this the input is almost
/// certainly the wrong format (e.g. binary data or a non-genome CSV read as
/// DTC). Overridable via `--max-parse-error-ratio`.
pub const DEFAULT_MAX_PARSE_ERROR_RATIO: f64 = 0.5;

/// Configuration required to drive a conversion.
#[derive(Debug, Clone)]
pub struct ConversionConfig {
    pub input: PathBuf,
    pub input_format: crate::input::InputFormat,
    pub input_origin: String,
    pub reference_fasta: Option<PathBuf>,
    pub reference_origin: Option<String>,
    pub reference_fai: Option<PathBuf>,
    pub reference_fai_origin: Option<String>,
    pub output: PathBuf,
    pub output_dir: Option<PathBuf>,
    pub output_format: OutputFormat,
    pub sample_id: String,
    pub assembly: String,
    pub include_reference_sites: bool,
    /// Write the genotypes of records that failed a filter as missing instead of using them.
    pub set_failed_calls_missing: bool,
    /// Take an array's alleles as they are written, without settling one strand for the file.
    pub alleles_as_written: bool,
    pub sex: Option<Sex>,
    pub par_boundaries: Option<ParBoundaries>,
    pub standardize: bool,
    pub panel: Option<PathBuf>,
    /// Build of the input (e.g. "GRCh37", "GRCh38"), used as given. `None` detects it.
    pub input_build: Option<String>,
    /// Clinical-safety floor: if the conversion emits fewer than this many
    /// variant records, [`convert_dtc_file`] returns an `Err` instead of a
    /// silent near-empty result. See the `DEFAULT_MIN_EMITTED_VARIANTS` const.
    pub min_emitted_variants: usize,
    /// Clinical-safety floor: minimum auto-detected build confidence (0..=1)
    /// required to proceed without an explicit `--input-build`. See the
    /// default const of the same name for the rationale.
    pub min_build_confidence: f64,
    /// Clinical-safety ceiling: maximum fraction of input lines that may fail
    /// to parse before the conversion is rejected. See the default const of
    /// the same name for the rationale.
    pub max_parse_error_ratio: f64,
}

/// Errors raised while converting an individual record.
#[derive(Debug, Error)]
pub enum RecordConversionError {
    #[error("unknown contig {chromosome}")]
    UnknownContig { chromosome: String },
    #[error("missing genotype call at {chromosome}:{position}")]
    MissingGenotype { chromosome: String, position: u64 },
    #[error("invalid genotype '{genotype}' at {chromosome}:{position}")]
    InvalidGenotype {
        chromosome: String,
        position: u64,
        genotype: String,
    },
    #[error("reference lookup failed for {chromosome}:{position}: {source}")]
    Reference {
        chromosome: String,
        position: u64,
        #[source]
        source: ReferenceError,
    },
    #[error("failed to set genomic position: {0}")]
    Position(#[from] noodles::core::position::TryFromIntError),
}

trait VariantWriter {
    fn write_variant(&mut self, header: &vcf::Header, record: &RecordBuf) -> io::Result<()>;
}

impl<W> VariantWriter for vcf::io::Writer<W>
where
    W: io::Write,
{
    fn write_variant(&mut self, header: &vcf::Header, record: &RecordBuf) -> io::Result<()> {
        VariantRecordWrite::write_variant_record(self, header, record)
    }
}

impl<W> VariantWriter for bcf::io::Writer<W>
where
    W: io::Write,
{
    fn write_variant(&mut self, header: &vcf::Header, record: &RecordBuf) -> io::Result<()> {
        VariantRecordWrite::write_variant_record(self, header, record)
    }
}

impl VariantWriter for PlinkWriter {
    fn write_variant(&mut self, _: &vcf::Header, record: &RecordBuf) -> io::Result<()> {
        // Header not used for PLINK format but required by trait
        self.write_variant(record)
    }
}

/// Pre-scan a DTC-like file to collect records for inference.
/// This reads the file once and returns records for both build and sex inference.
///
/// `format` selects the line parser: GenomeStudio Final Reports use the
/// [`crate::genomestudio`] reader; everything else uses the plain DTC reader.
pub fn prescan_dtc_records(
    input: &std::path::Path,
    format: crate::input::InputFormat,
) -> Result<Vec<dtc::Record>> {
    let reader = crate::smart_reader::open_input(input)
        .with_context(|| format!("failed to open input for inference: {}", input.display()))?;

    if matches!(format, crate::input::InputFormat::GenomeStudio) {
        let gs_reader = crate::genomestudio::Reader::new(reader)
            .map_err(|e| anyhow!("failed to read GenomeStudio Final Report: {e}"))?;
        // convert_genome emits a single sample. A Final Report covering several
        // samples is converted for its FIRST Sample ID only; warn loudly so the
        // caller isn't surprised by missing samples.
        if let Some(n) = gs_reader.metadata().num_samples
            && n > 1
        {
            tracing::warn!(
                num_samples = n,
                "GenomeStudio report contains {n} samples; converting only the first. \
                 Split the report per-sample to convert the others.",
            );
        }
        collect_records(gs_reader)
    } else {
        collect_records(dtc::Reader::new(reader))
    }
}

fn collect_records<E: ReadError>(
    results: impl Iterator<Item = Result<dtc::Record, E>>,
) -> Result<Vec<dtc::Record>> {
    let limit = crate::input::get_max_records_limit().unwrap_or(usize::MAX);
    let mut records = Vec::new();
    for result in results {
        if records.len() >= limit {
            break;
        }
        match result {
            Ok(record) => records.push(record),
            Err(e) if e.is_read_failure() => {
                return Err(anyhow::Error::new(e).context("the input could not be read to its end"));
            }
            // The conversion pass warns about malformed lines and counts them.
            Err(e) => tracing::debug!(error = %e, "malformed input line"),
        }
    }
    Ok(records)
}

/// Build a [`crate::input::DtcSource`] for a DTC-like input (plain DTC text or a
/// GenomeStudio Final Report), selecting the line parser by `config.input_format`.
///
/// `lifted_from` is the source build when the records will be lifted. The target
/// reference and pseudoautosomal boundaries do not apply to source coordinates, so
/// the source then emits a placeholder `N` REF and uses its own build's boundaries.
fn build_dtc_like_source(
    config: &ConversionConfig,
    reference: Option<&ReferenceGenome>,
    lifted_from: Option<&str>,
    inferred_strand: Option<InferredStrand>,
) -> Result<Box<dyn VariantSource>> {
    let reader = crate::smart_reader::open_input(&config.input)
        .with_context(|| format!("failed to open input {}", config.input.display()))?;

    let mut source_config = config.clone();
    let mut dtc_reference = reference.cloned();
    if let Some(source_build) = lifted_from {
        dtc_reference = None;
        if config.par_boundaries.is_some() {
            source_config.par_boundaries = ParBoundaries::new(source_build);
        }
    }

    let source = if matches!(config.input_format, crate::input::InputFormat::GenomeStudio) {
        let gs_reader = crate::genomestudio::Reader::new(reader)
            .map_err(|e| anyhow!("failed to read GenomeStudio Final Report: {e}"))?;
        crate::input::DtcSource::new(gs_reader, dtc_reference, source_config, inferred_strand)
    } else {
        let dtc_reader = dtc::Reader::new(reader);
        crate::input::DtcSource::new(dtc_reader, dtc_reference, source_config, inferred_strand)
    }
    .with_context(|| format!("failed to read input {}", config.input.display()))?;
    Ok(Box::new(source))
}

fn builds_match(source: &str, target: &str) -> bool {
    match (canonical_build(source), canonical_build(target)) {
        (Some(source), Some(target)) => source == target,
        _ => source.eq_ignore_ascii_case(target),
    }
}

/// What the input says about itself, settled before any record is converted.
struct InputFacts {
    build_detection: Option<BuildDetection>,
    /// Chain to the target build; `None` when the input is already in it.
    liftover_chain: Option<Arc<ChainMap>>,
    /// The target reference.
    reference: Option<ReferenceGenome>,
    strand: Option<InferredStrand>,
    sex_inferred: bool,
    sex_evidence: Option<SexInference>,
}

/// Settle the input's build, strand and sex, and open the target reference.
///
/// Fills in `config.sex`, the reference paths, and `config.standardize`, which liftover needs.
fn inspect_input(config: &mut ConversionConfig) -> Result<InputFacts> {
    let is_dtc = config.input_format.is_dtc_like();
    let records = if is_dtc {
        prescan_dtc_records(&config.input, config.input_format)?
    } else {
        Vec::new()
    };

    let build_detection = if is_dtc && records.is_empty() && config.input_build.is_none() {
        // The gates after the conversion say more about a file without a readable line.
        None
    } else {
        settle_build(config, || {
            if is_dtc {
                crate::inference::detect_build_from_dtc(&records).map(Some)
            } else {
                crate::inference::detect_build_from_variant_file(&config.input, config.input_format)
            }
        })?
    };
    let source_build = build_detection
        .as_ref()
        .map_or(&config.assembly, |d| &d.detected_build)
        .clone();
    let liftover_chain = load_liftover_chain(&source_build, &config.assembly)?;
    if liftover_chain.is_some() {
        config.standardize = true;
    }

    let needs_reference = is_dtc || config.standardize || config.panel.is_some();
    let reference = if needs_reference || config.reference_fasta.is_some() {
        Some(open_target_reference(config)?)
    } else {
        None
    };

    let strand = if matches!(config.input_format, crate::input::InputFormat::GenomeStudio) {
        // The `Allele1/2 - Plus` columns the reader requires are on the genome's plus
        // strand marker by marker, which no file-wide inference can improve on.
        Some(InferredStrand::Forward)
    } else if records.is_empty() {
        None
    } else if config.alleles_as_written {
        Some(InferredStrand::Forward)
    } else {
        let source_reference = match &reference {
            Some(reference) if liftover_chain.is_none() => reference.clone(),
            _ => load_source_reference(&source_build)
                .context("failed to load source reference for strand inference")?,
        };
        Some(settle_strand(
            &records,
            &source_reference,
            liftover_chain.is_some(),
        )?)
    };

    let sex_inferred = config.sex.is_none();
    let mut sex_evidence = None;
    if sex_inferred {
        tracing::info!("Sex not specified, inferring from input data (assuming {source_build})...");
        let inferred = if is_dtc {
            crate::inference::infer_sex_detail_from_records(&records, &source_build)
        } else {
            crate::inference::infer_sex_detail_from_variant_file(
                &config.input,
                config.input_format,
                &source_build,
            )
        };
        match inferred {
            Ok(evidence) => sex_evidence = Some(evidence),
            Err(e) => tracing::warn!("Sex inference failed: {}. Defaulting to Unknown.", e),
        }
        config.sex = Some(sex_evidence.as_ref().map_or(Sex::Unknown, |e| e.sex));
    }

    Ok(InputFacts {
        build_detection,
        liftover_chain,
        reference,
        strand,
        sex_inferred,
        sex_evidence,
    })
}

/// The caller's declared build, or else the detected one, which has to be clear.
///
/// `None` when nothing in the input can tell and the caller accepts any confidence; the input is
/// then taken to be in the target build.
fn settle_build(
    config: &ConversionConfig,
    detect: impl FnOnce() -> Result<Option<BuildDetectionResult>>,
) -> Result<Option<BuildDetection>> {
    if let Some(declared) = &config.input_build {
        tracing::info!("Build declared by caller: {declared}; skipping detection.");
        return Ok(Some(BuildDetection {
            detected_build: declared.clone(),
            hg19_match_rate: f64::NAN,
            hg38_match_rate: f64::NAN,
            build_confidence: None,
        }));
    }

    tracing::info!("Detecting genome build...");
    let detection = detect().map_err(|e| {
        if e.is::<UnclearBuild>() {
            return e;
        }
        anyhow!(
            "Build detection failed: {}. Refusing to assume input matches target ({})",
            e,
            config.assembly
        )
    })?;
    require_clear_build(config, detection.as_ref())?;
    if detection.is_none() {
        tracing::warn!("No records available for build detection; skipping build inference");
    }
    Ok(detection.map(|detection| {
        tracing::info!("Detected input build: {}", detection.detected_build);
        BuildDetection {
            build_confidence: Some(detection.build_confidence()),
            detected_build: detection.detected_build,
            hg19_match_rate: detection.hg19_match_rate,
            hg38_match_rate: detection.hg38_match_rate,
        }
    }))
}

/// Refuse to go on with a build that detection could not tell from the other one: every position
/// and allele after this depends on it. A declared build skips detection.
fn require_clear_build(
    config: &ConversionConfig,
    detection: Option<&BuildDetectionResult>,
) -> Result<()> {
    if detection.map_or(0.0, BuildDetectionResult::build_confidence) < config.min_build_confidence {
        return Err(UnclearBuild(detection.cloned()).into());
    }
    Ok(())
}

/// The chain from `source` to `target`, or `None` when they are the same build.
///
/// Failing to get one is an error: the output would otherwise hold source coordinates under the
/// target's name.
fn load_liftover_chain(source: &str, target: &str) -> Result<Option<Arc<ChainMap>>> {
    if builds_match(source, target) {
        tracing::info!("Input build {source} matches the target assembly. No liftover needed.");
        return Ok(None);
    }
    tracing::info!("Input build {source} differs from target {target}. Initiating liftover.");
    let chain = ChainRegistry::new()?
        .get_chain(source, target)
        .with_context(|| {
            format!(
                "cannot lift the input from {source} to {target}; pass --input-build {target} if it is already in {target}"
            )
        })?;
    Ok(Some(Arc::new(chain)))
}

/// Open the caller's reference, or the standard one for the target build when none was given.
fn open_target_reference(config: &mut ConversionConfig) -> Result<ReferenceGenome> {
    if let Some(fasta) = &config.reference_fasta {
        return ReferenceGenome::open(fasta, config.reference_fai.clone())
            .with_context(|| format!("failed to open reference genome {}", fasta.display()));
    }
    let reference = load_source_reference(&config.assembly).with_context(|| {
        format!(
            "this conversion needs a reference FASTA and the standard one for '{}' could not be loaded; pass --reference",
            config.assembly
        )
    })?;
    config.reference_fasta = Some(reference.path().to_path_buf());
    config.reference_origin = Some(format!("auto({})", config.assembly));
    Ok(reference)
}

/// Infer which strand the whole file is on, failing when it is on both.
///
/// A file too small to tell is taken as forward, unless it is also to be lifted.
fn settle_strand(
    records: &[dtc::Record],
    source_reference: &ReferenceGenome,
    lifting: bool,
) -> Result<InferredStrand> {
    match crate::source_ref::infer_strand_lock(records, source_reference) {
        Err(e @ StrandInferenceError::TooFewSnps { .. }) if !lifting => {
            tracing::warn!(error = %e, "strand inference failed; defaulting to Forward");
            Ok(InferredStrand::Forward)
        }
        inferred => inferred.context("strand inference failed"),
    }
}

/// The length of the mitochondrial sequence that the input is numbered on, if anything but the
/// contig's name tells it. Arrays (no header) and GRCh38 use the revised Cambridge sequence.
fn mitochondrion_length(input_header: Option<&vcf::Header>, source_build: &str) -> Option<u64> {
    let header = match input_header {
        Some(header) if canonical_build(source_build) != Some("GRCh38") => header,
        _ => return Some(RCRS_LENGTH),
    };
    let mut contigs = header.contigs().iter();
    let (_, contig) = contigs.find(|(name, _)| canonical_key(name) == "MT")?;
    contig.length().map(|length| length as u64)
}

/// Convert the provided input file into VCF, BCF, or PLINK.
pub fn convert_dtc_file(config: ConversionConfig) -> Result<ConversionSummary> {
    tracing::info!(
        input_format = ?config.input_format,
        output_format = ?config.output_format,
        reference = ?config.reference_fasta,
        input = %config.input.display(),
        output = %config.output.display(),
        sample_id = %config.sample_id,
        panel = ?config.panel,
        standardize = config.standardize,
        "starting conversion",
    );

    // Resolve `Auto` to a concrete format up front. The CLI already does this
    // before calling us, but library callers may pass `Auto`; resolving it once
    // here means every downstream decision — reference requirement, build/sex/
    // strand inference, FORMAT-field declaration (header) and emission
    // (DtcSource) — sees the real format and stays consistent.
    let mut config = config;
    if matches!(config.input_format, crate::input::InputFormat::Auto) {
        config.input_format = crate::input::InputFormat::detect(&config.input);
        tracing::info!(detected = ?config.input_format, "resolved Auto input format");
    }

    let InputFacts {
        build_detection,
        liftover_chain,
        reference,
        strand,
        sex_inferred,
        sex_evidence,
    } = inspect_input(&mut config)?;

    // Load panel if provided
    let padded_panel: Option<parking_lot::Mutex<crate::panel::PaddedPanel>> =
        if let Some(panel_path) = &config.panel {
            tracing::info!(panel = %panel_path.display(), "loading reference panel");
            let panel_index = crate::panel::PanelIndex::load(panel_path)
                .with_context(|| format!("failed to load panel {}", panel_path.display()))?;
            if panel_index.is_empty() {
                return Err(anyhow!(
                    "Panel provided but no sites were loaded from {}",
                    panel_path.display()
                ));
            }
            tracing::info!(sites = panel_index.len(), "panel loaded");
            Some(parking_lot::Mutex::new(crate::panel::PaddedPanel::new(
                panel_index,
            )))
        } else {
            None
        };

    let mut input_header = if config.input_format.is_dtc_like() {
        None
    } else {
        let file = VariantFile::open(&config.input, config.input_format)?;
        Some(file.header().clone())
    };

    // Conversion writes one genome. Merging a cohort's samples into it would give a
    // plausible-looking wrong answer, so refuse instead.
    if let Some(input_header) = &input_header {
        let sample_count = input_header.sample_names().len();
        if sample_count > 1 {
            return Err(anyhow!(
                "Input {} has {sample_count} samples, but conversion writes a single-sample genome and would merge them. Convert one sample at a time (for example with bcftools view -s), or read the multi-sample file natively instead of converting it.",
                config.input.display()
            ));
        }
    }

    let mut input_qc = input_header
        .as_ref()
        .map(crate::panel_apply::InputQcMeta::from_header)
        .unwrap_or_default();
    if let Some(panel) = padded_panel.as_ref() {
        let mut panel = panel.lock();
        panel.qc.strand_flip_prior = input_qc.strand_prior;
        panel.qc.absent_genotypes_hom_ref = input_qc.absent_hom_ref;
        tracing::info!(
            strand_flip_prior = input_qc.strand_prior,
            absent_genotypes_hom_ref = input_qc.absent_hom_ref,
            "panel harmonization settings from the input header"
        );
    }

    let mut source: Box<dyn VariantSource> = if config.input_format.is_dtc_like() {
        let lifted_from = build_detection
            .as_ref()
            .filter(|_| liftover_chain.is_some())
            .map(|d| d.detected_build.as_str());
        build_dtc_like_source(&config, reference.as_ref(), lifted_from, strand)?
    } else {
        let file = VariantFile::open(&config.input, config.input_format)?;
        let source = VariantFileSource::new(file, reference.as_ref())
            .with_context(|| format!("failed to read input {}", config.input.display()))?;
        if let Some(input_header) = &mut input_header {
            describe(input_header, &source.undescribed);
        }
        input_qc.has_blocks = source.has_blocks;
        Box::new(source)
    };

    if liftover_chain.is_some() && config.panel.is_some() && input_qc.covers_absent_sites() {
        return Err(anyhow!(
            "The input does not name its homozygous reference sites one by one, so they cannot be lifted to {}, and the panel's sites would get wrong genotypes. Use a panel in the input's own build, and convert to that build.",
            config.assembly
        ));
    }

    let mut header = build_header(&config, reference.as_ref(), input_header.as_ref())?;
    let is_lifted = liftover_chain.is_some();
    let needs_sort = is_lifted || config.standardize || config.panel.is_some();
    let source_build = build_detection
        .as_ref()
        .map_or(&config.assembly, |d| &d.detected_build);
    let mitochondrion_length = mitochondrion_length(input_header.as_ref(), source_build);
    let has_chrm = |header: &vcf::Header| {
        let mut names = header.contigs().keys();
        names.any(|name| canonical_key(name) == "MT" && name.ends_with(['M', 'm']))
    };
    if mitochondrion_length.is_none() && input_header.as_ref().is_some_and(has_chrm) {
        tracing::warn!(
            "The input's header gives no length for chrM. In GRCh37 files that name stands for two sequences, of 16,569 and 16,571 bases, with different positions. Mitochondrial calls are taken as if on {}.",
            if is_lifted { "the longer one" } else { "the reference's" }
        );
    }

    if let Some(chain) = liftover_chain {
        tracing::info!("Applying liftover adapter...");
        let target_reference = reference
            .clone()
            .context("liftover needs the target reference")?;
        let is_rcrs = mitochondrion_length == Some(RCRS_LENGTH);
        let mut adapter = LiftoverAdapter::new(source, chain, target_reference, is_rcrs);
        if input_qc.covers_absent_sites() {
            header.infos_mut().insert(
                REFCHANGED_KEY.to_string(),
                Map::<InfoMap>::new(
                    Number::Count(0),
                    Type::Flag,
                    "Not in the input: the genotype follows from the base that the input's build has here",
                ),
            );
            adapter = adapter.with_changed_sites(ChangedSites::new(
                load_source_reference(source_build)?,
                input_qc.absent_hom_ref,
                config.set_failed_calls_missing,
                config.sex.unwrap_or(Sex::Unknown),
                config.par_boundaries.clone(),
            ));
        } else if input_header.is_some() {
            tracing::warn!(
                "Where {} has another base than {source_build}, a site without a record now stands for the wrong genotype if the input lists only differences from {source_build}. If it is complete, add the header line ##pgsAbsentGenotypes=HomRef, and these sites get records.",
                config.assembly
            );
        }
        source = Box::new(adapter);
    }

    let mut summary = crate::ConversionSummary::default();
    let ctx = ProcessingContext {
        mitochondrion_length,
        is_lifted,
        reference: reference.as_ref(),
        header: &header,
        config: &config,
        panel: padded_panel.as_ref(),
        needs_sort,
        input_qc,
    };

    // Each writer is finished explicitly: dropping one hides a write that failed in its buffer,
    // and a truncated output would pass for a complete one.
    match config.output_format {
        OutputFormat::Vcf => {
            let output = fs::File::create(&config.output)
                .with_context(|| format!("failed to create output {}", config.output.display()))?;
            let mut writer = vcf::io::Writer::new(io::BufWriter::new(output));
            writer
                .write_header(&header)
                .with_context(|| "failed to write VCF header")?;
            process_records(source, &mut writer, &mut summary, ctx)?;
            io::Write::flush(writer.get_mut()).context("failed to finish the VCF output")?;
        }
        OutputFormat::Bcf => {
            let output = fs::File::create(&config.output)
                .with_context(|| format!("failed to create output {}", config.output.display()))?;
            let mut writer = bcf::io::Writer::new(output);
            writer
                .write_header(&header)
                .with_context(|| "failed to write BCF header")?;
            process_records(source, &mut writer, &mut summary, ctx)?;
            writer
                .into_inner()
                .finish()
                .context("failed to finish the BCF output")?;
        }
        OutputFormat::Plink => {
            let mut writer =
                PlinkWriter::new(&config.output).context("failed to create PLINK writer")?;
            writer
                .write_fam(&config.sample_id, config.sex.unwrap_or(Sex::Unknown))
                .context("failed to write FAM file")?;
            process_records(source, &mut writer, &mut summary, ctx)?;
            writer
                .finish()
                .context("failed to finish the PLINK output")?;
        }
    }

    // Write padded panel if we have one and output_dir is set
    if let (Some(panel), Some(output_dir)) = (&padded_panel, &config.output_dir) {
        let panel = panel.lock();
        if panel.modified_site_count() > 0 || panel.novel_site_count() > 0 {
            let panel_output = output_dir.join("panel.vcf");
            tracing::info!(
                path = %panel_output.display(),
                modified = panel.modified_site_count(),
                novel = panel.novel_site_count(),
                "writing padded panel"
            );

            if let Some(original_panel_path) = &config.panel {
                crate::panel_writer::write_padded_panel(original_panel_path, &panel, &panel_output)
                    .with_context(|| "failed to write padded panel")?;
            }
        } else {
            tracing::info!("no panel modifications needed, skipping padded panel output");
        }
    }

    // Build and write the run report
    let panel_info = padded_panel.as_ref().map(|p| {
        let panel = p.lock();
        crate::report::PanelInfo {
            path: config
                .panel
                .as_ref()
                .map(|p| p.display().to_string())
                .unwrap_or_default(),
            total_sites: panel.total_site_count(),
            modified_sites: panel.modified_site_count(),
            novel_sites: panel.novel_site_count(),
        }
    });

    let panel_qc = padded_panel.as_ref().map(|p| p.lock().qc.clone());
    if let Some(qc) = &panel_qc {
        tracing::info!(
            snv_match = qc.snv_match,
            flip_resolved = qc.snv_flip_resolved,
            flip_unresolved = qc.snv_flip_unresolved,
            allele_mismatch = qc.snv_allele_mismatch,
            reference_mismatch = qc.snv_reference_mismatch,
            palindrome_dropped = qc.palindrome_ambiguous + qc.palindrome_unresolved,
            palindrome_flipped = qc.palindrome_flipped,
            multiallelic_mismatch = qc.multiallelic_mismatch,
            fill_hom_ref = qc.fill_hom_ref,
            fill_missing = qc.fill_missing_no_call + qc.fill_missing_overlap,
            "panel harmonization"
        );
    }

    let report_builder = crate::report::RunReportBuilder {
        input_path: config.input.display().to_string(),
        input_format: Some(config.input_format),
        input_origin: config.input_origin.clone(),
        output_path: config.output.display().to_string(),
        output_format: Some(config.output_format),
        reference_path: config
            .reference_fasta
            .as_ref()
            .map(|p| p.display().to_string())
            .unwrap_or_default(),
        reference_origin: config.reference_origin.clone().unwrap_or_default(),
        assembly: config.assembly.clone(),
        standardize: config.standardize,
        panel: panel_info,
        sample_id: config.sample_id.clone(),
        sex: config.sex,
        sex_inferred,
        sex_confidence: sex_evidence.as_ref().and_then(|e| e.composite_sex_index),
        sex_y_genome_density: sex_evidence.as_ref().and_then(|e| e.y_genome_density),
        sex_x_autosome_het_ratio: sex_evidence.as_ref().and_then(|e| e.x_autosome_het_ratio),
        build_detection,
        panel_qc,
    };
    let report = report_builder.build(&summary);
    if let Err(e) = report.write(&config.output) {
        tracing::warn!("Failed to write run report: {}", e);
    }

    enforce_clinical_safety_gates(&config, &summary)?;

    Ok(summary)
}

/// Fail loud (return `Err`, i.e. nonzero exit) when a conversion produced output
/// that should not be trusted by a downstream clinical scorer.
///
/// Without these gates a malformed, empty, or wrong-build input exits `0` with
/// an empty / sparse / mis-parsed result, so garbage can silently flow into
/// clinical scoring with no error signal. Each gate is tunable via a CLI flag
/// (never an env var, per repo convention) and has a defensible default.
///
/// The gates fire in order of how diagnostic they are:
/// 1. **Parse-error ratio** — most of the input could not be parsed, so the
///    file is almost certainly the wrong format (binary data, a non-genome CSV
///    read as DTC, etc.).
/// 2. **Minimum emitted variants** — a real genome/array yields tens of
///    thousands of variant sites; a handful (or zero) means empty/malformed
///    input or a mis-detected format.
fn enforce_clinical_safety_gates(
    config: &ConversionConfig,
    summary: &ConversionSummary,
) -> Result<()> {
    // Gate 1: parse-error ratio.
    let considered = summary.total_records + summary.parse_errors;
    if considered > 0 {
        let parse_error_ratio = summary.parse_errors as f64 / considered as f64;
        if parse_error_ratio > config.max_parse_error_ratio {
            return Err(anyhow!(
                "{:.1}% of input lines failed to parse ({} of {} considered), above the maximum \
                 of {:.1}% — input appears to be the wrong format (e.g. binary data or a \
                 non-genome CSV) and the output cannot be trusted. Pass --max-parse-error-ratio \
                 to override, or correct the input.",
                parse_error_ratio * 100.0,
                summary.parse_errors,
                considered,
                config.max_parse_error_ratio * 100.0,
            ));
        }
    }

    // Gate 2: minimum emitted variant records.
    if summary.variant_records < config.min_emitted_variants {
        return Err(anyhow!(
            "emitted {} variant records, below the minimum of {} — input appears \
             empty/malformed/unparseable and the output is not safe for clinical scoring. \
             Pass --min-emitted-variants to override if a small panel is expected.",
            summary.variant_records,
            config.min_emitted_variants,
        ));
    }

    Ok(())
}

struct ProcessingContext<'a> {
    reference: Option<&'a ReferenceGenome>,
    header: &'a vcf::Header,
    config: &'a ConversionConfig,
    panel: Option<&'a parking_lot::Mutex<crate::panel::PaddedPanel>>,
    needs_sort: bool,
    is_lifted: bool,
    mitochondrion_length: Option<u64>,
    /// What the input's own header says about it (strand prior, completeness).
    input_qc: crate::panel_apply::InputQcMeta,
}

impl ProcessingContext<'_> {
    /// Whether the record is on the other mitochondrial sequence than the reference: hg19 calls an
    /// older one `chrM`, with other bases at the same positions. `MT` is the revised one.
    fn is_on_another_mitochondrion(&self, record: &RecordBuf) -> bool {
        let name = record.reference_sequence_name();
        if self.is_lifted || canonical_key(name) != "MT" {
            return false;
        }
        let by_name = (!name.ends_with(['M', 'm'])).then_some(RCRS_LENGTH);
        let known = self.reference.and_then(|reference| reference.contig(name));
        known
            .map(|contig| contig.length)
            .filter(|length| [RCRS_LENGTH, UCSC_HG19_CHRM_LENGTH].contains(length))
            .zip(self.mitochondrion_length.or(by_name))
            .is_some_and(|(reference, input)| reference != input)
    }
}

/// Apply standardize + panel harmonization + normalize to a single record.
/// Returns Some(RecordBuf) if the record should be emitted, or None if filtered.
/// Updates `summary` counters for skips and standardization failures.
fn transform_record(
    mut record: RecordBuf,
    ctx: &ProcessingContext,
    summary: &mut crate::ConversionSummary,
    warned_unknown_chroms: &mut std::collections::HashSet<String>,
) -> Option<RecordBuf> {
    // First, because a gVCF block passes its genotype on to the panel sites inside it.
    if ctx.config.set_failed_calls_missing && failed_filters(&record).next().is_some() {
        set_genotypes_missing(&mut record, |_| true);
    }

    if (ctx.config.standardize || ctx.panel.is_some()) && ctx.is_on_another_mitochondrion(&record) {
        summary.reference_failures += 1;
        return None;
    }

    if let Some(panel) = ctx.panel {
        let chrom = record.reference_sequence_name().to_string();
        let output_name = ctx
            .reference
            .and_then(|r| r.resolve_contig_name(&chrom))
            .map(str::to_string)
            .unwrap_or(chrom);
        record = crate::panel_apply::read_gvcf_record(
            record,
            &mut panel.lock(),
            ctx.header,
            &output_name,
        )?;
    }

    let mut final_record = if ctx.config.standardize {
        match standardize_record(
            &record,
            // Guaranteed Some: process_records bails up front when
            // standardize is set without a reference.
            ctx.reference
                .expect("reference presence is enforced up front in process_records"),
            ctx.config,
            summary,
            warned_unknown_chroms,
        ) {
            Ok(Some(standardized)) => standardized,
            Ok(None) => return None,
            Err(e) => {
                tracing::warn!(error = %e, "failed to standardize record, skipping");
                summary.reference_failures += 1;
                return None;
            }
        }
    } else {
        record
    };

    // An array source drops these itself, except when its records are lifted: only
    // the target reference tells which of them are homozygous reference.
    let is_unwanted = |record: &RecordBuf| {
        !ctx.config.include_reference_sites
            && (ctx.config.input_format.is_dtc_like()
                || matches!(ctx.config.output_format, OutputFormat::Plink))
            && record.alternate_bases().as_ref().is_empty()
    };
    // The panel has to see every record of a complete call set: a site it isn't told
    // about counts as homozygous reference, also when its genotype is missing.
    if !ctx.input_qc.absent_hom_ref && is_unwanted(&final_record) {
        summary.skipped_reference_sites += 1;
        return None;
    }

    if let Some(panel_cell) = ctx.panel {
        let mut panel = panel_cell.lock();
        final_record = crate::panel_apply::apply_panel(
            final_record,
            &mut panel,
            ctx.header,
            &ctx.input_qc,
            ctx.config.output_dir.is_some(),
        );
    }
    if is_unwanted(&final_record) {
        summary.skipped_reference_sites += 1;
        return None;
    }

    normalize_record(&mut final_record);
    let mut failed = failed_filters(&final_record).peekable();
    if failed.peek().is_some() {
        summary.failed_filter_records += 1;
    }
    for filter in failed {
        *summary.failed_filters.entry(filter.clone()).or_default() += 1;
    }
    if ctx.is_lifted && final_record.info().get(REFCHANGED_KEY).is_some() {
        summary.changed_reference_records += 1;
    } else {
        summary.record_emission(!final_record.alternate_bases().as_ref().is_empty());
    }
    Some(final_record)
}

/// Upper bound on the number of raw input records pulled into RAM at once for
/// a parallel transform batch. This — together with the external sorter's
/// `RECORDBUF_CHUNK_SIZE` spill threshold — caps live `RecordBuf` residency to
/// a constant independent of genome size, so a dense WGS genome (~4M variants)
/// no longer materializes wholesale in RAM. Tuned so each rayon worker still
/// gets a meaty slice while keeping peak memory modest.
const TRANSFORM_BATCH_SIZE: usize = 16_384;

/// A source reports malformed input in the summary, so an error from it means records are gone.
const LOST_RECORDS: &str = "failed to read back the sorted input records";

fn process_records<S, W>(
    mut source: S,
    writer: &mut W,
    summary: &mut crate::ConversionSummary,
    ctx: ProcessingContext,
) -> Result<()>
where
    S: VariantSource,
    W: VariantWriter,
{
    let mut warned_unknown_chroms = std::collections::HashSet::new();

    // Standardization polarizes alleles against the reference, so it cannot run
    // without one. This is a configuration invariant (liftover, for instance,
    // forces standardize=true and is expected to have loaded a target
    // reference). Fail fast with an actionable message here rather than letting
    // `transform_record` panic once per record deep inside the hot loop.
    if ctx.config.standardize && ctx.reference.is_none() {
        bail!(
            "standardization is enabled but no reference genome is loaded; cannot \
             polarize alleles. If liftover was requested, the target-build reference \
             failed to load — supply it explicitly with --reference."
        );
    }

    let mut sorter = if ctx.needs_sort {
        let order = if let Some(reference) = ctx.reference {
            RecordOrder::from_reference(reference)
        } else {
            RecordOrder::Natural
        };
        let format = match ctx.config.output_format {
            OutputFormat::Bcf => SortFormat::Bcf,
            OutputFormat::Vcf | OutputFormat::Plink => SortFormat::Vcf,
        };
        Some(RecordExternalSorter::new(ctx.header.clone(), format, order))
    } else {
        None
    };

    // Transform records in parallel batches only when it is provably
    // order-independent: no panel (the panel path mutates shared state whose
    // mutation order is load-bearing) and a sorter is active (so the external
    // sort re-establishes emitted order regardless of transform order).
    // Otherwise transform serially in stream order. Either way memory stays
    // bounded — the sorter spills to disk every RECORDBUF_CHUNK_SIZE records,
    // and at most TRANSFORM_BATCH_SIZE raw records are held in RAM at a time.
    let parallel_transform =
        should_parallelize(ctx.config) && ctx.panel.is_none() && sorter.is_some();

    if parallel_transform {
        let mut batch: Vec<RecordBuf> = Vec::with_capacity(TRANSFORM_BATCH_SIZE);
        loop {
            batch.clear();
            let mut exhausted = false;
            while batch.len() < TRANSFORM_BATCH_SIZE {
                match source.next_variant(summary) {
                    Some(record) => batch.push(record.context(LOST_RECORDS)?),
                    None => {
                        exhausted = true;
                        break;
                    }
                }
            }

            if !batch.is_empty() {
                // Transform the batch in parallel; each record carries its own
                // summary delta and warned-chrom set so the merge below is
                // deterministic in input order (byte-identical to serial).
                let transformed: Vec<(
                    Option<RecordBuf>,
                    crate::ConversionSummary,
                    std::collections::HashSet<String>,
                )> = batch
                    .par_drain(..)
                    .map(|record| {
                        let mut local_summary = crate::ConversionSummary::default();
                        let mut local_warned = std::collections::HashSet::new();
                        let out =
                            transform_record(record, &ctx, &mut local_summary, &mut local_warned);
                        (out, local_summary, local_warned)
                    })
                    .collect();

                let sorter = sorter.as_mut().expect("sorter present for parallel path");
                for (final_record, delta, warned) in transformed {
                    merge_summary(summary, &delta);
                    warned_unknown_chroms.extend(warned);
                    if let Some(final_record) = final_record {
                        sorter
                            .push(final_record)
                            .context("failed to spill sorted records")?;
                    }
                }
            }

            if exhausted {
                break;
            }
        }
    } else {
        while let Some(record) = source.next_variant(summary) {
            let Some(final_record) = transform_record(
                record.context(LOST_RECORDS)?,
                &ctx,
                summary,
                &mut warned_unknown_chroms,
            ) else {
                continue;
            };

            if let Some(sorter) = sorter.as_mut() {
                sorter
                    .push(final_record)
                    .context("failed to spill sorted records")?;
            } else {
                writer
                    .write_variant(ctx.header, &final_record)
                    .context("failed to write variant record")?;
            }
        }
    }

    if ctx.input_qc.covers_absent_sites()
        && let (Some(panel), Some(sorter)) = (ctx.panel, sorter.as_mut())
    {
        let (absent_hom_ref, reference) = (ctx.input_qc.absent_hom_ref, ctx.reference);
        let fill = |record| {
            summary.record_emission(true);
            sorter
                .push(record)
                .context("failed to spill filled panel records")
        };
        crate::panel_apply::fill_absent_panel_records(
            &mut panel.lock(),
            absent_hom_ref,
            reference,
            fill,
        )?;
    }

    if let Some(sorter) = sorter {
        let mut sorted_records = sorter
            .finish()
            .context("failed to finalize external sorter")?;
        while let Some(record) = sorted_records.next() {
            let mut record = record.context("failed to read sorted spill record")?;
            normalize_record(&mut record);
            writer
                .write_variant(ctx.header, &record)
                .context("failed to write variant record")?;
        }
    }

    Ok(())
}

fn merge_summary(into: &mut crate::ConversionSummary, delta: &crate::ConversionSummary) {
    into.total_records += delta.total_records;
    into.emitted_records += delta.emitted_records;
    into.variant_records += delta.variant_records;
    into.reference_records += delta.reference_records;
    into.missing_genotype_records += delta.missing_genotype_records;
    into.skipped_reference_sites += delta.skipped_reference_sites;
    into.failed_filter_records += delta.failed_filter_records;
    for (filter, count) in &delta.failed_filters {
        *into.failed_filters.entry(filter.clone()).or_default() += count;
    }
    into.unknown_chromosomes += delta.unknown_chromosomes;
    into.reference_failures += delta.reference_failures;
    into.invalid_genotypes += delta.invalid_genotypes;
    into.symbolic_allele_records += delta.symbolic_allele_records;
    into.parse_errors += delta.parse_errors;
    into.calls_without_reads += delta.calls_without_reads;
    into.liftover_unmapped += delta.liftover_unmapped;
    into.liftover_ambiguous += delta.liftover_ambiguous;
    into.liftover_incompatible += delta.liftover_incompatible;
    into.liftover_straddled += delta.liftover_straddled;
    into.changed_reference_records += delta.changed_reference_records;
    into.liftover_contig_missing += delta.liftover_contig_missing;
}

/// Returns true if the parallel code path should be used.
fn should_parallelize(config: &ConversionConfig) -> bool {
    if rayon::current_num_threads() <= 1 {
        return false;
    }
    if std::env::var("CONVERT_GENOME_FORCE_SERIAL").ok().as_deref() == Some("1") {
        return false;
    }
    matches!(
        config.output_format,
        OutputFormat::Plink | OutputFormat::Vcf
    )
}

/// Normalizes and standardizes RecordBuf fields for VCF/BCF compatibility.
/// Handles empty string normalization, genotype string conversion, and enforces
/// correct data types for reserved keys like MQ (RMS mapping quality).
fn normalize_record(record: &mut RecordBuf) {
    // 1. Standardize INFO fields.
    // Site-level MQ must be a Float in VCF 4.3+. If input data provides it as
    // an Integer, we cast it to prevent writer definition mismatches.
    use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
    if let Some(value_opt) = record.info_mut().get_mut("MQ") {
        if let Some(InfoValue::Integer(n)) = value_opt {
            *value_opt = Some(InfoValue::Float(*n as f32));
        }
    }

    // 2. Standardize Sample (FORMAT) values.
    let keys = record.samples().keys().clone();
    let keys_len = keys.as_ref().len();
    if keys_len == 0 {
        return;
    }

    let mut needs_fix = false;
    let mut new_values = Vec::new();

    for sample in record.samples().values() {
        let values = sample.values();
        if values.len() != keys_len {
            needs_fix = true;
        }

        let mut filled = Vec::with_capacity(keys_len);
        for idx in 0..keys_len {
            let value = values.get(idx).cloned().unwrap_or(None);
            let key_name = keys
                .as_ref()
                .get_index(idx)
                .map(|s| s.as_str())
                .unwrap_or("");

            let cleaned = match value {
                Some(Value::String(ref s)) if s.is_empty() => {
                    needs_fix = true;
                    None
                }
                Some(Value::Genotype(ref gt)) => {
                    needs_fix = true;
                    Some(Value::String(genotype_to_string(gt)))
                }
                // Ensure sample-level MQ is an Integer as per VCF 4.5 specifications.
                Some(Value::Float(f)) if key_name == "MQ" => {
                    needs_fix = true;
                    Some(Value::Integer(f as i32))
                }
                other => other,
            };
            filled.push(cleaned);
        }
        new_values.push(filled);
    }

    if new_values.is_empty() {
        needs_fix = true;
        new_values.push(vec![None; keys_len]);
    }

    if needs_fix {
        *record.samples_mut() = Samples::new(keys, new_values);
    }
}

/// The filters that the record failed.
pub(crate) fn failed_filters(record: &RecordBuf) -> impl Iterator<Item = &String> {
    let filters = record.filters().as_ref().iter();
    filters.filter(|filter| *filter != "PASS")
}

/// Make the genotypes of the chosen samples missing, and the dosages and probabilities that say the
/// same.
fn set_genotypes_missing(record: &mut RecordBuf, chosen: impl Fn(&[Option<Value>]) -> bool) {
    let keys = record.samples().keys().clone();
    let samples: Vec<Vec<_>> = record
        .samples()
        .values()
        .map(|sample| {
            let is_chosen = chosen(sample.values());
            let fields = keys.as_ref().iter().zip(sample.values());
            fields
                .map(|(key, value)| match (key.as_str(), value) {
                    _ if !is_chosen => value.clone(),
                    ("DS" | "HDS" | "GP", _) => None,
                    (format_key::GENOTYPE, Some(Value::Genotype(genotype))) => {
                        Some(missing_like(&genotype_to_string(genotype)))
                    }
                    (format_key::GENOTYPE, Some(Value::String(genotype))) => {
                        Some(missing_like(genotype))
                    }
                    _ => value.clone(),
                })
                .collect()
        })
        .collect();
    *record.samples_mut() = Samples::new(keys, samples);
}

/// Set reference calls without data to missing, and say whether there were any. They have a depth
/// of 0, as in a joint call where only other people had reads. A dosage or probabilities of its own
/// protect such a call, because it was imputed. Probabilities that are all 0 mean no data too.
pub(crate) fn set_calls_without_reads_missing(record: &mut RecordBuf) -> bool {
    let keys = record.samples().keys().as_ref();
    let index = |name: &str| keys.get_index_of(name);
    let Some(genotype) = index(format_key::GENOTYPE) else {
        return false;
    };
    let [depth, dosage, probabilities] = ["DP", "DS", "GP"].map(index);
    let is_without_reads = |sample: &[Option<Value>]| {
        let field = |index: Option<usize>| sample.get(index?).and_then(Option::as_ref);
        let is_reference = match field(Some(genotype)) {
            Some(Value::Genotype(call)) => {
                let mut alleles = call.as_ref().iter();
                alleles.all(|allele| allele.position() == Some(0))
            }
            _ => false,
        };
        let has_no_reads = field(depth).is_some_and(is_zero);
        let is_imputed = [dosage, probabilities].map(field).into_iter().flatten().any(has_a_value);
        let is_all_zero = field(probabilities).is_some_and(is_zero);
        is_reference && (is_all_zero || (has_no_reads && !is_imputed))
    };
    let is_affected = {
        let mut samples = record.samples().values();
        samples.any(|sample| is_without_reads(sample.values()))
    };
    if is_affected {
        set_genotypes_missing(record, is_without_reads);
    }
    is_affected
}

/// The numbers in a field, whose type is what the header says. It is text if the header does not
/// declare the field.
fn numbers(field: &Value) -> Vec<Option<f32>> {
    let from_text = |text: &str| text.parse::<f32>().ok();
    match field {
        Value::Integer(number) => vec![Some(*number as f32)],
        Value::Float(number) => vec![Some(*number)],
        Value::Character(text) => vec![from_text(&text.to_string())],
        Value::String(text) => text.split(',').map(from_text).collect(),
        Value::Array(Array::Integer(values)) => {
            values.iter().map(|value| value.map(|number| number as f32)).collect()
        }
        Value::Array(Array::Float(values)) => values.clone(),
        Value::Array(Array::String(values)) => {
            values.iter().map(|value| value.as_deref().and_then(from_text)).collect()
        }
        _ => Vec::new(),
    }
}

/// Whether a field is 0, or a list of only zeros.
pub(crate) fn is_zero(field: &Value) -> bool {
    let numbers = numbers(field);
    !numbers.is_empty() && numbers.iter().all(|number| *number == Some(0.0))
}

/// Whether a field has at least one number: a list such as `.,.` has none.
fn has_a_value(field: &Value) -> bool {
    numbers(field).iter().any(Option::is_some)
}

/// `genotype` with `.` for every allele.
fn missing_like(genotype: &str) -> Value {
    let alleles = genotype.split_inclusive(['/', '|']);
    let missing = alleles.map(|allele| match allele.chars().next_back() {
        Some(separator @ ('/' | '|')) => format!(".{separator}"),
        _ => ".".to_string(),
    });
    Value::String(missing.collect())
}

fn genotype_to_string(
    genotype: &noodles::vcf::variant::record_buf::samples::sample::value::Genotype,
) -> String {
    let alleles = genotype.as_ref();
    if alleles.is_empty() {
        return String::from(".");
    }

    let mut out = String::new();
    for (idx, allele) in alleles.iter().enumerate() {
        if idx > 0 {
            let sep = match allele.phasing() {
                Phasing::Phased => '|',
                Phasing::Unphased => '/',
            };
            out.push(sep);
        }
        match allele.position() {
            Some(pos) => out.push_str(&pos.to_string()),
            None => out.push('.'),
        }
    }
    out
}

pub fn format_genotype(
    alleles: &[DtcAllele],
    reference_base: char,
    alt_bases: &[String],
) -> Result<String, String> {
    if alleles.is_empty() {
        return Err(String::from(""));
    }

    let codes: Vec<String> = alleles
        .iter()
        .map(|allele| match allele {
            DtcAllele::Missing => Ok(String::from(".")),
            DtcAllele::Base(base) => {
                if base == &reference_base.to_string() {
                    Ok(String::from("0"))
                } else if let Some((index, _)) =
                    alt_bases.iter().enumerate().find(|(_, alt)| *alt == base)
                {
                    Ok((index + 1).to_string())
                } else {
                    Err(base.clone())
                }
            }
            DtcAllele::Deletion => {
                if let Some((index, _)) =
                    alt_bases.iter().enumerate().find(|(_, alt)| *alt == "DEL")
                {
                    Ok((index + 1).to_string())
                } else {
                    Err(String::from("DEL"))
                }
            }
            DtcAllele::Insertion => {
                if let Some((index, _)) =
                    alt_bases.iter().enumerate().find(|(_, alt)| *alt == "INS")
                {
                    Ok((index + 1).to_string())
                } else {
                    Err(String::from("INS"))
                }
            }
        })
        .collect::<Result<_, _>>()?;

    if codes.len() == 1 {
        Ok(codes[0].clone())
    } else {
        Ok(codes.join("/"))
    }
}

#[derive(Debug, PartialEq, Eq)]
pub enum Ploidy {
    Haploid,
    Diploid,
    Zero,
}

pub fn determine_ploidy(
    chrom: &str,
    pos: u64,
    sex: Sex,
    boundaries: Option<&ParBoundaries>,
) -> Ploidy {
    let chrom_upper = chrom.to_ascii_uppercase();
    let short_chrom = chrom_upper.strip_prefix("CHR").unwrap_or(&chrom_upper);

    if short_chrom == "MT" || short_chrom == "M" {
        return Ploidy::Haploid;
    }

    match (short_chrom, sex) {
        (c, _) if c != "X" && c != "Y" => Ploidy::Diploid,
        ("X", Sex::Female) => Ploidy::Diploid,
        ("Y", Sex::Female) => Ploidy::Zero,
        ("X", Sex::Unknown) => Ploidy::Diploid,
        ("Y", Sex::Unknown) => Ploidy::Haploid,
        ("Y", Sex::Male) => {
            if let Some(b) = boundaries {
                if b.is_par(short_chrom, pos) {
                    Ploidy::Diploid
                } else {
                    Ploidy::Haploid
                }
            } else {
                Ploidy::Haploid
            }
        }
        ("X", Sex::Male) => {
            if let Some(b) = boundaries {
                if b.is_par(short_chrom, pos) {
                    Ploidy::Diploid
                } else {
                    Ploidy::Haploid
                }
            } else {
                Ploidy::Haploid
            }
        }
        _ => Ploidy::Diploid,
    }
}

/// Standardize a VCF record by:
/// 1. Normalizing chromosome name to canonical form
/// 2. Polarizing alleles against reference genome (swap REF/ALT if needed)
/// 3. Generating synthetic ID if missing
///
/// Returns the standardized record, or None if the record should be skipped.
pub fn standardize_record(
    record: &RecordBuf,
    reference: &ReferenceGenome,
    config: &ConversionConfig,
    summary: &mut crate::ConversionSummary,
    warned_unknown_chroms: &mut std::collections::HashSet<String>,
) -> Result<Option<RecordBuf>, RecordConversionError> {
    use noodles::vcf::variant::record_buf::{AlternateBases, Ids};

    let chrom = record.reference_sequence_name();
    let pos = record
        .variant_start()
        .map(|p| usize::from(p) as u64)
        .unwrap_or(0);

    // 1. Normalize chromosome name
    let canonical_name = match reference.resolve_contig_name(chrom) {
        Some(name) => name.to_string(),
        None => {
            summary.unknown_chromosomes += 1;
            if warned_unknown_chroms.insert(chrom.to_string()) {
                const WARN_LIMIT: usize = 5;
                let unique = warned_unknown_chroms.len();
                if unique <= WARN_LIMIT {
                    tracing::warn!("chromosome not in reference: {}", chrom);
                    if unique == WARN_LIMIT {
                        tracing::warn!("additional unknown chromosomes will be suppressed");
                    }
                }
            }
            return Ok(None);
        }
    };

    // 2. Get reference base at this position
    let ref_base = match reference.base(&canonical_name, pos) {
        Ok(base) => base.to_ascii_uppercase(),
        Err(e) => {
            tracing::warn!(
                "reference lookup failed at {}:{}: {}",
                canonical_name,
                pos,
                e
            );
            return Err(RecordConversionError::Reference {
                chromosome: canonical_name,
                position: pos,
                source: e,
            });
        }
    };

    let input_ref = record.reference_bases().to_uppercase();
    let ref_base_str = ref_base.to_string();

    // 3. Check if allele polarization is needed
    let (final_ref, final_alts, needs_remap) = if input_ref.len() == 1 && input_ref != ref_base_str
    {
        // Single-base REF doesn't match reference - need to polarize
        let alt_bases: Vec<String> = record
            .alternate_bases()
            .as_ref()
            .iter()
            .map(|s| s.to_string())
            .collect();

        // An indel's ALT holds the bases next to REF, so it means nothing after REF is replaced.
        if alt_bases.iter().any(|a| a.len() > 1 && !a.starts_with('<')) {
            tracing::warn!(
                "Indel REF mismatch at {}:{}: input REF={} but reference={}. Skipping.",
                canonical_name,
                pos,
                input_ref,
                ref_base_str
            );
            summary.reference_failures += 1;
            return Ok(None);
        }

        // Check if reference base is in ALTs
        if let Some(flip_idx) = alt_bases.iter().position(|a| a == &ref_base_str) {
            // Swap: new REF = ref_base, new ALTs = [old_ref] + (old_alts - ref_base)
            let mut new_alts = vec![input_ref.clone()];
            let mut mapping = std::collections::HashMap::new();

            // Mapping Logic:
            // Old REF (Index 0) -> New Index 1 (it becomes the first ALT)
            mapping.insert(0, 1);

            // Old ALT that matches Reference (Index flip_idx + 1) -> New Index 0 (REF)
            mapping.insert(flip_idx + 1, 0);

            let mut next_new_idx = 2;
            for (i, alt) in alt_bases.iter().enumerate() {
                if i != flip_idx {
                    new_alts.push(alt.clone());
                    // Old ALT index was i + 1. New index is next_new_idx.
                    mapping.insert(i + 1, next_new_idx);
                    next_new_idx += 1;
                }
            }

            (ref_base_str.clone(), new_alts, Some(mapping))
        } else {
            // Cannot polarize - REF/ALT don't contain reference base
            tracing::warn!(
                "cannot polarize alleles at {}:{}: REF={} but reference={}, ALTs={:?}",
                canonical_name,
                pos,
                input_ref,
                ref_base_str,
                alt_bases
            );
            (input_ref.clone(), alt_bases, None)
        }
    } else {
        // REF matches or is multi-base (indel), which has to match over its whole length.
        let matches_reference = input_ref == ref_base_str
            || input_ref.chars().zip(pos..).all(|(base, at)| {
                base == 'N' || reference.base(&canonical_name, at).is_ok_and(|b| b == base)
            });
        if !matches_reference {
            tracing::warn!(
                "Indel REF mismatch at {}:{}: input REF={} is not the reference sequence. Skipping.",
                canonical_name,
                pos,
                input_ref
            );
            summary.reference_failures += 1;
            return Ok(None);
        }

        let alt_bases: Vec<String> = record
            .alternate_bases()
            .as_ref()
            .iter()
            .map(|s| s.to_string())
            .collect();
        (input_ref.clone(), alt_bases, None)
    };

    // 4. Generate synthetic ID if missing
    let ids = if record.ids().as_ref().is_empty() {
        let alt_str = if final_alts.is_empty() {
            ".".to_string()
        } else {
            final_alts.join(",")
        };
        let synthetic_id = format!("{}:{}:{}:{}", canonical_name, pos, final_ref, alt_str);
        Ids::from_iter(vec![synthetic_id])
    } else {
        record.ids().clone()
    };

    // 5. Apply GT remapping if allele polarization occurred
    let samples = if let Some(mapping) = needs_remap {
        tracing::debug!(
            chrom = %canonical_name, pos = pos,
            "Allele polarization applied, remapping GT indices: {:?}", mapping
        );
        remap_sample_genotypes(record.samples(), &mapping)
    } else {
        record.samples().clone()
    };

    // 6. Check ploidy and enforce if needed
    let ploidy = determine_ploidy(
        &canonical_name,
        pos,
        config.sex.unwrap_or(Sex::Unknown),
        config.par_boundaries.as_ref(),
    );
    if ploidy == Ploidy::Zero {
        // Skip this record for this sex
        return Ok(None);
    }
    // Note: Haploid enforcement is already handled by the source for DTC files.
    // For VCF/BCF standardization, we preserve the original ploidy.

    // Build standardized record
    let pos_val = noodles::core::Position::new(pos as usize);
    let pos_val = match pos_val {
        Some(p) => p,
        None => return Ok(None), // Invalid position
    };

    // INFO is about the input's alleles, except for the mark of a record that lifting added.
    let mark = record.info().get(REFCHANGED_KEY);
    let mark = mark.map(|value| (REFCHANGED_KEY.to_string(), value.cloned()));

    let mut builder = RecordBuf::builder()
        .set_info(mark.into_iter().collect())
        .set_reference_sequence_name(canonical_name)
        .set_variant_start(pos_val)
        .set_ids(ids)
        .set_reference_bases(final_ref)
        .set_alternate_bases(AlternateBases::from(final_alts))
        .set_filters(record.filters().clone())
        .set_samples(samples);

    if let Some(qual) = record.quality_score() {
        builder = builder.set_quality_score(qual);
    }

    Ok(Some(builder.build()))
}

#[doc(hidden)]
pub fn format_genotype_for_tests(
    alleles: &[DtcAllele],
    reference_base: char,
    alt_bases: &[String],
) -> Result<String, String> {
    format_genotype(alleles, reference_base, alt_bases)
}

/// Give the filters and contigs that only records name a header line, which BCF cannot do without.
///
/// A name that would break the header line stays without one.
fn describe(header: &mut vcf::Header, undescribed: &crate::input::Undescribed) {
    let is_writable = |name: &&String| !name.contains([',', '"', '<', '>']);
    for name in undescribed.filters.iter().filter(is_writable) {
        tracing::warn!("the input's header does not describe the filter {name}; adding a line");
        let filter = Map::<Filter>::new("Not described in the input");
        header.filters_mut().insert(name.clone(), filter);
    }
    for name in undescribed.contigs.iter().filter(is_writable) {
        header
            .contigs_mut()
            .insert(name.clone(), Map::<Contig>::new());
    }
}

fn build_header(
    config: &ConversionConfig,
    reference: Option<&ReferenceGenome>,
    input_header: Option<&vcf::Header>,
) -> Result<vcf::Header> {
    let mut builder = vcf::Header::builder().set_file_format(FileFormat::new(4, 5));

    let genotype_format = Map::<Format>::from(format_key::GENOTYPE);
    builder = builder.add_format(format_key::GENOTYPE, genotype_format);

    // Add FORMAT fields that may be preserved during standardization
    use noodles::vcf::header::record::value::map::format::{Number as FmtNumber, Type as FmtType};
    builder = builder
        .add_format(
            "GQ",
            Map::<Format>::new(FmtNumber::Count(1), FmtType::Integer, "Genotype Quality"),
        )
        .add_format(
            "DP",
            Map::<Format>::new(FmtNumber::Count(1), FmtType::Integer, "Read Depth"),
        )
        .add_format(
            "MIN_DP",
            Map::<Format>::new(
                FmtNumber::Count(1),
                FmtType::Integer,
                "Minimum DP observed within the GVCF block",
            ),
        );

    // GenomeStudio Final Reports carry per-sample array metrics; declare the
    // FORMAT fields the DtcSource emits (see input::ARRAY_METRIC_KEYS) so the
    // values it writes are valid. Descriptions follow Illumina's terminology.
    if matches!(config.input_format, crate::input::InputFormat::GenomeStudio) {
        builder = builder
            .add_format(
                "BAF",
                Map::<Format>::new(
                    FmtNumber::Count(1),
                    FmtType::Float,
                    "B Allele Frequency (Illumina GenomeStudio)",
                ),
            )
            .add_format(
                "LRR",
                Map::<Format>::new(
                    FmtNumber::Count(1),
                    FmtType::Float,
                    "Log R Ratio (Illumina GenomeStudio)",
                ),
            )
            .add_format(
                "IGC",
                Map::<Format>::new(
                    FmtNumber::Count(1),
                    FmtType::Float,
                    "Illumina GenCall confidence score",
                ),
            )
            .add_format(
                "GTS",
                Map::<Format>::new(
                    FmtNumber::Count(1),
                    FmtType::Float,
                    "Illumina GenTrain cluster-quality score",
                ),
            );
    }

    // Add symbolic alleles for Indels as per VCF spec
    builder = builder
        .add_alternative_allele("DEL", Map::<AlternativeAllele>::new("Deletion"))
        .add_alternative_allele("INS", Map::<AlternativeAllele>::new("Insertion"))
        .add_info(
            "IMPRECISE",
            Map::<InfoMap>::new(
                Number::Count(0),
                Type::Flag,
                "Imprecise structural variation",
            ),
        )
        .add_info(
            "SVTYPE",
            Map::<InfoMap>::new(
                Number::Count(1),
                Type::String,
                "Type of structural variation",
            ),
        )
        // Explicitly define MQ fields to ensure consistency with strict VCF/BCF writers.
        // As of VCF 4.3, site-level INFO MQ is defined as Float.
        .add_info(
            "MQ",
            Map::<InfoMap>::new(Number::Count(1), Type::Float, "RMS mapping quality"),
        )
        // Sample-level FORMAT MQ is defined as Integer in VCF 4.5.
        .add_format(
            "MQ",
            Map::<Format>::new(FmtNumber::Count(1), FmtType::Integer, "RMS mapping quality"),
        );

    // Add contigs from reference if available
    if let Some(ref_genome) = reference {
        for contig in ref_genome.contigs() {
            let mut contig_map = Map::<Contig>::new();
            if let Ok(length) = usize::try_from(contig.length) {
                *contig_map.length_mut() = Some(length);
            }
            builder = builder.add_contig(contig.name.clone(), contig_map);
        }
    }

    builder = builder.add_sample_name(config.sample_id.clone());

    let mut header = builder.build();

    if let Some(input_header) = input_header {
        for (id, format) in input_header.formats() {
            if !header.formats().contains_key(id) {
                header.formats_mut().insert(id.clone(), format.clone());
            }
        }

        for (id, info) in input_header.infos() {
            if !header.infos().contains_key(id) {
                header.infos_mut().insert(id.clone(), info.clone());
            }
        }

        // Standardized records take the reference's names, and others keep the input's.
        if !config.standardize {
            for (name, contig) in input_header.contigs() {
                if !header.contigs().contains_key(name) {
                    header.contigs_mut().insert(name.clone(), contig.clone());
                }
            }
        }

        for (id, filter) in input_header.filters() {
            if !header.filters().contains_key(id) {
                header.filters_mut().insert(id.clone(), filter.clone());
            }
        }

        // The copied entries keep the input's IDX numbering, which a BCF writer would mix with
        // the unnumbered entries above; number every entry in written order instead.
        crate::vcf_utils::clear_dictionary_indices(&mut header);
    }

    insert_other_record(
        &mut header,
        "source",
        format!("convert_genome {}", env!("CARGO_PKG_VERSION")),
    )?;

    if !config.assembly.is_empty() {
        insert_other_record(&mut header, "assembly", config.assembly.clone())?;
    }

    let reference_uri = if config
        .reference_origin
        .as_ref()
        .map(|s| is_remote_source(s))
        .unwrap_or(false)
    {
        config.reference_origin.clone().unwrap_or_default()
    } else {
        config
            .reference_fasta
            .as_ref()
            .map(|p| format!("file://{}", p.display()))
            .unwrap_or_else(|| "none".to_string())
    };
    insert_other_record(&mut header, "reference", reference_uri)?;

    let date_format = format_description!("%Y%m%d");
    let today = OffsetDateTime::now_utc()
        .format(&date_format)
        .unwrap_or_else(|_| String::from("19700101"));
    insert_other_record(&mut header, "fileDate", today)?;

    Ok(header)
}

fn insert_other_record(header: &mut vcf::Header, key: &str, value: String) -> Result<()> {
    let key: key::Other = key
        .parse()
        .map_err(|e| anyhow!("invalid header key {key}: {e}"))?;
    header
        .other_records_mut()
        .insert(key, Collection::Unstructured(vec![value]));
    Ok(())
}

fn is_remote_source(raw: &str) -> bool {
    raw.contains("://")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dtc::parse_genotype;
    use crate::inference::StrandMatches;
    use assert_fs::prelude::*;

    #[test]
    fn a_number_is_read_in_every_type_that_a_header_can_give_it() {
        let every_type = |number: Option<i32>| {
            let float = number.map(|number| number as f32);
            let text = number.map_or(".".to_string(), |number| number.to_string());
            let mut fields = vec![
                Value::Character(text.chars().next().unwrap()),
                Value::String(text.clone()),
                Value::String(format!("{text},{text}")),
                Value::Array(Array::Integer(vec![number; 2])),
                Value::Array(Array::Float(vec![float; 2])),
                Value::Array(Array::String(vec![number.map(|_| text); 2])),
            ];
            fields.extend(number.map(Value::Integer));
            fields.extend(float.map(Value::Float));
            fields
        };
        for (number, expected) in [(Some(0), (true, true)), (Some(7), (false, true)), (None, (false, false))] {
            for field in every_type(number) {
                assert_eq!((is_zero(&field), has_a_value(&field)), expected, "{field:?}");
            }
        }
    }

    #[test]
    fn genotype_parsing() {
        assert_eq!(
            parse_genotype("AA"),
            vec![
                DtcAllele::Base("A".to_string()),
                DtcAllele::Base("A".to_string())
            ]
        );
        assert_eq!(
            parse_genotype("A-"),
            vec![DtcAllele::Base("A".to_string()), DtcAllele::Missing]
        );
        assert_eq!(
            parse_genotype("A/AG"),
            vec![
                DtcAllele::Base("A".to_string()),
                DtcAllele::Base("AG".to_string())
            ]
        );
        assert_eq!(
            parse_genotype("--"),
            vec![DtcAllele::Missing, DtcAllele::Missing]
        );
        assert_eq!(
            parse_genotype("DI"),
            vec![DtcAllele::Deletion, DtcAllele::Insertion]
        );
        assert_eq!(
            parse_genotype("00"),
            vec![DtcAllele::Missing, DtcAllele::Missing]
        );
        assert_eq!(
            parse_genotype("??"),
            vec![DtcAllele::Missing, DtcAllele::Missing]
        );
    }

    #[test]
    fn format_genotype_strings() {
        assert_eq!(
            format_genotype(
                &[
                    DtcAllele::Base("A".to_string()),
                    DtcAllele::Base("C".to_string())
                ],
                'A',
                &[String::from("C")]
            )
            .unwrap(),
            "0/1"
        );
        assert_eq!(
            format_genotype(
                &[
                    DtcAllele::Base("T".to_string()),
                    DtcAllele::Base("T".to_string())
                ],
                'A',
                &[String::from("T")]
            )
            .unwrap(),
            "1/1"
        );

        assert_eq!(
            format_genotype(&[DtcAllele::Missing, DtcAllele::Missing], 'A', &[]).unwrap(),
            "./."
        );
        assert_eq!(
            format_genotype(
                &[DtcAllele::Base("G".to_string()), DtcAllele::Deletion],
                'G',
                &[String::from("DEL")]
            )
            .unwrap(),
            "0/1"
        );
    }

    #[test]
    fn test_vcf_header_symbolic_alleles() {
        use std::io::Write;

        // Setup temp reference
        let dir = tempfile::tempdir().unwrap();
        let ref_path = dir.path().join("ref.fa");
        {
            let mut file = std::fs::File::create(&ref_path).unwrap();
            writeln!(file, ">1\nACGT").unwrap();
        }

        let reference = crate::reference::ReferenceGenome::open(&ref_path, None).unwrap();
        let config = ConversionConfig {
            input: std::path::PathBuf::from("dummy.txt"),
            input_format: crate::input::InputFormat::Dtc,
            input_origin: "test_input.txt".into(),
            reference_fasta: Some(ref_path.clone()),
            reference_origin: Some("dummy_ref".to_string()),
            reference_fai: None,
            reference_fai_origin: None,
            output: dir.path().join("out.vcf"),
            output_dir: None,
            output_format: OutputFormat::Vcf,
            sample_id: "SAMPLE".to_string(),
            assembly: "GRCh38".to_string(),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: Some(Sex::Female),
            par_boundaries: None,
            standardize: false,
            panel: None,
            input_build: None,
            min_emitted_variants: 0,
            min_build_confidence: 0.0,
            max_parse_error_ratio: 1.0,
        };

        let header = build_header(&config, Some(&reference), None).unwrap();

        // Write header to string
        let mut buf = Vec::new();
        let mut writer = noodles::vcf::io::Writer::new(&mut buf);
        writer.write_header(&header).unwrap();
        let output = String::from_utf8(buf).unwrap();

        assert!(output.contains("##ALT=<ID=DEL,Description=\"Deletion\">"));
        assert!(output.contains("##ALT=<ID=INS,Description=\"Insertion\">"));
    }

    #[test]
    fn build_header_sets_contigs_and_metadata() {
        let temp = assert_fs::TempDir::new().unwrap();
        let fasta_path = temp.child("ref.fa");
        fasta_path.write_str(">1\nACGT\n").unwrap();

        let reference = ReferenceGenome::open(fasta_path.path(), None).unwrap();
        let config = ConversionConfig {
            input: PathBuf::from("input.txt"),
            input_format: crate::input::InputFormat::Dtc,
            input_origin: String::from("input.txt"),
            reference_fasta: Some(fasta_path.path().to_path_buf()),
            reference_origin: Some(fasta_path.path().to_string_lossy().to_string()),
            reference_fai: None,
            reference_fai_origin: None,
            output: PathBuf::from("out.vcf"),
            output_dir: None,
            output_format: OutputFormat::Vcf,
            sample_id: String::from("sample"),
            assembly: String::from("GRCh38"),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: Some(Sex::Female),
            par_boundaries: None,
            standardize: false,
            panel: None,
            input_build: None,
            min_emitted_variants: 0,
            min_build_confidence: 0.0,
            max_parse_error_ratio: 1.0,
        };

        let header = build_header(&config, Some(&reference), None).unwrap();
        assert!(!header.contigs().is_empty());
        assert!(header.other_records().contains_key("source"));
        assert!(header.other_records().contains_key("reference"));
    }

    #[test]
    fn build_header_encodes_input_entries_the_way_its_text_decodes() {
        // bcftools numbers INFO/AC and INFO/AN after FORMAT/GT.
        let input_header: vcf::Header = "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>
##contig=<ID=chr2,length=242193529,IDX=1>
##contig=<ID=chr1,length=248956422,IDX=0>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=1>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\",IDX=2>
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\",IDX=3>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"
        .parse()
        .unwrap();
        let config = ConversionConfig {
            input: PathBuf::from("input.bcf"),
            input_format: crate::input::InputFormat::Bcf,
            input_origin: String::from("input.bcf"),
            reference_fasta: None,
            reference_origin: None,
            reference_fai: None,
            reference_fai_origin: None,
            output: PathBuf::from("out.bcf"),
            output_dir: None,
            output_format: OutputFormat::Bcf,
            sample_id: String::from("S1"),
            assembly: String::from("GRCh38"),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: Some(Sex::Female),
            par_boundaries: None,
            standardize: false,
            panel: None,
            input_build: None,
            min_emitted_variants: 0,
            min_build_confidence: 0.0,
            max_parse_error_ratio: 1.0,
        };

        let header = build_header(&config, None, Some(&input_header)).unwrap();
        assert_eq!(header.contigs()["chr1"].length(), Some(248_956_422));

        // A BCF writer encodes with the dictionary built from the header; a reader decodes with
        // the dictionary the written header text yields.
        let mut writer = vcf::io::Writer::new(Vec::new());
        writer.write_header(&header).unwrap();
        let written = String::from_utf8(writer.into_inner()).unwrap();
        assert_eq!(
            vcf::header::StringMaps::try_from(&header).unwrap(),
            written.parse::<vcf::header::StringMaps>().unwrap()
        );
    }

    #[test]
    fn determine_ploidy_handles_unknown_sex() {
        assert_eq!(
            determine_ploidy("1", 100, Sex::Unknown, None),
            Ploidy::Diploid
        );
        assert_eq!(
            determine_ploidy("X", 100, Sex::Unknown, None),
            Ploidy::Diploid
        );
        assert_eq!(
            determine_ploidy("Y", 100, Sex::Unknown, None),
            Ploidy::Haploid
        );
    }

    /// A config whose safety gates are all set to the production defaults, so
    /// the gate unit tests exercise the real thresholds rather than placeholder
    /// values. Paths are dummies; `enforce_clinical_safety_gates` does no I/O.
    fn config_with_default_gates() -> ConversionConfig {
        ConversionConfig {
            input: PathBuf::from("dummy.txt"),
            input_format: crate::input::InputFormat::Dtc,
            input_origin: "dummy".into(),
            reference_fasta: None,
            reference_origin: None,
            reference_fai: None,
            reference_fai_origin: None,
            output: PathBuf::from("out.vcf"),
            output_dir: None,
            output_format: OutputFormat::Vcf,
            sample_id: "SAMPLE".into(),
            assembly: "GRCh38".into(),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: Some(Sex::Female),
            par_boundaries: None,
            standardize: false,
            panel: None,
            input_build: None,
            min_emitted_variants: DEFAULT_MIN_EMITTED_VARIANTS,
            min_build_confidence: DEFAULT_MIN_BUILD_CONFIDENCE,
            max_parse_error_ratio: DEFAULT_MAX_PARSE_ERROR_RATIO,
        }
    }

    fn summary_with(
        variant_records: usize,
        total: usize,
        parse_errors: usize,
    ) -> ConversionSummary {
        let mut s = ConversionSummary::default();
        s.variant_records = variant_records;
        s.total_records = total;
        s.parse_errors = parse_errors;
        s
    }

    #[test]
    fn gate_passes_for_a_healthy_conversion() {
        let config = config_with_default_gates();
        // Plenty of variants, no parse errors, confident build.
        let summary = summary_with(600_000, 600_000, 0);
        assert!(enforce_clinical_safety_gates(&config, &summary).is_ok());
    }

    #[test]
    fn gate_rejects_empty_output() {
        let config = config_with_default_gates();
        // Zero emitted variants (empty / header-only input).
        let summary = summary_with(0, 0, 0);
        let err = enforce_clinical_safety_gates(&config, &summary).unwrap_err();
        assert!(
            err.to_string().contains("below the minimum"),
            "unexpected: {err}"
        );
    }

    #[test]
    fn gate_rejects_sparse_output() {
        let config = config_with_default_gates();
        // A handful of variants, well under the floor.
        let summary = summary_with(12, 12, 0);
        let err = enforce_clinical_safety_gates(&config, &summary).unwrap_err();
        assert!(err.to_string().contains("emitted 12 variant records"));
    }

    #[test]
    fn gate_rejects_high_parse_error_ratio() {
        let config = config_with_default_gates();
        // 900 of 1000 lines unparseable (binary garbage / wrong-format CSV).
        // Even with enough variants, the parse-error gate must fire first.
        let summary = summary_with(2_000, 100, 900);
        let err = enforce_clinical_safety_gates(&config, &summary).unwrap_err();
        assert!(
            err.to_string().contains("failed to parse"),
            "unexpected: {err}"
        );
    }

    #[test]
    fn gate_rejects_low_build_confidence() {
        let config = config_with_default_gates();
        let detection = |hg19, hg38| BuildDetectionResult {
            detected_build: "GRCh37".to_string(),
            hg19_match_rate: 0.0,
            hg38_match_rate: 0.0,
            sites: 1000,
            hg19_matches: StrandMatches {
                plus: 41,
                minus: hg19,
            },
            hg38_matches: StrandMatches {
                plus: hg38,
                minus: 42,
            },
        };
        assert!(require_clear_build(&config, Some(&detection(850, 280))).is_ok());
        assert!(require_clear_build(&config, None).is_err());
        let error = require_clear_build(&config, Some(&detection(281, 280))).unwrap_err();
        assert!(error.is::<UnclearBuild>());
        assert!(
            error.to_string().contains(
                "Of 1000 positions checked, GRCh37 (hg19) has the file's letters at 41 as written \
                 and at 281 on the opposite strand; GRCh38 (hg38) at 280 and 42."
            ),
            "{error}"
        );
    }

    #[test]
    fn a_missing_chain_is_an_error_not_an_unlifted_conversion() {
        assert!(load_liftover_chain("hg19", "GRCh37").unwrap().is_none());
        assert!(load_liftover_chain("CHM13", "chm13").unwrap().is_none());
        let err = load_liftover_chain("GRCh37", "CHM13").err().unwrap();
        assert!(
            err.to_string().contains("cannot lift the input"),
            "unexpected: {err}"
        );
    }

    #[test]
    fn a_declared_build_skips_detection() {
        let mut config = config_with_default_gates();
        config.input_build = Some("GRCh37".into());
        let build = settle_build(&config, || panic!("the build was detected"));
        assert_eq!(build.unwrap().unwrap().detected_build, "GRCh37");
    }

    #[test]
    fn parse_error_gate_allows_a_few_bad_lines() {
        let config = config_with_default_gates();
        // 5 bad lines out of ~600k is well under the 50% ceiling.
        let summary = summary_with(600_000, 600_000, 5);
        assert!(enforce_clinical_safety_gates(&config, &summary).is_ok());
    }

    #[test]
    fn gates_are_tunable_to_accept_a_small_panel() {
        let mut config = config_with_default_gates();
        config.min_emitted_variants = 10;
        config.min_build_confidence = 0.0;
        let summary = summary_with(50, 50, 0);
        assert!(require_clear_build(&config, None).is_ok());
        assert!(enforce_clinical_safety_gates(&config, &summary).is_ok());
    }
}
