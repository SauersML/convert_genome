use crate::changed_sites::{ChangedSites, REFCHANGED_KEY};
use crate::cli::Sex;
use crate::reference::{ParBoundaries, RCRS_LENGTH, UCSC_HG19_CHRM_LENGTH, canonical_key};
use std::{collections::HashSet, fs, io, path::PathBuf, sync::Arc};

use anyhow::{Context, Result, anyhow};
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
    panel_apply::{apply_panel, join_split_lines},
    plink::PlinkWriter,
    reference::{ReferenceError, ReferenceGenome},
    report::{
        BuildDetection, InputInfo, OutputInfo, PanelInfo, ReferenceInfo, RunReport, SampleInfo,
        format_name, sex_name,
    },
    source_ref::{InferredStrand, StrandInferenceError, canonical_build, load_source_reference},
    vcf_utils::remap_sample_genotypes,
};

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
    /// With fewer variant records than this, [`convert_dtc_file`] returns an error.
    pub min_emitted_variants: usize,
    /// The confidence, from 0 to 1, that a detected build needs.
    pub min_build_confidence: f64,
    /// The share of input lines that may be unreadable.
    pub max_parse_error_ratio: f64,
}

impl ConversionConfig {
    /// A conversion to a GRCh38 VCF that detects the input's format, build and sex, with the
    /// defaults of the command line.
    pub fn new(input: PathBuf, output: PathBuf) -> Self {
        Self {
            input_format: crate::input::InputFormat::Auto,
            input_origin: input.display().to_string(),
            input,
            reference_fasta: None,
            reference_origin: None,
            reference_fai: None,
            reference_fai_origin: None,
            output,
            output_dir: None,
            output_format: OutputFormat::Vcf,
            sample_id: "sample".to_string(),
            assembly: "GRCh38".to_string(),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: None,
            par_boundaries: ParBoundaries::new("GRCh38"),
            standardize: false,
            panel: None,
            input_build: None,
            min_emitted_variants: DEFAULT_MIN_EMITTED_VARIANTS,
            min_build_confidence: DEFAULT_MIN_BUILD_CONFIDENCE,
            max_parse_error_ratio: DEFAULT_MAX_PARSE_ERROR_RATIO,
        }
    }
}

/// Errors raised while converting an individual record.
#[derive(Debug, Error)]
pub enum RecordConversionError {
    #[error("reference lookup failed for {chromosome}:{position}: {source}")]
    Reference {
        chromosome: String,
        position: u64,
        #[source]
        source: ReferenceError,
    },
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
        crate::vcf_utils::write_bcf_record(self, header, record)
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
        if let Some(n) = gs_reader.num_samples()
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
    results
        // The conversion pass warns about malformed lines and counts them.
        .filter(|result| !matches!(result, Err(e) if !e.is_read_failure()))
        .collect::<Result<_, _>>()
        .context("the input could not be read to its end")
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
pub fn convert_dtc_file(mut config: ConversionConfig) -> Result<ConversionSummary> {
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

    // The reference, the inferences, the header and the source all depend on the format.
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

    let panel = padded_panel.as_ref().map(|panel| panel.lock());
    if let Some(qc) = panel.as_ref().map(|panel| &panel.qc) {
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

    let path_text = |path: &Option<PathBuf>| {
        path.as_ref()
            .map(|path| path.display().to_string())
            .unwrap_or_default()
    };
    let report = RunReport {
        version: env!("CARGO_PKG_VERSION").to_string(),
        timestamp: OffsetDateTime::now_utc()
            .format(&time::format_description::well_known::Rfc3339)
            .unwrap_or_else(|_| "unknown".to_string()),
        input: InputInfo {
            path: config.input.display().to_string(),
            format: format_name(config.input_format),
            origin: config.input_origin.clone(),
        },
        output: OutputInfo {
            path: config.output.display().to_string(),
            format: format_name(config.output_format),
        },
        reference: ReferenceInfo {
            path: path_text(&config.reference_fasta),
            origin: config.reference_origin.clone().unwrap_or_default(),
            assembly: config.assembly.clone(),
        },
        standardize: config.standardize,
        panel: panel.as_ref().map(|panel| PanelInfo {
            path: path_text(&config.panel),
            total_sites: panel.total_site_count(),
            modified_sites: panel.modified_site_count(),
            novel_sites: panel.novel_site_count(),
        }),
        sample: SampleInfo {
            id: config.sample_id.clone(),
            sex: sex_name(config.sex),
            sex_inferred,
            sex_confidence: sex_evidence.as_ref().and_then(|e| e.composite_sex_index),
            y_genome_density: sex_evidence.as_ref().and_then(|e| e.y_genome_density),
            x_autosome_het_ratio: sex_evidence.as_ref().and_then(|e| e.x_autosome_het_ratio),
        },
        build_detection,
        statistics: summary.clone(),
        panel_qc: panel.as_ref().map(|panel| panel.qc.clone()),
    };
    if let Err(e) = report.write(&config.output) {
        tracing::warn!("Failed to write run report: {}", e);
    }

    enforce_clinical_safety_gates(&config, &summary)?;

    Ok(summary)
}

/// Refuse output that a scorer should not trust: most lines could not be read, so the input is
/// probably in another format, or far fewer variants came out than a genome or an array holds.
fn enforce_clinical_safety_gates(
    config: &ConversionConfig,
    summary: &ConversionSummary,
) -> Result<()> {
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

/// Whether the output leaves out this record, which names no ALT.
///
/// An array source drops these itself, except when its records are lifted: only
/// the target reference tells which of them are homozygous reference.
fn is_unwanted(record: &RecordBuf, ctx: &ProcessingContext) -> bool {
    !ctx.config.include_reference_sites
        && (ctx.config.input_format.is_dtc_like()
            || matches!(ctx.config.output_format, OutputFormat::Plink))
        && record.alternate_bases().as_ref().is_empty()
}

/// Everything that happens to a record before the panel sees it. None if it is dropped.
/// Updates `summary` counters for skips and standardization failures.
fn prepare_record(
    mut record: RecordBuf,
    ctx: &ProcessingContext,
    summary: &mut crate::ConversionSummary,
    warned_unknown_chroms: &mut HashSet<String>,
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

    let record = if ctx.config.standardize {
        match standardize_record(
            &record,
            ctx.reference
                .expect("a reference is opened whenever records are standardized"),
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

    // The panel has to see every record of a complete call set: a site it isn't told
    // about counts as homozygous reference, also when its genotype is missing.
    if !ctx.input_qc.absent_hom_ref && is_unwanted(&record, ctx) {
        summary.skipped_reference_sites += 1;
        return None;
    }
    Some(record)
}

/// Put the prepared records of one position on the panel's alleles.
fn place_on_panel(records: Vec<RecordBuf>, ctx: &ProcessingContext) -> Vec<RecordBuf> {
    let Some(panel) = ctx.panel else {
        return records;
    };
    let mut panel = panel.lock();
    let is_padded = ctx.config.output_dir.is_some();
    join_split_lines(records, ctx.header)
        .into_iter()
        .flat_map(|record| apply_panel(record, &mut panel, ctx.header, &ctx.input_qc, is_padded))
        .collect()
}

/// Normalize and count a record. None if the output leaves it out.
fn finish_record(
    mut final_record: RecordBuf,
    ctx: &ProcessingContext,
    summary: &mut crate::ConversionSummary,
) -> Option<RecordBuf> {
    if is_unwanted(&final_record, ctx) {
        summary.skipped_reference_sites += 1;
        return None;
    }

    let mut has_failed = false;
    for filter in failed_filters(&final_record) {
        has_failed = true;
        *summary.failed_filters.entry(filter.clone()).or_default() += 1;
    }
    summary.failed_filter_records += usize::from(has_failed);
    normalize_record(&mut final_record);
    if ctx.is_lifted && final_record.info().get(REFCHANGED_KEY).is_some() {
        summary.changed_reference_records += 1;
    } else {
        summary.record_emission(!final_record.alternate_bases().as_ref().is_empty());
    }
    Some(final_record)
}

/// Records in memory at once in a parallel run, besides those the sorter holds.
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
    let mut sorter = ctx.needs_sort.then(|| {
        let order = ctx
            .reference
            .map_or(RecordOrder::Natural, RecordOrder::from_reference);
        let format = match ctx.config.output_format {
            OutputFormat::Bcf => SortFormat::Bcf,
            OutputFormat::Vcf | OutputFormat::Plink => SortFormat::Vcf,
        };
        RecordExternalSorter::new(ctx.header.clone(), format, order)
    });
    // Records only depend on each other through what the panel collects, and the sorter restores
    // the order that a parallel run loses.
    let parallel = rayon::current_num_threads() > 1
        && ctx.panel.is_none()
        && sorter.is_some()
        && !matches!(ctx.config.output_format, OutputFormat::Bcf);
    let mut emit = |record: RecordBuf| match &mut sorter {
        Some(sorter) => sorter
            .push(record)
            .context("failed to spill sorted records"),
        None => writer
            .write_variant(ctx.header, &record)
            .context("failed to write variant record"),
    };

    if parallel {
        loop {
            let batch: Vec<RecordBuf> = std::iter::from_fn(|| source.next_variant(summary))
                .take(TRANSFORM_BATCH_SIZE)
                .collect::<io::Result<_>>()
                .context(LOST_RECORDS)?;
            if batch.is_empty() {
                break;
            }
            let transformed: Vec<_> = batch
                .into_par_iter()
                .map(|record| {
                    let mut counts = crate::ConversionSummary::default();
                    let record = prepare_record(record, &ctx, &mut counts, &mut HashSet::new())
                        .and_then(|record| finish_record(record, &ctx, &mut counts));
                    (record, counts)
                })
                .collect();
            for (record, counts) in transformed {
                merge_summary(summary, &counts);
                if let Some(record) = record {
                    emit(record)?;
                }
            }
        }
    } else {
        let mut warned_unknown_chroms = HashSet::new();
        // The panel sees all records of a position at once.
        let mut position: Vec<RecordBuf> = Vec::new();
        loop {
            let next = source.next_variant(summary);
            let is_end = next.is_none();
            let next = next.transpose().context(LOST_RECORDS)?.and_then(|record| {
                prepare_record(record, &ctx, summary, &mut warned_unknown_chroms)
            });
            let is_same = position.first().zip(next.as_ref()).is_some_and(|(first, next)| {
                first.variant_start() == next.variant_start()
                    && first.reference_sequence_name() == next.reference_sequence_name()
            });
            if is_end || (next.is_some() && !is_same) {
                for record in place_on_panel(std::mem::take(&mut position), &ctx) {
                    if let Some(record) = finish_record(record, &ctx, summary) {
                        emit(record)?;
                    }
                }
            }
            position.extend(next);
            if is_end {
                break;
            }
        }
    }

    if ctx.input_qc.covers_absent_sites()
        && let Some(panel) = ctx.panel
    {
        crate::panel_apply::fill_absent_panel_records(
            &mut panel.lock(),
            ctx.input_qc.absent_hom_ref,
            ctx.reference,
            |record| {
                summary.record_emission(true);
                emit(record)
            },
        )?;
    }

    if let Some(sorter) = sorter {
        let sorted = sorter
            .finish()
            .context("failed to finalize external sorter")?;
        for record in sorted {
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

/// Give a record the types and missing values that VCF 4.5 and BCF writers accept.
fn normalize_record(record: &mut RecordBuf) {
    use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
    // A site's MQ is a Float since VCF 4.3; a sample's, below, is an Integer.
    if let Some(Some(quality)) = record.info_mut().get_mut("MQ")
        && let InfoValue::Integer(n) = quality
    {
        *quality = InfoValue::Float(*n as f32);
    }

    let keys = record.samples().keys().clone();
    let names = keys.as_ref();
    if names.is_empty() {
        return;
    }
    let mut samples: Vec<Vec<Option<Value>>> = record
        .samples()
        .values()
        .map(|sample| {
            let field =
                |(i, name): (usize, &String)| match sample.values().get(i).cloned().flatten()? {
                    Value::String(text) if text.is_empty() => None,
                    Value::Genotype(genotype) => Some(Value::String(genotype_to_string(&genotype))),
                    Value::Float(quality) if name == "MQ" => Some(Value::Integer(quality as i32)),
                    value => Some(value),
                };
            names.iter().enumerate().map(field).collect()
        })
        .collect();
    if samples.is_empty() {
        samples.push(vec![None; names.len()]);
    }
    if let Some(gt) = keys.as_ref().get_index_of(format_key::GENOTYPE) {
        for sample in &mut samples {
            // A BCF writer refuses an absent genotype.
            sample[gt].get_or_insert_with(|| Value::String(".".to_string()));
        }
    }
    *record.samples_mut() = Samples::new(keys, samples);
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
    let without_call = |(name, value): (&String, &Option<Value>)| match (name.as_str(), value) {
        ("DS" | "HDS" | "GP", _) => None,
        (format_key::GENOTYPE, Some(Value::Genotype(genotype))) => {
            Some(missing_like(&genotype_to_string(genotype)))
        }
        (format_key::GENOTYPE, Some(Value::String(genotype))) => Some(missing_like(genotype)),
        _ => value.clone(),
    };
    let samples = record
        .samples()
        .values()
        .map(|sample| {
            if !chosen(sample.values()) {
                return sample.values().to_vec();
            }
            let fields = keys.as_ref().iter().zip(sample.values());
            fields.map(without_call).collect()
        })
        .collect();
    *record.samples_mut() = Samples::new(keys, samples);
}

/// Set reference calls without data to missing, and say whether there were any. They have a depth
/// of 0, as in a joint call where only other people had reads. A dosage or probabilities of its own
/// protect such a call, because it was imputed. Probabilities that are all 0 mean no data too.
///
/// GP says none of this if it is phred-scaled, as DRAGEN writes it: 0 is certain there.
pub(crate) fn set_calls_without_reads_missing(record: &mut RecordBuf, has_phred_gp: bool) -> bool {
    let keys = record.samples().keys().as_ref();
    let index = |name: &str| keys.get_index_of(name);
    let Some(genotype) = index(format_key::GENOTYPE) else {
        return false;
    };
    let [depth, dosage, probabilities] = ["DP", "DS", "GP"].map(index);
    let probabilities = probabilities.filter(|_| !has_phred_gp);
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
        // Without an ALT there is one genotype, and one number for it.
        let is_all_zero =
            field(probabilities).is_some_and(|gp| is_zero(gp) && numbers(gp).len() > 1);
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

/// `0|12` as `.|.`
fn missing_like(genotype: &str) -> Value {
    let separators = genotype.chars().filter(|c| matches!(c, '/' | '|'));
    Value::String(separators.fold(".".to_string(), |text, separator| {
        format!("{text}{separator}.")
    }))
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

/// The GT string of `alleles`, or the first of them that is neither REF nor one of `alt_bases`.
pub fn format_genotype(
    alleles: &[DtcAllele],
    reference_base: char,
    alt_bases: &[String],
) -> Result<String, String> {
    if alleles.is_empty() {
        return Err(String::new());
    }
    let codes: Vec<String> = alleles
        .iter()
        .map(|allele| {
            let name = match allele {
                DtcAllele::Missing => return Ok(".".to_string()),
                DtcAllele::Base(base) if *base == reference_base.to_string() => {
                    return Ok("0".to_string());
                }
                DtcAllele::Base(base) => base.as_str(),
                DtcAllele::Deletion => "DEL",
                DtcAllele::Insertion => "INS",
            };
            match alt_bases.iter().position(|alt| alt == name) {
                Some(index) => Ok((index + 1).to_string()),
                None => Err(name.to_string()),
            }
        })
        .collect::<Result<_, _>>()?;
    Ok(codes.join("/"))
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
    let upper = chrom.to_ascii_uppercase();
    let name = upper.strip_prefix("CHR").unwrap_or(&upper);
    match (name, sex) {
        ("MT" | "M", _) | ("Y", Sex::Unknown) => Ploidy::Haploid,
        ("Y", Sex::Female) => Ploidy::Zero,
        ("X" | "Y", Sex::Male) if !boundaries.is_some_and(|b| b.is_par(name, pos)) => {
            Ploidy::Haploid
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
    warned_unknown_chroms: &mut HashSet<String>,
) -> Result<Option<RecordBuf>, RecordConversionError> {
    use noodles::vcf::variant::record_buf::{AlternateBases, Ids};

    let chrom = record.reference_sequence_name();
    let Some(chrom) = reference.resolve_contig_name(chrom) else {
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
    };
    let pos = record.variant_start().map_or(0, usize::from) as u64;
    let reference_base = match reference.base(chrom, pos) {
        Ok(base) => base.to_string(),
        Err(source) => {
            tracing::warn!("reference lookup failed at {chrom}:{pos}: {source}");
            return Err(RecordConversionError::Reference {
                chromosome: chrom.to_string(),
                position: pos,
                source,
            });
        }
    };

    let mut ref_bases = record.reference_bases().to_uppercase();
    let mut alts = record.alternate_bases().as_ref().to_vec();
    let mut samples = record.samples().clone();
    if ref_bases.len() == 1 && ref_bases != reference_base {
        // An indel's ALT holds the bases next to REF, so it means nothing after REF is replaced.
        if alts.iter().any(|a| a.len() > 1 && !a.starts_with('<')) {
            tracing::warn!(
                "Indel REF mismatch at {chrom}:{pos}: input REF={ref_bases} but reference={reference_base}. Skipping."
            );
            summary.reference_failures += 1;
            return Ok(None);
        }

        if let Some(swapped) = alts.iter().position(|a| *a == reference_base) {
            // REF becomes the first ALT, in place of the ALT that is the reference base.
            let mapping = (0..=alts.len())
                .map(|old| match old {
                    0 => (old, 1),
                    _ if old == swapped + 1 => (old, 0),
                    _ if old <= swapped => (old, old + 1),
                    _ => (old, old),
                })
                .collect();
            samples = remap_sample_genotypes(&samples, &mapping);
            alts.remove(swapped);
            alts.insert(0, ref_bases);
            ref_bases = reference_base;
        } else {
            tracing::warn!(
                "cannot polarize alleles at {chrom}:{pos}: REF={ref_bases} but reference={reference_base}, ALTs={alts:?}"
            );
        }
    } else if ref_bases != reference_base {
        // A longer REF has to match over its whole length.
        let matches_reference = ref_bases
            .chars()
            .zip(pos..)
            .all(|(base, at)| base == 'N' || reference.base(chrom, at).is_ok_and(|b| b == base));
        if !matches_reference {
            tracing::warn!(
                "Indel REF mismatch at {chrom}:{pos}: input REF={ref_bases} is not the reference sequence. Skipping."
            );
            summary.reference_failures += 1;
            return Ok(None);
        }
    }

    // Haploid calls were enforced by the source for arrays; a VCF or BCF keeps its own ploidy.
    let sex = config.sex.unwrap_or(Sex::Unknown);
    if determine_ploidy(chrom, pos, sex, config.par_boundaries.as_ref()) == Ploidy::Zero {
        return Ok(None);
    }
    let Some(start) = record.variant_start() else {
        return Ok(None);
    };

    let ids = if record.ids().as_ref().is_empty() {
        let alt_text = if alts.is_empty() {
            ".".to_string()
        } else {
            alts.join(",")
        };
        Ids::from_iter([format!("{chrom}:{pos}:{ref_bases}:{alt_text}")])
    } else {
        record.ids().clone()
    };

    // INFO is about the input's alleles, except for the mark of a record that lifting added.
    let mark = record.info().get(REFCHANGED_KEY);
    let mark = mark.map(|value| (REFCHANGED_KEY.to_string(), value.cloned()));
    let mut builder = RecordBuf::builder()
        .set_info(mark.into_iter().collect())
        .set_reference_sequence_name(chrom)
        .set_variant_start(start)
        .set_ids(ids)
        .set_reference_bases(ref_bases)
        .set_alternate_bases(AlternateBases::from(alts))
        .set_filters(record.filters().clone())
        .set_samples(samples);
    if let Some(qual) = record.quality_score() {
        builder = builder.set_quality_score(qual);
    }
    Ok(Some(builder.build()))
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
    use noodles::vcf::header::record::value::map::format::{Number as FmtNumber, Type as FmtType};

    let mut formats = vec![
        ("GQ", FmtType::Integer, "Genotype Quality"),
        ("DP", FmtType::Integer, "Read Depth"),
        (
            "MIN_DP",
            FmtType::Integer,
            "Minimum DP observed within the GVCF block",
        ),
    ];
    if matches!(config.input_format, crate::input::InputFormat::GenomeStudio) {
        // The fields of `input::ARRAY_METRIC_KEYS`, described in Illumina's terms.
        formats.extend([
            (
                "BAF",
                FmtType::Float,
                "B Allele Frequency (Illumina GenomeStudio)",
            ),
            ("LRR", FmtType::Float, "Log R Ratio (Illumina GenomeStudio)"),
            ("IGC", FmtType::Float, "Illumina GenCall confidence score"),
            (
                "GTS",
                FmtType::Float,
                "Illumina GenTrain cluster-quality score",
            ),
        ]);
    }
    // A sample's MQ is an Integer in VCF 4.5; a site's, below, is a Float since VCF 4.3.
    formats.push(("MQ", FmtType::Integer, "RMS mapping quality"));

    let mut builder = vcf::Header::builder()
        .set_file_format(FileFormat::new(4, 5))
        .add_format(
            format_key::GENOTYPE,
            Map::<Format>::from(format_key::GENOTYPE),
        );
    for (id, ty, description) in formats {
        let format = Map::<Format>::new(FmtNumber::Count(1), ty, description);
        builder = builder.add_format(id, format);
    }
    builder = builder
        .add_alternative_allele("DEL", Map::<AlternativeAllele>::new("Deletion"))
        .add_alternative_allele("INS", Map::<AlternativeAllele>::new("Insertion"));
    for (id, count, ty, description) in [
        ("IMPRECISE", 0, Type::Flag, "Imprecise structural variation"),
        ("SVTYPE", 1, Type::String, "Type of structural variation"),
        ("MQ", 1, Type::Float, "RMS mapping quality"),
    ] {
        builder = builder.add_info(
            id,
            Map::<InfoMap>::new(Number::Count(count), ty, description),
        );
    }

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
            let entry = header.formats_mut().entry(id.clone());
            entry.or_insert_with(|| format.clone());
        }
        for (id, info) in input_header.infos() {
            let entry = header.infos_mut().entry(id.clone());
            entry.or_insert_with(|| info.clone());
        }
        // Standardized records take the reference's names, and others keep the input's.
        if !config.standardize {
            for (name, contig) in input_header.contigs() {
                let entry = header.contigs_mut().entry(name.clone());
                entry.or_insert_with(|| contig.clone());
            }
        }
        for (id, filter) in input_header.filters() {
            let entry = header.filters_mut().entry(id.clone());
            entry.or_insert_with(|| filter.clone());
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

    let reference_uri = match (&config.reference_origin, &config.reference_fasta) {
        (Some(origin), _) if origin.contains("://") => origin.clone(),
        (_, Some(fasta)) => format!("file://{}", fasta.display()),
        _ => "none".to_string(),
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
            input_format: crate::input::InputFormat::Dtc,
            reference_fasta: Some(ref_path.clone()),
            ..ConversionConfig::new(PathBuf::from("dummy.txt"), PathBuf::from("out.vcf"))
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
            input_format: crate::input::InputFormat::Dtc,
            reference_fasta: Some(fasta_path.path().to_path_buf()),
            ..ConversionConfig::new(PathBuf::from("input.txt"), PathBuf::from("out.vcf"))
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
            input_format: crate::input::InputFormat::Bcf,
            output_format: OutputFormat::Bcf,
            ..ConversionConfig::new(PathBuf::from("input.bcf"), PathBuf::from("out.bcf"))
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

    /// The safety gates at the production defaults. The gates do no I/O, so the paths are dummies.
    fn config_with_default_gates() -> ConversionConfig {
        ConversionConfig::new(PathBuf::from("dummy.txt"), PathBuf::from("out.vcf"))
    }

    fn summary_with(
        variant_records: usize,
        total: usize,
        parse_errors: usize,
    ) -> ConversionSummary {
        ConversionSummary {
            variant_records,
            total_records: total,
            parse_errors,
            ..Default::default()
        }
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
                "Of 1000 positions checked where the two builds differ, GRCh37 (hg19) has the \
                 file's letters at 41 as written and at 281 on the opposite strand; GRCh38 (hg38) \
                 at 280 and 42."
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
