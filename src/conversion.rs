use crate::cli::Sex;
use crate::reference::{ParBoundaries, RCRS_LENGTH, canonical_key};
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
                    AlternativeAllele, Contig, Format, Info as InfoMap,
                    info::{Number, Type},
                },
            },
        },
    },
    variant::{
        io::Write as VariantRecordWrite,
        record::samples::keys::key as format_key,
        record::samples::series::value::genotype::Phasing,
        record_buf::{RecordBuf, Samples, samples::sample::Value},
    },
};
use rayon::prelude::*;

use thiserror::Error;
use time::{OffsetDateTime, macros::format_description};

use crate::{
    ConversionSummary,
    dtc::{self, Allele as DtcAllele, ReadError},
    external_sort::{RecordExternalSorter, RecordOrder, SortFormat},
    inference::{BuildDetectionResult, SexInference},
    input::{VariantFile, VariantFileSource, VariantSource},
    liftover::{ChainMap, ChainRegistry, LiftoverAdapter},
    plink::PlinkWriter,
    reference::{ReferenceError, ReferenceGenome},
    report::{
        BuildDetection, InputInfo, OutputInfo, PanelInfo, ReferenceInfo, RunReport, SampleInfo,
        format_name, sex_name,
    },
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
    pub sex: Option<Sex>,
    pub par_boundaries: Option<ParBoundaries>,
    pub standardize: bool,
    pub panel: Option<PathBuf>,
    /// Caller-asserted source build (e.g. "GRCh37", "GRCh38"). When `Some`,
    /// position-based build detection (`check_build`) is skipped entirely
    /// and the asserted value is treated as the detected build. When
    /// `None` (default), behavior is unchanged from prior releases.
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

    let build_detection = settle_build(config, || {
        if !is_dtc {
            crate::inference::detect_build_from_variant_file(&config.input, config.input_format)
        } else if records.is_empty() {
            Ok(None)
        } else {
            crate::inference::detect_build_from_dtc(&records).map(Some)
        }
    })?;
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

/// The caller's declared build, or else the detected one. `None` when nothing in the input can
/// tell, in which case the input is taken to be in the target build.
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

    tracing::info!("Detecting genome build using check_build (position-only)...");
    let detection = detect().map_err(|e| {
        anyhow!(
            "Build detection failed: {}. Refusing to assume input matches target ({})",
            e,
            config.assembly
        )
    })?;
    if detection.is_none() {
        tracing::warn!("No records available for build detection; skipping build inference");
    }
    Ok(detection.map(|detection| {
        tracing::info!("Detected input build: {}", detection.detected_build);
        BuildDetection {
            build_confidence: detection.build_confidence(),
            detected_build: detection.detected_build,
            hg19_match_rate: detection.hg19_match_rate,
            hg38_match_rate: detection.hg38_match_rate,
        }
    }))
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

/// Whether the input's mitochondrial positions are on the revised Cambridge sequence whatever it
/// calls the contig: always for arrays (no header), by contig length for a VCF.
fn mitochondrion_is_rcrs(input_header: Option<&vcf::Header>) -> bool {
    input_header.is_none_or(|header| {
        header.contigs().iter().any(|(name, contig)| {
            canonical_key(name) == "MT" && contig.length().map(|n| n as u64) == Some(RCRS_LENGTH)
        })
    })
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

    let input_header = if config.input_format.is_dtc_like() {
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

    let input_qc = input_header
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

    let header = build_header(&config, reference.as_ref(), input_header.as_ref())?;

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
        Box::new(source)
    };

    let needs_sort = liftover_chain.is_some() || config.standardize || config.panel.is_some();

    if let Some(chain) = liftover_chain {
        tracing::info!("Applying liftover adapter...");
        let target_reference = reference
            .clone()
            .context("liftover needs the target reference")?;
        source = Box::new(LiftoverAdapter::new(
            source,
            chain,
            target_reference,
            mitochondrion_is_rcrs(input_header.as_ref()),
        ));
    }

    let mut summary = crate::ConversionSummary::default();
    let ctx = ProcessingContext {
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

    // A detection that found nothing to go on has no confidence, which is not the same as a build
    // the caller declared.
    let build_confidence = build_detection
        .as_ref()
        .and_then(|d| d.build_confidence)
        .unwrap_or(0.0);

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

    enforce_clinical_safety_gates(&config, &summary, build_confidence)?;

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
/// 2. **Build confidence** — the coordinates match neither reference build
///    decisively, so silently assuming GRCh38 could score against the wrong
///    coordinates. Skipped when the caller asserted `--input-build`.
/// 3. **Minimum emitted variants** — a real genome/array yields tens of
///    thousands of variant sites; a handful (or zero) means empty/malformed
///    input or a mis-detected format.
fn enforce_clinical_safety_gates(
    config: &ConversionConfig,
    summary: &ConversionSummary,
    build_confidence: f64,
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

    // Gate 2: build confidence. A caller-asserted `--input-build` deliberately
    // bypasses it (the caller took responsibility), and an input without records
    // is left to gate 3, which says so.
    if config.input_build.is_none()
        && summary.total_records > 0
        && build_confidence < config.min_build_confidence
    {
        return Err(anyhow!(
            "could not confidently determine genome build (confidence {:.2} < {:.2}); the \
             coordinates match neither GRCh37 nor GRCh38 decisively. Refusing to silently \
             assume a build for clinical scoring. Re-run with an explicit --input-build, or \
             lower --min-build-confidence if you accept the risk.",
            build_confidence,
            config.min_build_confidence,
        ));
    }

    // Gate 3: minimum emitted variant records.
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
    /// What the input's own header says about it (strand prior, completeness).
    input_qc: crate::panel_apply::InputQcMeta,
}

/// Apply standardize + panel harmonization + normalize to a single record.
/// Returns Some(RecordBuf) if the record should be emitted, or None if filtered.
/// Updates `summary` counters for skips and standardization failures.
fn transform_record(
    record: RecordBuf,
    ctx: &ProcessingContext,
    summary: &mut crate::ConversionSummary,
    warned_unknown_chroms: &mut std::collections::HashSet<String>,
) -> Option<RecordBuf> {
    if ctx.input_qc.absent_hom_ref
        && let Some(panel_cell) = ctx.panel
    {
        let chrom = record.reference_sequence_name().to_string();
        let output_name = ctx
            .reference
            .and_then(|r| r.resolve_contig_name(&chrom))
            .map(str::to_string)
            .unwrap_or(chrom);
        if crate::panel_apply::take_block_record(&record, &mut panel_cell.lock(), &output_name) {
            return None;
        }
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
    if ctx.config.input_format.is_dtc_like()
        && !ctx.config.include_reference_sites
        && final_record.alternate_bases().as_ref().is_empty()
    {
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

    normalize_record(&mut final_record);
    summary.record_emission(!final_record.alternate_bases().as_ref().is_empty());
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

    if ctx.input_qc.absent_hom_ref {
        if let (Some(panel_cell), Some(sorter)) = (ctx.panel, sorter.as_mut()) {
            let mut panel = panel_cell.lock();
            crate::panel_apply::fill_absent_panel_records(&mut panel, |record| {
                summary.record_emission(true);
                sorter
                    .push(record)
                    .context("failed to spill filled panel records")
            })?;
        }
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
    into.unknown_chromosomes += delta.unknown_chromosomes;
    into.reference_failures += delta.reference_failures;
    into.invalid_genotypes += delta.invalid_genotypes;
    into.symbolic_allele_records += delta.symbolic_allele_records;
    into.parse_errors += delta.parse_errors;
    into.liftover_unmapped += delta.liftover_unmapped;
    into.liftover_ambiguous += delta.liftover_ambiguous;
    into.liftover_incompatible += delta.liftover_incompatible;
    into.liftover_straddled += delta.liftover_straddled;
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
    warned_unknown_chroms: &mut std::collections::HashSet<String>,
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

    let mut builder = RecordBuf::builder()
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
    use assert_fs::prelude::*;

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
        assert!(enforce_clinical_safety_gates(&config, &summary, 0.98).is_ok());
    }

    #[test]
    fn gate_rejects_empty_output() {
        let config = config_with_default_gates();
        // Zero emitted variants (empty / header-only input).
        let summary = summary_with(0, 0, 0);
        let err = enforce_clinical_safety_gates(&config, &summary, 0.98).unwrap_err();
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
        let err = enforce_clinical_safety_gates(&config, &summary, 0.98).unwrap_err();
        assert!(err.to_string().contains("emitted 12 variant records"));
    }

    #[test]
    fn gate_rejects_high_parse_error_ratio() {
        let config = config_with_default_gates();
        // 900 of 1000 lines unparseable (binary garbage / wrong-format CSV).
        // Even with enough variants, the parse-error gate must fire first.
        let summary = summary_with(2_000, 100, 900);
        let err = enforce_clinical_safety_gates(&config, &summary, 0.98).unwrap_err();
        assert!(
            err.to_string().contains("failed to parse"),
            "unexpected: {err}"
        );
    }

    #[test]
    fn gate_rejects_low_build_confidence() {
        let config = config_with_default_gates();
        let summary = summary_with(600_000, 600_000, 0);
        // Coordinates match neither build decisively (≈ tie).
        let err = enforce_clinical_safety_gates(&config, &summary, 0.50).unwrap_err();
        assert!(
            err.to_string()
                .contains("could not confidently determine genome build"),
            "unexpected: {err}"
        );
    }

    #[test]
    fn gate_rejects_a_build_detection_that_matched_neither_build() {
        let config = config_with_default_gates();
        let summary = summary_with(600_000, 600_000, 0);
        let err = enforce_clinical_safety_gates(&config, &summary, 0.0).unwrap_err();
        assert!(
            err.to_string()
                .contains("could not confidently determine genome build"),
            "unexpected: {err}"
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
    fn build_confidence_gate_is_bypassed_by_explicit_input_build() {
        let mut config = config_with_default_gates();
        config.input_build = Some("GRCh37".into());
        let summary = summary_with(600_000, 600_000, 0);
        // Low confidence is ignored because the caller asserted the build.
        assert!(enforce_clinical_safety_gates(&config, &summary, 0.10).is_ok());
    }

    #[test]
    fn parse_error_gate_allows_a_few_bad_lines() {
        let config = config_with_default_gates();
        // 5 bad lines out of ~600k is well under the 50% ceiling.
        let summary = summary_with(600_000, 600_000, 5);
        assert!(enforce_clinical_safety_gates(&config, &summary, 0.98).is_ok());
    }

    #[test]
    fn gates_are_tunable_to_accept_a_small_panel() {
        let mut config = config_with_default_gates();
        config.min_emitted_variants = 10;
        config.min_build_confidence = 0.0;
        let summary = summary_with(50, 50, 0);
        assert!(enforce_clinical_safety_gates(&config, &summary, 0.51).is_ok());
    }
}
