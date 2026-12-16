use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow};
use clap::Parser;
use tracing_subscriber::{EnvFilter, fmt};
use url::Url;

use crate::{
    ConversionConfig, ConversionSummary, OutputFormat, convert_dtc_file,
    inference::UnclearBuild,
    input::InputFormat,
    remote::{self, RemoteResource},
};

#[derive(Debug, Clone, Copy, Eq, PartialEq, clap::ValueEnum)]
pub enum Sex {
    Male,
    Female,
    Unknown,
}

#[derive(Debug, Parser)]
#[command(author, version, about = "Convert DTC genotype text files to VCF or BCF", long_about = None)]
struct Cli {
    /// Input DTC genotype file (23andMe, LivingDNA, etc.)
    #[arg(value_name = "INPUT")]
    input: PathBuf,

    /// Input file format (auto-detected if not specified)
    #[arg(long, value_enum, default_value_t = InputFormat::Auto)]
    input_format: InputFormat,

    /// Reference genome FASTA (GRCh38). If omitted, a known reference is downloaded as needed.
    #[arg(long, value_name = "REFERENCE")]
    reference: Option<PathBuf>,

    /// Output VCF or BCF path (mutually exclusive with --output-dir)
    #[arg(value_name = "OUTPUT", conflicts_with = "output_dir")]
    output: Option<PathBuf>,

    /// Output directory (always produces genotypes.vcf; also panel.vcf when --panel is set)
    #[arg(long, value_name = "DIR", conflicts_with = "output")]
    output_dir: Option<PathBuf>,

    /// Output file format
    #[arg(long, value_enum, default_value_t = OutputFormat::Vcf)]
    format: OutputFormat,

    /// Optional explicit FASTA index (.fai) path
    #[arg(long, value_name = "FAI")]
    reference_fai: Option<PathBuf>,

    /// Reference panel VCF/BCF for allele harmonization (Beagle compatibility)
    #[arg(long, value_name = "FILE")]
    panel: Option<PathBuf>,

    /// Sample identifier to embed in the VCF header
    #[arg(long, value_name = "SAMPLE")]
    sample: Option<String>,

    /// Target build for the output (embedded in metadata)
    #[arg(long = "output-build", default_value = "GRCh38")]
    assembly: String,

    /// Build of the input (e.g. GRCh37, GRCh38), used as given instead of
    /// detecting it.
    #[arg(long, value_name = "BUILD")]
    input_build: Option<String>,

    /// When set, omit reference-only sites from the output
    #[arg(long)]
    variants_only: bool,

    /// Write genotypes whose FILTER is neither PASS nor "." as missing. They are
    /// used otherwise.
    #[arg(long)]
    set_failed_calls_missing: bool,

    /// Take the alleles of an array file as they are written, also if its markers are on both
    /// strands. Those on the minus strand come out with the wrong bases, so this is only for
    /// files whose strand is settled marker by marker afterwards.
    #[arg(long)]
    alleles_as_written: bool,

    /// Standardize/normalize the input file without format conversion.
    /// Performs: chromosome naming normalization, allele polarization against
    /// reference, sex chromosome ploidy enforcement, and sorting.
    #[arg(long)]
    standardize: bool,

    /// Logging verbosity (e.g. error, warn, info, debug)
    #[arg(long, default_value = "info")]
    log_level: String,

    /// Sex of the sample (auto-detected if not specified)
    #[arg(long, value_enum)]
    sex: Option<Sex>,

    /// Clinical-safety floor: fail (nonzero exit) if fewer than this many
    /// variant records are emitted. Guards against empty / malformed /
    /// unparseable inputs silently producing a near-empty result that flows
    /// into downstream scoring. Lower it only if a small panel is expected.
    #[arg(long, value_name = "N", default_value_t = crate::conversion::DEFAULT_MIN_EMITTED_VARIANTS)]
    min_emitted_variants: usize,

    /// Clinical-safety floor: minimum auto-detected build confidence (0..=1)
    /// required to proceed. Below this the input matches neither GRCh37 nor
    /// GRCh38 decisively and the run fails rather than silently assuming a
    /// build. Bypass detection entirely with --input-build.
    #[arg(long, value_name = "C", default_value_t = crate::conversion::DEFAULT_MIN_BUILD_CONFIDENCE)]
    min_build_confidence: f64,

    /// Clinical-safety ceiling: fail if more than this fraction (0..=1) of
    /// input lines cannot be parsed. Guards against the wrong file format
    /// (e.g. binary data or a non-genome CSV) being read as a sparse genome.
    #[arg(long, value_name = "R", default_value_t = crate::conversion::DEFAULT_MAX_PARSE_ERROR_RATIO)]
    max_parse_error_ratio: f64,
}

pub fn run() -> Result<()> {
    let cli = Cli::parse();
    init_logging(&cli.log_level)?;

    // Validate output arguments
    let output = match (&cli.output, &cli.output_dir) {
        (Some(output), None) => output.clone(),
        (None, Some(dir)) => {
            // Directory mode - create output directory and use genotypes.vcf as output
            std::fs::create_dir_all(dir)
                .with_context(|| format!("failed to create output directory: {}", dir.display()))?;
            dir.join("genotypes.vcf")
        }
        (None, None) => {
            anyhow::bail!("Either --output or --output-dir is required");
        }
        _ => unreachable!(), // conflicts_with handles other cases
    };

    let sample_id = cli
        .sample
        .clone()
        .or_else(|| derive_sample_name(&cli.input))
        .unwrap_or_else(|| String::from("sample"));

    let mut resources = ResourceManager::new();
    let input_origin = cli.input.to_string_lossy().to_string();
    let reference_origin = cli
        .reference
        .as_ref()
        .map(|path| path.to_string_lossy().to_string());
    let reference_fai_origin = cli
        .reference_fai
        .as_ref()
        .map(|path| path.to_string_lossy().to_string());

    let resolved_input = resources.resolve(&cli.input)?;
    if cli.reference.is_none() && cli.reference_fai.is_some() {
        anyhow::bail!("--reference-fai requires --reference");
    }

    let resolved_reference = match &cli.reference {
        Some(path) => Some(resources.resolve(path)?),
        None => None,
    };
    let resolved_reference_fai = match &cli.reference_fai {
        Some(path) => Some(resources.resolve(path)?),
        None => None,
    };

    // Resolve panel if provided
    let resolved_panel = match &cli.panel {
        Some(path) => Some(resources.resolve(path)?),
        None => None,
    };

    let input_format = if matches!(cli.input_format, InputFormat::Auto) {
        InputFormat::detect(&resolved_input)
    } else {
        cli.input_format
    };

    let config = ConversionConfig {
        input: resolved_input,
        input_format,
        input_origin,
        reference_fasta: resolved_reference,
        reference_origin,
        reference_fai: resolved_reference_fai,
        reference_fai_origin,
        output: output.clone(),
        output_dir: cli.output_dir.clone(),
        output_format: cli.format,
        sample_id,
        assembly: cli.assembly.clone(),
        include_reference_sites: !cli.variants_only,
        set_failed_calls_missing: cli.set_failed_calls_missing,
        alleles_as_written: cli.alleles_as_written,
        sex: cli.sex,
        par_boundaries: crate::reference::ParBoundaries::new(&cli.assembly),
        standardize: cli.standardize,
        panel: resolved_panel,
        input_build: cli.input_build.clone(),
        min_emitted_variants: cli.min_emitted_variants,
        min_build_confidence: cli.min_build_confidence,
        max_parse_error_ratio: cli.max_parse_error_ratio,
    };

    let summary = convert_dtc_file(config).map_err(|error| {
        if error.is::<UnclearBuild>() {
            anyhow!(
                "{error} Use --input-build GRCh37 or --input-build GRCh38, or lower \
                 --min-build-confidence to accept the better match."
            )
        } else {
            error
        }
    })?;
    print_summary(&summary);
    if summary.failed_filter_records > 0 {
        let names: Vec<_> = summary
            .failed_filters
            .iter()
            .map(|(filter, count)| format!("{filter}: {count}"))
            .collect();
        println!(
            "{} of the records written had failed a filter ({}). Their genotypes were {}.",
            summary.failed_filter_records,
            names.join(", "),
            if cli.set_failed_calls_missing {
                "set to missing"
            } else {
                "used; --set-failed-calls-missing makes them missing"
            }
        );
    }

    Ok(())
}

fn init_logging(level: &str) -> Result<()> {
    let filter = EnvFilter::try_new(level).unwrap_or_else(|_| EnvFilter::new("info"));
    fmt()
        .with_env_filter(filter)
        .with_target(false)
        .try_init()
        .ok();
    Ok(())
}

fn derive_sample_name(path: &Path) -> Option<String> {
    if let Some(raw) = path.to_str()
        && raw.contains("://")
        && let Ok(url) = Url::parse(raw)
    {
        return url
            .path_segments()
            .and_then(|mut segments| segments.next_back())
            .filter(|segment| !segment.is_empty())
            .map(|segment| segment.replace('.', "_"));
    }

    path.file_stem()
        .map(|s| s.to_string_lossy().replace('.', "_"))
        .filter(|s| !s.is_empty())
}

struct ResourceManager {
    remotes: Vec<RemoteResource>,
}

impl ResourceManager {
    fn new() -> Self {
        Self {
            remotes: Vec::new(),
        }
    }

    fn resolve<P>(&mut self, path: P) -> Result<PathBuf>
    where
        P: AsRef<Path>,
    {
        let path = path.as_ref();
        let raw = path.to_string_lossy();
        if let Some(url) = parse_url(&raw) {
            let resource = remote::fetch_remote_resource(&url)
                .with_context(|| format!("failed to fetch {url}"))?;
            let local_path = resource.local_path().to_path_buf();
            self.remotes.push(resource);
            Ok(local_path)
        } else {
            Ok(path.to_path_buf())
        }
    }
}

fn parse_url(raw: &str) -> Option<Url> {
    if raw.contains("://") {
        Url::parse(raw).ok()
    } else {
        None
    }
}

fn print_summary(summary: &ConversionSummary) {
    println!(
        "Processed {total} records; emitted {emitted} ({variants} variants, {references} reference).",
        total = summary.total_records,
        emitted = summary.emitted_records,
        variants = summary.variant_records,
        references = summary.reference_records,
    );

    if summary.skipped_reference_sites > 0 {
        println!(
            "Skipped {skipped} reference-only sites due to --variants-only.",
            skipped = summary.skipped_reference_sites
        );
    }

    if summary.missing_genotype_records > 0 {
        println!(
            "Encountered {count} sites with missing genotypes.",
            count = summary.missing_genotype_records
        );
    }

    if summary.symbolic_allele_records > 0 {
        println!(
            "Skipped {count} indel-like genotypes (represented as symbolic alleles).",
            count = summary.symbolic_allele_records
        );
    }

    if summary.unknown_chromosomes > 0
        || summary.reference_failures > 0
        || summary.invalid_genotypes > 0
    {
        println!(
            "Warnings: {chrom} unknown chromosomes, {ref_err} reference lookup failures, {invalid} invalid genotypes.",
            chrom = summary.unknown_chromosomes,
            ref_err = summary.reference_failures,
            invalid = summary.invalid_genotypes
        );
    }

    let not_lifted = summary.liftover_unmapped
        + summary.liftover_ambiguous
        + summary.liftover_incompatible
        + summary.liftover_straddled
        + summary.liftover_contig_missing;
    if not_lifted > 0 {
        println!(
            "Dropped {not_lifted} records in liftover: {unmapped} unmapped, {ambiguous} ambiguous, {incompatible} incompatible with the target reference, {straddled} unsupported or split across segments, {contig} on contigs the reference lacks.",
            unmapped = summary.liftover_unmapped,
            ambiguous = summary.liftover_ambiguous,
            incompatible = summary.liftover_incompatible,
            straddled = summary.liftover_straddled,
            contig = summary.liftover_contig_missing,
        );
    }

    if summary.changed_reference_records > 0 {
        println!(
            "Added {count} records, marked REFCHANGED, where the builds have different bases and the input has no record.",
            count = summary.changed_reference_records
        );
    }

    if summary.parse_errors > 0 {
        println!(
            "Ignored {count} malformed input lines.",
            count = summary.parse_errors
        );
    }

    if summary.calls_without_reads > 0 {
        println!(
            "Read {count} reference calls as missing: a depth of 0, or a GP of only zeros, means that there was no data.",
            count = summary.calls_without_reads
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[test]
    fn parses_output_without_reference_positional() {
        let cli = Cli::parse_from(["convert_genome", "input.txt", "output.vcf"]);
        assert_eq!(cli.input, PathBuf::from("input.txt"));
        assert_eq!(cli.reference, None);
        assert_eq!(cli.output, Some(PathBuf::from("output.vcf")));
    }

    #[test]
    fn parses_explicit_reference_flag() {
        let cli = Cli::parse_from([
            "convert_genome",
            "input.txt",
            "--reference",
            "ref.fa",
            "output.vcf",
        ]);
        assert_eq!(cli.reference, Some(PathBuf::from("ref.fa")));
        assert_eq!(cli.output, Some(PathBuf::from("output.vcf")));
    }

    #[test]
    fn parses_output_dir_without_reference() {
        let cli = Cli::parse_from([
            "convert_genome",
            "--output-dir",
            "out",
            "input.vcf.gz",
            "--panel",
            "panel.bcf",
            "--standardize",
            "--output-build",
            "GRCh38",
        ]);

        assert_eq!(cli.input, PathBuf::from("input.vcf.gz"));
        assert_eq!(cli.reference, None);
        assert_eq!(cli.output_dir, Some(PathBuf::from("out")));
        assert_eq!(cli.panel, Some(PathBuf::from("panel.bcf")));
        assert!(cli.standardize);
        assert_eq!(cli.assembly, "GRCh38");
    }

    #[test]
    fn input_build_is_optional_and_defaults_to_none() {
        let cli = Cli::parse_from(["convert_genome", "input.vcf.gz", "output.vcf"]);
        assert_eq!(cli.input_build, None);
    }

    #[test]
    fn parses_input_build_flag() {
        let cli = Cli::parse_from([
            "convert_genome",
            "input.vcf.gz",
            "output.vcf",
            "--input-build",
            "GRCh38",
        ]);
        assert_eq!(cli.input_build.as_deref(), Some("GRCh38"));
    }

    #[test]
    fn parses_output_build_flag() {
        let cli = Cli::parse_from([
            "convert_genome",
            "input.vcf.gz",
            "output.vcf",
            "--output-build",
            "GRCh37",
        ]);
        assert_eq!(cli.assembly, "GRCh37");
    }

    #[test]
    fn assembly_flag_is_rejected() {
        // Clean break: --assembly is no longer accepted as of 0.2.0.
        // Callers must use --output-build instead.
        let result = Cli::try_parse_from([
            "convert_genome",
            "input.vcf.gz",
            "output.vcf",
            "--assembly",
            "GRCh37",
        ]);
        assert!(result.is_err(), "--assembly should no longer be accepted");
    }
}
