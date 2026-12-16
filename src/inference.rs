//! Automatic inference of genome build and sample sex.
//!
//! Uses external libraries:
//! - `check_build` for genome build detection (hg19 vs hg38)
//! - `infer_sex` for biological sex inference from variant data

use std::path::Path;

use anyhow::Result;
use infer_sex::{
    Chromosome, DecisionThresholds, GenomeBuild, InferenceConfig, InferredSex, PlatformDefinition,
    SexInferenceAccumulator, VariantInfo,
};
use noodles::vcf::variant::record_buf::samples::sample::Value;

use crate::cli::Sex;
use crate::dtc::{self, Allele, Record as DtcRecord};
use crate::input::{InputFormat, VariantFile};
use crate::reference::canonical_key;
use crate::source_ref::canonical_build;

#[derive(Debug, Clone)]
pub struct BuildDetectionResult {
    pub detected_build: String,
    pub hg19_match_rate: f64,
    pub hg38_match_rate: f64,
}

impl BuildDetectionResult {
    /// A 0..=1 confidence in the `detected_build` call: the winning match rate
    /// divided by the sum of both, i.e. how decisively one build beats the
    /// other. Returns `None` when both rates are zero or non-finite (no
    /// informative sites), so callers can distinguish "no signal" from "tie".
    pub fn build_confidence(&self) -> Option<f64> {
        let hg19 = self.hg19_match_rate;
        let hg38 = self.hg38_match_rate;
        if !hg19.is_finite() || !hg38.is_finite() {
            return None;
        }
        let total = hg19 + hg38;
        if total <= 0.0 {
            return None;
        }
        Some(hg19.max(hg38) / total)
    }
}

/// Sex call plus the metrics the `infer_sex` library computed to make it.
///
/// The thresholded `sex` was previously the *only* thing returned from sex
/// inference; the underlying density/ratio/composite metrics were logged and
/// then discarded. This struct surfaces them so the conversion report can
/// carry a confidence and the raw evidence.
#[derive(Debug, Clone)]
pub struct SexInference {
    pub sex: Sex,
    /// `infer_sex`'s combined male/female discriminant (its single
    /// confidence-like statistic). `None` when there were too few informative
    /// loci to compute it.
    pub composite_sex_index: Option<f64>,
    pub y_genome_density: Option<f64>,
    pub x_autosome_het_ratio: Option<f64>,
}

/// Infer sex from DTC records.
///
/// This function processes DTC records and uses the infer_sex library
/// to determine biological sex based on X/Y chromosome variant patterns.
pub fn infer_sex_from_records(records: &[DtcRecord], build: &str) -> Result<Sex> {
    Ok(infer_sex_detail_from_records(records, build)?.sex)
}

/// Like [`infer_sex_from_records`] but returns the full [`SexInference`]
/// (call + composite index + density/ratio metrics) instead of just the call.
pub fn infer_sex_detail_from_records(records: &[DtcRecord], build: &str) -> Result<SexInference> {
    let mut evidence = SexEvidence::new(build);
    for rec in records {
        let is_het = (!rec.is_missing()).then(|| is_heterozygous(&rec.genotype));
        evidence.add(&rec.chromosome, rec.position, is_het);
    }
    evidence.call()
}

/// The X-to-autosome heterozygosity ratio from which a sample visibly has two X chromosomes. A
/// haploid X gives a ratio near 0, its few heterozygotes being miscalls.
const DIPLOID_X_HET_RATIO: f64 = 0.4;

/// The sites one sample was typed at, counted the way `infer_sex` needs them.
struct SexEvidence {
    build: GenomeBuild,
    n_autosomes: u64,
    n_y_nonpar: u64,
    calls: Vec<VariantInfo>,
}

impl SexEvidence {
    fn new(build: &str) -> Self {
        Self {
            build: match canonical_build(build) {
                Some("GRCh37") => GenomeBuild::Build37,
                _ => GenomeBuild::Build38,
            },
            n_autosomes: 0,
            n_y_nonpar: 0,
            calls: Vec::new(),
        }
    }

    /// Add a site; `is_heterozygous` is `None` when it was attempted but not called.
    fn add(&mut self, chrom: &str, pos: u64, is_heterozygous: Option<bool>) {
        let chrom = classify_chromosome(chrom);
        match chrom {
            Chromosome::Autosome => self.n_autosomes += 1,
            Chromosome::Y => {
                if self.build.algorithm_constants().is_in_y_non_par(pos) {
                    self.n_y_nonpar += 1;
                }
            }
            Chromosome::X => {}
        }
        if let Some(is_heterozygous) = is_heterozygous {
            self.calls.push(VariantInfo {
                chrom,
                pos,
                is_heterozygous,
            });
        }
    }

    fn call(self) -> Result<SexInference> {
        if self.n_autosomes == 0 {
            anyhow::bail!("No autosomal variants found - cannot infer sex");
        }

        let mut acc = SexInferenceAccumulator::new(InferenceConfig {
            build: self.build,
            platform: PlatformDefinition {
                n_attempted_autosomes: self.n_autosomes,
                n_attempted_y_nonpar: self.n_y_nonpar,
            },
            thresholds: Some(DecisionThresholds::default()),
        });
        for variant in &self.calls {
            acc.process_variant(variant);
        }
        let result = acc
            .finish()
            .map_err(|e| anyhow::anyhow!("Sex inference failed: {:?}", e))?;

        tracing::info!(
            "Sex inference: {:?} (Y density: {:?}, X/auto ratio: {:?})",
            result.final_call,
            result.report.y_genome_density,
            result.report.x_autosome_het_ratio
        );

        let x_is_diploid = result
            .report
            .x_autosome_het_ratio
            .is_some_and(|ratio| ratio >= DIPLOID_X_HET_RATIO);
        let sex = match result.final_call {
            InferredSex::Male => Sex::Male,
            // The library reads "no Y calls" as female even when the file has no Y sites at all,
            // as many exports do not. Then only a visibly diploid X says female.
            InferredSex::Female if self.n_y_nonpar == 0 && !x_is_diploid => Sex::Unknown,
            InferredSex::Female => Sex::Female,
            InferredSex::Indeterminate => Sex::Unknown,
        };
        Ok(SexInference {
            sex,
            composite_sex_index: result.report.composite_sex_index,
            y_genome_density: result.report.y_genome_density,
            x_autosome_het_ratio: result.report.x_autosome_het_ratio,
        })
    }
}

fn classify_build(detection: check_build::BuildResult) -> BuildDetectionResult {
    let detected_build = match detection.better_match() {
        Some(check_build::Reference::Hg19) => "GRCh37".to_string(),
        Some(check_build::Reference::Hg38) | None => "GRCh38".to_string(),
    };

    BuildDetectionResult {
        detected_build,
        hg19_match_rate: detection.hg19_match_rate,
        hg38_match_rate: detection.hg38_match_rate,
    }
}

fn detect_build_from_variants(
    variants: &[check_build::Variant],
) -> Result<Option<BuildDetectionResult>> {
    if variants.is_empty() {
        return Ok(None);
    }
    if variants.len() < 100 {
        tracing::warn!("Only {} variants for build detection", variants.len());
    }

    // Ensure we have cached references (downloads if needed, uses cache otherwise)
    let refs_dir = crate::source_ref::convert_genome_refs_dir()?;
    let hg19_path = refs_dir.join("hg19.fa");
    let hg38_path = refs_dir.join("hg38.fa");

    // Pre-cache both references if they don't exist
    // This downloads once and reuses forever
    if !hg19_path.exists() || !hg38_path.exists() {
        tracing::info!("Caching reference genomes for build detection");
        crate::source_ref::load_source_reference("GRCh37")?;
        crate::source_ref::load_source_reference("GRCh38")?;
    }

    // Call check_build with our cached paths - no downloads, no MD5 checks
    let result = check_build::detect_build_from_positions_with_refs(
        variants,
        hg19_path.to_string_lossy().as_ref(),
        hg38_path.to_string_lossy().as_ref(),
    )?;

    tracing::info!(
        "Build detection: hg19={:.1}%, hg38={:.1}%",
        result.hg19_match_rate,
        result.hg38_match_rate
    );

    Ok(Some(classify_build(result)))
}

/// Sites given to check_build; the match rates settle long before this many.
const MAX_BUILD_SITES: usize = 1000;

/// Build detection uses autosomes only: X, Y and MT are less reliable.
fn is_autosome(chrom: &str) -> bool {
    matches!(canonical_key(chrom).parse::<u8>(), Ok(1..=22))
}

/// Detect the genome build of a VCF or BCF by matching its REF bases against hg19 and hg38.
///
/// Returns `None` when the file has no autosomal single-base REF to look at.
pub fn detect_build_from_variant_file(
    path: &Path,
    format: InputFormat,
) -> Result<Option<BuildDetectionResult>> {
    let mut variants = Vec::with_capacity(MAX_BUILD_SITES);
    VariantFile::open(path, format)?.for_each(|record| {
        let ref_base = record.reference_bases().to_ascii_uppercase();
        if let Some(start) = record.variant_start()
            && is_autosome(record.reference_sequence_name())
            && matches!(ref_base.as_str(), "A" | "C" | "G" | "T")
        {
            variants.push(check_build::Variant {
                chrom: record.reference_sequence_name().to_string(),
                pos: usize::from(start) as u64,
                ref_base,
            });
        }
        Ok(variants.len() < MAX_BUILD_SITES)
    })?;
    detect_build_from_variants(&variants)
}

pub fn infer_sex_from_variant_file(path: &Path, format: InputFormat, build: &str) -> Result<Sex> {
    Ok(infer_sex_detail_from_variant_file(path, format, build)?.sex)
}

/// Like [`infer_sex_from_variant_file`] but returns the full [`SexInference`].
pub fn infer_sex_detail_from_variant_file(
    path: &Path,
    format: InputFormat,
    build: &str,
) -> Result<SexInference> {
    let mut evidence = SexEvidence::new(build);
    VariantFile::open(path, format)?.for_each(|record| {
        if let Some(start) = record.variant_start() {
            evidence.add(
                record.reference_sequence_name(),
                usize::from(start) as u64,
                first_sample_is_heterozygous(&record),
            );
        }
        Ok(true)
    })?;
    evidence.call()
}

/// Detect build from DTC records using check_build.
///
/// A homozygous call stands in for the reference base, which it usually is; a heterozygous one does
/// not say which of its alleles is the reference.
pub fn detect_build_from_dtc(records: &[DtcRecord]) -> Result<BuildDetectionResult> {
    let mut variants = Vec::with_capacity(MAX_BUILD_SITES);
    for rec in records
        .iter()
        .filter(|rec| is_autosome(&rec.chromosome))
        .take(5 * MAX_BUILD_SITES)
    {
        if variants.len() >= MAX_BUILD_SITES {
            break;
        }
        if let [Allele::Base(first), Allele::Base(second)] =
            dtc::parse_genotype(&rec.genotype).as_slice()
            && first == second
            && first.len() == 1
        {
            variants.push(check_build::Variant {
                chrom: rec.chromosome.clone(),
                pos: rec.position,
                ref_base: first.clone(),
            });
        }
    }

    detect_build_from_variants(&variants)?
        .ok_or_else(|| anyhow::anyhow!("No variants available for build detection"))
}

/// Classify chromosome string into Chromosome enum for infer_sex.
fn classify_chromosome(chrom: &str) -> Chromosome {
    match canonical_key(chrom).as_ref() {
        "X" | "PAR" | "PSEUDOAUTOSOMAL" => Chromosome::X,
        "Y" => Chromosome::Y,
        // Unknown contigs count as autosomes (conservative).
        _ => Chromosome::Autosome,
    }
}

/// Check if a genotype string represents a heterozygous call.
fn is_heterozygous(genotype: &str) -> bool {
    let alleles = dtc::parse_genotype(genotype);

    if alleles.len() != 2 {
        return false;
    }

    // Heterozygous if the two alleles are different (and neither is missing)
    match (&alleles[0], &alleles[1]) {
        (Allele::Base(a), Allele::Base(b)) => !a.eq_ignore_ascii_case(b),
        (Allele::Missing, _) | (_, Allele::Missing) => false,
        (a, b) => a != b,
    }
}

fn first_sample_is_heterozygous(record: &noodles::vcf::variant::RecordBuf) -> Option<bool> {
    let keys = record.samples().keys();
    let gt_index = keys.as_ref().iter().position(|k| k.as_str() == "GT")?;
    let mut samples = record.samples().values();
    let first_sample = samples.next()?;
    let value = first_sample.values().get(gt_index)?.as_ref()?;

    match value {
        Value::Genotype(genotype) => {
            let alleles = genotype.as_ref();
            if alleles.is_empty() {
                return None;
            }
            let observed: Vec<usize> = alleles.iter().filter_map(|a| a.position()).collect();
            if observed.is_empty() {
                return None;
            }
            if observed.len() == 1 {
                return Some(false);
            }
            Some(observed[0] != observed[1])
        }
        Value::String(genotype) => {
            let parts: Vec<&str> = genotype.split(['/', '|']).collect();
            if parts.is_empty() || parts.iter().any(|p| p.is_empty() || *p == ".") {
                return None;
            }
            if parts.len() == 1 {
                return Some(false);
            }
            Some(parts[0] != parts[1])
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_classify_chromosome() {
        assert_eq!(classify_chromosome("1"), infer_sex::Chromosome::Autosome);
        assert_eq!(
            classify_chromosome("chr22"),
            infer_sex::Chromosome::Autosome
        );
        assert_eq!(classify_chromosome("X"), infer_sex::Chromosome::X);
        assert_eq!(classify_chromosome("chrY"), infer_sex::Chromosome::Y);
        assert_eq!(classify_chromosome("23"), infer_sex::Chromosome::X);
        assert_eq!(classify_chromosome("24"), infer_sex::Chromosome::Y);
        assert_eq!(classify_chromosome("25"), infer_sex::Chromosome::X);
        assert_eq!(classify_chromosome("XY"), infer_sex::Chromosome::X);
        assert_eq!(classify_chromosome("26"), infer_sex::Chromosome::Autosome);
        assert_eq!(classify_chromosome("chrM"), infer_sex::Chromosome::Autosome);
    }

    #[test]
    fn test_is_heterozygous() {
        assert!(is_heterozygous("AG"));
        assert!(is_heterozygous("A/G"));
        assert!(!is_heterozygous("AA"));
        assert!(!is_heterozygous("--"));
        assert!(!is_heterozygous("A"));
    }

    #[test]
    fn test_infer_sex_indeterminate_without_sex_chromosomes() {
        let records = vec![
            DtcRecord {
                id: Some("rs1".to_string()),
                chromosome: "1".to_string(),
                position: 100,
                genotype: "AA".to_string(),
                metrics: None,
            },
            DtcRecord {
                id: Some("rs2".to_string()),
                chromosome: "2".to_string(),
                position: 200,
                genotype: "GG".to_string(),
                metrics: None,
            },
            DtcRecord {
                id: Some("rs3".to_string()),
                chromosome: "3".to_string(),
                position: 300,
                genotype: "TT".to_string(),
                metrics: None,
            },
        ];

        let sex = infer_sex_from_records(&records, "GRCh38").unwrap();
        assert_eq!(sex, Sex::Unknown);
    }

    /// 200 autosomal sites and 200 on X outside the pseudoautosomal regions, every
    /// fourth autosomal one heterozygous, plus 50 male-specific Y sites if asked for.
    fn sex_records(x_is_diploid: bool, y_genotype: Option<&str>) -> Vec<DtcRecord> {
        let record = |chromosome: &str, position: u64, genotype: &str| DtcRecord {
            id: None,
            chromosome: chromosome.to_string(),
            position,
            genotype: genotype.to_string(),
            metrics: None,
        };
        let call = |i: u64, may_be_het: bool| match may_be_het && i % 4 == 0 {
            true => "A/G",
            false => "A/A",
        };
        let mut records = Vec::new();
        for i in 0..200 {
            records.push(record("1", 1_000_000 + i, call(i, true)));
            records.push(record("23", 50_000_000 + i, call(i, x_is_diploid)));
        }
        if let Some(genotype) = y_genotype {
            for i in 0..50 {
                records.push(record("24", 15_000_000 + i, genotype));
            }
        }
        records
    }

    #[test]
    fn slash_separated_y_no_calls_are_not_y_calls() {
        // AncestryDNA writes a no-call as two zeros, read here as 0/0.
        let sex = |x_is_diploid, y| {
            infer_sex_from_records(&sex_records(x_is_diploid, Some(y)), "GRCh37").unwrap()
        };
        assert_eq!(sex(true, "0/0"), Sex::Female);
        assert_eq!(sex(true, "--"), Sex::Female);
        assert_eq!(sex(false, "A/A"), Sex::Male);
    }

    #[test]
    fn a_file_without_y_sites_is_female_only_when_x_is_diploid() {
        let sex = |x_is_diploid| {
            infer_sex_from_records(&sex_records(x_is_diploid, None), "GRCh37").unwrap()
        };
        assert_eq!(sex(true), Sex::Female);
        assert_eq!(sex(false), Sex::Unknown);
    }
}
