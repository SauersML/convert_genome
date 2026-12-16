//! Automatic inference of genome build and sample sex.
//!
//! The build comes from comparing bases with GRCh37 and GRCh38, the sex from the `infer_sex` crate.

use std::path::Path;

use anyhow::{Context, Result};
use noodles::vcf::variant::record_buf::samples::sample::Value;
use noodles::{bcf, vcf};

use crate::cli::Sex;
use crate::dtc::{self, Allele, Record as DtcRecord};
use crate::input::InputFormat;
use crate::reference::{ReferenceError, canonical_key};
use crate::smart_reader;
use crate::source_ref::{complement, load_source_reference};

/// Sites compared with both builds; the match rates settle long before this many.
const BUILD_DETECTION_SITES: usize = 1000;

/// Matches credited to each build up front, so that a few sites cannot look decisive.
const PRIOR_MATCHES: f64 = 50.0;

/// Sites at which a build has the input's base as written, and on the opposite strand.
#[derive(Debug, Clone, Copy, Default)]
pub struct StrandMatches {
    pub plus: usize,
    pub minus: usize,
}

#[derive(Debug, Clone)]
pub struct BuildDetectionResult {
    pub detected_build: String,
    /// Percentage of the sites at which the build has the input's base, on its better strand.
    pub hg19_match_rate: f64,
    pub hg38_match_rate: f64,
    pub sites: usize,
    pub hg19_matches: StrandMatches,
    pub hg38_matches: StrandMatches,
}

impl BuildDetectionResult {
    /// The detected build's share of the matches with either build, from 0.5 for a tie towards 1.
    pub fn build_confidence(&self) -> f64 {
        let matches = |build: StrandMatches| build.plus.max(build.minus) as f64 + PRIOR_MATCHES;
        let hg19 = matches(self.hg19_matches);
        let hg38 = matches(self.hg38_matches);
        hg19.max(hg38) / (hg19 + hg38)
    }
}

/// The input does not show whether its positions are GRCh37 or GRCh38. Callers add how their users
/// name the build.
#[derive(Debug, thiserror::Error)]
#[error(
    "Could not tell which version of the human genome (its build) this file uses. {} Nothing was \
     converted, because the wrong build gives wrong results. If you know the build, name it: the \
     company that made the file usually states it, often in the file's first lines.",
    finding(.0.as_ref())
)]
pub struct UnclearBuild(pub Option<BuildDetectionResult>);

fn finding(detection: Option<&BuildDetectionResult>) -> String {
    let Some(detection) = detection else {
        return "It has no calls that could show it.".to_string();
    };
    let (hg19, hg38) = (detection.hg19_matches, detection.hg38_matches);
    format!(
        "Of {} positions checked, GRCh37 (hg19) has the file's letters at {} as written and at {} \
         on the opposite strand; GRCh38 (hg38) at {} and {}. To be sure, one build has to match \
         clearly better, over at least a few dozen positions.",
        detection.sites, hg19.plus, hg19.minus, hg38.plus, hg38.minus
    )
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
    use infer_sex::{
        Chromosome, DecisionThresholds, GenomeBuild, InferenceConfig, InferredSex,
        PlatformDefinition, SexInferenceAccumulator, VariantInfo,
    };

    let genome_build = if build.contains("37") || build.to_lowercase().contains("hg19") {
        GenomeBuild::Build37
    } else {
        GenomeBuild::Build38
    };

    // Count attempted loci by chromosome type
    let mut n_autosomes = 0u64;
    let mut n_y_nonpar = 0u64;

    let constants = genome_build.algorithm_constants();

    for rec in records {
        let chrom = classify_chromosome(&rec.chromosome);
        match chrom {
            Chromosome::Autosome => n_autosomes += 1,
            Chromosome::Y => {
                if constants.is_in_y_non_par(rec.position) {
                    n_y_nonpar += 1;
                }
            }
            Chromosome::X => {}
        }
    }

    // Need at least some autosomal variants
    if n_autosomes == 0 {
        anyhow::bail!("No autosomal variants found - cannot infer sex");
    }

    let config = InferenceConfig {
        build: genome_build,
        platform: PlatformDefinition {
            n_attempted_autosomes: n_autosomes,
            n_attempted_y_nonpar: n_y_nonpar.max(1), // Avoid division by zero
        },
        thresholds: Some(DecisionThresholds::default()),
    };

    let mut acc = SexInferenceAccumulator::new(config);

    for rec in records {
        if rec.is_missing() {
            continue;
        }

        let chrom = classify_chromosome(&rec.chromosome);
        let is_het = is_heterozygous(&rec.genotype);

        acc.process_variant(&VariantInfo {
            chrom,
            pos: rec.position,
            is_heterozygous: is_het,
        });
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

    let sex = match result.final_call {
        InferredSex::Male => Sex::Male,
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

/// Compare bases (contig, position, base) with both builds.
///
/// Each build is scored on its better strand. A minus-strand file has its own build's bases only
/// once they are complemented, and would otherwise look like the wrong build, which has the
/// same base at a quarter of the sites by chance.
fn detect_build_from_sites(sites: &[(String, u64, char)]) -> Result<Option<BuildDetectionResult>> {
    if sites.is_empty() {
        return Ok(None);
    }

    let matches_with = |build: &str| -> Result<StrandMatches> {
        let reference = load_source_reference(build)?;
        let mut matches = StrandMatches::default();
        for (chrom, position, base) in sites {
            match reference.base(chrom, *position) {
                Ok(expected) => {
                    matches.plus += usize::from(expected == *base);
                    matches.minus += usize::from(complement(expected) == *base);
                }
                Err(
                    ReferenceError::UnknownContig { .. }
                    | ReferenceError::PositionOutOfBounds { .. },
                ) => {}
                Err(error) => return Err(error.into()),
            }
        }
        Ok(matches)
    };
    let hg19_matches = matches_with("GRCh37")?;
    let hg38_matches = matches_with("GRCh38")?;
    let rate = |build: StrandMatches| {
        100.0 * build.plus.max(build.minus) as f64 / sites.len() as f64
    };
    let hg19_match_rate = rate(hg19_matches);
    let hg38_match_rate = rate(hg38_matches);
    tracing::info!(
        "Build detection: {} sites, hg19={hg19_match_rate:.1}%, hg38={hg38_match_rate:.1}%",
        sites.len()
    );

    let detected_build = if hg19_match_rate > hg38_match_rate {
        "GRCh37"
    } else {
        "GRCh38"
    };
    Ok(Some(BuildDetectionResult {
        detected_build: detected_build.to_string(),
        hg19_match_rate,
        hg38_match_rate,
        sites: sites.len(),
        hg19_matches,
        hg38_matches,
    }))
}

/// Detect the build of a VCF file from the REF bases of its SNVs outside the mitochondrion.
pub fn detect_build_from_vcf(vcf_path: &Path) -> Result<Option<BuildDetectionResult>> {
    let reader = smart_reader::open_input(vcf_path)
        .with_context(|| format!("failed to open input {}", vcf_path.display()))?;
    let mut vcf_reader = vcf::io::Reader::new(reader);
    let header = vcf_reader.read_header()?;

    let mut sites = Vec::new();

    for result in vcf_reader.record_bufs(&header) {
        let record = match result {
            Ok(record) => record,
            Err(e) => {
                tracing::warn!("failed to read VCF record: {}", e);
                continue;
            }
        };

        if sites.len() >= BUILD_DETECTION_SITES {
            break;
        }

        let chrom = record.reference_sequence_name().to_uppercase();
        if matches!(chrom.as_str(), "MT" | "CHRM") {
            continue;
        }

        let pos = match record.variant_start().map(|p| usize::from(p) as u64) {
            Some(pos) if pos > 0 => pos,
            _ => continue,
        };

        let ref_base = record.reference_bases().to_ascii_uppercase();
        if ref_base.len() != 1 {
            continue;
        }
        let base = ref_base.chars().next().unwrap();
        if !matches!(base, 'A' | 'C' | 'G' | 'T') {
            continue;
        }

        sites.push((record.reference_sequence_name().to_string(), pos, base));
    }

    detect_build_from_sites(&sites)
}

pub fn detect_build_from_bcf(bcf_path: &Path) -> Result<Option<BuildDetectionResult>> {
    let reader = smart_reader::open_input(bcf_path)
        .with_context(|| format!("failed to open input {}", bcf_path.display()))?;
    let mut bcf_reader = bcf::io::Reader::from(reader);
    let header = bcf_reader.read_header()?;

    let mut sites = Vec::new();

    for result in bcf_reader.record_bufs(&header) {
        let record = match result {
            Ok(record) => record,
            Err(e) => {
                tracing::warn!("failed to read BCF record: {}", e);
                continue;
            }
        };

        if sites.len() >= BUILD_DETECTION_SITES {
            break;
        }

        let chrom = record.reference_sequence_name().to_uppercase();
        if matches!(chrom.as_str(), "MT" | "CHRM") {
            continue;
        }

        let pos = match record.variant_start().map(|p| usize::from(p) as u64) {
            Some(pos) if pos > 0 => pos,
            _ => continue,
        };

        let ref_base = record.reference_bases().to_ascii_uppercase();
        if ref_base.len() != 1 {
            continue;
        }
        let base = ref_base.chars().next().unwrap();
        if !matches!(base, 'A' | 'C' | 'G' | 'T') {
            continue;
        }

        sites.push((record.reference_sequence_name().to_string(), pos, base));
    }

    detect_build_from_sites(&sites)
}

pub fn detect_build_from_variant_file(
    path: &Path,
    format: InputFormat,
) -> Result<Option<BuildDetectionResult>> {
    match format {
        InputFormat::Vcf => detect_build_from_vcf(path),
        InputFormat::Bcf => detect_build_from_bcf(path),
        _ => anyhow::bail!("Build detection requires VCF or BCF input"),
    }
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
    use infer_sex::{
        DecisionThresholds, GenomeBuild, InferenceConfig, PlatformDefinition,
        SexInferenceAccumulator, VariantInfo,
    };

    let genome_build = if build.contains("37") || build.to_lowercase().contains("hg19") {
        GenomeBuild::Build37
    } else {
        GenomeBuild::Build38
    };

    let mut n_autosomes = 0u64;
    let mut n_y_nonpar = 0u64;
    let constants = genome_build.algorithm_constants();

    let mut pending_variants: Vec<VariantInfo> = Vec::new();

    let mut process_record = |record: &noodles::vcf::variant::RecordBuf| {
        let chrom_name = record.reference_sequence_name().to_string();
        let chrom = classify_chromosome(&chrom_name);
        let pos = match record.variant_start().map(|p| usize::from(p) as u64) {
            Some(p) if p > 0 => p,
            _ => return,
        };

        match chrom {
            infer_sex::Chromosome::Autosome => n_autosomes += 1,
            infer_sex::Chromosome::Y => {
                if constants.is_in_y_non_par(pos) {
                    n_y_nonpar += 1;
                }
            }
            infer_sex::Chromosome::X => {}
        }

        if let Some(is_het) = first_sample_is_heterozygous(record) {
            pending_variants.push(VariantInfo {
                chrom,
                pos,
                is_heterozygous: is_het,
            });
        }
    };

    match format {
        InputFormat::Vcf => {
            let reader = smart_reader::open_input(path)
                .with_context(|| format!("failed to open input {}", path.display()))?;
            let mut vcf_reader = vcf::io::Reader::new(reader);
            let header = vcf_reader.read_header()?;
            for result in vcf_reader.record_bufs(&header) {
                match result {
                    Ok(record) => process_record(&record),
                    Err(e) => tracing::warn!("failed to read VCF record for sex inference: {}", e),
                }
            }
        }
        InputFormat::Bcf => {
            let reader = smart_reader::open_input(path)
                .with_context(|| format!("failed to open input {}", path.display()))?;
            let mut bcf_reader = bcf::io::Reader::from(reader);
            let header = bcf_reader.read_header()?;
            for result in bcf_reader.record_bufs(&header) {
                match result {
                    Ok(record) => process_record(&record),
                    Err(e) => tracing::warn!("failed to read BCF record for sex inference: {}", e),
                }
            }
        }
        _ => anyhow::bail!("Sex inference from variant files requires VCF or BCF input"),
    }

    if n_autosomes == 0 {
        anyhow::bail!("No autosomal variants found - cannot infer sex");
    }

    let config = InferenceConfig {
        build: genome_build,
        platform: PlatformDefinition {
            n_attempted_autosomes: n_autosomes,
            n_attempted_y_nonpar: n_y_nonpar.max(1),
        },
        thresholds: Some(DecisionThresholds::default()),
    };

    let mut acc = SexInferenceAccumulator::new(config);
    for variant in &pending_variants {
        acc.process_variant(variant);
    }

    let result = acc
        .finish()
        .map_err(|e| anyhow::anyhow!("Sex inference failed: {:?}", e))?;

    tracing::info!(
        "Variant-file sex inference: {:?} (Y density: {:?}, X/auto ratio: {:?})",
        result.final_call,
        result.report.y_genome_density,
        result.report.x_autosome_het_ratio
    );

    let sex = match result.final_call {
        infer_sex::InferredSex::Male => Sex::Male,
        infer_sex::InferredSex::Female => Sex::Female,
        infer_sex::InferredSex::Indeterminate => Sex::Unknown,
    };
    Ok(SexInference {
        sex,
        composite_sex_index: result.report.composite_sex_index,
        y_genome_density: result.report.y_genome_density,
        x_autosome_het_ratio: result.report.x_autosome_het_ratio,
    })
}

/// Detect the build of DTC records from their homozygous calls, most of which are the reference
/// base. A heterozygous call does not say which of its bases that is, and the mitochondrial
/// sequence is the same in both builds.
pub fn detect_build_from_dtc(records: &[DtcRecord]) -> Result<BuildDetectionResult> {
    let sites: Vec<_> = records
        .iter()
        .filter(|record| canonical_key(&record.chromosome) != "MT")
        .filter_map(|record| {
            let base = homozygous_base(&record.genotype)?;
            Some((record.chromosome.clone(), record.position, base))
        })
        .take(BUILD_DETECTION_SITES)
        .collect();
    detect_build_from_sites(&sites)?.ok_or_else(|| UnclearBuild(None).into())
}

fn homozygous_base(genotype: &str) -> Option<char> {
    let alleles = dtc::parse_genotype(genotype);
    let [Allele::Base(first), Allele::Base(second)] = alleles.as_slice() else {
        return None;
    };
    let base = first.chars().next()?.to_ascii_uppercase();
    let is_homozygous = first.len() == 1 && first.eq_ignore_ascii_case(second);
    (is_homozygous && matches!(base, 'A' | 'C' | 'G' | 'T')).then_some(base)
}

/// Classify chromosome string into Chromosome enum for infer_sex.
fn classify_chromosome(chrom: &str) -> infer_sex::Chromosome {
    let normalized = chrom
        .trim()
        .to_uppercase()
        .trim_start_matches("CHR")
        .to_string();

    match normalized.as_str() {
        "X" | "23" | "25" | "PAR" | "PSEUDOAUTOSOMAL" => infer_sex::Chromosome::X,
        "Y" | "24" => infer_sex::Chromosome::Y,
        "1" | "2" | "3" | "4" | "5" | "6" | "7" | "8" | "9" | "10" | "11" | "12" | "13" | "14"
        | "15" | "16" | "17" | "18" | "19" | "20" | "21" | "22" => infer_sex::Chromosome::Autosome,
        "M" | "MT" | "MITO" | "MITOCHONDRIAL" | "26" => infer_sex::Chromosome::Autosome,
        _ => infer_sex::Chromosome::Autosome, // Treat unknown as autosome (conservative)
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
    fn a_build_is_clear_only_with_a_margin_over_enough_sites() {
        let confidence = |plus, minus, hg38, sites| {
            BuildDetectionResult {
                detected_build: "GRCh37".to_string(),
                hg19_match_rate: 0.0,
                hg38_match_rate: 0.0,
                sites,
                hg19_matches: StrandMatches { plus, minus },
                hg38_matches: StrandMatches {
                    plus: hg38,
                    minus: hg38,
                },
            }
            .build_confidence()
        };
        let clear = crate::conversion::DEFAULT_MIN_BUILD_CONFIDENCE;
        // An array's homozygous calls, and the same rates over a handful of sites.
        assert!(confidence(850, 50, 280, 1000) > 0.7);
        assert!(confidence(50, 850, 280, 1000) > 0.7);
        assert!(confidence(34, 2, 11, 40) > clear);
        assert!(confidence(5, 0, 1, 5) < clear);
        assert!(confidence(300, 290, 270, 1000) < clear);
        assert_eq!(confidence(0, 0, 0, 1000), 0.5);
    }
}
