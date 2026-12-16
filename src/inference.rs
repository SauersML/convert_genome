//! Automatic inference of genome build and sample sex.
//!
//! The build comes from comparing bases with GRCh37 and GRCh38, the sex from the `infer_sex` crate.

use std::io;
use std::path::Path;

use anyhow::Result;
use infer_sex::{
    Chromosome, DecisionThresholds, GenomeBuild, InferenceConfig, InferredSex, PlatformDefinition,
    SexInferenceAccumulator, VariantInfo,
};
use noodles::vcf::variant::record_buf::samples::sample::Value;

use crate::cli::Sex;
use crate::dtc::{self, Allele, Record as DtcRecord};
use crate::harmonize::complement;
use crate::input::{InputFormat, VariantFile};
use crate::reference::{ReferenceError, canonical_key};
use crate::source_ref::{canonical_build, load_source_reference};

/// Telling sites compared; the match rates settle long before this many.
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
    /// Compared sites. All of them read differently in the two builds.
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
        "Of {} positions checked where the two builds differ, GRCh37 (hg19) has the file's \
         letters at {} as written and at {} on the opposite strand; GRCh38 (hg38) at {} and {}. \
         To be sure, one build has to match clearly better, over at least a few dozen positions.",
        detection.sites, hg19.plus, hg19.minus, hg38.plus, hg38.minus
    )
}

/// Sex call plus the metrics the `infer_sex` library computed to make it.
///
/// The conversion report carries them as a confidence and the raw evidence.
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

/// Infer the sex, with its evidence, from array records.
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

/// How often each build has the input's base, over the sites that tell the two apart.
///
/// Both builds have long stretches in common, where any file fits both: the first 39.6 Mb of
/// chromosome 9, for one.
///
/// Each build is scored on its better strand. A minus-strand file has its own build's bases only
/// once they are complemented, and would otherwise look like the wrong build.
struct BuildEvidence {
    /// GRCh37 and GRCh38.
    references: [ReferenceGenome; 2],
    matches: [StrandMatches; 2],
    sites: usize,
}

impl BuildEvidence {
    fn new() -> Result<Self> {
        Ok(Self {
            references: [
                load_source_reference("GRCh37")?,
                load_source_reference("GRCh38")?,
            ],
            matches: Default::default(),
            sites: 0,
        })
    }

    /// Whether more sites are needed after this one.
    fn add(&mut self, chrom: &str, position: u64, base: char) -> Result<bool, ReferenceError> {
        let mut expected = [None; 2];
        for (expected, reference) in expected.iter_mut().zip(&self.references) {
            *expected = match reference.base(chrom, position) {
                Ok(base) => Some(base),
                Err(
                    ReferenceError::UnknownContig { .. }
                    | ReferenceError::PositionOutOfBounds { .. },
                ) => None,
                Err(error) => return Err(error),
            };
        }
        if expected[0] != expected[1] {
            self.sites += 1;
            for (matches, expected) in self.matches.iter_mut().zip(expected) {
                matches.plus += usize::from(expected == Some(base));
                matches.minus += usize::from(expected.map(complement) == Some(base));
            }
        }
        Ok(self.sites < BUILD_DETECTION_SITES)
    }

    /// `None` without any telling site.
    fn result(self) -> Option<BuildDetectionResult> {
        let Self { matches, sites, .. } = self;
        if sites == 0 {
            return None;
        }
        let [hg19_match_rate, hg38_match_rate] =
            matches.map(|build| 100.0 * build.plus.max(build.minus) as f64 / sites as f64);
        tracing::info!(
            "Build detection: {sites} sites that differ, hg19={hg19_match_rate:.1}%, \
             hg38={hg38_match_rate:.1}%"
        );
        let detected_build = if hg19_match_rate > hg38_match_rate {
            "GRCh37"
        } else {
            "GRCh38"
        };
        let [hg19_matches, hg38_matches] = matches;
        Some(BuildDetectionResult {
            detected_build: detected_build.to_string(),
            hg19_match_rate,
            hg38_match_rate,
            sites,
            hg19_matches,
            hg38_matches,
        })
    }
}

/// Detect the build of a VCF or BCF from the REF bases of its SNVs outside the mitochondrion.
///
/// Returns `None` when none of them lies where the two builds differ.
pub fn detect_build_from_variant_file(
    path: &Path,
    format: InputFormat,
) -> Result<Option<BuildDetectionResult>> {
    let mut evidence = BuildEvidence::new()?;
    VariantFile::open(path, format)?.for_each(|record| {
        let chrom = record.reference_sequence_name();
        if let Some(start) = record.variant_start()
            && let [base] = record.reference_bases().to_ascii_uppercase().as_bytes()
            && b"ACGT".contains(base)
            && canonical_key(chrom) != "MT"
        {
            return evidence
                .add(chrom, usize::from(start) as u64, char::from(*base))
                .map_err(io::Error::other);
        }
        Ok(true)
    })?;
    Ok(evidence.result())
}

/// Infer the sex, with its evidence, from the first sample of a VCF or BCF.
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

/// Detect the build of DTC records from their homozygous calls, most of which are the reference
/// base. A heterozygous call does not say which of its bases that is, and the mitochondrial
/// sequence is the same in both builds.
pub fn detect_build_from_dtc(records: &[DtcRecord]) -> Result<BuildDetectionResult> {
    let mut evidence = BuildEvidence::new()?;
    for record in records {
        if let [Allele::Base(a), Allele::Base(b)] = &dtc::parse_genotype(&record.genotype)[..]
            && a == b
            && let [base] = a.as_bytes()
            && canonical_key(&record.chromosome) != "MT"
            && !evidence.add(&record.chromosome, record.position, char::from(*base))?
        {
            break;
        }
    }
    evidence.result().ok_or_else(|| UnclearBuild(None).into())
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
    match dtc::parse_genotype(genotype).as_slice() {
        [Allele::Missing, _] | [_, Allele::Missing] => false,
        [a, b] => a != b,
        _ => false,
    }
}

/// `None` when the record has no call. Readers give a GT as a parsed genotype.
fn first_sample_is_heterozygous(record: &noodles::vcf::variant::RecordBuf) -> Option<bool> {
    let samples = record.samples();
    let gt_index = samples.keys().as_ref().get_index_of("GT")?;
    let sample = samples.values().next()?;
    let Some(Some(Value::Genotype(genotype))) = sample.values().get(gt_index) else {
        return None;
    };
    let called: Vec<usize> = genotype
        .as_ref()
        .iter()
        .filter_map(|allele| allele.position())
        .collect();
    match called[..] {
        [] => None,
        [_] => Some(false),
        [a, b, ..] => Some(a != b),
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

        let sex = infer_sex_detail_from_records(&records, "GRCh38")
            .unwrap()
            .sex;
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
            infer_sex_detail_from_records(&sex_records(x_is_diploid, Some(y)), "GRCh37")
                .unwrap()
                .sex
        };
        assert_eq!(sex(true, "0/0"), Sex::Female);
        assert_eq!(sex(true, "--"), Sex::Female);
        assert_eq!(sex(false, "A/A"), Sex::Male);
    }

    #[test]
    fn a_file_without_y_sites_is_female_only_when_x_is_diploid() {
        let sex = |x_is_diploid| {
            infer_sex_detail_from_records(&sex_records(x_is_diploid, None), "GRCh37")
                .unwrap()
                .sex
        };
        assert_eq!(sex(true), Sex::Female);
        assert_eq!(sex(false), Sex::Unknown);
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
