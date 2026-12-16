//! Structured run report for downstream tool consumption.
//!
//! Writes a JSON file alongside the output containing all metadata
//! about the conversion run: inferred sex, detected build, statistics, etc.

use serde::Serialize;
use std::path::Path;

use crate::ConversionSummary;
use crate::cli::Sex;

/// Complete report of a conversion run.
/// Serialized to JSON alongside the output file.
#[derive(Debug, Clone, Serialize)]
pub struct RunReport {
    /// Tool version
    pub version: String,
    /// Timestamp of run (ISO 8601)
    pub timestamp: String,

    /// Input/output configuration
    pub input: InputInfo,
    pub output: OutputInfo,
    pub reference: ReferenceInfo,

    /// Whether allele standardization was enabled
    pub standardize: bool,

    /// Reference panel if used
    #[serde(skip_serializing_if = "Option::is_none")]
    pub panel: Option<PanelInfo>,

    /// Inferred or provided sample metadata
    pub sample: SampleInfo,

    /// Build detection results
    #[serde(skip_serializing_if = "Option::is_none")]
    pub build_detection: Option<BuildDetection>,

    /// Conversion statistics
    pub statistics: ConversionSummary,

    /// Per-site outcome of harmonizing against the panel (panel runs only)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub panel_qc: Option<crate::panel::PanelQc>,
}

#[derive(Debug, Clone, Serialize)]
pub struct InputInfo {
    pub path: String,
    pub format: String,
    pub origin: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct OutputInfo {
    pub path: String,
    pub format: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct ReferenceInfo {
    pub path: String,
    pub origin: String,
    pub assembly: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct PanelInfo {
    pub path: String,
    pub total_sites: usize,
    pub modified_sites: usize,
    pub novel_sites: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct SampleInfo {
    pub id: String,
    pub sex: String,
    pub sex_inferred: bool,
    /// Confidence in the sex call: `infer_sex`'s composite discriminant index.
    /// Only present when the sex was *inferred* (not caller-supplied) and the
    /// library had enough informative loci to compute it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sex_confidence: Option<f64>,
    /// Y-chromosome variant density used in the sex call (present iff inferred).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub y_genome_density: Option<f64>,
    /// X/autosome heterozygosity ratio used in the sex call (present iff inferred).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub x_autosome_het_ratio: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct BuildDetection {
    pub detected_build: String,
    /// Percentage of the compared sites, all of which differ between the builds, at which GRCh37
    /// has the input's base.
    pub hg19_match_rate: f64,
    pub hg38_match_rate: f64,
    /// 0..=1 confidence in `detected_build` (winning rate / sum of both rates).
    /// Absent when the build was caller-declared or both rates were
    /// uninformative.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub build_confidence: Option<f64>,
}

impl RunReport {
    /// Write the report as JSON to a file alongside the output.
    /// For output.vcf and for output.bed, writes output_report.json
    pub fn write(&self, output_path: &Path) -> std::io::Result<()> {
        let plink_prefix = crate::plink::prefix(output_path);
        let stem = if self.output.format == "plink" {
            plink_prefix.file_name()
        } else {
            output_path.file_stem()
        }
        .unwrap_or_default()
        .to_string_lossy();
        let report_path = output_path.with_file_name(format!("{stem}_report.json"));

        let json = serde_json::to_string_pretty(self).map_err(std::io::Error::other)?;

        std::fs::write(&report_path, json)?;
        tracing::info!("Wrote run report to {}", report_path.display());

        Ok(())
    }
}

/// The name of a format, as the command line spells it.
pub(crate) fn format_name(format: impl clap::ValueEnum) -> String {
    let value = format.to_possible_value().expect("every format has a name");
    value.get_name().to_string()
}

pub(crate) fn sex_name(sex: Option<Sex>) -> String {
    let name = match sex {
        Some(Sex::Male) => "male",
        Some(Sex::Female) => "female",
        Some(Sex::Unknown) | None => "indeterminate",
    };
    name.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sex_name_maps_unknown() {
        assert_eq!(sex_name(Some(Sex::Unknown)), "indeterminate");
        assert_eq!(sex_name(None), "indeterminate");
    }
}
