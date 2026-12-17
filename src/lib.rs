pub mod changed_sites;
pub mod cli;
pub mod conversion;
pub mod dtc;
pub mod external_sort;
pub mod genomestudio;
pub mod harmonize;
pub mod inference;
pub mod input;
pub mod liftover;
pub mod panel;
pub mod panel_apply;
pub mod panel_writer;
pub mod plink;
pub mod reference;
pub mod remote;
pub mod report;
pub mod smart_reader;
pub mod source_ref;
pub mod vcf_utils;

// In-process Python bindings (PyO3). Gated by the `python` feature so the CLI
// binary build is unaffected; built by maturin into the `cdylib` to give
// `import convert_genome` a native, in-process core.
#[cfg(feature = "python")]
pub mod python_ext;

pub use conversion::{ConversionConfig, OutputFormat, convert_dtc_file};

use std::collections::BTreeMap;

/// What a conversion did with its records; the report's `statistics` block.
#[derive(Debug, Default, Clone, serde::Serialize)]
pub struct ConversionSummary {
    /// The sex that was named or inferred. The report has it with the sample.
    #[serde(skip)]
    pub sex: Option<cli::Sex>,
    pub total_records: usize,
    pub emitted_records: usize,
    pub variant_records: usize,
    pub reference_records: usize,
    pub missing_genotype_records: usize,
    pub skipped_reference_sites: usize,
    /// Records whose FILTER names anything but PASS, and how many of them name each filter.
    pub failed_filter_records: usize,
    pub failed_filters: BTreeMap<String, usize>,
    pub unknown_chromosomes: usize,
    pub reference_failures: usize,
    pub invalid_genotypes: usize,
    pub symbolic_allele_records: usize,
    pub parse_errors: usize,
    /// Records with a call that was read as missing, because it had no probability above 0, or was
    /// a reference call with a depth of 0.
    pub calls_without_reads: usize,
    // Records dropped by liftover, by reason. A caller gates on these: a file whose sites mostly
    // fail to lift is not in the build it was detected as.
    pub liftover_unmapped: usize,       // No chain interval found
    pub liftover_ambiguous: usize,      // Multiple chain intervals (rejected)
    pub liftover_incompatible: usize,   // Alleles incompatible with target reference
    pub liftover_straddled: usize,      // Indel spans multiple intervals
    pub liftover_other_strand: usize,   // SNV fits its own build only on the other strand
    pub liftover_source_mismatch: usize, // SNV does not fit its own build on either strand
    /// SNVs of a VCF that were compared with their own build before lifting, for the two above.
    pub liftover_snvs_checked: usize,
    /// Records that lifting added where the builds have different bases and the input has no
    /// record. The counts of emitted, variant and reference records leave them out.
    pub changed_reference_records: usize,
    pub liftover_contig_missing: usize, // Target contig not in reference
    /// Sites written once and without a call, because several places of the input lift to them and
    /// contradict each other.
    pub liftover_contradictory: usize,
}

impl ConversionSummary {
    pub fn record_emission(&mut self, has_alt: bool) {
        self.emitted_records += 1;
        if has_alt {
            self.variant_records += 1;
        } else {
            self.reference_records += 1;
        }
    }
}
