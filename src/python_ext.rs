//! The Python module `convert_genome._convert_genome`, built with the `python` feature.
//!
//! The work runs with the GIL released, so other Python threads go on.

use std::path::{Path, PathBuf};

use crate::conversion::DEFAULT_MIN_BUILD_CONFIDENCE;
use crate::dtc::Record;
use crate::inference::{
    BuildDetectionResult, UnclearBuild, detect_build_from_dtc, detect_build_from_variant_file,
    infer_sex_detail_from_records, infer_sex_detail_from_variant_file,
};
use crate::input::{ArrayFile, InputFormat};
use crate::{ConversionConfig, convert_dtc_file};

use clap::ValueEnum;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

fn to_py_err(e: anyhow::Error) -> PyErr {
    PyRuntimeError::new_err(format!("{e:#}"))
}

/// The option called `value` on the command line.
fn choice<T: ValueEnum>(option: &str, value: &str) -> PyResult<T> {
    T::from_str(value, true)
        .map_err(|_| PyValueError::new_err(format!("unknown {option}: {value}")))
}

fn resolve_input_format(path: &Path, hint: Option<&str>) -> PyResult<InputFormat> {
    match hint.map(|hint| choice("input_format", hint)).transpose()? {
        None | Some(InputFormat::Auto) => Ok(InputFormat::detect(path)),
        Some(format) => Ok(format),
    }
}

fn sex_to_str(sex: crate::cli::Sex) -> &'static str {
    match sex {
        crate::cli::Sex::Male => "male",
        crate::cli::Sex::Female => "female",
        crate::cli::Sex::Unknown => "unknown",
    }
}

/// Convert a file and return the counts of its records as a dict.
#[pyfunction]
#[pyo3(signature = (input, output, *, assembly="GRCh38", input_format=None,
                    output_format="vcf", sample=None, reference=None,
                    reference_fai=None, panel=None, input_build=None,
                    sex=None, variants_only=false, standardize=false,
                    set_failed_calls_missing=false, alleles_as_written=false))]
#[allow(clippy::too_many_arguments)]
fn convert(
    py: Python<'_>,
    input: PathBuf,
    output: PathBuf,
    assembly: &str,
    input_format: Option<&str>,
    output_format: &str,
    sample: Option<String>,
    reference: Option<PathBuf>,
    reference_fai: Option<PathBuf>,
    panel: Option<PathBuf>,
    input_build: Option<String>,
    sex: Option<&str>,
    variants_only: bool,
    standardize: bool,
    set_failed_calls_missing: bool,
    alleles_as_written: bool,
) -> PyResult<Py<PyDict>> {
    // The clinical-safety gates keep the defaults of the command line, so an
    // empty, malformed or wrong-build input fails here too.
    let config = ConversionConfig {
        input_format: resolve_input_format(&input, input_format)?,
        output_format: choice("output_format", output_format)?,
        sex: sex.map(|sex| choice("sex", sex)).transpose()?,
        sample_id: sample.unwrap_or_else(|| "sample".to_string()),
        reference_origin: reference.as_ref().map(|p| p.to_string_lossy().to_string()),
        reference_fasta: reference,
        reference_fai_origin: reference_fai
            .as_ref()
            .map(|p| p.to_string_lossy().to_string()),
        reference_fai,
        assembly: assembly.to_string(),
        include_reference_sites: !variants_only,
        set_failed_calls_missing,
        alleles_as_written,
        standardize,
        panel,
        input_build,
        ..ConversionConfig::new(input, output)
    };

    let summary = py.detach(|| convert_dtc_file(config)).map_err(to_py_err)?;

    let d = PyDict::new(py);
    d.set_item("total_records", summary.total_records)?;
    d.set_item("emitted_records", summary.emitted_records)?;
    d.set_item("variant_records", summary.variant_records)?;
    d.set_item("reference_records", summary.reference_records)?;
    d.set_item("missing_genotype_records", summary.missing_genotype_records)?;
    d.set_item("skipped_reference_sites", summary.skipped_reference_sites)?;
    d.set_item("failed_filter_records", summary.failed_filter_records)?;
    d.set_item("failed_filters", summary.failed_filters)?;
    d.set_item("unknown_chromosomes", summary.unknown_chromosomes)?;
    d.set_item("reference_failures", summary.reference_failures)?;
    d.set_item("invalid_genotypes", summary.invalid_genotypes)?;
    d.set_item("symbolic_allele_records", summary.symbolic_allele_records)?;
    d.set_item("parse_errors", summary.parse_errors)?;
    d.set_item("calls_without_reads", summary.calls_without_reads)?;
    d.set_item("liftover_unmapped", summary.liftover_unmapped)?;
    d.set_item("liftover_ambiguous", summary.liftover_ambiguous)?;
    d.set_item("liftover_incompatible", summary.liftover_incompatible)?;
    d.set_item("liftover_straddled", summary.liftover_straddled)?;
    d.set_item("liftover_other_strand", summary.liftover_other_strand)?;
    d.set_item("liftover_source_mismatch", summary.liftover_source_mismatch)?;
    d.set_item("liftover_snvs_checked", summary.liftover_snvs_checked)?;
    d.set_item(
        "changed_reference_records",
        summary.changed_reference_records,
    )?;
    d.set_item("liftover_contig_missing", summary.liftover_contig_missing)?;
    d.set_item("liftover_contradictory", summary.liftover_contradictory)?;
    d.set_item("sex", summary.sex.map(sex_to_str))?;
    Ok(d.into())
}

/// The records of an array file, or `None` for a VCF or BCF.
fn array_records(input: &Path, format: InputFormat) -> anyhow::Result<Option<Vec<Record>>> {
    if !format.is_dtc_like() {
        return Ok(None);
    }
    Ok(Some(ArrayFile::read(input, format)?.records))
}

/// The build that fits the file better, which need not be clear.
fn compare_builds(
    input: &Path,
    format: InputFormat,
    records: Option<&[Record]>,
) -> anyhow::Result<Option<BuildDetectionResult>> {
    match records {
        Some(records) => detect_build_from_dtc(records).map(Some),
        None => detect_build_from_variant_file(input, format),
    }
}

fn is_clear(detection: &BuildDetectionResult) -> bool {
    detection.build_confidence() >= DEFAULT_MIN_BUILD_CONFIDENCE
}

/// Infer the sex from a genome file, and return it with the measures behind it. A build that is
/// left out is detected, and has to be clear.
// `#[pyfunction]` makes a module of the function's name, which would hide the crate `infer_sex`.
#[pyfunction]
#[pyo3(name = "infer_sex", signature = (input, *, input_format=None, build=None))]
fn infer_sex_py(
    py: Python<'_>,
    input: PathBuf,
    input_format: Option<&str>,
    build: Option<&str>,
) -> PyResult<Py<PyDict>> {
    let in_fmt = resolve_input_format(&input, input_format)?;
    let detail = py
        .detach(|| -> anyhow::Result<_> {
            let records = array_records(&input, in_fmt)?;
            let build = match build {
                Some(build) => build.to_string(),
                None => match compare_builds(&input, in_fmt, records.as_deref())? {
                    Some(detection) if is_clear(&detection) => detection.detected_build,
                    unclear => return Err(UnclearBuild(unclear).into()),
                },
            };
            match &records {
                Some(records) => infer_sex_detail_from_records(records, &build),
                None => infer_sex_detail_from_variant_file(&input, in_fmt, &build),
            }
        })
        .map_err(to_py_err)?;

    let metrics = PyDict::new(py);
    metrics.set_item("y_genome_density", detail.y_genome_density)?;
    metrics.set_item("x_autosome_het_ratio", detail.x_autosome_het_ratio)?;
    metrics.set_item("composite_sex_index", detail.composite_sex_index)?;
    let d = PyDict::new(py);
    d.set_item("sex", sex_to_str(detail.sex))?;
    // The algorithm exposes a composite index rather than a single
    // [0,1] "confidence"; surface it as the confidence proxy.
    d.set_item("confidence", detail.composite_sex_index)?;
    d.set_item("metrics", metrics)?;
    Ok(d.into())
}

/// Detect the genome build (GRCh37/hg19 vs GRCh38/hg38) from a genome file,
/// returning the build plus the per-build match rates. The build is `None` if it is not clear.
#[pyfunction]
#[pyo3(signature = (input, *, input_format=None))]
fn detect_build(
    py: Python<'_>,
    input: PathBuf,
    input_format: Option<&str>,
) -> PyResult<Py<PyDict>> {
    let in_fmt = resolve_input_format(&input, input_format)?;
    let d = PyDict::new(py);

    let result = py
        .detach(|| -> anyhow::Result<_> {
            let records = array_records(&input, in_fmt)?;
            compare_builds(&input, in_fmt, records.as_deref())
        })
        .map_err(to_py_err)?;

    match result {
        Some(r) => {
            d.set_item("build", is_clear(&r).then_some(&r.detected_build))?;
            d.set_item("hg19_match_rate", r.hg19_match_rate)?;
            d.set_item("hg38_match_rate", r.hg38_match_rate)?;
            // Confidence: margin of the winning build over the other.
            let conf = (r.hg19_match_rate - r.hg38_match_rate).abs();
            d.set_item("confidence", conf)?;
        }
        None => {
            d.set_item("build", py.None())?;
            d.set_item("confidence", py.None())?;
        }
    }
    Ok(d.into())
}

#[pymodule]
#[pyo3(name = "_convert_genome")]
fn convert_genome_native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(convert, m)?)?;
    m.add_function(wrap_pyfunction!(infer_sex_py, m)?)?;
    m.add_function(wrap_pyfunction!(detect_build, m)?)?;
    Ok(())
}
