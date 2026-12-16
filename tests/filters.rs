//! What becomes of a VCF's FILTER in every output, with and without standardizing and lifting.

use std::{fs, path::Path};

use anyhow::Result;
use convert_genome::cli::Sex;
use convert_genome::input::InputFormat;
use convert_genome::reference::ParBoundaries;
use convert_genome::source_ref::load_source_reference;
use convert_genome::{ConversionConfig, ConversionSummary, OutputFormat, convert_dtc_file};
use serial_test::serial;

const FILTERS: [&str; 4] = ["PASS", ".", "LowQual", "LowQual;q10"];
const HEADER: &str = "##fileformat=VCFv4.2
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FILTER=<ID=q10,Description=\"Quality below 10\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

/// One heterozygous call for each of [`FILTERS`], at positions of `build`.
fn vcf(build: &str) -> Result<String> {
    let reference = load_source_reference(build)?;
    let mut vcf = HEADER.to_string();
    for (filter, position) in FILTERS.iter().zip((10_000_000..).step_by(101)) {
        let base = reference.base("1", position)?;
        let other = if base == 'A' { 'G' } else { 'A' };
        vcf += &format!("1\t{position}\t.\t{base}\t{other}\t50\t{filter}\t.\tGT\t0/1\n");
    }
    Ok(vcf)
}

fn config(
    input: &Path,
    input_build: &str,
    output: &Path,
    format: OutputFormat,
) -> ConversionConfig {
    ConversionConfig {
        input: input.to_path_buf(),
        input_format: InputFormat::Vcf,
        input_origin: "input.vcf".into(),
        reference_fasta: None,
        reference_origin: None,
        reference_fai: None,
        reference_fai_origin: None,
        output: output.to_path_buf(),
        output_dir: None,
        output_format: format,
        sample_id: "S1".into(),
        assembly: "GRCh38".into(),
        include_reference_sites: true,
        keep_failed_calls: false,
        sex: Some(Sex::Female),
        par_boundaries: ParBoundaries::new("GRCh38"),
        standardize: false,
        panel: None,
        input_build: Some(input_build.into()),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 0.0,
    }
}

fn assert_filters_are_kept(output: &Path, case: &str) -> Result<()> {
    let output = fs::read_to_string(output)?;
    for id in ["LowQual", "q10"] {
        let line = format!("##FILTER=<ID={id},");
        assert_eq!(output.matches(&line).count(), 1, "{case}: {output}");
    }
    let rows = output.lines().filter(|line| !line.starts_with('#'));
    let filters: Vec<_> = rows.map(|row| row.split('\t').nth(6).unwrap()).collect();
    assert_eq!(filters, FILTERS, "{case}");
    Ok(())
}

#[test]
#[serial]
fn failed_calls_stay_marked_in_vcf_and_bcf_and_are_missing_in_plink() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let input = dir.path().join("input.vcf");
    for (input_build, standardize) in [("GRCh38", false), ("GRCh38", true), ("GRCh37", false)] {
        let case = format!("from {input_build}, standardize={standardize}");
        fs::write(&input, vcf(input_build)?)?;
        let convert = |name: &str, format, keep_failed_calls| -> Result<ConversionSummary> {
            let mut config = config(&input, input_build, &dir.path().join(name), format);
            config.standardize = standardize;
            config.keep_failed_calls = keep_failed_calls;
            convert_dtc_file(config)
        };

        let summary = convert("out.vcf", OutputFormat::Vcf, false)?;
        assert_eq!(summary.failed_filter_records, 2, "{case}");
        assert_filters_are_kept(&dir.path().join("out.vcf"), &case)?;

        convert("out.bcf", OutputFormat::Bcf, false)?;
        let (bcf, read_back) = (dir.path().join("out.bcf"), dir.path().join("back.vcf"));
        let mut from_bcf = config(&bcf, "GRCh38", &read_back, OutputFormat::Vcf);
        from_bcf.input_format = InputFormat::Bcf;
        convert_dtc_file(from_bcf)?;
        assert_filters_are_kept(&read_back, &format!("{case}, through BCF"))?;

        // In .bed, 2 is heterozygous and 1 is missing.
        for (keep, expected) in [(false, [2, 2, 1, 1]), (true, [2, 2, 2, 2])] {
            let summary = convert("plink", OutputFormat::Plink, keep)?;
            assert_eq!(summary.failed_filter_records, 2, "{case}, keep={keep}");
            let bed = fs::read(dir.path().join("plink.bed"))?;
            assert_eq!(bed[3..], expected, "{case}, keep={keep}");
            let bim = fs::read_to_string(dir.path().join("plink.bim"))?;
            assert_eq!(bim.lines().count(), 4, "{case}, keep={keep}");
        }
    }
    Ok(())
}
