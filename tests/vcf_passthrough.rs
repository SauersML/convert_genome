//! A VCF already in the target build and on the reference strand comes out with every site,
//! allele, filter and genotype it went in with, in order, across several parallel batches.

use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

use anyhow::Result;
use convert_genome::input::InputFormat;
use convert_genome::{ConversionConfig, OutputFormat, convert_dtc_file};

const FIXTURE_CHROMS: &[(&str, usize)] = &[
    ("1", 8_000),
    ("2", 6_000),
    ("3", 5_000),
    ("4", 4_000),
    ("5", 3_000),
    ("X", 2_000),
];

fn write_reference(dir: &Path) -> Result<PathBuf> {
    let longest = FIXTURE_CHROMS.iter().map(|(_, n)| *n).max().unwrap_or(0);
    let sequence = "ACGT".repeat(longest + 2);
    let path = dir.join("ref.fa");
    let mut file = fs::File::create(&path)?;
    for (chrom, _) in FIXTURE_CHROMS {
        writeln!(file, ">{chrom}\n{sequence}")?;
    }
    Ok(path)
}

/// SNVs four bases apart, where the reference always reads `A`.
fn write_vcf(dir: &Path) -> Result<PathBuf> {
    let path = dir.join("input.vcf");
    let mut file = fs::File::create(&path)?;
    writeln!(file, "##fileformat=VCFv4.2")?;
    writeln!(file, "##FILTER=<ID=LowQual,Description=\"Low quality\">")?;
    for (chrom, count) in FIXTURE_CHROMS {
        writeln!(file, "##contig=<ID={chrom},length={}>", count * 4 + 8)?;
    }
    writeln!(
        file,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"
    )?;
    let alts = ["C", "G", "T", "G,T"];
    let filters = ["PASS", "LowQual", "."];
    let genotypes = ["0/0", "0/1", "1/1", "./.", "1|0"];
    for (chrom, count) in FIXTURE_CHROMS {
        for i in 0..*count {
            writeln!(
                file,
                "{chrom}\t{}\t.\tA\t{}\t.\t{}\t.\tGT\t{}",
                i * 4 + 1,
                alts[i % alts.len()],
                filters[i % filters.len()],
                genotypes[i % genotypes.len()]
            )?;
        }
    }
    Ok(path)
}

/// CHROM, POS, REF, ALT, FILTER and the sample column of every record.
fn calls(path: &Path) -> Result<Vec<String>> {
    Ok(fs::read_to_string(path)?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            [0, 1, 3, 4, 6, 9].map(|i| fields[i]).join(" ")
        })
        .collect())
}

#[test]
fn a_vcf_in_the_target_build_keeps_its_calls() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let reference = write_reference(dir.path())?;
    let input = write_vcf(dir.path())?;
    let expected = calls(&input)?;

    for standardize in [false, true] {
        let output = dir.path().join(format!("standardize_{standardize}.vcf"));
        convert_dtc_file(ConversionConfig {
            input: input.clone(),
            input_format: InputFormat::Vcf,
            input_origin: input.display().to_string(),
            reference_fasta: Some(reference.clone()),
            reference_origin: Some(reference.display().to_string()),
            reference_fai: None,
            reference_fai_origin: None,
            output: output.clone(),
            output_dir: None,
            output_format: OutputFormat::Vcf,
            sample_id: "SAMPLE".into(),
            assembly: "GRCh38".into(),
            include_reference_sites: true,
            set_failed_calls_missing: false,
            alleles_as_written: false,
            sex: Some(convert_genome::cli::Sex::Female),
            par_boundaries: convert_genome::reference::ParBoundaries::new("GRCh38"),
            standardize,
            panel: None,
            // Declared build == target assembly: no build detection, no liftover, no network.
            input_build: Some("GRCh38".into()),
            min_emitted_variants: 0,
            min_build_confidence: 0.0,
            max_parse_error_ratio: 1.0,
        })?;
        let actual = calls(&output)?;
        assert_eq!(actual.len(), expected.len(), "standardize={standardize}");
        for (actual, expected) in actual.iter().zip(&expected) {
            assert_eq!(actual, expected, "standardize={standardize}");
        }
    }
    Ok(())
}
