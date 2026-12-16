//! Lifts a made-up AncestryDNA export from GRCh37 to GRCh38 over the real references and chain.

use std::fs;

use anyhow::Result;
use convert_genome::cli::Sex;
use convert_genome::input::InputFormat;
use convert_genome::reference::{ParBoundaries, ReferenceGenome};
use convert_genome::source_ref::load_source_reference;
use convert_genome::{ConversionConfig, OutputFormat, convert_dtc_file};

/// Rows of `count` calls after `start`, homozygous for the reference base or heterozygous with it.
fn calls(
    reference: &ReferenceGenome,
    code: &str,
    start: u64,
    count: usize,
    heterozygous: bool,
) -> Result<String> {
    let mut rows = String::new();
    for position in (start..).step_by(101).take(count) {
        let base = reference.base(code, position)?;
        let other = match base {
            _ if !heterozygous => base,
            'A' => 'G',
            _ => 'A',
        };
        rows += &format!("rs{code}_{position}\t{code}\t{position}\t{base}\t{other}\n");
    }
    Ok(rows)
}

/// A man's GRCh37 calls on AncestryDNA's chromosome codes: 23 is X, 24 is Y, 25 is the
/// pseudoautosomal region in X coordinates and 26 is the mitochondrion.
fn ancestry_export() -> Result<String> {
    let grch37 = load_source_reference("GRCh37")?;
    // UCSC's hg19 has an older mitochondrial sequence than the one arrays report on.
    let grch38 = load_source_reference("GRCh38")?;
    Ok([
        "#AncestryDNA\nrsid\tchromosome\tposition\tallele1\tallele2\n".to_string(),
        calls(&grch37, "1", 10_000_000, 300, false)?,
        calls(&grch37, "23", 10_000_000, 50, false)?,
        calls(&grch37, "24", 14_000_000, 50, false)?,
        calls(&grch37, "25", 1_000_000, 50, true)?,
        calls(&grch38, "26", 100, 50, false)?,
    ]
    .concat())
}

/// The contig and genotype of every call from `code` in the GRCh38 output.
fn lifted(vcf: &str, code: &str) -> Vec<(String, String)> {
    let id = format!("rs{code}_");
    vcf.lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|row| row.len() == 10 && row[2].starts_with(&id))
        .map(|row| (row[0].to_string(), row[9].to_string()))
        .collect()
}

fn convert(export: &str) -> Result<String> {
    let dir = tempfile::tempdir()?;
    let input = dir.path().join("AncestryDNA.txt");
    let output = dir.path().join("out.vcf");
    fs::write(&input, export)?;
    convert_dtc_file(ConversionConfig {
        input_origin: "AncestryDNA.txt".into(),
        input,
        input_format: InputFormat::Dtc,
        reference_fasta: None,
        reference_origin: None,
        reference_fai: None,
        reference_fai_origin: None,
        output: output.clone(),
        output_dir: None,
        output_format: OutputFormat::Vcf,
        sample_id: "SAMPLE".into(),
        assembly: "GRCh38".into(),
        include_reference_sites: true,
        sex: Some(Sex::Male),
        par_boundaries: ParBoundaries::new("GRCh38"),
        standardize: false,
        panel: None,
        input_build: Some("GRCh37".into()),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 0.1,
    })?;
    Ok(fs::read_to_string(output)?)
}

#[test]
fn ancestry_codes_arrive_as_x_y_and_mt_with_a_mans_copy_number() -> Result<()> {
    let vcf = convert(&ancestry_export()?)?;
    for (code, count, contig, genotype) in [
        ("1", 300, "chr1", "0/0"),
        ("23", 50, "chrX", "0"),
        ("24", 50, "chrY", "0"),
        ("25", 50, "chrX", "0/1"),
        ("26", 50, "chrM", "0"),
    ] {
        let expected = vec![(contig.to_string(), genotype.to_string()); count];
        assert_eq!(lifted(&vcf, code), expected, "chromosome code {code}");
    }
    Ok(())
}
