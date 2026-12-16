//! Lifts made-up array exports from GRCh37 to GRCh38 over the real references and chain.

use std::{collections::BTreeSet, fs, iter};

use anyhow::Result;
use convert_genome::cli::Sex;
use convert_genome::conversion::DEFAULT_MIN_BUILD_CONFIDENCE;
use convert_genome::inference::UnclearBuild;
use convert_genome::input::InputFormat;
use convert_genome::reference::ParBoundaries;
use convert_genome::{ConversionConfig, OutputFormat, convert_dtc_file};
use serial_test::serial;

const HEADER: &str = "#AncestryDNA\nrsid\tchromosome\tposition\tallele1\tallele2\n";

/// Sites of a real array: ID, AncestryDNA's chromosome code (23 is X, 24 is Y, 25 is the
/// pseudoautosomal region in X coordinates and 26 is the mitochondrion), GRCh37 position, REF and
/// ALT, then the place in GRCh38, or `.`, and the strand there.
const SITES: &str = include_str!("array_sites.tsv");

/// Every site with a made-up person's alleles there, `.` for one that was not read. There is one
/// allele where the person has one copy, and none on a woman's Y.
fn calls(sex: Sex) -> impl Iterator<Item = ([&'static str; 7], Vec<&'static str>)> {
    SITES.lines().enumerate().map(move |(index, line)| {
        let site: [&str; 7] = line.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let [_, code, _, reference, alternate, ..] = site;
        let copies = match (code, sex) {
            ("24", Sex::Female) => 0,
            ("23" | "24", Sex::Male) | ("26", _) => 1,
            _ => 2,
        };
        let alleles = match index % 8 {
            0 => [".", "."],
            1 => [alternate, reference],
            2 => [alternate, alternate],
            _ => [reference, reference],
        };
        (site, alleles.into_iter().take(copies).collect())
    })
}

fn ancestry_export(sex: Sex) -> String {
    let rows = calls(sex).map(|([id, code, position, ..], alleles)| {
        let [first, second] = [alleles.first(), alleles.last()]
            .map(|allele| allele.map_or("0".into(), |allele| allele.replace('.', "0")));
        format!("{id}\t{code}\t{position}\t{first}\t{second}\n")
    });
    iter::once(HEADER.to_string()).chain(rows).collect()
}

fn twenty_three_and_me_export(sex: Sex) -> String {
    let rows = calls(sex).map(|([id, code, position, ..], alleles)| {
        let chromosome = match code {
            "23" | "25" => "X",
            "24" => "Y",
            "26" => "MT",
            autosome => autosome,
        };
        let genotype = match alleles.concat() {
            unread if unread.is_empty() || unread.contains('.') => "--".to_string(),
            genotype => genotype,
        };
        format!("{id}\t{chromosome}\t{position}\t{genotype}\n")
    });
    let header = "# rsid\tchromosome\tposition\tgenotype\n".to_string();
    iter::once(header).chain(rows).collect()
}

/// ID, place and alleles in alphabetical order of every call that belongs in the GRCh38 output.
fn expected(sex: Sex) -> BTreeSet<[String; 3]> {
    calls(sex)
        .filter(|([.., place, _], alleles)| *place != "." && !alleles.is_empty())
        .map(|([id, .., place, strand], mut alleles)| {
            if strand == "-" {
                alleles = alleles.into_iter().map(complement).collect();
            }
            alleles.sort_unstable();
            [id.to_string(), place.to_string(), alleles.join("/")]
        })
        .collect()
}

/// The same three facts, read from the output.
fn converted(vcf: &str) -> BTreeSet<[String; 3]> {
    vcf.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let row: Vec<&str> = line.split('\t').collect();
            let bases: Vec<&str> = iter::once(row[3]).chain(row[4].split(',')).collect();
            let base = |code: &str| code.parse::<usize>().map_or(".", |index| bases[index]);
            let mut alleles: Vec<&str> = row[9].split('/').map(base).collect();
            alleles.sort_unstable();
            let place = format!("{}:{}", row[0], row[1]);
            [row[2].to_string(), place, alleles.join("/")]
        })
        .collect()
}

fn complement(allele: &str) -> &str {
    match allele {
        "A" => "T",
        "C" => "G",
        "G" => "C",
        "T" => "A",
        other => other,
    }
}

/// The same export with the alleles of `percent` in 100 rows reported on the minus strand.
fn on_the_minus_strand(export: &str, percent: usize) -> String {
    let flip = |(index, line): (usize, &str)| match line.split('\t').collect::<Vec<_>>()[..] {
        [id, code, position, first, second] if index * 37 % 100 < percent => {
            let (first, second) = (complement(first), complement(second));
            format!("{id}\t{code}\t{position}\t{first}\t{second}\n")
        }
        _ => format!("{line}\n"),
    };
    export.lines().enumerate().map(flip).collect()
}

fn convert(export: &str, input_build: Option<&str>) -> Result<String> {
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
        set_failed_calls_missing: false,
        alleles_as_written: false,
        sex: None,
        par_boundaries: ParBoundaries::new("GRCh38"),
        standardize: false,
        panel: None,
        input_build: input_build.map(str::to_string),
        min_emitted_variants: 0,
        min_build_confidence: DEFAULT_MIN_BUILD_CONFIDENCE,
        max_parse_error_ratio: 0.1,
    })?;
    Ok(fs::read_to_string(output)?)
}

#[test]
#[serial]
fn every_call_arrives_at_its_place_with_the_same_alleles() -> Result<()> {
    for sex in [Sex::Male, Sex::Female] {
        let expected = expected(sex);
        assert!(expected.len() > 350);
        for export in [ancestry_export(sex), twenty_three_and_me_export(sex)] {
            let converted = converted(&convert(&export, None)?);
            let wrong: Vec<_> = converted.symmetric_difference(&expected).collect();
            assert!(wrong.is_empty(), "{sex:?}: {wrong:?}");
        }
    }
    Ok(())
}

#[test]
#[serial]
fn a_minus_strand_export_gives_the_same_records_as_its_plus_strand_twin() -> Result<()> {
    let export = ancestry_export(Sex::Male);
    let records = |export: &str, input_build| -> Result<Vec<String>> {
        let vcf = convert(export, input_build)?;
        let records = vcf.lines().filter(|line| !line.starts_with('#'));
        Ok(records.map(str::to_string).collect())
    };
    let expected = records(&export, Some("GRCh37"))?;
    assert!(expected.len() > 350);
    assert_eq!(records(&export, None)?, expected);
    assert_eq!(records(&on_the_minus_strand(&export, 100), None)?, expected);
    Ok(())
}

#[test]
#[serial]
fn an_export_that_fits_neither_build_is_refused() {
    let mut export = HEADER.to_string();
    for (index, position) in (10_000_000..).step_by(101).take(300).enumerate() {
        let base = ["A", "C", "G", "T"][index % 4];
        export += &format!("rs{position}\t1\t{position}\t{base}\t{base}\n");
    }
    let error = convert(&export, None).unwrap_err();
    assert!(error.is::<UnclearBuild>(), "{error:#}");
}

#[test]
#[serial]
fn mixed_strands_are_refused_for_their_strands_and_not_for_the_build() -> Result<()> {
    let export = ancestry_export(Sex::Male);
    for percent in [30, 50, 70] {
        let error = convert(&on_the_minus_strand(&export, percent), None).unwrap_err();
        assert!(
            format!("{error:#}").contains("Inconsistent strand orientation"),
            "{percent}%: {error:#}"
        );
    }
    Ok(())
}
