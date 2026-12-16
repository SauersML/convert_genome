//! Conversions of the real array files in data/, which are all GRCh37.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::Result;
use assert_fs::TempDir;
use convert_genome::conversion::{DEFAULT_MIN_BUILD_CONFIDENCE, prescan_dtc_records};
use convert_genome::dtc::Record;
use convert_genome::inference::{UnclearBuild, detect_build_from_dtc};
use convert_genome::input::InputFormat;
use convert_genome::reference::ReferenceGenome;
use convert_genome::source_ref::load_source_reference;
use convert_genome::{ConversionConfig, ConversionSummary, convert_dtc_file};

fn data_files() -> Result<Vec<PathBuf>> {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let mut files = fs::read_dir(folder)?
        .map(|entry| Ok(entry?.path()))
        .collect::<Result<Vec<_>>>()?;
    files.retain(|path| path.extension().is_some_and(|end| end == "txt"));
    files.sort();
    assert!(!files.is_empty(), "no files in data/");
    Ok(files)
}

/// Convert `file` to `output`, with the sex and the build left for the program to find.
fn convert(
    file: &Path,
    output: &Path,
    assembly: &str,
    reference: &ReferenceGenome,
) -> Result<ConversionSummary> {
    convert_dtc_file(ConversionConfig {
        input_format: InputFormat::Dtc,
        assembly: assembly.into(),
        reference_fasta: Some(reference.path().into()),
        par_boundaries: None,
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(file.into(), output.into())
    })
}

#[test]
fn real_files_are_recognized_as_grch37() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = load_source_reference("GRCh37")?;
    for (number, file) in data_files()?.iter().enumerate() {
        convert(file, &temp.path().join("out.vcf"), "GRCh37", &reference)?;
        let report = fs::read_to_string(temp.path().join("out_report.json"))?;
        let report: serde_json::Value = serde_json::from_str(&report)?;
        let build = &report["build_detection"]["detected_build"];
        assert_eq!(build, "GRCh37", "file {number}");
    }
    Ok(())
}

/// The records with the calls of `percent` in 100 rows reported on the minus strand.
fn with_minus_strand_rows(records: &[Record], percent: usize) -> Vec<Record> {
    let complement = |base| match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        other => other,
    };
    let mut records = records.to_vec();
    for (index, record) in records.iter_mut().enumerate() {
        if index * 37 % 100 < percent {
            record.genotype = record.genotype.chars().map(complement).collect();
        }
    }
    records
}

#[test]
fn parts_and_mixed_strands_of_real_files_still_show_their_build() -> Result<()> {
    for (number, file) in data_files()?.iter().enumerate() {
        let records = prescan_dtc_records(file, InputFormat::Dtc)?;
        let part = |contigs: &[&str], step: usize| -> Vec<Record> {
            let on_contigs = records
                .iter()
                .filter(|record| contigs.contains(&record.chromosome.as_str()));
            on_contigs.step_by(step).cloned().collect()
        };
        let two_chromosomes = part(&["21", "22"], 1);
        let mut cases = vec![
            ("chromosomes 21 and 22".to_string(), two_chromosomes.clone()),
            (
                "100 rows".to_string(),
                part(&["22"], part(&["22"], 1).len() / 100),
            ),
        ];
        let sex_chromosomes = part(&["X", "Y", "MT"], 1);
        if !sex_chromosomes.is_empty() {
            cases.push(("X, Y and MT".to_string(), sex_chromosomes));
        }
        for percent in [10, 30, 50, 70, 90, 100] {
            for (name, rows) in [("whole file", &records), ("21 and 22", &two_chromosomes)] {
                let mixed = with_minus_strand_rows(rows, percent);
                cases.push((format!("{name}, {percent}% minus"), mixed));
            }
        }
        for (name, rows) in cases {
            let detection = detect_build_from_dtc(&rows)?;
            let confidence = detection.build_confidence();
            println!("file {number}, {name}: {confidence:.3} {detection:?}");
            assert_eq!(detection.detected_build, "GRCh37", "file {number}, {name}");
            assert!(
                confidence > DEFAULT_MIN_BUILD_CONFIDENCE,
                "file {number}, {name}"
            );
        }

        let mitochondrial = detect_build_from_dtc(&part(&["MT"], 1)).unwrap_err();
        assert!(mitochondrial.is::<UnclearBuild>());
    }
    Ok(())
}

#[test]
fn lifted_real_files_keep_their_calls_and_name_the_new_reference() -> Result<()> {
    let temp = TempDir::new()?;
    let output = temp.path().join("out.vcf");
    let reference = load_source_reference("GRCh38")?;
    for (number, file) in data_files()?.iter().enumerate() {
        let summary = convert(file, &output, "GRCh38", &reference)?;
        let kept = summary.emitted_records as f64 / summary.total_records as f64;
        assert!(kept > 0.8, "file {number}: {kept:.3} of the records lifted");

        let (mut records, mut hom_ref) = (0, 0);
        for line in fs::read_to_string(&output)?.lines() {
            if line.starts_with('#') {
                continue;
            }
            let columns: Vec<&str> = line.split('\t').collect();
            let base = reference.base(columns[0], columns[1].parse()?)?;
            let place = format!("file {number}, {}:{}", columns[0], columns[1]);
            assert_eq!(columns[3], base.to_string(), "{place}");
            let genotype = columns[9].split(':').next();
            records += 1;
            hom_ref += usize::from(matches!(genotype, Some("0/0" | "0|0" | "0")));
        }
        assert_eq!(records, summary.emitted_records, "file {number}");
        let share = hom_ref as f64 / records as f64;
        assert!(
            share > 0.5,
            "file {number}: {share:.3} homozygous reference"
        );
    }
    Ok(())
}
