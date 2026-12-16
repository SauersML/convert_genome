use std::path::PathBuf;

use anyhow::{Context, Result};
use assert_fs::{TempDir, prelude::*};
use convert_genome::cli::Sex;
use convert_genome::conversion::{ConversionConfig, DEFAULT_MIN_BUILD_CONFIDENCE};
use convert_genome::dtc::Record;
use convert_genome::inference::{detect_build_from_dtc, detect_build_from_variant_file};
use convert_genome::input::InputFormat;
use convert_genome::liftover::ChainRegistry;
use convert_genome::reference::ReferenceGenome;
use convert_genome::{ConversionSummary, OutputFormat, convert_dtc_file};
use serial_test::serial;

fn ensure_reference_paths() -> Result<(PathBuf, PathBuf)> {
    convert_genome::source_ref::load_source_reference("GRCh37")?;
    convert_genome::source_ref::load_source_reference("GRCh38")?;
    let refs_dir = convert_genome::source_ref::convert_genome_refs_dir()?;
    Ok((refs_dir.join("hg19.fa"), refs_dir.join("hg38.fa")))
}

fn other_bases(base: char) -> Vec<char> {
    ['A', 'C', 'G', 'T']
        .into_iter()
        .filter(|b| *b != base)
        .collect()
}

fn find_positions_with_base_diff(
    hg19: &ReferenceGenome,
    hg38: &ReferenceGenome,
    chain: Option<&convert_genome::liftover::ChainMap>,
    chrom: &str,
    target: usize,
) -> Result<Vec<u64>> {
    let mut positions = Vec::with_capacity(target);
    for pos in 1u64..=1_000_000u64 {
        if positions.len() >= target {
            break;
        }

        if let Some(chain) = chain {
            if chain.lift(chrom, pos - 1).is_err() {
                continue;
            }
        }

        let base_19 = hg19.base(chrom, pos)?.to_ascii_uppercase();
        let base_38 = hg38.base(chrom, pos)?.to_ascii_uppercase();
        if !matches!(base_19, 'A' | 'C' | 'G' | 'T') {
            continue;
        }
        if !matches!(base_38, 'A' | 'C' | 'G' | 'T') {
            continue;
        }
        if base_19 != base_38 {
            positions.push(pos);
        }
    }

    if positions.len() < target {
        anyhow::bail!(
            "Unable to find enough divergent positions on {} (found {})",
            chrom,
            positions.len()
        );
    }

    Ok(positions)
}

fn write_vcf(path: &std::path::Path, chrom: &str, positions: &[u64], refs: &[char]) -> Result<()> {
    let mut contents = String::new();
    contents.push_str("##fileformat=VCFv4.2\n");
    contents.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");

    for (pos, ref_base) in positions.iter().zip(refs.iter()) {
        let alts: String = other_bases(*ref_base)
            .into_iter()
            .map(|b| b.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let id = format!("rs{}", pos);
        contents.push_str(&format!(
            "{chrom}\t{pos}\t{id}\t{ref_base}\t{alts}\t.\t.\t.\tGT\t0/1\n",
            chrom = chrom,
            pos = pos,
            id = id,
            ref_base = ref_base,
            alts = alts
        ));
    }

    std::fs::write(path, contents)?;
    Ok(())
}

fn base_config(input: PathBuf, reference: PathBuf, output: PathBuf) -> ConversionConfig {
    ConversionConfig {
        input_format: convert_genome::input::InputFormat::Vcf,
        reference_fasta: Some(reference),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(input, output)
    }
}

fn find_record_by_id(data: &str, id: &str) -> Option<(String, u64)> {
    for line in data.lines() {
        if line.starts_with('#') {
            continue;
        }
        let mut fields = line.split('\t');
        let chrom = fields.next()?.to_string();
        let pos = fields.next()?.parse::<u64>().ok()?;
        let record_id = fields.next()?;
        if record_id == id {
            return Some((chrom, pos));
        }
    }
    None
}

/// GRCh37 reads the rare allele of factor V Leiden (rs6025) and GRCh38 the common one, so lifting
/// swaps REF and ALT. The genotype has to change with them.
#[test]
#[serial]
fn a_call_keeps_its_bases_where_the_builds_read_different_ones() -> Result<()> {
    const HEADER: &str = "##fileformat=VCFv4.2
##contig=<ID=chr1,length=249250621>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";
    let temp = TempDir::new()?;
    let (hg19, hg38) = ensure_reference_paths()?;
    let old_base = ReferenceGenome::open(&hg19, None)?.base("chr1", 169_519_049)?;
    let new_base = ReferenceGenome::open(&hg38, None)?.base("chr1", 169_549_811)?;
    assert_eq!((old_base, new_base), ('T', 'C'));

    let vcf = temp.child("input.vcf").path().to_path_buf();
    let bcf = temp.child("input.bcf").path().to_path_buf();
    let output = temp.child("output.vcf").path().to_path_buf();
    for (genotype, lifted) in [("0/0", "1/1"), ("0/1", "1/0"), ("1/1", "0/0")] {
        let record = format!("chr1\t169519049\trs6025\tT\tC\t.\tPASS\t.\tGT\t{genotype}\n");
        std::fs::write(&vcf, format!("{HEADER}{record}"))?;
        let mut config = base_config(vcf.clone(), hg19.clone(), bcf.clone());
        config.assembly = "GRCh37".into();
        config.input_build = Some("GRCh37".into());
        config.output_format = OutputFormat::Bcf;
        convert_dtc_file(config)?;

        for (input, format) in [(&vcf, InputFormat::Vcf), (&bcf, InputFormat::Bcf)] {
            let mut config = base_config(input.clone(), hg38.clone(), output.clone());
            config.input_format = format;
            config.input_build = Some("GRCh37".into());
            convert_dtc_file(config)?;
            let written = std::fs::read_to_string(&output)?;
            let rows = written.lines().filter(|line| !line.starts_with('#'));
            let row: Vec<&str> = rows.flat_map(|line| line.split('\t')).collect();
            assert_eq!(
                (row[1], row[3], row[4], row[9]),
                ("169549811", "C", "T", lifted),
                "{format:?} {genotype}"
            );
        }
    }
    Ok(())
}

/// Several chromosomes start with a stretch that is the same in both builds, and a file can have
/// more sites there than detection compares.
#[test]
#[serial]
fn sites_that_are_the_same_in_both_builds_do_not_count_for_detection() -> Result<()> {
    let temp = TempDir::new()?;
    let input = temp.child("input.vcf");
    let (hg19, hg38) = ensure_reference_paths()?;
    for (path, build) in [(hg19, "GRCh37"), (hg38, "GRCh38")] {
        let reference = ReferenceGenome::open(&path, None)?;
        for chrom in ["chr1", "chr9", "chr18"] {
            let shared = (20_001..).step_by(100).take(1_500);
            let telling = (75_000_001..).step_by(101).take(200);
            let mut positions = Vec::new();
            let mut refs = Vec::new();
            for position in shared.chain(telling) {
                let base = reference.base(chrom, position)?;
                if "ACGT".contains(base) {
                    positions.push(position);
                    refs.push(base);
                }
            }
            write_vcf(input.path(), chrom, &positions, &refs)?;
            let from_vcf = detect_build_from_variant_file(input.path(), InputFormat::Vcf)?;
            let export: Vec<Record> = positions
                .iter()
                .zip(&refs)
                .map(|(position, base)| Record {
                    id: None,
                    chromosome: chrom.to_string(),
                    position: *position,
                    genotype: format!("{base}{base}"),
                    metrics: None,
                })
                .collect();
            for detection in [from_vcf.unwrap(), detect_build_from_dtc(&export)?] {
                assert_eq!(detection.detected_build, build, "{chrom}: {detection:?}");
                assert!((100..=200).contains(&detection.sites), "{chrom}: {detection:?}");
                assert!(
                    detection.build_confidence() > DEFAULT_MIN_BUILD_CONFIDENCE,
                    "{chrom}: {detection:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
#[serial]
fn vcf_build_detection_triggers_liftover() -> Result<()> {
    let temp = TempDir::new()?;
    let (hg19_path, hg38_path) = ensure_reference_paths()?;
    let hg19 = ReferenceGenome::open(&hg19_path, None)?;
    let hg38 = ReferenceGenome::open(&hg38_path, None)?;

    let chain = ChainRegistry::new()?.get_chain("GRCh37", "GRCh38")?;
    let chrom = "chr1";
    let positions = find_positions_with_base_diff(&hg19, &hg38, Some(&chain), chrom, 20)?;
    let refs: Vec<char> = positions
        .iter()
        .map(|pos| hg19.base(chrom, *pos).unwrap().to_ascii_uppercase())
        .collect();

    let input_vcf = temp.child("input_hg19.vcf");
    write_vcf(input_vcf.path(), chrom, &positions, &refs)?;

    let output_vcf = temp.child("output_hg38.vcf");
    let config = base_config(
        input_vcf.path().to_path_buf(),
        hg38_path.clone(),
        output_vcf.path().to_path_buf(),
    );
    let summary = convert_dtc_file(config)?;
    assert_eq!(summary.emitted_records, positions.len());

    let first_pos = positions[0];
    let (expected_chrom, expected_pos_0, _) = chain
        .lift(chrom, first_pos - 1)
        .map_err(|e| anyhow::anyhow!("failed to lift expected position: {:?}", e))?;
    let expected_pos = expected_pos_0 + 1;
    let expected_id = format!("rs{}", first_pos);

    let output_data = std::fs::read_to_string(output_vcf.path())?;
    let (actual_chrom, actual_pos) =
        find_record_by_id(&output_data, &expected_id).context("missing lifted record")?;

    assert_eq!(actual_chrom, expected_chrom);
    assert_eq!(actual_pos, expected_pos);

    Ok(())
}

#[test]
#[serial]
fn vcf_build_detection_skips_liftover_when_matching() -> Result<()> {
    let temp = TempDir::new()?;
    let (hg19_path, hg38_path) = ensure_reference_paths()?;
    let hg19 = ReferenceGenome::open(&hg19_path, None)?;
    let hg38 = ReferenceGenome::open(&hg38_path, None)?;

    let chrom = "chr1";
    let positions = find_positions_with_base_diff(&hg19, &hg38, None, chrom, 20)?;
    let refs: Vec<char> = positions
        .iter()
        .map(|pos| hg38.base(chrom, *pos).unwrap().to_ascii_uppercase())
        .collect();

    let input_vcf = temp.child("input_hg38.vcf");
    write_vcf(input_vcf.path(), chrom, &positions, &refs)?;

    let output_vcf = temp.child("output_hg38.vcf");
    let config = base_config(
        input_vcf.path().to_path_buf(),
        hg38_path.clone(),
        output_vcf.path().to_path_buf(),
    );
    let summary = convert_dtc_file(config)?;
    assert_eq!(summary.emitted_records, positions.len());

    let first_pos = positions[0];
    let expected_id = format!("rs{}", first_pos);
    let output_data = std::fs::read_to_string(output_vcf.path())?;
    let (actual_chrom, actual_pos) =
        find_record_by_id(&output_data, &expected_id).context("missing record")?;

    assert_eq!(actual_chrom, chrom);
    assert_eq!(actual_pos, first_pos);

    Ok(())
}

/// Convert `records`, with `meta` in their header, against a genome that reads A except for
/// `other`: position, alleles and genotype of each row, and the summary.
fn convert_against(
    contig: (&str, usize),
    other: Option<(usize, char)>,
    meta: &str,
    records: &str,
    change: impl FnOnce(&mut ConversionConfig),
) -> Result<(Vec<String>, ConversionSummary)> {
    let temp = TempDir::new()?;
    let (name, length) = contig;
    let mut genome = "A".repeat(length);
    if let Some((position, base)) = other {
        genome.replace_range(position - 1..position, &base.to_string());
    }
    let reference = temp.child("ref.fa");
    reference.write_str(&format!(">{name}\n{genome}\n"))?;
    let input = temp.child("input.vcf");
    let columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S1";
    let text = format!("{columns}\n{records}\n").replace(' ', "\t");
    input.write_str(&format!("##fileformat=VCFv4.2\n{meta}{text}"))?;

    let output = temp.child("output.vcf").path().to_path_buf();
    let mut config = base_config(
        input.path().to_path_buf(),
        reference.path().to_path_buf(),
        output.clone(),
    );
    config.standardize = true;
    config.sex = Some(Sex::Female);
    change(&mut config);
    let summary = convert_dtc_file(config)?;
    let rows = std::fs::read_to_string(&output)?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .map(|row| format!("{} {}>{} {}", row[1], row[3], row[4], row[9]))
        .collect();
    Ok((rows, summary))
}

/// UCSC's hg19 has an older mitochondrial sequence of 16,571 bases, with other bases at the same
/// positions than the 16,569 that everyone else numbers on.
#[test]
fn a_mitochondrial_call_is_not_compared_with_the_other_sequence() -> Result<()> {
    let (hg19, revised) = (("chrM", 16_571), ("MT", 16_569));
    let old = "##contig=<ID=chrM,length=16571>\n";
    let new = "##contig=<ID=chrM,length=16569>\n";
    for (reference, meta, contig, kept) in [
        (hg19, "", "MT", None),
        (hg19, "##contig=<ID=MT,length=16569>\n", "MT", None),
        (hg19, new, "chrM", None),
        (hg19, old, "chrM", Some("8860 G>A 0/0")),
        (revised, "", "MT", Some("8860 G>A 0/0")),
        (revised, new, "chrM", Some("8860 G>A 0/0")),
        (revised, old, "chrM", None),
    ] {
        let record = format!("{contig} 8860 . A G . PASS . GT 1/1");
        let (rows, summary) =
            convert_against(reference, Some((8860, 'G')), meta, &record, |config| {
                config.assembly = "GRCh37".into();
                config.input_build = Some("GRCh37".into());
            })?;
        assert_eq!(rows, Vec::from_iter(kept), "{reference:?} {meta}{record}");
        assert_eq!(summary.reference_failures, usize::from(kept.is_none()));
    }
    Ok(())
}

#[test]
#[serial]
fn grch38s_chrm_keeps_its_positions_without_a_contig_length() -> Result<()> {
    let record = "chrM 1000 . A G . PASS . GT 1/1";
    let (rows, _) = convert_against(("MT", 16_569), None, "", record, |config| {
        config.assembly = "GRCh37".into();
        config.input_build = Some("GRCh38".into());
    })?;
    assert_eq!(rows, ["1000 A>G 1/1"]);
    Ok(())
}

/// A site that the input doesn't name was read as GRCh37's base, which can be another in GRCh38.
#[test]
#[serial]
fn sites_that_a_lifted_input_does_not_name_are_never_filled_in() -> Result<()> {
    let (_, hg38) = ensure_reference_paths()?;
    let genome = ReferenceGenome::open(&hg38, None)?;
    let alleles = |position| -> Result<(char, char)> {
        let base = genome.base("1", position)?;
        Ok((base, other_bases(base)[0]))
    };
    let (base, alt) = alleles(1_064_620)?;
    let lifted = format!("1064620 {base}>{alt} 0/1");
    let call = format!("1 1000000 . {base} {alt} . PASS . GT 0/1");
    let (block_base, block_alt) = alleles(1_064_750)?;
    let block = format!("1 1000130 . {block_base} . . . END=1000200 GT 0/0");
    let complete = "##pgsAbsentGenotypes=HomRef\n";
    let dir = TempDir::new()?;
    let panel = dir.child("panel.vcf");
    panel.write_str(&format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         1\t1064620\t.\t{base}\t{alt}\t.\t.\t.\n\
         1\t1064750\t.\t{block_base}\t{block_alt}\t.\t.\t.\n",
    ))?;
    for (meta, records, is_complete) in [
        ("", call.clone(), false),
        (complete, call.clone(), true),
        ("", format!("{call}\n{block}"), true),
    ] {
        let convert = |panel: Option<PathBuf>| {
            convert_against(("1", 1), None, meta, &records, |config| {
                config.reference_fasta = Some(hg38.clone());
                config.input_build = Some("GRCh37".into());
                config.panel = panel;
            })
        };
        let (rows, summary) = convert(None)?;
        assert!(rows.contains(&lifted), "{meta}{records}");
        let added = summary.changed_reference_records;
        assert_eq!(rows.len(), 1 + added, "{meta}{records}");
        assert!(added > 0 || meta.is_empty(), "{meta}{records}");
        let with_panel = convert(Some(panel.path().to_path_buf()));
        if is_complete {
            let error = format!("{:#}", with_panel.unwrap_err());
            assert!(error.contains("homozygous reference sites"), "{error}");
        } else {
            assert!(with_panel?.0.contains(&lifted));
        }
    }
    Ok(())
}

/// Lifting exchanges the alleles here, and must not make two copies of T out of no reads.
#[test]
#[serial]
fn a_call_without_a_read_stays_missing_where_the_reference_changed() -> Result<()> {
    let temp = TempDir::new()?;
    let (_, hg38) = ensure_reference_paths()?;
    let input = temp.child("input.vcf");
    let output = temp.child("output.vcf").path().to_path_buf();
    for (alt, meta) in [("C", ""), ("G", "##pgsAbsentGenotypes=HomRef\n")] {
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
        let record = format!("chr1\t169519049\t.\tT\t{alt}\t.\t.\t.\tGT:DP\t0/0:0\n");
        input.write_str(&format!("##fileformat=VCFv4.2\n{meta}{columns}{record}"))?;
        let mut config = base_config(input.path().to_path_buf(), hg38.clone(), output.clone());
        config.input_build = Some("GRCh37".into());
        config.sex = Some(Sex::Female);
        convert_dtc_file(config)?;
        let written = std::fs::read_to_string(&output)?;
        let row = written.lines().find(|line| line.contains("\t169549811\t"));
        let row: Vec<&str> = row.expect("factor V").split('\t').collect();
        let genotype = row[9].split(':').next();
        assert_eq!((row[3], row[4], genotype), ("C", "T", Some("./.")), "{alt}");
    }
    Ok(())
}

/// The person has GRCh37's base at factor V Leiden twice, which GRCh38 calls the variant.
#[test]
#[serial]
fn a_complete_file_gets_records_where_the_reference_changed() -> Result<()> {
    let temp = TempDir::new()?;
    let (_, hg38) = ensure_reference_paths()?;
    let input = temp.child("input.vcf");
    let output = temp.child("output.vcf").path().to_path_buf();
    for (meta, expected) in [
        ("##pgsAbsentGenotypes=HomRef\n", Some("C>T REFCHANGED 1/1")),
        ("", None),
    ] {
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
        let record = "chr1\t169519048\t.\tC\t<DEL>\t.\t.\t.\tGT\t0/1\n";
        input.write_str(&format!("##fileformat=VCFv4.2\n{meta}{columns}{record}"))?;
        let mut config = base_config(input.path().to_path_buf(), hg38.clone(), output.clone());
        config.input_build = Some("GRCh37".into());
        config.sex = Some(Sex::Female);
        let summary = convert_dtc_file(config)?;

        let written = std::fs::read_to_string(&output)?;
        let rows: Vec<Vec<&str>> = written
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').collect())
            .collect();
        // The one record of the input is not written, and the counts say so.
        assert_eq!(summary.changed_reference_records, rows.len());
        assert_eq!((summary.total_records, summary.emitted_records), (1, 0));
        assert_eq!((summary.variant_records, summary.reference_records), (0, 0));
        let found = rows.iter().find(|row| row[1] == "169549811");
        let found = found.map(|row| format!("{}>{} {} {}", row[3], row[4], row[7], row[9]));
        assert_eq!(found.as_deref(), expected);
        assert_eq!(written.contains("##INFO=<ID=REFCHANGED,"), expected.is_some());
    }
    Ok(())
}
