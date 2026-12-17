//! VCFs lifted from GRCh37 to GRCh38 over the real chain.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Result, anyhow, bail};
use convert_genome::cli::Sex;
use convert_genome::conversion::DEFAULT_MIN_BUILD_CONFIDENCE;
use convert_genome::dtc::Record;
use convert_genome::harmonize::complement;
use convert_genome::inference::{detect_build_from_dtc, detect_build_from_variant_file};
use convert_genome::input::InputFormat;
use convert_genome::liftover::ChainRegistry;
use convert_genome::reference::{ParBoundaries, ReferenceGenome};
use convert_genome::source_ref::load_source_reference;
use convert_genome::{ConversionConfig, ConversionSummary, OutputFormat, convert_dtc_file};
use serial_test::serial;
use tempfile::TempDir;

/// Write a VCF with these header lines and records, whose columns are parted by spaces.
fn write_vcf(dir: &TempDir, meta: &str, records: &str) -> Result<PathBuf> {
    let columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S1";
    let table = format!("{columns}\n{records}\n").replace(' ', "\t");
    let path = dir.path().join("input.vcf");
    fs::write(&path, format!("##fileformat=VCFv4.2\n{meta}{table}"))?;
    Ok(path)
}

/// Write a genome of one contig that reads A except for `other`.
fn write_genome(
    dir: &TempDir,
    (name, length): (&str, usize),
    other: Option<(usize, &str)>,
) -> Result<PathBuf> {
    let mut bases = "A".repeat(length);
    if let Some((position, base)) = other {
        bases.replace_range(position - 1..position, base);
    }
    let path = dir.path().join("ref.fa");
    fs::write(&path, format!(">{name}\n{bases}\n"))?;
    Ok(path)
}

/// Convert a woman's GRCh37 VCF to GRCh38.
fn config_for(input: &Path, reference: &Path) -> ConversionConfig {
    ConversionConfig {
        input_format: InputFormat::Vcf,
        reference_fasta: Some(reference.into()),
        input_build: Some("GRCh37".into()),
        sex: Some(Sex::Female),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(input.into(), input.with_file_name("output.vcf"))
    }
}

/// The records written, split into columns, and the summary.
fn convert(config: ConversionConfig) -> Result<(Vec<Vec<String>>, ConversionSummary)> {
    let output = config.output.clone();
    let summary = convert_dtc_file(config)?;
    let rows = fs::read_to_string(output)?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    Ok((rows, summary))
}

/// Position, alleles and genotype of every record.
fn calls(rows: &[Vec<String>]) -> Vec<String> {
    rows.iter()
        .map(|row| {
            let genotype = row[9].split(':').next().unwrap();
            format!("{} {}>{} {genotype}", row[1], row[3], row[4])
        })
        .collect()
}

/// The first 20 positions of chromosome 1 that can be lifted and read another base in GRCh38.
fn telling_positions(hg19: &ReferenceGenome, hg38: &ReferenceGenome) -> Result<Vec<u64>> {
    let chain = ChainRegistry::new()?.get_chain("GRCh37", "GRCh38")?;
    let mut positions = Vec::new();
    for position in 1..=1_000_000 {
        let bases = [hg19.base("chr1", position)?, hg38.base("chr1", position)?];
        if bases[0] != bases[1]
            && bases.iter().all(|base| "ACGT".contains(*base))
            && chain.lift("chr1", position - 1).is_ok()
        {
            positions.push(position);
            if positions.len() == 20 {
                return Ok(positions);
            }
        }
    }
    bail!("only {} positions differ", positions.len());
}

/// Heterozygotes whose REF is the base of `genome`, with the position in the ID.
fn records_at(genome: &ReferenceGenome, positions: &[u64]) -> Result<String> {
    let rows = positions.iter().map(|position| -> Result<String> {
        let reference = genome.base("chr1", *position)?;
        let others = ["A", "C", "G", "T"].into_iter();
        let others: Vec<_> = others.filter(|base| !base.contains(reference)).collect();
        let alts = others.join(",");
        Ok(format!(
            "chr1 {position} rs{position} {reference} {alts} . . . GT 0/1"
        ))
    });
    Ok(rows.collect::<Result<Vec<_>>>()?.join("\n"))
}

/// GRCh37 reads the rare allele of factor V Leiden (rs6025) and GRCh38 the common one, so lifting
/// swaps REF and ALT. The genotype has to change with them.
#[test]
#[serial]
fn a_call_keeps_its_bases_where_the_builds_read_different_ones() -> Result<()> {
    let meta = "##contig=<ID=chr1,length=249250621>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    let temp = TempDir::new()?;
    let hg19 = load_source_reference("GRCh37")?;
    let hg38 = load_source_reference("GRCh38")?;
    let bases = (
        hg19.base("chr1", 169_519_049)?,
        hg38.base("chr1", 169_549_811)?,
    );
    assert_eq!(bases, ('T', 'C'));

    for (genotype, lifted) in [("0/0", "1/1"), ("0/1", "1/0"), ("1/1", "0/0")] {
        let record = format!("chr1 169519049 rs6025 T C . PASS . GT {genotype}");
        let vcf = write_vcf(&temp, meta, &record)?;
        let bcf = temp.path().join("input.bcf");
        let mut config = config_for(&vcf, hg19.path());
        config.assembly = "GRCh37".into();
        config.output = bcf.clone();
        config.output_format = OutputFormat::Bcf;
        convert_dtc_file(config)?;

        for (input, format) in [(&vcf, InputFormat::Vcf), (&bcf, InputFormat::Bcf)] {
            let mut config = config_for(input, hg38.path());
            config.input_format = format;
            let written = calls(&convert(config)?.0);
            let expected = [format!("169549811 C>T {lifted}")];
            assert_eq!(written, expected, "{format:?} {genotype}");
        }
    }
    Ok(())
}

/// After lifting, REF is GRCh38's base in every record, so this could not be seen any more.
#[test]
#[serial]
fn records_on_the_other_strand_are_dropped_and_counted() -> Result<()> {
    let temp = TempDir::new()?;
    let hg19 = load_source_reference("GRCh37")?;
    let hg38 = load_source_reference("GRCh38")?;
    for turned in [0, 8] {
        let mut records = Vec::new();
        for i in 0..100_u64 {
            let position = 1_000_000 + 1_000 * i;
            let transition = |base| match base {
                'A' => 'G',
                'G' => 'A',
                'C' => 'T',
                _ => 'C',
            };
            let mut alleles = [hg19.base("chr1", position)?; 2];
            alleles[1] = transition(alleles[0]);
            if i < turned {
                alleles = alleles.map(complement);
            }
            let [base, alt] = alleles;
            // Without an ALT, such a record became a homozygote of the wrong base.
            let (alt, genotype) = match i % 2 {
                0 => (alt.to_string(), "0/1"),
                _ => (".".to_string(), "0/0"),
            };
            records.push(format!("chr1 {position} . {base} {alt} . . . GT {genotype}"));
        }
        let input = write_vcf(&temp, "", &records.join("\n"))?;
        let (rows, summary) = convert(config_for(&input, hg38.path()))?;
        assert_eq!(summary.liftover_snvs_checked, 100);
        assert_eq!(summary.liftover_other_strand, turned as usize);
        assert_eq!(summary.liftover_source_mismatch, 0);
        assert_eq!(rows.len(), 100 - turned as usize);
    }

    // Where GRCh37 reads A, this became A>T 1/1.
    let reads_a = |at: &u64| hg19.base("chr1", *at).is_ok_and(|base| base == 'A');
    let position = (1_000_000..1_001_000).find(reads_a).unwrap();
    let record = format!("chr1 {position} . T . . . . GT 0/0");
    let input = write_vcf(&temp, "", &record)?;
    let (rows, summary) = convert(config_for(&input, hg38.path()))?;
    assert_eq!((rows.len(), summary.liftover_other_strand), (0, 1));
    Ok(())
}

/// Several chromosomes start with a stretch that is the same in both builds, and a file can have
/// more sites there than detection compares.
#[test]
#[serial]
fn sites_that_are_the_same_in_both_builds_do_not_count_for_detection() -> Result<()> {
    let temp = TempDir::new()?;
    for build in ["GRCh37", "GRCh38"] {
        let reference = load_source_reference(build)?;
        for chrom in ["chr1", "chr9", "chr18"] {
            let shared = (20_001..).step_by(100).take(1_500);
            let telling = (75_000_001..).step_by(101).take(200);
            let (mut records, mut export) = (Vec::new(), Vec::new());
            for position in shared.chain(telling) {
                let base = reference.base(chrom, position)?;
                if "ACGT".contains(base) {
                    records.push(format!("{chrom} {position} . {base} . . . . GT 0/0"));
                    export.push(Record {
                        id: None,
                        chromosome: chrom.to_string(),
                        position,
                        genotype: format!("{base}{base}"),
                        metrics: None,
                    });
                }
            }
            let input = write_vcf(&temp, "", &records.join("\n"))?;
            let from_vcf = detect_build_from_variant_file(&input, InputFormat::Vcf)?.unwrap();
            for detection in [from_vcf, detect_build_from_dtc(&export)?] {
                assert_eq!(detection.detected_build, build, "{chrom}: {detection:?}");
                let is_clear = detection.build_confidence() > DEFAULT_MIN_BUILD_CONFIDENCE;
                assert!(
                    is_clear && (100..=200).contains(&detection.sites),
                    "{chrom}: {detection:?}"
                );
            }
            // A file with nothing else does not say which build it is.
            let input = write_vcf(&temp, "", &records[..100].join("\n"))?;
            let detection = detect_build_from_variant_file(&input, InputFormat::Vcf)?.unwrap();
            assert_eq!((detection.sites, detection.build_confidence()), (0, 0.5));
        }
    }
    Ok(())
}

#[test]
#[serial]
fn a_vcf_is_lifted_only_if_it_is_from_the_other_build() -> Result<()> {
    let temp = TempDir::new()?;
    let hg19 = load_source_reference("GRCh37")?;
    let hg38 = load_source_reference("GRCh38")?;
    let chain = ChainRegistry::new()?.get_chain("GRCh37", "GRCh38")?;
    let positions = telling_positions(&hg19, &hg38)?;
    let mut lifted = BTreeMap::new();
    for position in &positions {
        let place = chain.lift("chr1", position - 1);
        let (contig, place, _) = place.map_err(|error| anyhow!("{error:?}"))?;
        lifted.insert(format!("rs{position}"), format!("{contig}:{}", place + 1));
    }
    let kept: BTreeMap<_, _> = positions
        .iter()
        .map(|position| (format!("rs{position}"), format!("chr1:{position}")))
        .collect();
    assert_ne!(lifted, kept);
    for (source, expected) in [(&hg19, lifted), (&hg38, kept)] {
        let input = write_vcf(&temp, "", &records_at(source, &positions)?)?;
        let mut config = config_for(&input, hg38.path());
        config.input_build = None;
        config.sex = None;
        let (rows, summary) = convert(config)?;
        let places: BTreeMap<_, _> = rows
            .into_iter()
            .map(|row| (row[2].clone(), format!("{}:{}", row[0], row[1])))
            .collect();
        assert_eq!(places, expected);
        assert_eq!(summary.emitted_records, positions.len());
    }
    Ok(())
}

/// UCSC's hg19 has an older mitochondrial sequence of 16,571 bases, with other bases at the same
/// positions than the 16,569 that everyone else numbers on.
#[test]
fn a_mitochondrial_call_is_not_compared_with_the_other_sequence() -> Result<()> {
    let temp = TempDir::new()?;
    let (hg19, revised) = (("chrM", 16_571), ("MT", 16_569));
    let old = "##contig=<ID=chrM,length=16571>\n";
    let new = "##contig=<ID=chrM,length=16569>\n";
    for (genome, meta, contig, is_kept) in [
        (hg19, "", "MT", false),
        (hg19, "##contig=<ID=MT,length=16569>\n", "MT", false),
        (hg19, new, "chrM", false),
        (hg19, old, "chrM", true),
        (revised, "", "MT", true),
        (revised, new, "chrM", true),
        (revised, old, "chrM", false),
    ] {
        let record = format!("{contig} 8860 . A G . PASS . GT 1/1");
        let input = write_vcf(&temp, meta, &record)?;
        let reference = write_genome(&temp, genome, Some((8860, "G")))?;
        let mut config = config_for(&input, &reference);
        config.assembly = "GRCh37".into();
        config.standardize = true;
        let (rows, summary) = convert(config)?;
        let written = calls(&rows);
        let expected = Vec::from_iter(is_kept.then_some("8860 G>A 0/0"));
        assert_eq!(written, expected, "{genome:?} {meta}{record}");
        assert_eq!(summary.reference_failures, usize::from(!is_kept));
    }
    Ok(())
}

/// GRCh37's `chrM` can be either sequence, and without a length in the header the REF bases tell.
#[test]
#[serial]
fn a_chrm_without_a_length_is_the_sequence_that_has_its_bases() -> Result<()> {
    let temp = TempDir::new()?;
    let hg19 = load_source_reference("GRCh37")?;
    let hg38 = load_source_reference("GRCh38")?;
    let chain = ChainRegistry::new()?.get_chain("GRCh37", "GRCh38")?;
    let reads_the_same = |at: &u64| -> bool {
        let bases = [&hg19, &hg38].map(|genome| genome.base("chrM", *at).unwrap());
        bases[0] == bases[1]
    };
    let (same, telling): (Vec<u64>, Vec<u64>) = (8_000..8_040).partition(reads_the_same);
    let lifted: Vec<u64> = telling
        .iter()
        .map(|at| -> Result<u64> { Ok(chain.lift("chrM", at - 1)?.1 + 1) })
        .collect::<Result<_>>()?;
    assert_ne!(lifted, telling);

    for (genome, positions, expected) in [
        (&hg19, &telling, &lifted),
        (&hg38, &telling, &telling),
        (&hg38, &same, &Vec::new()),
    ] {
        let records = positions.iter().map(|at| -> Result<String> {
            let base = genome.base("chrM", *at)?;
            let alt = if base == 'A' { 'C' } else { 'A' };
            Ok(format!("chrM {at} . {base} {alt} . . . GT 1/1"))
        });
        let records = records.collect::<Result<Vec<_>>>()?.join("\n");
        let input = write_vcf(&temp, "", &records)?;
        let (rows, summary) = convert(config_for(&input, hg38.path()))?;
        let written: Vec<u64> = rows
            .iter()
            .map(|row| row[1].parse())
            .collect::<Result<_, _>>()?;
        assert_eq!(&written, expected);
        let left_out = positions.len() - expected.len();
        assert_eq!(summary.liftover_ambiguous, left_out);
    }
    Ok(())
}

/// The first and the last base of the part of X that only women have twice, in each older build.
#[test]
#[serial]
fn the_pseudoautosomal_regions_of_x_lift_to_each_other() -> Result<()> {
    let grch38 = ParBoundaries::new("GRCh38")?;
    for (build, first, last) in [
        ("NCBI36", 2_709_521, 154_584_237),
        ("GRCh37", 2_699_521, 154_931_043),
    ] {
        let limits = ParBoundaries::new(build)?;
        let chain = ChainRegistry::new()?.get_chain(build, "GRCh38")?;
        for (position, is_par) in [
            (first - 1, true),
            (first, false),
            (last, false),
            (last + 1, true),
        ] {
            assert_eq!(limits.is_par("X", position), is_par, "{build} {position}");
            let (contig, lifted, _) = chain.lift("chrX", position - 1)?;
            assert_eq!(contig, "chrX");
            assert_eq!(grch38.is_par("X", lifted + 1), is_par, "{build} {position}");
        }
    }
    assert!(ParBoundaries::new("T2T-CHM13v2.0").is_err());
    Ok(())
}

#[test]
#[serial]
fn grch38s_chrm_keeps_its_positions_without_a_contig_length() -> Result<()> {
    let temp = TempDir::new()?;
    let input = write_vcf(&temp, "", "chrM 1000 . A G . PASS . GT 1/1")?;
    let reference = write_genome(&temp, ("MT", 16_569), None)?;
    let mut config = config_for(&input, &reference);
    config.assembly = "GRCh37".into();
    config.input_build = Some("GRCh38".into());
    config.standardize = true;
    assert_eq!(calls(&convert(config)?.0), ["1000 A>G 1/1"]);
    Ok(())
}

/// A site that the input doesn't name was read as GRCh37's base, which can be another in GRCh38.
#[test]
#[serial]
fn sites_that_a_lifted_input_does_not_name_are_never_filled_in() -> Result<()> {
    let temp = TempDir::new()?;
    let hg38 = load_source_reference("GRCh38")?;
    let site = |position| -> Result<(char, char)> {
        let base = hg38.base("1", position)?;
        Ok((base, if base == 'A' { 'C' } else { 'A' }))
    };
    let (base, alt) = site(1_064_620)?;
    let lifted = format!("1064620 {base}>{alt} 0/1");
    let variant = format!("1 1000000 . {base} {alt} . PASS . GT 0/1");
    let (block_base, block_alt) = site(1_064_750)?;
    let block = format!("1 1000130 . {block_base} . . . END=1000200 GT 0/0");
    let panel = temp.path().join("panel.vcf");
    let sites = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
1\t1064620\t.\t{base}\t{alt}\t.\t.\t.\n1\t1064750\t.\t{block_base}\t{block_alt}\t.\t.\t.\n"
    );
    fs::write(&panel, sites)?;
    for (meta, records, is_complete) in [
        ("", variant.clone(), false),
        ("##pgsAbsentGenotypes=HomRef\n", variant.clone(), true),
        ("", format!("{variant}\n{block}"), true),
    ] {
        let input = write_vcf(&temp, meta, &records)?;
        let mut config = config_for(&input, hg38.path());
        let (rows, summary) = convert(config.clone())?;
        assert!(calls(&rows).contains(&lifted), "{meta}{records}");
        let added = summary.changed_reference_records;
        assert_eq!(rows.len(), 1 + added, "{meta}{records}");
        assert!(added > 0 || meta.is_empty(), "{meta}{records}");

        config.panel = Some(panel.clone());
        let with_panel = convert(config);
        if is_complete {
            let error = format!("{:#}", with_panel.unwrap_err());
            assert!(error.contains("homozygous reference sites"), "{error}");
        } else {
            assert!(calls(&with_panel?.0).contains(&lifted));
        }
    }
    Ok(())
}

/// Lifting exchanges the alleles here, and must not make two copies of T out of no reads.
#[test]
#[serial]
fn a_call_without_a_read_stays_missing_where_the_reference_changed() -> Result<()> {
    let temp = TempDir::new()?;
    let hg38 = load_source_reference("GRCh38")?;
    for (alt, meta) in [("C", ""), ("G", "##pgsAbsentGenotypes=HomRef\n")] {
        let record = format!("chr1 169519049 . T {alt} . . . GT:DP 0/0:0");
        let input = write_vcf(&temp, meta, &record)?;
        let (rows, _) = convert(config_for(&input, hg38.path()))?;
        let written = calls(&rows);
        let factor_v = written.iter().find(|call| call.starts_with("169549811 "));
        assert_eq!(factor_v.unwrap(), "169549811 C>T ./.", "{alt}");
    }
    Ok(())
}

/// The person has GRCh37's base at factor V Leiden twice, which GRCh38 calls the variant.
#[test]
#[serial]
fn a_complete_file_gets_records_where_the_reference_changed() -> Result<()> {
    let temp = TempDir::new()?;
    let hg38 = load_source_reference("GRCh38")?;
    for (meta, expected) in [
        ("##pgsAbsentGenotypes=HomRef\n", Some("C>T REFCHANGED 1/1")),
        ("", None),
    ] {
        let record = "chr1 169519048 . C <DEL> . . . GT 0/1";
        let config = config_for(&write_vcf(&temp, meta, record)?, hg38.path());
        let output = config.output.clone();
        let (rows, summary) = convert(config)?;
        // The one record of the input is not written, and the counts say so.
        assert_eq!(summary.changed_reference_records, rows.len());
        assert_eq!((summary.total_records, summary.emitted_records), (1, 0));
        assert_eq!((summary.variant_records, summary.reference_records), (0, 0));
        let found = rows.iter().find(|row| row[1] == "169549811");
        let found = found.map(|row| format!("{}>{} {} {}", row[3], row[4], row[7], row[9]));
        assert_eq!(found.as_deref(), expected);
        let is_described = fs::read_to_string(output)?.contains("##INFO=<ID=REFCHANGED,");
        assert_eq!(is_described, expected.is_some());
    }
    Ok(())
}
