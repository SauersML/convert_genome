//! Whole conversions of small made-up files.

use std::fs;
use std::io::{Cursor, Write};
use std::path::{Path, PathBuf};

use anyhow::Result;
use convert_genome::cli::Sex;
use convert_genome::inference::{
    detect_build_from_variant_file, infer_sex_detail_from_variant_file,
};
use convert_genome::input::InputFormat;
use convert_genome::{ConversionConfig, OutputFormat, convert_dtc_file};
use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use noodles::{bcf, bgzf, vcf};
use rayon::ThreadPoolBuilder;
use tempfile::TempDir;
use zip::CompressionMethod::{Deflated, Stored};

const REFERENCE: &str = ">chr1\nACGTACGT\n>chr2\nTTTTCCCC\n";

fn write(dir: &TempDir, name: &str, text: &str) -> Result<PathBuf> {
    let path = dir.path().join(name);
    fs::write(&path, text)?;
    Ok(path)
}

/// A chromosome 1 that reads `base` everywhere.
fn write_reference_of(dir: &TempDir, base: &str) -> Result<PathBuf> {
    write(dir, "ref.fa", &format!(">1\n{}\n", base.repeat(2000)))
}

/// Rows of a VCF from `POS REF ALT FILTER INFO FORMAT sample`.
fn vcf_body(rows: &[&str]) -> String {
    rows.iter()
        .map(|row| {
            let columns: Vec<_> = row.split(' ').collect();
            let (site, rest) = columns.split_at(3);
            let (pos, alleles) = (site[0], site[1..].join("\t"));
            format!("1\t{pos}\t.\t{alleles}\t.\t{}\n", rest.join("\t"))
        })
        .collect()
}

fn write_panel(dir: &TempDir, body: &str) -> Result<PathBuf> {
    let header = "##fileformat=VCFv4.2\n\
##contig=<ID=1,length=2000>\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ALT count\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\n";
    write(dir, "panel_sites.vcf", &format!("{header}{body}"))
}

fn write_sample_vcf(dir: &TempDir, meta: &str, body: &str) -> Result<PathBuf> {
    let header = format!(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=2000>\n{meta}\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    write(dir, "sample.vcf", &format!("{header}{body}"))
}

/// `vcf` as a BCF beside it.
fn as_bcf(vcf: &Path) -> Result<PathBuf> {
    use noodles::vcf::variant::io::Write as _;

    let bcf = vcf.with_extension("bcf");
    let mut reader = vcf::io::Reader::new(std::io::BufReader::new(fs::File::open(vcf)?));
    let header = reader.read_header()?;
    let mut writer = bcf::io::Writer::new(fs::File::create(&bcf)?);
    writer.write_header(&header)?;
    let mut record = vcf::variant::RecordBuf::default();
    while reader.read_record_buf(&header, &mut record)? != 0 {
        writer.write_variant_record(&header, &record)?;
    }
    writer.try_finish()?;
    Ok(bcf)
}

/// Convert a woman's GRCh38 file, whose name tells its format, to `output` beside it.
fn config_for(input: &Path, reference: &Path, output: &str) -> ConversionConfig {
    let name = input.file_name().unwrap().to_string_lossy();
    let input_format = if name.contains(".bcf") {
        InputFormat::Bcf
    } else if name.contains(".vcf") {
        InputFormat::Vcf
    } else {
        InputFormat::Dtc
    };
    ConversionConfig {
        input_format,
        reference_fasta: Some(reference.into()),
        input_build: Some("GRCh38".into()),
        sex: Some(Sex::Female),
        // Most arrays here are too small to show their strand.
        alleles_as_written: true,
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(input.into(), input.with_file_name(output))
    }
}

/// The records of a VCF, split into columns.
fn vcf_rows(path: &Path) -> Result<Vec<Vec<String>>> {
    Ok(fs::read_to_string(path)?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect())
}

fn column(vcf: &Path, index: usize) -> Result<Vec<String>> {
    let rows = vcf_rows(vcf)?.into_iter();
    Ok(rows.map(|mut row| row.swap_remove(index)).collect())
}

/// Position, REF, ALT and genotype of every record of a VCF.
fn calls(vcf: &Path) -> Result<Vec<String>> {
    let rows = vcf_rows(vcf)?.into_iter();
    Ok(rows
        .map(|row| {
            let genotype = row[9].split(':').next().unwrap();
            [&row[1], &row[3], &row[4], genotype].join(" ")
        })
        .collect())
}

#[test]
fn array_calls_become_records() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let rows = "rs1\t1\t2\tCC\nrs2\t1\t3\tAG\nrs3\t2\t4\tTT\n";
    let input = write(&temp, "array.txt", rows)?;
    let mut config = config_for(&input, &reference, "out.vcf");
    // The program has to find the build itself.
    config.input_build = None;
    let output = config.output.clone();
    let summary = convert_dtc_file(config)?;
    let counts = (summary.variant_records, summary.reference_records);
    assert_eq!(counts, (1, 2));
    assert_eq!(calls(&output)?, ["2 C . 0/0", "3 G A 1/0", "4 T . 0/0"]);
    Ok(())
}

#[test]
fn an_empty_array_file_becomes_a_vcf_without_records() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let input = write(&temp, "array.txt", "")?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.input_build = None;
    let output = config.output.clone();
    assert_eq!(convert_dtc_file(config)?.total_records, 0);
    assert!(fs::read_to_string(&output)?.contains("#CHROM\tPOS"));
    assert!(vcf_rows(&output)?.is_empty());
    Ok(())
}

/// A VCF cannot hold an ID with a space, so its row is left out and counted. One such row used to
/// end the whole conversion.
#[test]
fn only_rows_with_an_impossible_id_are_left_out() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let joined = "rs1;SNP1-2\t1\t2\tCT\nrs3,SNP1-3\t1\t3\tAG\n";
    let spaced = "rs1,1,2,CC\nrs2 bad,1,3,AG\nrs3,2,4,TT\n";
    let report = "[Header]\nGSGT Version,2.0.5\nNum Samples,1\n[Data]\n\
Sample ID,SNP Name,Chr,Position,Allele1 - Plus,Allele2 - Plus\n\
S1,rs1,1,2,C,C\nS1,rs2 bad,1,3,A,G\nS1,rs3,2,4,T,T\n";
    for (text, format, errors, expected) in [
        (joined, InputFormat::Dtc, 0, ["rs1;SNP1-2", "rs3,SNP1-3"]),
        (spaced, InputFormat::Dtc, 1, ["rs1", "rs3"]),
        (report, InputFormat::GenomeStudio, 1, ["rs1", "rs3"]),
    ] {
        let input = write(&temp, "array.txt", text)?;
        let mut config = config_for(&input, &reference, "out.vcf");
        config.input_format = format;
        let output = config.output.clone();
        assert_eq!(convert_dtc_file(config)?.parse_errors, errors, "{text}");
        assert_eq!(column(&output, 2)?, expected);
    }
    Ok(())
}

#[test]
fn unknown_chromosomes_are_counted() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let rows = "rs1\tUn\t1\tAA\nrs2\t1\t1\tAA\nrs3\t1\t2\tCC\nrs4\t1\t3\tGG\n";
    let input = write(&temp, "array.txt", rows)?;
    let summary = convert_dtc_file(config_for(&input, &reference, "out.vcf"))?;
    let counts = (summary.unknown_chromosomes, summary.emitted_records);
    assert_eq!(counts, (1, 3));
    Ok(())
}

#[test]
fn plink_output_keeps_homozygous_reference_calls_unless_only_variants_are_wanted() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    // A homozygous reference call, a heterozygote and a missing call.
    let rows = "rs1\t1\t1\tAA\nrs2\t1\t2\tCT\nrs3\t1\t3\t--\n";
    let input = write(&temp, "array.txt", rows)?;
    let convert = |name: &str, include_reference_sites| -> Result<_> {
        let mut config = config_for(&input, &reference, name);
        config.output_format = OutputFormat::Plink;
        config.include_reference_sites = include_reference_sites;
        let output = config.output.clone();
        let summary = convert_dtc_file(config)?;
        let bim: Vec<String> = fs::read_to_string(output.with_extension("bim"))?
            .lines()
            .map(|row| row.split('\t').skip(1).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(summary.emitted_records, bim.len());
        Ok((bim, fs::read(output.with_extension("bed"))?.split_off(3)))
    };

    let (bim, bed) = convert("all", true)?;
    assert_eq!(bim, ["rs1 0 1 A 0", "rs2 0 2 C T", "rs3 0 3 G 0"]);
    assert_eq!(bed, [0b00, 0b10, 0b01]);

    let (bim, bed) = convert("variants", false)?;
    assert_eq!(bim, ["rs2 0 2 C T"]);
    assert_eq!(bed, [0b10]);
    Ok(())
}

#[test]
fn plink_output_keeps_the_dots_of_its_name() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let input = write(&temp, "array.txt", "rs1\t1\t2\tCT\n")?;
    let folder = temp.path().join("run.v1.0");
    fs::create_dir(&folder)?;
    for name in ["genotypes", "family.sample1", "family.sample2", "named.bed"] {
        let mut config = config_for(&input, &reference, &format!("run.v1.0/{name}"));
        config.output_format = OutputFormat::Plink;
        convert_dtc_file(config)?;
    }
    let mut written: Vec<_> = fs::read_dir(&folder)?
        .map(|entry| Ok(entry?.file_name().into_string().unwrap()))
        .collect::<Result<_>>()?;
    written.sort();
    let expected: Vec<_> = ["family.sample1", "family.sample2", "genotypes", "named"]
        .iter()
        .flat_map(|name| [".bed", ".bim", ".fam", "_report.json"].map(|end| format!("{name}{end}")))
        .collect();
    assert_eq!(written, expected);
    Ok(())
}

/// Conversion writes one genome, so more than one sample is refused and never merged into one.
#[test]
fn files_with_two_samples_are_refused() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let text = "##fileformat=VCFv4.2\n\
##contig=<ID=chr1,length=8>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
chr1\t2\trs1\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1\n\
chr1\t3\trs2\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\n";
    let vcf = write(&temp, "cohort.vcf", text)?;
    for input in [as_bcf(&vcf)?, vcf] {
        let result = convert_dtc_file(config_for(&input, &reference, "out.vcf"));
        let error = result.unwrap_err().to_string();
        assert!(error.contains("has 2 samples"), "{input:?}: {error}");
    }
    Ok(())
}

/// Tools write BCF with and without BGZF around it. The input is unpacked before a BCF reader
/// sees it, which must not unpack it again.
#[test]
fn a_bcf_reads_like_the_same_vcf_bgzipped_or_not() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let rows = "rs1\t1\t2\tCC\nrs2\t1\t3\tAG\nrs3\t2\t4\tTT\n";
    let dtc = write(&temp, "array.txt", rows)?;

    let config = config_for(&dtc, &reference, "in.vcf");
    let vcf = config.output.clone();
    convert_dtc_file(config)?;
    let mut config = config_for(&dtc, &reference, "in.bcf");
    config.output_format = OutputFormat::Bcf;
    let bgzipped = config.output.clone();
    convert_dtc_file(config)?;
    assert_eq!(fs::read(&bgzipped)?[..2], [0x1f, 0x8b]);
    let unpacked = temp.path().join("in.u.bcf");
    let mut decoder = MultiGzDecoder::new(fs::File::open(&bgzipped)?);
    std::io::copy(&mut decoder, &mut fs::File::create(&unpacked)?)?;
    assert_eq!(fs::read(&unpacked)?[..3], *b"BCF");

    let read = |input: &Path| -> Result<_> {
        let config = config_for(input, &reference, "out.vcf");
        let (format, output) = (config.input_format, config.output.clone());
        convert_dtc_file(config)?;
        let build = detect_build_from_variant_file(input, format)?;
        let sex = infer_sex_detail_from_variant_file(input, format, "GRCh38")?;
        Ok((vcf_rows(&output)?, format!("{build:?} {sex:?}")))
    };
    let expected = read(&vcf)?;
    assert_eq!(expected.0.len(), 3);
    assert_eq!(read(&bgzipped)?, expected);
    assert_eq!(read(&unpacked)?, expected);
    Ok(())
}

/// More records than the sorter keeps in memory and many more than a parallel batch, in falling
/// order, so that they are sorted across several files on disk.
#[test]
fn four_threads_write_the_same_file_as_one() -> Result<()> {
    const SITES: usize = 120_000;
    let temp = TempDir::new()?;
    let bases = "A".repeat(SITES);
    let reference = write(&temp, "ref.fa", &format!(">1\n{bases}\n>2\n{bases}\n"))?;
    let rows: String = (1..=SITES)
        .rev()
        .map(|pos| format!("rs1_{pos}\t1\t{pos}\tAA\nrs2_{pos}\t2\t{pos}\tAG\n"))
        .collect();
    let input = write(&temp, "array.txt", &rows)?;
    for standardize in [false, true] {
        let convert = |threads| -> Result<_> {
            let mut config = config_for(&input, &reference, "out.vcf");
            config.standardize = standardize;
            let output = config.output.clone();
            let pool = ThreadPoolBuilder::new().num_threads(threads).build()?;
            let summary = pool.install(|| convert_dtc_file(config))?;
            assert_eq!(summary.emitted_records, 2 * SITES);
            Ok(fs::read(output)?)
        };
        // Not assert_eq, which would print both files.
        assert!(convert(1)? == convert(4)?, "standardize={standardize}");
    }
    Ok(())
}

/// Convert against a panel, on a reference that reads A everywhere.
fn convert_vcf_against_panel(
    temp: &TempDir,
    input: PathBuf,
    panel: PathBuf,
) -> Result<Vec<String>> {
    let reference = write_reference_of(temp, "A")?;
    let mut config = config_for(&input, &reference, "out_panel.vcf");
    config.standardize = true;
    config.panel = Some(panel);
    let output = config.output.clone();
    convert_dtc_file(config)?;
    calls(&output)
}

#[test]
fn an_array_call_beside_a_panel_indel_keeps_both_alleles() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "T")?;
    let panel = write_panel(&temp, &vcf_body(&["1500 T TA . . GT 0/0"]))?;
    let rows: String = (1..=2000)
        .map(|pos| {
            let call = if pos == 1500 { "AG" } else { "TT" };
            format!("rs{pos}\t1\t{pos}\t{call}\n")
        })
        .collect();
    let input = write(&temp, "array.txt", &rows)?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.standardize = true;
    config.panel = Some(panel);
    let output = config.output.clone();
    convert_dtc_file(config)?;
    assert_eq!(calls(&output)?[1499], "1500 T A,G 1/2");
    Ok(())
}

#[test]
fn a_call_that_fits_no_panel_allele_is_left_missing() -> Result<()> {
    // G is not a panel allele on either strand, so imputation has to fill the call. The panel
    // could not represent it as a private genotype of three alleles.
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "T")?;
    let panel = write_panel(&temp, &vcf_body(&["1500 T A PASS AC=20;AN=100 GT 0/0"]))?;
    let input = write_sample_vcf(&temp, "", &vcf_body(&["1500 T A,G PASS . GT 1/2"]))?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.standardize = true;
    config.panel = Some(panel);
    let output = config.output.clone();
    convert_dtc_file(config)?;
    assert_eq!(calls(&output)?, ["1500 T A ./."]);
    Ok(())
}

/// The C of an A/C call was once complemented to the G of a panel record A>G.
#[test]
fn an_a_c_call_never_becomes_a_g() -> Result<()> {
    let temp = TempDir::new()?;
    let (c, g) = (
        "1500 A C PASS AC=30;AN=100 GT 0/1",
        "1500 A G PASS AC=5;AN=100 GT 0/0",
    );
    for (sites, expected) in [(vec![c, g], "1500 A C 0/1"), (vec![g], "1500 A G ./.")] {
        let panel = write_panel(&temp, &vcf_body(&sites))?;
        let input = write_sample_vcf(&temp, "", &vcf_body(&["1500 A C PASS . GT 0/1"]))?;
        let written = convert_vcf_against_panel(&temp, input, panel)?;
        assert_eq!(written, [expected]);
    }
    Ok(())
}

/// The panel's records at one position each count the copies of their own ALT, once.
#[test]
fn a_known_strand_gives_every_panel_record_its_copies() -> Result<()> {
    let temp = TempDir::new()?;
    let g = "1500 A G PASS AC=5;AN=100 GT 0/0";
    let both = [g, "1500 A C PASS AC=5;AN=100 GT 0/0"];
    let (g, both) = (vcf_body(&[g]), vcf_body(&both));
    let known = "##pgsStrandFlipPrior=0\n";
    for (meta, panel, input, expected) in [
        (known, &g, "A G 0/1;A C 0/0", "G 0/1"),
        (known, &g, "A C 0/0;A G 0/1", "G 0/1"),
        (known, &g, "A G 1/0;A C 0/1", "G 1/0"),
        (known, &g, "A G,C 1/2", "G 1/0"),
        (known, &g, "A C 1/1", "G 0/0"),
        (known, &g, "A G ./1", "G ./."),
        ("", &g, "A G 0/.", "G ./."),
        (known, &g, "A G ./.;A C 0/1", "G ./."),
        (known, &g, "A G 1/1;A C 0/1", "G ./."),
        (known, &g, "A * 0/1", "G ./."),
        (known, &g, "A G,* 1/2", "G 1/0"),
        (known, &g, "AAA GAA 0/1", "G 0/1"),
        (known, &both, "A G 0/1;A C 0/0", "C 0/0;G 0/1"),
        (known, &both, "A G,C 1/2", "C 0/1;G 1/0"),
        (known, &both, "A . 0/0", "C 0/0;G 0/0"),
        // Without that line an allele that the panel lacks may be a strand error.
        ("", &g, "A G 0/1;A C 0/0", "G 0/1"),
        ("", &g, "A G,C 1/2", "G ./."),
        ("", &g, "A C 1/1", "G ./."),
        ("", &both, "A G,C 1/2", "G ./."),
    ] {
        let rows: Vec<String> = input
            .split(';')
            .map(|line| {
                let (alleles, genotype) = line.rsplit_once(' ').unwrap();
                format!("1500 {alleles} PASS . GT {genotype}")
            })
            .collect();
        let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
        let vcf = write_sample_vcf(&temp, meta, &vcf_body(&rows))?;
        let mut written = convert_vcf_against_panel(&temp, vcf, write_panel(&temp, panel)?)?;
        written.sort();
        let expected: Vec<_> = expected
            .split(';')
            .map(|call| format!("1500 A {call}"))
            .collect();
        assert_eq!(written, expected, "{meta}{input}");
    }
    Ok(())
}

/// Files, panels and references can call X and the mitochondrion by different names.
#[test]
fn a_complete_call_set_fills_the_panel_under_every_contig_name() -> Result<()> {
    let temp = TempDir::new()?;
    let vcf = |name: &str, meta: &str, records: &[(&str, u32, &str)]| {
        let rows = records.iter().map(|(contig, position, genotype)| {
            format!("{contig} {position} . A G . PASS . GT {genotype}\n").replace(' ', "\t")
        });
        let columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S\n".replace(' ', "\t");
        let gt = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
        let rows: String = rows.collect();
        write(&temp, name, &format!("##fileformat=VCFv4.2\n{meta}{gt}{columns}{rows}"))
    };
    let filled = ["3 A G 0", "7 A G 1"];
    for (reference, panel, input, length, expected) in [
        ("MT", "MT", "chrM", 16_569, &filled[..]),
        ("chrM", "MT", "MT", 16_569, &filled),
        ("MT", "chrM", "MT", 16_569, &filled),
        ("chrM", "chrM", "26", 16_569, &filled),
        // The mitochondrion of UCSC's hg19 has other positions.
        ("MT", "chrM", "MT", 16_571, &filled[1..]),
        ("X", "X", "XY", 16_569, &filled),
        ("chrX", "X", "25", 16_569, &filled),
    ] {
        let genome = format!(">{reference}\n{}\n", "A".repeat(16_569));
        let genome = write(&temp, "ref.fa", &genome)?;
        let meta = format!("##contig=<ID={panel},length={length}>\n");
        let sites = vcf("panel.vcf", &meta, &[(panel, 3, "0/1"), (panel, 7, "0/1")])?;
        let meta = "##pgsAbsentGenotypes=HomRef\n";
        let input = vcf("sample.vcf", meta, &[(input, 7, "1/1")])?;
        for standardize in [false, true] {
            let mut config = config_for(&input, &genome, "out.vcf");
            config.standardize = standardize;
            config.panel = Some(sites.clone());
            let output = config.output.clone();
            convert_dtc_file(config)?;
            let mut written = calls(&output)?;
            // One copy or two, as the sex and the contig have it.
            written.iter_mut().for_each(|call| call.truncate(filled[0].len()));
            assert_eq!(written, expected, "{reference} {panel} {length} {standardize}");
        }
    }
    Ok(())
}

#[test]
fn the_input_header_strand_prior_drives_flips_and_palindromes() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        &vcf_body(&[
            "100 A G PASS AC=20;AN=100 GT 0/0",
            "200 A T PASS AC=5;AN=100 GT 0/0",
        ]),
    )?;
    // On the reverse strand, a homozygous G at the A>G site reads C/C. The other call is a rare
    // homozygote.
    let body = vcf_body(&["100 A C PASS . GT 1/1", "200 A T PASS . GT 1/1"]);
    for (meta, expected) in [
        // Every call is on the reference's strand: C fits nothing, and T/T is what it says.
        ("", ["100 A G ./.", "200 A T 1/1"]),
        // Of all sites, 8% are reversed: C/C is G/G, and T/T is as likely a reversed A/A.
        (
            "##pgsStrandFlipPrior=0.08\n",
            ["100 A G 1/1", "200 A T ./."],
        ),
    ] {
        let input = write_sample_vcf(&temp, meta, &body)?;
        let written = convert_vcf_against_panel(&temp, input, panel.clone())?;
        assert_eq!(written, expected, "{meta}");
    }
    Ok(())
}

#[test]
fn a_complete_call_set_gets_every_absent_panel_site_as_hom_ref() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        &vcf_body(&[
            "100 A G PASS AC=20;AN=100 GT 0/0",
            "100 A C PASS AC=2;AN=100 GT 0/0",
            "200 A C PASS AC=20;AN=100 GT 0/0",
            "300 A T PASS AC=20;AN=100 GT 0/0",
            "500 A G PASS AC=20;AN=100 GT 0/0",
            "501 A G PASS AC=20;AN=100 GT 0/0",
            "600 A G PASS AC=20;AN=100 GT 0/0",
        ]),
    )?;
    let input = write_sample_vcf(
        &temp,
        "##pgsAbsentGenotypes=HomRef\n",
        // A het at a split site, a no-call block over 250-350, a deletion
        // anchored at 500 that removes 501-502, and a no-call at 600.
        &vcf_body(&[
            "100 A G PASS . GT 0/1",
            "250 A <*> PASS END=350 GT ./.",
            "500 AAA A PASS . GT 0/1",
            "600 A G PASS . GT ./.",
        ]),
    )?;
    let mut written = convert_vcf_against_panel(&temp, input, panel)?;
    written.sort();
    let expected = [
        // The other record of the split site has none of its ALT.
        "100 A C 0/0",
        "100 A G 0/1",
        // Absent and outside every block.
        "200 A C 0/0",
        // Inside the block, which is not written itself.
        "300 A T ./.",
        // The deletion's anchor is intact. The base it deletes is not known.
        "500 A G 0/0",
        "500 AAA A 0/1",
        "501 A G ./.",
        "600 A G ./.",
    ];
    assert_eq!(written, expected);
    Ok(())
}

/// In a complete call set a panel site counts as homozygous reference unless the input says
/// otherwise, so every record that says so has to reach the panel, whatever the output leaves out.
#[test]
fn a_missing_call_in_a_complete_call_set_never_becomes_hom_ref() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        &vcf_body(&[
            "100 A G PASS AC=20;AN=100 GT 0/0",
            "200 A C PASS AC=20;AN=100 GT 0/0",
            "300 A T PASS AC=20;AN=100 GT 0/0",
            "400 A G PASS AC=20;AN=100 GT 0/0",
        ]),
    )?;
    // A failed het, a missing call that names no ALT, and a failed reference block over 300.
    let input = write_sample_vcf(
        &temp,
        "##pgsAbsentGenotypes=HomRef\n",
        &vcf_body(&[
            "100 A G LowQual . GT 0/1",
            "200 A . PASS . GT ./.",
            "250 A <*> LowQual END=350 GT 0/0",
        ]),
    )?;
    let reference = write_reference_of(&temp, "A")?;
    // In .bed, 0 is homozygous reference, 2 is heterozygous and 1 is missing.
    for (failed_calls_missing, genotypes, bed) in [
        (false, ["0/1", "./.", "0/0", "0/0"], [2, 1, 0, 0]),
        (true, ["./.", "./.", "./.", "0/0"], [1, 1, 1, 0]),
    ] {
        let mut config = config_for(&input, &reference, "out.vcf");
        config.panel = Some(panel.clone());
        config.set_failed_calls_missing = failed_calls_missing;
        config.include_reference_sites = false;
        convert_dtc_file(config.clone())?;
        let written = column(&config.output, 9)?;
        assert_eq!(written, genotypes, "missing={failed_calls_missing}");

        config.output = temp.path().join("plink");
        config.output_format = OutputFormat::Plink;
        convert_dtc_file(config)?;
        let written = fs::read(temp.path().join("plink.bed"))?;
        assert_eq!(written[3..], bed, "missing={failed_calls_missing}");
    }
    Ok(())
}

#[test]
fn a_failed_call_loses_its_dosages_with_its_genotype() -> Result<()> {
    const CALL: &str = "0/1:1:0.5,0.5:0,1,0:7";
    let temp = TempDir::new()?;
    let described = [
        ("DS", "A", "Float"),
        ("HDS", ".", "Float"),
        ("GP", "G", "Float"),
        ("DP", "1", "Integer"),
    ]
    .map(|(id, number, kind)| {
        format!("##FORMAT=<ID={id},Number={number},Type={kind},Description=\"{id}\">\n")
    });
    let rows =
        ["LowQual", "PASS"].map(|filter| format!("10 A G {filter} . GT:DS:HDS:GP:DP {CALL}"));
    let body = vcf_body(&rows.each_ref().map(String::as_str));
    let input = write_sample_vcf(&temp, &described.concat(), &body)?;
    let reference = write_reference_of(&temp, "A")?;
    for (missing, failed) in [(false, CALL), (true, "./.:.:.:.:7")] {
        let mut config = config_for(&input, &reference, "out.vcf");
        config.set_failed_calls_missing = missing;
        let output = config.output.clone();
        convert_dtc_file(config)?;
        assert_eq!(column(&output, 9)?, [failed, CALL], "missing={missing}");
    }
    Ok(())
}

#[test]
fn standardizing_sorts_both_names_of_a_contig_together() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let meta = "##contig=<ID=chr1,length=2000>\n";
    let body = vcf_body(&["20 A G . . GT 0/1"]) + "chr1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/1\n";
    let input = write_sample_vcf(&temp, meta, &body)?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.standardize = true;
    let output = config.output.clone();
    convert_dtc_file(config)?;
    assert_eq!(calls(&output)?, ["10 A G 0/1", "20 A G 0/1"]);
    assert_eq!(column(&output, 0)?, ["1", "1"]);
    Ok(())
}

/// noodles writes a list that no sample has a value for in a way that no reader accepts.
#[test]
fn a_bcf_leaves_out_the_fields_without_a_value() -> Result<()> {
    let temp = TempDir::new()?;
    let meta = [
        ("AD", "R", "Integer"),
        ("PL", "G", "Integer"),
        ("DS", "A", "Float"),
        ("GP", "G", "Float"),
        ("DP", "1", "Integer"),
    ]
    .map(|(id, number, kind)| {
        format!("##FORMAT=<ID={id},Number={number},Type={kind},Description=\"{id}\">\n")
    });
    let body = vcf_body(&[
        "1 A G . . GT:AD:PL:DS:GP:DP 0/1:.:.:.:.:.",
        "2 A G . . GT:AD:PL:DS:GP:DP 0/1:3,4:20,0,30:1:0,1,0:7",
    ]);
    let input = write_sample_vcf(&temp, &meta.concat(), &body)?;
    let reference = write_reference_of(&temp, "A")?;
    let mut config = config_for(&input, &reference, "out.bcf");
    config.output_format = OutputFormat::Bcf;
    let bcf = config.output.clone();
    convert_dtc_file(config)?;

    let config = config_for(&bcf, &reference, "back.vcf");
    let back = config.output.clone();
    convert_dtc_file(config)?;
    let rows = vcf_rows(&back)?.into_iter();
    let samples: Vec<_> = rows.map(|row| row[8..].join(" ")).collect();
    let in_full = "GT:AD:PL:DS:GP:DP 0/1:3,4:20,0,30:1:0,1,0:7";
    assert_eq!(samples, ["GT 0/1", in_full]);
    Ok(())
}

#[test]
fn standardizing_a_swapped_ref_swaps_the_genotype_and_keeps_the_filter() -> Result<()> {
    // The reference reads A everywhere, so REF=G is the wrong way round: a sample that is
    // homozygous for its REF is homozygous for the ALT. The old REF becomes the first ALT, and
    // values per allele go, because they are in the old order.
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let input = write_sample_vcf(
        &temp,
        "##FILTER=<ID=LowQual,Description=\"Low quality\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n",
        &vcf_body(&[
            "100 G A LowQual . GT 0/0",
            "200 G A PASS . GT 1/1",
            "300 G C,A PASS . GT:AD:GQ 1/2:0,7,9:40",
            "400 A G PASS . GT 0/1",
            "500 G . PASS . GT 0/0",
        ]),
    )?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.standardize = true;
    let output = config.output.clone();
    convert_dtc_file(config)?;
    let expected = [
        "100 A G 1/1",
        "200 A G 0/0",
        "300 A G,C 2/0",
        "400 A G 0/1",
        // Without the reference's base among the alleles, REF stays wrong for the caller to see:
        // it is the only sign of a file in another build.
        "500 G . 0/0",
    ];
    assert_eq!(calls(&output)?, expected);
    let filters = ["LowQual", "PASS", "PASS", "PASS", "PASS"];
    assert_eq!(column(&output, 6)?, filters);
    assert_eq!(column(&output, 8)?[2], "GT:GQ");
    assert_eq!(column(&output, 9)?[2], "2/0:40");
    Ok(())
}

#[test]
fn standardizing_drops_an_indel_whose_ref_is_not_the_reference_sequence() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let body = vcf_body(&[
        "100 AA A PASS . GT 0/1",
        "200 AC A PASS . GT 0/1",
        "300 G A,GT PASS . GT 1/2",
    ]);
    let input = write_sample_vcf(&temp, "", &body)?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.standardize = true;
    let output = config.output.clone();
    assert_eq!(convert_dtc_file(config)?.reference_failures, 2);
    assert_eq!(calls(&output)?, ["100 AA A 0/1"]);
    Ok(())
}

#[test]
fn a_truncated_input_is_an_error_not_a_shorter_genome() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let gzipped = |text: &str| -> Result<Vec<u8>> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::none());
        encoder.write_all(text.as_bytes())?;
        Ok(encoder.finish()?)
    };
    let zipped = |text: &str, method| -> Result<Vec<u8>> {
        let mut archive = zip::ZipWriter::new(Cursor::new(Vec::new()));
        let options = zip::write::SimpleFileOptions::default().compression_method(method);
        archive.start_file("genome", options)?;
        archive.write_all(text.as_bytes())?;
        Ok(archive.finish()?.into_inner())
    };
    let sites = 1..=2000;
    let dtc: String = sites
        .clone()
        .map(|pos| format!("rs{pos}\t1\t{pos}\tAA\n"))
        .collect();
    let body: String = sites
        .map(|pos| vcf_body(&[&format!("{pos} A G PASS . GT 0/1")]))
        .collect();
    let vcf = fs::read_to_string(write_sample_vcf(&temp, "", &body)?)?;

    for (text, extension) in [(dtc, "txt"), (vcf, "vcf")] {
        // One block, without the empty one that ends a file: what is left of a file cut there.
        let mut one_block = bgzf::io::Writer::new(Vec::new());
        one_block.write_all(text.as_bytes())?;
        one_block.flush()?;
        let most_of = |mut bytes: Vec<u8>| {
            bytes.truncate(bytes.len() * 3 / 4);
            bytes
        };
        for (kind, bytes) in [
            ("gz", most_of(gzipped(&text)?)),
            ("block.gz", one_block.get_ref().clone()),
            ("zip", most_of(zipped(&text, Deflated)?)),
            ("stored.zip", most_of(zipped(&text, Stored)?)),
        ] {
            let input = temp.path().join(format!("cut.{extension}.{kind}"));
            fs::write(&input, bytes)?;
            let result = convert_dtc_file(config_for(&input, &reference, "out.vcf"));
            assert!(result.is_err(), "{input:?}");
        }
    }
    Ok(())
}

/// Where a complete file has no record, the person is homozygous reference. A record that cannot be
/// read must not turn into that.
#[test]
fn an_unreadable_record_in_a_complete_call_set_is_an_error() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let sites = vcf_body(&["50 A G PASS . GT 0/0", "100 A G PASS . GT 0/0"]);
    let panel = write_panel(&temp, &sites)?;
    let quality = "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n";
    let body = vcf_body(&[
        "50 A G PASS . GT:GQ 0/1:40",
        "100 A G PASS . GT:GQ 1/1:35.7",
    ]);
    for meta in ["", "##pgsAbsentGenotypes=HomRef\n"] {
        let input = write_sample_vcf(&temp, &format!("{meta}{quality}"), &body)?;
        let mut config = config_for(&input, &reference, "out.vcf");
        config.panel = Some(panel.clone());
        let result = convert_dtc_file(config);
        if meta.is_empty() {
            let summary = result?;
            assert_eq!((summary.parse_errors, summary.emitted_records), (1, 1));
        } else {
            let error = format!("{:#}", result.unwrap_err());
            assert!(error.contains("record 2 cannot be read"), "{error}");
        }
    }
    Ok(())
}

/// A BCF reader takes an unexpected end for the end of the data where a record should start.
#[test]
fn a_bcf_cut_anywhere_is_an_error() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let body: String = (1..=100)
        .map(|pos| vcf_body(&[&format!("{pos} A G PASS . GT 0/1")]))
        .collect();
    let bcf = as_bcf(&write_sample_vcf(&temp, "", &body)?)?;
    let mut encoder = GzEncoder::new(Vec::new(), Compression::none());
    let mut decoder = MultiGzDecoder::new(fs::File::open(&bcf)?);
    std::io::copy(&mut decoder, &mut encoder)?;
    let bytes = encoder.finish()?;

    // The end of the file, its checksum, and more than one record.
    let input = temp.path().join("cut.bcf");
    for lost in 0..80 {
        fs::write(&input, &bytes[..bytes.len() - lost])?;
        let result = convert_dtc_file(config_for(&input, &reference, "out.vcf"));
        assert_eq!(result.is_ok(), lost == 0, "{lost} bytes lost: {result:?}");
    }
    Ok(())
}

/// Tools write an empty list as one missing value or as many.
#[test]
fn an_empty_list_does_not_speak_for_a_call_without_a_read() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let meta = "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"Dosage\">\n\
##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Probabilities\">\n";
    let body = vcf_body(&[
        "1 A G,T . . GT:DP:DS:GP 0/0:0:.:.",
        "2 A G,T . . GT:DP:DS:GP 0/0:0:.,.:.",
        "3 A G,T . . GT:DP:DS:GP 0/0:0:.:.,.,.,.,.,.",
        "4 A G,T . . GT:DP:DS:GP 0/0:0:0,.:.",
        "5 A G,T . . GT:DP:DS:GP 0/0:0:0,0:1,0,0,0,0,0",
    ]);
    let expected = [
        "1 A G,T ./.",
        "2 A G,T ./.",
        "3 A G,T ./.",
        "4 A G,T 0/0",
        "5 A G,T 0/0",
    ];
    // noodles cannot write a BCF list that is a single missing value.
    let in_full = body
        .replace(":.:", ":.,.:")
        .replace(":.\n", ":.,.,.,.,.,.\n");
    let bcf = as_bcf(&write_sample_vcf(&temp, meta, &in_full)?)?;
    let vcf = write_sample_vcf(&temp, meta, &body)?;
    for input in [bcf, vcf] {
        let config = config_for(&input, &reference, "out.vcf");
        let output = config.output.clone();
        let summary = convert_dtc_file(config)?;
        assert_eq!(summary.calls_without_reads, 3, "{input:?}");
        assert_eq!(calls(&output)?, expected, "{input:?}");
    }
    Ok(())
}

#[test]
fn an_input_that_cannot_be_lifted_is_an_error() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write(&temp, "ref.fa", REFERENCE)?;
    let input = write(&temp, "array.txt", "rs1\t1\t2\tCC\n")?;
    let mut config = config_for(&input, &reference, "out.vcf");
    config.input_build = Some("T2T-CHM13v2.0".into());
    let output = config.output.clone();
    let error = format!("{:#}", convert_dtc_file(config).unwrap_err());
    let expected = "cannot lift the input from T2T-CHM13v2.0 to GRCh38";
    assert!(error.contains(expected), "{error}");
    assert!(!output.exists());
    Ok(())
}

#[test]
fn dtc_strand_is_judged_on_the_whole_file() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_of(&temp, "A")?;
    let convert = |call: fn(usize) -> &'static str, output: &str| -> Result<Vec<String>> {
        let rows: String = (1..=100)
            .map(|pos| format!("rs{pos}\t1\t{pos}\t{}\n", call(pos)))
            .collect();
        let input = write(&temp, "array.txt", &rows)?;
        let mut config = config_for(&input, &reference, output);
        config.alleles_as_written = false;
        let output = config.output.clone();
        convert_dtc_file(config)?;
        calls(&output)
    };

    // All on the reverse strand: T is the reference A, and G is C.
    let reverse = convert(|pos| if pos == 50 { "TG" } else { "TT" }, "reverse.vcf")?;
    let expected: Vec<_> = (1..=100)
        .map(|pos| match pos {
            50 => "50 A C 0/1".to_string(),
            _ => format!("{pos} A . 0/0"),
        })
        .collect();
    assert_eq!(reverse, expected);

    // Half on each strand: no single answer, so no output that guesses one.
    let mixed = convert(|pos| if pos % 2 == 0 { "TT" } else { "AA" }, "mixed.vcf");
    let error = format!("{:#}", mixed.unwrap_err());
    let expected = "Inconsistent strand orientation";
    assert!(error.contains(expected), "{error}");
    Ok(())
}

/// A report with only Forward alleles has some markers of every chromosome on the minus strand.
#[test]
fn arrays_with_only_forward_alleles_can_be_taken_as_written() -> Result<()> {
    let base = |chromosome: usize, pos: usize| b"ACGT"[(pos * pos / 7 + pos * chromosome) % 4];
    let transition = |base: u8| b"GTAC"[b"ACGT".iter().position(|b| *b == base).unwrap()];
    let complement = |base: u8| b"TGCA"[b"ACGT".iter().position(|b| *b == base).unwrap()];
    for (sites, minus_percent, refused) in [
        (60, [20, 20, 20], "in the file"),
        (20_000, [8, 8, 12], "on chromosome 3"),
    ] {
        let temp = TempDir::new()?;
        let (mut fasta, mut export, mut written) = (String::new(), String::new(), Vec::new());
        for (chromosome, percent) in (1..).zip(minus_percent) {
            fasta += &format!(">{chromosome}\n");
            for pos in 1..=sites {
                let reference = base(chromosome, pos);
                fasta.push(reference.into());
                let alternate = transition(reference);
                let mut call = [[reference; 2], [reference, alternate], [alternate; 2]][pos % 3];
                if pos * 37 % 100 < percent {
                    call = call.map(complement);
                }
                let [first, second] = call.map(char::from);
                export += &format!("rs{pos}\t{chromosome}\t{pos}\t{first}{second}\n");
                written.push((chromosome.to_string(), pos.to_string(), call.map(char::from)));
            }
            fasta.push('\n');
        }
        let reference = write(&temp, "ref.fa", &fasta)?;
        let input = write(&temp, "array.txt", &export)?;
        let mut config = config_for(&input, &reference, "out.vcf");
        config.alleles_as_written = false;
        let out = config.output.clone();

        let error = format!("{:#}", convert_dtc_file(config.clone()).unwrap_err());
        let expected = format!("Inconsistent strand orientation {refused}");
        assert!(error.contains(&expected), "{error}");

        config.alleles_as_written = true;
        convert_dtc_file(config)?;
        let rows = vcf_rows(&out)?;
        assert_eq!(rows.len(), written.len());
        for (row, (chromosome, pos, mut call)) in rows.iter().zip(written) {
            assert_eq!((&row[0], &row[1]), (&chromosome, &pos));
            let alleles: Vec<&str> = std::iter::once(&*row[3]).chain(row[4].split(',')).collect();
            let copies = row[9].split('/').map(|index| alleles[index.parse::<usize>().unwrap()]);
            let mut spelled: Vec<_> = copies.map(|allele| allele.chars().next().unwrap()).collect();
            spelled.sort();
            call.sort();
            assert_eq!(spelled, call, "{chromosome}:{pos}");
        }
    }
    Ok(())
}
