use std::{
    fs,
    path::{Path, PathBuf},
};

use anyhow::Result;
use assert_fs::{TempDir, prelude::*};
use convert_genome::input::InputFormat;
use convert_genome::reference::ReferenceGenome;
use convert_genome::{ConversionConfig, ConversionSummary, OutputFormat, convert_dtc_file};
use noodles::bcf;
use noodles::bcf::io::reader::Builder as BcfReaderBuilder;
use noodles::vcf;
use noodles::vcf::variant::record::samples::Sample;
use rayon::ThreadPoolBuilder;

fn decode_gt_indices_from_value(
    gt: vcf::variant::record::samples::series::Value,
) -> Vec<Option<usize>> {
    match gt {
        vcf::variant::record::samples::series::Value::String(s) => s
            .split(|c| c == '/' || c == '|')
            .map(|tok| {
                if tok == "." || tok.is_empty() {
                    None
                } else {
                    tok.parse::<usize>().ok()
                }
            })
            .collect(),
        vcf::variant::record::samples::series::Value::Genotype(geno) => {
            geno.iter().map(|a| a.ok().and_then(|a| a.0)).collect()
        }
        _ => vec![],
    }
}

fn gt_alleles_for_record(record: &vcf::variant::RecordBuf, header: &vcf::Header) -> Vec<String> {
    let ref_base = record.reference_bases().to_string().to_uppercase();
    let alts: Vec<String> = record
        .alternate_bases()
        .as_ref()
        .iter()
        .map(|s| s.to_string().to_uppercase())
        .collect();

    let samples = record.samples();
    let sample_values = samples.values().next().expect("missing sample");
    let gt_value = sample_values
        .iter(header)
        .next()
        .expect("missing GT")
        .expect("invalid sample value")
        .1
        .expect("missing GT value");

    let indices = decode_gt_indices_from_value(gt_value);
    indices
        .into_iter()
        .filter_map(|idx| match idx {
            None => None,
            Some(0) => Some(ref_base.clone()),
            Some(n) => alts.get(n.saturating_sub(1)).cloned(),
        })
        .collect()
}

fn write_reference(dir: &TempDir) -> Result<PathBuf> {
    let fasta = dir.child("ref.fa");
    fasta.write_str(">chr1\nACGTACGT\n>chr2\nTTTTCCCC\n")?;
    Ok(fasta.path().to_path_buf())
}

fn write_dtc(dir: &TempDir, contents: &str) -> Result<PathBuf> {
    let input = dir.child("input.txt");
    input.write_str(contents)?;
    Ok(input.path().to_path_buf())
}

fn write_genomestudio(dir: &TempDir, data_rows: &str) -> Result<PathBuf> {
    let input = dir.child("report.txt");
    input.write_str(&format!(
        "[Header]\nGSGT Version,2.0.5\nNum Samples,1\n[Data]\n\
         Sample ID,SNP Name,Chr,Position,Allele1 - Plus,Allele2 - Plus\n{data_rows}"
    ))?;
    Ok(input.path().to_path_buf())
}

fn write_panel_vcf(dir: &TempDir) -> Result<PathBuf> {
    let vcf_path = dir.child("panel.vcf");
    vcf_path.write_str(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4\tP5\n1\t1500\t.\tT\tTA\t.\t.\t.\tGT\t0/0\t0/0\t0/0\t0/0\t0/0\n",
    )?;
    Ok(vcf_path.path().to_path_buf())
}

fn write_reference_2000(dir: &TempDir) -> Result<PathBuf> {
    let fasta = dir.child("ref.fa");
    let seq: String = std::iter::repeat('T').take(2000).collect();
    fasta.write_str(&format!(">1\n{}\n", seq))?;
    Ok(fasta.path().to_path_buf())
}

fn write_reference_with_base(dir: &TempDir, base: char, len: usize) -> Result<PathBuf> {
    let fasta = dir.child("ref.fa");
    let seq: String = std::iter::repeat(base).take(len).collect();
    fasta.write_str(&format!(">1\n{}\n", seq))?;
    Ok(fasta.path().to_path_buf())
}

fn base_config(input: PathBuf, reference: PathBuf, output: PathBuf) -> ConversionConfig {
    ConversionConfig {
        input_format: InputFormat::Dtc,
        reference_fasta: Some(reference),
        sex: Some(convert_genome::cli::Sex::Female),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(input, output)
    }
}

fn run_conversion_with_threads(
    config: ConversionConfig,
    threads: usize,
) -> Result<(ConversionSummary, Vec<u8>)> {
    let output = config.output.clone();
    let pool = ThreadPoolBuilder::new().num_threads(threads).build()?;
    let summary = pool.install(|| convert_dtc_file(config))?;
    let data = fs::read(output)?;
    Ok((summary, data))
}

#[test]
fn converts_to_vcf_and_bcf() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    // Input modified to be concordant with reference (>chr1\nACGTACGT\n>chr2\nTTTTCCCC\n)
    // chr1:2 is C. Input CC -> Match.
    // chr1:3 is G. Input AG -> Match (G).
    // chr2:4 is T. Input TT -> Match.
    // Concordance 3/3 = 1.0. Avoids liftover trigger (which fails in sandbox).
    let input = write_dtc(&temp, "rs1\t1\t2\tCC\nrs2\t1\t3\tAG\nrs3\t2\t4\tTT\n")?;

    let vcf_path = temp.child("out.vcf");
    let config = base_config(
        input.clone(),
        reference.clone(),
        vcf_path.path().to_path_buf(),
    );
    let summary = convert_dtc_file(config.clone())?;

    assert_eq!(summary.emitted_records, 3);
    // Updated expectation due to concordant input change:
    // rs1 (CC) is Ref match (was Variant AA)
    // rs2 (AG) is Variant
    // rs3 (TT) is Ref match
    // So 1 Variant, 2 Reference.
    assert_eq!(summary.variant_records, 1);
    assert_eq!(summary.reference_records, 2);

    let vcf_data = fs::read_to_string(vcf_path.path())?;
    assert!(vcf_data.contains("#CHROM\tPOS"));
    assert!(vcf_data.contains("1\t2"));

    let bcf_path = temp.child("out.bcf");
    let mut bcf_config = config;
    bcf_config.output = bcf_path.path().to_path_buf();
    bcf_config.output_format = OutputFormat::Bcf;
    let bcf_summary = convert_dtc_file(bcf_config)?;
    assert_eq!(bcf_summary.emitted_records, 3);

    let mut reader = BcfReaderBuilder::default().build_from_path(bcf_path.path())?;
    reader.read_header()?;
    let mut records = reader.records();
    assert!(records.next().transpose()?.is_some());

    Ok(())
}

#[test]
fn calls_whose_id_joins_two_names_are_kept() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let input = write_dtc(&temp, "rs1;SNP1-2\t1\t2\tCT\nrs3,SNP1-3\t1\t3\tAG\n")?;
    let output = temp.child("out.vcf").path().to_path_buf();
    let mut config = base_config(input, reference, output.clone());
    config.input_build = Some("GRCh38".into());
    let summary = convert_dtc_file(config)?;
    assert_eq!((summary.parse_errors, summary.emitted_records), (0, 2));
    let written = fs::read_to_string(output)?;
    let rows = written.lines().filter(|line| !line.starts_with('#'));
    let ids: Vec<_> = rows.map(|row| row.split('\t').nth(2).unwrap()).collect();
    assert_eq!(ids, ["rs1;SNP1-2", "rs3,SNP1-3"]);
    Ok(())
}

#[test]
fn plink_output_keeps_homozygous_reference_calls_unless_only_variants_are_wanted() -> Result<()> {
    let temp = TempDir::new()?;
    // chr1 reads ACGT: a homozygous reference call, a heterozygote and a missing call.
    let reference = write_reference(&temp)?;
    let input = write_dtc(&temp, "rs1\t1\t1\tAA\nrs2\t1\t2\tCT\nrs3\t1\t3\t--\n")?;
    let convert = |name: &str, include_reference_sites| -> Result<_> {
        let out = temp.child(name).path().to_path_buf();
        let mut config = base_config(input.clone(), reference.clone(), out.clone());
        config.input_build = Some("GRCh38".into());
        config.output_format = OutputFormat::Plink;
        config.include_reference_sites = include_reference_sites;
        let summary = convert_dtc_file(config)?;
        let bim: Vec<String> = fs::read_to_string(out.with_extension("bim"))?
            .lines()
            .map(|row| row.split('\t').skip(1).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(summary.emitted_records, bim.len());
        Ok((bim, fs::read(out.with_extension("bed"))?.split_off(3)))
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
    let reference = write_reference(&temp)?;
    let input = write_dtc(&temp, "rs1\t1\t2\tCT\n")?;
    let folder = temp.child("run.v1.0").path().to_path_buf();
    fs::create_dir(&folder)?;
    for name in ["genotypes", "family.sample1", "family.sample2", "named.bed"] {
        let mut config = base_config(input.clone(), reference.clone(), folder.join(name));
        config.input_build = Some("GRCh38".into());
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

/// Conversion writes one genome, so a VCF or BCF with more than one sample is
/// refused with the sample count, never merged into a single sample.
#[test]
fn multi_sample_vcf_and_bcf_inputs_are_refused() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let vcf = temp.child("cohort.vcf").path().to_path_buf();
    fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=8>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t2\trs1\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1\n\
         chr1\t3\trs2\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\n",
    )?;
    let bcf_path = as_bcf(&vcf)?;

    for (input, format) in [(&vcf, InputFormat::Vcf), (&bcf_path, InputFormat::Bcf)] {
        let output = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input.clone(), reference.clone(), output);
        config.input_format = format;
        config.input_build = Some("GRCh38".into());
        let error = convert_dtc_file(config)
            .expect_err("a two-sample input must be refused")
            .to_string();
        assert!(
            error.contains("has 2 samples"),
            "{}: {error}",
            input.display()
        );
    }

    Ok(())
}

/// `smart_reader::open_input` inflates a BCF's BGZF layer, so the BCF reader over
/// it must not inflate again. A bgzipped BCF (as bcftools and plink2 write it) and
/// an uncompressed one must convert, detect a build and infer sex exactly as the
/// same genotypes given as a VCF do.
#[test]
fn bcf_input_reads_like_the_same_vcf_bgzipped_or_uncompressed() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let dtc = write_dtc(&temp, "rs1\t1\t2\tCC\nrs2\t1\t3\tAG\nrs3\t2\t4\tTT\n")?;

    let vcf = temp.child("in.vcf").path().to_path_buf();
    convert_dtc_file(base_config(dtc.clone(), reference.clone(), vcf.clone()))?;
    let bgzipped = temp.child("in.bcf").path().to_path_buf();
    let mut config = base_config(dtc, reference.clone(), bgzipped.clone());
    config.output_format = OutputFormat::Bcf;
    convert_dtc_file(config)?;
    assert_eq!(fs::read(&bgzipped)?[..2], [0x1f, 0x8b]);
    let uncompressed = temp.child("in.u.bcf").path().to_path_buf();
    std::io::copy(
        &mut flate2::read::MultiGzDecoder::new(fs::File::open(&bgzipped)?),
        &mut fs::File::create(&uncompressed)?,
    )?;
    assert_eq!(fs::read(&uncompressed)?[..3], *b"BCF");

    let convert = |input: &PathBuf, format: InputFormat, name: &str| -> Result<Vec<String>> {
        let output = temp.child(name).path().to_path_buf();
        let mut config = base_config(input.clone(), reference.clone(), output.clone());
        config.input_format = format;
        config.input_build = Some("GRCh38".into());
        convert_dtc_file(config)?;
        Ok(fs::read_to_string(output)?
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(str::to_string)
            .collect())
    };
    let detect = |input: &PathBuf, format: InputFormat| -> Result<String> {
        Ok(format!(
            "{:?} {:?}",
            convert_genome::inference::detect_build_from_variant_file(input, format)?,
            convert_genome::inference::infer_sex_detail_from_variant_file(input, format, "GRCh38")?
        ))
    };

    let from_vcf = convert(&vcf, InputFormat::Vcf, "from_vcf.vcf")?;
    assert!(!from_vcf.is_empty());
    let vcf_inference = detect(&vcf, InputFormat::Vcf)?;
    for (bcf, name) in [
        (&bgzipped, "from_bcf.vcf"),
        (&uncompressed, "from_u_bcf.vcf"),
    ] {
        assert_eq!(convert(bcf, InputFormat::Bcf, name)?, from_vcf);
        assert_eq!(detect(bcf, InputFormat::Bcf)?, vcf_inference);
    }

    Ok(())
}

#[test]
fn malformed_variant_id_is_skipped_not_crash() -> Result<()> {
    // Regression test for the "failed to spill sorted records / invalid ID"
    // crash: a DTC record whose ID contains a space (forbidden in the VCF ID
    // field) used to survive parsing and abort the entire conversion deep in
    // the external-sort spill writer with a bare, unactionable "invalid ID".
    // It must now be rejected at parse time and skipped with a counted parse
    // error, so the surrounding good records still convert cleanly.
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    // rs2 carries an ID with a space -> must be skipped; rs1 and rs3 are good.
    let input = write_dtc(&temp, "rs1,1,2,CC\nrs2 bad,1,3,AG\nrs3,2,4,TT\n")?;

    let vcf_path = temp.child("malformed_id.vcf");
    let config = base_config(input, reference, vcf_path.path().to_path_buf());
    // Must NOT error (previously: Err "failed to spill sorted records").
    let summary = convert_dtc_file(config)?;

    // The two good records are emitted; the malformed one is counted+skipped.
    assert_eq!(summary.emitted_records, 2);
    assert_eq!(summary.parse_errors, 1);

    let vcf_data = fs::read_to_string(vcf_path.path())?;
    assert!(vcf_data.contains("#CHROM\tPOS"));
    // The forbidden ID never reaches the output.
    assert!(!vcf_data.contains("rs2"));

    Ok(())
}

#[test]
fn genomestudio_malformed_snp_name_is_skipped_not_crash() -> Result<()> {
    // Same robustness guarantee as the DTC case, for Illumina GenomeStudio
    // Final Reports: a row whose SNP Name carries a space (forbidden in the VCF
    // ID field) must be skipped with a counted parse error rather than aborting
    // the whole conversion in the serializer. Declaring input_build == target
    // keeps this fast (no liftover/network path).
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    // rs1 (chr1:2 ref C) and rs3 (chr2:4 ref T) are good; "rs2 bad" is rejected.
    let input = write_genomestudio(
        &temp,
        "S1,rs1,1,2,C,C\nS1,rs2 bad,1,3,A,G\nS1,rs3,2,4,T,T\n",
    )?;

    let vcf_path = temp.child("gs_malformed_id.vcf");
    let mut config = base_config(input, reference, vcf_path.path().to_path_buf());
    config.input_format = InputFormat::GenomeStudio;
    config.input_build = Some("GRCh38".to_string());

    let summary = convert_dtc_file(config)?;

    assert_eq!(summary.emitted_records, 2);
    assert_eq!(summary.parse_errors, 1);

    let vcf_data = fs::read_to_string(vcf_path.path())?;
    assert!(!vcf_data.contains("rs2"));

    Ok(())
}

#[test]
fn handles_empty_input() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let input = write_dtc(&temp, "")?;

    let vcf_path = temp.child("empty.vcf");
    let config = base_config(input, reference, vcf_path.path().to_path_buf());
    let summary = convert_dtc_file(config)?;
    assert_eq!(summary.total_records, 0);
    let vcf_data = fs::read_to_string(vcf_path.path())?;
    assert!(vcf_data.contains("#CHROM"));
    Ok(())
}

#[test]
fn reports_unknown_chromosomes() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    // Add valid records to pass concordance check (>0.7)
    // 3 valid records (concordant), 1 unknown.
    // Concordance = 3/3 = 1.0 (unknown is skipped in check).
    let input = write_dtc(
        &temp,
        "rs1\tUn\t1\tAA\nrs2\t1\t1\tAA\nrs3\t1\t2\tCC\nrs4\t1\t3\tGG\n",
    )?;

    let vcf_path = temp.child("unknown.vcf");
    let config = base_config(input, reference, vcf_path.path().to_path_buf());
    let summary = convert_dtc_file(config)?;
    assert_eq!(summary.unknown_chromosomes, 1);
    assert_eq!(summary.emitted_records, 3);
    Ok(())
}

#[test]
fn parallel_matches_single_thread() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let input = write_dtc(
        &temp,
        "rs1\t1\t2\tCC\nrs2\t1\t3\tAG\nrs3\t2\t4\tTT\nrs4\t2\t5\tCT\n",
    )?;

    let single_output = temp.child("single.vcf");
    let parallel_output = temp.child("parallel.vcf");

    let mut single_config = base_config(
        input.clone(),
        reference.clone(),
        single_output.path().to_path_buf(),
    );
    // DTC input with default CLI settings runs hg19/hg38 build detection which
    // touches the network. Declare the build to short-circuit it for this test.
    single_config.input_build = Some("GRCh38".into());
    let mut parallel_config = base_config(input, reference, parallel_output.path().to_path_buf());
    parallel_config.input_build = Some("GRCh38".into());

    let (single_summary, single_bytes) = run_conversion_with_threads(single_config, 1)?;
    let (parallel_summary, parallel_bytes) = run_conversion_with_threads(parallel_config, 4)?;

    assert_eq!(
        single_summary.emitted_records,
        parallel_summary.emitted_records
    );
    assert_eq!(single_bytes, parallel_bytes);
    Ok(())
}

/// Memory-bounded streaming regression for the `--standardize` path.
///
/// The dense-WGS OOM (NA12878, ~4M variants, SIGKILL at 14 GiB) came from the
/// old parallel path draining the entire input into a `HashMap<chrom,
/// Vec<RecordBuf>>` in RAM before transforming. The replacement transforms in
/// bounded batches and spills to disk via the external sorter, so live record
/// residency is a constant independent of genome size.
///
/// This test feeds far more records than the external sorter's per-spill
/// `RECORDBUF_CHUNK_SIZE` (50_000) and more than several `TRANSFORM_BATCH_SIZE`
/// (16_384) parallel batches, forcing the spill+merge and multi-batch paths to
/// run. It asserts that the parallel (4-thread) output is byte-identical to the
/// single-threaded output. Byte-identity across the spill/merge boundary is the
/// observable proof that the bounded-memory rewrite preserves output exactly.
#[test]
fn large_standardize_parallel_matches_single_thread_with_spills() -> Result<()> {
    // 120_000 records > 2x RECORDBUF_CHUNK_SIZE (so the sorter spills to
    // multiple temp files and merges) and > 7x TRANSFORM_BATCH_SIZE (so the
    // parallel batch loop iterates many times). Two chromosomes interleaved so
    // the external sort genuinely reorders across chunk boundaries.
    const N: u64 = 120_000;
    let temp = TempDir::new()?;
    // Two-contig reference (chr1 + chr2), each long enough for all positions.
    // All-`A` so every `AA` call standardizes to a reference site deterministically.
    let seq: String = std::iter::repeat('A').take((N as usize) + 16).collect();
    let reference_child = temp.child("ref_large.fa");
    reference_child.write_str(&format!(">1\n{seq}\n>2\n{seq}\n"))?;
    let reference = reference_child.path().to_path_buf();

    let mut dtc = String::new();
    // Emit chr1 and chr2 in descending position order so the input is NOT
    // pre-sorted — this exercises the external sort's reorder path, which is
    // exactly what `--standardize` relies on.
    for pos in (1..=N).rev() {
        dtc.push_str(&format!("rs1_{pos}\t1\t{pos}\tAA\n"));
        dtc.push_str(&format!("rs2_{pos}\t2\t{pos}\tAA\n"));
    }
    let input = write_dtc(&temp, &dtc)?;

    let single_output = temp.child("single_large.vcf");
    let parallel_output = temp.child("parallel_large.vcf");

    let mut single_config = base_config(
        input.clone(),
        reference.clone(),
        single_output.path().to_path_buf(),
    );
    single_config.standardize = true;
    single_config.input_build = Some("GRCh38".into());

    let mut parallel_config = base_config(input, reference, parallel_output.path().to_path_buf());
    parallel_config.standardize = true;
    parallel_config.input_build = Some("GRCh38".into());

    let (single_summary, single_bytes) = run_conversion_with_threads(single_config, 1)?;
    let (parallel_summary, parallel_bytes) = run_conversion_with_threads(parallel_config, 4)?;

    assert_eq!(
        single_summary.emitted_records, parallel_summary.emitted_records,
        "emitted record count diverged between serial and parallel"
    );
    assert!(
        single_summary.emitted_records as u64 >= N,
        "expected at least {N} emitted records, got {}",
        single_summary.emitted_records
    );
    assert_eq!(
        single_bytes, parallel_bytes,
        "parallel bounded-batch output is not byte-identical to serial across spill/merge"
    );
    Ok(())
}

#[test]
fn reference_cache_populates() -> Result<()> {
    let temp = TempDir::new()?;
    let fasta = write_reference(&temp)?;
    let reference = ReferenceGenome::open(&fasta, None)?;
    assert_eq!(reference.cache_len(), 0);
    assert_eq!(reference.base("1", 1)?, 'A');
    assert!(reference.cache_len() >= 1);
    Ok(())
}

#[test]
fn preserves_private_multiallelic_site_with_panel() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_2000(&temp)?;
    let panel = write_panel_vcf(&temp)?;

    let mut dtc = String::new();
    for pos in 1..=2000u64 {
        if pos == 1500 {
            dtc.push_str(&format!("rs{pos}\t1\t{pos}\tAG\n"));
        } else {
            dtc.push_str(&format!("rs{pos}\t1\t{pos}\tTT\n"));
        }
    }
    let input = write_dtc(&temp, &dtc)?;

    let vcf_path = temp.child("out.vcf");
    let mut config = base_config(input, reference, vcf_path.path().to_path_buf());
    config.standardize = true;
    config.panel = Some(panel);
    convert_dtc_file(config)?;

    let mut reader = vcf::io::reader::Builder::default().build_from_path(vcf_path.path())?;
    let header = reader.read_header()?;

    let mut found = false;
    for result in reader.record_bufs(&header) {
        let record = result?;
        let chrom = record.reference_sequence_name().to_string();
        let pos_raw = record.variant_start().expect("missing pos");
        let pos = usize::from(pos_raw) as u64;
        if chrom == "1" && pos == 1500 {
            found = true;

            assert_eq!(record.reference_bases().to_string().to_uppercase(), "T");

            let alts: Vec<String> = record
                .alternate_bases()
                .as_ref()
                .iter()
                .map(|s| s.to_string().to_uppercase())
                .collect();
            assert_eq!(alts.len(), 2);
            assert!(alts.contains(&"A".to_string()));
            assert!(alts.contains(&"G".to_string()));

            let mut gt_alleles = gt_alleles_for_record(&record, &header);
            gt_alleles.sort();
            assert_eq!(gt_alleles, vec!["A".to_string(), "G".to_string()]);

            break;
        }
    }

    assert!(found, "did not find chr1:1500 in output VCF");
    Ok(())
}

#[test]
fn a_call_that_fits_no_panel_allele_is_left_missing() -> Result<()> {
    // Panel T>A (an A/T site); the array called A/G there. G is not a panel
    // allele on either strand, so the call is emitted as missing for
    // imputation to fill, never kept as a private tri-allelic genotype that
    // the panel cannot represent.
    let temp = TempDir::new()?;
    let panel = write_panel(&temp, "1\t1500\t.\tT\tA\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n")?;
    let input = write_sample_vcf(&temp, "", "1\t1500\t.\tT\tA,G\t.\tPASS\t.\tGT\t1/2\n")?;
    let reference = write_reference_with_base(&temp, 'T', 2000)?;
    let out = temp.child("out_one_private.vcf");
    let mut config = base_config(input, reference, out.path().to_path_buf());
    config.input_format = InputFormat::Vcf;
    config.input_build = Some("GRCh38".into());
    config.standardize = true;
    config.panel = Some(panel);
    convert_dtc_file(config)?;

    let records = read_records(out.path())?;
    let at = records_at(&records, 1500);
    assert_eq!(at.len(), 1);
    assert!(at[0].2.is_empty(), "GT is missing: {:?}", at[0]);
    Ok(())
}

fn read_records(path: &std::path::Path) -> Result<Vec<(vcf::variant::RecordBuf, vcf::Header)>> {
    let mut reader = vcf::io::reader::Builder::default().build_from_path(path)?;
    let header = reader.read_header()?;
    let mut out = Vec::new();
    for result in reader.record_bufs(&header) {
        out.push((result?, header.clone()));
    }
    Ok(out)
}

fn records_at(
    records: &[(vcf::variant::RecordBuf, vcf::Header)],
    pos: usize,
) -> Vec<(String, Vec<String>, Vec<String>)> {
    records
        .iter()
        .filter(|(r, _)| usize::from(r.variant_start().unwrap()) == pos)
        .map(|(r, h)| {
            let alts = r
                .alternate_bases()
                .as_ref()
                .iter()
                .map(|a| a.to_uppercase())
                .collect();
            let mut gt = gt_alleles_for_record(r, h);
            gt.sort();
            (r.reference_bases().to_uppercase(), alts, gt)
        })
        .collect()
}

const PANEL_HEADER: &str = "##fileformat=VCFv4.2\n\
##contig=<ID=1,length=2000>\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ALT count\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\n";

fn write_panel(dir: &TempDir, body: &str) -> Result<PathBuf> {
    let path = dir.child("panel_sites.vcf");
    path.write_str(&format!("{PANEL_HEADER}{body}"))?;
    Ok(path.path().to_path_buf())
}

fn write_sample_vcf(dir: &TempDir, meta: &str, body: &str) -> Result<PathBuf> {
    let path = dir.child("sample.vcf");
    path.write_str(&format!(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=2000>\n{meta}\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{body}"
    ))?;
    Ok(path.path().to_path_buf())
}

fn convert_vcf_against_panel(
    temp: &TempDir,
    input: PathBuf,
    panel: PathBuf,
) -> Result<Vec<(vcf::variant::RecordBuf, vcf::Header)>> {
    let reference = write_reference_with_base(temp, 'A', 2000)?;
    let out = temp.child("out_panel.vcf");
    let mut config = base_config(input, reference, out.path().to_path_buf());
    config.input_format = InputFormat::Vcf;
    // Declared, as the pipeline's panel pass declares it: detection would
    // download both assemblies.
    config.input_build = Some("GRCh38".into());
    config.standardize = true;
    config.panel = Some(panel);
    convert_dtc_file(config)?;
    read_records(out.path())
}

#[test]
fn a_true_a_c_het_at_a_split_a_c_a_g_panel_site_stays_a_c() -> Result<()> {
    // The panel splits the tri-allelic site into A>C and A>G records. The
    // index used to keep only the last one (A>G) and "rescue" the sample's C
    // onto G by complementing it, turning a true A/C het into A/G.
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        "1\t1500\t.\tA\tC\t.\tPASS\tAC=30;AN=100\tGT\t0/1\n\
1\t1500\t.\tA\tG\t.\tPASS\tAC=5;AN=100\tGT\t0/0\n",
    )?;
    let input = write_sample_vcf(&temp, "", "1\t1500\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")?;
    let records = convert_vcf_against_panel(&temp, input, panel)?;
    let at = records_at(&records, 1500);
    assert_eq!(at.len(), 1, "one record, matched to the A>C panel record");
    assert_eq!(at[0].1, vec!["C".to_string()]);
    assert_eq!(at[0].2, vec!["A".to_string(), "C".to_string()]);
    Ok(())
}

/// The panel's records at one position each count the copies of their own ALT, once.
#[test]
fn a_known_strand_gives_every_panel_record_its_copies() -> Result<()> {
    let temp = TempDir::new()?;
    let site = |alts: &[&str]| -> String {
        let row = |alt| format!("1\t1500\t.\tA\t{alt}\t.\tPASS\tAC=5;AN=100\tGT\t0/0\n");
        alts.iter().map(row).collect()
    };
    let (g, both) = (site(&["G"]), site(&["G", "C"]));
    let known = "##pgsStrandFlipPrior=0\n";
    for (meta, panel, input, expected) in [
        (known, &g, "A G 0/1;A C 0/0", "G 0/1"),
        (known, &g, "A C 0/0;A G 0/1", "G 0/1"),
        (known, &g, "A G 1/0;A C 0/1", "G 1/0"),
        (known, &g, "A G,C 1/2", "G 1/0"),
        (known, &g, "A C 1/1", "G 0/0"),
        (known, &g, "A G ./1", "G ./1"),
        (known, &g, "A G ./.;A C 0/1", "G 0/."),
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
        let body: String = input
            .split(';')
            .map(|line| {
                let fields: Vec<_> = line.split(' ').collect();
                let (reference, alt, gt) = (fields[0], fields[1], fields[2]);
                format!("1\t1500\t.\t{reference}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
            })
            .collect();
        let vcf = write_sample_vcf(&temp, meta, &body)?;
        convert_vcf_against_panel(&temp, vcf, write_panel(&temp, panel)?)?;
        let rows = vcf_rows(temp.child("out_panel.vcf").path())?;
        let mut written: Vec<_> = rows.iter().map(|row| format!("{} {}", row[4], row[9])).collect();
        written.sort();
        assert_eq!(written.join(";"), expected, "{meta}{input}");
        assert!(rows.iter().all(|row| row[1] == "1500" && row[3] == "A"));
    }
    Ok(())
}

#[test]
fn an_a_c_het_is_never_rescued_onto_the_only_panel_alt_g() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(&temp, "1\t1500\t.\tA\tG\t.\tPASS\tAC=5;AN=100\tGT\t0/0\n")?;
    let input = write_sample_vcf(&temp, "", "1\t1500\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n")?;
    let records = convert_vcf_against_panel(&temp, input, panel)?;
    let at = records_at(&records, 1500);
    assert_eq!(at.len(), 1);
    assert!(at[0].2.is_empty(), "missing, not A/G: {:?}", at[0]);
    Ok(())
}

#[test]
fn the_input_header_strand_prior_drives_flips_and_palindromes() -> Result<()> {
    let panel_body = "1\t100\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t200\t.\tA\tT\t.\tPASS\tAC=5;AN=100\tGT\t0/0\n";
    // A reverse-strand hom-alt at the A>G site reads C/C; a rare A/T
    // homozygote reads T/T.
    let body = "1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n\
1\t200\t.\tA\tT\t.\tPASS\t.\tGT\t1/1\n";

    // Reference-oriented input (no prior): the C/C is left missing, the A/T
    // homozygote is kept as called.
    let temp = TempDir::new()?;
    let panel = write_panel(&temp, panel_body)?;
    let input = write_sample_vcf(&temp, "", body)?;
    let records = convert_vcf_against_panel(&temp, input, panel)?;
    assert!(records_at(&records, 100)[0].2.is_empty());
    assert_eq!(
        records_at(&records, 200)[0].2,
        vec!["T".to_string(), "T".to_string()]
    );

    // Strand-uncertain input (8% of sites reversed): C/C is resolved to G/G,
    // and the rare T/T is as likely a flipped A/A, so it is dropped.
    let temp = TempDir::new()?;
    let panel = write_panel(&temp, panel_body)?;
    let input = write_sample_vcf(&temp, "##pgsStrandFlipPrior=0.08\n", body)?;
    let records = convert_vcf_against_panel(&temp, input, panel)?;
    let at100 = records_at(&records, 100);
    assert_eq!(at100[0].1, vec!["G".to_string()]);
    assert_eq!(at100[0].2, vec!["G".to_string(), "G".to_string()]);
    assert!(records_at(&records, 200)[0].2.is_empty());
    Ok(())
}

#[test]
fn a_complete_call_set_gets_every_absent_panel_site_as_hom_ref() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        "1\t100\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t100\t.\tA\tC\t.\tPASS\tAC=2;AN=100\tGT\t0/0\n\
1\t200\t.\tA\tC\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t300\t.\tA\tT\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t500\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t501\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t600\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n",
    )?;
    let input = write_sample_vcf(
        &temp,
        "##pgsAbsentGenotypes=HomRef\n",
        // A het at a split site, a no-call block over 250-350, a deletion
        // anchored at 500 that removes 501-502, and a no-call at 600.
        "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n\
1\t250\t.\tA\t<*>\t.\tPASS\tEND=350\tGT\t./.\n\
1\t500\t.\tAAA\tA\t.\tPASS\t.\tGT\t0/1\n\
1\t600\t.\tA\tG\t.\tPASS\t.\tGT\t./.\n",
    )?;
    let records = convert_vcf_against_panel(&temp, input, panel)?;
    let one = |pos: usize, alt: &str| -> Vec<String> {
        records_at(&records, pos)
            .into_iter()
            .find(|(_, alts, _)| alts.len() == 1 && alts[0] == alt)
            .unwrap_or_else(|| panic!("no {pos} A>{alt} record"))
            .2
    };
    let aa = vec!["A".to_string(), "A".to_string()];
    // The called het, and the other split record at the same position as 0/0.
    assert_eq!(one(100, "G"), vec!["A".to_string(), "G".to_string()]);
    assert_eq!(one(100, "C"), aa);
    // Absent and outside every block: homozygous reference.
    assert_eq!(one(200, "C"), aa);
    // Inside the no-call block: missing.
    assert!(one(300, "T").is_empty());
    // The deletion's anchor base is intact; the base it deletes is not known.
    assert_eq!(one(500, "G"), aa);
    assert!(one(501, "G").is_empty());
    // The input's own no-call stays missing.
    assert!(one(600, "G").is_empty());
    // The block record itself is not emitted.
    assert!(
        records
            .iter()
            .all(|(r, _)| !r.alternate_bases().as_ref().iter().any(|a| a == "<*>"))
    );
    Ok(())
}

/// In a complete call set a panel site counts as homozygous reference unless the input says
/// otherwise, so every record that says so has to reach the panel, whatever the output leaves out.
#[test]
fn a_missing_call_in_a_complete_call_set_never_becomes_hom_ref() -> Result<()> {
    let temp = TempDir::new()?;
    let panel = write_panel(
        &temp,
        "1\t100\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t200\t.\tA\tC\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t300\t.\tA\tT\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n\
1\t400\t.\tA\tG\t.\tPASS\tAC=20;AN=100\tGT\t0/0\n",
    )?;
    // A failed het, a missing call that names no ALT, and a failed reference block over 300.
    let input = write_sample_vcf(
        &temp,
        "##pgsAbsentGenotypes=HomRef\n",
        "1\t100\t.\tA\tG\t.\tLowQual\t.\tGT\t0/1\n\
1\t200\t.\tA\t.\t.\tPASS\t.\tGT\t./.\n\
1\t250\t.\tA\t<*>\t.\tLowQual\tEND=350\tGT\t0/0\n",
    )?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    // In .bed, 0 is homozygous reference, 2 is heterozygous and 1 is missing.
    for (failed_calls_missing, genotypes, bed) in [
        (false, ["0/1", "./.", "0/0", "0/0"], [2, 1, 0, 0]),
        (true, ["./.", "./.", "./.", "0/0"], [1, 1, 1, 0]),
    ] {
        let vcf = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input.clone(), reference.clone(), vcf.clone());
        config.input_format = InputFormat::Vcf;
        config.input_build = Some("GRCh38".into());
        config.panel = Some(panel.clone());
        config.set_failed_calls_missing = failed_calls_missing;
        config.include_reference_sites = false;
        convert_dtc_file(config.clone())?;
        let written: Vec<_> = vcf_rows(&vcf)?
            .into_iter()
            .map(|row| row[9].clone())
            .collect();
        assert_eq!(written, genotypes, "missing={failed_calls_missing}");

        config.output = temp.child("plink").path().to_path_buf();
        config.output_format = convert_genome::OutputFormat::Plink;
        convert_dtc_file(config)?;
        let written = fs::read(temp.child("plink.bed").path())?;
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
    let input = write_sample_vcf(
        &temp,
        &described.concat(),
        &["LowQual", "PASS"]
            .map(|filter| format!("1\t10\t.\tA\tG\t.\t{filter}\t.\tGT:DS:HDS:GP:DP\t{CALL}\n"))
            .concat(),
    )?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    for (missing, failed) in [(false, CALL), (true, "./.:.:.:.:7")] {
        let out = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input.clone(), reference.clone(), out.clone());
        config.input_format = InputFormat::Vcf;
        config.input_build = Some("GRCh38".into());
        config.set_failed_calls_missing = missing;
        convert_dtc_file(config)?;
        let written: Vec<_> = vcf_rows(&out)?
            .into_iter()
            .map(|row| row[9].clone())
            .collect();
        assert_eq!(written, [failed, CALL], "missing={missing}");
    }
    Ok(())
}

#[test]
fn standardize_outputs_sorted_positions() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let input = write_dtc(
        &temp,
        "##fileformat=VCFv4.2\n\
##contig=<ID=1,length=2000>\n\
##contig=<ID=chr1,length=2000>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n\
1\t20\t.\tA\tG\t.\t.\t.\tGT\t0/1\n\
chr1\t10\t.\tA\tG\t.\t.\t.\tGT\t0/1\n",
    )?;

    let vcf_path = temp.child("out_standardize_sorted.vcf");
    let mut config = base_config(input, reference, vcf_path.path().to_path_buf());
    config.input_format = InputFormat::Vcf;
    config.standardize = true;
    convert_dtc_file(config)?;

    let mut reader = vcf::io::reader::Builder::default().build_from_path(vcf_path.path())?;
    let header = reader.read_header()?;

    let mut last_pos: Option<usize> = None;
    for result in reader.record_bufs(&header) {
        let record = result?;
        assert_eq!(record.reference_sequence_name(), "1");
        let pos = usize::from(record.variant_start().expect("missing pos"));
        if let Some(prev) = last_pos {
            assert!(
                pos >= prev,
                "positions not sorted after standardize: {} then {}",
                prev,
                pos
            );
        }
        last_pos = Some(pos);
    }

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
    let samples = [".:.:.:.:.", "3,4:20,0,30:1:0,1,0:7"];
    let body: String = (1..)
        .zip(samples)
        .map(|(pos, sample)| {
            format!("1\t{pos}\t.\tA\tG\t.\t.\t.\tGT:AD:PL:DS:GP:DP\t0/1:{sample}\n")
        })
        .collect();
    let input = write_sample_vcf(&temp, &meta.concat(), &body)?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let bcf = temp.child("out.bcf").path().to_path_buf();
    let mut config = base_config(input, reference, bcf.clone());
    config.input_format = InputFormat::Vcf;
    config.input_build = Some("GRCh38".into());
    config.output_format = OutputFormat::Bcf;
    convert_dtc_file(config.clone())?;

    let back = temp.child("back.vcf").path().to_path_buf();
    config.input = bcf;
    config.input_format = InputFormat::Bcf;
    config.output = back.clone();
    config.output_format = OutputFormat::Vcf;
    convert_dtc_file(config)?;
    let rows: Vec<_> = vcf_rows(&back)?
        .into_iter()
        .map(|row| row[8..].join(" "))
        .collect();
    assert_eq!(rows, ["GT 0/1", "GT:AD:PL:DS:GP:DP 0/1:3,4:20,0,30:1:0,1,0:7"]);
    Ok(())
}

/// The data lines of a VCF, split into columns.
fn vcf_rows(path: &std::path::Path) -> Result<Vec<Vec<String>>> {
    Ok(fs::read_to_string(path)?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect())
}

#[test]
fn standardizing_a_swapped_ref_swaps_the_genotype_and_keeps_the_filter() -> Result<()> {
    // The reference reads A everywhere, so REF=G is the wrong way round: a sample that is
    // homozygous for its REF is homozygous for the ALT.
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let input = write_sample_vcf(
        &temp,
        "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
        "1\t100\t.\tG\tA\t.\tLowQual\t.\tGT\t0/0\n\
1\t200\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n\
1\t300\t.\tG\tC,A\t.\tPASS\t.\tGT\t1/2\n\
1\t400\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n\
1\t500\t.\tG\t.\t.\tPASS\t.\tGT\t0/0\n",
    )?;
    let out = temp.child("out.vcf");
    let mut config = base_config(input, reference, out.path().to_path_buf());
    config.input_format = InputFormat::Vcf;
    config.input_build = Some("GRCh38".into());
    config.standardize = true;
    convert_dtc_file(config)?;

    let records = read_records(out.path())?;
    let called = |pos: usize| {
        let at = records_at(&records, pos);
        assert_eq!(at.len(), 1, "{pos}");
        assert_eq!(at[0].0, "A", "{pos}");
        at[0].2.join("")
    };
    assert_eq!(called(100), "GG");
    assert_eq!(called(200), "AA");
    assert_eq!(called(300), "AC");
    assert_eq!(called(400), "AG");
    let rows = vcf_rows(out.path())?;
    let filters: Vec<&str> = rows.iter().map(|row| row[6].as_str()).collect();
    assert_eq!(filters, ["LowQual", "PASS", "PASS", "PASS", "PASS"]);
    // Without the reference's base among the alleles, REF stays wrong for the caller to see: it
    // is the only sign of a file in another build.
    assert_eq!((&*rows[4][3], &*rows[4][4], &*rows[4][9]), ("G", ".", "0/0"));
    Ok(())
}

#[test]
fn standardizing_drops_an_indel_whose_ref_is_not_the_reference_sequence() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let input = write_sample_vcf(
        &temp,
        "",
        "1\t100\t.\tAA\tA\t.\tPASS\t.\tGT\t0/1\n\
1\t200\t.\tAC\tA\t.\tPASS\t.\tGT\t0/1\n\
1\t300\t.\tG\tA,GT\t.\tPASS\t.\tGT\t1/2\n",
    )?;
    let out = temp.child("out.vcf");
    let mut config = base_config(input, reference, out.path().to_path_buf());
    config.input_format = InputFormat::Vcf;
    config.input_build = Some("GRCh38".into());
    config.standardize = true;
    let summary = convert_dtc_file(config)?;
    let rows = vcf_rows(out.path())?;
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0][1], "100");
    assert_eq!(rows[0][9], "0/1");
    assert_eq!(summary.reference_failures, 2);
    Ok(())
}

#[test]
fn a_truncated_input_is_an_error_not_a_shorter_genome() -> Result<()> {
    use std::io::Write;
    use zip::CompressionMethod::{Deflated, Stored};

    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let cut = |bytes: &[u8], name: &str| -> Result<PathBuf> {
        let path = temp.child(name).path().to_path_buf();
        fs::write(&path, &bytes[..bytes.len() * 3 / 4])?;
        Ok(path)
    };
    let gzipped = |text: &str, name: &str| -> Result<PathBuf> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::none());
        encoder.write_all(text.as_bytes())?;
        cut(&encoder.finish()?, name)
    };
    let zipped = |text: &str, name: &str, method: zip::CompressionMethod| -> Result<PathBuf> {
        let mut bytes = std::io::Cursor::new(Vec::new());
        let mut zip = zip::ZipWriter::new(&mut bytes);
        let options = zip::write::SimpleFileOptions::default().compression_method(method);
        zip.start_file("genome", options)?;
        zip.write_all(text.as_bytes())?;
        zip.finish()?;
        cut(bytes.get_ref(), name)
    };
    let mut dtc = String::new();
    let mut body = String::new();
    for pos in 1..=2000 {
        dtc.push_str(&format!("rs{pos}\t1\t{pos}\tAA\n"));
        body.push_str(&format!("1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"));
    }
    let vcf = fs::read_to_string(write_sample_vcf(&temp, "", &body)?)?;
    // One block, without the empty one that ends a file: what is left of a file cut in between.
    let one_block = |text: &str, name: &str| -> Result<PathBuf> {
        let mut writer = noodles::bgzf::io::Writer::new(Vec::new());
        writer.write_all(text.as_bytes())?;
        writer.flush()?;
        let path = temp.child(name).path().to_path_buf();
        fs::write(&path, writer.get_ref())?;
        Ok(path)
    };

    for (input, format) in [
        (gzipped(&dtc, "cut.txt.gz")?, InputFormat::Dtc),
        (gzipped(&vcf, "cut.vcf.gz")?, InputFormat::Vcf),
        (one_block(&dtc, "block.txt.gz")?, InputFormat::Dtc),
        (one_block(&vcf, "block.vcf.gz")?, InputFormat::Vcf),
        (zipped(&dtc, "cut.zip", Deflated)?, InputFormat::Dtc),
        (zipped(&vcf, "cut.vcf.zip", Deflated)?, InputFormat::Vcf),
        (zipped(&dtc, "cut.stored.zip", Stored)?, InputFormat::Dtc),
        (
            zipped(&vcf, "cut.stored.vcf.zip", Stored)?,
            InputFormat::Vcf,
        ),
    ] {
        let out = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input, reference.clone(), out);
        config.input_format = format;
        config.input_build = Some("GRCh38".into());
        let case = config.input.display().to_string();
        assert!(convert_dtc_file(config).is_err(), "{case}");
    }
    Ok(())
}

/// Where a complete file has no record, the person is homozygous reference. A record that cannot be
/// read must not turn into that.
#[test]
fn an_unreadable_record_in_a_complete_call_set_is_an_error() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let sites = [50, 100].map(|pos| format!("1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\n"));
    let panel = write_panel(&temp, &sites.concat())?;
    let quality = "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n";
    let body = "1\t50\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:40\n\
1\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t1/1:35.7\n";
    for meta in ["", "##pgsAbsentGenotypes=HomRef\n"] {
        let input = write_sample_vcf(&temp, &format!("{meta}{quality}"), body)?;
        let out = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input, reference.clone(), out);
        config.input_format = InputFormat::Vcf;
        config.input_build = Some("GRCh38".into());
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
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let body: String = (1..=100)
        .map(|pos| format!("1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"))
        .collect();
    let bcf = as_bcf(&write_sample_vcf(&temp, "", &body)?)?;
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::none());
    let mut decoder = flate2::read::MultiGzDecoder::new(fs::File::open(&bcf)?);
    std::io::copy(&mut decoder, &mut encoder)?;
    let bytes = encoder.finish()?;

    // The end of the file, its checksum, and more than one record.
    for lost in 0..80 {
        let input = temp.child("cut.bcf").path().to_path_buf();
        fs::write(&input, &bytes[..bytes.len() - lost])?;
        let out = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input, reference.clone(), out);
        config.input_format = InputFormat::Bcf;
        config.input_build = Some("GRCh38".into());
        let result = convert_dtc_file(config);
        assert_eq!(result.is_ok(), lost == 0, "{lost} bytes lost: {result:?}");
    }
    Ok(())
}

/// Tools write an empty list as one missing value or as many.
#[test]
fn an_empty_list_does_not_speak_for_a_call_without_a_read() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let meta = "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"Dosage\">\n\
##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Probabilities\">\n";
    let fields = [
        ".:.",
        ".,.:.",
        ".:.,.,.,.,.,.",
        "0,.:.",
        "0,0:1,0,0,0,0,0",
    ];
    let body: String = (1..)
        .zip(fields)
        .map(|(pos, fields)| {
            format!("1\t{pos}\t.\tA\tG,T\t.\t.\t.\tGT:DP:DS:GP\t0/0:0:{fields}\n")
        })
        .collect();
    // noodles cannot write a BCF list that is a single missing value.
    let in_full = body.replace(":.:", ":.,.:").replace(":.\n", ":.,.,.,.,.,.\n");
    let bcf = as_bcf(&write_sample_vcf(&temp, meta, &in_full)?)?;
    let vcf = write_sample_vcf(&temp, meta, &body)?;
    for (input, format) in [(vcf, InputFormat::Vcf), (bcf, InputFormat::Bcf)] {
        let out = temp.child("out.vcf").path().to_path_buf();
        let mut config = base_config(input, reference.clone(), out.clone());
        config.input_format = format;
        config.input_build = Some("GRCh38".into());
        let summary = convert_dtc_file(config)?;
        assert_eq!(summary.calls_without_reads, 3, "{format:?}");
        let rows = vcf_rows(&out)?;
        let genotypes: Vec<_> = rows.iter().map(|row| row[9].split(':').next()).collect();
        let expected = ["./.", "./.", "./.", "0/0", "0/0"].map(Some);
        assert_eq!(genotypes, expected, "{format:?}");
    }
    Ok(())
}

#[test]
fn an_input_that_cannot_be_lifted_is_an_error() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference(&temp)?;
    let input = write_dtc(&temp, "rs1\t1\t2\tCC\n")?;
    let out = temp.child("out.vcf").path().to_path_buf();
    let mut config = base_config(input, reference, out.clone());
    config.input_build = Some("T2T-CHM13v2.0".into());
    let error = format!("{:#}", convert_dtc_file(config).unwrap_err());
    assert!(
        error.contains("cannot lift the input from T2T-CHM13v2.0 to GRCh38"),
        "unexpected: {error}"
    );
    assert!(!out.exists());
    Ok(())
}

#[test]
fn dtc_strand_is_judged_on_the_whole_file() -> Result<()> {
    let temp = TempDir::new()?;
    let reference = write_reference_with_base(&temp, 'A', 2000)?;
    let convert = |rows: &dyn Fn(usize) -> &'static str, name: &str| -> Result<PathBuf> {
        let dtc: String = (1..=100)
            .map(|pos| format!("rs{pos}\t1\t{pos}\t{}\n", rows(pos)))
            .collect();
        let input = write_dtc(&temp, &dtc)?;
        let out = temp.child(name).path().to_path_buf();
        let mut config = base_config(input, reference.clone(), out.clone());
        config.input_build = Some("GRCh38".into());
        convert_dtc_file(config)?;
        Ok(out)
    };

    // All on the reverse strand: T is the reference A, and G is C.
    let reverse = convert(&|pos| if pos == 50 { "TG" } else { "TT" }, "reverse.vcf")?;
    let rows = vcf_rows(&reverse)?;
    assert_eq!(rows.len(), 100);
    for row in rows {
        let (alt, genotype) = if row[1] == "50" {
            ("C", "0/1")
        } else {
            (".", "0/0")
        };
        assert_eq!((row[3].as_str(), row[4].as_str()), ("A", alt), "{}", row[1]);
        assert_eq!(row[9], genotype, "{}", row[1]);
    }

    // Half on each strand: no single answer, so no output that guesses one.
    let mixed = convert(&|pos| if pos % 2 == 0 { "TT" } else { "AA" }, "mixed.vcf");
    let error = format!("{:#}", mixed.unwrap_err());
    assert!(
        error.contains("Inconsistent strand orientation"),
        "unexpected: {error}"
    );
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
        let reference = temp.child("mixed.fa");
        reference.write_str(&fasta)?;
        let out = temp.child("out.vcf").path().to_path_buf();
        let input = write_dtc(&temp, &export)?;
        let mut config = base_config(input, reference.path().to_path_buf(), out.clone());
        config.input_build = Some("GRCh38".into());

        let error = format!("{:#}", convert_dtc_file(config.clone()).unwrap_err());
        assert!(error.contains(&format!("Inconsistent strand orientation {refused}")), "{error}");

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
