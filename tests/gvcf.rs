//! A gVCF names the stretches where a person is homozygous reference, not each site. With a panel,
//! it has to give the same genotypes as a VCF that names them.

use std::{fs, path::Path};

use anyhow::Result;
use convert_genome::cli::Sex;
use convert_genome::input::InputFormat;
use convert_genome::{ConversionConfig, OutputFormat, convert_dtc_file};

/// Panel sites: position, REF, ALT, and the person's genotype.
const SITES: [(usize, &str, &str, &str); 14] = [
    (1010, "A", "G", "0/0"),
    (1015, "C", "T", "0/0"),
    (1039, "T", "C", "0/0"),
    (1040, "G", "A", "0/1"),
    (1041, "T", "C", "0/0"),
    (1050, "A", "C", "0/0"),
    (1069, "G", "T", "0/0"),
    (1070, "C", "A", "1/1"),
    (1071, "A", "G", "./."),
    (1080, "C", "T", "./."),
    (1081, "G", "A", "./."),
    (1090, "T", "C", "./."),
    (1091, "C", "T", "./."),
    (1100, "A", "G", "./."),
];

const GVCF: &str = "\
1 1010 . A <NON_REF> . . END=1039 GT:DP:GQ:MIN_DP 0/0:30:81:27
1 1040 . G A,<NON_REF> . . . GT 0/1
1 1041 . T <NON_REF> . . END=1069 GT 0/0
1 1070 . C A,<NON_REF> . . . GT 1/1
1 1071 . A <NON_REF> . . END=1080 GT:DP:GQ:MIN_DP 0/0:0:0:0
1 1081 . G <NON_REF> . . END=1090 GT:DP:GQ:MIN_DP 0/0:8:0:6
1 1091 . C <NON_REF> . . END=1100 GT:DP:GQ:MIN_DP ./.:0:0:0
";

const COMPLETE: &str = "##pgsAbsentGenotypes=HomRef\n";
const HEADER: &str = "\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Lowest depth\">
##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"Reference quality\">
##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"Dosage\">
##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Probabilities\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
";

/// Convert `records` against a panel with `sites`: position, ALT and genotype of each output row.
///
/// The genome reads A, except where [`SITES`] names another REF.
fn convert(
    dir: &Path,
    meta: &str,
    records: &str,
    sites: &[(usize, &str, &str)],
    failed_calls_missing: bool,
) -> Result<Vec<(usize, String, String)>> {
    let mut genome = vec![b'A'; 2000];
    for (position, reference, ..) in SITES {
        genome[position - 1] = reference.as_bytes()[0];
    }
    let path = |name: &str| dir.join(name);
    fs::write(path("ref.fa"), format!(">1\n{}\n", String::from_utf8(genome)?))?;
    let start = "##fileformat=VCFv4.2\n##contig=<ID=1,length=2000>\n";
    // `meta` can describe GP in another way.
    let is_other = |line: &&str| !(line.contains("ID=GP,") && meta.contains("ID=GP,"));
    let header: String = HEADER.split_inclusive('\n').filter(is_other).collect();
    fs::write(
        path("input.vcf"),
        format!("{start}{meta}{header}{}", records.replace(' ', "\t")),
    )?;
    let panel: String = sites
        .iter()
        .map(|(position, reference, alt)| {
            format!("1\t{position}\t.\t{reference}\t{alt}\t.\tPASS\t.\tGT\t0/0\n")
        })
        .collect();
    fs::write(path("panel.vcf"), format!("{start}{HEADER}{panel}"))?;

    let mut config = ConversionConfig {
        input: path("input.vcf"),
        input_format: InputFormat::Vcf,
        input_origin: "input.vcf".into(),
        reference_fasta: Some(path("ref.fa")),
        reference_origin: None,
        reference_fai: None,
        reference_fai_origin: None,
        output: path("out.vcf"),
        output_dir: None,
        output_format: OutputFormat::Vcf,
        sample_id: "S".into(),
        assembly: "GRCh38".into(),
        include_reference_sites: true,
        set_failed_calls_missing: failed_calls_missing,
        alleles_as_written: false,
        sex: Some(Sex::Female),
        standardize: false,
        panel: Some(path("panel.vcf")),
        input_build: Some("GRCh38".into()),
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 0.0,
    };
    convert_dtc_file(config.clone())?;
    let rows: Vec<_> = fs::read_to_string(path("out.vcf"))?
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').map(str::to_string).collect::<Vec<_>>())
        .map(|row| {
            let genotype = row[9].split(':').next().unwrap_or_default().to_string();
            Ok((row[1].parse()?, row[4].clone(), genotype))
        })
        .collect::<Result<_>>()?;

    // PLINK says the same: 0 is homozygous reference, 2 heterozygous, 1 missing.
    config.output = path("plink");
    config.output_format = OutputFormat::Plink;
    convert_dtc_file(config)?;
    let codes: Vec<u8> = rows
        .iter()
        .map(|(.., genotype)| match genotype.replace('|', "/").as_str() {
            "0/0" | "0" => 0,
            "0/1" => 2,
            "1/1" | "1" => 3,
            _ => 1,
        })
        .collect();
    assert_eq!(fs::read(path("plink.bed"))?[3..], codes, "{records}");
    Ok(rows)
}

/// `sites` as rows of [`convert`], with the genotypes that belong to them.
fn rows(sites: &[(usize, &str, &str)]) -> Vec<(usize, String, String)> {
    sites
        .iter()
        .map(|(position, alt, genotype)| (*position, alt.to_string(), genotype.to_string()))
        .collect()
}

#[test]
fn a_gvcf_gives_the_same_genotypes_as_the_persons_vcf() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let named: String = SITES
        .iter()
        .map(|(position, reference, alt, gt)| format!("1 {position} . {reference} {alt} . . . GT {gt}\n"))
        .collect();
    let without_alt: String = SITES
        .iter()
        .map(|(position, reference, alt, gt)| {
            let alt = if gt.contains('1') { alt } else { "." };
            format!("1 {position} . {reference} {alt} . . . GT {gt}\n")
        })
        .collect();
    // The last site is in no record: only a complete call set says anything about it.
    let mut panel: Vec<_> = SITES.iter().map(|(p, r, a, _)| (*p, *r, *a)).collect();
    panel.push((1500, "A", "G"));
    let mut expected: Vec<_> = SITES.iter().map(|(p, _, a, gt)| (*p, *a, *gt)).collect();
    for meta in ["", COMPLETE] {
        if meta == COMPLETE {
            expected.push((1500, "G", "0/0"));
        }
        for records in [
            GVCF,
            &GVCF.replace("<NON_REF>", "<*>"),
            &GVCF.replace("T <NON_REF> . . END=1069", "T . . . END=1069"),
            &named,
            &without_alt,
        ] {
            let written = convert(dir.path(), meta, records, &panel, false)?;
            assert_eq!(written, rows(&expected), "{meta}{records}");
        }
    }
    Ok(())
}

/// Each record is over the panel's 1200 A>G, and says there what is expected with it.
#[test]
fn a_record_that_names_no_alt_is_a_reference_call_when_there_was_data() -> Result<()> {
    let dir = tempfile::tempdir()?;
    for (record, genotype) in [
        ("<NON_REF> . . END=1300 GT 0/0", "0/0"),
        ("<NON_REF> . . END=1300 GT 0|0", "0|0"),
        ("<NON_REF> . . END=1300 GT 0", "0"),
        // Without a genotype, the number of copies is not known.
        ("<NON_REF> . . END=1300 GT .", "./."),
        ("<NON_REF> . . END=1300 GT:DP:GQ 0/0:.:.", "0/0"),
        ("<NON_REF> . . END=1300 GT:DP:GQ 0/0:1:1", "0/0"),
        ("<NON_REF> . . END=1300 GT:DP 0/0:0", "./."),
        ("<NON_REF> . . END=1300 GT:MIN_DP 0/0:0", "./."),
        ("<NON_REF> . . END=1300 GT:RGQ 0/0:0", "./."),
        ("<NON_REF> . . END=1300 GT:GQ 0:0", "."),
        ("<NON_REF> . . END=1300 GT 0/1", "./."),
        ("<NON_REF> . . END=1300 GT 0/.", "./."),
        ("<NON_REF> . . . GT:GQ 0/0:9", "0/0"),
        ("<NON_REF> . . . GT:GQ 0/0:0", "./."),
        (". . . . GT:DP 0/0:9", "0/0"),
        (". . . . GT:DP 0/0:0", "./."),
        ("G,<NON_REF> . . . GT 1/2", "./."),
        ("<NON_REF>,G . . . GT 0/2", "0/1"),
    ] {
        let written = convert(
            dir.path(),
            "",
            &format!("1 1200 . A {record}\n"),
            &[(1200, "A", "G")],
            false,
        )?;
        assert_eq!(written, rows(&[(1200, "G", genotype)]), "{record}");
    }
    Ok(())
}

/// Some callers write the reference call for all other alleles on a line of its own.
#[test]
fn a_reference_line_beside_a_variant_is_no_second_call() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let variant = "1 1200 . A G . . . GT 0/1\n";
    for alt in ["<NON_REF>", "<*>", "."] {
        let reference = format!("1 1200 . A {alt} . . . GT 0/0\n");
        for records in [
            format!("{variant}{reference}"),
            format!("{reference}{variant}"),
        ] {
            let written = convert(dir.path(), "", &records, &[(1200, "A", "G")], false)?;
            assert_eq!(written, rows(&[(1200, "G", "0/1")]), "{records}");
        }
    }
    Ok(())
}

/// A person cut out of a joint call has these where only the others had reads.
#[test]
fn a_call_without_data_is_missing() -> Result<()> {
    let dir = tempfile::tempdir()?;
    for (sample, genotype) in [
        ("GT:DP 0/0:0", "./."),
        ("GT:DP 0|0:0", ".|."),
        ("GT:DP /0/0:0", "./."),
        ("GT:DP 0:0", "."),
        ("GT:DP:DS 0/0:0:.", "./."),
        ("GT:DP:DS 0/0:0:.,.", "./."),
        ("GT:DP:GP 0/0:0:.,.,.", "./."),
        ("GT:DP:GP 0/0:0:0,0,0", "./."),
        ("GT:GP 0/0:0,0,0", "./."),
        ("GT:GP 0/1:0,0,0", "./."),
        ("GT:GP 1|1:0,0,0", ".|."),
        ("GT:DP:GP 0/1:9:0,0,0", "./."),
        ("GT:DS:GP 0/1:.:0,0,0", "./."),
        ("GT:DS:GP 0/1:1:0,0,0", "0/1"),
        ("GT:DS:GP 0/0:0:0,0,0", "0/0"),
        ("GT:GP 0/1:0,1,0", "0/1"),
        ("GT:GP 0/0:1,0,0", "0/0"),
        ("GT:DP 0/0:1", "0/0"),
        ("GT:DP 0/0:.", "0/0"),
        ("GT:DP 0/1:0", "0/1"),
        ("GT:DP:GQ 0/0:5:0", "0/0"),
        ("GT:DP:MIN_DP 0/0:5:0", "0/0"),
        ("GT:DP:DS 0/0:0:0.01", "0/0"),
        ("GT:DP:GP 0/0:0:0.9,0.1,0", "0/0"),
    ] {
        let record = format!("1 1200 . A G . . . {sample}\n");
        let written = convert(dir.path(), "", &record, &[(1200, "A", "G")], false)?;
        assert_eq!(written, rows(&[(1200, "G", genotype)]), "{sample}");
    }
    Ok(())
}

#[test]
fn a_certain_reference_call_is_not_one_without_data() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let phred = "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Phred-scaled posterior \
                 probabilities for genotypes\">\n";
    for (meta, record, genotype) in [
        ("", "A . . . . GT:GP 0/0:0", "0/0"),
        (phred, "A . . . . GT:GP 0/0:0", "0/0"),
        (phred, "A G . . . GT:DP:GP 0/0:9:0,27,270", "0/0"),
        (phred, "A G . . . GT:DP:GP 0/0:0:0,3,30", "./."),
        (phred, "A G . . . GT:GP 0/1:0,0,0", "0/1"),
    ] {
        let written = convert(
            dir.path(),
            meta,
            &format!("1 1200 . {record}\n"),
            &[(1200, "A", "G")],
            false,
        )?;
        assert_eq!(written, rows(&[(1200, "G", genotype)]), "{meta}{record}");
    }
    Ok(())
}

#[test]
fn blocks_decide_only_what_they_cover() -> Result<()> {
    let dir = tempfile::tempdir()?;
    // Two blocks side by side, one without data, and a call of its own inside the first.
    let records = "\
1 1200 . A <NON_REF> . . END=1299 GT 0/0
1 1250 . A C . . . GT 0/1
1 1300 . A <NON_REF> . LowQual END=1399 GT 0/0
1 1400 . A <NON_REF> . . END=1499 GT 0/0
1 1500 . A <NON_REF> . . END=1599 GT:DP 0/0:0
";
    let panel = [
        (1199, "AA", "A"),
        (1250, "A", "C"),
        (1250, "A", "G"),
        // The genome reads A here, so that this person is not homozygous for the panel's REF.
        (1260, "G", "A"),
        (1299, "AA", "A"),
        (1350, "A", "G"),
        (1499, "AA", "A"),
        (1599, "AA", "A"),
        (1700, "A", "G"),
    ];
    for (failed_calls_missing, failed) in [(false, "0/0"), (true, "./.")] {
        let expected = [
            (1250, "C", "0/1"),
            (1250, "G", "0/0"),
            (1260, "A", "./."),
            (1299, "A", failed),
            (1350, "G", failed),
            (1499, "A", "./."),
        ];
        let written = convert(dir.path(), "", records, &panel, failed_calls_missing)?;
        assert_eq!(written, rows(&expected));
    }
    Ok(())
}
