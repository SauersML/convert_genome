use std::io::{Cursor, Write};

use convert_genome::{ConversionConfig, convert_dtc_file};

const VCF: &[u8] = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1\n";
const DTC: &[u8] = b"# This is a comment\n# Another comment\nrs1\t1\t1\tAC\n";

fn gz(data: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(data).unwrap();
    encoder.finish().unwrap()
}

fn zip(data: &[u8]) -> Vec<u8> {
    let mut archive = zip::ZipWriter::new(Cursor::new(Vec::new()));
    let options = zip::write::SimpleFileOptions::default();
    archive.start_file("inner", options).unwrap();
    archive.write_all(data).unwrap();
    archive.finish().unwrap().into_inner()
}

/// Convert a file of this name and content that holds one variant.
fn assert_converts(name: &str, content: &[u8]) {
    let dir = tempfile::tempdir().unwrap();
    let file = |name: &str, content: &[u8]| {
        let path = dir.path().join(name);
        std::fs::write(&path, content).unwrap();
        path
    };
    let config = ConversionConfig {
        reference_fasta: Some(file("ref.fa", b">1\nACGTACGTACGT\n")),
        sex: Some(convert_genome::cli::Sex::Female),
        // One heterozygous array call does not tell the builds apart.
        input_build: name.starts_with("array").then(|| "GRCh38".into()),
        // Nor their strands.
        alleles_as_written: true,
        min_emitted_variants: 0,
        min_build_confidence: 0.0,
        max_parse_error_ratio: 1.0,
        ..ConversionConfig::new(file(name, content), dir.path().join("out.vcf"))
    };
    let summary = convert_dtc_file(config).unwrap_or_else(|e| panic!("{name}: {e:#}"));
    assert_eq!(summary.variant_records, 1, "{name}");
}

#[test]
fn every_layer_of_compression_is_taken_off() {
    assert_converts("calls.vcf", VCF);
    assert_converts("calls.vcf.gz", &gz(VCF));
    assert_converts("calls.vcf.zip", &zip(VCF));
    assert_converts("calls.vcf.gz.zip", &zip(&gz(VCF)));
    assert_converts("calls.vcf.gz.gz", &gz(&gz(VCF)));
    assert_converts("array.txt", DTC);
    assert_converts("array.txt.gz.zip", &zip(&gz(DTC)));
}

#[test]
fn the_content_decides_and_not_the_extension() {
    assert_converts("calls.txt", &gz(VCF));
    assert_converts("calls.gz", &zip(VCF));
}
