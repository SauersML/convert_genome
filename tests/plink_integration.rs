use convert_genome::plink::PlinkWriter;
use noodles::core::Position;
use noodles::vcf::variant::record_buf::{RecordBuf, Samples, samples::sample::Value};

/// The example of the format's description: three variants of six people.
#[test]
fn the_bed_file_of_plinks_example() {
    let dir = tempfile::tempdir().unwrap();
    let prefix = dir.path().join("test");
    let mut writer = PlinkWriter::new(&prefix).unwrap();
    for (position, reference, alternate, genotypes) in [
        (1, "G", "A", ["0/0", "1/1", "./.", "1/1", "1/1", "1/1"]),
        (2, "1", "2", ["1/1", "./.", "0/1", "1/1", "1/1", "1/1"]),
        (3, "A", "C", ["1/1", "0/1", "0/1", "./.", "./.", "0/0"]),
    ] {
        let keys = [String::from("GT")].into_iter().collect();
        let samples = genotypes.map(|genotype| vec![Some(Value::String(genotype.into()))]);
        let record = RecordBuf::builder()
            .set_reference_sequence_name("1")
            .set_ids([format!("snp{position}")].into_iter().collect())
            .set_variant_start(Position::try_from(position).unwrap())
            .set_reference_bases(reference)
            .set_alternate_bases(vec![alternate.to_string()].into())
            .set_samples(Samples::new(keys, samples.into()))
            .build();
        writer.write_variant(&record).unwrap();
    }
    drop(writer);

    let bed = std::fs::read(prefix.with_extension("bed")).unwrap();
    assert_eq!(bed, [0x6C, 0x1B, 0x01, 0xDC, 0x0F, 0xE7, 0x0F, 0x6B, 0x01]);
}
