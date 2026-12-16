use convert_genome::dtc::Record;
use convert_genome::reference::ReferenceGenome;
use convert_genome::source_ref::{InferredStrand, infer_strand_lock};

/// `count` SNPs from position 1 on, called `odd` and `even` in turn.
fn snps(chromosome: &str, [odd, even]: [&str; 2], count: u64) -> Vec<Record> {
    (1..=count)
        .map(|position| Record {
            id: None,
            chromosome: chromosome.into(),
            position,
            genotype: [even, odd][position as usize % 2].into(),
            metrics: None,
        })
        .collect()
}

/// Infer the strand against a reference that reads AGAG... on every chromosome.
fn infer(records: &[Record]) -> Result<InferredStrand, String> {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("source.fa");
    let bases = "AG".repeat(1500);
    let fasta = ["chr1", "chr2", "chrM"].map(|name| format!(">{name}\n{bases}\n"));
    std::fs::write(&path, fasta.concat()).unwrap();
    let reference = ReferenceGenome::open(&path, None).unwrap();
    infer_strand_lock(records, &reference).map_err(|e| e.to_string())
}

const PLUS: [&str; 2] = ["AA", "GG"];
const MINUS: [&str; 2] = ["TT", "CC"];

#[test]
fn a_file_on_one_strand_is_recognized() {
    assert_eq!(infer(&snps("1", PLUS, 60)), Ok(InferredStrand::Forward));
    assert_eq!(infer(&snps("1", MINUS, 60)), Ok(InferredStrand::Reverse));
}

#[test]
fn heterozygotes_that_read_the_same_on_both_strands_say_nothing() {
    let error = infer(&snps("1", ["AT", "CG"], 60)).unwrap_err();
    assert!(
        error.contains("Too few informative SNPs (0)"),
        "unexpected: {error}"
    );
}

#[test]
fn a_flipped_chromosome_is_found_after_thousands_of_good_snps() {
    let records = [snps("1", PLUS, 2500), snps("2", MINUS, 100)].concat();
    let error = infer(&records).unwrap_err();
    assert!(
        error.contains("Inconsistent strand orientation on chromosome 2: 0.0% Plus"),
        "unexpected: {error}"
    );
}

#[test]
fn the_mitochondrion_does_not_count() {
    let records = [snps("1", PLUS, 60), snps("MT", MINUS, 100)].concat();
    assert_eq!(infer(&records), Ok(InferredStrand::Forward));
}
