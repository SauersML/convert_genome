use std::fmt::Write;
use std::{fs, hint::black_box, path::Path};

use convert_genome::cli::Sex;
use convert_genome::dtc;
use convert_genome::input::InputFormat;
use convert_genome::reference::ReferenceGenome;
use convert_genome::{ConversionConfig, convert_dtc_file};
use criterion::{Criterion, Throughput, criterion_group, criterion_main};
use rayon::ThreadPoolBuilder;

const CHROMOSOMES: [&str; 6] = ["1", "2", "3", "4", "5", "X"];
const RECORDS: usize = 24_000;

/// A reference of `ACGT` repeats and calls at its `A`s: an array export and a VCF of the same size.
fn write_inputs(dir: &Path) {
    let mut reference = String::new();
    let mut array = String::new();
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",
    );
    for chrom in CHROMOSOMES {
        let sites = RECORDS / CHROMOSOMES.len();
        writeln!(reference, ">{chrom}\n{}", "ACGT".repeat(sites)).unwrap();
        for i in 0..sites {
            let position = 4 * i + 1;
            // Each carries the reference base, so the export reads as forward strand.
            let genotype = ["AC", "CA", "GA", "AG"][i % 4];
            writeln!(array, "rs{i}\t{chrom}\t{position}\t{genotype}").unwrap();
            let (alt, genotype) = (["C", "G", "T"][i % 3], ["0/0", "0/1", "1/1"][i % 7 % 3]);
            writeln!(
                vcf,
                "{chrom}\t{position}\t.\tA\t{alt}\t.\t.\t.\tGT\t{genotype}"
            )
            .unwrap();
        }
    }
    fs::write(dir.join("ref.fa"), reference).unwrap();
    fs::write(dir.join("array.txt"), array).unwrap();
    fs::write(dir.join("calls.vcf"), vcf).unwrap();
}

fn reading(c: &mut Criterion) {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path());
    let reference = ReferenceGenome::open(dir.path().join("ref.fa"), None).unwrap();
    c.bench_function("reference base", |b| {
        b.iter(|| reference.base("1", black_box(1000)).unwrap())
    });
    let array = fs::read(dir.path().join("array.txt")).unwrap();
    c.bench_function("array rows", |b| {
        b.iter(|| dtc::Reader::new(array.as_slice()).count())
    });
}

fn conversion(c: &mut Criterion) {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path());
    for (name, input, input_format, standardize) in [
        ("array", "array.txt", InputFormat::Dtc, false),
        ("VCF", "calls.vcf", InputFormat::Vcf, false),
        ("VCF standardized", "calls.vcf", InputFormat::Vcf, true),
    ] {
        let config = ConversionConfig {
            input_format,
            standardize,
            reference_fasta: Some(dir.path().join("ref.fa")),
            sex: Some(Sex::Female),
            // With a declared build nothing is downloaded.
            input_build: Some("GRCh38".into()),
            ..ConversionConfig::new(dir.path().join(input), dir.path().join("out.vcf"))
        };
        let mut group = c.benchmark_group(name);
        group.throughput(Throughput::Elements(RECORDS as u64));
        for (threads, label) in [(1, "one thread"), (0, "all cores")] {
            let pool = ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            group.bench_function(label, |b| {
                b.iter(|| pool.install(|| convert_dtc_file(config.clone())).unwrap())
            });
        }
        group.finish();
    }
}

criterion_group!(
    name = benches;
    config = Criterion::default().sample_size(20);
    targets = reading, conversion
);
criterion_main!(benches);
