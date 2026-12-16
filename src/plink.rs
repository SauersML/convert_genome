use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use noodles::vcf::variant::record::Ids;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record_buf::RecordBuf;
use noodles::vcf::variant::record_buf::samples::sample::Value;

use crate::cli::Sex;

/// What the names of an output's files start with: `output` without the extension of a genotype
/// file. Any other dot belongs to the name, as in `family.sample1`.
pub fn prefix(output: &Path) -> PathBuf {
    match output.extension().and_then(|extension| extension.to_str()) {
        Some("vcf" | "bcf" | "bed" | "bim" | "fam") => output.with_extension(""),
        _ => output.to_path_buf(),
    }
}

/// The code of a missing genotype in a .bed file.
const MISSING: u8 = 0b01;

/// PLINK 1.9 Writer for .bed, .bim, .fam files
pub struct PlinkWriter {
    bed: BufWriter<File>,
    bim: BufWriter<File>,
    fam: BufWriter<File>,
    samples_written: bool,
}

impl PlinkWriter {
    /// Create a new PlinkWriter.
    /// The files are named after the [`prefix`] of `output`.
    pub fn new<P: AsRef<Path>>(output: P) -> io::Result<Self> {
        let prefix = prefix(output.as_ref());
        let create = |extension: &str| -> io::Result<_> {
            let mut path = prefix.clone().into_os_string();
            path.push(extension);
            Ok(BufWriter::new(File::create(path)?))
        };
        let mut bed = create(".bed")?;
        let bim = create(".bim")?;
        let fam = create(".fam")?;

        // Write Magic Bytes for .bed (SNP-major mode)
        // 0x6C 0x1B 0x01
        bed.write_all(&[0x6C, 0x1B, 0x01])?;

        Ok(Self {
            bed,
            bim,
            fam,
            samples_written: false,
        })
    }

    /// Write the .fam file using sample ID and Sex.
    /// This should be called once before writing variants.
    pub fn write_fam(&mut self, sample_id: &str, sex: Sex) -> io::Result<()> {
        if self.samples_written {
            return Ok(());
        }
        // FAM format: FID IID PID MID Sex Phenotype
        // Sex: 1=Male, 2=Female, 0=Unknown
        let sex_code = match sex {
            Sex::Male => "1",
            Sex::Female => "2",
            Sex::Unknown => "0",
        };
        // Phenotype -9 = missing
        writeln!(self.fam, "{0}\t{0}\t0\t0\t{1}\t-9", sample_id, sex_code)?;
        self.samples_written = true;
        Ok(())
    }

    /// Write one row per ALT allele of `record`.
    pub fn write_variant(&mut self, record: &RecordBuf) -> io::Result<()> {
        let chrom = record.reference_sequence_name();
        let pos = record.variant_start().map_or(0, usize::from);
        let ids = record.ids().iter().collect::<Vec<_>>().join(";");
        // A site without an ALT, such as a homozygous reference call, has one known allele.
        let unknown = [String::from("0")];
        let alts: &[String] = match record.alternate_bases().as_ref() {
            [] => &unknown,
            alts => alts,
        };
        for (alt_index, alt) in (1..).zip(alts) {
            let id = match (ids.as_str(), alts.len()) {
                ("" | ".", 1) => ".".to_string(),
                ("" | ".", _) => format!("{chrom}:{pos}_ALT{alt_index}"),
                (ids, 1) => ids.to_string(),
                (ids, _) => format!("{ids}_ALT{alt_index}"),
            };
            let reference = record.reference_bases();
            writeln!(self.bim, "{chrom}\t{id}\t0\t{pos}\t{reference}\t{alt}")?;

            // Two bits per sample, four samples to a byte.
            let mut row = Vec::new();
            for (index, sample) in record.samples().values().enumerate() {
                let bits: u8 = match sample.get(key::GENOTYPE) {
                    Some(Some(Value::String(gt))) => match parse_gt_indices(gt) {
                        (Some(a), Some(b)) => {
                            let copies = usize::from(a == alt_index) + usize::from(b == alt_index);
                            [0b00, 0b10, 0b11][copies]
                        }
                        _ => MISSING,
                    },
                    _ => MISSING,
                };
                if index % 4 == 0 {
                    row.push(0);
                }
                row[index / 4] |= bits << (2 * (index % 4));
            }
            self.bed.write_all(&row)?;
        }
        Ok(())
    }

    /// Flush all three files, reporting a write that failed in a buffer.
    pub fn finish(mut self) -> io::Result<()> {
        self.bed.flush()?;
        self.bim.flush()?;
        self.fam.flush()
    }
}

/// The two allele indices of a GT string, `None` where missing. A haploid call counts twice.
pub fn parse_gt_indices(gt: &str) -> (Option<usize>, Option<usize>) {
    let mut alleles = gt.split(['/', '|']).map(|allele| allele.parse().ok());
    match (alleles.next(), alleles.next(), alleles.next()) {
        (Some(only), None, _) => (only, only),
        (Some(first), Some(second), None) => (first, second),
        _ => (None, None),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::vcf::variant::record_buf::{RecordBuf, Samples};

    #[test]
    fn test_multiallelic_split() -> io::Result<()> {
        let temp_dir = tempfile::tempdir()?;
        let prefix = temp_dir.path().join("test");
        {
            let mut writer = PlinkWriter::new(&prefix)?;

            // Create a record with 2 ALTs: REF=A, ALT=C,G
            // Sample 1: 1/2 (C/G) -> should be Het for site 1 (A/C) and Het for site 2 (A/G)
            // Sample 2: 0/1 (A/C) -> Het for site 1 (A/C), HomRef for site 2 (A/G)
            // Sample 3: 2/2 (G/G) -> HomRef for site 1 (A/C), HomAlt for site 2 (A/G)

            use noodles::vcf::variant::record_buf::AlternateBases;

            // Mock samples
            // noodles 0.x Samples::new takes (Keys, Vec<Vec<Option<Value>>>)
            use noodles::vcf::variant::record_buf::samples::Keys;
            let keys: Keys = vec![String::from("GT")].into_iter().collect();
            let samples = vec![
                vec![Some(Value::String("1/2".into()))],
                vec![Some(Value::String("0/1".into()))],
                vec![Some(Value::String("2/2".into()))],
            ];
            let samples = Samples::new(keys, samples);

            let record = RecordBuf::builder()
                .set_reference_sequence_name("1")
                .set_variant_start(noodles::core::Position::try_from(100).unwrap())
                .set_reference_bases("A")
                .set_alternate_bases(AlternateBases::from(vec!["C".into(), "G".into()]))
                .set_samples(samples)
                .build();

            writer.write_variant(&record)?;
        } // writer goes out of scope and flushes here

        let bim_content = std::fs::read_to_string(prefix.with_extension("bim"))?;
        let lines: Vec<&str> = bim_content.lines().collect();
        assert_eq!(lines.len(), 2);

        assert!(lines[0].contains("1:100_ALT1"));
        assert!(lines[0].ends_with("A\tC"));

        assert!(lines[1].contains("1:100_ALT2"));
        assert!(lines[1].ends_with("A\tG"));

        Ok(())
    }
}
