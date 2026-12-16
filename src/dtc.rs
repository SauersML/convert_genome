use std::{
    io::{self, BufRead},
    num::ParseIntError,
};

use thiserror::Error;

use crate::harmonize::complement_seq;

/// Optional per-sample array metrics carried alongside a genotype.
///
/// Populated from an Illumina GenomeStudio Final Report (`Log R Ratio`,
/// `B Allele Freq`, `GC Score`, `GT Score`); `None` for plain DTC text inputs
/// that carry no such signal. These flow through to per-sample VCF FORMAT
/// fields so the intensity/quality information the array produced is not lost.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ArrayMetrics {
    /// B Allele Frequency (0..=1), normalized allelic intensity ratio.
    pub baf: Option<f32>,
    /// Log R Ratio, the copy-number intensity signal.
    pub lrr: Option<f32>,
    /// Illumina GenCall confidence score (the `GC Score` column, 0..=1).
    pub gencall: Option<f32>,
    /// Illumina GenTrain cluster-quality score (the `GT Score` column).
    pub gentrain: Option<f32>,
}

impl ArrayMetrics {
    /// `None` when every metric is absent.
    pub(crate) fn or_none(self) -> Option<Self> {
        (self != Self::default()).then_some(self)
    }
}

/// A single genotype entry from a direct-to-consumer text export or a
/// GenomeStudio Final Report.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    pub id: Option<String>,
    pub chromosome: String,
    pub position: u64,
    pub genotype: String,
    /// Optional array metrics (GenomeStudio); `None` for DTC text inputs.
    pub metrics: Option<ArrayMetrics>,
}

impl Record {
    /// True when no allele was called, in any vendor's spelling (`--`, `00`, `0/0`, `NN`).
    pub fn is_missing(&self) -> bool {
        parse_genotype(&self.genotype)
            .iter()
            .all(|allele| *allele == Allele::Missing)
    }
}

/// Represents an allele from DTC genotype data.
/// DTC data can contain SNPs (A,C,G,T), deletions (D), insertions (I), or missing (-).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Allele {
    Base(String),
    Deletion,
    Insertion,
    Missing,
}

/// Parse a genotype string into Allele states.
///
/// Only `A`, `C`, `G` and `T` are bases. Everything that is neither a base nor an indel code is a
/// no-call, so a vendor's `N`, `.` or `NoCall` never turns into an allele.
pub fn parse_genotype(raw: &str) -> Vec<Allele> {
    let upper = raw.trim().to_ascii_uppercase();

    if upper.contains(['/', '|']) {
        return upper.split(['/', '|']).map(parse_allele).collect();
    }

    match upper.len() {
        // Two characters are a diploid call ("AG", "DI"), one is a haploid call.
        0..=2 => upper
            .chars()
            .map(|c| parse_allele(c.encode_utf8(&mut [0; 4])))
            .collect(),
        // Longer strings of bases are a single inserted or replaced sequence.
        _ if is_bases(&upper) => vec![Allele::Base(upper)],
        _ => vec![Allele::Missing, Allele::Missing],
    }
}

fn is_bases(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn parse_allele(token: &str) -> Allele {
    match token.trim() {
        "D" => Allele::Deletion,
        "I" => Allele::Insertion,
        bases if is_bases(bases) => Allele::Base(bases.to_string()),
        _ => Allele::Missing,
    }
}

/// Iterator over DTC records in a raw genotype text file.
pub struct Reader<R> {
    inner: R,
    line: u64,
    buf: String,
    has_warned_build: bool,
}

impl<R> Reader<R>
where
    R: BufRead,
{
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            line: 0,
            buf: String::new(),
            has_warned_build: false,
        }
    }
}

impl<R> Iterator for Reader<R>
where
    R: BufRead,
{
    type Item = Result<Record, ParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            self.buf.clear();
            let read = self.inner.read_line(&mut self.buf);
            if matches!(read, Ok(0)) {
                return None;
            }
            let line = self.buf.trim();
            let parsed = match read {
                Err(e) => Err(ParseErrorKind::Io(e)),
                Ok(_) => {
                    self.line += 1;
                    if line.starts_with('#') && !self.has_warned_build {
                        self.has_warned_build = warn_of_old_build(line);
                    }
                    // A CSV export quotes its header too.
                    let is_header = line.trim_matches('"').get(..4).is_some_and(|start| {
                        start.eq_ignore_ascii_case("rsid") || start.eq_ignore_ascii_case("loid")
                    });
                    if line.is_empty() || line.starts_with('#') || is_header {
                        continue;
                    }
                    parse_record(line)
                }
            };
            return Some(parsed.map_err(|kind| ParseError {
                line: self.line,
                raw: line.to_string(),
                kind,
            }));
        }
    }
}

/// An error from a line-by-line genotype reader.
///
/// Most are one malformed line, which is skipped and counted. A failing read is different: the rest
/// of the file (say, a truncated archive) is missing, and converting what came before it would pass
/// for a complete genome.
pub trait ReadError: std::error::Error + Send + Sync + 'static {
    fn is_read_failure(&self) -> bool;
}

/// Text that is not UTF-8 is a malformed line; every other I/O error means the input ended early.
pub(crate) fn is_truncating(error: &io::Error) -> bool {
    error.kind() != io::ErrorKind::InvalidData
}

impl ReadError for ParseError {
    fn is_read_failure(&self) -> bool {
        matches!(&self.kind, ParseErrorKind::Io(e) if is_truncating(e))
    }
}

/// Errors that can arise while parsing a DTC genotype record.
#[derive(Debug, Error)]
#[error("line {line}: {kind}")]
pub struct ParseError {
    pub line: u64,
    pub raw: String,
    #[source]
    pub kind: ParseErrorKind,
}

#[derive(Debug, Error)]
pub enum ParseErrorKind {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),
    #[error("expected 4, 5, or 6 fields, found {0}")]
    FieldCount(usize),
    #[error("invalid chromosome field")]
    InvalidChromosome,
    #[error("invalid position: {0}")]
    InvalidPosition(ParseIntError),
    #[error(
        "invalid variant ID {0:?}: must not contain whitespace or ';' (forbidden in the VCF ID field)"
    )]
    InvalidId(String),
}

/// Returns true if `id` is usable as a VCF ID field value.
///
/// Per the VCF spec (§1.6.1.3 "Fixed fields: ID"), the ID field must not
/// contain whitespace or semicolons. noodles enforces this at serialization
/// time and, when violated, fails deep in the external-sort spill writer with
/// a bare "invalid ID" error that does not name the offending line. We mirror
/// the check here so a malformed ID is rejected cleanly at parse time and the
/// offending record is skipped with a counted warning, consistent with the
/// other field-level parse errors. Shared with the GenomeStudio parser, which
/// validates SNP names the same way.
pub(crate) fn is_valid_vcf_id(id: &str) -> bool {
    id.chars().all(|c| !c.is_whitespace() && c != ';')
}

/// Warn when a comment names an older build than GRCh38. True when it did.
fn warn_of_old_build(comment: &str) -> bool {
    if comment.contains("Build 36") || comment.contains("NCBI36") {
        tracing::warn!(
            "Input file appears to be Build 36/NCBI36! Coordinate mismatches with GRCh38 are likely."
        );
    } else if comment.contains("Build 37") || comment.contains("GRCh37") {
        tracing::warn!(
            "Input file appears to be Build 37/GRCh37. Ensure you are using a compatible reference."
        );
    } else {
        return false;
    }
    true
}

fn parse_record(line: &str) -> Result<Record, ParseErrorKind> {
    // A comma in a line with tabs belongs to an ID that joins two names.
    let fields: Vec<&str> = if line.contains(',') && !line.contains('\t') {
        line.split(',')
            .map(|field| field.trim().trim_matches('"'))
            .collect()
    } else {
        line.split_whitespace()
            .map(|field| field.trim_matches('"'))
            .collect()
    };
    let (id, chromosome, position, genotype) = match fields[..] {
        // 23andMe, MyHeritage
        [id, chromosome, position, genotype] => (id, chromosome, position, genotype.to_string()),
        // AncestryDNA
        [id, chromosome, position, a, b] => (id, chromosome, position, format!("{a}/{b}")),
        // deCODEme, whose second field names the variation
        [id, _, chromosome, position, strand, genotype] => {
            let genotype = match strand {
                "-" => complement_seq(genotype),
                _ => genotype.to_string(),
            };
            (id, chromosome, position, genotype)
        }
        _ => return Err(ParseErrorKind::FieldCount(fields.len())),
    };
    if chromosome.is_empty() {
        return Err(ParseErrorKind::InvalidChromosome);
    }
    let position = position
        .parse::<u64>()
        .map_err(ParseErrorKind::InvalidPosition)?;
    let id = match id {
        "" | "0" | "." => None,
        id if is_valid_vcf_id(id) => Some(id.to_string()),
        id => return Err(ParseErrorKind::InvalidId(id.to_string())),
    };
    Ok(Record {
        id,
        chromosome: chromosome.to_string(),
        position,
        genotype,
        metrics: None,
    })
}

/// Lossless on-disk form for the external sorter: a tab-separated line of every field, unlike
/// the input formats, which [`parse_record`] tells apart by their number of fields.
impl Record {
    pub fn to_spill_line(&self) -> String {
        fn num(v: Option<f32>) -> String {
            v.map(|x| x.to_string()).unwrap_or_default()
        }
        let m = self.metrics.unwrap_or_default();
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.id.as_deref().unwrap_or("."),
            self.chromosome,
            self.position,
            self.genotype,
            num(m.baf),
            num(m.lrr),
            num(m.gencall),
            num(m.gentrain),
        )
    }

    /// `None` when the line is not one that `to_spill_line` writes: the spill file is corrupt.
    pub fn from_spill_line(line: &str) -> Option<Record> {
        let fields: Vec<&str> = line.split('\t').collect();
        let [
            id,
            chromosome,
            position,
            genotype,
            baf,
            lrr,
            gencall,
            gentrain,
        ] = fields[..]
        else {
            return None;
        };
        let metric = |text: &str| text.parse().ok().filter(|value: &f32| value.is_finite());
        Some(Record {
            id: (!matches!(id, "." | "")).then(|| id.to_string()),
            chromosome: chromosome.to_string(),
            position: position.parse().ok()?,
            genotype: genotype.to_string(),
            metrics: ArrayMetrics {
                baf: metric(baf),
                lrr: metric(lrr),
                gencall: metric(gencall),
                gentrain: metric(gentrain),
            }
            .or_none(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_basic_record() {
        let record = parse_record("rs1\t1\t42\tAG").expect("parse");
        assert_eq!(record.id.as_deref(), Some("rs1"));
        assert_eq!(record.chromosome, "1");
        assert_eq!(record.position, 42);
        assert_eq!(record.genotype, "AG");
        assert_eq!(record.metrics, None);
    }

    #[test]
    fn no_calls_are_missing_in_every_spelling() {
        let missing = vec![Allele::Missing, Allele::Missing];
        for raw in [
            "--", "00", "??", "NN", "nn", "..", "0/0", "-/-", "./.", "N/N", "NA/NA", "NoCall",
        ] {
            assert_eq!(parse_genotype(raw), missing, "{raw}");
            let record = Record {
                id: None,
                chromosome: "Y".into(),
                position: 1,
                genotype: raw.into(),
                metrics: None,
            };
            assert!(record.is_missing(), "{raw}");
        }
        assert_eq!(
            parse_genotype("AN"),
            [Allele::Base("A".into()), Allele::Missing]
        );
    }

    #[test]
    fn genotypes_are_uppercased_with_any_separator() {
        let het = vec![Allele::Base("A".into()), Allele::Base("G".into())];
        for raw in ["AG", "ag", "A/G", "a/g", "A|G"] {
            assert_eq!(parse_genotype(raw), het, "{raw}");
        }
        assert_eq!(parse_genotype("a"), [Allele::Base("A".into())]);
        assert_eq!(parse_genotype("act"), [Allele::Base("ACT".into())]);
    }

    #[test]
    fn spill_line_round_trips_without_metrics() {
        let rec = Record {
            id: Some("rs1".into()),
            chromosome: "X".into(),
            position: 12345,
            genotype: "AG".into(),
            metrics: None,
        };
        let back = Record::from_spill_line(&rec.to_spill_line()).expect("round-trip");
        assert_eq!(back, rec);
        // A missing id round-trips to None, too.
        let anon = Record {
            id: None,
            chromosome: "1".into(),
            position: 1,
            genotype: "--".into(),
            metrics: None,
        };
        assert_eq!(Record::from_spill_line(&anon.to_spill_line()), Some(anon));
    }

    #[test]
    fn spill_line_round_trips_metrics() {
        let rec = Record {
            id: Some("rs9".into()),
            chromosome: "12".into(),
            position: 88675,
            genotype: "CT".into(),
            metrics: Some(ArrayMetrics {
                baf: Some(0.4653),
                lrr: Some(-0.0240),
                gencall: Some(0.8985),
                gentrain: Some(0.8622),
            }),
        };
        let back = Record::from_spill_line(&rec.to_spill_line()).expect("round-trip");
        assert_eq!(back, rec);
    }

    #[test]
    fn spill_line_round_trips_partial_metrics() {
        let rec = Record {
            id: Some("rs9".into()),
            chromosome: "12".into(),
            position: 88675,
            genotype: "CT".into(),
            metrics: Some(ArrayMetrics {
                baf: Some(0.5),
                lrr: None,
                gencall: None,
                gentrain: None,
            }),
        };
        let back = Record::from_spill_line(&rec.to_spill_line()).expect("round-trip");
        assert_eq!(back, rec);
    }

    #[test]
    fn reader_skips_comments_and_detects_build() {
        let data = b"#comment\n# Build 37\nrs1\t1\t10\tAA\n";
        let mut reader = Reader::new(&data[..]);
        let record = reader.next().unwrap().unwrap();
        assert_eq!(record.position, 10);
        assert!(reader.has_warned_build);
        assert!(reader.next().is_none());
    }

    #[test]
    fn parses_csv_quoted() {
        // MyHeritage style
        let line = "\"rs123\",\"1\",\"100\",\"AA\"";
        let record = parse_record(line).unwrap();
        assert_eq!(record.id.as_deref(), Some("rs123"));
        assert_eq!(record.chromosome, "1");
        assert_eq!(record.position, 100);
        assert_eq!(record.genotype, "AA");
    }

    #[test]
    fn a_comma_in_the_id_of_a_tab_separated_line_does_not_split_it() {
        let record = parse_record("rs10,SNP1-752566\t1\t752566\tA\tG").unwrap();
        assert_eq!(record.id.as_deref(), Some("rs10,SNP1-752566"));
        assert_eq!((record.chromosome.as_str(), record.position), ("1", 752566));
        assert_eq!(record.genotype, "A/G");
    }

    #[test]
    fn parses_ancestry_5col() {
        // AncestryDNA style: ID, Chr, Pos, A1, A2
        let line = "rs123\t1\t100\tA\tG";
        let record = parse_record(line).unwrap();
        assert_eq!(record.genotype, "A/G");
    }

    #[test]
    fn rejects_id_with_semicolon() {
        // An ID carrying a ';' is forbidden in the VCF ID field. Previously
        // this survived parsing and crashed the whole conversion deep in the
        // external-sort spill writer with a bare "invalid ID". It must now be
        // rejected cleanly at parse time so the record is skipped with a
        // counted warning (like the other field-level parse errors).
        let err = parse_record("rs1;weird\t1\t100\tAA").unwrap_err();
        match &err {
            ParseErrorKind::InvalidId(id) => assert_eq!(id, "rs1;weird"),
            other => panic!("expected InvalidId, got {other:?}"),
        }
    }

    #[test]
    fn rejects_id_with_embedded_whitespace() {
        // Tab/newline-split fields can't carry spaces, but other Unicode
        // whitespace (e.g. a no-break space) can sneak through a CSV field and
        // is equally rejected by the VCF ID grammar.
        let err = parse_record("rs1\u{00a0}x,1,100,AA").unwrap_err();
        assert!(matches!(err, ParseErrorKind::InvalidId(_)));
    }

    #[test]
    fn accepts_normal_rsid() {
        // Regression guard: ordinary IDs (and the missing-ID sentinels) must
        // still parse fine after adding ID validation.
        assert_eq!(
            parse_record("rs123\t1\t100\tAA").unwrap().id.as_deref(),
            Some("rs123")
        );
        assert_eq!(parse_record(".\t1\t100\tAA").unwrap().id, None);
        // Colons and other punctuation that the VCF ID grammar allows are kept
        // (synthetic IDs use ':' as a separator).
        assert_eq!(
            parse_record("1:100:A:G\t1\t100\tAA").unwrap().id.as_deref(),
            Some("1:100:A:G")
        );
    }

    #[test]
    fn parses_decodeme_6col_flipped() {
        // deCODEme style: ID, Var, Chr, Pos, Strand, Geno
        // Strand - means flip A->T
        let line = "rs123\tvar\t1\t100\t-\tA";
        let record = parse_record(line).unwrap();
        assert_eq!(record.genotype, "T"); // Flipped from A
    }
}
