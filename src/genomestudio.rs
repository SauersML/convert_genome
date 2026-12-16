//! Reader for Illumina GenomeStudio Genotyping ("GSGT") Final Report exports.
//!
//! A Final Report is the standard genotype+intensity export from an Illumina
//! Infinium array (GSA, OmniExpress, etc.). Its layout is:
//!
//! ```text
//! [Header]
//! GSGT Version,2.0.5
//! Processing Date,5/19/2025 12:53 PM
//! Content,,SomeManifest.bpm
//! Num SNPs,730528
//! Num Samples,1
//! [Data]
//! Sample ID,SNP Name,Chr,Position,...,Allele1 - Plus,Allele2 - Plus,...
//! GRC123,rs123,1,102914837,...,G,G,...
//! ...
//! ```
//!
//! Unlike the simple DTC text formats (23andMe etc.), the column set is
//! *configurable* in GenomeStudio, so we map columns by name rather than
//! by position.
//!
//! ## Strand
//!
//! GenomeStudio can emit alleles in four conventions: `Plus`, `Top`,
//! `Forward`, and `AB`. Only `Plus` is consistently on the genome's `+`
//! strand for every marker — `Top`/`Forward`/`AB` flip per-SNP. Because the
//! conversion pipeline models strand *file-wide*, we deliberately require the
//! `Plus` alleles: they are authoritative forward-strand calls, so no strand
//! inference is needed and no per-SNP corruption can occur. A report exported
//! without Plus alleles is rejected with a clear error rather than guessed.

use std::io::{self, BufRead};

use thiserror::Error;

use crate::dtc::{ArrayMetrics, Record as DtcRecord};

/// Errors that can arise while reading a GenomeStudio Final Report.
#[derive(Debug, Error)]
pub enum GsError {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),
    #[error("not a GenomeStudio Final Report: no [Data] section found")]
    MissingDataSection,
    #[error("GenomeStudio report has no column header row after [Data]")]
    MissingColumnHeader,
    #[error("GenomeStudio report is missing required column(s): {0}")]
    MissingColumns(String),
    #[error(
        "GenomeStudio report has no 'Allele1/2 - Plus' columns. Re-export the Final \
         Report with Plus-strand alleles enabled; Top/Forward/AB cannot be converted \
         accurately without the array manifest."
    )]
    NoPlusAlleles,
    #[error("line {line}: invalid position '{value}'")]
    InvalidPosition { line: u64, value: String },
    #[error(
        "line {line}: invalid variant ID {value:?}: must not contain whitespace or ';' \
         (forbidden in the VCF ID field)"
    )]
    InvalidId { line: u64, value: String },
    #[error("line {line}: wrong field count (expected {expected}, found {found})")]
    FieldCount {
        line: u64,
        expected: usize,
        found: usize,
    },
}

impl crate::dtc::ReadError for GsError {
    fn is_read_failure(&self) -> bool {
        matches!(self, Self::Io(e) if crate::dtc::is_truncating(e))
    }
}

/// Resolved column indices for the fields we consume.
#[derive(Debug, Clone, Copy)]
struct ColumnMap {
    sample_id: Option<usize>,
    snp_name: usize,
    chr: usize,
    position: usize,
    allele1_plus: usize,
    allele2_plus: usize,
    /// Optional per-sample metric columns, carried into VCF FORMAT fields.
    baf: Option<usize>,
    lrr: Option<usize>,
    gencall: Option<usize>,
    gentrain: Option<usize>,
    /// Number of columns in the header; used to validate row width.
    width: usize,
}

/// Normalize a column name for matching: trim, strip surrounding quotes, and
/// lowercase. We keep internal spacing so `"allele1 - plus"` matches.
fn norm(name: &str) -> String {
    name.trim().trim_matches('"').trim().to_ascii_lowercase()
}

impl ColumnMap {
    fn from_header(header_fields: &[&str]) -> Result<Self, GsError> {
        let normalized: Vec<String> = header_fields.iter().map(|f| norm(f)).collect();

        let find = |candidates: &[&str]| -> Option<usize> {
            candidates
                .iter()
                .find_map(|c| normalized.iter().position(|n| n == c))
        };
        // Looser match: any column whose normalized name ends with `suffix`.
        let find_suffix =
            |suffix: &str| -> Option<usize> { normalized.iter().position(|n| n.ends_with(suffix)) };

        // SNP name: prefer the canonical names, then anything ending in "snp name"
        // (e.g. the "GxG SNP Name" variant seen on some GSA exports).
        let snp_name = find(&["snp name", "gxg snp name", "name"])
            .or_else(|| find_suffix("snp name"))
            .ok_or_else(|| GsError::MissingColumns("SNP Name".into()))?;

        let chr =
            find(&["chr", "chromosome"]).ok_or_else(|| GsError::MissingColumns("Chr".into()))?;

        let position = find(&["position", "pos", "mapinfo"])
            .ok_or_else(|| GsError::MissingColumns("Position".into()))?;

        let allele1_plus = find(&["allele1 - plus"]);
        let allele2_plus = find(&["allele2 - plus"]);
        let (allele1_plus, allele2_plus) = match (allele1_plus, allele2_plus) {
            (Some(a), Some(b)) => (a, b),
            _ => return Err(GsError::NoPlusAlleles),
        };

        Ok(ColumnMap {
            sample_id: find(&["sample id", "sample_id", "sample"]),
            snp_name,
            chr,
            position,
            allele1_plus,
            allele2_plus,
            baf: find(&["b allele freq", "baf", "b allele frequency"]),
            lrr: find(&["log r ratio", "lrr"]),
            gencall: find(&["gc score", "gencall score", "gencall"]),
            gentrain: find(&["gt score", "gentrain score", "gentrain"]),
            width: header_fields.len(),
        })
    }
}

/// Streaming reader over the `[Data]` rows of a GenomeStudio Final Report.
///
/// Yields [`DtcRecord`]s so the existing conversion pipeline can consume the
/// report with no special-casing. The genotype is built from the two
/// `Plus`-strand alleles.
pub struct Reader<R> {
    inner: R,
    columns: ColumnMap,
    line: u64,
    buf: String,
    /// The first `Sample ID` we observed; rows from other samples are skipped.
    locked_sample: Option<String>,
    num_samples: Option<u64>,
}

impl<R> Reader<R>
where
    R: BufRead,
{
    /// Build a reader, consuming the `[Header]` block and column-header row.
    ///
    /// Returns an error if the stream is not a Final Report or lacks the
    /// required columns (including `Plus`-strand alleles).
    pub fn new(mut inner: R) -> Result<Self, GsError> {
        let mut num_samples = None;
        let mut in_data = false;
        let mut line: u64 = 0;
        let mut buf = String::new();
        let columns = loop {
            buf.clear();
            if inner.read_line(&mut buf)? == 0 {
                return Err(if in_data {
                    GsError::MissingColumnHeader
                } else {
                    GsError::MissingDataSection
                });
            }
            line += 1;
            let text = buf.trim();
            if in_data && !text.is_empty() {
                break ColumnMap::from_header(&text.split(',').collect::<Vec<_>>())?;
            }
            let text = strip_bom(text);
            in_data |= text.eq_ignore_ascii_case("[data]");
            if let Some((key, value)) = text.split_once(',')
                && key.trim().eq_ignore_ascii_case("num samples")
            {
                num_samples = value.trim().trim_start_matches(',').trim().parse().ok();
            }
        };

        Ok(Self {
            inner,
            columns,
            line,
            buf,
            locked_sample: None,
            num_samples,
        })
    }

    /// `Num Samples` in the `[Header]` block.
    pub fn num_samples(&self) -> Option<u64> {
        self.num_samples
    }

    fn parse_data_line(&mut self, raw: &str) -> Result<Option<DtcRecord>, GsError> {
        let line = self.line;
        let columns = self.columns;
        let fields: Vec<&str> = raw.split(',').map(str::trim).collect();
        // The report is unquoted CSV, so a row of another width was cut short or has a comma in
        // a field, and its columns cannot be told apart. One trailing comma does no harm.
        let is_whole = fields.len() == columns.width
            || (fields.len() == columns.width + 1 && fields[columns.width].is_empty());
        if !is_whole {
            return Err(GsError::FieldCount {
                line,
                expected: columns.width,
                found: fields.len(),
            });
        }

        // The output has one sample: the first one in the report.
        if let Some(sample) = columns.sample_id.map(|column| fields[column])
            && self.locked_sample.get_or_insert_with(|| sample.to_string()) != sample
        {
            return Ok(None);
        }

        let chromosome = fields[columns.chr];
        if chromosome.is_empty() {
            // An intensity-only probe.
            return Ok(None);
        }
        let value = fields[columns.position];
        let position = value.parse::<u64>().map_err(|_| GsError::InvalidPosition {
            line,
            value: value.to_string(),
        })?;
        if position == 0 {
            // An unmapped probe.
            return Ok(None);
        }
        let id = match fields[columns.snp_name] {
            "" | "." => None,
            name if crate::dtc::is_valid_vcf_id(name) => Some(name.to_string()),
            name => {
                return Err(GsError::InvalidId {
                    line,
                    value: name.to_string(),
                });
            }
        };
        // `NaN`, which marks an intensity-only locus, is a missing value.
        let metric = |column: Option<usize>| {
            let value: f32 = fields[column?].parse().ok()?;
            value.is_finite().then_some(value)
        };
        Ok(Some(DtcRecord {
            id,
            chromosome: chromosome.to_string(),
            position,
            genotype: join_alleles(fields[columns.allele1_plus], fields[columns.allele2_plus]),
            metrics: ArrayMetrics {
                baf: metric(columns.baf),
                lrr: metric(columns.lrr),
                gencall: metric(columns.gencall),
                gentrain: metric(columns.gentrain),
            }
            .or_none(),
        }))
    }
}

impl<R> Iterator for Reader<R>
where
    R: BufRead,
{
    type Item = Result<DtcRecord, GsError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            // Taken out, so that a line of it can be read while `self` changes.
            let mut buf = std::mem::take(&mut self.buf);
            buf.clear();
            match self.inner.read_line(&mut buf) {
                Ok(0) => return None,
                Ok(_) => self.line += 1,
                Err(e) => return Some(Err(GsError::Io(e))),
            }
            let line = buf.trim();
            let is_marker = line.starts_with('[') && line.ends_with(']');
            let record = if line.is_empty() || is_marker {
                Ok(None)
            } else {
                self.parse_data_line(line)
            };
            self.buf = buf;
            if let Some(record) = record.transpose() {
                return Some(record);
            }
        }
    }
}

/// Join the two Plus-strand alleles into a genotype string the DTC allele
/// parser understands. Single-character alleles concatenate (`"AG"`, `"--"`);
/// multi-character alleles (insertion sequences) are `/`-separated.
fn join_alleles(a1: &str, a2: &str) -> String {
    let a1 = if a1.is_empty() { "-" } else { a1 };
    let a2 = if a2.is_empty() { "-" } else { a2 };
    if a1.chars().count() <= 1 && a2.chars().count() <= 1 {
        format!("{a1}{a2}")
    } else {
        format!("{a1}/{a2}")
    }
}

fn strip_bom(s: &str) -> &str {
    s.strip_prefix('\u{feff}').unwrap_or(s)
}

/// Heuristic detector: does this leading chunk look like a GenomeStudio Final
/// Report? True when the first non-empty, non-BOM content is the `[Header]`
/// (or `[Data]`) section marker, or mentions `GSGT Version`.
pub fn looks_like_genome_studio(buf: &[u8]) -> bool {
    let text = std::str::from_utf8(buf).unwrap_or_else(|_| {
        let ascii = buf.iter().take_while(|byte| byte.is_ascii()).count();
        std::str::from_utf8(&buf[..ascii]).unwrap_or_default()
    });
    text.lines()
        .take(8)
        .map(|line| strip_bom(line.trim()).to_ascii_lowercase())
        .find(|line| !line.is_empty())
        .is_some_and(|line| {
            line == "[header]" || line == "[data]" || line.starts_with("gsgt version")
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "\
[Header]
GSGT Version,2.0.5
Processing Date,5/19/2025 12:53 PM
Content,,GxGComprehensiveGSAv2-2_20031858_A2.bpm
Num SNPs,4
Num Samples,1
[Data]
Sample ID,SNP Name,Chr,Position,Log R Ratio,B Allele Freq,Allele1 - Plus,Allele2 - Plus,Allele1 - Top,Allele2 - Top
S1,rs100,1,102914837,-0.02,1.00,G,G,G,G
S1,rs200,1,106194696,-0.24,0.07,A,T,A,A
S1,rs300,2,500,0.00,0.50,-,-,A,G
S1,rs400,2,0,0.00,0.50,C,C,C,C
";

    fn reader(s: &str) -> Reader<&[u8]> {
        Reader::new(s.as_bytes()).expect("construct reader")
    }

    #[test]
    fn reads_the_number_of_samples() {
        assert_eq!(reader(SAMPLE).num_samples(), Some(1));
        let padded = SAMPLE.replace("Num Samples,1", "Num Samples,,2");
        assert_eq!(reader(&padded).num_samples(), Some(2));
    }

    #[test]
    fn extracts_plus_alleles_and_skips_unmapped() {
        let recs: Vec<_> = reader(SAMPLE).map(|r| r.unwrap()).collect();
        // rs400 has Position 0 (unmapped) → skipped.
        assert_eq!(recs.len(), 3);

        assert_eq!(recs[0].id.as_deref(), Some("rs100"));
        assert_eq!(recs[0].chromosome, "1");
        assert_eq!(recs[0].position, 102914837);
        assert_eq!(recs[0].genotype, "GG");

        // Heterozygous, taken from Plus (A/T), not Top (A/A).
        assert_eq!(recs[1].genotype, "AT");

        // No-call "-"/"-" → "--", which DtcRecord::is_missing recognizes.
        assert_eq!(recs[2].genotype, "--");
        assert!(recs[2].is_missing());
    }

    #[test]
    fn parses_array_metrics() {
        // recs[0] = rs100 with Log R Ratio -0.02, B Allele Freq 1.00; the
        // SAMPLE report has no GC/GT Score columns, so those stay None.
        let recs: Vec<_> = reader(SAMPLE).map(|r| r.unwrap()).collect();
        let m = recs[0].metrics.expect("metrics present");
        assert_eq!(m.lrr, Some(-0.02));
        assert_eq!(m.baf, Some(1.00));
        assert_eq!(m.gencall, None);
        assert_eq!(m.gentrain, None);

        // A report carrying all four metric columns populates all four.
        let full = "\
[Data]
SNP Name,Chr,Position,Log R Ratio,B Allele Freq,GC Score,GT Score,Allele1 - Plus,Allele2 - Plus
rs1,1,100,-0.12,0.48,0.97,0.81,A,G
";
        let r = Reader::new(full.as_bytes())
            .unwrap()
            .next()
            .unwrap()
            .unwrap();
        let m = r.metrics.expect("metrics present");
        assert_eq!(m.lrr, Some(-0.12));
        assert_eq!(m.baf, Some(0.48));
        assert_eq!(m.gencall, Some(0.97));
        assert_eq!(m.gentrain, Some(0.81));
    }

    #[test]
    fn rejects_snp_name_with_forbidden_chars() {
        // A SNP name carrying a ';' (or whitespace) is forbidden in the VCF ID
        // field. It must be rejected at parse time as GsError::InvalidId so the
        // row is skipped with a counted warning, instead of surviving into the
        // RecordBuf and crashing the whole conversion deep in the serializer.
        let report = "\
[Data]
SNP Name,Chr,Position,Allele1 - Plus,Allele2 - Plus
rs1;weird,1,100,A,G
rs2,1,200,C,T
";
        let results: Vec<_> = Reader::new(report.as_bytes()).unwrap().collect();
        assert_eq!(results.len(), 2);
        match &results[0] {
            Err(GsError::InvalidId { value, .. }) => assert_eq!(value, "rs1;weird"),
            other => panic!("expected InvalidId, got {other:?}"),
        }
        // The well-formed row still parses fine.
        assert_eq!(results[1].as_ref().unwrap().id.as_deref(), Some("rs2"));
    }

    #[test]
    fn requires_plus_alleles() {
        let no_plus = "\
[Header]
GSGT Version,2.0.5
[Data]
SNP Name,Chr,Position,Allele1 - Top,Allele2 - Top
rs1,1,100,A,G
";
        let err = Reader::new(no_plus.as_bytes()).err();
        assert!(
            matches!(err, Some(GsError::NoPlusAlleles)),
            "expected NoPlusAlleles, got {err:?}"
        );
    }

    #[test]
    fn locks_onto_first_sample() {
        let multi = "\
[Header]
Num Samples,2
[Data]
Sample ID,SNP Name,Chr,Position,Allele1 - Plus,Allele2 - Plus
S1,rs1,1,100,A,A
S2,rs1,1,100,C,C
S1,rs2,1,200,G,T
S2,rs2,1,200,T,T
";
        let recs: Vec<_> = reader(multi).map(|r| r.unwrap()).collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].genotype, "AA");
        assert_eq!(recs[1].genotype, "GT");
    }

    #[test]
    fn column_order_is_by_name_not_position() {
        // Columns deliberately reordered; GxG SNP Name variant; extra columns.
        let reordered = "\
[Data]
Chr,Position,Allele2 - Plus,GxG SNP Name,GC Score,Allele1 - Plus,Sample ID
1,100,T,rsX,0.99,A,S1
";
        let recs: Vec<_> = Reader::new(reordered.as_bytes())
            .unwrap()
            .map(|x| x.unwrap())
            .collect();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].id.as_deref(), Some("rsX"));
        assert_eq!(recs[0].chromosome, "1");
        assert_eq!(recs[0].position, 100);
        // Allele1 - Plus = A, Allele2 - Plus = T → "AT".
        assert_eq!(recs[0].genotype, "AT");
    }

    #[test]
    fn detector_recognizes_reports() {
        assert!(looks_like_genome_studio(b"[Header]\nGSGT Version,2.0.5\n"));
        assert!(looks_like_genome_studio(b"\n\n[Data]\nSNP Name,Chr\n"));
        assert!(looks_like_genome_studio(
            b"GSGT Version,2.0.5\nProcessing Date,x\n"
        ));
        // 23andMe / DTC files must NOT be detected as GenomeStudio.
        assert!(!looks_like_genome_studio(b"# rsid\trs1\t1\t100\tAA\n"));
        assert!(!looks_like_genome_studio(b"rsid\tchromosome\tposition\n"));
    }
}
