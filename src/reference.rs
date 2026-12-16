use std::{
    borrow::Cow,
    collections::HashMap,
    fs::{self, File},
    io,
    path::{Path, PathBuf},
    str::Utf8Error,
    sync::Arc,
};

use flate2::read::MultiGzDecoder;
use noodles::fasta::{self, fai};
use tempfile::NamedTempFile;
use thiserror::Error;

/// Length of the revised Cambridge sequence, the mitochondrion of GRCh37, GRCh38 and consumer arrays.
pub(crate) const RCRS_LENGTH: u64 = 16_569;

/// Length of the older mitochondrial sequence that UCSC hg19 calls `chrM`. Its positions are
/// shifted against the revised Cambridge sequence.
pub(crate) const UCSC_HG19_CHRM_LENGTH: u64 = 16_571;

#[derive(Debug, Clone)]
pub struct ReferenceContig {
    pub name: String,
    pub length: u64,
}

#[derive(Clone)]
pub struct ReferenceGenome {
    path: PathBuf,
    /// The sequences, uncompressed.
    file: Arc<File>,
    /// Where they are in `file`, in the order of `contigs`.
    index: fai::Index,
    contigs: Vec<ReferenceContig>,
    alias_to_index: HashMap<String, usize>,
}

#[derive(Debug, Error)]
pub enum ReferenceError {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),
    #[error("invalid UTF-8 contig name: {0}")]
    InvalidContigName(#[from] Utf8Error),
    #[error("unknown contig: {query}")]
    UnknownContig { query: String },
    #[error("position {position} is outside contig {contig} length {length}")]
    PositionOutOfBounds {
        contig: String,
        position: u64,
        length: u64,
    },
}

impl ReferenceGenome {
    pub fn open<P: AsRef<Path>>(
        path: P,
        fai_path: Option<PathBuf>,
    ) -> Result<Self, ReferenceError> {
        let path = path.as_ref();
        let canonical = fs::canonicalize(path)?;

        let unpacked = unpack(&canonical)?;
        let plain = unpacked.as_ref().map_or(&*canonical, |file| file.path());

        let index_path = fai_path.unwrap_or_else(|| default_index_path(&canonical));
        let rebuild_index = should_rebuild_index(&canonical, &index_path)?;
        let index = if rebuild_index {
            build_and_write_index(plain, &index_path)?
        } else {
            match fai::fs::read(&index_path) {
                Ok(index) => index,
                Err(err) => {
                    tracing::warn!(
                        fasta = %canonical.display(),
                        fai = %index_path.display(),
                        error = %err,
                        "failed to read FASTA index; rebuilding"
                    );
                    build_and_write_index(plain, &index_path)?
                }
            }
        };

        let file = match unpacked {
            Some(unpacked) => unpacked.into_file(),
            None => File::open(&canonical)?,
        };

        let contigs = index
            .as_ref()
            .iter()
            .map(|record| -> Result<ReferenceContig, ReferenceError> {
                let name = std::str::from_utf8(record.name().as_ref())?.to_string();
                Ok(ReferenceContig {
                    name,
                    length: record.length(),
                })
            })
            .collect::<Result<Vec<_>, _>>()?;

        let alias_to_index = build_alias_map(&contigs);

        Ok(Self {
            path: canonical,
            file: Arc::new(file),
            index,
            contigs,
            alias_to_index,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn contigs(&self) -> &[ReferenceContig] {
        &self.contigs
    }

    pub fn resolve_contig_name(&self, query: &str) -> Option<&str> {
        self.contig(query).map(|contig| contig.name.as_str())
    }

    pub fn contig(&self, query: &str) -> Option<&ReferenceContig> {
        let key = canonical_key(query);
        self.alias_to_index
            .get(key.as_ref())
            .map(|&idx| &self.contigs[idx])
    }

    pub fn contig_index_map(&self) -> HashMap<String, usize> {
        self.alias_to_index.clone()
    }

    /// The base at a 1-based position, in upper case.
    pub fn base(&self, query: &str, position: u64) -> Result<char, ReferenceError> {
        let start = position.wrapping_sub(1);
        self.bases(query, start, 1)
            .map(|bases| char::from(bases[0]))
    }

    /// `len` bases in upper case from the 0-based `start`.
    pub(crate) fn bases(
        &self,
        query: &str,
        start: u64,
        len: u64,
    ) -> Result<Vec<u8>, ReferenceError> {
        let &contig = self
            .alias_to_index
            .get(canonical_key(query).as_ref())
            .ok_or_else(|| ReferenceError::UnknownContig {
                query: query.to_string(),
            })?;
        let record = &self.index.as_ref()[contig];
        let end = start.wrapping_add(len);
        if start >= record.length() || end > record.length() {
            return Err(ReferenceError::PositionOutOfBounds {
                contig: self.contigs[contig].name.clone(),
                position: end,
                length: record.length(),
            });
        }

        let offset = |base: u64| {
            let (line, column) = (base / record.line_bases(), base % record.line_bases());
            record.offset() + line * record.line_width() + column
        };
        let first = offset(start);
        let mut bases = vec![0; (offset(end - 1) + 1 - first) as usize];
        read_exact_at(&self.file, &mut bases, first)?;
        bases.retain(|base| !base.is_ascii_whitespace());
        if bases.len() as u64 != len {
            let error = "the FASTA index does not belong to this FASTA";
            return Err(io::Error::new(io::ErrorKind::InvalidData, error).into());
        }
        bases.make_ascii_uppercase();
        Ok(bases)
    }
}

/// Fill `buf` from `offset`, without moving a file position that other threads share.
#[cfg(unix)]
fn read_exact_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    std::os::unix::fs::FileExt::read_exact_at(file, buf, offset)
}

#[cfg(windows)]
fn read_exact_at(file: &File, mut buf: &mut [u8], mut offset: u64) -> io::Result<()> {
    while !buf.is_empty() {
        let read = std::os::windows::fs::FileExt::seek_read(file, buf, offset)?;
        if read == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        buf = &mut buf[read..];
        offset += read as u64;
    }
    Ok(())
}

/// A compressed FASTA as a plain temporary file. Looking a base up in the compressed one would
/// decompress a whole block each time, and needs a second index.
fn unpack(path: &Path) -> io::Result<Option<NamedTempFile>> {
    if !path
        .extension()
        .is_some_and(|ext| ext == "gz" || ext == "bgz")
    {
        return Ok(None);
    }
    tracing::info!(fasta = %path.display(), "decompressing the reference");
    let mut plain = NamedTempFile::new()?;
    io::copy(&mut MultiGzDecoder::new(File::open(path)?), &mut plain)?;
    Ok(Some(plain))
}

fn default_index_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_os_string();
    s.push(".fai");
    PathBuf::from(s)
}

fn should_rebuild_index(fasta_path: &Path, index_path: &Path) -> Result<bool, io::Error> {
    if !index_path.exists() {
        return Ok(true);
    }

    let fasta_meta = fs::metadata(fasta_path)?;
    let index_meta = fs::metadata(index_path)?;

    // Rebuild when FASTA is newer than the existing index.
    // This prevents stale line-width/offset values when the FASTA was rewritten
    // (e.g., sequence wrapping changed from one line to multiple lines).
    match (fasta_meta.modified(), index_meta.modified()) {
        (Ok(fasta_mtime), Ok(index_mtime)) => Ok(fasta_mtime > index_mtime),
        _ => Ok(false),
    }
}

fn build_and_write_index(path: &Path, index_path: &Path) -> Result<fai::Index, ReferenceError> {
    let index = fasta::fs::index(path)?;
    fai::fs::write(index_path, &index)?;
    Ok(index)
}

/// Contig name without a `chr` prefix, uppercased, with vendor aliases resolved (`23` is `X`).
pub(crate) fn canonical_key(raw: &str) -> Cow<'_, str> {
    let trimmed = raw.trim();
    let stripped = match trimmed.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &trimmed[3..],
        _ => trimmed,
    };

    // Optimization: avoid allocation for common uppercase inputs
    if stripped
        .bytes()
        .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
    {
        return Cow::Borrowed(contig_alias(stripped).unwrap_or(stripped));
    }

    let upper = stripped.to_ascii_uppercase();
    match contig_alias(&upper) {
        Some(name) => Cow::Borrowed(name),
        None => Cow::Owned(upper),
    }
}

/// PLINK and AncestryDNA number the sex chromosomes and mitochondrion 23 to 26. Their 25, which
/// Illumina manifests call `XY`, is the pseudoautosomal region, given in X coordinates.
fn contig_alias(name: &str) -> Option<&'static str> {
    match name {
        "23" | "25" | "XY" => Some("X"),
        "24" => Some("Y"),
        "26" | "M" => Some("MT"),
        _ => None,
    }
}

fn build_alias_map(contigs: &[ReferenceContig]) -> HashMap<String, usize> {
    let mut map = HashMap::new();
    for (idx, contig) in contigs.iter().enumerate() {
        let upper = contig.name.to_ascii_uppercase();
        if matches!(upper.as_str(), "CHRM" | "MT") {
            map.entry("M".to_string()).or_insert(idx);
        }
        map.entry(canonical_key(&contig.name).into_owned())
            .or_insert(idx);
        map.entry(upper).or_insert(idx);
    }
    map
}

#[derive(Debug, Clone)]
pub struct ParBoundaries {
    x_ranges: Vec<(u64, u64)>,
    y_ranges: Vec<(u64, u64)>,
}

impl ParBoundaries {
    pub fn new(assembly: &str) -> Option<Self> {
        let asm = assembly.to_uppercase();
        if asm.contains("38") {
            // GRCh38 coordinates
            Some(Self {
                x_ranges: vec![(10_001, 2_781_479), (155_701_383, 156_030_895)],
                y_ranges: vec![(10_001, 2_781_479), (56_887_903, 57_217_415)],
            })
        } else if asm.contains("37") || asm.contains("19") {
            // GRCh37 coordinates
            Some(Self {
                x_ranges: vec![(60_001, 2_699_520), (154_931_044, 155_260_560)],
                y_ranges: vec![(10_001, 2_649_520), (59_034_050, 59_363_566)],
            })
        } else {
            None
        }
    }

    pub fn is_par(&self, chrom: &str, pos: u64) -> bool {
        let upper = chrom.to_ascii_uppercase();
        let stripped = upper.strip_prefix("CHR").unwrap_or(&upper);
        let ranges = if stripped == "X" {
            &self.x_ranges
        } else if stripped == "Y" {
            &self.y_ranges
        } else {
            return false;
        };
        ranges
            .iter()
            .any(|(start, end)| pos >= *start && pos <= *end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{io::Write, thread, time::Duration};

    #[test]
    fn reference_fetches_base() {
        let dir = tempfile::tempdir().unwrap();
        let fasta_path = dir.path().join("ref.fa");
        {
            let mut file = fs::File::create(&fasta_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "ACGT").unwrap();
        }

        let reference = ReferenceGenome::open(&fasta_path, None).unwrap();
        assert_eq!(reference.base("1", 2).unwrap(), 'C');
        for outside in [0, 5, u64::MAX] {
            let error = reference.base("1", outside).unwrap_err();
            let position = match error {
                ReferenceError::PositionOutOfBounds { position, .. } => position,
                other => panic!("unexpected: {other}"),
            };
            assert_eq!(position, outside);
        }
    }

    #[test]
    fn compressed_reference_reads_like_a_plain_one() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref.fa.gz");
        // Two gzip members, as in a file made by bgzip.
        let mut packed = Vec::new();
        for part in [">chr1 first\nACg\nTN\n", ">chr2\r\nGG\r\nCA\r\n"] {
            let mut encoder = flate2::write::GzEncoder::new(&mut packed, Default::default());
            encoder.write_all(part.as_bytes()).unwrap();
            encoder.finish().unwrap();
        }
        fs::write(&path, packed).unwrap();

        // The second time with the index that the first one wrote.
        for _ in 0..2 {
            let reference = ReferenceGenome::open(&path, None).unwrap();
            assert_eq!(reference.bases("1", 0, 5).unwrap(), b"ACGTN");
            assert_eq!(reference.bases("chr2", 1, 2).unwrap(), b"GC");
            assert_eq!(reference.base("2", 4).unwrap(), 'A');
            assert!(dir.path().join("ref.fa.gz.fai").exists());
        }
    }

    #[test]
    fn a_reference_that_does_not_fit_its_index_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref.fa");
        fs::write(&path, ">chr1\nACGT\n").unwrap();
        let reference = ReferenceGenome::open(&path, None).unwrap();
        File::options()
            .write(true)
            .open(&path)
            .unwrap()
            .set_len(8)
            .unwrap();
        assert_eq!(reference.base("1", 2).unwrap(), 'C');
        assert!(matches!(reference.base("1", 4), Err(ReferenceError::Io(_))));

        // An index for lines of four bases, and lines of two.
        fs::write(&path, ">chr1\nAC\nGT\n").unwrap();
        fs::write(dir.path().join("other.fai"), "chr1\t4\t6\t4\t5\n").unwrap();
        let reference = ReferenceGenome::open(&path, Some(dir.path().join("other.fai"))).unwrap();
        assert_eq!(reference.base("1", 1).unwrap(), 'A');
        assert!(matches!(reference.base("1", 3), Err(ReferenceError::Io(_))));
    }

    #[test]
    fn reference_resolves_numeric_sex_chromosomes() {
        // Create a temporary FASTA with X, Y, M
        let dir = tempfile::tempdir().unwrap();
        let fasta_path = dir.path().join("ref_sex.fa");
        {
            let mut file = std::fs::File::create(&fasta_path).unwrap();
            writeln!(file, ">chrX").unwrap();
            writeln!(file, "ACGT").unwrap();
            writeln!(file, ">chrY").unwrap();
            writeln!(file, "ACGT").unwrap();
            writeln!(file, ">chrM").unwrap();
            writeln!(file, "ACGT").unwrap();
        }

        let reference = ReferenceGenome::open(&fasta_path, None).unwrap();

        // chromosome 23 maps to X
        assert_eq!(reference.resolve_contig_name("23").unwrap(), "chrX");
        assert_eq!(reference.contig("23").unwrap().name, "chrX");

        // chromosome 24 maps to Y
        assert_eq!(reference.resolve_contig_name("24").unwrap(), "chrY");

        // chromosome 25 maps to X pseudoautosomal region
        assert_eq!(reference.resolve_contig_name("25").unwrap(), "chrX");

        // 26 -> MT (mapped to chrM -> MT)
        assert_eq!(reference.resolve_contig_name("26").unwrap(), "chrM");

        // Illumina's name for pseudoautosomal probes, and any case of the chr prefix
        assert_eq!(reference.resolve_contig_name("XY").unwrap(), "chrX");
        assert_eq!(reference.resolve_contig_name("Chry").unwrap(), "chrY");
    }

    #[test]
    fn reference_reads_wrapped_fasta_sequence() {
        let dir = tempfile::tempdir().unwrap();
        let fasta_path = dir.path().join("wrapped.fa");
        {
            let mut file = fs::File::create(&fasta_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "AC").unwrap();
            writeln!(file, "GT").unwrap();
            writeln!(file, "AC").unwrap();
        }

        let reference = ReferenceGenome::open(&fasta_path, None).unwrap();
        assert_eq!(reference.base("chr1", 1).unwrap(), 'A');
        assert_eq!(reference.base("chr1", 3).unwrap(), 'G');
        assert_eq!(reference.base("chr1", 6).unwrap(), 'C');
    }

    #[test]
    fn single_line_and_wrapped_fasta_have_identical_bases() {
        let dir = tempfile::tempdir().unwrap();
        let single_path = dir.path().join("single.fa");
        let wrapped_path = dir.path().join("wrapped.fa");

        {
            let mut file = fs::File::create(&single_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "ACGTACGTACGT").unwrap();
        }

        {
            let mut file = fs::File::create(&wrapped_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "ACG").unwrap();
            writeln!(file, "TAC").unwrap();
            writeln!(file, "GTA").unwrap();
            writeln!(file, "CGT").unwrap();
        }

        let single = ReferenceGenome::open(&single_path, None).unwrap();
        let wrapped = ReferenceGenome::open(&wrapped_path, None).unwrap();

        for pos in 1..=12 {
            assert_eq!(
                single.base("1", pos).unwrap(),
                wrapped.base("1", pos).unwrap(),
                "base mismatch at position {pos}"
            );
        }
    }

    #[test]
    fn stale_fai_is_rebuilt_after_fasta_rewrap() {
        let dir = tempfile::tempdir().unwrap();
        let fasta_path = dir.path().join("ref.fa");
        let expected = "ACGTACGTACGTACGT";

        {
            let mut file = fs::File::create(&fasta_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "{expected}").unwrap();
        }

        // Generate initial index based on single-line sequence layout.
        let _ = ReferenceGenome::open(&fasta_path, None).unwrap();

        // Ensure mtime changes so stale-index detection is deterministic.
        thread::sleep(Duration::from_secs(1));

        // Rewrite FASTA with wrapped sequence lines; old index is now stale.
        {
            let mut file = fs::File::create(&fasta_path).unwrap();
            writeln!(file, ">chr1").unwrap();
            writeln!(file, "ACGT").unwrap();
            writeln!(file, "ACGT").unwrap();
            writeln!(file, "ACGT").unwrap();
            writeln!(file, "ACGT").unwrap();
        }

        let reference = ReferenceGenome::open(&fasta_path, None).unwrap();

        for (i, base) in expected.chars().enumerate() {
            let pos = (i + 1) as u64;
            assert_eq!(reference.base("chr1", pos).unwrap(), base);
        }
    }
}
