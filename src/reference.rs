use std::{
    borrow::Cow,
    collections::HashMap,
    fs, io,
    num::NonZeroUsize,
    path::{Path, PathBuf},
    sync::Arc,
};

use lru::LruCache;
use noodles::{
    core::{Position, Region},
    fasta::{self, fai},
};
use parking_lot::Mutex;
use std::str::Utf8Error;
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

pub struct ReferenceGenome {
    path: PathBuf,
    reader: Arc<Mutex<fasta::io::IndexedReader<fasta::io::BufReader<fs::File>>>>,
    contigs: Vec<ReferenceContig>,
    alias_to_index: HashMap<String, usize>,
    cache: Arc<Mutex<LruCache<(usize, u64), u8>>>,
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
    #[error("invalid genomic position: {0}")]
    InvalidPosition(#[from] noodles::core::position::TryFromIntError),
}

impl ReferenceGenome {
    pub fn open<P: AsRef<Path>>(
        path: P,
        fai_path: Option<PathBuf>,
    ) -> Result<Self, ReferenceError> {
        let path = path.as_ref();
        let canonical = fs::canonicalize(path)?;

        let index_path = fai_path.unwrap_or_else(|| default_index_path(&canonical));
        let rebuild_index = should_rebuild_index(&canonical, &index_path)?;
        let index = if rebuild_index {
            build_and_write_index(&canonical, &index_path)?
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
                    build_and_write_index(&canonical, &index_path)?
                }
            }
        };

        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(index.clone())
            .build_from_path(&canonical)?;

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

        let cache_capacity = NonZeroUsize::new(128 * 1024).expect("non-zero cache capacity");

        Ok(Self {
            path: canonical,
            reader: Arc::new(Mutex::new(reader)),
            contigs,
            alias_to_index,
            cache: Arc::new(Mutex::new(LruCache::new(cache_capacity))),
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn contigs(&self) -> &[ReferenceContig] {
        &self.contigs
    }

    pub fn resolve_contig_name(&self, query: &str) -> Option<&str> {
        let key = canonical_key(query);
        self.alias_to_index
            .get(key.as_ref())
            .map(|&idx| self.contigs[idx].name.as_str())
    }

    pub fn contig(&self, query: &str) -> Option<&ReferenceContig> {
        let key = canonical_key(query);
        self.alias_to_index
            .get(key.as_ref())
            .map(|&idx| &self.contigs[idx])
    }

    /// Returns the index of the contig matching the query, if found.
    pub fn contig_index(&self, query: &str) -> Option<usize> {
        let key = canonical_key(query);
        self.alias_to_index.get(key.as_ref()).copied()
    }

    pub fn contig_index_map(&self) -> HashMap<String, usize> {
        self.alias_to_index.clone()
    }

    #[doc(hidden)]
    pub fn cache_len(&self) -> usize {
        self.cache.lock().len()
    }

    /// `len` bases in upper case from the 0-based `start`, without the cache of [`Self::base`].
    pub(crate) fn bases(
        &self,
        query: &str,
        start: u64,
        len: u64,
    ) -> Result<Vec<u8>, ReferenceError> {
        let contig = self
            .contig(query)
            .ok_or_else(|| ReferenceError::UnknownContig {
                query: query.to_string(),
            })?;
        if start + len > contig.length {
            return Err(ReferenceError::PositionOutOfBounds {
                contig: contig.name.clone(),
                position: start + len,
                length: contig.length,
            });
        }
        let first = Position::try_from(start as usize + 1)?;
        let last = Position::try_from((start + len) as usize)?;
        let region = Region::new(contig.name.clone(), first..=last);
        let record = self.reader.lock().query(&region)?;
        Ok(record.sequence().as_ref().to_ascii_uppercase())
    }

    pub fn base(&self, query: &str, position: u64) -> Result<char, ReferenceError> {
        let canonical = canonical_key(query);
        let contig_idx = *self.alias_to_index.get(canonical.as_ref()).ok_or_else(|| {
            ReferenceError::UnknownContig {
                query: query.to_string(),
            }
        })?;
        let contig = &self.contigs[contig_idx];

        if position == 0 || position > contig.length {
            return Err(ReferenceError::PositionOutOfBounds {
                contig: contig.name.clone(),
                position,
                length: contig.length,
            });
        }

        let key = (contig_idx, position);

        if let Some(&cached) = self.cache.lock().get(&key) {
            return Ok(char::from(cached).to_ascii_uppercase());
        }

        let pos = usize::try_from(position).map_err(|_| ReferenceError::PositionOutOfBounds {
            contig: contig.name.clone(),
            position,
            length: contig.length,
        })?;

        let start = Position::try_from(pos)?;
        let region = Region::new(contig.name.clone(), start..=start);

        let base = {
            let mut reader = self.reader.lock();
            let record = reader.query(&region)?;
            let seq = record.sequence();
            seq.as_ref().first().copied().unwrap_or(b'N')
        };

        self.cache.lock().put(key, base);

        Ok(char::from(base).to_ascii_uppercase())
    }
}

impl Clone for ReferenceGenome {
    fn clone(&self) -> Self {
        Self {
            path: self.path.clone(),
            reader: Arc::clone(&self.reader),
            contigs: self.contigs.clone(),
            alias_to_index: self.alias_to_index.clone(),
            cache: Arc::clone(&self.cache),
        }
    }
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
        let name = contig.name.as_str();
        let canonical = canonical_key(name);
        map.entry(canonical.into_owned()).or_insert(idx);
        map.entry(name.to_ascii_uppercase()).or_insert(idx);
        if let Some(stripped) = name.strip_prefix("chr") {
            map.entry(canonical_key(stripped).into_owned())
                .or_insert(idx);
        }
        if name.eq_ignore_ascii_case("chrM") || name.eq_ignore_ascii_case("MT") {
            map.entry("MT".into()).or_insert(idx);
            map.entry("M".into()).or_insert(idx);
        }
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
        assert!(reference.base("1", 0).is_err());

        // Subsequent lookups are served from the cache.
        assert_eq!(reference.base("1", 2).unwrap(), 'C');
        assert!(reference.cache_len() >= 1);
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
        assert_eq!(reference.contig_index("23"), reference.contig_index("chrX"));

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
