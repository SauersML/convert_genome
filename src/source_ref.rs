use anyhow::{Context, Result, anyhow, bail};
use flate2::read::MultiGzDecoder;
use thiserror::Error;
use url::Url;

use crate::dtc::{self, Record as DtcRecord};
use crate::reference::{ReferenceGenome, canonical_key};
use crate::remote::{self};
use std::collections::BTreeMap;
use std::fs;
use std::fs::OpenOptions;
use std::io;
use std::io::Write;
use std::path::{Path, PathBuf};

fn xdg_cache_dir() -> Result<PathBuf> {
    if let Ok(dir) = std::env::var("XDG_CACHE_HOME") {
        return Ok(PathBuf::from(dir));
    }
    let home = std::env::var("HOME").context("HOME not set; cannot determine cache directory")?;
    Ok(PathBuf::from(home).join(".cache"))
}

fn check_build_cache_dir() -> Result<PathBuf> {
    Ok(xdg_cache_dir()?.join("check_build"))
}

fn candidate_refs_dirs() -> Vec<PathBuf> {
    let mut candidates = Vec::new();

    if let Some(dirs) = directories::ProjectDirs::from("com", "convert_genome", "convert_genome") {
        candidates.push(dirs.cache_dir().join("refs"));
    }

    if let Ok(dir) = std::env::var("XDG_CACHE_HOME") {
        candidates.push(PathBuf::from(dir).join("convert_genome").join("refs"));
    }

    if let Ok(home) = std::env::var("HOME") {
        candidates.push(
            PathBuf::from(home)
                .join(".cache")
                .join("convert_genome")
                .join("refs"),
        );
    }

    candidates.push(std::env::temp_dir().join("convert_genome").join("refs"));

    let mut deduped = Vec::new();
    for candidate in candidates {
        if !deduped.contains(&candidate) {
            deduped.push(candidate);
        }
    }

    deduped
}

fn ensure_writable_dir(path: &Path) -> Result<()> {
    fs::create_dir_all(path).with_context(|| format!("failed to create {}", path.display()))?;

    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let test_path = path.join(format!(".writetest.{}.{}", std::process::id(), nanos));

    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&test_path)
        .with_context(|| format!("failed to create {}", test_path.display()))?;
    file.write_all(b"")?;
    file.flush()?;
    fs::remove_file(&test_path)
        .with_context(|| format!("failed to clean up {}", test_path.display()))?;

    Ok(())
}

pub fn convert_genome_refs_dir() -> Result<PathBuf> {
    let candidates = candidate_refs_dirs();
    let mut errors = Vec::new();

    for candidate in candidates {
        match ensure_writable_dir(&candidate) {
            Ok(()) => return Ok(candidate),
            Err(err) => errors.push(format!("{} ({})", candidate.display(), err)),
        }
    }

    Err(anyhow!(
        "Failed to find a writable cache directory. Tried: {}",
        errors.join("; ")
    ))
}

/// The assembly a build name such as `hg19`, `b37` or `GRCh38.p14` refers to.
pub fn canonical_build(name: &str) -> Option<&'static str> {
    let name = name.to_ascii_lowercase();
    if name.contains("37") || name.contains("hg19") {
        Some("GRCh37")
    } else if name.contains("38") {
        Some("GRCh38")
    } else if name.contains("36") || name.contains("hg18") {
        Some("NCBI36")
    } else {
        None
    }
}

/// Fill `dst` through a temporary file beside it, so an interrupted or concurrent run never leaves
/// or sees a partial file.
pub(crate) fn write_atomically(
    dst: &Path,
    fill: impl FnOnce(&mut fs::File) -> io::Result<()>,
) -> Result<()> {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let mut tmp_path = dst.as_os_str().to_os_string();
    tmp_path.push(format!(".tmp.{}.{}", std::process::id(), nanos));

    let written = fs::File::create(&tmp_path).and_then(|mut file| {
        fill(&mut file)?;
        file.sync_all()?;
        fs::rename(&tmp_path, dst)
    });
    if written.is_err() {
        fs::remove_file(&tmp_path).ok();
    }
    written.with_context(|| format!("failed to write {}", dst.display()))
}

/// Inferred strand state of the file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InferredStrand {
    Forward,
    Reverse,
}

/// Open the UCSC reference for a build, downloading it into the cache on first use.
pub fn load_source_reference(build: &str) -> Result<ReferenceGenome> {
    let name = match canonical_build(build) {
        Some("GRCh37") => "hg19",
        Some("GRCh38") => "hg38",
        _ => bail!("no reference is available for build '{build}'; expected GRCh37 or GRCh38"),
    };
    let reference_path = convert_genome_refs_dir()?.join(format!("{name}.fa"));

    if !reference_path.exists() {
        // check_build may already have downloaded the same file.
        let cached_gz = check_build_cache_dir()
            .map(|dir| dir.join(format!("{name}.fa.gz")))
            .ok()
            .filter(|path| path.exists());
        if let Some(gz_path) = cached_gz {
            tracing::info!(
                gz = %gz_path.display(),
                out = %reference_path.display(),
                "expanding check_build cached reference"
            );
            let gz = fs::File::open(&gz_path)
                .with_context(|| format!("failed to open {}", gz_path.display()))?;
            write_atomically(&reference_path, |file| {
                let mut writer = io::BufWriter::new(file);
                io::copy(&mut MultiGzDecoder::new(gz), &mut writer)?;
                writer.flush()
            })?;
        } else {
            // The server answers plain http with 403.
            let url = Url::parse(&format!(
                "https://hgdownload.soe.ucsc.edu/goldenPath/{name}/bigZips/{name}.fa.gz"
            ))?;
            tracing::info!("Downloading source reference from {}", url);
            let resource = remote::fetch_remote_resource(&url)?;
            let mut downloaded = fs::File::open(resource.local_path())?;
            write_atomically(&reference_path, |file| {
                io::copy(&mut downloaded, file)?;
                Ok(())
            })?;
        }
    }

    // Opening writes the .fai index beside the FASTA when it is missing.
    ReferenceGenome::open(&reference_path, None)
        .with_context(|| format!("failed to open reference {}", reference_path.display()))
}

/// Why a file's strand could not be settled.
#[derive(Debug, Error)]
pub enum StrandInferenceError {
    #[error(
        "Too few informative SNPs ({tested}) for strand inference. Refusing to guess strand."
    )]
    TooFewSnps { tested: usize },
    #[error(
        "Inconsistent strand orientation {place}: {plus:.1}% Plus vs {minus:.1}% Minus. File may be mixed or corrupted."
    )]
    Inconsistent {
        place: String,
        plus: f64,
        minus: f64,
    },
}

/// Informative SNPs needed to judge the strand of a file, or of one chromosome in it.
const MIN_STRAND_SNPS: usize = 50;

/// How many informative SNPs read as each strand.
#[derive(Clone, Copy, Default)]
struct StrandCounts {
    plus: usize,
    minus: usize,
}

impl StrandCounts {
    fn tested(self) -> usize {
        self.plus + self.minus
    }

    /// The strand that more than 90% of the SNPs are on.
    fn strand(self) -> Option<InferredStrand> {
        if self.plus * 10 > self.tested() * 9 {
            Some(InferredStrand::Forward)
        } else if self.minus * 10 > self.tested() * 9 {
            Some(InferredStrand::Reverse)
        } else {
            None
        }
    }

    fn inconsistent(self, place: String) -> StrandInferenceError {
        let percent = |n: usize| 100.0 * n as f64 / self.tested() as f64;
        StrandInferenceError::Inconsistent {
            place,
            plus: percent(self.plus),
            minus: percent(self.minus),
        }
    }
}

/// Infer the strand of the input file by comparing against source reference.
///
/// Every chromosome with enough SNPs has to be on the strand of the whole file.
pub fn infer_strand_lock(
    records: &[DtcRecord],
    reference: &ReferenceGenome,
) -> Result<InferredStrand, StrandInferenceError> {
    let mut chromosomes: BTreeMap<String, StrandCounts> = BTreeMap::new();
    let mut file = StrandCounts::default();

    for rec in records {
        let chromosome = canonical_key(&rec.chromosome);
        // UCSC hg19 has another mitochondrial sequence than the one arrays are numbered on.
        if chromosome == "MT" {
            continue;
        }
        let Some(bases) = strand_informative_bases(rec) else {
            continue;
        };
        let Ok(ref_base) = reference.base(&chromosome, rec.position) else {
            continue;
        };
        let plus = bases.contains(&ref_base);
        if plus == bases.contains(&complement(ref_base)) {
            continue;
        }
        for counts in [
            &mut file,
            chromosomes.entry(chromosome.into_owned()).or_default(),
        ] {
            if plus {
                counts.plus += 1;
            } else {
                counts.minus += 1;
            }
        }
    }

    let tested = file.tested();
    if tested < MIN_STRAND_SNPS {
        return Err(StrandInferenceError::TooFewSnps { tested });
    }
    let strand = file
        .strand()
        .ok_or_else(|| file.inconsistent("in the file".into()))?;
    for (chromosome, counts) in chromosomes {
        if counts.tested() >= MIN_STRAND_SNPS && counts.strand() != Some(strand) {
            return Err(counts.inconsistent(format!("on chromosome {chromosome}")));
        }
    }
    tracing::info!(?strand, tested, "inferred the strand of the file");
    Ok(strand)
}

/// The called bases of a SNP, or `None` when they say nothing about strand: indels, no-calls, and
/// A/T or C/G heterozygotes, which read the same on both strands.
fn strand_informative_bases(rec: &DtcRecord) -> Option<Vec<char>> {
    let bases = dtc::parse_genotype(&rec.genotype)
        .into_iter()
        .map(|allele| match allele {
            dtc::Allele::Base(base) if base.len() == 1 => base.chars().next(),
            _ => None,
        })
        .collect::<Option<Vec<char>>>()?;
    let palindromic = bases
        .iter()
        .any(|base| bases.contains(&complement(*base)));
    (!bases.is_empty() && !palindromic).then_some(bases)
}

pub(crate) fn complement(c: char) -> char {
    match c {
        'A' => 'T',
        'T' => 'A',
        'C' => 'G',
        'G' => 'C',
        _ => c,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn build_names_resolve_to_their_assembly() {
        for name in ["GRCh37", "hg19", "b37", "GRCh37.p13", "hs37d5"] {
            assert_eq!(canonical_build(name), Some("GRCh37"), "{name}");
        }
        for name in ["GRCh38", "hg38", "GRCh38.p14"] {
            assert_eq!(canonical_build(name), Some("GRCh38"), "{name}");
        }
        assert_eq!(canonical_build("hg18"), Some("NCBI36"));
        assert_eq!(canonical_build("T2T-CHM13v2.0"), None);
    }

    #[test]
    fn a_failed_write_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let dst = dir.path().join("cached.fa");
        let result = write_atomically(&dst, |file| {
            file.write_all(b">chr1\nAC")?;
            Err(io::Error::other("connection reset"))
        });
        assert!(result.is_err());
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);

        write_atomically(&dst, |file| file.write_all(b">chr1\nACGT\n")).unwrap();
        assert_eq!(fs::read(&dst).unwrap(), b">chr1\nACGT\n");
    }
}
