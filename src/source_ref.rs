use anyhow::{Context, Result, bail};
use thiserror::Error;
use url::Url;

use crate::dtc::{self, Record as DtcRecord};
use crate::harmonize::complement;
use crate::reference::{ReferenceGenome, canonical_key};
use crate::remote::fetch_remote_resource;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::{fs, io};

/// The folder that keeps the downloaded references: in the user's cache, or in the temporary folder
/// when that one cannot be written.
pub fn convert_genome_refs_dir() -> Result<PathBuf> {
    let user_cache = directories::ProjectDirs::from("com", "convert_genome", "convert_genome")
        .map(|dirs| dirs.cache_dir().join("refs"));
    let temporary = std::env::temp_dir().join("convert_genome").join("refs");

    let mut errors = Vec::new();
    for dir in user_cache.into_iter().chain([temporary]) {
        match fs::create_dir_all(&dir).and_then(|()| tempfile::tempfile_in(&dir)) {
            Ok(_) => return Ok(dir),
            Err(error) => errors.push(format!("{} ({error})", dir.display())),
        }
    }
    bail!("no writable cache directory; tried {}", errors.join("; "))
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

/// Download `url` to `dst`, decompressed, unless that file is already there.
pub(crate) fn cache_download(url: &str, dst: &Path) -> Result<()> {
    if dst.exists() {
        return Ok(());
    }
    tracing::info!("downloading {url} to {}", dst.display());
    let resource = fetch_remote_resource(&Url::parse(url)?)?;
    let mut downloaded = fs::File::open(resource.local_path())?;
    write_atomically(dst, |file| io::copy(&mut downloaded, file).map(drop))
        .with_context(|| format!("failed to write {}", dst.display()))
}

/// Fill `dst` through a temporary file beside it, so an interrupted or concurrent run never leaves
/// or sees a partial file.
pub(crate) fn write_atomically(
    dst: &Path,
    fill: impl FnOnce(&mut fs::File) -> io::Result<()>,
) -> io::Result<()> {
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
    written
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
        Some("NCBI36") => "hg18",
        _ => bail!(
            "no reference is available for build '{build}'; expected NCBI36, GRCh37 or GRCh38"
        ),
    };
    let reference_path = convert_genome_refs_dir()?.join(format!("{name}.fa"));

    // The server answers plain http with 403.
    let url = format!("https://hgdownload.soe.ucsc.edu/goldenPath/{name}/bigZips/{name}.fa.gz");
    if !reference_path.exists() {
        tracing::info!(
            "{name}.fa, the reference of {build}, is downloaded once: about 900 MB, 3.2 GB unpacked"
        );
    }
    cache_download(&url, &reference_path).with_context(|| {
        format!(
            "the reference of {build} is needed and could not be downloaded; a copy of UCSC's \
             {name}.fa works too if you put it at {}",
            reference_path.display()
        )
    })?;

    // Opening writes the .fai index beside the FASTA when it is missing.
    ReferenceGenome::open(&reference_path, None)
        .with_context(|| format!("failed to open reference {}", reference_path.display()))
}

/// Why a file's strand could not be settled.
#[derive(Debug, Error)]
pub enum StrandInferenceError {
    #[error(
        "Only {tested} SNPs tell which strand the alleles are on, and {MIN_STRAND_SNPS} are needed. The file is very small, or no genome. If its alleles are on the reference's plus strand, pass --alleles-as-written."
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
    let palindromic = bases.iter().any(|base| bases.contains(&complement(*base)));
    (!bases.is_empty() && !palindromic).then_some(bases)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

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
