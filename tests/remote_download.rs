use std::fs;

use anyhow::Result;
use convert_genome::remote;
use serial_test::serial;
use url::Url;

/// Downloads a remote reference and validates it exists.
/// Temp files are cleaned up automatically when the RemoteResource is dropped.
fn ensure_remote_reference(url: &str) -> Result<()> {
    let parsed = Url::parse(url)?;
    let resource = remote::fetch_remote_resource(&parsed)?;
    let path = resource.local_path().to_path_buf();
    let metadata = fs::metadata(&path)?;
    assert!(metadata.len() > 0, "downloaded file was empty");
    // resource (and its TempDir) is dropped here, cleaning up temp files
    Ok(())
}

/// Small enough to run on every system. The other tests take a quarter of an hour.
#[test]
fn download_a_small_file_from_ucsc() -> Result<()> {
    ensure_remote_reference(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt",
    )
}

#[test]
#[serial]
fn download_grch38_primary_assembly_from_ebi() -> Result<()> {
    ensure_remote_reference(
        "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz",
    )
}

#[test]
#[serial]
fn download_grch38_illumina_bundle() -> Result<()> {
    ensure_remote_reference(
        "https://webdata.illumina.com/downloads/productfiles/microarray-analytics-array/GRCh38_genome.zip",
    )
}

#[test]
#[serial]
fn download_grch38_primary_assembly_from_ensembl() -> Result<()> {
    ensure_remote_reference(
        "https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
    )
}

#[test]
#[serial]
fn download_grch37_illumina_bundle() -> Result<()> {
    ensure_remote_reference(
        "https://webdata.illumina.com/downloads/productfiles/microarray-analytics-array/GRCh37_genome.zip",
    )
}
