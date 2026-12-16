use std::fs;

use anyhow::Result;
use convert_genome::remote::fetch_remote_resource;
use url::Url;

// Every system finds its trusted certificates in its own way, so run this on each before a release.
#[test]
fn download_a_small_file_from_ucsc() -> Result<()> {
    let url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt";
    let resource = fetch_remote_resource(&Url::parse(url)?)?;
    assert!(fs::metadata(resource.local_path())?.len() > 0);
    Ok(())
}
