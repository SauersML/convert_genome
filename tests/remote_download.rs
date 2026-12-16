use std::fs;

use anyhow::Result;
use convert_genome::remote::fetch_remote_resource;
use url::Url;

#[test]
fn download_a_small_file_from_ucsc() -> Result<()> {
    let url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/md5sum.txt";
    let resource = fetch_remote_resource(&Url::parse(url)?)?;
    assert!(fs::metadata(resource.local_path())?.len() > 0);
    Ok(())
}
