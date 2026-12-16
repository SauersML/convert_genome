use std::{
    fs::File,
    io::{self, Seek, Write},
    path::{Path, PathBuf},
    time::Duration,
};

use anyhow::{Context, Result, bail};
use curl::easy::Easy;
use flate2::read::MultiGzDecoder;
use tempfile::TempDir;
use url::Url;
use zip::ZipArchive;

const FASTA_EXTENSIONS: &[&str] = &["fa", "fasta", "fna", "fa.gz", "fasta.gz", "fna.gz"];

/// How many times in a row a download may fail without getting further. The waits between them
/// double from two seconds and add up to two minutes: some servers cut a long download and then
/// refuse connections for a while.
const DOWNLOAD_ATTEMPTS: u32 = 7;

/// How long a connection may stay silent before it counts as dropped.
const LONGEST_SILENCE: Duration = Duration::from_secs(60);

pub struct RemoteResource {
    temp_dir: TempDir,
    local_path: PathBuf,
}

impl RemoteResource {
    pub fn local_path(&self) -> &Path {
        &self.local_path
    }

    pub fn temp_dir(&self) -> &TempDir {
        &self.temp_dir
    }
}

pub fn fetch_remote_resource(url: &Url) -> Result<RemoteResource> {
    tracing::info!(target: "convert_genome", source = %url, "downloading remote resource");

    let temp_dir = TempDir::new().context("failed to create temporary directory for download")?;
    let filename = url
        .path_segments()
        .and_then(|mut segments| segments.next_back())
        .filter(|segment| !segment.is_empty())
        .map(|segment| segment.to_string())
        .unwrap_or_else(|| String::from("download"));

    let download_path = temp_dir.path().join(filename);
    download_with_retries(url, &download_path, LONGEST_SILENCE)
        .with_context(|| format!("failed to download {url}"))?;

    let prepared = prepare_downloaded_file(temp_dir.path(), &download_path)?;

    Ok(RemoteResource {
        temp_dir,
        local_path: prepared,
    })
}

/// Download `url`, going on from where a connection was dropped or fell silent for so long.
fn download_with_retries(url: &Url, destination: &Path, longest_silence: Duration) -> Result<()> {
    let mut file = File::create(destination)
        .with_context(|| format!("failed to create {}", destination.display()))?;
    let mut furthest = 0;
    let mut failures = 0;
    while let Err(error) = download_rest(url, &mut file, longest_silence) {
        let received = file.stream_position()?;
        if received > furthest {
            furthest = received;
            failures = 0;
        }
        failures += 1;
        if failures == DOWNLOAD_ATTEMPTS || !is_connection_failure(&error) {
            return Err(error);
        }
        tracing::warn!(%url, received, %error, "download interrupted, trying again");
        std::thread::sleep(Duration::from_secs(1u64 << failures));
    }
    Ok(())
}

/// Whether the connection failed, which may pass, rather than the server refusing the request.
fn is_connection_failure(error: &anyhow::Error) -> bool {
    error.downcast_ref::<curl::Error>().is_some_and(|e| {
        e.is_couldnt_resolve_host()
            || e.is_couldnt_connect()
            || e.is_ssl_connect_error()
            || e.is_operation_timedout()
            || e.is_got_nothing()
            || e.is_partial_file()
            || e.is_recv_error()
            || e.is_http2_stream_error()
    })
}

/// Append to `file` the part of `url` that it does not hold yet.
fn download_rest(url: &Url, file: &mut File, longest_silence: Duration) -> Result<()> {
    let received = file.stream_position()?;
    let mut easy = Easy::new();
    easy.url(url.as_str())?;
    easy.follow_location(true)?;
    easy.accept_encoding("identity")?;
    easy.fail_on_error(true)?;
    easy.resume_from(received)?;
    easy.low_speed_limit(1)?;
    easy.low_speed_time(longest_silence)?;

    let mut write_error: Option<io::Error> = None;
    let performed = {
        let mut transfer = easy.transfer();
        transfer.write_function(|data| {
            if let Err(err) = file.write_all(data) {
                // Taking none of the data aborts the transfer.
                write_error = Some(err);
                return Ok(0);
            }
            Ok(data.len())
        })?;
        transfer.perform()
    };

    if let Some(err) = write_error {
        return Err(err).context("failed to write downloaded data");
    }
    match performed {
        Err(err) if received > 0 && err.is_range_error() => {
            // This server only sends whole files.
            file.set_len(0)?;
            file.rewind()?;
            download_rest(url, file, longest_silence)
        }
        outcome => Ok(outcome?),
    }
}

fn prepare_downloaded_file(base_dir: &Path, path: &Path) -> Result<PathBuf> {
    if let Some(extension) = path.extension().and_then(|ext| ext.to_str()) {
        match extension.to_ascii_lowercase().as_str() {
            "gz" => return decompress_gzip(path),
            "zip" => return extract_zip_archive(base_dir, path),
            _ => {}
        }
    }

    Ok(path.to_path_buf())
}

fn decompress_gzip(path: &Path) -> Result<PathBuf> {
    let target = path.with_extension("");
    let input = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut decoder = MultiGzDecoder::new(input);
    let mut output =
        File::create(&target).with_context(|| format!("failed to create {}", target.display()))?;
    io::copy(&mut decoder, &mut output)
        .with_context(|| format!("failed to decompress {}", path.display()))?;
    Ok(target)
}

fn extract_zip_archive(base_dir: &Path, path: &Path) -> Result<PathBuf> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut archive = ZipArchive::new(file)
        .with_context(|| format!("failed to read zip archive {}", path.display()))?;

    let mut selected_index = None;
    let mut selected_name = None;

    for i in 0..archive.len() {
        let entry = archive.by_index(i)?;
        if entry.is_dir() {
            continue;
        }

        let Some(name) = entry.enclosed_name() else {
            continue;
        };

        let name_str = name.to_string_lossy();
        let name_lower = name_str.to_ascii_lowercase();
        let is_fasta = FASTA_EXTENSIONS.iter().any(|ext| name_lower.ends_with(ext));
        if selected_index.is_none() || is_fasta {
            selected_index = Some(i);
            selected_name = Some(name.to_owned());
        }

        if is_fasta {
            break;
        }
    }

    let Some(index) = selected_index else {
        bail!("zip archive {} does not contain files", path.display());
    };

    let mut entry = archive.by_index(index)?;
    let output_name = selected_name
        .and_then(|name| {
            if name.components().count() > 1 {
                tracing::warn!(
                    target: "convert_genome",
                    "zip entry path '{}' flattened to '{}'",
                    name.display(),
                    name.file_name().map(|n| n.to_string_lossy()).unwrap_or_default()
                );
            }
            name.file_name().map(|os| os.to_owned())
        })
        .unwrap_or_else(|| entry.name().into());
    let mut output_path = base_dir.to_path_buf();
    output_path.push(output_name);

    {
        let mut output = File::create(&output_path)
            .with_context(|| format!("failed to create {}", output_path.display()))?;
        io::copy(&mut entry, &mut output)
            .with_context(|| format!("failed to extract {}", entry.name()))?;
    }

    prepare_downloaded_file(base_dir, &output_path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::io::{Read, Write};
    use zip::ZipWriter;

    /// Answer one connection with each response, in order, and return the address to ask.
    fn serve(responses: &'static [&'static str]) -> Url {
        serve_and_then(responses, drop)
    }

    /// Like [`serve`], and hand each connection to `answered` instead of closing it.
    fn serve_and_then(
        responses: &'static [&'static str],
        mut answered: impl FnMut(std::net::TcpStream) + Send + 'static,
    ) -> Url {
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let address = listener.local_addr().unwrap();
        std::thread::spawn(move || {
            for response in responses {
                let mut stream = listener.accept().unwrap().0;
                let received = stream.read(&mut [0; 4096]).unwrap();
                assert!(received > 0, "empty request");
                stream.write_all(response.as_bytes()).unwrap();
                answered(stream);
            }
        });
        Url::parse(&format!("http://{address}/ref.fa")).unwrap()
    }

    const CUT_SHORT: &str =
        "HTTP/1.1 200 OK\r\nContent-Length: 11\r\nConnection: close\r\n\r\n>chr1\nAC";
    const WHOLE: &str =
        "HTTP/1.1 200 OK\r\nContent-Length: 11\r\nConnection: close\r\n\r\n>chr1\nACGT\n";
    const REST: &str = "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 8-10/11\r\nContent-Length: 3\r\nConnection: close\r\n\r\nGT\n";

    #[test]
    fn a_dropped_download_goes_on_where_it_stopped() {
        let url = serve(&["", CUT_SHORT, REST]);
        let resource = fetch_remote_resource(&url).unwrap();
        let contents = fs::read_to_string(resource.local_path()).unwrap();
        assert_eq!(contents, ">chr1\nACGT\n");
    }

    #[test]
    fn a_download_that_falls_silent_goes_on_over_a_new_connection() {
        let mut open = Vec::new();
        let url = serve_and_then(&[CUT_SHORT, REST], move |stream| open.push(stream));
        let dir = TempDir::new().unwrap();
        let path = dir.path().join("ref.fa");
        download_with_retries(&url, &path, Duration::from_secs(1)).unwrap();
        assert_eq!(fs::read_to_string(path).unwrap(), ">chr1\nACGT\n");
    }

    #[test]
    fn a_server_that_cannot_resume_is_asked_for_the_whole_file() {
        let url = serve(&[CUT_SHORT, WHOLE, WHOLE]);
        let resource = fetch_remote_resource(&url).unwrap();
        let contents = fs::read_to_string(resource.local_path()).unwrap();
        assert_eq!(contents, ">chr1\nACGT\n");
    }

    #[test]
    fn a_missing_file_is_reported_at_once() {
        // The server answers once, so a second attempt would report a refused connection.
        let url =
            serve(&["HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"]);
        let error = format!("{:#}", fetch_remote_resource(&url).err().unwrap());
        assert!(error.contains("404"), "unexpected: {error}");
    }

    #[test]
    fn decompresses_every_part_of_a_gzip_file() {
        let dir = TempDir::new().unwrap();
        let source_path = dir.path().join("test.fa.gz");
        let parts = [">chr1\nACGT\n", ">chr2\n", "GGCC\nTT\n"];
        let mut file = File::create(&source_path).unwrap();
        for part in parts {
            let mut encoder =
                flate2::write::GzEncoder::new(&mut file, flate2::Compression::default());
            encoder.write_all(part.as_bytes()).unwrap();
            encoder.finish().unwrap();
        }

        let decompressed = prepare_downloaded_file(dir.path(), &source_path).unwrap();
        assert_eq!(fs::read_to_string(decompressed).unwrap(), parts.concat());
    }

    #[test]
    fn extracts_the_fasta_from_a_zip_archive() {
        let dir = TempDir::new().unwrap();
        let zip_path = dir.path().join("archive.zip");
        let mut zip = ZipWriter::new(File::create(&zip_path).unwrap());
        for (name, contents) in [
            ("genome/readme.txt", "about\n"),
            ("genome/test.fa", ">chr1\nACGT\n"),
        ] {
            let options = zip::write::FileOptions::<()>::default();
            zip.start_file(name, options).unwrap();
            zip.write_all(contents.as_bytes()).unwrap();
        }
        zip.finish().unwrap();

        let extracted = prepare_downloaded_file(dir.path(), &zip_path).unwrap();
        assert_eq!(extracted, dir.path().join("test.fa"));
        assert_eq!(fs::read_to_string(extracted).unwrap(), ">chr1\nACGT\n");
    }

    #[test]
    fn extracts_nested_compressed_files() {
        let dir = TempDir::new().unwrap();
        let nested_zip = dir.path().join("nested.zip");

        let inner_gz_path = dir.path().join("inner.fa.gz");
        {
            let file = File::create(&inner_gz_path).unwrap();
            let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::default());
            encoder.write_all(b">chr1\nNNNN\n").unwrap();
            encoder.finish().unwrap();
        }

        {
            let file = File::create(&nested_zip).unwrap();
            let mut zip = ZipWriter::new(file);
            let options = zip::write::FileOptions::<()>::default();
            let data = fs::read(&inner_gz_path).unwrap();
            zip.start_file("inner.fa.gz", options).unwrap();
            zip.write_all(&data).unwrap();
            zip.finish().unwrap();
        }

        let extracted = prepare_downloaded_file(dir.path(), &nested_zip).unwrap();
        let contents = fs::read_to_string(extracted).unwrap();
        assert!(contents.contains("NNNN"));
    }
}
