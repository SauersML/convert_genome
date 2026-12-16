use flate2::read::{DeflateDecoder, MultiGzDecoder};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

/// The empty block at the end of a BGZF file. Without it, a file cut between two blocks would look
/// like a whole one.
const BGZF_END: [u8; 28] =
    *b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0";

/// The compressed bytes of a BGZF file, which have to end with [`BGZF_END`].
struct BgzfBytes<R> {
    reader: R,
    last: [u8; BGZF_END.len()],
}

impl<R: Read> Read for BgzfBytes<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let read = self.reader.read(buf)?;
        if read == 0 && !buf.is_empty() && self.last != BGZF_END {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let kept = read.min(self.last.len());
        self.last.rotate_left(kept);
        let start = self.last.len() - kept;
        self.last[start..].copy_from_slice(&buf[read - kept..read]);
        Ok(read)
    }
}

/// The data of a compressed file. A file that ends too early is an error of a kind that no reader
/// takes for the end of the data, as the BCF reader does with `UnexpectedEof`.
struct WholeFile<R>(R);

impl<R: Read> Read for WholeFile<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.0.read(buf).map_err(|error| match error.kind() {
            io::ErrorKind::UnexpectedEof => {
                io::Error::other("the file is truncated; copy it again from its source. A whole bgzipped file without the empty block at its end has to be compressed again with bgzip")
            }
            _ => error,
        })
    }
}

/// Opens a file and transparently peels off GZIP, BGZF, and ZIP layers
/// to expose the underlying raw data stream.
///
/// Supports nested compression (e.g. .vcf.gz.zip).
/// For ZIP files, it reads the first entry.
///
/// The stream is already inflated, so a BCF reader over it must be built with
/// `bcf::io::Reader::from`: `bcf::io::Reader::new` would BGZF-decode it again.
pub fn open_input(path: &Path) -> anyhow::Result<Box<dyn BufRead + Send>> {
    let mut reader: Box<dyn BufRead + Send> = Box::new(BufReader::new(File::open(path)?));
    // A malformed file could nest without end.
    for _ in 0..10 {
        let start = reader.fill_buf()?;
        let data: Box<dyn Read + Send> = if start.starts_with(b"\x1f\x8b") {
            // BGZF is gzip whose extra field is the block's size.
            if start.len() >= 16 && start[3] & 4 != 0 && start[12..16] == *b"BC\x02\0" {
                let last = [0; BGZF_END.len()];
                reader = Box::new(BufReader::new(BgzfBytes { reader, last }));
            }
            Box::new(MultiGzDecoder::new(reader))
        } else if start.starts_with(b"PK\x03\x04") {
            read_zip_first_entry(reader)?
        } else {
            break;
        };
        reader = Box::new(BufReader::new(WholeFile(data)));
    }
    Ok(reader)
}

/// The data of an uncompressed ZIP entry. Unlike with `take`, a file that ends too early is an
/// error.
struct StoredEntry<R> {
    reader: R,
    remaining: u64,
}

impl<R: Read> Read for StoredEntry<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let read = self.reader.by_ref().take(self.remaining).read(buf)?;
        if read == 0 && self.remaining > 0 && !buf.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        self.remaining -= read as u64;
        Ok(read)
    }
}

/// Reads the first entry of a ZIP stream.
fn read_zip_first_entry(
    mut reader: Box<dyn BufRead + Send>,
) -> anyhow::Result<Box<dyn Read + Send>> {
    let mut header = [0u8; 30];
    reader.read_exact(&mut header)?;
    let field = |at: usize| u16::from_le_bytes([header[at], header[at + 1]]);
    let compressed_size = u64::from(field(18)) | u64::from(field(20)) << 16;
    let names_len = u64::from(field(26)) + u64::from(field(28));
    io::copy(&mut reader.by_ref().take(names_len), &mut io::sink())?;

    match field(8) {
        8 => Ok(Box::new(DeflateDecoder::new(reader))),
        // Uncompressed data has no mark at its end, so its size has to be here: not in a data
        // descriptor behind it (bit 3), nor in a ZIP64 field.
        0 if field(6) & 0x0008 != 0 || compressed_size == u64::from(u32::MAX) => {
            anyhow::bail!("this ZIP file does not say how long its data is; unpack it first")
        }
        0 => Ok(Box::new(StoredEntry {
            reader,
            remaining: compressed_size,
        })),
        other => anyhow::bail!("Unsupported ZIP compression method: {other}"),
    }
}
