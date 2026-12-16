//! Sorting of more records than fit in memory: sorted chunks go to disk and are merged.

use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
};

use noodles::vcf::variant::{RecordBuf, io::Write as VariantRecordWrite};
use noodles::{bcf, vcf};
use tempfile::NamedTempFile;

use crate::dtc::Record as DtcRecord;
use crate::reference::contig_order;

const RECORDBUF_CHUNK_SIZE: usize = 50_000;
const DTC_CHUNK_SIZE: usize = 500_000;

#[derive(Clone, Copy, Debug)]
pub enum SortFormat {
    Vcf,
    Bcf,
}

/// Where a record belongs: its contig's place and name, and its position.
type Place = (u32, String, u64);

fn place(contig: &str, position: u64) -> Place {
    let (rank, name) = contig_order(contig);
    (rank, name, position)
}

type NextRecord<R> = Box<dyn FnMut() -> io::Result<Option<R>>>;

/// How one kind of record is kept on disk.
pub trait Spill {
    type Record;
    fn place(record: &Self::Record) -> Place;
    fn write(&self, records: &[Self::Record], file: &mut File) -> io::Result<()>;
    fn open(&self, file: File) -> io::Result<NextRecord<Self::Record>>;
}

pub struct RecordSpill {
    header: vcf::Header,
    format: SortFormat,
}

impl Spill for RecordSpill {
    type Record = RecordBuf;

    fn place(record: &RecordBuf) -> Place {
        let position = record.variant_start().map_or(0, usize::from) as u64;
        place(record.reference_sequence_name(), position)
    }

    fn write(&self, records: &[RecordBuf], file: &mut File) -> io::Result<()> {
        match self.format {
            SortFormat::Vcf => {
                let mut writer = vcf::io::Writer::new(BufWriter::new(file));
                writer.write_header(&self.header)?;
                for record in records {
                    writer.write_variant_record(&self.header, record)?;
                }
                // Dropping a buffered writer hides a failed write, and with it the lost records.
                writer.get_mut().flush()
            }
            SortFormat::Bcf => {
                let mut writer = bcf::io::Writer::new(file);
                writer.write_header(&self.header)?;
                for record in records {
                    writer.write_variant_record(&self.header, record)?;
                }
                writer.into_inner().finish().map(|_| ())
            }
        }
    }

    fn open(&self, file: File) -> io::Result<NextRecord<RecordBuf>> {
        let file = BufReader::new(file);
        match self.format {
            SortFormat::Vcf => {
                let mut reader = vcf::io::Reader::new(file);
                let header = reader.read_header()?;
                Ok(Box::new(move || {
                    let mut record = RecordBuf::default();
                    let size = reader.read_record_buf(&header, &mut record)?;
                    Ok((size > 0).then_some(record))
                }))
            }
            SortFormat::Bcf => {
                let mut reader = bcf::io::Reader::new(file);
                let header = reader.read_header()?;
                Ok(Box::new(move || {
                    let mut record = RecordBuf::default();
                    let size = reader.read_record_buf(&header, &mut record)?;
                    Ok((size > 0).then_some(record))
                }))
            }
        }
    }
}

pub struct DtcSpill;

impl Spill for DtcSpill {
    type Record = DtcRecord;

    fn place(record: &DtcRecord) -> Place {
        place(&record.chromosome, record.position)
    }

    fn write(&self, records: &[DtcRecord], file: &mut File) -> io::Result<()> {
        let mut writer = BufWriter::new(file);
        for record in records {
            writeln!(writer, "{}", record.to_spill_line())?;
        }
        writer.flush()
    }

    fn open(&self, file: File) -> io::Result<NextRecord<DtcRecord>> {
        let mut lines = BufReader::new(file).lines();
        Ok(Box::new(move || {
            let Some(line) = lines.next().transpose()? else {
                return Ok(None);
            };
            let record = DtcRecord::from_spill_line(&line).ok_or_else(|| {
                let message = format!("corrupt spill record: {line}");
                io::Error::new(io::ErrorKind::InvalidData, message)
            })?;
            Ok(Some(record))
        }))
    }
}

/// Collects records and gives them back in order, holding one chunk of them in memory.
pub struct ExternalSorter<S: Spill> {
    kind: S,
    chunk_size: usize,
    buffer: Vec<S::Record>,
    spills: Vec<NamedTempFile>,
}

pub type RecordExternalSorter = ExternalSorter<RecordSpill>;
pub type DtcExternalSorter = ExternalSorter<DtcSpill>;

impl ExternalSorter<RecordSpill> {
    pub fn new(mut header: vcf::Header, format: SortFormat) -> Self {
        // Spills are read back through the header text they were written with, which carries
        // no IDX; an input's IDX numbering would encode them under different keys.
        crate::vcf_utils::clear_dictionary_indices(&mut header);
        Self::with_chunk_size(RecordSpill { header, format }, RECORDBUF_CHUNK_SIZE)
    }
}

impl Default for ExternalSorter<DtcSpill> {
    fn default() -> Self {
        Self::with_chunk_size(DtcSpill, DTC_CHUNK_SIZE)
    }
}

impl<S: Spill> ExternalSorter<S> {
    fn with_chunk_size(kind: S, chunk_size: usize) -> Self {
        Self {
            kind,
            chunk_size,
            buffer: Vec::new(),
            spills: Vec::new(),
        }
    }

    pub fn push(&mut self, record: S::Record) -> io::Result<()> {
        self.buffer.push(record);
        if self.buffer.len() >= self.chunk_size {
            self.spill()?;
        }
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<SortedIter<S>> {
        if self.spills.is_empty() {
            self.sort_buffer();
            return Ok(SortedIter::InMemory(self.buffer.into_iter()));
        }
        if !self.buffer.is_empty() {
            self.spill()?;
        }
        let mut merge = MergeIter::<S> {
            readers: Vec::with_capacity(self.spills.len()),
            next: Vec::with_capacity(self.spills.len()),
            places: BinaryHeap::new(),
        };
        for (index, spill) in self.spills.iter().enumerate() {
            merge.readers.push(self.kind.open(spill.reopen()?)?);
            merge.next.push(None);
            merge.advance(index)?;
        }
        Ok(SortedIter::External(merge))
    }

    fn sort_buffer(&mut self) {
        self.buffer.sort_by_cached_key(S::place);
    }

    fn spill(&mut self) -> io::Result<()> {
        self.sort_buffer();
        let mut spill = NamedTempFile::new()?;
        self.kind.write(&self.buffer, spill.as_file_mut())?;
        self.spills.push(spill);
        self.buffer.clear();
        Ok(())
    }
}

pub enum SortedIter<S: Spill> {
    InMemory(std::vec::IntoIter<S::Record>),
    External(MergeIter<S>),
}

pub type SortedRecordIter = SortedIter<RecordSpill>;
pub type DtcSortedIter = SortedIter<DtcSpill>;

impl<S: Spill> Iterator for SortedIter<S> {
    type Item = io::Result<S::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::InMemory(records) => records.next().map(Ok),
            Self::External(merge) => merge.next(),
        }
    }
}

/// Merges sorted spills.
pub struct MergeIter<S: Spill> {
    readers: Vec<NextRecord<S::Record>>,
    /// The next record of each spill.
    next: Vec<Option<S::Record>>,
    /// The places of these records. Of two at the same place, the one read first is in the earlier
    /// spill.
    places: BinaryHeap<Reverse<(Place, usize)>>,
}

impl<S: Spill> MergeIter<S> {
    fn advance(&mut self, spill: usize) -> io::Result<()> {
        self.next[spill] = self.readers[spill]()?;
        if let Some(record) = &self.next[spill] {
            self.places.push(Reverse((S::place(record), spill)));
        }
        Ok(())
    }
}

impl<S: Spill> Iterator for MergeIter<S> {
    type Item = io::Result<S::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let Reverse((_, spill)) = self.places.pop()?;
        let record = self.next[spill].take()?;
        Some(self.advance(spill).map(|()| record))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The header `bcftools view -s` writes: it numbers INFO/AC and INFO/AN after FORMAT/GT,
    /// while noodles writes every INFO line before the FORMAT lines.
    const BCFTOOLS_SUBSET_VCF: &str = "\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>
##INFO=<ID=PR,Number=0,Type=Flag,Description=\"Provisional reference allele\",IDX=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=2>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\",IDX=3>
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\",IDX=4>
##contig=<ID=1,length=1000,IDX=0>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
1\t300\t.\tG\tA\t.\t.\tPR;AC=1;AN=2\tGT\t0/1
1\t200\t.\tA\tG\t.\t.\tAC=0;AN=2\tGT\t0/0
1\t100\t.\tC\tT\t.\tPASS\tAC=2;AN=2\tGT\t1/1
1\t200\t.\tA\tC\t.\t.\tAC=1;AN=2\tGT\t0/1
";

    fn sort_bcftools_subset(chunk_size: usize) -> Vec<vcf::variant::record_buf::RecordBuf> {
        let mut reader = vcf::io::Reader::new(BCFTOOLS_SUBSET_VCF.as_bytes());
        let header = reader.read_header().unwrap();
        let mut sorter = RecordExternalSorter::new(header.clone(), SortFormat::Bcf);
        sorter.chunk_size = chunk_size;
        for record in reader.record_bufs(&header) {
            sorter.push(record.unwrap()).unwrap();
        }
        sorter.finish().unwrap().collect::<io::Result<_>>().unwrap()
    }

    #[test]
    fn spilled_records_come_back_as_they_were_and_in_the_same_order() {
        let in_memory = sort_bcftools_subset(RECORDBUF_CHUNK_SIZE);
        let sites: Vec<_> = in_memory
            .iter()
            .map(|record| {
                let start = record.variant_start().map_or(0, usize::from);
                (start, record.alternate_bases().as_ref()[0].as_str())
            })
            .collect();
        // At the same position, the order of the input counts.
        assert_eq!(sites, [(100, "T"), (200, "G"), (200, "C"), (300, "A")]);

        for chunk_size in 1..=3 {
            let spilled = sort_bcftools_subset(chunk_size);
            assert_eq!(spilled.len(), in_memory.len());
            for (spilled, in_memory) in spilled.iter().zip(&in_memory) {
                assert_eq!(spilled.variant_start(), in_memory.variant_start());
                assert_eq!(spilled.alternate_bases(), in_memory.alternate_bases());
                assert_eq!(spilled.info(), in_memory.info());
                assert_eq!(spilled.samples(), in_memory.samples());
            }
        }
    }
}
