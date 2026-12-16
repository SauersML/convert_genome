//! Sorting of more records than fit in memory: sorted chunks go to disk and are merged.

use std::{
    cmp::{Ordering, Reverse},
    collections::{BinaryHeap, HashMap},
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
};

use noodles::vcf::variant::{RecordBuf, io::Write as VariantRecordWrite};
use noodles::{bcf, vcf};
use tempfile::NamedTempFile;

use crate::dtc::Record as DtcRecord;
use crate::input::natural_contig_order;
use crate::reference::{ReferenceGenome, canonical_key};

const RECORDBUF_CHUNK_SIZE: usize = 50_000;
const DTC_CHUNK_SIZE: usize = 500_000;

#[derive(Clone, Copy, Debug)]
pub enum SortFormat {
    Vcf,
    Bcf,
}

#[derive(Clone, Debug)]
pub enum RecordOrder {
    Reference(HashMap<String, usize>),
    Natural,
}

pub type DtcOrder = RecordOrder;

impl RecordOrder {
    pub fn from_reference(reference: &ReferenceGenome) -> Self {
        Self::Reference(reference.contig_index_map())
    }
}

/// The place of a record. Variants and fields are declared in the order they are compared.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum SortKey {
    Reference {
        index: usize,
        name: String,
        pos: u64,
    },
    Natural {
        order: u32,
        name: String,
        pos: u64,
    },
}

impl SortKey {
    fn natural(contig: &str, pos: u64) -> Self {
        let (order, name) = natural_contig_order(contig);
        Self::Natural { order, name, pos }
    }
}

type NextRecord<R> = Box<dyn FnMut() -> io::Result<Option<R>>>;

/// How one kind of record is ordered and kept on disk.
pub trait Spill {
    type Record;
    fn key(&self, record: &Self::Record) -> SortKey;
    fn write(&self, records: &[Self::Record], file: &mut File) -> io::Result<()>;
    fn open(&self, file: File) -> io::Result<NextRecord<Self::Record>>;
}

pub struct RecordSpill {
    header: vcf::Header,
    format: SortFormat,
    order: RecordOrder,
}

impl Spill for RecordSpill {
    type Record = RecordBuf;

    fn key(&self, record: &RecordBuf) -> SortKey {
        let contig = record.reference_sequence_name();
        let pos = record.variant_start().map_or(0, usize::from) as u64;
        match &self.order {
            RecordOrder::Reference(indices) if indices.contains_key(contig) => SortKey::Reference {
                index: indices[contig],
                name: String::new(),
                pos,
            },
            _ => SortKey::natural(contig, pos),
        }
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
                    crate::vcf_utils::write_bcf_record(&mut writer, &self.header, record)?;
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

pub struct DtcSpill {
    order: DtcOrder,
}

impl Spill for DtcSpill {
    type Record = DtcRecord;

    /// Raw names are looked up the way the reference's contigs are keyed, `chr1` as `1`.
    fn key(&self, record: &DtcRecord) -> SortKey {
        let contig = canonical_key(&record.chromosome);
        let pos = record.position;
        match &self.order {
            RecordOrder::Reference(indices) => {
                // Two input names can share a contig (23 and 25 are both X), so
                // the name only separates contigs the reference does not have.
                let (index, name) = match indices.get(contig.as_ref()) {
                    Some(index) => (*index, String::new()),
                    None => (usize::MAX, contig.into_owned()),
                };
                SortKey::Reference { index, name, pos }
            }
            RecordOrder::Natural => SortKey::natural(&contig, pos),
        }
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
    pub fn new(mut header: vcf::Header, format: SortFormat, order: RecordOrder) -> Self {
        // Spills are read back through the header text they were written with, which carries
        // no IDX; an input's IDX numbering would encode them under different keys.
        crate::vcf_utils::clear_dictionary_indices(&mut header);
        let kind = RecordSpill {
            header,
            format,
            order,
        };
        Self::with_chunk_size(kind, RECORDBUF_CHUNK_SIZE)
    }
}

impl ExternalSorter<DtcSpill> {
    pub fn new(order: DtcOrder) -> Self {
        Self::with_chunk_size(DtcSpill { order }, DTC_CHUNK_SIZE)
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
        let mut merge = MergeIter {
            kind: self.kind,
            readers: Vec::with_capacity(self.spills.len()),
            heap: BinaryHeap::new(),
        };
        for (index, spill) in self.spills.iter().enumerate() {
            merge.readers.push(merge.kind.open(spill.reopen()?)?);
            merge.advance(index)?;
        }
        Ok(SortedIter::External(merge))
    }

    fn sort_buffer(&mut self) {
        self.buffer
            .sort_by_cached_key(|record| self.kind.key(record));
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

/// Merges sorted spills, holding the next record of each.
pub struct MergeIter<S: Spill> {
    kind: S,
    readers: Vec<NextRecord<S::Record>>,
    heap: BinaryHeap<Reverse<HeapItem<S::Record>>>,
}

impl<S: Spill> MergeIter<S> {
    fn advance(&mut self, spill: usize) -> io::Result<()> {
        if let Some(record) = self.readers[spill]()? {
            let key = self.kind.key(&record);
            self.heap.push(Reverse(HeapItem { key, spill, record }));
        }
        Ok(())
    }
}

impl<S: Spill> Iterator for MergeIter<S> {
    type Item = io::Result<S::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let Reverse(item) = self.heap.pop()?;
        Some(self.advance(item.spill).map(|()| item.record))
    }
}

struct HeapItem<R> {
    key: SortKey,
    spill: usize,
    record: R,
}

impl<R> Ord for HeapItem<R> {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key.cmp(&other.key)
    }
}

impl<R> PartialOrd for HeapItem<R> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<R> PartialEq for HeapItem<R> {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key
    }
}

impl<R> Eq for HeapItem<R> {}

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
1\t100\t.\tC\tT\t.\tPASS\tAC=2;AN=2\tGT\t1/1
1\t200\t.\tA\tG\t.\t.\tAC=0;AN=2\tGT\t0/0
";

    fn sort_bcftools_subset(chunk_size: usize) -> Vec<vcf::variant::record_buf::RecordBuf> {
        let mut reader = vcf::io::Reader::new(BCFTOOLS_SUBSET_VCF.as_bytes());
        let header = reader.read_header().unwrap();
        let mut sorter =
            RecordExternalSorter::new(header.clone(), SortFormat::Bcf, RecordOrder::Natural);
        sorter.chunk_size = chunk_size;
        for record in reader.record_bufs(&header) {
            sorter.push(record.unwrap()).unwrap();
        }
        sorter.finish().unwrap().collect::<io::Result<_>>().unwrap()
    }

    #[test]
    fn bcf_spills_read_back_the_fields_of_a_bcftools_subset() {
        let in_memory = sort_bcftools_subset(RECORDBUF_CHUNK_SIZE);
        // Two records per chunk: three records make two BCF spills and a merge.
        let spilled = sort_bcftools_subset(2);

        let starts: Vec<_> = spilled
            .iter()
            .map(|record| record.variant_start().map(usize::from))
            .collect();
        assert_eq!(starts, [Some(100), Some(200), Some(300)]);
        assert_eq!(spilled.len(), in_memory.len());
        for (spilled, in_memory) in spilled.iter().zip(&in_memory) {
            assert_eq!(spilled.variant_start(), in_memory.variant_start());
            assert_eq!(spilled.info(), in_memory.info());
            assert_eq!(spilled.samples(), in_memory.samples());
        }
    }
}
