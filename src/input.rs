use anyhow::{Context, anyhow};
use noodles::vcf::variant::record_buf::samples::sample::Value;
use noodles::vcf::variant::record_buf::{
    AlternateBases, Info, RecordBuf, Samples, info::field::Value as InfoValue, samples::Keys,
};
use noodles::{bcf, vcf};
use std::io::{self, BufRead};
use std::path::Path;
use tracing;

use crate::conversion::{
    ConversionConfig, Ploidy, determine_ploidy, format_genotype, set_calls_without_reads_missing,
};
use crate::dtc::{Allele as DtcAllele, ReadError, Record as DtcRecord};
use crate::external_sort::{RecordExternalSorter, SortFormat, SortedRecordIter, place};
use crate::harmonize::complement;
use crate::panel_apply::{ABSENT_GENOTYPES_KEY, InputQcMeta};
use crate::reference::{ParBoundaries, ReferenceGenome, UCSC_HG19_CHRM_LENGTH, canonical_key};
use clap::ValueEnum;

#[derive(Debug, Clone, Copy, Eq, PartialEq, ValueEnum)]
pub enum InputFormat {
    /// Direct-to-consumer text output (23andMe, etc.)
    Dtc,
    /// Illumina GenomeStudio Genotyping ("GSGT") Final Report.
    GenomeStudio,
    /// Variant Call Format
    Vcf,
    /// Binary Call Format
    Bcf,
    /// Detect format automatically
    Auto,
}

impl InputFormat {
    /// Whether this format flows through the DTC conversion pipeline
    /// (record-oriented genotype text that needs build/sex inference and
    /// reference-based REF/ALT resolution). Both 23andMe-style DTC files and
    /// Illumina GenomeStudio Final Reports qualify.
    pub fn is_dtc_like(self) -> bool {
        matches!(self, Self::Dtc | Self::GenomeStudio)
    }

    /// By content under any compression, or else by file name. Other text is taken for an array.
    pub fn detect(path: &Path) -> Self {
        // An unreadable file is reported when it is opened for conversion.
        if let Ok(mut reader) = crate::smart_reader::open_input(path)
            && let Ok(start) = reader.fill_buf()
        {
            if start.starts_with(b"BCF") {
                return Self::Bcf;
            }
            if crate::genomestudio::looks_like_genome_studio(start) {
                return Self::GenomeStudio;
            }
            // A single `#` also starts the comments of array exports.
            if start.starts_with(b"##fileformat=VCF") {
                return Self::Vcf;
            }
        }
        let name = path.file_name().unwrap_or_default();
        let name = name.to_string_lossy().to_lowercase();
        match name.strip_suffix(".gz").unwrap_or(&name) {
            name if name.ends_with(".vcf") => Self::Vcf,
            name if name.ends_with(".bcf") => Self::Bcf,
            _ => Self::Dtc,
        }
    }
}

/// Trait for a source of genomic variants.
/// Yields `RecordBuf` (generic VCF record wrapper).
pub trait VariantSource {
    fn next_variant(
        &mut self,
        summary: &mut crate::ConversionSummary,
    ) -> Option<io::Result<RecordBuf>>;
}

impl<T: VariantSource + ?Sized> VariantSource for Box<T> {
    fn next_variant(
        &mut self,
        summary: &mut crate::ConversionSummary,
    ) -> Option<io::Result<RecordBuf>> {
        (**self).next_variant(summary)
    }
}

/// The genotypes of an array export.
pub struct ArrayFile {
    pub records: Vec<DtcRecord>,
    /// Lines that could not be read and were skipped.
    pub malformed: usize,
}

impl ArrayFile {
    pub fn read(path: &Path, format: InputFormat) -> anyhow::Result<Self> {
        let input = crate::smart_reader::open_input(path)
            .with_context(|| format!("failed to open input {}", path.display()))?;
        if !matches!(format, InputFormat::GenomeStudio) {
            return Self::collect(crate::dtc::Reader::new(input));
        }
        let reader = crate::genomestudio::Reader::new(input)
            .map_err(|e| anyhow!("failed to read GenomeStudio Final Report: {e}"))?;
        if let Some(n) = reader.num_samples()
            && n > 1
        {
            tracing::warn!(
                num_samples = n,
                "GenomeStudio report contains {n} samples; converting only the first. \
                 Split the report per-sample to convert the others.",
            );
        }
        Self::collect(reader)
    }

    fn collect<E: ReadError>(
        lines: impl Iterator<Item = Result<DtcRecord, E>>,
    ) -> anyhow::Result<Self> {
        let mut file = Self {
            records: Vec::new(),
            malformed: 0,
        };
        for line in lines {
            match line {
                Ok(record) => file.records.push(record),
                Err(e) if e.is_read_failure() => {
                    return Err(e).context("the input could not be read to its end");
                }
                Err(e) => {
                    file.malformed += 1;
                    tracing::warn!("failed to read input line: {e}");
                }
            }
        }
        Ok(file)
    }
}

/// Turns the genotypes of an array into records, sorted by contig and position.
pub struct DtcSource {
    records: std::vec::IntoIter<DtcRecord>,
    /// Handed to the summary with the first record.
    malformed: usize,
    reference: Option<ReferenceGenome>,
    config: ConversionConfig,
    /// Those of the array's own build.
    par_boundaries: ParBoundaries,
    header_keys: Keys,
    /// When true, per-sample [`crate::dtc::ArrayMetrics`] are emitted as the
    /// BAF/LRR/IGC/GTS FORMAT fields (GenomeStudio inputs). The key order here
    /// must match [`DtcSource::header_keys`] and the FORMAT lines in the header.
    emit_metrics: bool,
    inferred_strand: crate::source_ref::InferredStrand,
}

/// FORMAT field IDs for the GenomeStudio array metrics, in the order they are
/// written into each sample (after `GT`). Shared with the VCF header builder so
/// the declared FORMAT lines and the emitted values never drift apart.
pub const ARRAY_METRIC_KEYS: [&str; 4] = ["BAF", "LRR", "IGC", "GTS"];

impl DtcSource {
    /// Without a reference, as before lifting, REF is a placeholder `N`.
    pub fn new(
        mut file: ArrayFile,
        reference: Option<ReferenceGenome>,
        config: ConversionConfig,
        par_boundaries: ParBoundaries,
        inferred_strand: Option<crate::source_ref::InferredStrand>,
    ) -> Self {
        // GenomeStudio inputs carry per-sample array metrics; declare them as
        // FORMAT fields after GT. Other DTC inputs emit GT only.
        let emit_metrics = matches!(config.input_format, crate::input::InputFormat::GenomeStudio);
        let keys: Keys = if emit_metrics {
            std::iter::once("GT".to_string())
                .chain(ARRAY_METRIC_KEYS.iter().map(|s| s.to_string()))
                .collect()
        } else {
            vec![String::from("GT")].into_iter().collect()
        };

        file.records
            .sort_by_cached_key(|record| place(&record.chromosome, record.position));

        Self {
            records: file.records.into_iter(),
            malformed: file.malformed,
            reference,
            config,
            par_boundaries,
            header_keys: keys,
            emit_metrics,
            inferred_strand: inferred_strand.unwrap_or(crate::source_ref::InferredStrand::Forward),
        }
    }

    fn convert_record(
        &self,
        record: DtcRecord,
        summary: &mut crate::ConversionSummary,
    ) -> Option<RecordBuf> {
        let canonical_name = if let Some(ref r) = self.reference {
            if let Some(name) = r.resolve_contig_name(&record.chromosome) {
                name.to_string()
            } else {
                // Skipping unknown chromosome
                summary.unknown_chromosomes += 1;
                return None;
            }
        } else {
            // No reference to name the contig: ploidy and liftover still need a
            // vendor's 23 to read as X.
            canonical_key(&record.chromosome).into_owned()
        };

        let position = record.position;
        let Some(start) = usize::try_from(position)
            .ok()
            .and_then(noodles::core::Position::new)
        else {
            // Position 0 marks a probe with no place on the genome.
            summary.reference_failures += 1;
            return None;
        };

        // Arrays report mitochondrial positions on the revised Cambridge sequence.
        // Against UCSC hg19's older chrM they would be compared with, and written
        // at, the wrong bases.
        if canonical_key(&canonical_name) == "MT"
            && self
                .reference
                .as_ref()
                .and_then(|r| r.contig(&canonical_name))
                .is_some_and(|contig| contig.length == UCSC_HG19_CHRM_LENGTH)
        {
            summary.reference_failures += 1;
            return None;
        }

        // Use reference.base instead of get_context
        let reference_base = if let Some(ref r) = self.reference {
            match r.base(&canonical_name, position) {
                Ok(base) => base,
                Err(e) => {
                    summary.reference_failures += 1;
                    tracing::warn!(
                        "reference lookup failed for {}:{}: {}",
                        canonical_name,
                        position,
                        e
                    );
                    return None;
                }
            }
        } else {
            // No reference: use placeholder 'N'
            'N'
        };

        let mut allele_states = crate::dtc::parse_genotype(&record.genotype);
        if self.inferred_strand == crate::source_ref::InferredStrand::Reverse {
            for allele in &mut allele_states {
                if let DtcAllele::Base(bases) = allele {
                    *bases = bases.chars().rev().map(complement).collect();
                }
            }
        }

        // Biological Ploidy
        let ploidy = determine_ploidy(
            &canonical_name,
            position,
            self.config.sex.unwrap_or(crate::cli::Sex::Unknown),
            &self.par_boundaries,
        );

        // Normalize
        let normalized_alleles = match ploidy {
            Ploidy::Zero => {
                summary.missing_genotype_records += 1;
                return None;
            }
            Ploidy::Haploid => {
                let called: Vec<_> = allele_states
                    .into_iter()
                    .filter(|allele| *allele != DtcAllele::Missing)
                    .collect();
                match called.split_first() {
                    Some((first, rest)) if rest.iter().all(|a| a == first) => vec![first.clone()],
                    _ => vec![DtcAllele::Missing],
                }
            }
            Ploidy::Diploid => allele_states,
        };

        // `format_genotype` looks symbolic alleles up by these bare names.
        let mut alt_bases: Vec<String> = Vec::new();
        for allele in &normalized_alleles {
            let alt = match allele {
                DtcAllele::Base(base) if *base == reference_base.to_string() => continue,
                DtcAllele::Base(base) => base.as_str(),
                DtcAllele::Deletion => "DEL",
                DtcAllele::Insertion => "INS",
                DtcAllele::Missing => continue,
            };
            if !alt_bases.iter().any(|known| known == alt) {
                alt_bases.push(alt.to_string());
            }
        }

        if alt_bases.is_empty() && !self.config.include_reference_sites {
            summary.skipped_reference_sites += 1;
            return None;
        }

        let formatted_alts: Vec<String> = alt_bases
            .iter()
            .map(|alt| match alt.as_str() {
                "DEL" | "INS" => format!("<{alt}>"),
                _ => alt.clone(),
            })
            .collect();

        let ids = record
            .id
            .iter()
            .flat_map(|ids| ids.split(';'))
            .filter(|id| !id.is_empty())
            .map(str::to_string)
            .collect();
        let genotype_string = match format_genotype(&normalized_alleles, reference_base, &alt_bases)
        {
            Ok(s) => s,
            Err(e) => {
                summary.invalid_genotypes += 1;
                tracing::warn!("genotype formatting failed: {}", e);
                return None;
            }
        };

        // Genotype first, then the array metrics (when this is a GenomeStudio
        // source). Order must match `header_keys` / `ARRAY_METRIC_KEYS`.
        let mut sample_values: Vec<Option<Value>> = Vec::with_capacity(1 + ARRAY_METRIC_KEYS.len());
        sample_values.push(Some(Value::String(genotype_string)));
        if self.emit_metrics {
            let m = record.metrics.unwrap_or_default();
            sample_values.push(m.baf.map(Value::Float));
            sample_values.push(m.lrr.map(Value::Float));
            sample_values.push(m.gencall.map(Value::Float));
            sample_values.push(m.gentrain.map(Value::Float));
        }
        let samples = Samples::new(self.header_keys.clone(), vec![sample_values]);

        let mut info = Info::default();
        let has = |name: &str| alt_bases.iter().any(|alt| alt == name);
        let svtype = match (has("DEL"), has("INS")) {
            (true, true) => Some("COMPLEX"),
            (true, false) => Some("DEL"),
            (false, true) => Some("INS"),
            (false, false) => None,
        };
        if let Some(svtype) = svtype {
            info.insert("IMPRECISE".to_string(), Some(InfoValue::Flag));
            info.insert("SVTYPE".to_string(), Some(InfoValue::String(svtype.into())));
        }

        Some(
            RecordBuf::builder()
                .set_reference_sequence_name(canonical_name)
                .set_variant_start(start)
                .set_ids(ids)
                .set_reference_bases(reference_base.to_string())
                .set_alternate_bases(AlternateBases::from(formatted_alts))
                .set_info(info)
                .set_samples(samples)
                .build(),
        )
    }
}

impl VariantSource for DtcSource {
    fn next_variant(
        &mut self,
        summary: &mut crate::ConversionSummary,
    ) -> Option<io::Result<RecordBuf>> {
        summary.parse_errors += std::mem::take(&mut self.malformed);

        loop {
            let record = self.records.next()?;
            summary.total_records += 1;
            if let Some(record) = self.convert_record(record, summary) {
                return Some(Ok(record));
            }
        }
    }
}

// ============================================================================
// VCF and BCF
// ============================================================================

/// Names that records use and their header does not describe, in the order of their appearance.
#[derive(Default)]
pub struct Undescribed {
    pub filters: Vec<String>,
    pub contigs: Vec<String>,
}

impl Undescribed {
    fn add_from(&mut self, record: &RecordBuf, header: &vcf::Header) {
        // The latest name is the most likely one to come again.
        let add = |names: &mut Vec<String>, name: &str| {
            if !names.iter().rev().any(|known| known == name) {
                names.push(name.to_string());
            }
        };
        for filter in record.filters().as_ref() {
            if filter != "PASS" && !header.filters().contains_key(filter) {
                add(&mut self.filters, filter);
            }
        }
        let contig = record.reference_sequence_name();
        if !header.contigs().contains_key(contig) {
            add(&mut self.contigs, contig);
        }
    }
}

/// What was found while reading the records of a [`VariantFile`].
#[derive(Default)]
pub struct ReadCounts {
    /// Records that were skipped.
    pub malformed: usize,
    /// Records with a reference call that no read supports, which was read as missing.
    pub calls_without_reads: usize,
}

/// A VCF or BCF opened for one pass over its records.
pub struct VariantFile {
    header: vcf::Header,
    reader: VariantFileReader,
}

enum VariantFileReader {
    Vcf(vcf::io::Reader<Box<dyn BufRead + Send>>),
    Bcf(bcf::io::Reader<Box<dyn BufRead + Send>>),
}

impl VariantFile {
    pub fn open(path: &Path, format: InputFormat) -> anyhow::Result<Self> {
        let input = crate::smart_reader::open_input(path)
            .with_context(|| format!("failed to open input {}", path.display()))?;
        let mut reader = match format {
            InputFormat::Vcf => VariantFileReader::Vcf(vcf::io::Reader::new(input)),
            InputFormat::Bcf => VariantFileReader::Bcf(bcf::io::Reader::from(input)),
            other => anyhow::bail!("expected VCF or BCF input, got {other:?}"),
        };
        let header = match &mut reader {
            VariantFileReader::Vcf(reader) => reader.read_header(),
            VariantFileReader::Bcf(reader) => reader.read_header(),
        }
        .with_context(|| format!("failed to read the header of {}", path.display()))?;

        Ok(Self { header, reader })
    }

    pub fn header(&self) -> &vcf::Header {
        &self.header
    }

    /// The records as the file has them.
    pub fn records(&mut self) -> Box<dyn Iterator<Item = io::Result<RecordBuf>> + '_> {
        match &mut self.reader {
            VariantFileReader::Vcf(reader) => Box::new(reader.record_bufs(&self.header)),
            VariantFileReader::Bcf(reader) => Box::new(reader.record_bufs(&self.header)),
        }
    }

    /// Visit the records in file order until `visit` returns `false`.
    ///
    /// A malformed record is skipped, but is an error in a file that says it is complete: its site
    /// would count as homozygous reference. A failing read, such as a truncated file, is always an
    /// error, because the records after it are lost.
    pub fn for_each(
        mut self,
        mut visit: impl FnMut(RecordBuf) -> io::Result<bool>,
    ) -> io::Result<ReadCounts> {
        let is_complete = InputQcMeta::from_header(&self.header).absent_hom_ref;
        let gp = self.header.formats().get("GP");
        let has_phred_gp =
            gp.is_some_and(|gp| gp.description().to_ascii_lowercase().contains("phred"));
        let mut calls_without_reads = 0;
        let mut malformed = 0;
        for (number, result) in (1..).zip(self.records()) {
            match result {
                Ok(mut record) => {
                    let is_changed = set_calls_without_reads_missing(&mut record, has_phred_gp);
                    calls_without_reads += usize::from(is_changed);
                    if !visit(record)? {
                        break;
                    }
                }
                Err(e) if crate::dtc::is_truncating(&e) => return Err(e),
                Err(e) if is_complete => {
                    return Err(io::Error::other(format!(
                        "record {number} cannot be read ({e}). The header says ##{ABSENT_GENOTYPES_KEY}=HomRef, so its site would count as homozygous reference. Correct the record, or remove that header line."
                    )));
                }
                Err(e) => {
                    malformed += 1;
                    tracing::warn!("skipping malformed record: {}", e);
                }
            }
        }
        Ok(ReadCounts {
            malformed,
            calls_without_reads,
        })
    }
}

/// Adapter for reading VCF and BCF files, sorted by contig and position.
pub struct VariantFileSource {
    records: SortedRecordIter,
    pub undescribed: Undescribed,
    /// Whether there are gVCF blocks among the records.
    pub has_blocks: bool,
    /// Handed to the summary with the first record.
    counts: ReadCounts,
}

impl VariantFileSource {
    pub fn new(file: VariantFile) -> io::Result<Self> {
        let format = match file.reader {
            VariantFileReader::Vcf(..) => SortFormat::Vcf,
            VariantFileReader::Bcf(..) => SortFormat::Bcf,
        };
        let header = file.header.clone();
        let mut sorter = RecordExternalSorter::new(header.clone(), format);
        let mut undescribed = Undescribed::default();
        let mut has_blocks = false;

        let counts = file.for_each(|record| {
            undescribed.add_from(&record, &header);
            has_blocks |= crate::panel_apply::block_end(&record).is_some();
            sorter.push(record)?;
            Ok(true)
        })?;
        let records = sorter.finish()?;

        Ok(Self {
            records,
            undescribed,
            has_blocks,
            counts,
        })
    }
}

impl VariantSource for VariantFileSource {
    fn next_variant(
        &mut self,
        summary: &mut crate::ConversionSummary,
    ) -> Option<io::Result<RecordBuf>> {
        let counts = std::mem::take(&mut self.counts);
        summary.parse_errors += counts.malformed;
        summary.calls_without_reads += counts.calls_without_reads;
        let record = self.records.next()?;
        summary.total_records += 1;
        Some(record)
    }
}
