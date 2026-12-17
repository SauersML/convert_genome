use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail, ensure};
use noodles::core::Position;
use noodles::vcf::variant::record_buf::RecordBuf;
use rust_lapper::{Interval, Lapper};

use crate::ConversionSummary;
use crate::changed_sites::{ChangedSites, REFCHANGED_KEY};
use crate::conversion::set_genotypes_missing;
use crate::harmonize::complement;
use crate::input::VariantSource;
use crate::panel_apply::{block_end, is_unnamed, spelled_call};
use crate::reference::{RCRS_LENGTH, ReferenceError, ReferenceGenome, canonical_key};
use crate::source_ref::{cache_download, canonical_build};
use crate::vcf_utils::remap_sample_genotypes;

/// Represents the strand of a genomic region.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    fn from_char(c: char) -> Result<Self> {
        match c {
            '+' => Ok(Strand::Forward),
            '-' => Ok(Strand::Reverse),
            _ => Err(anyhow!("Invalid strand character: {}", c)),
        }
    }
}

/// Errors that can occur during liftover coordinate mapping.
/// These enable fail-closed behavior with explicit rejection reasons.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LiftoverError {
    /// No chain interval found for this position
    Unmapped,
    /// Multiple chain intervals found (ambiguous mapping)
    Ambiguous,
    /// Alleles are incompatible with target reference
    IncompatibleAlleles,
    /// Target contig not found in reference
    ContigNotFound,
    /// Indel/SV spans multiple chain intervals
    Straddled,
    /// A SNV that only fits the source's base on the other strand
    OtherStrand,
    /// A SNV without the source's base on either strand
    SourceMismatch,
    /// The target reference has no base at the lifted position
    ReferenceLookup,
}

impl From<ReferenceError> for LiftoverError {
    fn from(error: ReferenceError) -> Self {
        tracing::debug!(%error, "reference lookup failed in liftover");
        Self::ReferenceLookup
    }
}

/// A block of a chain: where its first base lies in both genomes.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ChainBlock {
    chain_id: u32,
    chain_score: u64,
    source_start: u64,
    dest_chrom: Arc<str>,
    /// Counted from the end of the contig when the strand is reverse.
    dest_start: u64,
    dest_strand: Strand,
    /// Length of the destination contig.
    dest_size: u64,
}

/// The chain that is being read.
struct OpenChain {
    source_contig: String,
    next: ChainBlock,
    /// Where the chain ends in source and destination.
    end: [u64; 2],
}

impl OpenChain {
    /// In a cut or damaged file, the blocks of a chain do not reach its end.
    fn close(self) -> Result<()> {
        ensure!(
            [self.next.source_start, self.next.dest_start] == self.end,
            "chain {} is incomplete",
            self.next.chain_id
        );
        Ok(())
    }
}

/// A block's place on the forward strand of the destination.
fn landing(block: &Interval<u64, ChainBlock>) -> Range<u64> {
    let start = block.val.dest_start;
    let end = start + (block.stop - block.start);
    match block.val.dest_strand {
        Strand::Forward => start..end,
        Strand::Reverse => block.val.dest_size - end..block.val.dest_size - start,
    }
}

/// A base that the two genomes read differently.
#[derive(Debug, Clone)]
pub(crate) struct ChangedBase {
    /// 0-based, in the source.
    pub(crate) position: u64,
    /// The contig in the target.
    pub(crate) contig: Arc<str>,
    /// 0-based, in the target.
    pub(crate) lifted: u64,
    /// The source's base, on the target's forward strand.
    pub(crate) old: u8,
    pub(crate) new: u8,
    pub(crate) chain_id: u32,
}

/// The parts that more than one of the `places` covers.
fn shared_parts(mut places: Vec<Range<u64>>) -> Lapper<u64, ()> {
    places.sort_unstable_by_key(|place| place.start);
    let mut reach = 0;
    let mut shared = Vec::new();
    for place in places {
        if place.start < reach {
            shared.push(Interval {
                start: place.start,
                stop: place.end.min(reach),
                val: (),
            });
        }
        reach = reach.max(place.end);
    }
    Lapper::new(shared)
}

fn is_chromosome(name: &str) -> bool {
    let key = canonical_key(name);
    matches!(key.as_ref(), "X" | "Y" | "MT")
        || key
            .parse()
            .is_ok_and(|number: u8| (1..=22).contains(&number))
}

/// A map of genomic intervals from Source to Destination.
///
/// In UCSC chain terminology:
/// - Source = Target (tName)
/// - Destination = Query (qName)
pub struct ChainMap {
    /// Source contig, with and without its `chr` prefix, to its blocks.
    map: HashMap<String, Arc<Lapper<u64, ChainBlock>>>,
    /// The parts of each destination contig that several parts of the source land on.
    shared: HashMap<Arc<str>, Lapper<u64, ()>>,
}

impl ChainMap {
    /// Load a chain file from a path.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path)?;
        let reader = BufReader::new(file);
        Self::from_reader(reader)
    }

    /// Parse chain file content.
    pub fn from_reader<R: BufRead>(reader: R) -> Result<Self> {
        let mut blocks: HashMap<String, Vec<Interval<u64, ChainBlock>>> = HashMap::new();
        let mut chain: Option<OpenChain> = None;

        for line in reader.lines() {
            let line = line?;
            let fields: Vec<&str> = line.split_whitespace().collect();
            match fields[..] {
                [] => {}
                [first, ..] if first.starts_with('#') => {}
                [
                    "chain",
                    score,
                    t_name,
                    _,
                    _,
                    t_start,
                    t_end,
                    q_name,
                    q_size,
                    q_strand,
                    q_start,
                    q_end,
                    id,
                    ..,
                ] => {
                    let next = ChainBlock {
                        chain_id: id.parse()?,
                        chain_score: score.parse()?,
                        source_start: t_start.parse()?,
                        dest_chrom: q_name.into(),
                        dest_start: q_start.parse()?,
                        dest_strand: Strand::from_char(q_strand.chars().next().unwrap())?,
                        dest_size: q_size.parse()?,
                    };
                    let opened = OpenChain {
                        source_contig: t_name.to_string(),
                        next,
                        end: [t_end.parse()?, q_end.parse()?],
                    };
                    if let Some(read) = chain.replace(opened) {
                        read.close()?;
                    }
                }
                ["chain", ..] => bail!("cannot read the chain line '{line}'"),
                // The length of a block, then the gaps to the next one in source and destination.
                [size, ref gaps @ ..] => {
                    let Some(OpenChain {
                        source_contig,
                        next,
                        ..
                    }) = &mut chain
                    else {
                        bail!("the line '{line}' belongs to no chain");
                    };
                    let size: u64 = size
                        .parse()
                        .with_context(|| format!("cannot read the line '{line}'"))?;
                    blocks
                        .entry(source_contig.clone())
                        .or_default()
                        .push(Interval {
                            start: next.source_start,
                            stop: next.source_start + size,
                            val: next.clone(),
                        });
                    next.source_start += size;
                    next.dest_start += size;
                    if let [source_gap, dest_gap, ..] = gaps {
                        next.source_start += source_gap.parse::<u64>()?;
                        next.dest_start += dest_gap.parse::<u64>()?;
                    }
                }
            }
        }

        if let Some(read) = chain {
            read.close()?;
        }

        let mut landings: HashMap<Arc<str>, Vec<Range<u64>>> = HashMap::new();
        for block in blocks.values().flatten() {
            let contig = Arc::clone(&block.val.dest_chrom);
            landings.entry(contig).or_default().push(landing(block));
        }
        let shared = landings
            .into_iter()
            .map(|(contig, places)| (contig, shared_parts(places)))
            .collect();

        let mut map = HashMap::new();
        for (contig, blocks) in blocks {
            let blocks = Arc::new(Lapper::new(blocks));
            let alias = match contig.strip_prefix("chr") {
                Some(bare) => bare.to_string(),
                None => format!("chr{contig}"),
            };
            map.insert(alias, Arc::clone(&blocks));
            map.insert(contig, blocks);
        }
        Ok(Self { map, shared })
    }

    /// Whether several parts of the source land on a 0-based position of the destination.
    pub(crate) fn is_shared(&self, contig: &str, position: u64) -> bool {
        let shared = self.shared.get(contig);
        shared.is_some_and(|parts| parts.find(position, position + 1).next().is_some())
    }

    /// The block that lifts a 0-based position of the source.
    ///
    /// Of overlapping chains the one with the highest score counts; a tie is ambiguous.
    fn block_at(&self, chrom: &str, pos: u64) -> Result<&ChainBlock, LiftoverError> {
        let blocks = self.blocks(chrom).ok_or(LiftoverError::Unmapped)?;
        let mut best: Option<&ChainBlock> = None;
        let mut tied = false;
        for Interval { val: hit, .. } in blocks.find(pos, pos + 1) {
            match best.map(|best| (hit.chain_score.cmp(&best.chain_score), best.chain_id)) {
                None | Some((Ordering::Greater, _)) => {
                    best = Some(hit);
                    tied = false;
                }
                Some((Ordering::Equal, id)) if id != hit.chain_id => tied = true,
                Some(_) => {}
            }
        }
        let block = best.ok_or(LiftoverError::Unmapped)?;
        if tied {
            return Err(LiftoverError::Ambiguous);
        }
        Ok(block)
    }

    /// Lift a single coordinate (0-based) from source to destination.
    pub fn lift(&self, chrom: &str, pos: u64) -> Result<(String, u64, Strand), LiftoverError> {
        let block = self.block_at(chrom, pos)?;
        let dest_pos = block.dest_start + (pos - block.source_start);
        let dest_pos = match block.dest_strand {
            Strand::Forward => dest_pos,
            Strand::Reverse => block
                .dest_size
                .checked_sub(1 + dest_pos)
                .ok_or(LiftoverError::Unmapped)?,
        };
        Ok((block.dest_chrom.to_string(), dest_pos, block.dest_strand))
    }

    /// The bases of a chromosome that the target genome reads differently, in order.
    ///
    /// Without those that share their place in the target with another part of the source.
    pub(crate) fn changed_bases(
        &self,
        chrom: &str,
        source: &ReferenceGenome,
        target: &ReferenceGenome,
    ) -> Result<Vec<ChangedBase>, ReferenceError> {
        const STEP: u64 = 1 << 20;
        let (true, Some(blocks)) = (is_chromosome(chrom), self.blocks(chrom)) else {
            return Ok(Vec::new());
        };
        let mut taken: HashMap<&str, Vec<Interval<u64, ()>>> = HashMap::new();
        for (name, blocks) in &self.map {
            // Each contig is here under two names, and one of them starts with `chr`.
            if name.starts_with("chr") && is_chromosome(name) {
                for block in blocks.iter() {
                    let place = landing(block);
                    taken
                        .entry(&block.val.dest_chrom)
                        .or_default()
                        .push(Interval {
                            start: place.start,
                            stop: place.end,
                            val: (),
                        });
                }
            }
        }
        let taken: HashMap<&str, Lapper<u64, ()>> = taken
            .into_iter()
            .map(|(contig, places)| (contig, Lapper::new(places)))
            .collect();

        let mut changed = Vec::new();
        for block in blocks.iter() {
            let contig = &block.val.dest_chrom;
            if !is_chromosome(contig) || target.contig(contig).is_none() {
                continue;
            }
            let place = landing(block);
            let is_reverse = block.val.dest_strand == Strand::Reverse;
            for start in (block.start..block.stop).step_by(STEP as usize) {
                let len = STEP.min(block.stop - start);
                let offset = start - block.start;
                let mut old = source.bases(chrom, start, len)?;
                let first = if is_reverse {
                    old.reverse();
                    for base in &mut old {
                        *base = complement(char::from(*base)) as u8;
                    }
                    place.end - offset - len
                } else {
                    place.start + offset
                };
                let new = target.bases(contig, first, len)?;
                for (at, (old, new)) in (0..len).zip(old.into_iter().zip(new)) {
                    if old == new || !b"ACGT".contains(&old) || !b"ACGT".contains(&new) {
                        continue;
                    }
                    let lifted = first + at;
                    let position = start + if is_reverse { len - 1 - at } else { at };
                    let best = self.lift(chrom, position);
                    let is_best = best.is_ok_and(|(to, at, _)| to == **contig && at == lifted);
                    if is_best && taken[&**contig].find(lifted, lifted + 1).count() == 1 {
                        changed.push(ChangedBase {
                            position,
                            contig: Arc::clone(contig),
                            lifted,
                            old,
                            new,
                            chain_id: block.val.chain_id,
                        });
                    }
                }
            }
        }
        changed.sort_unstable_by_key(|base| base.position);
        Ok(changed)
    }

    /// Chain blocks of a source contig, under any of its names.
    fn blocks(&self, chrom: &str) -> Option<&Lapper<u64, ChainBlock>> {
        let named = self.map.get(chrom);
        let blocks = named.or_else(|| match canonical_key(chrom).as_ref() {
            "MT" => self.map.get("chrM"),
            key => self.map.get(key),
        });
        blocks.map(|blocks| &**blocks)
    }
}

/// Registry for managing chain files.
pub struct ChainRegistry {
    cache_dir: PathBuf,
}

impl ChainRegistry {
    pub fn new() -> Result<Self> {
        let dirs = directories::ProjectDirs::from("com", "convert_genome", "convert_genome")
            .ok_or_else(|| anyhow!("Failed to determine cache directory"))?;
        let cache_dir = dirs.cache_dir().join("chains");
        std::fs::create_dir_all(&cache_dir)?;
        Ok(Self { cache_dir })
    }

    /// Load the UCSC chain between two builds, named in any way `canonical_build` knows.
    pub fn get_chain(&self, source: &str, target: &str) -> Result<ChainMap> {
        let (from, filename) = match (canonical_build(source), canonical_build(target)) {
            (Some("GRCh37"), Some("GRCh38")) => ("hg19", "hg19ToHg38.over.chain"),
            (Some("GRCh38"), Some("GRCh37")) => ("hg38", "hg38ToHg19.over.chain"),
            (Some("NCBI36"), Some("GRCh38")) => ("hg18", "hg18ToHg38.over.chain"),
            _ => bail!("Unsupported liftover pair: {} -> {}", source, target),
        };

        let cache_path = self.cache_dir.join(filename);
        let url =
            format!("https://hgdownload.soe.ucsc.edu/goldenPath/{from}/liftOver/{filename}.gz");
        cache_download(&url, &cache_path)?;

        tracing::info!("Loading chain file: {}", cache_path.display());
        let load = || {
            let chain = ChainMap::load(&cache_path)?;
            // A file that is cut between two chains.
            for chrom in (1..=22).map(|n| n.to_string()).chain(["X".into(), "Y".into()]) {
                ensure!(chain.blocks(&chrom).is_some(), "chromosome {chrom} is missing");
            }
            Ok(chain)
        };
        load().with_context(|| {
            format!(
                "cannot use the chain file {}; once it is deleted, the next run downloads it again",
                cache_path.display()
            )
        })
    }
}

/// A lifted record, with its chain if other parts of the source land on its place too. A chain
/// covers each place only once, so records there with the same chain are from the same place.
pub(crate) type Lifted = (RecordBuf, Option<u32>);

/// Contig, position and REF.
type Site = (String, Option<Position>, String);

/// The records of a site that several places of the source lift to, by the chain of each.
///
/// A place without a called allele says nothing. The others have to agree: then one of them is
/// written, and otherwise the site has no call.
fn settle(mut places: BTreeMap<u32, Vec<RecordBuf>>, contradictory: &mut usize) -> Vec<RecordBuf> {
    let is_called = |lines: &Vec<RecordBuf>| {
        let mut alleles = lines.iter().flat_map(spelled_call);
        alleles.any(|allele| allele.is_some())
    };
    if places.values().any(is_called) {
        places.retain(|_, lines| is_called(lines));
    }
    let said: BTreeSet<BTreeSet<_>> = places
        .values()
        .map(|lines| lines.iter().map(spelled_call).collect())
        .collect();
    let mut places: Vec<_> = places.into_values().collect();
    if said.len() == 1 {
        return places.swap_remove(0);
    }
    *contradictory += 1;
    // A record without an ALT may be left out later, as a reference call.
    let names_alt = |record: &RecordBuf| !record.alternate_bases().as_ref().is_empty();
    let chosen = places.iter().position(|lines| lines.iter().any(names_alt));
    let mut lines = places.swap_remove(chosen.unwrap_or(0));
    for record in &mut lines {
        set_genotypes_missing(record, |_| true);
    }
    lines
}

/// Adapter that lifts variants from Source to Target.
pub struct LiftoverAdapter<S> {
    source: S,
    chain: Arc<ChainMap>,
    target_reference: ReferenceGenome,
    /// The length of the mitochondrial sequence that the input is numbered on. If it is not known,
    /// mitochondrial records are not lifted.
    mitochondrion_length: Option<u64>,
    source_reference: Option<ReferenceGenome>,
    changed_sites: Option<ChangedSites>,
    /// The records of sites that several parts of the source land on, by chain. They wait for the
    /// end of the input.
    shared: BTreeMap<Site, BTreeMap<u32, Vec<RecordBuf>>>,
    /// What is still to be given of one such site.
    settled: std::vec::IntoIter<RecordBuf>,
}

impl<S> LiftoverAdapter<S> {
    pub fn new(
        source: S,
        chain: Arc<ChainMap>,
        target_reference: ReferenceGenome,
        mitochondrion_length: Option<u64>,
    ) -> Self {
        Self {
            source,
            chain,
            target_reference,
            mitochondrion_length,
            source_reference: None,
            changed_sites: None,
            shared: BTreeMap::new(),
            settled: Vec::new().into_iter(),
        }
    }

    /// Drop the SNVs that do not fit the genome of their own build.
    pub fn with_source_reference(mut self, source_reference: ReferenceGenome) -> Self {
        self.source_reference = Some(source_reference);
        self
    }

    /// Also give records for the sites in `changed_sites` that the input leaves out.
    pub fn with_changed_sites(mut self, changed_sites: ChangedSites) -> Self {
        self.changed_sites = Some(changed_sites);
        self
    }

    /// Whether a mitochondrial position needs no lifting.
    ///
    /// GRCh37 and GRCh38 share the revised Cambridge sequence, but UCSC's hg19 chain starts from
    /// the older sequence hg19 calls `chrM`, and would shift it. A contig named `MT` is the
    /// revised sequence by convention.
    fn is_shared_mitochondrion(&self, chrom: &str) -> bool {
        canonical_key(chrom) == "MT"
            && (self.mitochondrion_length == Some(RCRS_LENGTH) || !chrom.ends_with(['M', 'm']))
            && self
                .target_reference
                .contig(chrom)
                .is_some_and(|contig| contig.length == RCRS_LENGTH)
    }

    /// Lift `len` bases from the 0-based `start`: the target contig, leftmost position and strand.
    fn lift_span(
        &self,
        chrom: &str,
        start: u64,
        len: u64,
    ) -> Result<(String, u64, Strand), LiftoverError> {
        if self.is_shared_mitochondrion(chrom) {
            return Ok((chrom.to_string(), start, Strand::Forward));
        }

        let (contig, first, strand) = self.chain.lift(chrom, start)?;
        if len == 1 {
            return Ok((contig, first, strand));
        }

        let (last_contig, last, last_strand) =
            self.chain.lift(chrom, start + len - 1).map_err(|error| {
                tracing::debug!(?error, "end of the reference allele does not lift");
                LiftoverError::Straddled
            })?;
        let span = match strand {
            Strand::Forward => last.checked_sub(first),
            Strand::Reverse => first.checked_sub(last),
        };
        if contig != last_contig || strand != last_strand || span != Some(len - 1) {
            return Err(LiftoverError::Straddled);
        }
        Ok((contig, first.min(last), strand))
    }

    /// Whether one of a SNV's alleles is the source's base, where there is one to compare with.
    ///
    /// REF always fits the target once it is lifted, so a wrong strand cannot be seen later. A
    /// record without an ALT would even become a homozygote of the wrong base.
    fn check_source(
        &self,
        record: &RecordBuf,
        summary: &mut ConversionSummary,
    ) -> Result<(), LiftoverError> {
        let chrom = record.reference_sequence_name();
        let (Some(reference), Some(start)) = (&self.source_reference, record.variant_start())
        else {
            return Ok(());
        };
        let single = |allele: &str| match allele.to_ascii_uppercase().as_bytes() {
            [base] if b"ACGT".contains(base) => Some(char::from(*base)),
            _ => None,
        };
        let alts = record.alternate_bases().as_ref().iter().map(String::as_str);
        let alleles: Option<Vec<char>> = std::iter::once(record.reference_bases())
            .chain(alts.filter(|alt| !is_unnamed(alt) && *alt != "*"))
            .map(single)
            .collect();
        let Some(alleles) = alleles.filter(|_| block_end(record).is_none()) else {
            return Ok(());
        };
        let base = match reference.base(chrom, usize::from(start) as u64) {
            Ok(base) if "ACGT".contains(base) && !self.is_shared_mitochondrion(chrom) => base,
            Ok(_)
            | Err(
                ReferenceError::UnknownContig { .. } | ReferenceError::PositionOutOfBounds { .. },
            ) => return Ok(()),
            Err(error) => return Err(error.into()),
        };
        summary.liftover_snvs_checked += 1;
        if alleles.contains(&base) {
            Ok(())
        } else if alleles.contains(&complement(base)) {
            Err(LiftoverError::OtherStrand)
        } else {
            Err(LiftoverError::SourceMismatch)
        }
    }

    fn lift_record(&self, mut record: RecordBuf) -> Result<Lifted, LiftoverError> {
        // Alleles in index order: REF, then the ALTs.
        let mut alleles: Vec<String> = std::iter::once(record.reference_bases())
            .chain(record.alternate_bases().as_ref().iter().map(String::as_str))
            .map(str::to_ascii_uppercase)
            .collect();
        let is_sequence = |a: &String| a.bytes().all(|b| b.is_ascii_uppercase() || b == b'*');
        let is_block = block_end(&record).is_some();
        let has_place = |a: &String| is_unnamed(a) || (!a.is_empty() && is_sequence(a));
        if is_block || !alleles.iter().all(has_place) {
            // Blocks, symbolic alleles and breakends name a second position, which is not lifted.
            return Err(LiftoverError::Straddled);
        }

        // VCF positions are 1-based, chain positions 0-based.
        let start = record.variant_start().ok_or(LiftoverError::Unmapped)?;
        let source_contig = record.reference_sequence_name().to_string();
        let source_start = usize::from(start) as u64 - 1;
        let ref_len = alleles[0].len() as u64;
        let (contig, lifted, strand) = self.lift_span(&source_contig, source_start, ref_len)?;
        let mut position = lifted + 1;
        let target_contig = self
            .target_reference
            .resolve_contig_name(&contig)
            .ok_or(LiftoverError::ContigNotFound)?
            .to_string();

        if strand == Strand::Reverse {
            for allele in alleles.iter_mut().filter(|a| !is_unnamed(a)) {
                *allele = allele.chars().rev().map(complement).collect();
            }
        }

        if alleles[0] == "N" {
            self.resolve_placeholder(&mut record, &mut alleles, &target_contig, position)?;
        } else {
            self.match_reference(
                &mut record,
                &mut alleles,
                &target_contig,
                &mut position,
                strand,
            )?;
            // Where the builds differ in length, the target may have the inserted bases already,
            // or lack the deleted ones.
            let named = alleles[1..].iter().filter(|a| !is_unnamed(a));
            for alt in named.filter(|a| a.len() != alleles[0].len()) {
                let (first, last) = self.indel_reach(&alleles[0], alt, &target_contig, position);
                let lifts_to = |target: u64| {
                    let source = match strand {
                        Strand::Forward => (source_start + target).checked_sub(lifted),
                        Strand::Reverse => {
                            (source_start + ref_len + lifted).checked_sub(target + 1)
                        }
                    };
                    let place = (contig.clone(), target, strand);
                    source.is_some_and(|at| self.lift_span(&source_contig, at, 1) == Ok(place))
                };
                if first == 0 || !lifts_to(first - 1) || !lifts_to(last - 1) {
                    return Err(LiftoverError::Straddled);
                }
            }
        }

        let start = usize::try_from(position)
            .ok()
            .and_then(Position::new)
            .ok_or(LiftoverError::Unmapped)?;
        let is_shared = self.chain.is_shared(&contig, position - 1);
        let block = is_shared.then(|| self.chain.block_at(&source_contig, source_start));
        let chain_id = block.and_then(Result::ok).map(|block| block.chain_id);
        *record.reference_sequence_name_mut() = target_contig;
        *record.variant_start_mut() = Some(start);
        *record.reference_bases_mut() = alleles.remove(0);
        *record.alternate_bases_mut() = alleles.into();
        Ok((record, chain_id))
    }

    /// Lift a record of the input, or count why it is dropped.
    fn lift_input(
        &mut self,
        mut record: RecordBuf,
        summary: &mut ConversionSummary,
    ) -> io::Result<Option<Lifted>> {
        // An earlier lifting added it. Now the input has it.
        record.info_mut().as_mut().shift_remove(REFCHANGED_KEY);
        let chrom = record.reference_sequence_name().to_string();
        if self.mitochondrion_length.is_none() && canonical_key(&chrom) == "MT" {
            summary.liftover_ambiguous += 1;
            return Ok(None);
        }
        let start = record.variant_start().map(usize::from);
        let is_one_base = record.reference_bases().len() == 1;
        if !self.is_shared_mitochondrion(&chrom)
            && let Some(changed_sites) = &mut self.changed_sites
        {
            changed_sites
                .read(&record, &self.chain, &self.target_reference)
                .map_err(io::Error::other)?;
        }

        let fits = self.check_source(&record, summary);
        let error = match fits.and_then(|()| self.lift_record(record)) {
            Ok(lifted) => {
                if let (Some(changed_sites), Some(start)) = (&mut self.changed_sites, start)
                    && is_one_base
                {
                    changed_sites.lifted(&chrom, start as u64 - 1);
                }
                return Ok(Some(lifted));
            }
            Err(error) => error,
        };
        tracing::debug!(%chrom, ?start, ?error, "dropping a record that does not lift");
        let count = match error {
            LiftoverError::Unmapped => &mut summary.liftover_unmapped,
            LiftoverError::Ambiguous => &mut summary.liftover_ambiguous,
            LiftoverError::IncompatibleAlleles => &mut summary.liftover_incompatible,
            LiftoverError::ContigNotFound => &mut summary.liftover_contig_missing,
            LiftoverError::Straddled => &mut summary.liftover_straddled,
            LiftoverError::OtherStrand => &mut summary.liftover_other_strand,
            LiftoverError::SourceMismatch => &mut summary.liftover_source_mismatch,
            LiftoverError::ReferenceLookup => &mut summary.reference_failures,
        };
        *count += 1;
        Ok(None)
    }

    /// Array input: REF is a placeholder and every called allele is an ALT. The target base becomes
    /// REF, and a called allele equal to it becomes index 0.
    fn resolve_placeholder(
        &self,
        record: &mut RecordBuf,
        alleles: &mut Vec<String>,
        contig: &str,
        position: u64,
    ) -> Result<(), LiftoverError> {
        let mut resolved = vec![self.target_reference.base(contig, position)?.to_string()];
        let mut mapping = HashMap::from([(0, 0)]);
        for (old_index, allele) in alleles.iter().enumerate().skip(1) {
            let new_index = match resolved.iter().position(|known| known == allele) {
                Some(index) => index,
                None => {
                    resolved.push(allele.clone());
                    resolved.len() - 1
                }
            };
            mapping.insert(old_index, new_index);
        }
        *alleles = resolved;
        *record.samples_mut() = remap_sample_genotypes(record.samples(), &mapping);
        Ok(())
    }

    /// VCF input: REF has to be what the target reference reads at the lifted position.
    ///
    /// A SNV whose ALT is the target base swaps the two. An indel cannot be swapped by its bases
    /// alone: a deletion's ALT is its anchor base, which matches the reference at every site.
    fn match_reference(
        &self,
        record: &mut RecordBuf,
        alleles: &mut Vec<String>,
        contig: &str,
        position: &mut u64,
        strand: Strand,
    ) -> Result<(), LiftoverError> {
        let is_snv = alleles.iter().all(|a| a.len() == 1 || is_unnamed(a));

        if self.reads_as(contig, *position, &alleles[0])? {
            if strand == Strand::Reverse && !is_snv {
                self.left_align(alleles, contig, position)?;
            }
            return Ok(());
        }

        let target_base = self.target_reference.base(contig, *position)?.to_string();
        // A record that names no ALT only knows the old base, which is an ALT now.
        if is_snv && target_base != "N" && alleles[1..].iter().all(|a| is_unnamed(a)) {
            alleles.push(target_base.clone());
        }
        let swapped = alleles.iter().position(|allele| *allele == target_base);
        let (true, Some(new_ref)) = (is_snv, swapped) else {
            return Err(LiftoverError::IncompatibleAlleles);
        };

        // The target base moves to the front; the old REF and the other ALTs follow in order.
        let allele = alleles.remove(new_ref);
        alleles.insert(0, allele);
        let mapping = (0..alleles.len())
            .map(|old_index| {
                let new_index = match old_index.cmp(&new_ref) {
                    Ordering::Less => old_index + 1,
                    Ordering::Equal => 0,
                    Ordering::Greater => old_index,
                };
                (old_index, new_index)
            })
            .collect();
        *record.samples_mut() = remap_sample_genotypes(record.samples(), &mapping);
        Ok(())
    }

    /// The 1-based target positions right before and after an indel and all places in a repeat
    /// where it would mean the same.
    fn indel_reach(&self, reference: &str, alt: &str, contig: &str, position: u64) -> (u64, u64) {
        let (reference, alt) = (reference.as_bytes(), alt.as_bytes());
        let shorter = reference.len().min(alt.len());
        let prefix = (0..shorter).take_while(|&i| reference[i] == alt[i]).count();
        let suffix = (1..=shorter - prefix)
            .take_while(|&i| reference[reference.len() - i] == alt[alt.len() - i])
            .count();
        if prefix + suffix < shorter {
            // More than an insertion or a deletion.
            return (position, position + reference.len() as u64);
        }
        let longer = if reference.len() > alt.len() {
            reference
        } else {
            alt
        };
        let moved = &longer[prefix..longer.len() - suffix];
        let reads = |at: u64, base: u8| {
            let known = self.target_reference.base(contig, at);
            known.is_ok_and(|known| known == char::from(base))
        };
        let mut last = position + prefix as u64;
        let mut first = last - 1;
        for base in moved.iter().cycle() {
            if !reads(last, *base) {
                break;
            }
            last += 1;
        }
        for base in moved.iter().rev().cycle() {
            if !reads(first, *base) {
                break;
            }
            first -= 1;
        }
        (first, last)
    }

    /// Whether the target reference reads `bases` from the 1-based `position`.
    fn reads_as(&self, contig: &str, position: u64, bases: &str) -> Result<bool, LiftoverError> {
        for (target_position, base) in (position..).zip(bases.chars()) {
            if self.target_reference.base(contig, target_position)? != base {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Give a reverse-complemented indel its anchor base back, in the leftmost equivalent place.
    ///
    /// VCF indels start with a base all alleles share; after reverse-complementing, that base is
    /// at the end.
    fn left_align(
        &self,
        alleles: &mut [String],
        contig: &str,
        position: &mut u64,
    ) -> Result<(), LiftoverError> {
        if alleles.len() < 2 {
            return Ok(());
        }
        // None has a leftmost place: an ALT equal to REF, the overlapping-deletion allele, and a
        // gVCF's unnamed one.
        if alleles[1..]
            .iter()
            .any(|a| *a == alleles[0] || a == "*" || is_unnamed(a))
        {
            return Err(LiftoverError::IncompatibleAlleles);
        }
        loop {
            let last = alleles[0].chars().last();
            if alleles.iter().any(|a| a.chars().last() != last) {
                break;
            }
            for allele in alleles.iter_mut() {
                allele.pop();
            }
            if alleles.iter().any(String::is_empty) {
                *position -= 1;
                let anchor = self.target_reference.base(contig, *position)?;
                for allele in alleles.iter_mut() {
                    allele.insert(0, anchor);
                }
            }
        }
        while alleles.iter().all(|a| a.len() > 1)
            && alleles.iter().all(|a| a[..1] == alleles[0][..1])
        {
            for allele in alleles.iter_mut() {
                allele.remove(0);
            }
            *position += 1;
        }
        Ok(())
    }
}

impl<S: VariantSource> VariantSource for LiftoverAdapter<S> {
    fn next_variant(&mut self, summary: &mut ConversionSummary) -> Option<io::Result<RecordBuf>> {
        loop {
            let lifted = match self.source.next_variant(summary) {
                Some(Ok(record)) => match self.lift_input(record, summary) {
                    Ok(Some(lifted)) => Some(lifted),
                    Ok(None) => continue,
                    Err(e) => return Some(Err(e)),
                },
                Some(Err(e)) => return Some(Err(e)),
                None => {
                    let changed_sites = self.changed_sites.as_mut();
                    changed_sites
                        .and_then(|sites| sites.next_record(&self.chain, &self.target_reference))
                }
            };
            match lifted {
                Some((record, None)) => return Some(Ok(record)),
                Some((record, Some(chain_id))) => {
                    let site = (
                        record.reference_sequence_name().to_string(),
                        record.variant_start(),
                        record.reference_bases().to_string(),
                    );
                    let places = self.shared.entry(site).or_default();
                    places.entry(chain_id).or_default().push(record);
                }
                None => {
                    if let Some(record) = self.settled.next() {
                        return Some(Ok(record));
                    }
                    let (_, places) = self.shared.pop_first()?;
                    let settled = settle(places, &mut summary.liftover_contradictory);
                    self.settled = settled.into_iter();
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use tempfile::TempDir;

    #[test]
    fn a_cut_or_damaged_chain_file_is_an_error() {
        const FIRST: &str = "chain 100 chr1 1000 + 0 100 chr1 1000 + 200 310 1\n40 0 10\n60\n\n";
        const SECOND: &str = "chain 90 chr2 1000 + 0 50 chr2 1000 + 0 50 2\n50\n";
        let error = |content: String| {
            let read = ChainMap::from_reader(content.as_bytes());
            read.err().map(|error| error.to_string())
        };
        assert_eq!(error(format!("{FIRST}{SECOND}")), None);
        for (content, message) in [
            (format!("{FIRST}chain 12 not a number\n"), "cannot read"),
            // Without the check, the second chain's blocks would be added to the first.
            (format!("{FIRST}chain 90 chr2\n50\n"), "cannot read"),
            (FIRST.replace("60\n", "") + SECOND, "chain 1 is incomplete"),
            (FIRST.replace("60\n", "6"), "chain 1 is incomplete"),
            (FIRST.replace("40 0 10", "40 0 1"), "chain 1 is incomplete"),
            (FIRST.replace("60\n", "6?\n"), "cannot read"),
            ("50\n".to_string(), "belongs to no chain"),
        ] {
            let error = error(content.clone()).unwrap_or_default();
            assert!(error.contains(message), "{content}: {error}");
        }
    }

    #[test]
    fn a_position_lifts_over_its_best_chain() {
        let forward = "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n100\n\n";
        let reverse = "chain 100 chr1 1000 + 100 200 chr1 1000 - 100 200 1\n100\n\n";
        let weaker = "chain 90 chr1 1000 + 100 200 chr2 1000 + 400 500 2\n100\n\n";
        let equal = "chain 100 chr1 1000 + 100 200 chr2 1000 + 400 500 2\n100\n\n";
        let (unmapped, ambiguous) = (LiftoverError::Unmapped, LiftoverError::Ambiguous);
        for (chains, contig, position, expected) in [
            ([forward, ""], "chr1", 100, Ok((200, Strand::Forward))),
            ([forward, ""], "chr1", 150, Ok((250, Strand::Forward))),
            ([forward, ""], "chr1", 50, Err(unmapped.clone())),
            ([forward, ""], "chr99", 150, Err(unmapped)),
            // The reverse strand counts from the end of the contig.
            ([reverse, ""], "chr1", 100, Ok((899, Strand::Reverse))),
            ([reverse, ""], "chr1", 199, Ok((800, Strand::Reverse))),
            ([forward, weaker], "chr1", 150, Ok((250, Strand::Forward))),
            ([forward, equal], "chr1", 150, Err(ambiguous)),
        ] {
            let chain = ChainMap::from_reader(chains.concat().as_bytes()).unwrap();
            let expected = expected.map(|(place, strand)| ("chr1".to_string(), place, strand));
            assert_eq!(
                chain.lift(contig, position),
                expected,
                "{chains:?} {position}"
            );
        }
    }

    /// A source that yields one record.
    struct OneRecord(Option<RecordBuf>);

    impl VariantSource for OneRecord {
        fn next_variant(
            &mut self,
            summary: &mut crate::ConversionSummary,
        ) -> Option<io::Result<RecordBuf>> {
            let record = self.0.take()?;
            summary.total_records += 1;
            Some(Ok(record))
        }
    }

    const TARGET: &str = "ACGTTTGACCATGCATGGAC";
    const SAME_STRAND: &str = "chain 1000 chr1 20 + 0 20 chr1 20 + 0 20 1\n20\n";
    /// The source contig is the reverse complement of the target contig.
    const INVERTED: &str = "chain 1000 chr1 20 + 0 20 chr1 20 - 0 20 1\n20\n";

    /// Lift one record, with the genotype typed as the VCF reader types it, and describe the
    /// result as `contig:position REF>ALTs GT`.
    fn lift_one(
        chain: &str,
        target: (&str, &str),
        mitochondrion_length: u64,
        (contig, position): (&str, usize),
        (reference, alts): (&str, &[&str]),
        genotype: &str,
    ) -> Result<String, Box<crate::ConversionSummary>> {
        use noodles::vcf::variant::record_buf::{Samples, samples::sample::Value};

        let dir = TempDir::new().unwrap();
        let fasta = dir.path().join("target.fa");
        std::fs::write(&fasta, format!(">{}\n{}\n", target.0, target.1)).unwrap();

        let alts: Vec<String> = alts.iter().map(|a| a.to_string()).collect();
        let record = RecordBuf::builder()
            .set_reference_sequence_name(contig)
            .set_variant_start(Position::new(position).unwrap())
            .set_reference_bases(reference)
            .set_alternate_bases(alts.into())
            .set_samples(Samples::new(
                [String::from("GT")].into_iter().collect(),
                vec![vec![Some(Value::Genotype(genotype.parse().unwrap()))]],
            ))
            .build();

        let mut adapter = LiftoverAdapter::new(
            OneRecord(Some(record)),
            Arc::new(ChainMap::from_reader(chain.as_bytes()).unwrap()),
            ReferenceGenome::open(&fasta, None).unwrap(),
            Some(mitochondrion_length),
        );
        let mut summary = crate::ConversionSummary::default();
        let Some(lifted) = adapter.next_variant(&mut summary) else {
            return Err(Box::new(summary));
        };
        let lifted = lifted.unwrap();
        let sample = lifted.samples().values().next().unwrap();
        let Some(Some(Value::Genotype(genotype))) = sample.values().first() else {
            panic!("no genotype in the lifted record");
        };
        let genotype: Vec<String> = genotype
            .as_ref()
            .iter()
            .map(|a| a.position().map_or(".".to_string(), |i| i.to_string()))
            .collect();
        Ok(format!(
            "{}:{} {}>{} {}",
            lifted.reference_sequence_name(),
            lifted.variant_start().map_or(0, usize::from),
            lifted.reference_bases(),
            lifted.alternate_bases().as_ref().join(","),
            genotype.join("/")
        ))
    }

    fn lift_to_chr1(
        chain: &str,
        position: usize,
        alleles: (&str, &[&str]),
        genotype: &str,
    ) -> Result<String, Box<crate::ConversionSummary>> {
        lift_one(
            chain,
            ("chr1", TARGET),
            RCRS_LENGTH,
            ("chr1", position),
            alleles,
            genotype,
        )
    }

    #[test]
    fn a_snv_has_to_fit_the_genome_it_comes_from() {
        let dir = TempDir::new().unwrap();
        let fasta = dir.path().join("source.fa");
        std::fs::write(&fasta, ">chr1\nCCCCACCC\n").unwrap();
        let genome = ReferenceGenome::open(&fasta, None).unwrap();
        let chain = Arc::new(ChainMap::from_reader(SAME_STRAND.as_bytes()).unwrap());
        let length = Some(RCRS_LENGTH);
        let adapter = LiftoverAdapter::new(OneRecord(None), chain, genome.clone(), length)
            .with_source_reference(genome);
        let (other_strand, mismatch) = (LiftoverError::OtherStrand, LiftoverError::SourceMismatch);
        for (reference, alts, expected, checked) in [
            ("A", &["G"][..], Ok(()), 1),
            ("G", &["A"], Ok(()), 1),
            ("A", &[], Ok(()), 1),
            ("T", &["C"], Err(other_strand.clone()), 1),
            ("C", &["T"], Err(other_strand.clone()), 1),
            ("T", &[], Err(other_strand.clone()), 1),
            ("T", &["<NON_REF>"], Err(other_strand), 1),
            ("C", &["G"], Err(mismatch), 1),
            // The strand of these cannot be told from the alleles.
            ("T", &["A"], Ok(()), 1),
            // Not a SNV.
            ("TC", &["T"], Ok(()), 0),
            ("T", &["<DEL>"], Ok(()), 0),
        ] {
            let alts: Vec<String> = alts.iter().map(|alt| alt.to_string()).collect();
            let record = RecordBuf::builder()
                .set_reference_sequence_name("chr1")
                .set_variant_start(Position::new(5).unwrap())
                .set_reference_bases(reference)
                .set_alternate_bases(alts.clone().into())
                .build();
            let mut summary = ConversionSummary::default();
            let fits = adapter.check_source(&record, &mut summary);
            assert_eq!(fits, expected, "{reference} {alts:?}");
            assert_eq!(summary.liftover_snvs_checked, checked, "{reference} {alts:?}");
        }
    }

    #[test]
    fn a_reference_swap_carries_the_genotype_with_it() {
        // The target reads G at 3, so a source homozygous for its own REF A is homozygous ALT.
        let lift = |alts: &[&str], gt| lift_to_chr1(SAME_STRAND, 3, ("A", alts), gt).unwrap();
        assert_eq!(lift(&["G"], "0/0"), "chr1:3 G>A 1/1");
        assert_eq!(lift(&["G"], "0/1"), "chr1:3 G>A 1/0");
        assert_eq!(lift(&["G"], "./1"), "chr1:3 G>A ./0");
        assert_eq!(lift(&["C", "G"], "1/2"), "chr1:3 G>A,C 2/0");
        assert_eq!(lift(&[], "0/0"), "chr1:3 G>A 1/1");
        assert_eq!(lift(&[], "./."), "chr1:3 G>A ./.");
        assert_eq!(lift(&["<NON_REF>"], "0/0"), "chr1:3 G>A,<NON_REF> 1/1");
    }

    #[test]
    fn a_snv_on_an_inverted_segment_is_complemented() {
        // Source 5 is A, the complement of the T at target 16.
        let lift = |alleles, gt| lift_to_chr1(INVERTED, 5, alleles, gt).unwrap();
        assert_eq!(lift(("A", &["G"]), "0/1"), "chr1:16 T>C 0/1");
        assert_eq!(lift(("G", &["A"]), "0/0"), "chr1:16 T>C 1/1");
    }

    #[test]
    fn a_deletion_keeps_its_direction() {
        // Its ALT is the anchor base, which always equals the target base at the position.
        for genotype in ["0/0", "0/1", "1/1"] {
            assert_eq!(
                lift_to_chr1(SAME_STRAND, 8, ("AC", &["A"]), genotype).unwrap(),
                format!("chr1:8 AC>A {genotype}")
            );
        }
    }

    #[test]
    fn an_indel_whose_ref_is_not_the_target_sequence_is_dropped() {
        let summary = lift_to_chr1(SAME_STRAND, 8, ("AG", &["A"]), "0/1").unwrap_err();
        assert_eq!(summary.liftover_incompatible, 1);
        let summary = lift_to_chr1(SAME_STRAND, 8, ("G", &["A", "GT"]), "1/2").unwrap_err();
        assert_eq!(summary.liftover_incompatible, 1);
    }

    #[test]
    fn indels_on_an_inverted_segment_are_anchored_and_left_aligned() {
        // Deleting one A of the source's CAAA run deletes one T of the target's GTTT run.
        assert_eq!(
            lift_to_chr1(INVERTED, 14, ("CA", &["C"]), "0/1").unwrap(),
            "chr1:3 GT>G 0/1"
        );
        assert_eq!(
            lift_to_chr1(INVERTED, 9, ("A", &["AG"]), "1/1").unwrap(),
            "chr1:11 A>AC 1/1"
        );
    }

    #[test]
    fn an_indel_is_dropped_where_the_target_already_has_it() {
        // The target reads ACGTTTGACC... The source has one T less or one more, and the chain puts
        // the difference on either side of the run, where the record isn't.
        for (chain, alleles) in [
            ("19 + 0 19 chr1 20 + 0 20 1\n3 0 1\n16\n", ("G", "GT")),
            ("19 + 0 19 chr1 20 + 0 20 1\n5 0 1\n14\n", ("G", "GT")),
            ("21 + 0 21 chr1 20 + 0 20 1\n3 1 0\n17\n", ("GT", "G")),
            ("21 + 0 21 chr1 20 + 0 20 1\n6 1 0\n14\n", ("GT", "G")),
        ] {
            let chain = format!("chain 1000 chr1 {chain}");
            let (reference, alt) = alleles;
            let summary = lift_to_chr1(&chain, 3, (reference, &[alt]), "1/1").unwrap_err();
            assert_eq!(summary.liftover_straddled, 1, "{chain}");
        }
        // The same on an inverted segment: the source reads ...GGTCAACGT, one A less than the
        // target's complement.
        for blocks in ["14 0 1\n5", "16 0 1\n3"] {
            let chain = format!("chain 1000 chr1 19 + 0 19 chr1 20 - 0 20 1\n{blocks}\n");
            let summary = lift_to_chr1(&chain, 14, ("C", &["CA"]), "1/1").unwrap_err();
            assert_eq!(summary.liftover_straddled, 1, "{blocks}");
            assert_eq!(
                lift_to_chr1(&chain, 9, ("A", &["AG"]), "1/1").unwrap(),
                "chr1:11 A>AC 1/1"
            );
        }
    }

    #[test]
    fn symbolic_alleles_and_breakends_are_dropped() {
        for alt in ["<DEL>", "A]1:7]"] {
            let summary = lift_to_chr1(SAME_STRAND, 8, ("A", &[alt]), "0/1").unwrap_err();
            assert_eq!(summary.liftover_straddled, 1, "{alt}");
        }
    }

    #[test]
    fn a_placeholder_ref_becomes_the_target_base() {
        assert_eq!(
            lift_to_chr1(SAME_STRAND, 8, ("N", &["A", "G"]), "1/2").unwrap(),
            "chr1:8 A>G 0/1"
        );
        assert_eq!(
            lift_to_chr1(SAME_STRAND, 8, ("N", &["G"]), "1/1").unwrap(),
            "chr1:8 A>G 1/1"
        );
    }

    #[test]
    fn only_the_old_mitochondrial_sequence_is_lifted() {
        let target = "A".repeat(RCRS_LENGTH as usize);
        let chain = "chain 1000 chrM 16571 + 2 16571 chrM 16569 + 0 16569 1\n16569\n";
        let lift = |contig, length| {
            lift_one(
                chain,
                ("chrM", &target),
                length,
                (contig, 100),
                ("A", &["G"]),
                "1",
            )
            .unwrap()
        };
        assert_eq!(lift("chrM", 16_571), "chrM:98 A>G 1");
        assert_eq!(lift("chrM", RCRS_LENGTH), "chrM:100 A>G 1");
        assert_eq!(lift("MT", 16_571), "chrM:100 A>G 1");
    }

    #[test]
    fn chains_are_found_under_any_build_name_and_unknown_pairs_are_errors() {
        let dir = TempDir::new().unwrap();
        let chains: String = (1..=22)
            .map(|n| n.to_string())
            .chain(["X".into(), "Y".into()])
            .map(|name| SAME_STRAND.replace("chr1", &format!("chr{name}")) + "\n")
            .collect();
        std::fs::write(dir.path().join("hg19ToHg38.over.chain"), &chains).unwrap();
        let cut = chains.split_once("chain 1000 chrY").unwrap().0;
        std::fs::write(dir.path().join("hg38ToHg19.over.chain"), cut).unwrap();
        let registry = ChainRegistry {
            cache_dir: dir.path().to_path_buf(),
        };
        for (source, target) in [
            ("hg19", "GRCh38"),
            ("GRCh37", "hg38"),
            ("b37", "GRCh38.p14"),
        ] {
            let chain = registry.get_chain(source, target).unwrap();
            assert!(chain.lift("1", 5).is_ok(), "{source} -> {target}");
        }
        assert!(registry.get_chain("GRCh37", "T2T-CHM13v2.0").is_err());
        let error = registry.get_chain("GRCh38", "GRCh37").err().unwrap();
        assert!(
            format!("{error:#}").ends_with("chromosome Y is missing"),
            "{error:#}"
        );
    }
}
