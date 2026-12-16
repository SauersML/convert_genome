use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail};
use noodles::vcf::variant::record_buf::RecordBuf;
use rust_lapper::{Interval, Lapper};
use url::Url;

use crate::changed_sites::{ChangedSites, REFCHANGED_KEY};
use crate::input::VariantSource;
use crate::panel_apply::is_unnamed;
use crate::reference::{RCRS_LENGTH, ReferenceError, ReferenceGenome, canonical_key};
use crate::remote::fetch_remote_resource;
use crate::source_ref::{canonical_build, complement, write_atomically};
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
    /// The target reference has no base at the lifted position
    ReferenceLookup,
}

impl From<ReferenceError> for LiftoverError {
    fn from(error: ReferenceError) -> Self {
        tracing::debug!(%error, "reference lookup failed after liftover");
        Self::ReferenceLookup
    }
}

/// A mapped segment in the destination genome.
#[derive(Debug, Clone, PartialEq, Eq)]
struct ChainMapping {
    /// Chain ID (from chain header)
    chain_id: u32,
    /// Chain score (from chain header)
    chain_score: u64,
    /// Destination chromosome ID (internal)
    dest_chrom_id: u32,
    /// Destination start (qStart)
    dest_start: u64,
    /// Destination end (qEnd)
    dest_end: u64,
    /// Destination strand (qStrand)
    dest_strand: Strand,
    /// Destination size (qSize) - needed for reverse strand coordinate correction
    dest_size: u64,
    /// Source start (tStart) - needed for offset calculation
    source_start: u64,
}

impl ChainMapping {
    /// The block's place on the forward strand of the destination.
    fn landing(&self) -> std::ops::Range<u64> {
        match self.dest_strand {
            Strand::Forward => self.dest_start..self.dest_end,
            Strand::Reverse => self.dest_size - self.dest_end..self.dest_size - self.dest_start,
        }
    }
}

/// A base that the two genomes read differently.
#[derive(Debug, Clone)]
pub(crate) struct ChangedBase {
    /// 0-based, in the source.
    pub(crate) position: u64,
    /// See [`ChainMap::target_contig`].
    pub(crate) contig: u32,
    /// 0-based, in the target.
    pub(crate) lifted: u64,
    /// The source's base, on the target's forward strand.
    pub(crate) old: u8,
    pub(crate) new: u8,
}

fn is_chromosome(name: &str) -> bool {
    let key = canonical_key(name);
    matches!(key.as_ref(), "X" | "Y" | "MT")
        || key.parse().is_ok_and(|number: u8| (1..=22).contains(&number))
}

/// A map of genomic intervals from Source to Destination.
///
/// In UCSC chain terminology:
/// - Source = Target (tName)
/// - Destination = Query (qName)
pub struct ChainMap {
    /// Map from Source Chromosome -> IntervalTree of Mappings
    map: HashMap<String, Arc<Lapper<u64, ChainMapping>>>,
    /// Intern table for target chromosomes
    target_chroms: Vec<String>,
}

impl ChainMap {
    /// Load a chain file from a path.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path)?;
        let reader = BufReader::new(file);
        Self::from_reader(reader)
    }

    /// Parse chain file content.
    pub fn from_reader<R: BufRead>(mut reader: R) -> Result<Self> {
        let mut map: HashMap<String, Vec<Interval<u64, ChainMapping>>> = HashMap::new();
        let mut target_chroms: Vec<String> = Vec::new();
        let mut target_chrom_indices: HashMap<String, u32> = HashMap::new();
        let mut line = String::new();

        // Current header info
        struct Header {
            score: u64,
            t_name: String,
            // t_size: u64,
            // t_strand: char,
            t_start: u64,
            // t_end: u64, // Unused
            q_name: String,
            q_size: u64,
            q_strand: Strand,
            q_start: u64,
            chain_id: u32,
            // q_end: u64,
            // id: String,
        }
        let mut current_header: Option<Header> = None;

        while reader.read_line(&mut line)? > 0 {
            if line.trim().is_empty() || line.starts_with('#') {
                line.clear();
                continue;
            }

            let mut it = line.split_whitespace();
            let Some(first) = it.next() else {
                line.clear();
                continue;
            };

            if first == "chain" {
                // chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
                let Some(score_s) = it.next() else {
                    line.clear();
                    continue;
                };
                let Some(t_name_s) = it.next() else {
                    line.clear();
                    continue;
                };
                // Skip tSize, tStrand
                let _ = it.next();
                let _ = it.next();
                let Some(t_start_s) = it.next() else {
                    line.clear();
                    continue;
                };
                // let t_end: u64 = parts[6].parse()?; // Unused

                // Skip tEnd
                let _ = it.next();

                let Some(q_name_s) = it.next() else {
                    line.clear();
                    continue;
                };
                let Some(q_size_s) = it.next() else {
                    line.clear();
                    continue;
                };
                let Some(q_strand_s) = it.next() else {
                    line.clear();
                    continue;
                };
                let Some(q_start_s) = it.next() else {
                    line.clear();
                    continue;
                };

                // Skip qEnd
                let _ = it.next();

                let Some(chain_id_s) = it.next() else {
                    line.clear();
                    continue;
                };

                let score: u64 = score_s.parse()?;
                let t_name = t_name_s.to_string();
                let t_start: u64 = t_start_s.parse()?;

                let q_name = q_name_s.to_string();
                let q_size: u64 = q_size_s.parse()?;
                let q_strand = Strand::from_char(q_strand_s.chars().next().unwrap())?;
                let q_start: u64 = q_start_s.parse()?;
                let chain_id: u32 = chain_id_s.parse()?;

                current_header = Some(Header {
                    score,
                    t_name,
                    t_start,
                    // t_end,
                    q_name,
                    q_size,
                    q_strand,
                    q_start,
                    chain_id,
                });
            } else {
                // Data line: size [dt dq]
                // size: length of ungapped alignment
                // dt: gap in target (source) to next block
                // dq: gap in query (dest) to next block
                if let Some(ref mut header) = current_header {
                    let size_s = first;
                    let size: u64 = size_s.parse()?;

                    // Create interval for this block
                    let t_block_start = header.t_start;
                    let t_block_end = t_block_start + size;

                    let q_block_start = header.q_start;
                    let q_block_end = q_block_start + size;

                    // Intern target chromosome
                    let dest_chrom_id = *target_chrom_indices
                        .entry(header.q_name.clone())
                        .or_insert_with(|| {
                            let id = target_chroms.len() as u32;
                            target_chroms.push(header.q_name.clone());
                            id
                        });

                    let mapping = ChainMapping {
                        chain_id: header.chain_id,
                        chain_score: header.score,
                        dest_chrom_id,
                        dest_start: q_block_start,
                        dest_end: q_block_end,
                        dest_strand: header.q_strand,
                        dest_size: header.q_size,
                        source_start: t_block_start,
                    };

                    map.entry(header.t_name.clone())
                        .or_default()
                        .push(Interval {
                            start: t_block_start,
                            stop: t_block_end,
                            val: mapping,
                        });

                    // Update header current position
                    header.t_start += size;
                    header.q_start += size;

                    let dt_opt = it.next();
                    let dq_opt = it.next();
                    if let (Some(dt_s), Some(dq_s)) = (dt_opt, dq_opt) {
                        let dt: u64 = dt_s.parse()?;
                        let dq: u64 = dq_s.parse()?;
                        header.t_start += dt;
                        header.q_start += dq;
                    }
                }
            }
            line.clear();
        }

        // Build Lappers and insert both chr and non-chr aliases to avoid allocations in lift().
        let mut final_map: HashMap<String, Arc<Lapper<u64, ChainMapping>>> = HashMap::new();
        for (chrom, intervals) in map {
            let lapper = Arc::new(Lapper::new(intervals));

            // Insert exact key
            final_map.insert(chrom.clone(), Arc::clone(&lapper));

            // Insert alias key with/without "chr" prefix.
            if let Some(stripped) = chrom.strip_prefix("chr") {
                final_map.insert(stripped.to_string(), Arc::clone(&lapper));
            } else {
                final_map.insert(format!("chr{}", chrom), Arc::clone(&lapper));
            }
        }

        Ok(Self {
            map: final_map,
            target_chroms,
        })
    }

    /// Lift a single coordinate (0-based) from source to destination.
    /// Returns (new_chrom, new_pos, strand) or an error if unmapped/ambiguous.
    ///
    /// Fails closed: ambiguous mappings (multiple chain hits) are rejected.
    pub fn lift(&self, chrom: &str, pos: u64) -> Result<(String, u64, Strand), LiftoverError> {
        let intervals = self.intervals(chrom).ok_or(LiftoverError::Unmapped)?;
        self.lift_with_intervals(intervals, pos)
    }

    /// Chain blocks of a source contig, under any of its names.
    fn intervals(&self, chrom: &str) -> Option<&Arc<Lapper<u64, ChainMapping>>> {
        self.map
            .get(chrom)
            .or_else(|| match canonical_key(chrom).as_ref() {
                "MT" => self.map.get("chrM"),
                key => self.map.get(key),
            })
    }

    pub(crate) fn target_contig(&self, index: u32) -> &str {
        &self.target_chroms[index as usize]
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
        let (true, Some(blocks)) = (is_chromosome(chrom), self.intervals(chrom)) else {
            return Ok(Vec::new());
        };
        let mut landings: HashMap<u32, Vec<Interval<u64, ()>>> = HashMap::new();
        // The map has each contig twice, with and without "chr".
        let is_counted = |name: &str| name.starts_with("chr") && is_chromosome(name);
        let chromosomes = self.map.iter().filter(|(name, _)| is_counted(name));
        for block in chromosomes.flat_map(|(_, blocks)| blocks.iter()) {
            let std::ops::Range { start, end: stop } = block.val.landing();
            let landing = landings.entry(block.val.dest_chrom_id).or_default();
            landing.push(Interval {
                start,
                stop,
                val: (),
            });
        }
        let landings: HashMap<u32, Lapper<u64, ()>> = landings
            .into_iter()
            .map(|(contig, landing)| (contig, Lapper::new(landing)))
            .collect();

        let mut changed = Vec::new();
        for block in blocks.iter() {
            let contig = block.val.dest_chrom_id;
            let name = self.target_contig(contig);
            if !is_chromosome(name) || target.contig(name).is_none() {
                continue;
            }
            let landing = block.val.landing();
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
                    landing.end - offset - len
                } else {
                    landing.start + offset
                };
                let new = target.bases(name, first, len)?;
                for (at, (old, new)) in (0..len).zip(old.into_iter().zip(new)) {
                    if old == new || !b"ACGT".contains(&old) || !b"ACGT".contains(&new) {
                        continue;
                    }
                    let lifted = first + at;
                    let position = start + if is_reverse { len - 1 - at } else { at };
                    let place = self.lift_with_intervals(blocks, position);
                    let is_best = place.is_ok_and(|(to, at, _)| to == name && at == lifted);
                    if is_best && landings[&contig].find(lifted, lifted + 1).count() == 1 {
                        changed.push(ChangedBase {
                            position,
                            contig,
                            lifted,
                            old,
                            new,
                        });
                    }
                }
            }
        }
        changed.sort_unstable_by_key(|base| base.position);
        Ok(changed)
    }

    fn lift_with_intervals(
        &self,
        intervals: &Lapper<u64, ChainMapping>,
        pos: u64,
    ) -> Result<(String, u64, Strand), LiftoverError> {
        // Resolve overlaps by selecting the highest-score chain.
        // If there is a score tie across different chain IDs, fail-closed as ambiguous.
        let iter = intervals.find(pos, pos + 1);
        let mut best: Option<&Interval<u64, ChainMapping>> = None;
        let mut tied = false;
        for hit in iter {
            match best {
                None => {
                    best = Some(hit);
                    tied = false;
                }
                Some(current) => {
                    let a = &current.val;
                    let b = &hit.val;
                    if b.chain_score > a.chain_score {
                        best = Some(hit);
                        tied = false;
                    } else if b.chain_score == a.chain_score && b.chain_id != a.chain_id {
                        tied = true;
                    }
                }
            }
        }

        let best = best.ok_or(LiftoverError::Unmapped)?;
        if tied {
            return Err(LiftoverError::Ambiguous);
        }

        let mapping = &best.val;
        let offset = pos - mapping.source_start;

        let new_pos = if mapping.dest_strand == Strand::Forward {
            mapping.dest_start + offset
        } else {
            // Reverse strand logic
            let q_rev_pos = mapping.dest_start + offset;
            mapping
                .dest_size
                .checked_sub(1 + q_rev_pos)
                .ok_or(LiftoverError::Unmapped)?
        };

        let dest_chrom = self
            .target_chroms
            .get(mapping.dest_chrom_id as usize)
            .cloned()
            .ok_or(LiftoverError::Unmapped)?;

        Ok((dest_chrom, new_pos, mapping.dest_strand))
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
        if !cache_path.exists() {
            let url = Url::parse(&format!(
                "https://hgdownload.soe.ucsc.edu/goldenPath/{from}/liftOver/{filename}.gz"
            ))?;
            tracing::info!("Chain file not found locally. Downloading from {}", url);
            // The fetched copy is already decompressed.
            let resource = fetch_remote_resource(&url)?;
            let mut downloaded = File::open(resource.local_path())?;
            write_atomically(&cache_path, |file| {
                io::copy(&mut downloaded, file)?;
                Ok(())
            })?;
        }

        tracing::info!("Loading chain file: {}", cache_path.display());
        ChainMap::load(&cache_path)
            .with_context(|| format!("failed to load chain file {}", cache_path.display()))
    }
}

/// Helper to reverse complement a DNA string.
fn reverse_complement_string(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' | 'a' => 'T',
            'T' | 't' => 'A',
            'C' | 'c' => 'G',
            'G' | 'g' => 'C',
            'N' | 'n' => 'N',
            _ => c,
        })
        .collect()
}

/// Adapter that lifts variants from Source to Target.
pub struct LiftoverAdapter<S> {
    source: S,
    chain: Arc<ChainMap>,
    target_reference: ReferenceGenome,
    /// Whether mitochondrial positions are on the revised Cambridge sequence whatever the input
    /// calls the contig, as arrays report them.
    mitochondrion_is_rcrs: bool,
    changed_sites: Option<ChangedSites>,
    /// Chain blocks of the last contig seen. Inputs come sorted by contig.
    last_intervals: Option<(String, Arc<Lapper<u64, ChainMapping>>)>,
}

impl<S> LiftoverAdapter<S> {
    pub fn new(
        source: S,
        chain: Arc<ChainMap>,
        target_reference: ReferenceGenome,
        mitochondrion_is_rcrs: bool,
    ) -> Self {
        Self {
            source,
            chain,
            target_reference,
            mitochondrion_is_rcrs,
            changed_sites: None,
            last_intervals: None,
        }
    }

    /// Also give records for the sites in `changed_sites` that the input leaves out.
    pub fn with_changed_sites(mut self, changed_sites: ChangedSites) -> Self {
        self.changed_sites = Some(changed_sites);
        self
    }

    fn intervals_for(
        &mut self,
        chrom: &str,
    ) -> Result<Arc<Lapper<u64, ChainMapping>>, LiftoverError> {
        if let Some((name, intervals)) = &self.last_intervals
            && name == chrom
        {
            return Ok(Arc::clone(intervals));
        }
        let intervals = self
            .chain
            .intervals(chrom)
            .cloned()
            .ok_or(LiftoverError::Unmapped)?;
        self.last_intervals = Some((chrom.to_string(), Arc::clone(&intervals)));
        Ok(intervals)
    }

    /// Whether a mitochondrial position needs no lifting.
    ///
    /// GRCh37 and GRCh38 share the revised Cambridge sequence, but UCSC's hg19 chain starts from
    /// the older sequence hg19 calls `chrM`, and would shift it. A contig named `MT` is the
    /// revised sequence by convention.
    fn is_shared_mitochondrion(&self, chrom: &str) -> bool {
        canonical_key(chrom) == "MT"
            && (self.mitochondrion_is_rcrs || !chrom.ends_with(['M', 'm']))
            && self
                .target_reference
                .contig(chrom)
                .is_some_and(|contig| contig.length == RCRS_LENGTH)
    }

    /// Lift `len` bases from the 0-based `start`: the target contig, leftmost position and strand.
    fn lift_span(
        &mut self,
        chrom: &str,
        start: u64,
        len: u64,
    ) -> Result<(String, u64, Strand), LiftoverError> {
        if self.is_shared_mitochondrion(chrom) {
            return Ok((chrom.to_string(), start, Strand::Forward));
        }

        let intervals = self.intervals_for(chrom)?;
        let (contig, first, strand) = self.chain.lift_with_intervals(&intervals, start)?;
        if len == 1 {
            return Ok((contig, first, strand));
        }

        let (last_contig, last, last_strand) = self
            .chain
            .lift_with_intervals(&intervals, start + len - 1)
            .map_err(|error| {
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

    fn lift_record(&mut self, mut record: RecordBuf) -> Result<RecordBuf, LiftoverError> {
        // Alleles in index order: REF, then the ALTs.
        let mut alleles: Vec<String> = std::iter::once(record.reference_bases())
            .chain(record.alternate_bases().as_ref().iter().map(String::as_str))
            .map(str::to_ascii_uppercase)
            .collect();
        let is_sequence = |a: &String| a.bytes().all(|b| b.is_ascii_uppercase() || b == b'*');
        let is_block = crate::panel_apply::block_end(&record).is_some();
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
                *allele = reverse_complement_string(allele);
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
                let mut lifts_to = |target: u64| {
                    let source = match strand {
                        Strand::Forward => (source_start + target).checked_sub(lifted),
                        Strand::Reverse => (source_start + ref_len + lifted).checked_sub(target + 1),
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
            .and_then(noodles::core::Position::new)
            .ok_or(LiftoverError::Unmapped)?;
        *record.reference_sequence_name_mut() = target_contig;
        *record.variant_start_mut() = Some(start);
        *record.reference_bases_mut() = alleles.remove(0);
        *record.alternate_bases_mut() = alleles.into();
        Ok(record)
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
                    std::cmp::Ordering::Less => old_index + 1,
                    std::cmp::Ordering::Equal => 0,
                    std::cmp::Ordering::Greater => old_index,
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
        let prefix = (0..shorter)
            .take_while(|&i| reference[i] == alt[i])
            .count();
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
    fn next_variant(
        &mut self,
        summary: &mut crate::ConversionSummary,
    ) -> Option<io::Result<RecordBuf>> {
        loop {
            let mut record = match self.source.next_variant(summary) {
                Some(Ok(record)) => record,
                Some(Err(e)) => return Some(Err(e)),
                None => {
                    let changed_sites = self.changed_sites.as_mut()?;
                    let record = changed_sites.next_record(&self.chain, &self.target_reference);
                    return record.map(Ok);
                }
            };
            // An earlier lifting added it. Now the input has it.
            record.info_mut().as_mut().shift_remove(REFCHANGED_KEY);
            let chrom = record.reference_sequence_name().to_string();
            let start = record.variant_start().map(usize::from);
            let is_one_base = record.reference_bases().len() == 1;
            if !self.is_shared_mitochondrion(&chrom)
                && let Some(changed_sites) = &mut self.changed_sites
                && let Err(e) = changed_sites.read(&record, &self.chain, &self.target_reference)
            {
                return Some(Err(io::Error::other(e)));
            }

            let error = match self.lift_record(record) {
                Ok(lifted) => {
                    if let (Some(changed_sites), Some(start)) = (&mut self.changed_sites, start)
                        && is_one_base
                    {
                        changed_sites.lifted(&chrom, start as u64 - 1);
                    }
                    return Some(Ok(lifted));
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
                LiftoverError::ReferenceLookup => &mut summary.reference_failures,
            };
            *count += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use assert_fs::TempDir;
    use assert_fs::prelude::*;

    // Helper to create a dummy chain file
    fn create_dummy_chain(dir: &TempDir, filename: &str, content: &str) -> PathBuf {
        let path = dir.child(filename);
        path.write_str(content).unwrap();
        path.path().to_path_buf()
    }

    #[test]
    fn test_chain_map_loading() {
        let dir = TempDir::new().unwrap();
        let chain_content = "chain 100 chr1 1000 + 0 1000 chr1 1000 + 0 1000 1\n100 0 0\n";
        let chain_path = create_dummy_chain(&dir, "test.chain", chain_content);

        let chain_map = ChainMap::load(chain_path).unwrap();
        assert!(chain_map.map.contains_key("chr1"));
        let lapper = chain_map.map.get("chr1").unwrap();
        assert_eq!(lapper.len(), 1);
        assert_eq!(chain_map.target_chroms.len(), 1);
        assert_eq!(chain_map.target_chroms[0], "chr1");
    }

    #[test]
    fn test_lift_point_forward() {
        let dir = TempDir::new().unwrap();
        // chr1:100-200 maps to chr1:200-300 on + strand
        let chain_content = "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n100 0 0\n";
        let chain_path = create_dummy_chain(&dir, "fwd.chain", chain_content);
        let chain_map = ChainMap::load(chain_path).unwrap();

        // 0-based input. 100 -> 200
        let (chrom, pos, strand) = chain_map.lift("chr1", 100).unwrap();
        assert_eq!(chrom, "chr1");
        assert_eq!(pos, 200);
        assert_eq!(strand, Strand::Forward);

        // 150 -> 250
        let (_, pos, _) = chain_map.lift("chr1", 150).unwrap();
        assert_eq!(pos, 250);
    }

    #[test]
    fn test_lift_point_reverse() {
        let dir = TempDir::new().unwrap();
        // chr1:100-200 maps to chr1:200-300 on - strand
        // qStart=200, qEnd=300, qSize=1000.
        // If qStrand is -, coords in chain are reversed.

        let chain_content = "chain 100 chr1 1000 + 100 200 chr1 1000 - 100 200 1\n100 0 0\n";
        let chain_path = create_dummy_chain(&dir, "rev.chain", chain_content);
        let chain_map = ChainMap::load(chain_path).unwrap();

        // Input 100 (start of block).
        // Offset = 0.
        // q_rev_pos = 100 + 0 = 100.
        // physical_pos = size - 1 - q_rev_pos = 1000 - 1 - 100 = 899.
        let (_, pos, strand) = chain_map.lift("chr1", 100).unwrap();
        assert_eq!(strand, Strand::Reverse);
        assert_eq!(pos, 899);

        // Input 199 (end of block - 1).
        // Offset = 99.
        // q_rev_pos = 100 + 99 = 199.
        // physical_pos = 1000 - 1 - 199 = 800.
        let (_, pos, _) = chain_map.lift("chr1", 199).unwrap();
        assert_eq!(pos, 800);
    }

    #[test]
    fn test_liftover_adapter_round_trip() {
        // Round trip requires two chains: A->B and B->A.
        // A: chr1 size 1000.
        // B: chr1 size 1000.
        // Mapping: 100..200 -> 200..300 (Offset +100).

        let dir = TempDir::new().unwrap();
        let chain_ab_content = "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n100 0 0\n";
        let chain_ba_content = "chain 100 chr1 1000 + 200 300 chr1 1000 + 100 200 1\n100 0 0\n";

        let chain_ab_path = create_dummy_chain(&dir, "ab.chain", chain_ab_content);
        let chain_ba_path = create_dummy_chain(&dir, "ba.chain", chain_ba_content);

        let map_ab = Arc::new(ChainMap::load(chain_ab_path).unwrap());
        let map_ba = Arc::new(ChainMap::load(chain_ba_path).unwrap());

        // Create a dummy source record at 150.
        // Should lift to 250.
        // Then lift back to 150.

        let (c2, p2, _) = map_ab.lift("chr1", 150).unwrap();
        assert_eq!(p2, 250);

        let (_, p3, _) = map_ba.lift(&c2, p2).unwrap();
        assert_eq!(p3, 150);
    }

    #[test]
    fn test_lift_unmapped_returns_error() {
        let dir = TempDir::new().unwrap();
        let chain_content = "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n100 0 0\n";
        let chain_path = create_dummy_chain(&dir, "test.chain", chain_content);
        let chain_map = ChainMap::load(chain_path).unwrap();

        // Position outside the mapped interval should return Unmapped
        let result = chain_map.lift("chr1", 50);
        assert_eq!(result, Err(LiftoverError::Unmapped));

        // Unknown chromosome should return Unmapped
        let result = chain_map.lift("chr99", 150);
        assert_eq!(result, Err(LiftoverError::Unmapped));
    }

    #[test]
    fn test_lift_ambiguous_returns_error() {
        let dir = TempDir::new().unwrap();
        // Create overlapping intervals - same source maps to two destinations
        // This simulates a segmental duplication scenario
        let chain_content = concat!(
            "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n",
            "100 0 0\n",
            "\n",
            "chain 90 chr1 1000 + 100 200 chr2 1000 + 400 500 2\n",
            "100 0 0\n",
        );
        let chain_path = create_dummy_chain(&dir, "ambig.chain", chain_content);
        let chain_map = ChainMap::load(chain_path).unwrap();

        // Position 150 maps to both chains - highest score chain should win
        let (chrom, pos, strand) = chain_map.lift("chr1", 150).unwrap();
        assert_eq!(chrom, "chr1");
        assert_eq!(pos, 250);
        assert_eq!(strand, Strand::Forward);
    }

    #[test]
    fn test_lift_overlap_score_tie_is_ambiguous() {
        let dir = TempDir::new().unwrap();
        // Two overlapping chains with the same score but different IDs.
        // This should fail-closed as ambiguous.
        let chain_content = concat!(
            "chain 100 chr1 1000 + 100 200 chr1 1000 + 200 300 1\n",
            "100 0 0\n",
            "\n",
            "chain 100 chr1 1000 + 100 200 chr2 1000 + 400 500 2\n",
            "100 0 0\n",
        );
        let chain_path = create_dummy_chain(&dir, "tie.chain", chain_content);
        let chain_map = ChainMap::load(chain_path).unwrap();

        let result = chain_map.lift("chr1", 150);
        assert_eq!(result, Err(LiftoverError::Ambiguous));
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
        mitochondrion_is_rcrs: bool,
        (contig, position): (&str, usize),
        (reference, alts): (&str, &[&str]),
        genotype: &str,
    ) -> Result<String, crate::ConversionSummary> {
        use noodles::core::Position;
        use noodles::vcf::variant::record_buf::{Samples, samples::sample::Value};

        let dir = TempDir::new().unwrap();
        let fasta = dir.child("target.fa");
        fasta
            .write_str(&format!(">{}\n{}\n", target.0, target.1))
            .unwrap();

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
            ReferenceGenome::open(fasta.path(), None).unwrap(),
            mitochondrion_is_rcrs,
        );
        let mut summary = crate::ConversionSummary::default();
        let Some(lifted) = adapter.next_variant(&mut summary) else {
            return Err(summary);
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
    ) -> Result<String, crate::ConversionSummary> {
        lift_one(
            chain,
            ("chr1", TARGET),
            false,
            ("chr1", position),
            alleles,
            genotype,
        )
    }

    #[test]
    fn a_reference_swap_carries_the_genotype_with_it() {
        // The target reads G at 3, so a source homozygous for its own REF A is homozygous ALT.
        let lift = |alts: &[&str], gt| lift_to_chr1(SAME_STRAND, 3, ("A", alts), gt).unwrap();
        assert_eq!(lift(&["G"], "0/0"), "chr1:3 G>A 1/1");
        assert_eq!(lift(&["G"], "0/1"), "chr1:3 G>A 1/0");
        assert_eq!(lift(&["G"], "./1"), "chr1:3 G>A ./0");
        assert_eq!(lift(&["C", "G"], "1/2"), "chr1:3 G>A,C 2/0");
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
        let lift = |contig, is_rcrs| {
            lift_one(
                chain,
                ("chrM", &target),
                is_rcrs,
                (contig, 100),
                ("A", &["G"]),
                "1",
            )
            .unwrap()
        };
        assert_eq!(lift("chrM", false), "chrM:98 A>G 1");
        assert_eq!(lift("chrM", true), "chrM:100 A>G 1");
        assert_eq!(lift("MT", false), "chrM:100 A>G 1");
    }

    #[test]
    fn chains_are_found_under_any_build_name_and_unknown_pairs_are_errors() {
        let dir = TempDir::new().unwrap();
        create_dummy_chain(&dir, "hg19ToHg38.over.chain", SAME_STRAND);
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
    }
}
