//! Placing one standardized record on the reference panel's alleles, and writing
//! the panel sites a complete call set left out.
//!
//! Two facts about the input steer this, and both travel in the input's own VCF
//! header rather than on the command line, because they describe the data:
//!
//! * `##pgsStrandFlipPrior=<p>` — the probability that any one site of this
//!   input is reported on the opposite strand. It is 0 for a sequencing VCF
//!   (strand fixed by alignment) and is measured from the input's own
//!   non-palindromic heterozygotes otherwise. It decides whether an
//!   unambiguous flip is complemented and how A/T and C/G homozygotes are
//!   resolved (see [`crate::harmonize::resolve_snv`]). Absent: 0. A 0 that is
//!   written there also means that an allele the panel lacks is a real one, and
//!   no strand error: see [`apply_panel`].
//! * `##pgsAbsentGenotypes=HomRef` — the input is a complete call set (a
//!   high-coverage whole-genome VCF): a site it does not mention is homozygous
//!   reference, except inside a no-call block (a gVCF-style record with END and
//!   a missing genotype) or under a called deletion. Every panel record the
//!   input did not write is then emitted, so an imputation run downstream has
//!   the genome's own genotype at every panel site and imputes only true
//!   no-calls. Absent: only the panel sites in the blocks of a gVCF are filled,
//!   so none for an array.

use anyhow::Result;
use noodles::core::Position;
use noodles::vcf::{
    self,
    header::record::value::{Collection, map::info::Number},
    variant::record::samples::series::value::genotype::Phasing,
    variant::record_buf::{AlternateBases, RecordBuf, Samples, samples::sample::Value},
};

use crate::conversion::is_zero;
use crate::harmonize::{Resolution, complement_seq, resolve_snv};
use crate::panel::{ChromClaims, PaddedPanel, PanelSite};
use crate::reference::ReferenceGenome;

/// Header key: `HomRef` means sites absent from the input are homozygous reference.
pub const ABSENT_GENOTYPES_KEY: &str = "pgsAbsentGenotypes";
/// Header key: the per-site strand-flip prior of the input.
pub const STRAND_FLIP_PRIOR_KEY: &str = "pgsStrandFlipPrior";

/// What the input header says about the input.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct InputQcMeta {
    pub absent_hom_ref: bool,
    pub strand_prior: f64,
    /// Whether the header says that the prior is 0.
    pub strand_is_known: bool,
    /// Whether records with an END stand for whole stretches, which only reading them tells.
    pub has_blocks: bool,
}

impl InputQcMeta {
    pub fn from_header(header: &vcf::Header) -> Self {
        let value = |key: &str| -> Option<String> {
            match header.other_records().get(key)? {
                Collection::Unstructured(values) => values.last().cloned(),
                Collection::Structured(_) => None,
            }
        };
        let absent_hom_ref =
            value(ABSENT_GENOTYPES_KEY).is_some_and(|v| v.trim().eq_ignore_ascii_case("HomRef"));
        let stated_prior = value(STRAND_FLIP_PRIOR_KEY)
            .and_then(|v| v.trim().parse::<f64>().ok())
            .filter(|p| p.is_finite() && *p >= 0.0)
            .map(|p| p.min(1.0));
        Self {
            absent_hom_ref,
            strand_prior: stated_prior.unwrap_or(0.0),
            strand_is_known: stated_prior == Some(0.0),
            has_blocks: false,
        }
    }

    /// Whether the input says anything about sites that it has no record for.
    pub fn covers_absent_sites(&self) -> bool {
        self.absent_hom_ref || self.has_blocks
    }
}

/// The first sample's genotype: allele indices (`None` = missing) and the
/// separators between them.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Gt {
    alleles: Vec<Option<usize>>,
    separators: Vec<char>,
}

impl Gt {
    fn missing_like(&self) -> Self {
        Self {
            alleles: vec![None; self.alleles.len()],
            separators: self.separators.clone(),
        }
    }

    fn render(&self) -> String {
        let mut out = String::new();
        for (i, allele) in self.alleles.iter().enumerate() {
            if i > 0 {
                out.push(self.separators.get(i - 1).copied().unwrap_or('/'));
            }
            match allele {
                Some(n) => out.push_str(&n.to_string()),
                None => out.push('.'),
            }
        }
        out
    }
}

fn parse_gt_str(s: &str) -> Option<Gt> {
    let mut alleles = Vec::new();
    let mut separators = Vec::new();
    let mut token = String::new();
    for c in s.chars() {
        if c == '/' || c == '|' {
            alleles.push(parse_allele(&token)?);
            separators.push(c);
            token.clear();
        } else {
            token.push(c);
        }
    }
    alleles.push(parse_allele(&token)?);
    Some(Gt {
        alleles,
        separators,
    })
}

fn parse_allele(token: &str) -> Option<Option<usize>> {
    if token == "." {
        return Some(None);
    }
    token.parse::<usize>().ok().map(Some)
}

fn first_sample_gt(record: &RecordBuf) -> Option<Gt> {
    let samples = record.samples();
    let gt_index = samples.keys().as_ref().get_index_of("GT")?;
    let sample = samples.values().next()?;
    match sample.values().get(gt_index)?.as_ref()? {
        Value::String(s) => parse_gt_str(s),
        Value::Genotype(genotype) => {
            let mut alleles = Vec::new();
            let mut separators = Vec::new();
            for (i, allele) in genotype.as_ref().iter().enumerate() {
                if i > 0 {
                    separators.push(match allele.phasing() {
                        Phasing::Phased => '|',
                        Phasing::Unphased => '/',
                    });
                }
                alleles.push(allele.position());
            }
            (!alleles.is_empty()).then_some(Gt {
                alleles,
                separators,
            })
        }
        _ => None,
    }
}

/// The first sample's fields with GT replaced; GQ/DP/MIN_DP survive, every
/// allele-indexed field (AD, PL, GP) is dropped because the alleles changed.
fn samples_with_gt(samples: &Samples, gt: String) -> Samples {
    let keys = samples.keys().as_ref();
    let kept: Vec<(usize, &String)> = keys
        .iter()
        .enumerate()
        .filter(|(_, k)| matches!(k.as_str(), "GQ" | "DP" | "MIN_DP"))
        .collect();
    let first = samples.values().next();
    let mut values = vec![Some(Value::String(gt))];
    for (i, _) in &kept {
        values.push(
            first
                .as_ref()
                .and_then(|s| s.values().get(*i).cloned().flatten()),
        );
    }
    let new_keys = std::iter::once("GT".to_string())
        .chain(kept.iter().map(|(_, k)| (*k).clone()))
        .collect();
    Samples::new(new_keys, vec![values])
}

/// Whether an ALT is a gVCF's stand-in for every allele it does not name.
pub fn is_unnamed(alt: &str) -> bool {
    alt == "<*>" || alt.eq_ignore_ascii_case("<NON_REF>")
}

/// The last position of a gVCF block: a record with an END that names no ALT.
pub fn block_end(record: &RecordBuf) -> Option<u64> {
    use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
    let mut alts = record.alternate_bases().as_ref().iter();
    let end: u64 = match record.info().get("END")? {
        Some(InfoValue::Integer(end)) => (*end).try_into().ok(),
        // The header does not declare it, or declares it as text.
        Some(InfoValue::String(end)) => end.parse().ok(),
        _ => None,
    }?;
    alts.all(|alt| is_unnamed(alt)).then_some(end)
}

/// Whether a depth or a quality of zero says that the genotype rests on nothing.
fn had_no_data(record: &RecordBuf) -> bool {
    let samples = record.samples();
    let keys = samples.keys().as_ref().iter();
    samples.values().next().is_some_and(|sample| {
        keys.zip(sample.values()).any(|(key, value)| {
            matches!(key.as_str(), "DP" | "MIN_DP" | "GQ" | "RGQ")
                && value.as_ref().is_some_and(is_zero)
        })
    })
}

/// The bases of a record's genotype, sorted because their order only matters with phase.
pub fn spelled_call(record: &RecordBuf) -> Vec<Option<String>> {
    let base = |index: usize| match index {
        0 => Some(record.reference_bases().to_string()),
        _ => record.alternate_bases().as_ref().get(index - 1).cloned(),
    };
    let gt = first_sample_gt(record);
    let alleles = gt.into_iter().flat_map(|gt| gt.alleles);
    let mut bases: Vec<_> = alleles.map(|allele| allele.and_then(base)).collect();
    bases.sort_unstable();
    bases
}

/// Whether the genotype is homozygous reference and, in a record that names no ALT, had data.
pub fn is_reference_call(record: &RecordBuf) -> bool {
    let mut alts = record.alternate_bases().as_ref().iter();
    first_sample_gt(record).is_some_and(|gt| gt.alleles.iter().all(|a| *a == Some(0)))
        && !(alts.all(|alt| is_unnamed(alt)) && had_no_data(record))
}

/// Read a record the way a gVCF means it, before the panel sees it.
///
/// A record that names no ALT is a reference call, but missing when the file says that it had no
/// data, or when the genotype has a copy of the unnamed allele. A block of such positions is kept
/// for the panel sites inside it, and is no record of its own. In other records the unnamed
/// allele is taken out, because the panel does not have it.
pub fn read_gvcf_record(
    record: RecordBuf,
    panel: &mut PaddedPanel,
    header: &vcf::Header,
    output_name: &str,
) -> Option<RecordBuf> {
    let alts = record.alternate_bases().as_ref();
    let named: Vec<String> = alts.iter().filter(|alt| !is_unnamed(alt)).cloned().collect();
    let has_only_names = !named.is_empty() && named.len() == alts.len();
    if has_only_names || record.samples().values().next().is_none() {
        return Some(record);
    }
    let mut gt = first_sample_gt(&record).unwrap_or_else(|| Gt {
        alleles: vec![None; 2],
        separators: vec!['/'],
    });
    let new_index = |index: usize| match index {
        0 => Some(0),
        _ => {
            let alt = alts.get(index - 1)?;
            Some(1 + named.iter().position(|name| name == alt)?)
        }
    };
    for allele in &mut gt.alleles {
        *allele = allele.and_then(new_index);
    }
    let is_missing = named.is_empty() && (gt.alleles.contains(&None) || had_no_data(&record));

    if let Some(end) = block_end(&record) {
        let start = usize::from(record.variant_start()?) as u64;
        let claims = panel.claims_for(record.reference_sequence_name(), output_name)?;
        if is_missing {
            claims.no_call_spans.push((start, end));
        }
        gt.alleles.fill(Some(0));
        claims.blocks.push((start, end, gt.render()));
        return None;
    }
    if is_missing {
        gt = gt.missing_like();
    } else if alts.is_empty() {
        return Some(record);
    }
    let reference = record.reference_bases();
    Some(rebuild(&record, header, reference, &named, gt.render()))
}

/// Bases a called non-SNV variant changes: the whole REF span, or all but the
/// shared anchor base when every ALT starts with it (a left-anchored indel).
fn altered_span(pos: u64, reference: &str, alts: &[String]) -> Option<(u64, u64)> {
    let len = reference.len() as u64;
    let anchored = !alts.is_empty()
        && alts
            .iter()
            .all(|a| !a.is_empty() && a[..1].eq_ignore_ascii_case(&reference[..1]));
    let start = if anchored { pos + 1 } else { pos };
    let end = pos + len.saturating_sub(1);
    (start <= end).then_some((start, end))
}

/// Where one record goes: its position, and the panel it is matched against there.
struct Place<'a> {
    panel: &'a mut PaddedPanel,
    header: &'a vcf::Header,
    meta: &'a InputQcMeta,
    chrom: String,
    pos: u64,
}

impl Place<'_> {
    /// The chromosome's claims, for an input that says anything about sites without a record.
    fn claims(&mut self) -> Option<&mut ChromClaims> {
        if !self.meta.covers_absent_sites() {
            return None;
        }
        self.panel.claims_for(&self.chrom, &self.chrom)
    }

    /// Record what a record the panel cannot place says about its position.
    fn claim_unplaced(
        &mut self,
        reference: &str,
        alts: &[String],
        is_snv: bool,
        called: Option<Vec<String>>,
    ) {
        let pos = self.pos;
        let Some(claims) = self.claims() else {
            return;
        };
        if is_snv {
            claims.snv_calls.insert(pos, called);
            return;
        }
        let carries_variant =
            called.is_none_or(|alleles| alleles.iter().any(|allele| allele != reference));
        if carries_variant && let Some(span) = altered_span(pos, reference, alts) {
            claims.altered_spans.push(span);
        }
    }

    /// `record` with genotype `gt` on the alleles of `site`; `called` is what `gt` spells.
    fn emit(
        &mut self,
        record: &RecordBuf,
        site: &PanelSite,
        gt: String,
        called: Option<Vec<String>>,
    ) -> RecordBuf {
        let pos = self.pos;
        if let Some(claims) = self.claims() {
            claims.emitted.insert(emitted_key(site));
            claims.snv_calls.insert(pos, called);
        }
        rebuild(record, self.header, &site.ref_allele, &site.alt_alleles, gt)
    }
}

/// `record` with other alleles and the genotype `gt` on them.
fn rebuild(
    record: &RecordBuf,
    header: &vcf::Header,
    reference: &str,
    alts: &[String],
    gt: String,
) -> RecordBuf {
    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(record.reference_sequence_name())
        .set_ids(record.ids().clone())
        .set_filters(record.filters().clone())
        .set_reference_bases(reference)
        .set_alternate_bases(AlternateBases::from(alts.to_vec()))
        .set_info(strip_allele_indexed_info(record, header))
        .set_samples(samples_with_gt(record.samples(), gt));
    if let Some(start) = record.variant_start() {
        builder = builder.set_variant_start(start);
    }
    if let Some(qual) = record.quality_score() {
        builder = builder.set_quality_score(qual);
    }
    builder.build()
}

fn strip_allele_indexed_info(
    record: &RecordBuf,
    header: &vcf::Header,
) -> vcf::variant::record_buf::Info {
    let mut info = record.info().clone();
    let infos = header.infos();
    info.as_mut().retain(|key, _| match infos.get(key) {
        Some(definition) => !matches!(
            definition.number(),
            Number::AlternateBases | Number::ReferenceAlternateBases | Number::Samples
        ),
        None => true,
    });
    info
}

/// A change of one base that is written with its neighbours (`CAT` to `TAT`), on that base alone.
fn without_padding(mut record: RecordBuf) -> RecordBuf {
    let reference = record.reference_bases();
    let [alt] = record.alternate_bases().as_ref() else {
        return record;
    };
    if alt.len() != reference.len() || alt.len() < 2 {
        return record;
    }
    let bases = reference.chars().zip(alt.chars()).enumerate();
    let mut changes = bases.filter(|(_, (a, b))| !a.eq_ignore_ascii_case(b));
    let (Some((offset, (from, to))), None) = (changes.next(), changes.next()) else {
        return record;
    };
    let start = record.variant_start().and_then(|start| start.checked_add(offset));
    *record.variant_start_mut() = start;
    *record.reference_bases_mut() = from.to_string();
    *record.alternate_bases_mut() = AlternateBases::from(vec![to.to_string()]);
    record
}

/// Join the lines into which one SNV site was split by ALT, as `bcftools norm -m -any` does it.
///
/// `records` have one position. The panel has to see such lines together: alone, each would be
/// placed on the panel's ALT, and the site be written twice with different genotypes. A line that
/// names no ALT adds nothing to one that does.
///
/// The markers of an array at one position are joined too, but each of them gives the whole
/// genotype. They have to agree, or it is missing.
pub fn join_split_lines(
    records: Vec<RecordBuf>,
    header: &vcf::Header,
    is_array: bool,
) -> Vec<RecordBuf> {
    let mut rest: Vec<RecordBuf> = records.into_iter().map(without_padding).collect();
    let is_snv = |record: &RecordBuf| {
        let has_bases = record.alternate_bases().as_ref().iter().all(|alt| alt.len() == 1);
        has_bases && record.reference_bases().len() == 1 && first_sample_gt(record).is_some()
    };
    let names_alt = |record: &RecordBuf| !record.alternate_bases().as_ref().is_empty();
    let mut joined = Vec::with_capacity(rest.len());
    while !rest.is_empty() {
        let first = rest.remove(0);
        let is_other_line = |other: &RecordBuf| {
            let same_ref = first.reference_bases().eq_ignore_ascii_case(other.reference_bases());
            let same_start = first.variant_start() == other.variant_start();
            same_ref && same_start && is_snv(&first) && is_snv(other)
        };
        let (mut lines, others): (Vec<_>, Vec<_>) = rest.into_iter().partition(is_other_line);
        rest = others;
        lines.insert(0, first);
        if !is_array && lines.iter().any(names_alt) {
            lines.retain(names_alt);
        }
        joined.push(match lines.len() {
            1 => lines.remove(0),
            _ => join_lines(&lines, header, is_array),
        });
    }
    joined
}

fn join_lines(lines: &[RecordBuf], header: &vcf::Header, is_array: bool) -> RecordBuf {
    let mut alts: Vec<String> = Vec::new();
    let mut calls: Vec<LineCall> = Vec::new();
    let mut separators = Vec::new();
    for line in lines {
        let mut own = Vec::new();
        for alt in line.alternate_bases().as_ref() {
            let alt = alt.to_ascii_uppercase();
            let known = alts.iter().position(|name| *name == alt);
            own.push(1 + known.unwrap_or(alts.len()));
            if known.is_none() {
                alts.push(alt);
            }
        }
        if let Some(gt) = first_sample_gt(line) {
            let named = |allele: usize| match allele {
                0 => Some(0),
                _ => own.get(allele - 1).copied(),
            };
            let alleles = gt.alleles.iter().map(|allele| allele.and_then(named)).collect();
            separators.push(gt.separators);
            calls.push(LineCall { own, alleles });
        }
    }
    if is_array {
        let is_called = |call: &LineCall| call.alleles.iter().any(Option::is_some);
        if calls.iter().any(is_called) {
            calls.retain(is_called);
        }
        for call in &mut calls {
            call.own = (1..=alts.len()).collect();
        }
    }
    let is_phased = separators.iter().flatten().all(|separator| *separator == '|');
    let copies = calls.first().map_or(0, |call| call.alleles.len());
    let gt = Gt {
        alleles: joined_alleles(&calls, is_phased).unwrap_or_else(|| vec![None; copies]),
        separators: vec![if is_phased { '|' } else { '/' }; copies.saturating_sub(1)],
    };

    let first = &lines[0];
    let mut record = rebuild(first, header, first.reference_bases(), &alts, gt.render());
    let ids = lines.iter().flat_map(|line| line.ids().as_ref()).cloned();
    record.ids_mut().extend(ids);
    let filters = lines.iter().flat_map(|line| line.filters().as_ref()).cloned();
    record.filters_mut().extend(filters);
    if record.filters().as_ref().len() > 1 {
        record.filters_mut().as_mut().shift_remove("PASS");
    }
    record
}

/// The call in one line of a split site, with the site's own allele numbers.
struct LineCall {
    /// The ALTs that the line names. It shows any other one as 0 or as missing.
    own: Vec<usize>,
    alleles: Vec<Option<usize>>,
}

/// The genotype that all lines of a site agree on, or `None` where they contradict each other.
///
/// Phased lines are read copy by copy. In unphased ones the order means nothing, and only the
/// number of copies counts.
fn joined_alleles(calls: &[LineCall], is_phased: bool) -> Option<Vec<Option<usize>>> {
    let copies = calls.first()?.alleles.len();
    if calls.iter().any(|call| call.alleles.len() != copies) {
        return None;
    }
    if is_phased {
        let on_copy = |copy: usize| {
            let said = || calls.iter().map(move |call| (&call.own, call.alleles[copy]));
            let Some(alt) = said().find_map(|(_, allele)| allele.filter(|index| *index > 0)) else {
                let is_known = said().all(|(_, allele)| allele.is_some());
                return Some(is_known.then_some(0));
            };
            let agrees = |(own, allele): (&Vec<usize>, Option<usize>)| {
                allele == Some(alt) || (!own.contains(&alt) && allele.unwrap_or(0) == 0)
            };
            said().all(agrees).then_some(Some(alt))
        };
        return (0..copies).map(on_copy).collect();
    }

    let mut joined: Vec<Option<usize>> = Vec::new();
    let count = |call: &LineCall, wanted: Option<usize>| {
        call.alleles.iter().filter(|allele| **allele == wanted).count()
    };
    let last = calls.iter().flat_map(|call| &call.own).max();
    for alt in 1..=last.copied().unwrap_or(0) {
        let mut said = calls.iter().filter(|call| call.own.contains(&alt));
        let of_alt = count(said.next()?, Some(alt));
        if said.any(|call| count(call, Some(alt)) != of_alt) {
            return None;
        }
        joined.extend(vec![Some(alt); of_alt]);
    }
    let left = copies.checked_sub(joined.len())?;
    // A line shows the ALTs of the others as missing or as 0. What is missing beyond is unknown.
    let unknown = calls.iter().map(|call| {
        let of_own = call.alleles.iter().flatten().filter(|index| **index > 0).count();
        let of_others = joined.len() - of_own;
        count(call, None).saturating_sub(of_others)
    });
    let unknown = unknown.max()?.min(left);
    let mut alleles = vec![Some(0); left - unknown];
    alleles.extend(joined);
    alleles.extend(vec![None; unknown]);
    Some(alleles)
}

/// Place one standardized record on the panel's alleles.
///
/// Returns the records to emit. SNVs at panel positions are resolved per site
/// (strand, palindromes, split records); a call that cannot be placed is
/// emitted with a missing genotype, never on a guessed allele. Indels and
/// sites the panel lacks pass through unchanged. Where the input's strand is
/// known, every panel record at the position gets the copies of its own ALTs,
/// and any other allele counts as its REF, as in the panel's own split records.
/// A base that is only deleted (`*`) stays missing. `track_padding` records
/// novel alleles and sites for the padded-panel output; it is off in the
/// pipeline, where registering every private variant cost O(n^2).
pub fn apply_panel(
    mut record: RecordBuf,
    panel: &mut PaddedPanel,
    header: &vcf::Header,
    meta: &InputQcMeta,
    track_padding: bool,
) -> Vec<RecordBuf> {
    let chrom = record.reference_sequence_name().to_string();
    let Some(pos) = record.variant_start().map(|p| usize::from(p) as u64) else {
        return vec![record];
    };
    let record_ref = record.reference_bases().to_ascii_uppercase();
    let record_alts: Vec<String> = record
        .alternate_bases()
        .as_ref()
        .iter()
        .map(|a| a.to_ascii_uppercase())
        .collect();
    let gt = first_sample_gt(&record);
    let allele_text = |index: usize| match index {
        0 => Some(record_ref.clone()),
        _ => record_alts.get(index - 1).cloned(),
    };
    // `None` if any allele of the genotype is missing.
    let called: Option<Vec<String>> = gt
        .as_ref()
        .and_then(|gt| gt.alleles.iter().map(|a| a.and_then(allele_text)).collect());
    let is_snv = record_ref.len() == 1 && record_alts.iter().all(|a| a.len() == 1);

    let mut panel_records = panel.original().get_all(&chrom, pos);
    for site in &mut panel_records {
        site.ref_allele.make_ascii_uppercase();
        for alt in &mut site.alt_alleles {
            alt.make_ascii_uppercase();
        }
    }
    let mut place = Place {
        panel,
        header,
        meta,
        chrom,
        pos,
    };

    if panel_records.is_empty() {
        if track_padding {
            for allele in std::iter::once(&record_ref).chain(record_alts.iter()) {
                place
                    .panel
                    .get_or_add_allele_index(&place.chrom, pos, allele, &record_ref);
            }
        }
        place.panel.qc.absent_from_panel += 1;
        place.claim_unplaced(&record_ref, &record_alts, is_snv, called);
        return vec![record];
    }

    if !is_snv {
        let exact = panel_records
            .iter()
            .find(|site| site.ref_allele == record_ref && site.alt_alleles == record_alts);
        if let Some(site) = exact {
            place.panel.qc.indel_exact += 1;
            if let Some(claims) = place.claims() {
                claims.emitted.insert(emitted_key(site));
            }
        } else {
            place.panel.qc.indel_unmatched += 1;
        }
        place.claim_unplaced(&record_ref, &record_alts, false, called);
        return vec![record];
    }

    let Some(gt) = gt else {
        return vec![record];
    };
    let missing = gt.missing_like().render();
    let candidates: Vec<&PanelSite> = panel_records
        .iter()
        .filter(|site| site.is_snv() && site.ref_allele == record_ref)
        .collect();
    let Some(&first) = candidates.first() else {
        if panel_records.iter().any(PanelSite::is_snv) {
            // The panel's REF at this position is not the record's (which is
            // the reference FASTA's after standardization). No safe mapping.
            place.panel.qc.snv_reference_mismatch += 1;
            if let Some(claims) = place.claims() {
                claims.snv_calls.insert(pos, None);
            }
            let samples = samples_with_gt(record.samples(), missing);
            *record.samples_mut() = samples;
            return vec![record];
        }
        place.panel.qc.absent_from_panel += 1;
        place.claim_unplaced(&record_ref, &record_alts, true, called);
        return vec![record];
    };

    // A genotype that cannot be placed is emitted as missing on the first panel record's
    // alleles, so an imputation run treats the position as a known panel marker to impute
    // rather than an unknown one to discard.
    // That is also what imputation makes of a genotype with one allele missing.
    let Some(called) = called.filter(|called| !called.is_empty()) else {
        place.panel.qc.no_call += 1;
        return vec![place.emit(&record, first, missing, None)];
    };

    let mut union: Vec<String> = Vec::new();
    for alt in candidates.iter().flat_map(|site| &site.alt_alleles) {
        if !union.contains(alt) {
            union.push(alt.clone());
        }
    }
    let alt_frequency = match union.as_slice() {
        [alt] => candidates.iter().find_map(|site| {
            let index = site.alt_alleles.iter().position(|a| a == alt)?;
            site.alt_frequency(index)
        }),
        _ => None,
    };
    let (resolution, class) = resolve_snv(
        &called,
        &record_ref,
        &union,
        alt_frequency,
        meta.strand_prior,
    );
    place.panel.qc.count(class);
    let mut carried = called.iter().filter(|allele| **allele != record_ref).peekable();
    let is_deleted = carried.peek().is_some() && carried.all(|allele| allele == "*");
    let resolved: Vec<String> = match resolution {
        Resolution::Missing if !meta.strand_is_known || is_deleted => {
            return vec![place.emit(&record, first, missing, None)];
        }
        Resolution::Keep | Resolution::Missing => called,
        Resolution::Complement => called.iter().map(|allele| complement_seq(allele)).collect(),
    };

    let sites = if meta.strand_is_known {
        candidates
    } else {
        let non_ref: Vec<&String> = resolved
            .iter()
            .filter(|allele| **allele != record_ref)
            .collect();
        let chosen = if non_ref.is_empty() {
            // A homozygous-reference call: place it on the most common panel ALT,
            // the one an array probe at this position was most likely designed for.
            // `max_by` keeps the last of equals, and the first record should win them.
            let frequency = |site: &PanelSite| site.alt_frequency(0).unwrap_or(-1.0);
            candidates
                .iter()
                .rev()
                .max_by(|a, b| frequency(a).total_cmp(&frequency(b)))
        } else {
            candidates
                .iter()
                .find(|site| non_ref.iter().all(|n| site.alt_alleles.contains(n)))
        };
        let Some(site) = chosen else {
            // Two non-reference alleles that live on different split records: no
            // single panel record can carry the genotype.
            place.panel.qc.split_record_het += 1;
            return vec![place.emit(&record, first, missing, None)];
        };
        vec![*site]
    };
    let on_site = |site: &PanelSite| {
        let index = |allele: &String| Some(site.allele_index(allele).unwrap_or(0));
        let new_gt = Gt {
            alleles: resolved.iter().map(index).collect(),
            separators: gt.separators.clone(),
        };
        place.emit(&record, site, new_gt.render(), Some(resolved.clone()))
    };
    sites.into_iter().map(on_site).collect()
}

fn emitted_key(site: &PanelSite) -> (u64, String, String) {
    (
        site.pos,
        site.ref_allele.to_ascii_uppercase(),
        site.alt_alleles.join(",").to_ascii_uppercase(),
    )
}

fn merge_spans(mut spans: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    spans.sort_unstable();
    let mut merged: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (start, end) in spans {
        match merged.last_mut() {
            Some(last) if start <= last.1.saturating_add(1) => last.1 = last.1.max(end),
            _ => merged.push((start, end)),
        }
    }
    merged
}

fn overlaps(spans: &[(u64, u64)], start: u64, end: u64) -> bool {
    let i = spans.partition_point(|&(_, e)| e < start);
    spans.get(i).is_some_and(|&(s, _)| s <= end)
}

/// The genotype of the gVCF blocks that together cover `start..=end`, all reference calls.
fn block_genotype(blocks: &[(u64, u64, String)], start: u64, end: u64) -> Option<&str> {
    let mut next = blocks.partition_point(|block| block.0 <= start);
    let (_, covered, genotype) = blocks.get(next.checked_sub(1)?)?;
    let mut covered = *covered;
    while covered < end {
        let block = blocks.get(next).filter(|block| block.0 == covered + 1)?;
        covered = block.1;
        next += 1;
    }
    (covered >= start).then_some(genotype)
}

/// Emit the panel records that the input covers and did not write, for each
/// chromosome the input touched: in a complete call set all of them, otherwise
/// those in its gVCF blocks. They are homozygous reference, or missing: inside a
/// no-call block, under a called deletion, at a position whose own call was
/// missing, and where the panel's REF is not what the genome reads.
pub fn fill_absent_panel_records(
    panel: &mut PaddedPanel,
    absent_hom_ref: bool,
    reference: Option<&ReferenceGenome>,
    mut push: impl FnMut(RecordBuf) -> Result<()>,
) -> Result<()> {
    let all_claims = std::mem::take(&mut panel.claims);
    let (index, qc) = panel.original_and_qc();
    let gt_keys: noodles::vcf::variant::record_buf::samples::Keys =
        std::iter::once("GT".to_string()).collect();
    for (panel_chrom, claims) in all_claims {
        let no_call = merge_spans(claims.no_call_spans);
        let altered = merge_spans(claims.altered_spans);
        let mut blocks = claims.blocks;
        blocks.sort_unstable();
        for site in index.sites_on(&panel_chrom) {
            if claims.emitted.contains(&emitted_key(&site)) {
                continue;
            }
            let pos = site.pos;
            let end = pos + (site.ref_allele.len() as u64).saturating_sub(1);
            let block = block_genotype(&blocks, pos, end);
            if block.is_none() && !absent_hom_ref {
                continue;
            }
            let hom_ref = block.unwrap_or("0/0");
            let is_reference = || {
                let bases = site.ref_allele.to_ascii_uppercase();
                (pos..).zip(bases.chars()).all(|(at, base)| {
                    reference.is_some_and(|r| r.base(&claims.output_name, at).ok() == Some(base))
                })
            };
            let call = claims.snv_calls.get(&pos);
            let missing_because = match call {
                Some(Some(_)) if site.is_snv() => None,
                Some(None) => Some(&mut qc.fill_missing_no_call),
                _ if overlaps(&no_call, pos, end) => Some(&mut qc.fill_missing_no_call),
                _ if overlaps(&altered, pos, end) => Some(&mut qc.fill_missing_overlap),
                _ if !is_reference() => Some(&mut qc.snv_reference_mismatch),
                _ => None,
            };
            let gt = match (missing_because, call) {
                (Some(count), _) => {
                    *count += 1;
                    hom_ref.replace('0', ".")
                }
                // Split representation: an allele that is not this record's ALT counts as its REF.
                (None, Some(Some(alleles))) if site.is_snv() => {
                    let codes: Vec<String> = alleles
                        .iter()
                        .map(|a| site.allele_index(a).unwrap_or(0).to_string())
                        .collect();
                    qc.fill_hom_ref += usize::from(codes.iter().all(|code| code == "0"));
                    codes.join("/")
                }
                _ => {
                    qc.fill_hom_ref += 1;
                    hom_ref.to_string()
                }
            };
            let Ok(start) = Position::try_from(pos as usize) else {
                continue;
            };
            let record = RecordBuf::builder()
                .set_reference_sequence_name(claims.output_name.clone())
                .set_variant_start(start)
                .set_reference_bases(site.ref_allele)
                .set_alternate_bases(AlternateBases::from(site.alt_alleles))
                .set_samples(Samples::new(
                    gt_keys.clone(),
                    vec![vec![Some(Value::String(gt))]],
                ))
                .build();
            push(record)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genotype_strings_round_trip() {
        let gt = parse_gt_str("0|1").unwrap();
        assert_eq!(gt.alleles, vec![Some(0), Some(1)]);
        assert_eq!(gt.render(), "0|1");
        assert_eq!(gt.missing_like().render(), ".|.");
        assert_eq!(parse_gt_str("1").unwrap().render(), "1");
        assert_eq!(parse_gt_str("./1").unwrap().alleles, vec![None, Some(1)]);
        assert!(parse_gt_str("A/G").is_none());
    }

    #[test]
    fn split_lines_say_together_what_the_site_said() {
        let header = vcf::Header::default();
        let line = |alt: &str, gt: &str| {
            let alts: Vec<String> = alt.chars().map(String::from).collect();
            RecordBuf::builder()
                .set_reference_sequence_name("1")
                .set_variant_start(Position::MIN)
                .set_reference_bases("G")
                .set_alternate_bases(AlternateBases::from(alts))
                .set_samples(Samples::new(
                    std::iter::once("GT".to_string()).collect(),
                    vec![vec![Some(Value::String(gt.to_string()))]],
                ))
                .build()
        };
        for (a, c, expected) in [
            // As bcftools writes them, with 0 or with a missing copy for the other ALT.
            ("0/1", "0/0", "0/1"),
            ("0/0", "0/1", "0/2"),
            ("1/0", "0/1", "1/2"),
            ("1/.", "./1", "1/2"),
            ("1/1", "0/0", "1/1"),
            ("0/0", "0/0", "0/0"),
            ("0/1", "0/.", "0/1"),
            // Without phase the order means nothing.
            ("0/1", "0/1", "1/2"),
            ("0|1", "0|1", ".|."),
            ("0|1", "1|0", "2|1"),
            ("0|1", "0|.", "0|1"),
            ("1", "0", "1"),
            // What no line explains stays missing, and so does a contradiction.
            ("./1", "0/0", "1/."),
            ("./.", "0/1", "2/."),
            ("./.", "./.", "./."),
            ("1/1", "0/1", "./."),
            ("1", "0/1", "."),
        ] {
            let joined = join_split_lines(vec![line("A", a), line("C", c)], &header, false);
            assert_eq!(joined.len(), 1, "{a} {c}");
            assert_eq!(joined[0].alternate_bases().as_ref(), ["A", "C"]);
            let gt = first_sample_gt(&joined[0]).unwrap().render();
            assert_eq!(gt, expected, "{a} {c}");
        }
        // The same variant twice is no split site, but has to be written once all the same.
        for (first, second, expected) in [("0/1", "0/1", "0/1"), ("0/1", "1/1", "./.")] {
            let lines = vec![line("A", first), line("A", second)];
            let joined = join_split_lines(lines, &header, false);
            assert_eq!(joined.len(), 1);
            assert_eq!(first_sample_gt(&joined[0]).unwrap().render(), expected);
        }
        // A line without an ALT adds nothing to one that names it.
        for (first, second, expected) in [
            (("", "0/0"), ("A", "0/1"), "0/1"),
            (("A", "0|1"), ("", "0/0"), "0|1"),
            (("", "./."), ("A", "1/1"), "1/1"),
            (("", "0/0"), ("", "0/0"), "0/0"),
        ] {
            let lines = [first, second].map(|(alts, gt)| line(alts, gt));
            let joined = join_split_lines(lines.into(), &header, false);
            assert_eq!(joined.len(), 1);
            let gt = first_sample_gt(&joined[0]).unwrap().render();
            assert_eq!(gt, expected, "{first:?} {second:?}");
        }
        // Two markers of an array. A/G and C/G do not make A/C.
        for (first, second, expected) in [
            (("A", "0/1"), ("C", "0/1"), "./."),
            (("A", "0/1"), ("A", "1/0"), "0/1"),
            (("AC", "1/2"), ("AC", "1/2"), "1/2"),
            (("", "0/0"), ("A", "0/1"), "./."),
            (("", "0/0"), ("", "0/0"), "0/0"),
            (("", "./."), ("A", "1/1"), "1/1"),
            (("", "./."), ("", "./."), "./."),
        ] {
            let lines = [first, second].map(|(alts, gt)| line(alts, gt));
            let joined = join_split_lines(lines.into(), &header, true);
            assert_eq!(joined.len(), 1);
            let gt = first_sample_gt(&joined[0]).unwrap().render();
            assert_eq!(gt, expected, "{first:?} {second:?}");
        }
    }

    #[test]
    fn deletion_alters_everything_but_its_anchor() {
        assert_eq!(
            altered_span(100, "ACGT", &["A".to_string()]),
            Some((101, 103))
        );
        assert_eq!(altered_span(100, "A", &["AT".to_string()]), None);
        assert_eq!(
            altered_span(100, "AC", &["GT".to_string()]),
            Some((100, 101))
        );
    }

    #[test]
    fn span_lookup() {
        let spans = merge_spans(vec![(10, 20), (15, 30), (40, 40), (31, 35)]);
        assert_eq!(spans, vec![(10, 35), (40, 40)]);
        assert!(overlaps(&spans, 35, 36));
        assert!(!overlaps(&spans, 36, 39));
        assert!(overlaps(&spans, 38, 45));
        assert!(!overlaps(&spans, 1, 9));
    }
}
