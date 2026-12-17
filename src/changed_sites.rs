//! Sites where the two builds read different bases.
//!
//! A file that lists only the differences from its reference has no record where the person has
//! the old build's base twice. After lifting, having no record would mean the new build's base
//! twice. So at these sites, what the input leaves out becomes a record.

use std::collections::BTreeMap;

use noodles::core::Position;
use noodles::vcf::variant::record_buf::{
    RecordBuf, Samples, info::field::Value as InfoValue, samples::sample::Value,
};

use crate::cli::Sex;
use crate::conversion::{Ploidy, determine_ploidy, failed_filters};
use crate::liftover::{ChainMap, ChangedBase, Lifted};
use crate::panel_apply::{block_end, is_reference_call};
use crate::reference::{ParBoundaries, ReferenceError, ReferenceGenome, canonical_key};

/// INFO key of the records that the input does not have.
pub const REFCHANGED_KEY: &str = "REFCHANGED";

/// What the input says about a site. Of several records, the greatest counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Said {
    Nothing,
    Reference,
    Unknown,
    /// The site has a record in the output already.
    Lifted,
}

/// The changed sites of the chromosomes that the input has records on.
pub struct ChangedSites {
    source_reference: ReferenceGenome,
    /// Whether a site without a record is homozygous reference in the input.
    absent_hom_ref: bool,
    failed_calls_missing: bool,
    sex: Sex,
    par_boundaries: ParBoundaries,
    sites: BTreeMap<String, Vec<(ChangedBase, Said)>>,
    /// The sites still to be written, once the input has ended.
    rest: Option<Vec<(ChangedBase, Said)>>,
}

impl ChangedSites {
    pub fn new(
        source_reference: ReferenceGenome,
        absent_hom_ref: bool,
        failed_calls_missing: bool,
        sex: Sex,
        par_boundaries: ParBoundaries,
    ) -> Self {
        Self {
            source_reference,
            absent_hom_ref,
            failed_calls_missing,
            sex,
            par_boundaries,
            sites: BTreeMap::new(),
            rest: None,
        }
    }

    /// Note what a record of the input says about the changed sites it covers.
    pub(crate) fn read(
        &mut self,
        record: &RecordBuf,
        chain: &ChainMap,
        target: &ReferenceGenome,
    ) -> Result<(), ReferenceError> {
        // One file can call X both "X" and "XY".
        let chrom = canonical_key(record.reference_sequence_name());
        if !self.sites.contains_key(&*chrom) {
            let said = if self.absent_hom_ref {
                Said::Reference
            } else {
                Said::Nothing
            };
            let bases = chain.changed_bases(&chrom, &self.source_reference, target)?;
            tracing::info!("{chrom}: {} bases differ between the builds", bases.len());
            let sites = bases.into_iter().map(|base| (base, said)).collect();
            self.sites.insert(chrom.to_string(), sites);
        }
        let Some(start) = record.variant_start() else {
            return Ok(());
        };
        let start = usize::from(start) as u64 - 1;
        let end = block_end(record).unwrap_or(start + record.reference_bases().len() as u64);
        let is_failed = self.failed_calls_missing && failed_filters(record).next().is_some();
        let is_reference = is_reference_call(record) && !is_failed;
        let named = record.reference_bases().as_bytes();
        let Some(sites) = self.sites.get_mut(&*chrom) else {
            return Ok(());
        };
        for (site, known) in covered(sites, start, end) {
            // PLINK writes the more common base as REF, also where the genome has the other.
            let is_old_base = match named.get((site.position - start) as usize) {
                Some(&base) => {
                    let old = self.source_reference.base(&chrom, site.position + 1)?;
                    old.eq_ignore_ascii_case(&char::from(base))
                }
                None => true,
            };
            let said = if is_reference && is_old_base {
                Said::Reference
            } else {
                Said::Unknown
            };
            *known = said.max(*known);
        }
        Ok(())
    }

    /// Note that a record of the input at the 0-based `position` was lifted.
    pub(crate) fn lifted(&mut self, chrom: &str, position: u64) {
        if let Some(sites) = self.sites.get_mut(&*canonical_key(chrom)) {
            for (_, known) in covered(sites, position, position + 1) {
                *known = Said::Lifted;
            }
        }
    }

    /// The next record that the input leaves out, after its last one.
    pub(crate) fn next_record(
        &mut self,
        chain: &ChainMap,
        target: &ReferenceGenome,
    ) -> Option<Lifted> {
        if self.rest.is_none() {
            let sites = std::mem::take(&mut self.sites);
            self.rest = Some(sites.into_values().flatten().collect());
        }
        loop {
            let (base, said) = self.rest.as_mut()?.pop()?;
            let allele = match said {
                Said::Reference => '1',
                Said::Unknown => '.',
                Said::Nothing | Said::Lifted => continue,
            };
            if let Some(record) = self.record(&base, allele, target) {
                let is_shared = chain.is_shared(&base.contig, base.lifted);
                return Some((record, is_shared.then_some(base.chain_id)));
            }
        }
    }

    fn record(
        &self,
        base: &ChangedBase,
        allele: char,
        target: &ReferenceGenome,
    ) -> Option<RecordBuf> {
        let contig = target.resolve_contig_name(&base.contig)?;
        let position = base.lifted + 1;
        let is_y = canonical_key(contig) == "Y";
        let genotype = match determine_ploidy(contig, position, self.sex, &self.par_boundaries) {
            Ploidy::Haploid if !is_y || self.sex == Sex::Male => allele.to_string(),
            Ploidy::Diploid if !is_y => format!("{allele}/{allele}"),
            _ => return None,
        };
        let info = [(REFCHANGED_KEY.to_string(), Some(InfoValue::Flag))];
        let record = RecordBuf::builder()
            .set_reference_sequence_name(contig)
            .set_variant_start(Position::try_from(position as usize).ok()?)
            .set_reference_bases(char::from(base.new))
            .set_alternate_bases(vec![char::from(base.old).to_string()].into())
            .set_info(info.into_iter().collect())
            .set_samples(Samples::new(
                [String::from("GT")].into_iter().collect(),
                vec![vec![Some(Value::String(genotype))]],
            ))
            .build();
        Some(record)
    }
}

/// The sites from `start` up to `end`.
fn covered(
    sites: &mut [(ChangedBase, Said)],
    start: u64,
    end: u64,
) -> impl Iterator<Item = &mut (ChangedBase, Said)> {
    let first = sites.partition_point(|(site, _)| site.position < start);
    let rest = sites[first..].iter_mut();
    rest.take_while(move |(site, _)| site.position < end)
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::sync::Arc;

    use tempfile::TempDir;

    use crate::ConversionSummary;
    use crate::input::VariantSource;
    use crate::liftover::LiftoverAdapter;
    use crate::reference::UCSC_HG19_CHRM_LENGTH;

    struct Records(std::vec::IntoIter<RecordBuf>);

    impl VariantSource for Records {
        fn next_variant(
            &mut self,
            _: &mut ConversionSummary,
        ) -> Option<std::io::Result<RecordBuf>> {
            self.0.next().map(Ok)
        }
    }

    /// The source and the target genome differ at 3, 8, 12 and 17.
    const OLD: &str = "ACATTTGGCCACGCATAGAC";
    const NEW: &str = "ACGTTTGACCATGCATGGAC";
    const SAME: &str = "chain 1000 NAME 20 + 0 20 NAME 20 + 0 20 1\n20\n";

    fn lift(chain: &str, name: &str, absent_hom_ref: bool, sex: Sex, records: &[&str]) -> String {
        lift_to(NEW, chain, name, absent_hom_ref, sex, records)
    }

    /// Lift records given as `POS REF ALT GT` or `POS-END REF ALT GT`, with `CONTIG:` before it
    /// where that is not `name`.
    fn lift_to(
        new: &str,
        chain: &str,
        name: &str,
        absent_hom_ref: bool,
        sex: Sex,
        records: &[&str],
    ) -> String {
        let (lifted, summary) = lift_all(new, chain, name, absent_hom_ref, sex, records);
        // Callers refuse a file that loses too many records, also when others are added.
        let kept = lifted.iter().filter(|text| !text.ends_with("new"));
        let dropped = summary.liftover_incompatible + summary.liftover_straddled;
        assert_eq!(kept.count() + dropped, records.len());
        lifted.join("; ")
    }

    fn lift_all(
        new: &str,
        chain: &str,
        name: &str,
        absent_hom_ref: bool,
        sex: Sex,
        records: &[&str],
    ) -> (Vec<String>, ConversionSummary) {
        let dir = TempDir::new().unwrap();
        let genome = |file: &str, bases: &str| {
            let fasta = dir.path().join(file);
            std::fs::write(&fasta, format!(">{name}\n{bases}\n")).unwrap();
            ReferenceGenome::open(fasta, None).unwrap()
        };
        let chain =
            Arc::new(ChainMap::from_reader(chain.replace("NAME", name).as_bytes()).unwrap());
        let records: Vec<RecordBuf> = records
            .iter()
            .map(|text| {
                let (contig, text) = text.split_once(':').unwrap_or((name, text));
                let fields: Vec<&str> = text.split(' ').collect();
                let (start, end) = fields[0].split_once('-').unwrap_or((fields[0], ""));
                let alts = fields[2].split(',').filter(|alt| *alt != ".");
                let info = end
                    .parse::<i32>()
                    .map(|end| ("END".to_string(), Some(InfoValue::Integer(end))));
                RecordBuf::builder()
                    .set_reference_sequence_name(contig)
                    .set_variant_start(Position::new(start.parse().unwrap()).unwrap())
                    .set_reference_bases(fields[1])
                    .set_alternate_bases(alts.map(String::from).collect::<Vec<_>>().into())
                    .set_info(info.into_iter().collect())
                    .set_samples(Samples::new(
                        [String::from("GT")].into_iter().collect(),
                        vec![vec![Some(Value::String(fields[3].to_string()))]],
                    ))
                    .build()
            })
            .collect();
        let limits = ParBoundaries::new("GRCh38").unwrap();
        let changed = ChangedSites::new(genome("old.fa", OLD), absent_hom_ref, false, sex, limits);
        let (records, target) = (Records(records.into_iter()), genome("new.fa", new));
        let mut adapter = LiftoverAdapter::new(records, chain, target, Some(UCSC_HG19_CHRM_LENGTH))
            .with_changed_sites(changed);
        let mut summary = ConversionSummary::default();
        let mut lifted = Vec::new();
        while let Some(record) = adapter.next_variant(&mut summary) {
            let record = record.unwrap();
            let sample = record.samples().values().next().unwrap();
            let Some(Some(Value::String(genotype))) = sample.values().first() else {
                panic!("no genotype");
            };
            let is_new = record.info().get(REFCHANGED_KEY).is_some();
            lifted.push((
                usize::from(record.variant_start().unwrap()),
                format!(
                    "{}>{} {genotype}{}",
                    record.reference_bases(),
                    record.alternate_bases().as_ref().join(","),
                    if is_new { " new" } else { "" }
                ),
            ));
        }
        lifted.sort();
        let texts = lifted.into_iter().map(|(at, text)| format!("{at} {text}"));
        (texts.collect(), summary)
    }

    #[test]
    fn a_site_that_a_complete_file_leaves_out_keeps_the_old_base() {
        let lift = |records: &[&str]| lift(SAME, "1", true, Sex::Female, records);
        assert_eq!(
            lift(&["1 A C 0/1"]),
            "1 A>C 0/1; 3 G>A 1/1 new; 8 A>G 1/1 new; 12 T>C 1/1 new; 17 G>A 1/1 new"
        );
        // Its own record stays the only one. A no-call, a deletion and a third base leave the
        // site open; a reference call does not.
        assert_eq!(
            lift(&["3 A G 0/1", "8 G A ./.", "11 AC A 0/1", "17 A C 0/1"]),
            "3 G>A 1/0; 8 A>G ./.; 12 T>C ./. new; 17 G>A ./. new"
        );
        assert_eq!(
            lift(&["3 A C 0/0", "8 G . 0/0", "11 AC A 0/0", "17 A G 1/1"]),
            "3 G>A 1/1 new; 8 A>G 1/1; 12 T>C 1/1 new; 17 G>A 0/0"
        );
        // REF is not the old genome's base, so a reference call does not mean that base.
        assert_eq!(
            lift(&["3 T . 0/0", "8 A G 0/0", "17 C A 0/0"]),
            "3 G>T 1/1; 8 A>G 0/0; 12 T>C 1/1 new; 17 G>A ./. new"
        );
        assert_eq!(lift(&[]), "");
    }

    #[test]
    fn a_chromosome_with_two_names_gets_its_sites_once() {
        let records = ["1 A C 0/1", "XY:3 A G 0/1"];
        assert_eq!(
            lift(SAME, "X", true, Sex::Female, &records),
            "1 A>C 0/1; 3 G>A 1/0; 8 A>G 1/1 new; 12 T>C 1/1 new; 17 G>A 1/1 new"
        );
    }

    #[test]
    fn a_gvcf_speaks_for_the_sites_in_its_blocks() {
        let lift = |records: &[&str]| lift(SAME, "1", false, Sex::Female, records);
        assert_eq!(
            lift(&["1-8 A <NON_REF> 0/0", "9-12 C <NON_REF> ./."]),
            "3 G>A 1/1 new; 8 A>G 1/1 new; 12 T>C ./. new"
        );
        assert_eq!(
            lift(&["3 A G,<NON_REF> 0/1", "12 C <NON_REF> 0/0"]),
            "3 G>A,<NON_REF> 1/0; 12 T>C,<NON_REF> 1/1"
        );
        assert_eq!(lift(&["1 A C 0/1"]), "1 A>C 0/1");
    }

    #[test]
    fn an_inverted_stretch_is_complemented() {
        // The new genome is the reverse complement of the old one, except for two bases.
        let turned: String = OLD
            .chars()
            .rev()
            .map(crate::harmonize::complement)
            .collect();
        let mut new = turned.clone();
        assert_eq!((&turned[4..5], &turned[18..19]), ("A", "G"));
        new.replace_range(4..5, "C");
        new.replace_range(18..19, "A");
        let chain = "chain 1000 NAME 20 + 0 20 NAME 20 - 0 20 1\n20\n";
        assert_eq!(
            lift_to(&new, chain, "1", true, Sex::Female, &["2 C A ./."]),
            "5 C>A 1/1 new; 19 A>G ./. new"
        );
    }

    #[test]
    fn a_position_that_two_places_lift_to_is_left_out() {
        // The second stretch lands on 6 to 15, the first on 1 to 10.
        let chain = "chain 1000 NAME 20 + 0 10 NAME 20 + 0 10 1\n10\n\n\
                     chain 900 NAME 20 + 10 20 NAME 20 + 5 15 2\n10\n";
        assert_eq!(
            lift(chain, "1", true, Sex::Female, &["1 A C 0/1"]),
            "1 A>C 0/1; 3 G>A 1/1 new; 11 A>T 1/1 new; 12 T>A 1/1 new; 14 C>A 1/1 new; \
             15 A>C 1/1 new"
        );
    }

    #[test]
    fn a_site_that_two_places_lift_to_has_a_call_only_if_they_agree() {
        let chain = format!("{SAME}\nchain 900 chrUn_a 20 + 0 20 NAME 20 + 0 20 2\n20\n");
        let lift = |absent_hom_ref, records: &[&str]| {
            let (lifted, summary) =
                lift_all(NEW, &chain, "1", absent_hom_ref, Sex::Female, records);
            (lifted.join("; "), summary.liftover_contradictory)
        };
        for (records, expected, contradictory) in [
            (["5 T G 0/1", "chrUn_a:5 T G 0/1"], "5 T>G 0/1", 0),
            // The order means nothing without phase, nor does an ALT that the person lacks.
            (["5 T G 0/1", "chrUn_a:5 T C,G 2/0"], "5 T>G 0/1", 0),
            (["5 T G 0/1", "chrUn_a:5 T G 1/1"], "5 T>G ./.", 1),
            (["5 T . 0/0", "chrUn_a:5 T G 0/1"], "5 T>G ./.", 1),
            (["5 T G 0/1", "chrUn_a:5 T C 0/1"], "5 T>G ./.", 1),
            // A no-call contradicts nothing.
            (["5 T G ./.", "chrUn_a:5 T G 0/1"], "5 T>G 0/1", 0),
            (["5 T G ./.", "chrUn_a:5 T G ./."], "5 T>G ./.", 0),
            // Two lines of one place, and two sites.
            (["5 T C 0/1", "5 T G 0/1"], "5 T>C 0/1; 5 T>G 0/1", 0),
            (["5 T C 0/1", "chrUn_a:6 T G ./."], "5 T>C 0/1; 6 T>G ./.", 0),
        ] {
            let lifted = lift(false, &records);
            assert_eq!(lifted, (expected.to_string(), contradictory), "{records:?}");
        }
        // The first place has no record at 3, which means the old base twice.
        let (lifted, contradictory) = lift(true, &["1 A C 0/1", "chrUn_a:3 A G 0/1"]);
        let expected = "1 A>C 0/1; 3 G>A ./. new; 8 ";
        assert!(lifted.starts_with(expected), "{lifted}");
        assert_eq!(contradictory, 1);
    }

    #[test]
    fn the_sex_decides_how_many_copies_there_are() {
        let lift = |name, sex| lift(SAME, name, true, sex, &["1 A C ."]);
        let with = |gt: &str| {
            format!("1 A>C .; 3 G>A {gt} new; 8 A>G {gt} new; 12 T>C {gt} new; 17 G>A {gt} new")
        };
        assert_eq!(lift("chrX", Sex::Male), with("1"));
        assert_eq!(lift("chrX", Sex::Female), with("1/1"));
        assert_eq!(lift("chrY", Sex::Male), with("1"));
        for sex in [Sex::Female, Sex::Unknown] {
            assert_eq!(lift("chrY", sex), "1 A>C .");
        }
        assert_eq!(lift("chrUn_gl000220", Sex::Male), "1 A>C .");
    }
}
