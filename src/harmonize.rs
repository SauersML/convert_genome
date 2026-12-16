//! Site-level harmonization of a sample's SNV genotype against a reference panel.
//!
//! Strand is a property of a SITE, never of one allele. The alleles a sample
//! carries at an SNV are either all on the panel's strand, or all on the other
//! one; the only honest question is which, and for an A/T or C/G site the
//! alleles alone cannot answer it.
//!
//! The earlier per-allele "rescue" complemented any single ALT that missed the
//! panel but whose complement hit it. At a split multi-allelic panel site
//! (A>C and A>G written as two records) whose A>G record was the one kept, a
//! true A/C call became A/G. It also turned genuine novel alleles into panel
//! alleles at biallelic sites. It is gone: [`resolve_snv`] decides per site,
//! with the counts a Michigan-style QC report uses (match, strand flip,
//! mismatch, palindromic), and resolves palindromic homozygotes from the
//! panel allele frequency only when the input's strand is uncertain.

/// Smallest strand-flip prior at which an unambiguous flip is resolved by
/// complementing. Below it (a reference-oriented input: a sequencing VCF, a
/// Plus-strand array export, a 23andMe-style table) a genotype that only fits
/// the panel after complementing is more likely a genotyping error or a novel
/// allele than a strand error, and is left missing for imputation to fill.
pub const FLIP_RESOLVE_MIN_PRIOR: f64 = 0.01;

/// Minor-allele frequency at and above which an A/T or C/G homozygote on a
/// strand-uncertain input (a strand prior of at least
/// [`FLIP_RESOLVE_MIN_PRIOR`]: a Forward or TOP-derived export) is dropped
/// outright. Near 0.5 the two strands give almost the same genotype
/// likelihood, and a global panel frequency is not precise enough across
/// ancestries to tell them apart. On a reference-oriented input the posterior
/// alone decides, and keeps these.
pub const PALINDROME_AMBIGUITY_MAF: f64 = 0.40;

/// A palindromic homozygote is kept (or complemented) only when the posterior
/// probability that it sits on the other strand is at most this (or at least
/// one minus this). Anything in between is dropped.
pub const PALINDROME_POSTERIOR_TOLERANCE: f64 = 0.01;

/// Get the complement of a DNA base.
pub fn complement(base: char) -> char {
    match base.to_ascii_uppercase() {
        'A' => 'T',
        'T' => 'A',
        'C' => 'G',
        'G' => 'C',
        _ => base,
    }
}

/// Get the complement of a DNA sequence.
pub fn complement_seq(seq: &str) -> String {
    seq.chars().map(complement).collect()
}

/// What to do with the sample's called alleles at one SNV site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Resolution {
    /// The alleles are on the panel's strand; use them as called.
    Keep,
    /// The alleles are on the other strand; use their complements.
    Complement,
    /// The genotype cannot be placed on the panel's alleles; emit it as missing.
    Missing,
}

/// Why a site was resolved the way it was. One counter per class goes into the
/// run report's `panel_qc` block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SiteClass {
    /// Called alleles are panel alleles (non-palindromic, one panel ALT).
    Match,
    /// Only the complements are panel alleles, and the input's strand is
    /// uncertain enough that a strand flip is the likely cause: complemented.
    FlipResolved,
    /// Only the complements are panel alleles, on a reference-oriented input:
    /// left missing.
    FlipUnresolved,
    /// Neither the alleles nor their complements are panel alleles.
    AlleleMismatch,
    /// A/T or C/G heterozygote: strand-invariant, kept.
    PalindromeHet,
    /// A/T or C/G homozygote kept as called.
    PalindromeKept,
    /// A/T or C/G homozygote complemented (swapped between the homozygotes).
    PalindromeFlipped,
    /// A/T or C/G homozygote in the ambiguity band: dropped.
    PalindromeAmbiguous,
    /// A/T or C/G homozygote whose strand posterior is neither near 0 nor
    /// near 1, or whose panel frequency is unknown: dropped.
    PalindromeUnresolved,
    /// Several panel ALTs at the position and the call fits them directly.
    MultiAllelicMatch,
    /// Several panel ALTs at the position and the call does not fit them
    /// directly. Never strand-rescued.
    MultiAllelicMismatch,
    /// Several panel ALTs, a strand-uncertain input, and a call that fits the
    /// panel on both strands as different genotypes: dropped.
    MultiAllelicAmbiguous,
}

/// Decide one SNV site.
///
/// * `called` — the sample's called alleles in genotype order (a homozygote
///   repeats its allele); missing alleles are excluded by the caller.
/// * `panel_ref` / `panel_alts` — the panel's REF and the union of its SNV
///   ALTs at this position (split records merged).
/// * `alt_frequency` — the panel frequency of the single ALT of a biallelic
///   site, when the panel carries AC/AN.
/// * `strand_prior` — the probability that any one site of this input is
///   reported on the opposite strand. Zero for inputs whose strand is fixed by
///   construction (a sequencing VCF). Measured by the caller from the input's
///   non-palindromic heterozygotes otherwise.
pub fn resolve_snv(
    called: &[String],
    panel_ref: &str,
    panel_alts: &[String],
    alt_frequency: Option<f64>,
    strand_prior: f64,
) -> (Resolution, SiteClass) {
    let upper = |s: &str| s.to_ascii_uppercase();
    let panel_ref = upper(panel_ref);
    let panel_alts: Vec<String> = panel_alts.iter().map(|a| upper(a)).collect();
    let in_panel = |allele: &str| allele == panel_ref || panel_alts.iter().any(|a| a == allele);

    let called: Vec<String> = called.iter().map(|a| upper(a)).collect();
    let direct = called.iter().all(|a| in_panel(a));

    if panel_alts.len() > 1 {
        if !direct {
            return (Resolution::Missing, SiteClass::MultiAllelicMismatch);
        }
        // On a strand-uncertain input a call that fits the panel on both
        // strands (G/G at an A>C, A>G site reads C/C when reversed) cannot be
        // placed; one that reads the same either way (a C/G het) can.
        let complemented: Vec<String> = called.iter().map(|a| complement_seq(a)).collect();
        let fits_reversed = complemented.iter().all(|a| in_panel(a));
        let mut as_called = called.clone();
        let mut as_reversed = complemented;
        as_called.sort();
        as_reversed.sort();
        if strand_prior >= FLIP_RESOLVE_MIN_PRIOR && fits_reversed && as_called != as_reversed {
            return (Resolution::Missing, SiteClass::MultiAllelicAmbiguous);
        }
        return (Resolution::Keep, SiteClass::MultiAllelicMatch);
    }

    let palindromic = panel_alts.len() == 1 && complement_seq(&panel_ref) == panel_alts[0];
    if !palindromic {
        if direct {
            return (Resolution::Keep, SiteClass::Match);
        }
        let flipped = called.iter().all(|a| in_panel(&complement_seq(a)));
        if !flipped {
            return (Resolution::Missing, SiteClass::AlleleMismatch);
        }
        return if strand_prior >= FLIP_RESOLVE_MIN_PRIOR {
            (Resolution::Complement, SiteClass::FlipResolved)
        } else {
            (Resolution::Missing, SiteClass::FlipUnresolved)
        };
    }

    if !direct {
        return (Resolution::Missing, SiteClass::AlleleMismatch);
    }
    let heterozygous = called.windows(2).any(|w| w[0] != w[1]);
    if heterozygous {
        return (Resolution::Keep, SiteClass::PalindromeHet);
    }
    if strand_prior <= 0.0 {
        return (Resolution::Keep, SiteClass::PalindromeKept);
    }
    let Some(p) = alt_frequency.filter(|p| p.is_finite() && (0.0..=1.0).contains(p)) else {
        return (Resolution::Missing, SiteClass::PalindromeUnresolved);
    };
    if strand_prior >= FLIP_RESOLVE_MIN_PRIOR && p.min(1.0 - p) >= PALINDROME_AMBIGUITY_MAF {
        return (Resolution::Missing, SiteClass::PalindromeAmbiguous);
    }
    let observed_is_alt = called.first().is_some_and(|a| *a == panel_alts[0]);
    let (hom_alt, hom_ref) = (p * p, (1.0 - p) * (1.0 - p));
    let (as_called, as_flipped) = if observed_is_alt {
        (hom_alt, hom_ref)
    } else {
        (hom_ref, hom_alt)
    };
    let prior = strand_prior.min(1.0);
    let numerator = prior * as_flipped;
    let denominator = numerator + (1.0 - prior) * as_called;
    if denominator <= 0.0 {
        return (Resolution::Missing, SiteClass::PalindromeUnresolved);
    }
    let posterior_flipped = numerator / denominator;
    if posterior_flipped <= PALINDROME_POSTERIOR_TOLERANCE {
        (Resolution::Keep, SiteClass::PalindromeKept)
    } else if posterior_flipped >= 1.0 - PALINDROME_POSTERIOR_TOLERANCE {
        (Resolution::Complement, SiteClass::PalindromeFlipped)
    } else {
        (Resolution::Missing, SiteClass::PalindromeUnresolved)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Resolve a call such as `AC` at a panel site with REF A and these ALTs.
    fn resolve(
        call: &str,
        alts: &str,
        frequency: Option<f64>,
        prior: f64,
    ) -> (Resolution, SiteClass) {
        let bases = |text: &str| text.chars().map(String::from).collect::<Vec<_>>();
        resolve_snv(&bases(call), "A", &bases(alts), frequency, prior)
    }

    #[test]
    fn test_complement() {
        assert_eq!(complement_seq("ATCG"), "TAGC");
        assert_eq!(complement_seq("atcg"), "TAGC");
        assert_eq!(complement('a'), 'T');
    }

    #[test]
    fn a_call_at_a_split_site_is_kept_if_it_fits_one_strand_only() {
        use {Resolution::*, SiteClass::*};
        for (call, alts, prior, expected) in [
            ("AC", "CG", 0.08, (Keep, MultiAllelicMatch)),
            // C was once complemented to G here.
            ("AC", "G", 0.08, (Missing, AlleleMismatch)),
            // Reversed, G/G reads C/C, which fits as well. T/C does not fit, and C/G is the same
            // on both strands.
            ("GG", "CG", 0.08, (Missing, MultiAllelicAmbiguous)),
            ("AG", "CG", 0.08, (Keep, MultiAllelicMatch)),
            ("CG", "CG", 0.08, (Keep, MultiAllelicMatch)),
            // The input is on the reference's strand.
            ("GG", "CG", 0.0002, (Keep, MultiAllelicMatch)),
            // With several ALTs, a call that only fits reversed is never reversed.
            ("TT", "CG", 0.5, (Missing, MultiAllelicMismatch)),
        ] {
            let resolved = resolve(call, alts, None, prior);
            assert_eq!(resolved, expected, "{call} at A>{alts}, prior {prior}");
        }
    }

    #[test]
    fn unambiguous_flip_is_resolved_only_on_a_strand_uncertain_input() {
        use {Resolution::*, SiteClass::*};
        for (call, prior, expected) in [
            ("TC", 0.08, (Complement, FlipResolved)),
            ("CC", 0.08, (Complement, FlipResolved)),
            ("CC", 0.0, (Missing, FlipUnresolved)),
            ("AG", 0.08, (Keep, Match)),
        ] {
            assert_eq!(resolve(call, "G", None, prior), expected, "{call}, {prior}");
        }
    }

    #[test]
    fn palindromes_follow_the_prior_and_the_ambiguity_band() {
        use {Resolution::*, SiteClass::*};
        for (call, frequency, prior, expected) in [
            // The same on both strands.
            ("AT", Some(0.45), 0.5, (Keep, PalindromeHet)),
            // The strand is known, so the frequency does not matter.
            ("TT", Some(0.01), 0.0, (Keep, PalindromeKept)),
            // The strand is not known, and the frequency says nothing.
            ("AA", Some(0.45), 0.08, (Missing, PalindromeAmbiguous)),
            // Nearly known: the frequency need not say anything.
            ("AA", Some(0.45), 0.0002, (Keep, PalindromeKept)),
            // With 8% reversed, a common homozygote is kept, and a rare one is as likely a
            // reversed common one.
            ("AA", Some(0.05), 0.08, (Keep, PalindromeKept)),
            ("TT", Some(0.05), 0.08, (Missing, PalindromeUnresolved)),
            // With half of them reversed, a rare homozygote is a reversed common one.
            ("TT", Some(0.01), 0.5, (Complement, PalindromeFlipped)),
            ("AA", None, 0.08, (Missing, PalindromeUnresolved)),
            // C is neither allele on either strand.
            ("AC", Some(0.2), 0.0, (Missing, AlleleMismatch)),
        ] {
            let resolved = resolve(call, "T", frequency, prior);
            assert_eq!(resolved, expected, "{call}, {frequency:?}, {prior}");
        }
    }
}
