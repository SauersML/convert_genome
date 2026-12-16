use noodles::vcf;
use noodles::vcf::variant::record::samples::keys::key as format_key;
use noodles::vcf::variant::record_buf::{
    Samples,
    samples::sample::{Value, value::genotype::Allele as GenotypeAllele},
};
use std::collections::HashMap;
use tracing;

/// Clear the IDX of every contig, INFO, FILTER and FORMAT entry in `header`.
///
/// A noodles BCF writer numbers its dictionaries from each entry's IDX, but writes the header
/// text without IDX, so a reader numbers the same entries in line order instead. The two
/// disagree whenever the IDX order is not the written order: bcftools numbers INFO/AC and
/// INFO/AN after FORMAT/GT, and noodles writes every INFO line before the FORMAT lines. Records
/// then read back under the wrong keys ("missing info map entry"). Without IDX the writer numbers
/// entries in the order it writes them, which is the order every reader rebuilds.
pub fn clear_dictionary_indices(header: &mut vcf::Header) {
    for contig in header.contigs_mut().values_mut() {
        *contig.idx_mut() = None;
    }
    for info in header.infos_mut().values_mut() {
        *info.idx_mut() = None;
    }
    for filter in header.filters_mut().values_mut() {
        *filter.idx_mut() = None;
    }
    for format in header.formats_mut().values_mut() {
        *format.idx_mut() = None;
    }
}

/// Remap genotype indices in all samples based on mapping.
///
/// `mapping` maps Old Index -> New Index.
/// Index 0 is REF. Indices 1+ are ALTs.
///
/// VCF and BCF readers yield `Value::Genotype`, while records built here carry `Value::String`;
/// both hold allele indices and both are remapped.
pub fn remap_sample_genotypes(samples: &Samples, mapping: &HashMap<usize, usize>) -> Samples {
    let keys = samples.keys();

    // Build new keys and a map of where each value should come from.
    let mut new_keys_vec = Vec::new();
    let mut extraction_map: Vec<(usize, bool)> = Vec::new();

    if let Some(gt_pos) = keys.as_ref().iter().position(|k| k == format_key::GENOTYPE) {
        new_keys_vec.push(format_key::GENOTYPE.to_string());
        extraction_map.push((gt_pos, true));
    }

    for (i, key) in keys.as_ref().iter().enumerate() {
        if key == format_key::GENOTYPE {
            continue;
        }
        if key == "GQ" || key == "DP" || key == "MIN_DP" {
            new_keys_vec.push(key.clone());
            extraction_map.push((i, false));
        } else {
            // Drop other fields (PL, AD, GP) as they become invalid when alleles change
            // and we cannot easily reorder/recalculate them without more complex logic.
            tracing::debug!("Dropping field {} during polarization/normalization", key);
        }
    }

    // Create new keys object
    let new_keys: noodles::vcf::variant::record_buf::samples::Keys =
        new_keys_vec.into_iter().collect();

    let mut new_values = Vec::new();

    for sample in samples.values() {
        let mut new_sample_vals = Vec::with_capacity(extraction_map.len());

        for (idx, is_gt) in &extraction_map {
            let val_opt = sample.values().get(*idx).cloned().flatten();
            new_sample_vals.push(if *is_gt {
                val_opt.map(|value| remap_genotype_value(value, mapping))
            } else {
                val_opt
            });
        }

        new_values.push(new_sample_vals);
    }

    Samples::new(new_keys, new_values)
}

fn remap_genotype_value(value: Value, mapping: &HashMap<usize, usize>) -> Value {
    match value {
        Value::String(gt) => Value::String(remap_gt_string(&gt, mapping)),
        Value::Genotype(genotype) => Value::Genotype(
            genotype
                .as_ref()
                .iter()
                .map(|allele| {
                    let position = allele
                        .position()
                        .map(|index| mapping.get(&index).copied().unwrap_or(index));
                    GenotypeAllele::new(position, allele.phasing())
                })
                .collect(),
        ),
        other => other,
    }
}

/// Remap genotype indices in a GT string (e.g., "0/1" -> "1/0").
/// Keeps the separators (/, |), missing alleles, and indices absent from `mapping`.
pub fn remap_gt_string(gt: &str, mapping: &HashMap<usize, usize>) -> String {
    let mut result = String::with_capacity(gt.len());
    for token in gt.split_inclusive(['/', '|']) {
        let allele = token.trim_end_matches(['/', '|']);
        match allele
            .parse::<usize>()
            .ok()
            .and_then(|index| mapping.get(&index))
        {
            Some(new_index) => result.push_str(&new_index.to_string()),
            None => result.push_str(allele),
        }
        result.push_str(&token[allele.len()..]);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_remap_gt_string() {
        let mut mapping = HashMap::new();
        mapping.insert(0, 1); // 0 -> 1
        mapping.insert(1, 0); // 1 -> 0
        mapping.insert(2, 2); // 2 -> 2

        assert_eq!(remap_gt_string("0/1", &mapping), "1/0");
        assert_eq!(remap_gt_string("1|2", &mapping), "0|2");
        assert_eq!(remap_gt_string("./0", &mapping), "./1");
        assert_eq!(remap_gt_string("0", &mapping), "1");
        assert_eq!(remap_gt_string("./.", &mapping), "./.");

        // An index can gain a digit when the old REF is inserted among the ALTs.
        mapping.insert(9, 10);
        assert_eq!(remap_gt_string("0/9", &mapping), "1/10");
        assert_eq!(remap_gt_string("10/9", &mapping), "10/10");
    }

    #[test]
    fn remaps_genotypes_as_the_vcf_reader_yields_them() {
        let data = "\
##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/0
1\t200\t.\tA\tG\t.\t.\t.\tGT\t0|1
1\t300\t.\tA\tG\t.\t.\t.\tGT\t./1
";
        let mut reader = vcf::io::Reader::new(data.as_bytes());
        let header = reader.read_header().unwrap();
        let mapping = HashMap::from([(0, 1), (1, 0)]);

        let remapped: Vec<Vec<Option<usize>>> = reader
            .record_bufs(&header)
            .map(|record| {
                let samples = remap_sample_genotypes(record.unwrap().samples(), &mapping);
                let sample = samples.values().next().unwrap();
                match sample.values().first() {
                    Some(Some(Value::Genotype(genotype))) => {
                        genotype.as_ref().iter().map(|a| a.position()).collect()
                    }
                    other => panic!("unexpected genotype value: {other:?}"),
                }
            })
            .collect();

        assert_eq!(
            remapped,
            [
                vec![Some(1), Some(1)],
                vec![Some(1), Some(0)],
                vec![None, Some(0)]
            ]
        );
    }
}
