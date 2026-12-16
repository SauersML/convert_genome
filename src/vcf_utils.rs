use noodles::vcf::variant::record::samples::keys::key as format_key;
use noodles::vcf::variant::record_buf::{
    Samples,
    samples::sample::{Value, value::genotype::Allele as GenotypeAllele},
};
use noodles::vcf::variant::{RecordBuf, io::Write as VariantRecordWrite};
use noodles::{bcf, vcf};
use std::collections::HashMap;
use std::io;

/// Write a record without the FORMAT fields that no sample has a value for.
///
/// noodles says that such a list has a length of 0 and writes a value all the same, so that nothing
/// after it can be read, or it stops.
pub fn write_bcf_record<W: io::Write>(
    writer: &mut bcf::io::Writer<W>,
    header: &vcf::Header,
    record: &RecordBuf,
) -> io::Result<()> {
    let samples = record.samples();
    let names = samples.keys().as_ref();
    let is_kept = |&i: &usize| {
        let mut rows = samples.values();
        names[i] == format_key::GENOTYPE
            || rows.any(|sample| matches!(sample.values().get(i), Some(Some(_))))
    };
    let kept: Vec<usize> = (0..names.len()).filter(is_kept).collect();
    if kept.len() == names.len() {
        return writer.write_variant_record(header, record);
    }
    let values = samples
        .values()
        .map(|sample| {
            let value = |&i: &usize| sample.values().get(i).cloned().flatten();
            kept.iter().map(value).collect()
        })
        .collect();
    let samples = Samples::new(kept.iter().map(|&i| names[i].clone()).collect(), values);
    let mut record = record.clone();
    *record.samples_mut() = samples;
    writer.write_variant_record(header, &record)
}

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
/// both hold allele indices and both are remapped. Of the other fields only GQ, DP and MIN_DP are
/// kept: PL, AD and GP hold a value per allele, in the old order.
pub fn remap_sample_genotypes(samples: &Samples, mapping: &HashMap<usize, usize>) -> Samples {
    let keys = samples.keys().as_ref();
    let genotype = keys.get_index_of(format_key::GENOTYPE);
    let others = (0..keys.len()).filter(|&i| matches!(keys[i].as_str(), "GQ" | "DP" | "MIN_DP"));
    let kept: Vec<usize> = genotype.into_iter().chain(others).collect();
    let values = samples
        .values()
        .map(|sample| {
            let value = |&i: &usize| {
                let value = sample.values().get(i).cloned().flatten()?;
                Some(if genotype == Some(i) {
                    remap_genotype_value(value, mapping)
                } else {
                    value
                })
            };
            kept.iter().map(value).collect()
        })
        .collect();
    Samples::new(kept.iter().map(|&i| keys[i].clone()).collect(), values)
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
