//! Panel writer for outputting padded reference panels.
//!
//! This module handles writing the modified (padded) reference panel
//! that includes novel alleles from user data.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use noodles::bcf;
use noodles::core::Position;
use noodles::vcf::{
    self,
    variant::io::Write as VariantWrite,
    variant::record_buf::{AlternateBases, RecordBuf, Samples, samples::Keys},
};

use crate::panel::{PaddedPanel, PanelSite, alternate_chrom_name, is_bcf};

/// Write the panel, a VCF or BCF, with the added ALTs and the novel sites in their places as a VCF.
pub fn write_padded_panel<P: AsRef<Path>>(
    original_panel_path: P,
    padded: &PaddedPanel,
    output_path: P,
) -> Result<()> {
    let original = original_panel_path.as_ref();
    let output = output_path.as_ref();

    let input = crate::smart_reader::open_input(original)
        .with_context(|| format!("failed to open original panel {}", original.display()))?;
    let (mut vcf_reader, mut bcf_reader);
    let header;
    let records: Box<dyn Iterator<Item = std::io::Result<RecordBuf>>> = if is_bcf(original) {
        bcf_reader = bcf::io::Reader::from(input);
        header = bcf_reader.read_header()?;
        Box::new(bcf_reader.record_bufs(&header))
    } else {
        vcf_reader = vcf::io::Reader::new(input);
        header = vcf_reader.read_header()?;
        Box::new(vcf_reader.record_bufs(&header))
    };

    // Create output file
    let out_file = std::fs::File::create(output)
        .with_context(|| format!("failed to create padded panel {}", output.display()))?;

    // Wrap in gzip if needed
    let writer: Box<dyn Write> = if is_gzip_path(output) {
        Box::new(flate2::write::GzEncoder::new(
            BufWriter::new(out_file),
            flate2::Compression::default(),
        ))
    } else {
        Box::new(BufWriter::new(out_file))
    };

    let mut vcf_writer = vcf::io::Writer::new(writer);

    // Write header (same as original)
    vcf_writer.write_header(&header)?;

    let mut records_written = 0u64;
    let mut write = |record: &RecordBuf| -> Result<()> {
        vcf_writer.write_variant_record(&header, record)?;
        records_written += 1;
        if records_written.is_multiple_of(1_000_000) {
            tracing::info!("Written {} panel records...", records_written);
        }
        Ok(())
    };

    let chrom_rank: HashMap<&str, usize> = header
        .contigs()
        .keys()
        .enumerate()
        .map(|(rank, chrom)| (chrom.as_str(), rank))
        .collect();
    let mut novel_sites: Vec<&PanelSite> = padded.novel_sites().collect();
    novel_sites.sort_by(|a, b| compare_places(&chrom_rank, (&a.chrom, a.pos), (&b.chrom, b.pos)));
    let mut novel_sites = novel_sites.into_iter().peekable();

    for result in records {
        let mut record = result?;
        let chrom = record.reference_sequence_name().to_string();
        let pos = record.variant_start().map_or(0, usize::from) as u64;

        while let Some(site) = novel_sites.next_if(|site| {
            compare_places(&chrom_rank, (&site.chrom, site.pos), (&chrom, pos)) == Ordering::Less
        }) {
            write(&site_to_record(site, build_missing_samples(&header)?)?)?;
        }

        if let Some(added_alts) = padded.added_alts(&chrom, pos) {
            let mut alts = record.alternate_bases().as_ref().to_vec();
            alts.extend(added_alts.iter().cloned());
            *record.alternate_bases_mut() = AlternateBases::from(alts);
        }
        if record.samples().values().next().is_none()
            && let Some(samples) = build_missing_samples(&header)?
        {
            *record.samples_mut() = samples;
        }
        write(&record)?;
    }
    for site in novel_sites {
        write(&site_to_record(site, build_missing_samples(&header)?)?)?;
    }

    tracing::info!(
        "Padded panel complete: {} records, {} modified sites, {} novel sites",
        records_written,
        padded.modified_site_count(),
        padded.novel_site_count()
    );

    Ok(())
}

fn is_gzip_path(path: &Path) -> bool {
    path.extension().is_some_and(|extension| {
        ["gz", "bgz", "bgzf"]
            .iter()
            .any(|gzip| extension.eq_ignore_ascii_case(gzip))
    })
}

/// Orders by the header's contigs, then by contig name and position.
fn compare_places(
    chrom_rank: &HashMap<&str, usize>,
    (a_chrom, a_pos): (&str, u64),
    (b_chrom, b_pos): (&str, u64),
) -> Ordering {
    contig_rank(a_chrom, chrom_rank)
        .cmp(&contig_rank(b_chrom, chrom_rank))
        .then_with(|| (a_chrom, a_pos).cmp(&(b_chrom, b_pos)))
}

fn contig_rank(chrom: &str, chrom_rank: &HashMap<&str, usize>) -> usize {
    chrom_rank
        .get(chrom)
        .or_else(|| chrom_rank.get(alternate_chrom_name(chrom).as_str()))
        .copied()
        .unwrap_or(usize::MAX)
}

/// A missing value for every FORMAT field of every sample; `None` when the panel has no samples.
fn build_missing_samples(header: &vcf::Header) -> Result<Option<Samples>> {
    let sample_count = header.sample_names().len();
    if sample_count == 0 {
        return Ok(None);
    }

    // GT comes first in a record that has it.
    let (gt, others): (Vec<String>, Vec<String>) = header
        .formats()
        .keys()
        .cloned()
        .partition(|key| key == "GT");
    let keys: Keys = gt.into_iter().chain(others).collect();
    let key_count = keys.as_ref().len();
    if key_count == 0 {
        anyhow::bail!("panel header has samples but no FORMAT definitions");
    }
    let values = vec![vec![None; key_count]; sample_count];
    Ok(Some(Samples::new(keys, values)))
}

fn site_to_record(site: &PanelSite, samples: Option<Samples>) -> Result<RecordBuf> {
    let pos = Position::try_from(site.pos as usize)
        .map_err(|e| anyhow::anyhow!("invalid position {}: {}", site.pos, e))?;
    let id = site.id.clone().unwrap_or_else(|| {
        let alts = match site.alt_alleles.as_slice() {
            [] => ".".to_string(),
            alts => alts.join(","),
        };
        format!("{}:{}:{}:{}", site.chrom, site.pos, site.ref_allele, alts)
    });
    Ok(RecordBuf::builder()
        .set_reference_sequence_name(site.chrom.clone())
        .set_variant_start(pos)
        .set_ids([id].into_iter().collect())
        .set_reference_bases(site.ref_allele.clone())
        .set_alternate_bases(AlternateBases::from(site.alt_alleles.clone()))
        .set_samples(samples.unwrap_or_default())
        .build())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.3\n\
##contig=<ID=chr1,length=1000>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";
    const ROWS: [&str; 2] = [
        "chr1\t200\trs1\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0",
        "chr1\t300\trs2\tC\tT\t.\tPASS\t.\tGT\t0/0\t0/1",
    ];

    /// The rows of a panel after adding alleles, given as position, REF and ALT.
    fn pad(panel: &Path, added: &[(u64, &str, &str)]) -> Vec<String> {
        let output = panel.with_extension("padded.vcf");
        let mut padded = PaddedPanel::new(crate::panel::PanelIndex::load(panel).unwrap());
        for (position, reference, alt) in added {
            padded.get_or_add_allele_index("chr1", *position, alt, reference);
        }
        write_padded_panel(panel, &padded, output.as_path()).unwrap();
        let text = std::fs::read_to_string(output).unwrap();
        let rows = text.lines().filter(|line| !line.starts_with('#'));
        rows.map(str::to_string).collect()
    }

    #[test]
    fn test_is_gzip_path_extensions() {
        for name in ["panel.vcf.gz", "panel.vcf.bgz", "panel.vcf.bgzf"] {
            assert!(is_gzip_path(Path::new(name)), "{name}");
        }
        assert!(!is_gzip_path(Path::new("panel.vcf")));
    }

    #[test]
    fn added_sites_and_alleles_are_written_in_their_places() {
        let dir = tempfile::tempdir().unwrap();
        let vcf_panel = dir.path().join("from_vcf.vcf");
        let bcf_panel = dir.path().join("from_bcf.bcf");
        let text = format!("{HEADER}{}\n", ROWS.join("\n"));
        std::fs::write(&vcf_panel, &text).unwrap();
        let mut reader = vcf::io::Reader::new(text.as_bytes());
        let header = reader.read_header().unwrap();
        let mut writer = bcf::io::Writer::new(std::fs::File::create(&bcf_panel).unwrap());
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            let record = record.unwrap();
            writer.write_variant_record(&header, &record).unwrap();
        }
        writer.try_finish().unwrap();

        let widened = ROWS[1].replace("\tT\t", "\tT,G\t");
        for panel in [vcf_panel, bcf_panel] {
            let rows = pad(&panel, &[(250, "A", "C"), (300, "C", "G"), (100, "A", "C")]);
            let expected = [
                "chr1\t100\tchr1:100:A:C\tA\tC\t.\t.\t.\tGT\t.\t.",
                ROWS[0],
                "chr1\t250\tchr1:250:A:C\tA\tC\t.\t.\t.\tGT\t.\t.",
                &*widened,
            ];
            assert_eq!(rows, expected, "{}", panel.display());
        }
    }

    #[test]
    fn a_gzipped_panel_is_read_to_its_last_part() {
        let dir = tempfile::tempdir().unwrap();
        let panel = dir.path().join("panel.vcf.gz");
        let mut packed = Vec::new();
        for part in [format!("{HEADER}{}\n", ROWS[0]), format!("{}\n", ROWS[1])] {
            let mut encoder = flate2::write::GzEncoder::new(&mut packed, Default::default());
            encoder.write_all(part.as_bytes()).unwrap();
            encoder.finish().unwrap();
        }
        std::fs::write(&panel, packed).unwrap();
        assert_eq!(pad(&panel, &[]), ROWS);
    }
}
