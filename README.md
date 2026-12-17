# convert_genome

[![Crates.io](https://img.shields.io/crates/v/convert_genome.svg)](https://crates.io/crates/convert_genome)
[![docs.rs](https://img.shields.io/docsrs/convert_genome)](https://docs.rs/convert_genome)
[![CI](https://github.com/SauersML/convert_genome/actions/workflows/ci.yml/badge.svg)](https://github.com/SauersML/convert_genome/actions/workflows/ci.yml)

`convert_genome` converts genomes in one format to another. This includes, for example, direct-to-consumer (DTC) genotype exports (23andMe, AncestryDNA, MyHeritage, etc.) into standard [VCF](https://samtools.github.io/hts-specs/VCFv4.5.pdf), [BCF](https://samtools.github.io/hts-specs/BCFv2_qref.pdf), or [PLINK](https://www.cog-genomics.org/plink/1.9/formats) binary formats. The converter supports remote references via HTTP(S) and handles compressed `.gz` and `.zip` archives. You can also convert from one genome build from another. It automatically detects genome builds, infers biological sex, handles coordinate liftovers, and harmonizes alleles against reference panels.

## Installation

### Automatic Install (Recommended)
Installs the latest binary for your platform (macOS/Linux/Windows):
```bash
# macOS / Linux / Windows (Git Bash)
curl -fsSL https://raw.githubusercontent.com/SauersML/convert_genome/main/install.sh | bash
```
On Linux the binary needs glibc 2.28 or newer, as in Debian 10, Ubuntu 20.04 and RHEL 8.

## Core Capabilities

1.  **Format Conversion**: Transforms generic CSV/TSV genotype tables into compliant VCF v4.5, BCF v2.2, or PLINK 1.9 binary formats.
2.  **Smart Input Handling**: Transparently handles plain text, GZIP-compressed files, and ZIP archives.
3.  **Automatic Inference**:
    *   **Genome Build**: Detects if input is GRCh37/hg19 or GRCh38/hg38 from its bases, on whichever strand they are reported. The run stops if neither build clearly fits better; `--input-build` names the build instead.
    *   **Biological Sex**: Infers sex based on X-chromosome heterozygosity and Y-chromosome variant density (needed to determine ploidy for VCF).
    *   **Strand Orientation**: Detects if a DTC file is reported on the forward or reverse strand relative to the reference. A file that mixes both strands is refused: more than 90% of the informative SNPs must agree on one, in the whole file and on every chromosome that has at least 50 of them. A file with fewer than 50 is refused, because they do not tell its strand; `--alleles-as-written` takes its alleles as they are. The mitochondrion is not checked.
4.  **Automatic Liftover**: If the detected input build differs from the requested output assembly (e.g., input is hg19, output is GRCh38), the tool automatically downloads UCSC chain files and lifts coordinates over.
5.  **Standardization & Harmonization**:
    *   **Allele Polarization**: Swaps REF/ALT alleles to match the provided reference genome.
    *   **Ploidy Enforcement**: Enforces correct haploid/diploid states for sex chromosomes based on sex and Pseudoautosomal Regions (PAR).
    *   **Panel Alignment**: Aligns alleles against an external reference VCF (e.g., 1000 Genomes) to resolve strand ambiguity (A/T and C/G SNPs).

---

## Usage Logic & Behavior

### Input Parsing
The tool automatically detects the input format. It supports:
*   **DTC Formats**: 23andMe, AncestryDNA (5-column), MyHeritage (CSV), deCODEme (6-column with strand), and generic whitespace-delimited formats.
*   **Standard Formats**: VCF and BCF inputs are also supported for normalization/liftover tasks. A `0/0` with a depth (`DP`) of 0 is read as missing, unless the sample has a dosage (`DS`) or probabilities (`GP`): one person cut out of a joint call has these where only others had reads. Any call whose `GP` is all 0 is missing too, as in PLINK 2, unless the sample has a `DS`. The summary says how many there were. A record that cannot be read is skipped, but stops the run if the header says `##pgsAbsentGenotypes=HomRef`, because its site would count as homozygous reference.

**Compression**: Inputs can be `.gz`, `.zip`, bgzipped, or some combination thereof. A compressed file that ends too early is refused, and so is a bgzipped one without the empty block that `bgzip` writes at its end.

### Genome Build Detection & Liftover
The conversion pipeline uses a specific logic flow to ensure coordinates are correct:

1.  **Detection**: The tool samples variants from the input and checks concordance against known reference alleles for both `GRCh37` and `GRCh38`.
2.  **Trigger**: The user specifies a *target* `--output-build` (default: `GRCh38`).
3.  **Action**:
    *   If **Input Build == Target Assembly**, conversion proceeds directly.
    *   If **Input Build != Target Assembly**, the "Liftover Engine" is engaged.
4.  **Liftover Execution**:
    *   Required chain files (e.g., `hg19ToHg38.over.chain.gz`) are automatically downloaded from UCSC to a local cache.
    *   Coordinates are remapped. Records on inverted segments are reverse-complemented, and indels there are re-anchored and left-aligned.
    *   Mitochondrial positions on the revised Cambridge sequence (`MT`, and every DTC export) are the same in both builds and pass through unchanged. UCSC's hg19 calls an older sequence `chrM`, with other bases at the same positions. With `--standardize` or `--panel`, calls on the one are dropped if the reference has the other. If the header of a GRCh37 file gives no length for `chrM`, it is the sequence that has all of the file's REF bases there. If both or neither have them, the mitochondrial records are left out.
    *   **Fail-Closed Behavior**: Variants that map to multiple locations (ambiguous), do not map at all, or "straddle" chain boundaries (split indels) are discarded, and so are indels where the two builds differ in length, because the new build may already have the inserted or deleted bases. This is done to preserve data integrity. If no chain file can be loaded for the pair of builds, the run fails.
    *   **Wrong Strand**: REF always fits the new build after lifting, so a VCF's SNVs are compared with the reference of their own build first. One that fits it only on the other strand, or not at all, is dropped and counted. Records whose REF and ALT are exchanged fit. An A/T or C/G record fits on either strand, so the share of the others is what tells whether a file is reversed. This needs the old build's reference, which is downloaded the first time.
    *   **Two Places That Become One**: Where records of two places in the old build lift to the same site, it is written once: with the call if both have the same one, and as `./.` if they contradict each other.
    *   **Changed Reference Bases**: At some sites the builds have different bases. A VCF that lists only differences has no record where the person has the old build's base twice, and without one the new build's base would be assumed. If the header says `##pgsAbsentGenotypes=HomRef`, and inside the reference blocks of a gVCF, such sites get a record with the genotype `1/1` and the INFO flag `REFCHANGED`, or `./.` where the input does not settle it. Without that header line nothing is added, because the tool cannot know whether the file is complete. If you cannot know either, add the line and drop these records later. Sequence that only the new build has stays without records. To compare the builds, the tool reads the whole reference of both, and downloads the old one the first time (about 900 MB for GRCh37).

### Sex Inference & Ploidy
Unless explicitly overridden via flags, the tool infers sex to ensure correct VCF representation:
*   **Female**: X is Diploid, Y is absent (or filtered).
*   **Male**: X and Y are Haploid, *except* in Pseudoautosomal Regions (PAR1/PAR2), where they remain Diploid.
*   **Mitochondrial (MT)**: Always treated as Haploid.
*   **Unknown**: X is Diploid, Y is Haploid except in the Pseudoautosomal Regions.

The sex is only inferred from enough evidence: the heterozygosity of X shows one or two copies, and the Y sites show whether there is a Y. With too few sites, or if the two contradict each other, the sex is unknown, and the run says so. It cannot be inferred from positions in another build than GRCh37 and GRCh38: such a run needs `--sex`. The cut-offs come from two arrays and have not been tested on others, so pass `--sex` when you know the sex.

### Allele Standardization (Polarization)
When `--standardize` is enabled, the tool ensures the `REF` allele in the output VCF matches the FASTA reference provided.
*   If the input reports "A" but the Reference genome says "G":
    *   The tool checks if the "A" is a valid ALT.
    *   It swaps the alleles (REF becomes G, ALT becomes A) and updates the Genotype (GT) indices (e.g., `0/0` -> `1/1`).
*   Synthetic IDs are generated for variants lacking identifiers (formatted as `chrom:pos:ref:alt`).

### Panel Harmonization
For preparing data for imputation (e.g., Beagle), strand ambiguity is a major issue (e.g., an A/T SNP is indistinguishable from a T/A SNP if the strand is unknown).
*   By providing a `--panel` (VCF/BCF), the tool checks if the input alleles match the panel's alleles.
*   It attempts to align the input to the panel, flipping strands if necessary.
*   It outputs a "padded" panel containing any novel alleles found in the user data, ensuring the reference panel and target VCF are perfectly compatible for imputation tools.
*   The panel's sites inside a gVCF's blocks get the block's genotype: homozygous reference, or missing where it has no call, or where a depth or quality of 0 says that there was no data.
*   A gVCF, or a file that declares itself complete, cannot be lifted and aligned to a panel in one run. It does not name its homozygous reference sites one by one, and the new build reads another base at some of them, so the run stops.

---

## Output Formats

### VCF (Variant Call Format)
*   **Version**: 4.5.
*   **Encoding**: Standard GT (Genotype) field.
*   **Metadata**: Headers include assembly, conversion software version, and date.
*   **Symbolic Alleles**: Large deletions/insertions are normalized to `<DEL>` or `<INS>` symbolic alleles with `SVTYPE` info fields.

### BCF (Binary Call Format)
*   **Version**: 2.2.
*   **Behavior**: The same records as VCF, compressed. No index is written.

### PLINK 1.9 (Binary)
Produces a file trio using the output filename as a prefix:
1.  **`.bed`**: Primary binary genotype matrix.
2.  **`.bim`**: Variant information (Chromosome, SNP ID, cM, Position, Allele 1, Allele 2).
    *   *Note*: Allele 1 is REF and Allele 2 is ALT. A site without an ALT, such as a homozygous reference call, has `0` as Allele 2, PLINK's code for an unknown allele. `--variants-only` leaves these sites out.
3.  **`.fam`**: Sample information (FID, IID, Paternal ID, Maternal ID, Sex, Phenotype).
    *   *Note*: Sex is encoded as 1 (Male) or 2 (Female). Phenotype is set to -9 (Missing).

### Run Report (`_report.json`)
Every execution produces a sidecar JSON file containing a comprehensive audit trail:
*   **Inference Results**: What sex and build were detected.
*   **Statistics**: Total records, valid records, filtered variants.
*   **Liftover Details**: Specific counts for unmapped variants, ambiguous mappings, or reference mismatches.
*   **Panel Stats**: How many sites were harmonized vs. novel.

---

## CLI Options Overview

The tool is controlled via a unified command-line interface.

```bash
convert_genome INPUT OUTPUT [OPTIONS]
convert_genome INPUT --output-dir DIR [OPTIONS]
```

**Required:**
*   `INPUT`: Path to the genotype file.
*   `OUTPUT` (or `--output-dir`): Destination for the converted data (`--output-dir` writes `genotypes.vcf`, and also `panel.vcf` when `--panel` is used).

**Optional:**
*   `--reference`: Path/URL to the reference FASTA. If omitted, the tool downloads a known
    reference for the target assembly when it needs one (e.g., standardization, liftover,
    or DTC inputs).

**Key Flags:**
*   `--format`: `vcf`, `bcf`, or `plink`.
*   `--output-build`: The **target** assembly (e.g., `GRCh38`). Drives liftover.
*   `--input-build`: The assembly the input is in, when known. Skips build detection.
*   `--sex`: Override automatic sex inference (`male`, `female` or `unknown`).
*   `--standardize`: Enable reference-based allele polarization and normalization.
*   `--panel`: Path to a VCF/BCF reference panel for harmonization.
*   `--variants-only`: Output only sites where the sample differs from the reference.
*   `--set-failed-calls-missing`: Write genotypes that failed a filter as missing.
*   `--alleles-as-written`: Take an array file's alleles as they are written, also if its markers are on both strands, as in reports that have only Forward alleles. Markers on the minus strand come out with the wrong bases, so use it only if a later step settles the strand of each marker.

**Calls that failed a filter:** A record has failed when its FILTER names anything but `PASS`; `.` means that it was not filtered. Failed calls are used like all others, and the run says how many there were and which filters they failed. With `--set-failed-calls-missing` their genotypes come out as missing. VCF and BCF output keep the FILTER in both cases. PLINK files have no place for it, so a failed call that was used looks like any other there. Use the option for a single genome from a sequencing lab, where a failed filter marks calls that are often wrong. A name that the input's header does not describe gets a header line, and the run names it.

---

## Library Usage (API Concepts)

For Rust developers, the core logic is exposed via the `conversion` module. The primary entry point is the `convert_dtc_file` function, driven by a configuration struct.

### `ConversionConfig`
The configuration object controls the entire pipeline state. `ConversionConfig::new(input, output)` fills in the command line's defaults:
*   **Paths**: Input, output, reference FASTA, and optional panel paths.
*   **Format Enums**: `InputFormat` (DTC/VCF/BCF) and `OutputFormat`.
*   **Biological Context**: `Sex` enum and `assembly` string.
*   **Flags**: `standardize` (bool), `include_reference_sites` (bool).

### `convert_dtc_file(config: ConversionConfig) -> Result<ConversionSummary>`
This function executes the pipeline:
1.  **Pre-scan**: Reads a subset of the file to run the Inference Engine (Sex/Build).
2.  **Resource Loading**: Fetches/Loads reference genomes, chain files, and panels.
3.  **Source Iterator**: Wraps the input in a smart iterator that handles parsing, sorting, and initial validation.
4.  **Transformation Stream**:
    *   **Liftover Adapter**: If chains are loaded, maps coordinates on-the-fly.
    *   **Standardizer**: Polarizes alleles against the loaded ReferenceGenome.
    *   **Harmonizer**: Aligns against the PaddedPanel.
5.  **Writing**: Streams processed records to the specific output writer (VCF/BCF/PLINK).

### `ConversionSummary`
The return object provides precise metrics on the run, useful for quality control or integration testing:
*   `total_records` vs `emitted_records`.
*   `sex`: The sex that was named or inferred.
*   `liftover_unmapped`: Count of variants lost due to missing chain mappings.
*   `liftover_snvs_checked`, `liftover_other_strand`, `liftover_source_mismatch`: Count of a VCF's SNVs that were compared with their own build before lifting, and of those dropped because they fit it only on the other strand or not at all.
*   `liftover_contradictory`: Count of sites written as `./.` because two places of the input lift to them and contradict each other.
*   `changed_reference_records`: Count of records marked `REFCHANGED`, which liftover added. The counts of emitted records leave them out.
*   `invalid_genotypes`: Count of malformed input lines.
*   `reference_failures`: Count of sites where reference lookup failed.
