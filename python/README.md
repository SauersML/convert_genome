# convert_genome (Python)

Python bindings for [convert_genome](https://github.com/SauersML/convert_genome).
It converts consumer genotype files (23andMe, AncestryDNA, MyHeritage, deCODEme),
GenomeStudio reports, VCF and BCF to VCF, BCF or PLINK 1.9, with build detection,
sex inference, liftover and harmonisation to a panel.

```bash
pip install convert_genome
```

```python
import convert_genome

build = convert_genome.detect_build("23andme.txt")["build"]  # "GRCh37", "GRCh38" or None
sex = convert_genome.infer_sex("23andme.txt", build=build)["sex"]  # "male", "female" or "unknown"
counts = convert_genome.convert("23andme.txt", "out.vcf", assembly="GRCh38", input_build=build, sex=sex)
print(counts["emitted_records"])
```

`convert` settles the build and the sex itself if you leave them out, and gives the sex
back as `counts["sex"]`. `infer_sex` detects a build that you leave out. A build that
is not clear is never guessed: `detect_build` gives `None`, and the other two raise an
error. The code runs inside the Python process, and other threads go on meanwhile. A
failed conversion raises `RuntimeError`, a wrong option `ValueError`.

Options of `convert`, all by keyword:

| option | meaning |
| --- | --- |
| `assembly` | build of the output, `"GRCh38"` by default |
| `input_build` | build of the input; detected if left out |
| `input_format` | `"dtc"`, `"genome-studio"`, `"vcf"` or `"bcf"`; detected if left out |
| `output_format` | `"vcf"` (default), `"bcf"` or `"plink"` |
| `reference`, `reference_fai` | a local FASTA file and its index; downloaded if left out |
| `panel` | a VCF or BCF to harmonise to |
| `sample` | the sample's name in the output |
| `sex` | `"male"`, `"female"` or `"unknown"`; inferred if left out |
| `standardize` | normalise chromosome names, positions and alleles |
| `variants_only` | leave out sites that equal the reference |
| `set_failed_calls_missing` | write calls that failed a filter as missing |
| `alleles_as_written` | take an array's alleles as written, also if its markers are on both strands |
