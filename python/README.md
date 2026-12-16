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

counts = convert_genome.convert("23andme.txt", "out.vcf", assembly="GRCh38", standardize=True)
counts["emitted_records"]

convert_genome.detect_build("23andme.txt")["build"]   # "GRCh37", "GRCh38" or None
convert_genome.infer_sex("23andme.txt", build="GRCh37")["sex"]  # "male", "female" or "unknown"
```

These run the Rust code inside the Python process, and other threads go on
meanwhile. Errors are raised as `RuntimeError`, a wrong option as `ValueError`.

Options of `convert`, all by keyword:

| option | meaning |
| --- | --- |
| `assembly` | build of the output, `"GRCh38"` by default |
| `input_build` | build of the input; detected if left out |
| `input_format` | `"dtc"`, `"genomestudio"`, `"vcf"` or `"bcf"`; detected if left out |
| `output_format` | `"vcf"` (default), `"bcf"` or `"plink"` |
| `reference`, `reference_fai` | a local FASTA file and its index; downloaded if left out |
| `panel` | a VCF or BCF to harmonise to |
| `sample` | the sample's name in the output |
| `standardize` | normalise chromosome names, positions and alleles |
| `variants_only` | leave out sites that equal the reference |
| `set_failed_calls_missing` | write calls that failed a filter as missing |

## Running the command line program

`subprocess_convert` and `Converter` run the `convert_genome` program instead
(`cargo install convert_genome`; pass `binary=` if it is not on the `PATH`). They
also take `sex=` and `output_dir=`, and return the program's report as a
`ConversionResult`:

```python
from convert_genome import Converter, OutputFormat, Sex

plan = (
    Converter(input="raw.txt", output_dir="out/", format=OutputFormat.PLINK)
    .with_assembly("GRCh38")
    .with_panel("panel.vcf.gz")
    .with_sex(Sex.MALE)
)
plan.argv()          # the command
result = plan.run()  # raises ConvertGenomeError if it fails
result.statistics.emitted_records
result.output_paths  # the files it wrote
```
