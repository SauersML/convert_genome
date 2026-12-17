"""Run the example of README.md on a made-up person and reference, without the network."""

import random
import re
import sys
from pathlib import Path

import pytest

import convert_genome

README = Path(__file__).parents[1] / "README.md"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


@pytest.fixture
def sites(tmp_path, monkeypatch):
    """Write 23andme.txt, a man's calls on GRCh38, and put both references where a download would go."""
    if sys.platform != "linux":
        pytest.skip("the cache folder is elsewhere")
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    refs = tmp_path / "convert_genome" / "refs"
    refs.mkdir(parents=True)
    rng = random.Random(1)
    # Contig, first base, length and distance of the calls. On X and Y they lie beyond the pseudoautosomal region,
    # and on X far apart, because neighbours are inherited together and count as one.
    contigs = [("1", 0, 60_000, 10), ("X", 3_000_000, 2_500_000, 1_250), ("Y", 3_000_000, 20_000, 10)]
    for name in ("hg19", "hg38"):
        genome = {
            chrom: "N" * start + "".join(rng.choices("ACGT", k=length)) for chrom, start, length, _ in contigs
        }
        (refs / f"{name}.fa").write_text("".join(f">chr{chrom}\n{bases}\n" for chrom, bases in genome.items()))
    lines = []
    for chrom, start, _, step in contigs:
        bases = genome[chrom]
        for i in range(start, len(bases), step):
            het = chrom == "1" and i % 30 == 0
            genotype = bases[i] + TRANSITION[bases[i]] if het else bases[i] * (2 if chrom == "1" else 1)
            lines.append(f"rs{len(lines) + 1}\t{chrom}\t{i + 1}\t{genotype}\n")
    Path("23andme.txt").write_text("# rsid\tchromosome\tposition\tgenotype\n" + "".join(lines))
    return len(lines)


def test_the_example_in_the_readme(sites):
    [example] = re.findall(r"```python\n(.*?)```", README.read_text(), re.S)
    found = {}
    exec(example, found)

    assert (found["build"], found["sex"]) == ("GRCh38", "male")
    records = [line.split("\t") for line in Path("out.vcf").read_text().splitlines() if not line.startswith("#")]
    assert len(records) == found["counts"]["emitted_records"] == sites
    assert found["counts"]["variant_records"] == sum(record[4] != "." for record in records) == 2000
    genotypes = {(record[0].removeprefix("chr"), record[9].split(":")[0]) for record in records}
    assert genotypes == {("1", "0/0"), ("1", "0/1"), ("X", "0"), ("Y", "0")}


def test_a_build_left_out_is_detected_and_never_guessed(sites):
    assert convert_genome.infer_sex("23andme.txt") == convert_genome.infer_sex("23andme.txt", build="GRCh38")
    few = Path("23andme.txt").read_text().splitlines(keepends=True)[:6]
    Path("few.txt").write_text("".join(few))
    assert convert_genome.detect_build("few.txt")["build"] is None
    with pytest.raises(RuntimeError, match="which version of the human genome"):
        convert_genome.infer_sex("few.txt")


@pytest.mark.parametrize("option", ["sex", "input_format", "output_format"])
def test_a_wrong_option_is_a_value_error(option):
    with pytest.raises(ValueError, match="nonsense"):
        convert_genome.convert("in.txt", "out.vcf", **{option: "nonsense"})


def test_a_failed_conversion_is_a_runtime_error(tmp_path):
    with pytest.raises(RuntimeError, match="missing.txt"):
        convert_genome.convert(tmp_path / "missing.txt", tmp_path / "out.vcf", input_build="GRCh38")
