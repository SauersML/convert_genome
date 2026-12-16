"""Compare two builds of convert_genome on made-up files lifted between the real genomes."""
import itertools
import os
import random
import re
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from difference import tell

OLD, NEW, CACHE, WORK = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
WORK.mkdir()
R = random.Random(37)


def in_order(name):
    """The genome with an index in the usual order of chromosomes, because older builds follow the index."""
    link = WORK / name
    link.symlink_to((CACHE / "refs" / name).resolve())

    def place(line):
        contig = line.split("\t")[0].removeprefix("chr").upper()
        rank = {"X": 23, "Y": 24, "M": 25}.get(contig) or (int(contig) if contig.isdigit() else 2**32)
        return rank, contig if rank == 2**32 else ""

    lines = (CACHE / "refs" / f"{name}.fai").read_text().splitlines(keepends=True)
    Path(f"{link}.fai").write_text("".join(sorted(lines, key=place)))
    return link


HG19, HG38 = in_order("hg19.fa"), in_order("hg38.fa")
CONTIGS = ["chr21", "chr22", "chrX", "chrY"]


def load(fasta, contigs):
    genome = {}
    for line in Path(f"{fasta}.fai").read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")
        if name in contigs:
            with fasta.open("rb") as f:
                f.seek(int(offset))
                body = f.read(int(length) // int(bases) * int(width) + int(length) % int(bases))
            genome[name] = body.replace(b"\n", b"").upper().decode()
            assert len(genome[name]) == int(length), name
    return genome


def changed(chain, old, new):
    """1-based positions whose base differs after lifting along the chains to the same contig."""
    found, on = {name: [] for name in old}, False
    for line in chain.open():
        part = line.split()
        if not part:
            on = False
        elif part[0] == "chain":
            name, on = part[2], part[2] in old and part[7] == part[2] and part[9] == "+"
            t, q = int(part[5]), int(part[10])
        elif on:
            size = int(part[0])
            for i in range(0, size, 500):
                a, b = old[name][t + i:t + min(size, i + 500)], new[name][q + i:q + min(size, i + 500)]
                if a != b:
                    found[name] += [(t + i + j + 1, y) for j, (x, y) in enumerate(zip(a, b)) if x != y and x in "ACGT" and y in "ACGT"]
            if len(part) == 3:
                t, q = t + size + int(part[1]), q + size + int(part[2])
    return found


def other(*bases):
    return R.choice([b for b in "ACGT" if b not in bases])


def sites(old, differing, count):
    """Sorted places: known changes of the reference, and random ones."""
    chosen = {}
    for name, sequence in old.items():
        for position in R.sample(range(1, len(sequence) - 20), count):
            if sequence[position - 1] in "ACGT":
                chosen[name, position] = other(sequence[position - 1])
        for position, base in R.sample(differing[name], min(count, len(differing[name]))):
            chosen[name, position] = base
    return [(name, position, alt) for (name, position), alt in sorted(chosen.items())]


def array(old, places, naming):
    rows = ["# rsid\tchromosome\tposition\tgenotype"]
    for name, position, alt in places:
        ref = old[name][position - 1]
        # A homozygote of the complement looks like the other strand, and a file may have few of them.
        is_complement = {ref, alt} in ({"A", "T"}, {"C", "G"})
        genotype = R.choice([ref * 2, ref * 2, ref + alt, alt + ref, "--", ref] + ([] if is_complement else [alt * 2, alt]))
        rows.append(f"rs{position}\t{naming(name)}\t{position}\t{genotype}")
    return "\n".join(rows) + "\n"


def vcf(old, places, naming, meta="", blocks=False, shuffle=False):
    head = ('##fileformat=VCFv4.2\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n##FILTER=<ID=low,Description="low">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
            + meta + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
    rows, last = [], (None, 0)
    for i, (name, position, alt) in enumerate(places):
        if last[0] == name and position <= last[1]:
            continue
        ref, kind = old[name][position - 1], R.random()
        alts, end = [alt], position
        if kind < 0.1:
            alts = [alt, other(ref, alt)]
        elif kind < 0.15:
            alts = [ref + "".join(R.choices("ACGT", k=3))]
        elif kind < 0.22:
            end = position + R.randint(1, 8)
            alts, ref = [ref], old[name][position - 1:end]
        elif kind < 0.3:
            alts = []
        elif kind < 0.34:  # REF and ALT swapped
            alts, ref = [ref], alt
        if set(ref) - set("ACGT"):
            continue
        genotype = R.choice(["0/0", "0/1", "1/1", "1|0", "./.", "0/0", "1", f"0/{len(alts)}"]) if alts else R.choice(["0/0", "./.", "0"])
        depth = 0 if genotype == "0/0" and R.random() < 0.3 else R.randint(1, 60)
        rows.append([naming(name), position, ".", ref, ",".join(alts) or ".", ".", R.choice(["PASS", "PASS", ".", "low"]), ".", "GT:DP", f"{genotype}:{depth}"])
        last = name, end
        following = places[i + 1] if i + 1 < len(places) else (None, 0)
        if blocks and following[0] == name and following[1] - end > 2 and R.random() < 0.8:
            stop = R.choice([following[1] - 1, R.randint(end + 1, following[1] - 1)])
            depth = R.choice([0, 12, 12, 12])
            rows.append([naming(name), end + 1, ".", old[name][end], "<NON_REF>", ".", ".", f"END={stop}", "GT:DP", f"0/0:{depth}"])
    if shuffle:
        R.shuffle(rows)
    return head + "".join("\t".join(map(str, row)) + "\n" for row in rows)


def put(name, text):
    (WORK / name).write_text(text)
    return str(WORK / name)


def run(binary, folder, args):
    """Every output, without the date and time, and how the run ended."""
    folder.mkdir(parents=True)
    done = subprocess.run([binary, args[0], "out", *args[1:], "--min-emitted-variants", "0"], cwd=folder, capture_output=True, text=True)
    log = re.sub(r"\x1b\[[0-9;]*m", "", done.stdout + done.stderr)
    result = {"exit": done.returncode, "error": log[log.find("Error:"):] if "Error:" in log else "",
              "warnings": "\n".join(sorted(re.sub(r"^\S+\s+", "", line) for line in log.splitlines() if " WARN " in line))}
    for file in list(folder.rglob("*")):
        if file.is_file():
            result[str(file.relative_to(folder))] = re.sub(rb'"timestamp": "[^"]*"', b"", file.read_bytes())
            file.unlink()
    return result


def short(name):
    return name[3:]


old, new = load(HG19, CONTIGS), load(HG38, CONTIGS)
to_new = changed(CACHE / "chains/hg19ToHg38.over.chain", old, new)
print("changed bases:", {name: len(found) for name, found in to_new.items()}, flush=True)
assert all(to_new.values())
places = sites(old, to_new, 3000)
few = sites(old, to_new, 400)
HOMREF = "##pgsAbsentGenotypes=HomRef\n"
lengths = "".join(f"##contig=<ID={name},length={len(bases)}>\n" for name, bases in old.items())
arrays = {"array": put("array.txt", array(old, places, short)), "array_23": put("array_23.txt", array(old, few, lambda n: {"chrX": "23", "chrY": "24"}.get(n, short(n))))}
vcfs = {
    "plain": put("plain.vcf", vcf(old, places, str, lengths)),
    "shuffled": put("shuffled.vcf", vcf(old, places, short, shuffle=True)),
    "complete": put("complete.vcf", vcf(old, few, str, HOMREF)),
    "two_names": put("two_names.vcf", vcf(old, few, lambda n: R.choice(["X", "XY", "chrX"]) if n == "chrX" else short(n), HOMREF, shuffle=True)),
    "gvcf": put("gvcf.vcf", vcf(old, few, str, lengths, blocks=True)),
    "complete_gvcf": put("complete_gvcf.vcf", vcf(old, few, short, HOMREF, blocks=True)),
}
TO38 = ["--reference", str(HG38), "--reference-fai", f"{HG38}.fai", "--input-build", "GRCh37"]
TO19 = ["--reference", str(HG19), "--reference-fai", f"{HG19}.fai", "--input-build", "GRCh38", "--output-build", "GRCh37"]
first = run(OLD, WORK / "first", [vcfs["plain"], *TO38, "--sex", "female"])
assert first["exit"] == 0, first["error"]
panel = ["##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
for row in first["out"].decode().splitlines():
    field = row.split("\t")
    if row[0] != "#" and len(field[3]) == 1 and re.fullmatch("[ACGT]", field[4]) and R.random() < 0.7:
        alts = R.choice([[field[4]], [field[4]], [other(field[3], field[4])], [field[4], other(field[3], field[4])]])
        panel.append("\t".join([*field[:2], ".", field[3], ",".join(alts), ".", ".", "."]))
print(len(panel) - 1, "panel sites", flush=True)
assert len(panel) > 1000
panel = put("panel.vcf", "\n".join(panel) + "\n")

to_old = changed(CACHE / "chains/hg38ToHg19.over.chain", new, old) if (CACHE / "chains/hg38ToHg19.over.chain").exists() else to_new
back = sites(new, {name: [p for p in found if p[0] < len(new[name]) - 20 and new[name][p[0] - 1] not in ("N", p[1])] for name, found in to_old.items()}, 400)
backs = {"array_back": put("array_back.txt", array(new, back, short)), "complete_back": put("complete_back.vcf", vcf(new, back, str, HOMREF))}

cases = []
for (name, file), form, sex in itertools.product(arrays.items(), ("vcf", "bcf", "plink"), ("male", "female", None)):
    cases.append((f"{name} {form} {sex}", [file, *TO38, "--format", form, *(["--sex", sex] if sex else [])]))
for (name, file) in arrays.items():
    cases.append((f"{name}, build not declared", [file, *TO38[:4], "--sex", "female"]))
for (name, file), form, sex, extra in itertools.product(vcfs.items(), ("vcf", "bcf"), ("male", "female"), ([], ["--variants-only"], ["--set-failed-calls-missing"])):
    cases.append((f"{name} {form} {sex} {' '.join(extra)}", [file, *TO38, "--format", form, "--sex", sex, *extra]))
for (name, file) in vcfs.items():
    cases.append((f"{name} without a sex", [file, *TO38]))
for (name, file), form in itertools.product({**arrays, **vcfs}.items(), ("vcf", "bcf")):
    cases.append((f"{name} on a panel {form}", [file, *TO38, "--format", form, "--sex", "female", "--panel", panel]))
for (name, file), sex in itertools.product(backs.items(), ("male", "female")):
    cases.append((f"{name} {sex}", [file, *TO19, "--sex", sex]))


def both(numbered):
    number, (label, args) = numbered
    return label, args, run(OLD, WORK / f"{number}/old", args), run(NEW, WORK / f"{number}/new", args)


tally, counts, errors, bad = Counter(), Counter(), Counter(), 0
worked = set()
with ThreadPoolExecutor(4) as pool:
    for label, args, a, b in pool.map(both, enumerate(cases)):
        tally["runs"] += 1
        if a["exit"]:
            errors[label.split()[0].strip(",") + ": " + re.sub(r"\d+", "#", " / ".join(a["error"].split("\n")))[:300]] += 1
        else:
            worked.add(label.split()[0].strip(","))
        for key in sorted(a.keys() | b.keys()):
            if a.get(key) == b.get(key):
                tally["same"] += 1
                continue
            if a.get(key) != run(OLD, WORK / f"again {label} {key}".replace("/", "_"), args).get(key):
                tally["not repeatable with the old build"] += 1
                continue
            bad += 1
            what, examples = tell(*(v.encode() if isinstance(v, str) else v if isinstance(v, bytes) else str(v).encode() for v in (a.get(key), b.get(key))))
            tally["different: " + what] += 1
            if tally["different: " + what] <= 6:
                print("DIFFERENT", what, "|", label, "|", key)
                print(examples)
        for key, value in a.items():
            if key.endswith("_report.json"):
                for field, number in re.findall(rb'"(\w+)": (\d+),?\n', value):
                    counts[field.decode()] += int(number)

print(len(cases), "cases;", dict(tally))
print("old build's counters, summed:", dict(counts))
print("runs of the old build that ended with an error:", dict(errors))
for needed in ("changed_reference_records", "calls_without_reads", "liftover_unmapped", "liftover_incompatible", "emitted_records"):
    if not counts[needed]:
        bad += 1
        print("NEVER HAPPENED:", needed)

if never := (arrays.keys() | vcfs.keys() | backs.keys()) - worked:
    bad += 1
    print("EVERY RUN FAILED FOR:", sorted(never))

# The comparison must notice one changed genotype.
text = Path(vcfs["plain"]).read_text()
altered = put("altered.vcf", text.replace("\t0/1:", "\t1/1:", 1))
args = [*TO38, "--sex", "female"]
if run(NEW, WORK / "altered", [altered, *args])["out"] == run(NEW, WORK / "unaltered", [vcfs["plain"], *args])["out"]:
    bad += 1
    print("ONE CHANGED GENOTYPE WAS NOT NOTICED")
print("END", "failed" if bad else "passed")
sys.exit(bool(bad))
