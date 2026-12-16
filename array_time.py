"""Time and peak memory of two builds on large arrays, in order and shuffled; same output?"""
import hashlib
import os
import random
import re
import subprocess
import sys
import time
from pathlib import Path

OLD, NEW, HG38, WORK = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
SIZES = [int(n) for n in sys.argv[5:]] or [700_000, 4_000_000]
WORK.mkdir()
R = random.Random(2)
fai = [line.split("\t") for line in Path(f"{HG38}.fai").read_text().splitlines()]
length, offset, bases, width = next(tuple(map(int, row[1:5])) for row in fai if row[0] == "chr1")
with HG38.open("rb") as f:
    f.seek(offset)
    body = f.read(length // bases * width + length % bases + 1)
(WORK / "ref.fa").write_bytes(b">chr1\n" + body)
sequence = body.replace(b"\n", b"").upper().decode()
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rows(count):
    for position in R.sample(range(1, length + 1), count + count // 5):
        ref = sequence[position - 1]
        if ref in "ACGT":
            alt = R.choice([b for b in "ACGT" if b not in (ref, COMPLEMENT[ref])])
            yield f"rs{position}\t1\t{position}\t{R.choice([ref + ref, ref + ref, ref + alt, alt + ref, alt + alt])}\n"


def run(binary, source):
    out = WORK / "out.vcf"
    start = time.monotonic()
    with open(WORK / "log.txt", "w") as log:
        child = subprocess.Popen([binary, str(source), str(out), "--reference", str(WORK / "ref.fa"), "--input-build", "GRCh38", "--sex", "female", "--log-level", "error"], cwd=WORK, stdout=log, stderr=log)
        _, status, used = os.wait4(child.pid, 0)
    seconds = time.monotonic() - start
    if status:
        sys.exit(f"FAILED {(WORK / 'log.txt').read_text()[-900:]}")
    text = re.sub(rb"(?m)^##(fileDate|reference|source|convert).*\n", b"", out.read_bytes())
    return seconds, used.ru_maxrss / 1024, hashlib.sha256(text).hexdigest(), text.count(b"\n")


bad = 0
for count in SIZES:
    lines = list(rows(count))[:count]
    for order in ("shuffled", "in order"):
        if order == "in order":
            lines.sort(key=lambda line: int(line.split("\t")[2]))
        source = WORK / "array.txt"
        source.write_text("# rsid\tchromosome\tposition\tgenotype\n" + "".join(lines))
        shown, seen = [], set()
        for name, binary in (("old", OLD), ("new", NEW)):
            runs = [run(binary, source) for _ in range(3)]
            seen |= {r[2] for r in runs}
            shown.append(f"{name} {min(r[0] for r in runs):.2f} s, {max(r[1] for r in runs):.0f} MiB")
        bad += len(seen) != 1
        print(f"{len(lines)} rows {order}:", "; ".join(shown), ";", runs[0][3], "lines,", "same output" if len(seen) == 1 else "DIFFERENT OUTPUT", flush=True)
print("TIMING", "failed" if bad else "passed")
sys.exit(bool(bad))
