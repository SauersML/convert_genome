"""Time two builds on chromosome 1 of GRCh38: plain and bgzipped reference, one core and all; same output?"""
import hashlib
import os
import random
import re
import resource
import struct
import subprocess
import sys
import time
import zlib
from pathlib import Path

OLD, NEW, HG38, WORK = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
WORK.mkdir()
R = random.Random(1)

fai = [line.split("\t") for line in Path(f"{HG38}.fai").read_text().splitlines()]
length, offset, bases, width = next(tuple(map(int, row[1:5])) for row in fai if row[0] == "chr1")
with HG38.open("rb") as f:
    f.seek(offset)
    body = f.read(length // bases * width + length % bases + 1)
data = b">chr1\n" + body
plain, packed = WORK / "ref.fa", WORK / "ref.fa.gz"
plain.write_bytes(data)
with packed.open("wb") as f:  # A BGZF file and its .gzi, as made by bgzip -i.
    starts = []
    for first in range(0, len(data), 65280):
        block = data[first:first + 65280]
        packer = zlib.compressobj(1, zlib.DEFLATED, -15)
        squeezed = packer.compress(block) + packer.flush()
        starts.append((f.tell(), first))
        f.write(struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(squeezed) + 25))
        f.write(squeezed + struct.pack("<II", zlib.crc32(block), len(block)))
    f.write(bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
Path(f"{packed}.gzi").write_bytes(struct.pack("<Q", len(starts) - 1) + b"".join(struct.pack("<QQ", *s) for s in starts[1:]))
for path in (plain, packed):
    Path(f"{path}.fai").write_text(f"chr1\t{length}\t6\t{bases}\t{width}\n")
print("chromosome 1 of", length, "bases,", len(starts), "blocks", flush=True)

sequence = body.replace(b"\n", b"").upper()
SITES = 400_000
array, vcf = [], []
for position in sorted(R.sample(range(1, length + 1), SITES * 2)):
    ref = chr(sequence[position - 1])
    if ref not in "ACGT" or len(array) == SITES:
        continue
    alt = R.choice([b for b in {"A": "CG", "C": "AT", "G": "AT", "T": "CG"}[ref]])  # Never the complement.
    genotype = R.choice([ref + ref, ref + ref, ref + alt, alt + ref, alt + alt])
    array.append(f"rs{position}\t1\t{position}\t{genotype}\n")
    shown = (alt, ref) if R.random() < 0.1 else (ref, alt)  # A tenth has REF and ALT swapped.
    vcf.append(f"1\t{position}\t.\t{shown[0]}\t{shown[1]}\t.\t.\t.\tGT\t{R.choice(['0/0', '0/1', '1/1'])}\n")
print(len(array), "sites", flush=True)
(WORK / "array.txt").write_text("# rsid\tchromosome\tposition\tgenotype\n" + "".join(array))
(WORK / "calls.vcf").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + "".join(vcf))

bad = 0
for name, args in {"array": ["array.txt"], "array standardized": ["array.txt", "--standardize"], "VCF standardized": ["calls.vcf", "--standardize"]}.items():
    sums = {}
    for reference in (plain, packed):
        for threads in (1, len(os.sched_getaffinity(0))):
            shown = []
            for build, binary in (("old", OLD), ("new", NEW)):
                times = []
                for _ in range(3):
                    out = WORK / "out.vcf"
                    before = resource.getrusage(resource.RUSAGE_CHILDREN)
                    start = time.monotonic()
                    done = subprocess.run([binary, args[0], str(out), "--reference", str(reference), "--input-build", "GRCh38", "--sex", "female", "--log-level", "error", *args[1:]], cwd=WORK, env={**os.environ, "RAYON_NUM_THREADS": str(threads)}, capture_output=True, text=True)
                    seconds = time.monotonic() - start
                    after = resource.getrusage(resource.RUSAGE_CHILDREN)
                    times.append((seconds, after.ru_utime - before.ru_utime, after.ru_stime - before.ru_stime))
                    if done.returncode:
                        print("FAILED", name, build, done.stderr[-600:])
                        bad += 1
                        break
                    text = re.sub(rb"(?m)^##(fileDate|reference|source|convert).*\n", b"", out.read_bytes())
                    sums.setdefault(hashlib.sha256(text).hexdigest()[:12], []).append((build, reference.suffix, threads))
                    lines = text.count(b"\n")
                shown.append("%s %.2f s (user %.2f, system %.2f)" % (build, *min(times)))
            print(f"{name}, {reference.name}, {threads} threads:", "; ".join(shown), flush=True)
    print(name, lines, "lines;", "all outputs the same" if len(sums) == 1 else f"DIFFERENT {sums}", flush=True)
    bad += len(sums) != 1
print("TIMING", "failed" if bad else "passed")
sys.exit(bool(bad))
