"""Time and peak memory of two builds on large arrays and VCFs, one after the other as A B B A; same output?"""
import gzip
import hashlib
import os
import random
import re
import subprocess
import sys
import time
from pathlib import Path

OLD, NEW, HG38, WORK = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
SHARE = float(sys.argv[5]) if len(sys.argv) > 5 else 1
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


def rows(count, vcf):
    """In order. A tenth of the VCF's records have REF and ALT swapped, for --standardize to put right."""
    for position in sorted(R.sample(range(1, length + 1), count)):
        ref = sequence[position - 1]
        if ref not in "ACGT":
            continue
        alt = R.choice([b for b in "ACGT" if b not in (ref, COMPLEMENT[ref])])
        if vcf:
            shown = (alt, ref) if R.random() < 0.1 else (ref, alt)
            yield f"1\t{position}\t.\t{shown[0]}\t{shown[1]}\t50\tPASS\t.\tGT:DP:GQ\t{R.choice(['0/0', '0/1', '1/1'])}:{R.randint(9, 60)}:{R.randint(20, 99)}\n"
        else:
            yield f"rs{position}\t1\t{position}\t{R.choice([ref + ref, ref + ref, ref + alt, alt + ref, alt + alt])}\n"


ARRAY = "# rsid\tchromosome\tposition\tgenotype\n"
VCF = '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n##contig=<ID=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'


# A child starts with the peak of the process that forks it, and this one holds a whole input. So a
# small process in between starts the program and reads its peak.
BETWEEN = "import os, subprocess, sys; child = subprocess.Popen(sys.argv[1:]); _, status, used = os.wait4(child.pid, 0); print('peak', used.ru_maxrss, status)"


def measured(command, **more):
    """How it ended, and its peak memory in MiB."""
    done = subprocess.run([sys.executable, "-I", "-c", BETWEEN, *command], capture_output=True, text=True, **more)
    text, _, last = done.stdout.rpartition("peak ")
    peak, status = map(int, last.split())
    return status, peak / 1024, text + done.stderr


def run(binary, source, args):
    out = WORK / "out"
    start = time.monotonic()
    status, peak, log = measured([binary, str(source), str(out), "--reference", str(WORK / "ref.fa"), "--input-build", "GRCh38", "--sex", "female", "--log-level", "error", *args], cwd=WORK)
    seconds = time.monotonic() - start
    if status:
        sys.exit(f"FAILED {log[-900:]}")
    data = out.read_bytes()
    data = gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data
    data = re.sub(rb"(?m)^##(fileDate|reference|source|convert).*\n", b"", data)
    return seconds, peak, hashlib.sha256(data).hexdigest(), len(data)


print("processors:", sorted(os.sched_getaffinity(0)), next((l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "?"), flush=True)
ballast = bytearray(b"x" * 900_000_000)
small, large = (measured([sys.executable, "-I", "-c", f"x = b'x' * {size}"])[1] for size in (1, 500_000_000))
print(f"memory check, beside a parent with 900 MB: {small:.0f} MiB for nothing, {large:.0f} MiB for 477 MiB", flush=True)
if small > 100 or not 477 < large < 577:
    sys.exit("MEMORY IS NOT MEASURED RIGHT")
del ballast
bad = 0
source = WORK / "input"
CHOSEN = sys.argv[6] if len(sys.argv) > 6 else "0123456"
CASES = [
    (700_000, False, "shuffled", []),
    (700_000, False, "in order", []),
    (4_000_000, False, "shuffled", []),
    (4_000_000, False, "shuffled", ["--standardize"]),
    (2_000_000, True, "in order", ["--standardize"]),
    (2_000_000, True, "in order", ["--standardize", "--format", "bcf"]),
    (2_000_000, True, "in order", []),
]
for count, vcf, order, extra in (case for number, case in enumerate(CASES) if str(number) in CHOSEN):
    lines = list(rows(int(count * SHARE), vcf))
    if order == "shuffled":
        R.shuffle(lines)
    source.write_text((VCF if vcf else ARRAY) + "".join(lines))
    runs = {"old": [], "new": []}
    for name in ("old", "new", "new", "old", "old", "new"):
        runs[name].append(run({"old": OLD, "new": NEW}[name], source, extra))
    same = len({r[2] for each in runs.values() for r in each}) == 1
    bad += not same
    print(f"{len(lines)} {'VCF records' if vcf else 'array rows'} {order} {' '.join(extra)}:", *(f"{name} {' '.join(f'{r[0]:.2f}' for r in each)} s, {' '.join(f'{r[1]:.0f}' for r in each)} MiB;" for name, each in runs.items()), runs["new"][0][3], "bytes,", "same output" if same else "DIFFERENT OUTPUT", flush=True)
print("TIMING", "failed" if bad else "passed")
sys.exit(bool(bad))
