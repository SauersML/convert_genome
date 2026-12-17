"""Compare the genotypes of converted files with the 23andMe file they come from, marker by marker."""

import collections
import sys

COMPLEMENT = str.maketrans("ACGT", "TGCA")
SYMBOLS = {"<DEL>": "D", "<INS>": "I"}
# What the tested commit wrote for this file before it was released.
RECORDS = 633_336


def records(path):
    with open(path) as file:
        return [line.rstrip("\n").split("\t") for line in file if not line.startswith("#")]


source, *converted = sys.argv[1:]
typed = collections.defaultdict(list)
for marker, _, _, genotype in records(source):
    typed[marker].append(set(genotype) - {"-"})

first = records(converted[0])
bad = len(first) != RECORDS
print(f"{converted[0]}: {len(first)} records, {RECORDS} expected")
for path in converted[1:]:
    same = records(path) == first
    print(f"{path}: {'the same records' if same else 'OTHER RECORDS'}")
    bad |= not same

counts = collections.Counter()
for fields in first:
    alleles = [SYMBOLS.get(allele, allele) for allele in [fields[3], *fields[4].split(",")]]
    genotype = fields[9].split(":")[0].replace("|", "/").split("/")
    called = {alleles[int(index)] for index in genotype if index != "."}
    candidates = [genotype for marker in fields[2].split(";") for genotype in typed.get(marker, [])]
    if not candidates:
        counts["UNKNOWN MARKER"] += 1
    elif called in candidates:
        counts["as typed" if called else "missing in both"] += 1
    elif not called:
        counts["typed, but missing here"] += 1
    elif {allele.translate(COMPLEMENT) for allele in called} in candidates:
        counts["as typed, on the other strand"] += 1
    else:
        counts["OTHER GENOTYPE"] += 1
for name, count in counts.most_common():
    print(f"{count:8} {name}")
bad |= counts["UNKNOWN MARKER"] > 0 or counts["OTHER GENOTYPE"] > 0 or counts["as typed"] < 600_000
sys.exit(bad)
