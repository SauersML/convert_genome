"""Run two builds of convert_genome on the same made-up inputs and compare every output file."""
import gzip, hashlib, itertools, json, os, random, re, shutil, subprocess, sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from difference import tell

OLD, NEW = map(os.path.abspath, sys.argv[1:3])
WORK = os.path.abspath(os.environ.get("WORK", "same_output_work"))
os.makedirs(WORK)
R = random.Random(20261216)
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
LENGTHS = {"chr1": 700_000, "chr2": 30_000, "chrX": 20_000, "chrY": 20_000, "chrM": 16_569}
genome = {}
for name, n in LENGTHS.items():
    s = R.choices("ACGT", k=n)
    for _ in range(n // 200):
        s[R.randrange(n)] = R.choice("acgtN")
    genome[name] = "".join(s)

def path(name): return os.path.join(WORK, name)
def put(name, text):
    (gzip.open if name.endswith("gz") else open)(path(name), "wt").write(text)
    return path(name)

REF = put("ref.fa", "".join(f">{n}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in genome.items()))
def base(chrom, pos): return genome[chrom][pos - 1].upper()
def other(*bases): return R.choice([b for b in "ACGT" if b not in bases])

# ---- arrays
ALIASES = {"chr1": ["1", "chr1"], "chr2": ["2", "Chr2"], "chrX": ["X", "23", "25", "XY", "chrX"],
           "chrY": ["Y", "24"], "chrM": ["MT", "26", "M"]}
ODD = ["--", "DD", "DI", "II", "D", "I", "ATG", "0/0", "-/-", "00", "??", "A", "g", "ac", "A|C", "C/C", "", "D/I", "A-", "ATGX"]
def genotype(chrom, pos, reverse, mixed=False):
    ref = base(chrom, pos)
    if R.random() < 0.12: return R.choice(ODD)
    while True:
        alt = other(ref)
        g = R.choice([ref + ref, ref + ref, ref + alt, alt + ref, alt + alt, ref, alt, alt + other(ref, alt)])
        # More than 90% of the SNPs must agree on one strand, or the file is refused.
        if mixed or ref in g or ref.translate(COMP) not in g or R.random() < 0.04: break
    return g.translate(COMP) if reverse else g
def array_rows(n, reverse=False, chroms=tuple(LENGTHS), odd_lines=True, mixed=False):
    for i in range(n):
        chrom = R.choice(chroms)
        pos = R.randint(1, LENGTHS[chrom] + (30 if odd_lines else 0))
        g = R.choice(ODD) if pos > LENGTHS[chrom] else genotype(chrom, pos, reverse, mixed)
        name = R.choice(ALIASES[chrom]) if odd_lines else ALIASES[chrom][0]
        yield (R.choice([f"rs{i}", f"i{i}", "."]) if odd_lines else f"rs{i}", name, pos, g)
def tsv(rows, extra=""): return "# rsid\tchromosome\tposition\tgenotype\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows) + extra
BAD = "rs1;2\t1\t100\tAA\nrs7\t1\tabc\tAA\nrs8\tGL000192.1\t500\tAG\nrs9\t\t10\tAA\nonly two\tfields\nrs10\t1\t0\tAA\n"
arrays = {
    "forward.txt": put("forward.txt", tsv(array_rows(4000), BAD)),
    "mixed_strands.txt": put("mixed_strands.txt", tsv(array_rows(4000, mixed=True), BAD)),
    "reverse.txt": put("reverse.txt", tsv(array_rows(4000, reverse=True), BAD)),
    "sorted.txt.gz": put("sorted.txt.gz", tsv(sorted(array_rows(2000, odd_lines=False), key=lambda r: (r[1], r[2])))),
    "quoted.csv": put("quoted.csv", "RSID,CHROMOSOME,POSITION,RESULT\n" + "".join(",".join(f'"{x}"' for x in r) + "\n" for r in array_rows(1500, odd_lines=False))),
    "split_alleles.txt": put("split_alleles.txt", "rsid\tchromosome\tposition\tallele1\tallele2\n" + "".join(f"{i}\t{c}\t{p}\t{(g + '00')[0]}\t{(g + '00')[1]}\n" for i, c, p, g in array_rows(1500, odd_lines=False) if g)),
}
GS_COLUMNS = "Sample ID,SNP Name,Chr,Position,GC Score,GT Score,Log R Ratio,B Allele Freq,Allele1 - Plus,Allele2 - Plus"
def gs(samples):
    lines = []
    for i, chrom, pos, g in array_rows(1500, odd_lines=False):
        a, b = ((g or "--") + (g or "--"))[:2]
        for sample in samples:
            lines.append(",".join([sample, i, chrom, str(pos), f"{R.random():.4f}", R.choice(["", "0.81"]), R.choice(["NaN", f"{R.gauss(0, .2):.4f}"]), f"{R.random():.4f}", a, b]))
    return f"[Header]\nGSGT Version,2.0.5\nContent,,chip.bpm\nNum SNPs,1500\nNum Samples,{len(samples)}\n[Data]\n{GS_COLUMNS}\n" + "\n".join(lines) + "\n"
arrays["report.csv"] = put("report.csv", gs(["S1"]))

# ---- VCF
def vcf_header(extra="", samples=("S1",), naming=str, idx=False):
    return ("##fileformat=VCFv4.3\n" + extra + '##FILTER=<ID=PASS,Description="ok">\n##FILTER=<ID=low,Description="low">\n'
            + '##INFO=<ID=AC,Number=A,Type=Integer,Description="c">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="n">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n##INFO=<ID=PR,Number=0,Type=Flag,Description="p">\n##INFO=<ID=MQ,Number=1,Type=Float,Description="m">\n'
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">\n'
            + "".join(f"##contig=<ID={naming(n)},length={l}>\n" for n, l in LENGTHS.items()) + "##contig=<ID=odd,length=1000>\n"
            + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"] + (["FORMAT", *samples] if samples else [])) + "\n")
BARE = [False]  # a lone "." stops the BCF writer, so only one file has it
def gt(n_alts, wild=True):
    r = R.random()
    sep = R.choice("/|")
    if r < 0.05: return R.choice([*(["."] if BARE[0] else []), "./.", ".|.", f"./{R.randint(0, n_alts)}", f"0{sep}."])
    if r < 0.12 and wild: return str(R.randint(0, n_alts))
    return f"{R.randint(0, n_alts)}{sep}{R.randint(0, n_alts)}"
def vcf_record(chrom, pos, name, samples=1, blocks=False):
    ref = base(chrom, pos)
    kind = R.random()
    info = []
    if blocks and kind < 0.06:
        end = min(pos + R.randint(0, 60), LENGTHS[chrom])
        return "\t".join([name, str(pos), ".", ref, R.choice(["<*>", "<NON_REF>", "."]), ".", ".", f"END={end}", "GT:DP", R.choice(["./.", "0/0"]) + ":3"])
    if kind < 0.55: alts = [other(ref)]
    elif kind < 0.65: alts = R.sample([b for b in "ACGT" if b != ref], R.randint(2, 3))
    elif kind < 0.75:  # REF is not the reference base, with or without it among the ALTs
        wrong = other(ref); alts = R.sample([b for b in "ACGT" if b != wrong], R.randint(1, 3)); ref = wrong
    elif kind < 0.83: alts = [ref + "".join(R.choices("ACGT", k=R.randint(1, 5)))]
    elif kind < 0.91:
        seq = genome[chrom][pos - 1:pos + R.randint(1, 6)].upper(); alts = [seq[0]] if len(seq) > 1 else [other(ref)]; ref = seq
        if R.random() < 0.15: ref = ref[0] + other() + ref[2:]
    elif kind < 0.94: alts = [R.choice(["<DEL>", "<INS>", "*"])]
    elif kind < 0.97: alts = []
    else: alts = [other(ref).lower()]; ref = ref.lower()
    n = len(alts)
    if R.random() < 0.5 and n: info.append("AC=" + ",".join(str(R.randint(0, 9)) for _ in alts))
    if R.random() < 0.5: info.append("AN=20")
    if R.random() < 0.1: info.append("PR")
    if R.random() < 0.1: info.append("MQ=59.5")
    fmt, calls = "GT:GQ:DP:AD", [f"{gt(n)}:{R.randint(1, 99)}:{R.choice(['.', 30])}:" + ",".join(["5"] * (n + 1)) for _ in range(samples)]
    if R.random() < 0.2: fmt, calls = "GT", [gt(n) for _ in range(samples)]
    ident = R.choice([".", ".", f"rs{pos}", f"rs{pos};alt{pos}"])
    return "\t".join([name, str(pos), ident, ref, ",".join(alts) or ".", R.choice([".", "50", "12.5"]), R.choice([".", "PASS", "PASS", "low", "low;q9"]), ";".join(info) or ".", fmt, *calls])
def short(name): return name[3:].replace("M", "MT")
def vcf_text(n, header="", naming=str, shuffle=False, blocks=False, samples=1, dense=False):
    places = set()
    while len(places) < n:
        chrom = R.choices(list(LENGTHS), weights=[6, 2, 1, 1, 0.3])[0]
        places.add((chrom, R.randint(1, min(LENGTHS[chrom], 14_000 if dense else 10**9))))
    order = {c: i for i, c in enumerate(LENGTHS)}
    places = sorted(places, key=lambda p: (order[p[0]], p[1]))
    if shuffle: R.shuffle(places)
    lines = [vcf_record(c, p, naming(c), samples, blocks) for c, p in places]
    lines.append("\t".join(["odd", "5", ".", "A", "C", ".", ".", ".", "GT", *["0/1"] * samples]))
    return vcf_header(header, [f"S{i + 1}" for i in range(samples)], naming) + "\n".join(lines) + "\n"
BARE[0] = True
bare_missing = put("bare_missing.vcf", vcf_text(1500))
BARE[0] = False
PRIOR, HOMREF = "##pgsStrandFlipPrior=0.08\n", "##pgsAbsentGenotypes=HomRef\n"
vcfs = {
    "bare_missing.vcf": bare_missing,
    "plain.vcf": put("plain.vcf", vcf_text(4000)),
    "bare_names.vcf.gz": put("bare_names.vcf.gz", vcf_text(4000, naming=short, shuffle=True)),
    "prior.vcf": put("prior.vcf", vcf_text(6000, PRIOR, dense=True)),
    "whole.vcf": put("whole.vcf", vcf_text(6000, HOMREF, blocks=True, dense=True)),
    "whole_prior.vcf": put("whole_prior.vcf", vcf_text(6000, PRIOR + HOMREF, naming=short, blocks=True, dense=True, shuffle=True)),
}

# ---- panels
def panel_text(naming, samples=("P1", "P2"), counts=True):
    lines = []
    for chrom in ("chr1", "chr2", "chrX"):
        for pos in sorted(R.sample(range(1, 14_001), 7000)):
            ref = base(chrom, pos)
            if ref == "N": continue
            alts = R.sample([b for b in "ACGT" if b != ref], R.choice([1, 1, 1, 2, 3]))
            if R.random() < 0.2: alts = [ref.translate(COMP)]
            if R.random() < 0.03: ref = other(ref, *alts) if len(alts) < 3 else ref
            records = [[a] for a in alts] if R.random() < 0.5 else [alts]
            if R.random() < 0.08: records.append([ref + R.choice("ACGT")])
            if R.random() < 0.05 and pos < 13_990: records.append(None)
            for alt in records:
                r = ref
                if alt is None: r = genome[chrom][pos - 1:pos + 2].upper(); alt = [r[0]]
                if R.random() < 0.03: r, alt = r.lower(), [a.lower() for a in alt]
                info = "AC=" + ",".join(str(R.randint(0, 200)) for _ in alt) + ";AN=200" if counts and R.random() < 0.9 else "."
                lines.append("\t".join([naming(chrom), str(pos), ".", r, ",".join(alt), ".", "PASS", info] + (["GT", *(gt(len(alt), False) for _ in samples)] if samples else [])))
    return vcf_header(samples=samples, naming=naming) + "\n".join(lines) + "\n"
panels = {
    "panel.vcf": put("panel.vcf", panel_text(str)),
    "panel_bare.vcf.gz": put("panel_bare.vcf.gz", panel_text(short, samples=())),
    "panel_rare.vcf": put("panel_rare.vcf", panel_text(short, counts=False)),
}
one_sample = put("panel_one.vcf", panel_text(str, samples=("P1",)))
for group, name, source in ((panels, "panel.bcf", one_sample), (vcfs, "prior.bcf", vcfs["prior.vcf"])):
    for command in ([OLD, source, path(name), "--format", "bcf", "--reference", REF, "--input-build", "GRCh38", "--sex", "female", "--min-emitted-variants", "0", "--max-parse-error-ratio", "1"],
                    ["bcftools", "view", "-Ob", "-o", path(name), source]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode == 0:
            group[name] = path(name)
            break
        print("could not make", name, "with", os.path.basename(command[0]), (done.stdout + done.stderr)[-1500:])

# ---- cases
COMMON = ["--reference", REF, "--input-build", "GRCh38"]
OPEN_GATES = ["--min-emitted-variants", "0", "--max-parse-error-ratio", "1"]
cases = []
for (name, file), fmt, sex, extra in itertools.product(arrays.items(), ("vcf", "bcf", "plink"), ("male", "female", None), ([], ["--variants-only"])):
    cases.append((f"{name} {fmt} {sex} {' '.join(extra)}", [file, "--format", fmt, *extra, *(["--sex", sex] if sex else [])]))
for (name, file), fmt, sex, extra in itertools.product(vcfs.items(), ("vcf", "bcf", "plink"), ("male", "female", None), ([], ["--variants-only"], ["--set-failed-calls-missing"], ["--standardize"], ["--standardize", "--variants-only"])):
    cases.append((f"{name} {fmt} {sex} {' '.join(extra)}", [file, "--format", fmt, *extra, *(["--sex", sex] if sex else [])]))
for (name, file), (pname, pfile), fmt, extra in itertools.product({**arrays, **vcfs}.items(), panels.items(), ("vcf", "bcf"), ([], ["--standardize"])):
    cases.append((f"{name} on {pname} {fmt} {' '.join(extra)}", [file, "--panel", pfile, "--format", fmt, "--sex", "female", *extra]))
cases.append(("gates closed", None))
put("two_samples.csv", gs(["S1", "S2"]))
cases.append(("two samples, second", [path("two_samples.csv"), "--sample", "S2", "--sex", "male"]))
put("binary.txt", "".join(chr(R.randint(1, 126)) for _ in range(5000)))
cases.append(("not a genome", [path("binary.txt"), "--sex", "male"]))
places = R.sample(range(1, 700_001), 620_000)
put("big.txt", tsv((f"rs{i}", "1", p, genotype("chr1", p, False)) for i, p in enumerate(places)))
cases.append(("array larger than a chunk", [path("big.txt"), "--sex", "female"]))
put("big.vcf", vcf_text(120_000, shuffle=True))
for fmt in ("vcf", "bcf"):
    cases.append((f"VCF larger than a chunk {fmt}", [path("big.vcf"), "--standardize", "--format", fmt, "--sex", "male"]))
    cases.append((f"VCF larger than a chunk {fmt}, with panel", [path("big.vcf"), "--standardize", "--format", fmt, "--sex", "male", "--panel", panels["panel.vcf"]]))

cases = cases[::int(os.environ.get("EVERY", 1))]

once = []
def run(binary, side, args):
    """Every output, with the date and time taken out, and how the run ended."""
    cwd = os.path.join(WORK, side)
    shutil.rmtree(cwd, ignore_errors=True)
    os.makedirs(cwd)
    results = {}
    for how in (["out"], ["--output-dir", "dir"]):
        out = how if how[0] == "--output-dir" else ["out." + (args[args.index("--format") + 1] if "--format" in args and "plink" not in args else "vcf" if "--format" not in args else "plink")]
        done = subprocess.run([binary, args[0], *out, *COMMON, *([] if "closed" in side else OPEN_GATES), *args[1:]], cwd=cwd, capture_output=True, text=True)
        log = re.sub(r"\x1b\[[0-9;]*m", "", done.stdout + done.stderr)
        results[" ".join(how) + " exit"] = done.returncode
        results[" ".join(how) + " error"] = log[log.find("Error:"):] if "Error:" in log else ""
        warnings = sorted(re.sub(r"^\S+\s+", "", l) for l in log.splitlines() if " WARN " in l)
        # A skipped record had a second warning, and in a parallel run every record named its unknown contig.
        warnings = [l.replace(", skipping: ", ": ") if "reference lookup failed at" in l else l for l in warnings if "failed to standardize record, skipping" not in l]
        unknown = [l for l in warnings if "chromosome not in reference" in l]
        once.append((binary, len(unknown), len(set(unknown))))
        results[" ".join(how) + " warnings"] = "\n".join([l for l in warnings if l not in unknown] + sorted(set(unknown)))
    for folder, _, files in os.walk(cwd):
        for f in files:
            data = open(os.path.join(folder, f), "rb").read()
            if f.endswith(".json"): data = re.sub(rb'"timestamp": "[^"]*"', b'"timestamp": ""', data)
            results[os.path.relpath(os.path.join(folder, f), cwd)] = data
    shutil.rmtree(cwd)
    return results

def three(numbered):
    """The old build twice, to see what it repeats, and the new one."""
    number, (label, args) = numbered
    tag = "" if args else "-closed"
    args = args or [arrays["quoted.csv"], "--sex", "male"]
    return label, args, *(run(binary, f"{number}-{side}{tag}", args) for binary, side in ((OLD, "old"), (OLD, "again"), (NEW, "new")))

def refused(old, new, key):
    how = key.removesuffix("warnings")
    return old[how + "exit"] == new[how + "exit"] != 0 and old[how + "error"] == new[how + "error"]
def malformed(old, new):
    more = Counter(new.splitlines()) - Counter(old.splitlines())
    return not Counter(old.splitlines()) - Counter(new.splitlines()) and all("failed to read input line" in l for l in more)

where = {}
print("BEGIN")
tally, distinct, records, bad, reasons, worked = Counter(), set(), Counter(), 0, {}, set()
def results():
    """In order, and only some at a time in memory."""
    with ThreadPoolExecutor(int(os.environ.get("AT_ONCE", 8))) as pool:
        for at in range(0, len(cases), 32): yield from pool.map(three, enumerate(cases[at:at + 32], at))
for label, args, old, again, new in results():
    tally["runs"] += 2
    for how in ("out", "--output-dir dir"):
        if not old[how + " exit"]: worked.add(label.split()[0])
        else:
            tally["failed runs"] += 1
            reason = " / ".join(l.strip() for l in old[how + " error"].splitlines() if l.strip()) or f"exit {old[how + ' exit']}"
            reasons.setdefault(re.sub(r"[0-9]+|/\S+", "#", reason)[:300], []).append(label)
    for key in sorted(old.keys() | new.keys()):
        if old.get(key) != again.get(key):
            tally["not repeatable with the old build"] += 1
            if tally["not repeatable with the old build"] < 6: print("NOT REPEATABLE", label, key)
        elif old.get(key) != new.get(key) and label.startswith("bare_missing.vcf") and " bcf" in label:
            tally["different as intended: a bare . no longer stops BCF"] += 1
            if key.endswith("exit") and new[key]: bad += 1; print("STILL FAILS", label)
        elif old.get(key) != new.get(key) and " on panel.bcf" in label and key.startswith(("--output-dir", "dir/")) and "failed to write padded panel" in old["--output-dir dir error"]:
            tally["different as intended: --output-dir works with a BCF panel"] += 1
            if key.endswith("exit") and new[key]: bad += 1; print("STILL FAILS", label)
        elif label.startswith("mixed_strands") and key.endswith("warnings") and refused(old, new, key) and malformed(old[key], new[key]):
            tally["different as intended: a refused array names its malformed lines"] += 1
        elif old.get(key) != new.get(key):
            bad += 1
            if key in old and key in new and isinstance(old[key], bytes): what, examples = tell(old[key], new[key])
            else: what, examples = key.split()[-1], "\n".join(f"   old {x!r:.300}\n   new {y!r:.300}" for x, y in itertools.zip_longest(str(old.get(key)).splitlines(), str(new.get(key)).splitlines()) if x != y)[:1500]
            what = f"different {key.split('.')[-1].split()[-1]}: {what}"
            tally[what] += 1
            where.setdefault(what, []).append(f"{label} | {key}")
            if tally[what] <= 4: print("DIFFERENT", what, "|", label, "|", key); print(examples)
        else: tally["same"] += 1
        if isinstance(old.get(key), bytes): distinct.add(hashlib.sha256(old[key]).digest()); tally["files compared"] += 1
    report = next((v for k, v in old.items() if k.endswith("_report.json")), None)
    if report:
        for k, v in json.loads(report.replace(b"NaN", b"null")).get("statistics", {}).items(): records[k] += v if isinstance(v, (int, float)) else 0
        for k, v in (json.loads(report).get("panel_qc") or {}).items(): records["panel " + k] += v if isinstance(v, int) and not isinstance(v, bool) else 0
print(len(cases), "cases;", dict(tally), ";", len(distinct), "different files among them")
for what, places in where.items(): print("WHERE", what, len(places), Counter(re.sub(r" (male|female|None)\b", "", p) for p in places).most_common(60))
print("old build's counters, summed:", dict(records))
for reason, labels in sorted(reasons.items(), key=lambda x: -len(x[1])):
    print("FAILED IN THE OLD BUILD", len(labels), "times:", reason, "| such as", "; ".join(R.sample(sorted(set(labels)), min(6, len(set(labels))))))
never = (arrays.keys() | vcfs.keys()) - worked - {"mixed_strands.txt"}
if never: bad += 1; print("NOTHING COMPARED, every run failed for:", sorted(never))
repeated = {name: sum(n - different for b, n, different in once if b == binary) for name, binary in (("old", OLD), ("new", NEW))}
print("warnings that name an unknown contig again:", repeated, "; runs with such a warning:", sum(n > 0 for _, n, _ in once))
if repeated["new"] or not any(n for _, n, _ in once): bad += 1; print("AN UNKNOWN CONTIG IS NAMED TWICE, or never")
print("END", "failed" if bad else "passed")
sys.exit(bool(bad))
