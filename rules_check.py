"""Runs the old and the new build script on the same sources and compares what they flag."""
import os, pathlib, re, shutil, subprocess, sys, time

ROOT = pathlib.Path("/tmp/probe")
VERSIONS = {"old": (sys.argv[1], 'grep = "0.4"'), "new": (sys.argv[2], 'regex = "1"')}
# rule: (text in the old report, text in the new report, lines to flag, near misses)
RULES = {
    "underscore-prefixed names": ("underscore-prefixed", "underscore-prefixed", ["let _count = 1;"], ["let my_count = 1;"]),
    "ignored values": ("'let _ ='", "ignored values", ["let _ = result;"], ["let _ = run();"]),
    "all-ignored tuples": ("tuple destructuring", "tuple patterns", ["let (_, _) = pair();", "let ((_, _), _) = nested();"], ["let (_, kept) = pair();"]),
    "history words in comments": ("forbidden comment", "history of the code", ["// FIXED the parser"], ["// a fixed-size buffer"]),
    "bold text in comments": ("forbidden comment", "bold text", ["// this is **very** important"], ["/// **Panics** when empty"]),
    "comments in capitals": ("excessive uppercase", "in capitals", ["// READ THIS BEFORE EDITING"], ["// DNA and RNA both work here"]),
    "comments made of dashes": ("primarily of dashes", "made of dashes", ["// ----------------"], ["// a - b"]),
    "allow(dead_code)": ("allow(dead_code)", "allow(dead_code)", ["#[allow(dead_code)]"], ["#[deny(dead_code)]"]),
    "ignored tests": ("#[ignore]", "ignored tests", ['#[ignore = "slow"]', "#[cfg_attr(windows, ignore)]"], ["#[test]"]),
    "drop calls": ("disallowed drop", "disallowed drop", ["drop(guard);"], ["fn drop(&mut self) {"]),
    "debug_assert!": ("debug_assert!", "debug_assert!", ["debug_assert!(x > 0);"], ["assert!(x > 0);"]),
    "unfinished work in comments": ("TODO/FIXME", "unfinished work", ["// TODO: handle this", "// for now this is enough"], ["// waits for nowcast data"]),
    "identical branches": ("meaningless conditionals", "identical branches", ["let x = if a { 1 } else { 1 };"], ["let x = if a { 1 } else { 2 };"]),
    "allow(clippy::no_effect)": ("allow(clippy::no_effect)", "allow(clippy::no_effect)", ["#[allow(clippy::no_effect)]"], ["#[warn(clippy::no_effect)]"]),
    "omitted-code notes": ("omitted for brevity", "omitted code", ["// other fields omitted for brevity"], ["// omitted when empty"]),
    "deprecated": ("#[deprecated]", "#[deprecated]", ['#[deprecated(note = "use run")]'], ["// deprecated upstream"]),
    "placeholder constructors": ("placeholder stub", "placeholder constructors", ["Ok(Self { names: vec![], sites: Vec::new() })"], ["Ok(Self { names, sites: Vec::new() })"]),
    "empty control blocks": ("empty control-flow", "empty control-flow", ["if ready { }", "for i in 0..3 {\n    // nothing\n}"], ["if ready { go(); }"]),
    "fake uses": ("fake usage", "only checked for being empty", ["fn f(rows: Vec<u8>) {\n    if rows.is_empty() { return; }\n}"], ["fn f(rows: Vec<u8>) {\n    if rows.is_empty() { return; }\n    send(rows);\n}"]),
}


def crate(version, change=lambda text: text):
    script, dependency = VERSIONS[version]
    home = ROOT / version
    for part in ("src", "nested"):
        shutil.rmtree(home / part, ignore_errors=True)
    (home / "src").mkdir(parents=True)
    (home / "src/lib.rs").write_text("")
    (home / "build.rs").write_text(change(pathlib.Path(script).read_text()))
    (home / "Cargo.toml").write_text(
        '[package]\nname = "probe"\nversion = "0.1.0"\nedition = "2024"\n[build-dependencies]\n'
        + dependency + '\nwalkdir = "2.5"\n[profile.dev.build-override]\nopt-level = 3\n')
    return home


def build(home, **environment):
    os.utime(home / "src/lib.rs") if (home / "src/lib.rs").exists() else None
    done = subprocess.run(["cargo", "build", "-vv"], cwd=home, env=os.environ | environment,
                          capture_output=True, text=True, errors="replace")
    return done.returncode, done.stdout + done.stderr


def findings(version, output):
    """The set of (rule text, file, line) in a report."""
    found, where = set(), None
    for line in output.splitlines():
        line = re.sub(r"^\[probe [^]]*\] ", "", line).strip()
        entry = re.match(r"(\d+):", line)
        header = re.match(r"(?:. ERROR: Found|error:) (.*) in (\S+?\.rs)(?::(\d+))?:?$", line)
        if entry and where:
            found.add((*where, int(entry[1])))
        elif header and header[3]:
            found.add((header[1], header[2], int(header[3])))
            where = None
        elif header:
            where = header[1], header[2]
    return found


def of_rule(version, found, rule):
    text = RULES[rule][version == "new"]
    return {(file, line) for what, file, line in found if text in what}


failed = False
# The old script only lints when this is set while it runs, which Cargo does not do.
FORCED = {"old": {"CARGO_PRIMARY_PACKAGE": "1"}, "new": {}}
print("BEGIN")
reports = {}
for version in VERSIONS:
    home = crate(version)
    code, output = build(home)
    print(version, "on an empty crate: exit", code)
    if code:
        print(output[-6000:])
        sys.exit(1)
    (home / "nested").mkdir(exist_ok=True)
    nested = []
    for number, (*_, bad, good) in enumerate(RULES.values()):
        for kind, examples in (("bad", bad), ("ok", good)):
            for index, example in enumerate(examples):
                (home / f"src/c{number}_{kind}{index}.rs").write_text(example + "\n")
        nested += bad
    (home / "nested/build.rs").write_text("\n".join(nested) + "\n")
    print(version, "on the examples, as Cargo runs it: exit", build(home)[0])
    code, output = build(home, **FORCED[version])
    reports[version] = findings(version, output)
    failed |= code == 0
    print(version, "on the examples, made to run: exit", code, "findings", len(reports[version]))
    user = ROOT / (version + "-user")
    (user / "src").mkdir(parents=True, exist_ok=True)
    (user / "src/lib.rs").write_text("")
    (user / "Cargo.toml").write_text(
        f'[package]\nname = "user"\nversion = "0.1.0"\nedition = "2024"\n[dependencies]\nprobe = {{ path = "../{version}" }}\n')
    print(version, "as a dependency, same examples: exit", build(user)[0])

print("\n| Rule | Line | Old | New |\n|---|---|---|---|")
for number, (rule, (*_, bad, good)) in enumerate(RULES.items()):
    for kind, examples in (("bad", bad), ("ok", good)):
        for index, example in enumerate(examples):
            hits = [any(file.endswith(f"/c{number}_{kind}{index}.rs") for file, _ in of_rule(v, reports[v], rule)) for v in VERSIONS]
            failed |= hits[1] != (kind == "bad")
            shown = example.replace("\n", " ").replace("|", "\\|")
            print(f"| {rule} | `{shown}` |", " | ".join("flagged" if hit else "passes" for hit in hits), "|")

print("\nin a nested build.rs, rules that differ:")
for rule in RULES:
    sets = [{line for file, line in of_rule(v, reports[v], rule) if "nested" in file} for v in VERSIONS]
    if sets[0] != sets[1]:
        print("  ", rule, "old", sorted(sets[0]), "new", sorted(sets[1]))

print("\nunused items in the build script itself:")
changes = {
    "unused function": lambda text: text + "\nfn never_called() {}\n",
    "unused variable": lambda text: text.replace("fn main() {", "fn main() {\n    let forgotten = 1;", 1),
    "unused import": lambda text: text + "\nuse std::net::Ipv4Addr;\n",
}
for name, change in changes.items():
    for version in VERSIONS:
        code, output = build(crate(version, change), **FORCED[version])
        said = re.findall(r"unused variable: `forgotten`|function `never_called` is never used|unused import: `std::net::Ipv4Addr`", output)
        print("  ", name, version, "exit", code, said[:1])
        failed |= code == 0 or not said

print("\ncargo: lines that the scripts print:")
for environment in ({}, {"GNOMON_FORCE_TOTAL_MEMORY_BYTES": "1000", "GNOMON_RELEASE_TAG": "v1"},
                    {"GNOMON_FORCE_TOTAL_MEMORY_BYTES": "1000", "GNOMON_DISABLE_LOW_MEM_WORKAROUND": "Yes"},
                    {"GNOMON_FORCE_TOTAL_MEMORY_BYTES": "99999999999"}, {"DOCS_RS": "1"}):
    lines = []
    for version in VERSIONS:
        home = crate(version)
        output = build(home, **environment, **FORCED[version])[1]
        lines.append(sorted(set(re.sub(r"(TIMESTAMP=)\d+", r"\1N", line) for line in re.findall(r"cargo:\S.*", output))))
    print("  ", environment, "same" if lines[0] == lines[1] else "DIFFERENT", *(lines[:1] if lines[0] == lines[1] else lines))
    failed |= lines[0] != lines[1]

registry = next(pathlib.Path.home().glob(".cargo/registry/src/*"))
for name, source in (("this repository", pathlib.Path(".")), ("the dependencies", registry)):
    reports = {}
    for version in VERSIONS:
        home = crate(version)
        files = 0
        for path in source.rglob("*.rs"):
            relative = path.relative_to(source)
            if relative.parts[0] not in ("target", ".git") and path.is_file():
                target = home / "src/corpus" / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, target)
                files += 1
        start = time.time()
        code, output = build(home, **FORCED[version])
        reports[version] = findings(version, output)
        failed |= version == "new" and (code == 0) != (name == "this repository")
        print(f"\n{version} on {name}: {files} files, exit {code}, {len(reports[version])} findings, {time.time() - start:.1f} s")
    print("rule: both / only old / only new")
    for rule in RULES:
        old, new = (of_rule(v, reports[v], rule) for v in VERSIONS)
        if rule == "bold text in comments":
            continue
        if rule == "history words in comments":
            new |= of_rule("new", reports["new"], "bold text in comments")
        if old or new:
            print("  ", rule, len(old & new), len(old - new), len(new - old))
        for label, extra in (("old", old - new), ("new", new - old)):
            for file, line in sorted(extra)[:12]:
                text = (ROOT / "new" / file).read_text(errors="replace").splitlines()
                print("      only", label, file[-70:], line, text[line - 1].strip()[:150] if line <= len(text) else "?")
print("END failed" if failed else "END passed")
sys.exit(failed)
