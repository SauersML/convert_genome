//! Fails the build of this package when its Rust sources contain a pattern the project bans.
#![deny(unused_variables, dead_code, unused_imports)]

use regex::{Captures, Regex};
use std::fmt::Write;
use walkdir::WalkDir;

/// A banned pattern, searched line by line.
struct Rule {
    what: &'static str,
    pattern: &'static str,
    /// Whether build scripts are searched too. They have to spell some patterns out.
    in_build_scripts: bool,
    /// Decides on a match, given the lines of the file from the matching one on.
    is_violation: fn(&[&str]) -> bool,
    advice: &'static str,
}

const RULES: &[Rule] = &[
    Rule {
        what: "underscore-prefixed names",
        pattern: r"\b_[a-zA-Z0-9_]+\b",
        in_build_scripts: true,
        is_violation: |lines| is_code(lines[0], "_"),
        advice: "Use the variable, without the underscore, or remove it.",
    },
    Rule {
        what: "ignored values in a let statement",
        pattern: r"\blet\s+(?:mut\s+)?_\s*=\s*[A-Za-z_][A-Za-z0-9_]*\s*;",
        in_build_scripts: true,
        is_violation: |lines| is_code(lines[0], "_"),
        advice: "Handle the value, or restructure the code so that nothing is silently ignored.",
    },
    Rule {
        what: "tuple patterns that ignore every value",
        pattern: r"\blet\s*\((?:[\s(),&]|mut\s|ref\s)*_(?:[\s(),&_]|mut\s|ref\s)*\)\s*(?::[^=]*)?=",
        in_build_scripts: true,
        is_violation: |lines| is_code(lines[0], "_"),
        advice: "Bind the values, or restructure the code so that nothing is silently ignored.",
    },
    Rule {
        what: "comments that tell the history of the code",
        pattern: r"(?://|/\*).*(?:CRITICAL|CORRECTED|FIX|NEW|CHANGE|MODIFIED|MODIFIES|MODIFY|UPDATE)",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Remove the comment.",
    },
    Rule {
        what: "comments with bold text",
        pattern: r"(?://|/\*).*\*\*",
        in_build_scripts: false,
        is_violation: |lines| !lines[0].trim_start().starts_with("///"),
        advice: "Only doc comments may contain '**'.",
    },
    Rule {
        what: "comments in capitals",
        pattern: r"//|/\*",
        in_build_scripts: false,
        is_violation: |lines| comment_text(lines[0]).is_some_and(is_in_capitals),
        advice: "Remove the comment, or write it in normal case.",
    },
    Rule {
        what: "comments made of dashes",
        pattern: r"//|/\*",
        in_build_scripts: false,
        is_violation: |lines| comment_text(lines[0]).is_some_and(is_ruler),
        advice: "Remove the decoration.",
    },
    Rule {
        what: "#[allow(dead_code)] attributes",
        pattern: r"#\s*\[\s*allow\s*\(\s*dead_code\s*\)\s*\]",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Use the code or remove it.",
    },
    Rule {
        what: "ignored tests",
        pattern: r"#\s*\[.*\bignore\b",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Repair the test so that it can run.",
    },
    Rule {
        what: "disallowed drop(...) calls",
        pattern: r"\bdrop\s*\(",
        in_build_scripts: true,
        is_violation: |lines| {
            is_code(lines[0], "drop(")
                && !["fn drop", "impl Drop", "trait Drop"]
                    .iter()
                    .any(|own| lines[0].contains(own))
        },
        advice: "Let the value go out of scope.",
    },
    Rule {
        what: "debug_assert! calls",
        pattern: r"\bdebug_assert!\s*\(",
        in_build_scripts: true,
        is_violation: |lines| is_code(lines[0], "debug_assert!"),
        advice: "Use assert!, or handle the case.",
    },
    Rule {
        what: "comments about unfinished work",
        pattern: r"(?i)//.*\b(?:TODO|FIXME|XXX|for now)\b",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Finish the work or remove the comment.",
    },
    Rule {
        what: "conditionals with two identical branches",
        pattern: r"\bif\s.*\}\s*else\b.*\{[^}]+\}",
        in_build_scripts: true,
        is_violation: |lines| {
            let line = lines[0].trim_start();
            let blocks: Vec<&str> = line.split('}').collect();
            !(line.starts_with("//") || line.starts_with("/*"))
                && blocks.windows(2).any(|pair| {
                    let first = pair[0].rsplit_once('{').map_or("", |(_, body)| body.trim());
                    let second = pair[1].split_once('{').map_or("", |(_, body)| body.trim());
                    pair[1].trim_start().starts_with("else") && !first.is_empty() && first == second
                })
        },
        advice: "Remove the condition.",
    },
    Rule {
        what: "#[allow(clippy::no_effect)] attributes",
        pattern: r"#\s*\[\s*allow\s*\(\s*clippy\s*::\s*no_effect\s*\)\s*\]",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Remove the statement without effect.",
    },
    Rule {
        what: "notes about omitted code",
        pattern: r"(?:omitted|removed|excluded|skipped|hidden)\s+for\s+brevity|not\s+shown|(?:elided|truncated|abbreviated)\s+for",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Write the code out.",
    },
    Rule {
        what: "#[deprecated] attributes",
        pattern: r"#\s*\[\s*deprecated",
        in_build_scripts: false,
        is_violation: |_| true,
        advice: "Delete the code instead.",
    },
    Rule {
        what: "placeholder constructors",
        pattern: r"Ok\(Self\s*\{",
        in_build_scripts: false,
        is_violation: |lines| {
            let body = lines[..lines.len().min(10)].join("\n");
            [
                "vec![]",
                "Vec::new()",
                "HashMap::new()",
                "BTreeMap::new()",
                "BTreeSet::new()",
                "HashSet::new()",
            ]
            .iter()
            .map(|empty| body.matches(empty).count())
            .sum::<usize>()
                >= 2
        },
        advice: "Implement the function instead of returning empty collections.",
    },
];

fn main() {
    configure_for_low_memory();

    let build_time = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |elapsed| elapsed.as_secs());
    println!("cargo:rustc-env=GNOMON_BUILD_TIMESTAMP={build_time}");
    if let Ok(release_tag) = std::env::var("GNOMON_RELEASE_TAG") {
        println!("cargo:rustc-env=GNOMON_RELEASE_TAG={release_tag}");
    }

    // As a dependency, this crate has fixed sources: a lint could only break someone else's build.
    // Cargo sets this variable when it compiles a build script, not when it runs one.
    let is_dependency = option_env!("CARGO_PRIMARY_PACKAGE").is_none();
    if is_dependency || std::env::var_os("DOCS_RS").is_some() {
        return;
    }

    let regex = |pattern| Regex::new(pattern).expect("a valid pattern");
    let rules: Vec<(&Rule, Regex)> = RULES
        .iter()
        .map(|rule| (rule, regex(rule.pattern)))
        .collect();
    let mut report = String::new();
    let sources = WalkDir::new(".")
        .sort_by_file_name()
        .into_iter()
        .filter_entry(|entry| {
            let name = entry.file_name().to_string_lossy();
            entry.depth() == 0 || !(name == "target" || name.starts_with('.'))
        });
    for entry in sources.flatten() {
        let path = entry.path();
        if path.extension().is_none_or(|extension| extension != "rs") {
            continue;
        }
        let Ok(source) = std::fs::read_to_string(path) else {
            continue;
        };
        let lines: Vec<&str> = source.lines().collect();
        let mut add = |what: &str, found: &[usize], advice: &str| {
            if !found.is_empty() {
                writeln!(report, "\nerror: {what} in {}", path.display())
                    .expect("write to a string");
                for &index in found {
                    writeln!(report, "   {}:{}", index + 1, lines[index])
                        .expect("write to a string");
                }
                writeln!(report, "   {advice}").expect("write to a string");
            }
        };
        for (rule, regex) in &rules {
            if rule.in_build_scripts || !path.ends_with("build.rs") {
                let found: Vec<usize> = (0..lines.len())
                    .filter(|&index| {
                        regex.is_match(lines[index]) && (rule.is_violation)(&lines[index..])
                    })
                    .collect();
                add(rule.what, &found, rule.advice);
            }
        }
        let code = blank_comments_and_literals(&source);
        add(
            "empty control-flow blocks",
            &empty_control_blocks(&code),
            "Remove the statement or fill the block.",
        );
        add(
            "variables that are only checked for being empty",
            &fake_uses(&code),
            "Remove the variable and the check.",
        );
    }

    if !report.is_empty() {
        eprintln!("{report}");
        std::process::exit(1);
    }
}

/// On a host with less than 10 GiB of memory, makes the linker keep less of its input in memory.
fn configure_for_low_memory() {
    let variable = |name: &str| std::env::var(name).map(|value| value.trim().to_ascii_lowercase());
    if variable("GNOMON_DISABLE_LOW_MEM_WORKAROUND")
        .is_ok_and(|value| ["1", "true", "yes"].contains(&value.as_str()))
    {
        return;
    }
    let forced = variable("GNOMON_FORCE_TOTAL_MEMORY_BYTES")
        .ok()
        .and_then(|bytes| bytes.parse().ok());
    let total: Option<u64> = forced.or_else(|| {
        let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
        let total = meminfo
            .lines()
            .find_map(|line| line.strip_prefix("MemTotal:"))?;
        let kib: u64 = total.split_whitespace().next()?.parse().ok()?;
        Some(kib * 1024)
    });
    if let Some(total) = total.filter(|&total| total < 10u64 << 30) {
        println!("cargo:rustc-link-arg=-Wl,--no-keep-memory");
        println!("cargo:rustc-env=GNOMON_LOW_MEMORY_TOTAL_MEMORY_BYTES={total}");
        println!("cargo:rustc-env=GNOMON_LOW_MEMORY_SERIAL_BUILD=1");
        println!("cargo:rustc-cfg=gnomon_low_memory_serial_build");
    }
}

/// Whether the line is code and does not merely quote `needle`.
fn is_code(line: &str, needle: &str) -> bool {
    let is_comment = line.trim_start().starts_with("//")
        || (line.contains("/*") && !line.contains("*/match") && !line.contains("*/let"));
    !is_comment
        && !line
            .split('"')
            .skip(1)
            .step_by(2)
            .any(|quoted| quoted.contains(needle))
}

fn comment_text(line: &str) -> Option<&str> {
    let line = line.trim_start();
    if let Some(text) = line.strip_prefix("///").or_else(|| line.strip_prefix("//")) {
        return Some(text);
    }
    let text = line.split_once("/*")?.1;
    Some(text.split_once("*/").map_or(text, |(inside, _)| inside))
}

/// More than 80% of the letters are capitals. Short comments and single letters are often formulas.
fn is_in_capitals(comment: &str) -> bool {
    let visible = comment.chars().filter(|c| !c.is_whitespace()).count();
    let letters = comment.chars().filter(|c| c.is_alphabetic()).count();
    let capitals = comment
        .split(|c: char| !c.is_alphabetic())
        .filter(|word| word.chars().count() > 1)
        .flat_map(str::chars)
        .filter(|c| c.is_uppercase())
        .count();
    letters >= 6 && 5 * letters >= 3 * visible && 5 * capitals > 4 * letters
}

fn is_ruler(comment: &str) -> bool {
    let visible = comment.chars().filter(|c| !c.is_whitespace()).count();
    5 * comment.matches('-').count() > 4 * visible
}

/// Overwrites comments with spaces and literals with quotes, keeping line breaks.
fn blank_comments_and_literals(source: &str) -> String {
    // \x22 is a double quote.
    let skipped = Regex::new(concat!(
        r"(?s)//[^\n]*|/\*.*?\*/",
        r"|r\x22[^\x22]*\x22|r#\x22.*?\x22#|r##\x22.*?\x22##|r###\x22.*?\x22###",
        r"|\x22(?:[^\x22\\]|\\.)*\x22|'(?:[^'\\]|\\.[^']*)'",
    ))
    .expect("a valid pattern");
    skipped
        .replace_all(source, |found: &Captures| {
            let filler = if found[0].starts_with('/') { ' ' } else { '"' };
            found[0]
                .chars()
                .map(|c| if c == '\n' { c } else { filler })
                .collect::<String>()
        })
        .into_owned()
}

/// Blocks of `if`, `else`, `for`, `while`, `loop` and `match` that hold only blanks or comments.
fn empty_control_blocks(code: &str) -> Vec<usize> {
    let block = Regex::new(r"\{\s+\}").expect("a valid pattern");
    let keyword = Regex::new(r"\b(?:if|else|for|while|loop|match)\b").expect("a valid pattern");
    block
        .find_iter(code)
        .filter(|found| {
            let before = &code[..found.start()];
            let statement = before.rsplit(['{', '}', ';']).next().unwrap_or(before);
            keyword.is_match(statement.rsplit("=>").next().unwrap_or(statement))
        })
        .map(|found| code[..found.start()].matches('\n').count())
        .collect()
}

/// Early returns on `x.is_empty()` or `x.len()` where `x` occurs nowhere else but in its definition.
fn fake_uses(code: &str) -> Vec<usize> {
    let check = Regex::new(
        r"\bif\s+!?\s*([a-zA-Z_]\w*)\.(?:len|is_empty)\(\)\s*(?:[!=<>]+[^\{]+)?\{\s*return\s*;?\s*\}",
    )
    .expect("a valid pattern");
    code.lines()
        .enumerate()
        .filter(|(_, line)| {
            check.captures(line).is_some_and(|found| {
                let name = Regex::new(&format!(r"\b{}\b", &found[1])).expect("a valid pattern");
                name.find_iter(code).count() <= 2
            })
        })
        .map(|(index, _)| index)
        .collect()
}
