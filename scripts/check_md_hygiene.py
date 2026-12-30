#!/usr/bin/env python3
"""Check markdown math delimiters, header nesting, and local-path/secret leaks."""
import os
import re
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O/PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"gho_[A-Za-z0-9]{10,}",
    r"ghp_[A-Za-z0-9]{10,}",
    r"sk-[A-Za-z0-9]{20,}",
    r"Bearer\s+[A-Za-z0-9._-]{20,}",
    r"answer_keys",
]


def check_md_file(path):
    txt = open(path, encoding="utf-8").read()
    lines = txt.splitlines()
    in_code = False
    for idx, line in enumerate(lines, 1):
        if line.strip().startswith("```"):
            if line.lstrip().startswith(">") and "```math" in line:
                raise AssertionError(f"{path}:{idx}: forbidden '> ```math'")
            in_code = not in_code
            continue
        if in_code:
            continue
        if re.match(r"^[ \t]+### ", line):
            raise AssertionError(f"{path}:{idx}: indented '### ' header")
        if re.match(r"^#### ", line):
            raise AssertionError(f"{path}:{idx}: forbidden '#### ' header")
    # Strip fenced code blocks and inline code spans before counting $ and $$
    stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    dd = stripped.count("$$")
    if dd % 2 != 0:
        raise AssertionError(f"{path}: unbalanced $$ ({dd})")
    stripped_no_dd = stripped.replace("$$", "")
    # Ignore escaped \$
    stripped_no_dd = stripped_no_dd.replace("\\$", "")
    sd = stripped_no_dd.count("$")
    if sd % 2 != 0:
        raise AssertionError(f"{path}: unbalanced $ ({sd})")


def main():
    leak_hits = 0
    md_checked = 0
    for root, dirs, files in os.walk(BASE):
        dirs[:] = [d for d in dirs if d != ".git"]
        for fn in sorted(files):
            full = os.path.join(root, fn)
            if fn.endswith(".md"):
                check_md_file(full)
                md_checked += 1
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl")):
                if fn == "check_md_hygiene.py":
                    continue
                content = open(full, encoding="utf-8", errors="replace").read()
                for pat in LEAK_PATTERNS:
                    if re.search(pat, content):
                        print(f"LEAK_HIT {full}: {pat}")
                        leak_hits += 1
    assert leak_hits == 0, f"Found {leak_hits} leak hits!"
    print(f"MD_HYGIENE=PASS md_files={md_checked} LEAK_HITS={leak_hits}")


if __name__ == "__main__":
    main()
