#!/usr/bin/env python3
"""Build canonical sorted SHA-256 manifest.json (excludes .git, manifest.json,
tamper_report.json, and compiled binary)."""
import hashlib
import json
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O/PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXCLUDE = {"manifest.json", "data/tamper_report.json", "cpp/crosscheck"}


def main():
    files = {}
    for root, dirs, fns in os.walk(BASE):
        dirs[:] = sorted(d for d in dirs if d not in (".git", "__pycache__"))
        for fn in sorted(fns):
            if fn.endswith(".pyc"):
                continue
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, BASE).replace(os.sep, "/")
            if rel in EXCLUDE:
                continue
            files[rel] = hashlib.sha256(open(full, "rb").read()).hexdigest()
    out = {"algorithm": "sha256", "count": len(files), "files": dict(sorted(files.items()))}
    mpath = os.path.join(BASE, "manifest.json")
    with open(mpath, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"Wrote {mpath} ({len(files)} files)")


if __name__ == "__main__":
    main()
