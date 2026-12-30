#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python execution (which strips assertions)
if [ -n "${PYTHONOPTIMIZE:-}" ]; then
    echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is refused." >&2
    exit 2
fi
for arg in "$@"; do
    if [ "$arg" = "-O" ] || [ "$arg" = "-OO" ]; then
        echo "ERROR: Python optimization flag $arg is refused." >&2
        exit 2
    fi
done

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Optional --build mode refreshes data/figures/manifest; default strictly verifies!
BUILD_MANIFEST=0
if [ "${1:-}" = "--build-manifest" ]; then
    BUILD_MANIFEST=1
fi

# Clean any stray bytecode
find . -maxdepth 4 \( -name '__pycache__' -o -name '*.pyc' \) -exec rm -rf {} + 2>/dev/null || true

# Verify python3 itself runs with __debug__ enabled
python3 -c 'import sys; sys.exit(0 if __debug__ else 2)'

# Run all 5 theorem provers + dynamic PDF audit + figure generator
# (keep running all theorem scripts? No, fail fast on error!)
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py
python3 -B scripts/make_figures.py

# Independent zero-warning ISO C++17 cross-check
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp -lm
./cpp/crosscheck

if [ "$BUILD_MANIFEST" -eq 1 ]; then
    python3 -B scripts/build_manifest.py
fi

# 39 adversarial tamper + manifest SHA-256 tests
python3 -B scripts/test_tamper.py

# Markdown math & leak hygiene check
python3 -B scripts/check_md_hygiene.py

# Zero bytecode guarantee
PYC_COUNT=$(find . -maxdepth 4 -name '*.pyc' | wc -l)
if [ "$PYC_COUNT" -ne 0 ]; then
    echo "ERROR: Found $PYC_COUNT .pyc files!" >&2
    exit 1
fi
echo "PYC_COUNT=$PYC_COUNT"
echo "VERIFY_ALL=PASS"
