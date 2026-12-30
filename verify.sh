#!/usr/bin/env bash
set -euo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PKG_DIR"

export PATH="$HOME/.elan/bin:$PATH"

FAST=0
if [ "${1:-}" = "--fast" ]; then
  FAST=1
fi

PYTHON="${PYTHON:-python3}"

if [ "${SKIP_LEAN:-0}" = "1" ]; then
  echo "ERROR: SKIP_LEAN=1 is forbidden for verification (requires fresh Lean 4 build, leanchecker, and AxiomsCheck)" >&2
  exit 1
fi

echo "=== [1/5] Hygiene & em/en dash check ==="
if grep -rnIP '[\x{2013}\x{2014}]' "$PKG_DIR" \
  --exclude-dir=.lake --exclude-dir=__pycache__ --exclude="lit-check-*.md"; then
  echo "ERROR: em/en dash found in package files" >&2
  exit 1
fi

echo "=== [2/5] SymPy exact identities + paired sabotage controls ==="
"$PYTHON" -B code/verify_mstb_tk2.py --sympy-only > results/sympy_exact.txt
"$PYTHON" -B code/verify_mstb_tk2.py --self-test > results/sympy_and_sabotage.txt
cat results/sympy_and_sabotage.txt

if [ "$FAST" -eq 0 ]; then
  echo "=== [3/5] 40-digit Taylor-Plucker benchmarks ==="
  "$PYTHON" -B code/verify_mstb_tk2.py --all > results/verify_all.txt
  cat results/verify_all.txt
else
  echo "=== [3/5] Skipping full 40-digit sweep (--fast); checking archived verify_all.txt ==="
  test -s results/verify_all.txt
fi

echo "=== [4/5] Lean 4.36.0 build, leanchecker, and AxiomsCheck ==="
(
  cd lean
  lake build
  lake env leanchecker MstbTk2
  lake env lean AxiomsCheck.lean
)

echo "=== [5/5] SHA-256 verification ==="
if [ -f results/SHA256SUMS ]; then
  sha256sum -c results/SHA256SUMS
fi
echo "ALL CHECKS PASSED."
