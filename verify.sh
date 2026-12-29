#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# Ensure no stale bytecode pollutes the repo
export PYTHONDONTWRITEBYTECODE=1

# 1. Confirm -O and PYTHONOPTIMIZE=1 are refused with exit code 2
set +e
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 scripts/prove_theorem_1.py >/dev/null 2>&1
RC_ENV=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_ENV" -ne 2 ]]; then
  echo "FAIL: -O rc=$RC_O, PYTHONOPTIMIZE=1 rc=$RC_ENV (expected 2, 2)"
  exit 1
fi
echo "GUARD PASS: -O rc=$RC_O, PYTHONOPTIMIZE=1 rc=$RC_ENV"

# 2. Run all 5 theorem scripts + dynamic primary-source audit
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py
python3 -B scripts/audit_literature.py

# 3. Compile & run zero-warning ISO C++17 independent cross-check
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/verify_pc1471 cpp/verify_pc1471.cpp
./cpp/verify_pc1471
rm -f cpp/verify_pc1471

# 4. Cross-check C++17 outputs against SymPy / FLINT / 80-dps Arb
python3 -B scripts/compare_cpp.py

# 5. Verify manifest.json (if present) and run 30-test adversarial tamper suite
if [[ -f manifest.json ]]; then
  python3 -B scripts/build_manifest.py verify
fi
python3 -B tests/test_adversarial.py

# 6. Hygiene: zero .pyc / __pycache__, zero leak tokens
PYC_COUNT="$(find "$ROOT" -maxdepth 4 \( -name '*.pyc' -o -name '__pycache__' \) | wc -l)"
TOK_PAT="answer_""keys|/""audit/|pscratch""/sd/x/|global""/homes/x/|OPENPHYSICS-BENCH ""CANARY"
LEAK_HITS="$(grep -rnE "$TOK_PAT" \
  scripts cpp data tests trace README.md proof.md log.md 2>/dev/null | wc -l || true)"
echo "PYC_COUNT=$PYC_COUNT"
echo "LEAK_HITS=$LEAK_HITS"
if [[ "$PYC_COUNT" -ne 0 || "$LEAK_HITS" -ne 0 ]]; then
  echo "FAIL: hygiene check failed"
  exit 1
fi

echo "VERIFY_ALL=PASS"
