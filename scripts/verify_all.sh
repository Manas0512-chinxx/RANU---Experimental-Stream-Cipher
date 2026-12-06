#!/usr/bin/env bash
# verify_all.sh -- rebuild and re-run every fast verification in this repository.
#
# Usage:   bash scripts/verify_all.sh
# Needs:   g++ (C++17), python3 with numpy-free stdlib only, and `pip install z3-solver`
#          for the SMT cross-check (skipped with a notice if z3 is missing).
# Builds:  everything is compiled into a temporary directory; nothing is written into the
#          source tree.
# Runtime: roughly 1-2 minutes. The long-running experiments (SAT proofs for rounds 1-2,
#          the 400M-800M-sample linear validations, PractRand/NIST STS) are NOT run here;
#          see analysis/*/README or the paper for the exact commands.
#
# This script verifies that the TOOLS are correct (exhaustive brute-force cross-checks).
# It does not, and cannot, verify that the CIPHER is secure.

set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD="$(mktemp -d -t ranu_verify_XXXXXX)"
trap 'rm -rf "$BUILD"' EXIT

CXX="${CXX:-g++}"
CXXFLAGS="-O2 -std=c++17 -Wall"
INC="-I$ROOT/src -I$ROOT/analysis/differential -I$ROOT/analysis/linear"

pass=0; fail=0; skip=0
report() { # name status
  case "$2" in
    PASS) printf "  [PASS] %s\n" "$1"; pass=$((pass+1));;
    SKIP) printf "  [SKIP] %s\n" "$1"; skip=$((skip+1));;
    *)    printf "  [FAIL] %s\n" "$1"; fail=$((fail+1));;
  esac
}

build_run() { # name source [extra flags] -- builds and runs, expects "RESULT: PASS" in output
  local name="$1" src="$2"; shift 2
  if $CXX $CXXFLAGS "$@" $INC "$src" -o "$BUILD/$name" 2>"$BUILD/$name.err"; then
    if "$BUILD/$name" > "$BUILD/$name.out" 2>&1 && grep -q "PASS" "$BUILD/$name.out"; then
      report "$name" PASS
    else
      report "$name" FAIL; tail -5 "$BUILD/$name.out"
    fi
  else
    report "$name (compile)" FAIL; head -5 "$BUILD/$name.err"
  fi
}

echo "== Paper appendix code is identical to the real source =="
if cmp -s "$ROOT/src/ranu_core.h" "$ROOT/paper/ranu_core.h"; then report paper_appendix_matches_src PASS; else report paper_appendix_matches_src FAIL; fi

echo "== Differential-probability tools (exhaustive vs brute force) =="
build_run dp_verify   "$ROOT/analysis/differential/dp_verify.cpp"
build_run dp_verify2  "$ROOT/analysis/differential/dp_verify2.cpp"

echo "== Linear-correlation tool (exhaustive vs brute force) =="
build_run lin_verify  "$ROOT/analysis/linear/lin_verify.cpp"

echo "== Diffuse+permute exact backward mask relation =="
if python3 "$ROOT/analysis/linear/diffuse_mask.py" 2>&1 | grep -q "RESULT: PASS"; then
  report diffuse_mask PASS; else report diffuse_mask FAIL; fi

echo "== Python port vs verified C++ linear automaton =="
if python3 "$ROOT/analysis/linear/lin_port.py" 2>&1 | grep -q "RESULT: PASS"; then
  report lin_port PASS; else report lin_port FAIL; fi

echo "== Z3 encoding vs trusted closed-form tool =="
if python3 -c "import z3" 2>/dev/null; then
  if python3 "$ROOT/analysis/sat_smt/z3_verify.py" 2>&1 | grep -q "RESULT: PASS"; then
    report z3_verify PASS; else report z3_verify FAIL; fi
else
  echo "  (z3-solver not installed: pip install z3-solver)"; report z3_verify SKIP
fi

echo "== Trail-search regression (2 rounds, deterministic result expected) =="
if $CXX $CXXFLAGS $INC "$ROOT/analysis/differential/trail_search.cpp" -o "$BUILD/trail_search" 2>"$BUILD/ts.err"; then
  if SUMMODE=1 "$BUILD/trail_search" 2 16 16 32 32 0.5 12:31 2>&1 | grep -q "R1: 2^-8.3"; then
    report "trail_search (round 1 = 2^-8.3)" PASS; else report trail_search FAIL; fi
else report "trail_search (compile)" FAIL; head -5 "$BUILD/ts.err"; fi

echo "== Keystream generator wired to the real cipher =="
if $CXX $CXXFLAGS $INC "$ROOT/analysis/statistical/keystream_gen.cpp" -o "$BUILD/kg" 2>/dev/null \
   && $CXX $CXXFLAGS $INC "$ROOT/analysis/statistical/crosscheck.cpp" -o "$BUILD/cc" 2>/dev/null; then
  A="$("$BUILD/kg" 6 64 2>/dev/null | od -A n -t x1 | tr -d ' \n')"
  B="$("$BUILD/cc")"
  if [ -n "$A" ] && [ "$A" = "$B" ]; then report keystream_gen_matches_cipher PASS; else report keystream_gen_matches_cipher FAIL; fi
else report "keystream_gen (compile)" FAIL; fi

echo "== AVX2 implementation vs scalar reference =="
if grep -q avx2 /proc/cpuinfo 2>/dev/null || [ "$(uname)" = "Darwin" ]; then
  build_run verify_avx2 "$ROOT/analysis/simd/verify_avx2.cpp" -mavx2
  if $CXX $CXXFLAGS -mavx2 $INC "$ROOT/analysis/simd/edge_cases.cpp" -o "$BUILD/edge" 2>/dev/null \
     && "$BUILD/edge" 2>&1 | grep -q "total failures: 0"; then
    report avx2_edge_cases PASS; else report avx2_edge_cases FAIL; fi
else
  echo "  (no AVX2 detected on this CPU)"; report avx2 SKIP
fi

echo
echo "Summary: $pass passed, $fail failed, $skip skipped."
[ "$fail" -eq 0 ]
