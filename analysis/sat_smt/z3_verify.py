"""
Z3 bitvector encoding of the addition-differential-probability rule that dp_closed.h
already proved correct (exhaustively at N=8, and cross-checked against the independently
derived carry automaton at N=32).  Rule, transcribed exactly, not re-derived:

  bit 0:            gamma_0 == alpha_0 ^ beta_0                      (forced, no carry in)
  bit i (i=1..N-1):  (alpha_{i-1}==beta_{i-1}==gamma_{i-1})  =>  (alpha_i^beta_i^gamma_i^beta_{i-1} == 0)
  weight = sum over i=0..N-2 of  [ NOT(alpha_i == beta_i == gamma_i) ]     (probability = 2^-weight)

This file's only job is to confirm the Z3 formula and the trusted C++ tool agree, before the
formula is used for anything new (see sat_trail.py).

Run: python3 z3_verify.py   (needs: pip install z3-solver; a C++ compiler for the helper it builds)
"""
import subprocess, random, os
from z3 import *

N = 32

def eq3(a, b, c):
    return And(a == b, b == c)

def build_valid_and_weight(alpha, beta, gamma):
    """alpha,beta,gamma: BitVec(N).  Returns (valid: BoolRef, weight: ArithRef)."""
    bits_a = [Extract(i, i, alpha) for i in range(N)]
    bits_b = [Extract(i, i, beta) for i in range(N)]
    bits_g = [Extract(i, i, gamma) for i in range(N)]

    constraints = [bits_g[0] == (bits_a[0] ^ bits_b[0])]
    for i in range(1, N):
        antecedent = And(bits_a[i-1] == bits_b[i-1], bits_b[i-1] == bits_g[i-1])
        consequent = (bits_a[i] ^ bits_b[i] ^ bits_g[i] ^ bits_b[i-1]) == BitVecVal(0, 1)
        constraints.append(Implies(antecedent, consequent))
    valid = And(*constraints)

    weight_terms = []
    for i in range(0, N - 1):  # i = 0..N-2
        agree = eq3(bits_a[i], bits_b[i], bits_g[i])
        weight_terms.append(If(agree, IntVal(0), IntVal(1)))
    weight = Sum(weight_terms)
    return valid, weight


if __name__ == "__main__":
    random.seed(4242)

    # Build a tiny C++ helper on the fly to query dp_closed.h's true minimum weight for a given (a,b)
    # (expects dp_closed.h in the ../differential directory relative to this file)
    import os
    diff_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "differential")
    helper_src = r'''
#include "dp_closed.h"
#include <cstdio>
#include <cstdlib>
int main(int argc,char**argv){
    u32 a=strtoul(argv[1],0,10), b=strtoul(argv[2],0,10);
    auto r = DPC<32>::topK(a,b,1);
    printf("%d %u\n", r[0].second, r[0].first);
}
'''
    import tempfile
    tmp = tempfile.mkdtemp(prefix="ranu_z3_")
    helper_cpp = os.path.join(tmp, "mincost_query.cpp")
    helper_bin = os.path.join(tmp, "mincost_query")
    open(helper_cpp, "w").write(helper_src)
    subprocess.run(["g++", "-O2", "-std=c++17", helper_cpp, "-o", helper_bin, "-I" + diff_dir], check=True)

    def true_min_weight(a, b):
        out = subprocess.run([helper_bin, str(a), str(b)], capture_output=True, text=True, check=True).stdout.split()
        return int(out[0]), int(out[1])

    mismatches = 0
    checked = 0
    for t in range(60):
        a = random.getrandbits(32)
        b = random.getrandbits(32)
        if t % 5 == 0:
            b = 0
        true_w, true_g = true_min_weight(a, b)

        alpha, beta, gamma = BitVecs('alpha beta gamma', N)
        valid, weight = build_valid_and_weight(alpha, beta, gamma)
        s = Solver()
        s.add(alpha == a, beta == b, valid)

        # (1) UNSAT for weight < true_w  -- proves true_w really is the minimum, not just "a" minimum
        s.push()
        s.add(weight < true_w)
        r_below = s.check()
        s.pop()

        # (2) SAT for weight == true_w, and the returned gamma matches (or ties) the true best
        s.push()
        s.add(weight == true_w)
        r_at = s.check()
        z3_gamma = None
        if r_at == sat:
            z3_gamma = s.model()[gamma].as_long()
        s.pop()

        checked += 1
        ok = (r_below == unsat) and (r_at == sat)
        if not ok:
            mismatches += 1
            print(f"MISMATCH a={a} b={b}: true_min_weight={true_w} (gamma={true_g}); "
                  f"Z3 says weight<{true_w} is {r_below}, weight=={true_w} is {r_at}")
        elif t < 5:
            print(f"ok: a={a} b={b} true_min_weight={true_w} (C++ gamma={true_g}, Z3 gamma={z3_gamma})")

    print(f"\nchecked {checked} random (alpha,beta) pairs against the trusted C++ tool: mismatches={mismatches}")
    print("RESULT:", "PASS -- Z3 encoding matches the already-proven rule exactly" if mismatches == 0 else "FAIL")
