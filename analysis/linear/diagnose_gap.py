"""
NEGATIVE RESULT -- this attempted isolation test is INVALID and is kept as a record.

Question: why does validate_strong.py's predicted correlation (a single trail's product of
per-addition correlations) fall below the measured correlation (by 1.5-2.5x in three
clearly-nonzero single-word cases)?  Two standard candidates:
  H1  dependence: nb1 and nb2 are each used twice per word, so piling-up's independence
      assumption fails;
  H2  linear hull: other intermediate-mask trails with the same end masks also contribute,
      so the true correlation is a signed SUM over trails, not one trail's product.

Attempted test of H1: force the second use of nb1 and nb2 to mask 0 (single use) and compare.
Why it cannot work: for z = x + y with x, y uniform, if y's mask is 0 and the output mask is
nonzero, then z is independent of x and the correlation is identically 0.  So every candidate
returns predicted = 0 and the test can never produce an informative (nonzero) case.  An earlier
version of this file reported one such zero-vs-zero agreement as confirmation of H1; that was
wrong.  The cause of the gap is OPEN: H1 and H2 are both untested.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin_port import eval_general, eval_const
from validate_algebra import rotr, derive_rc, empirical_correlation

POOL = list(set([0, 1] + [1 << b for b in range(32)] + [(1 << b) | (1 << (b + 1)) for b in range(31)]))

def best_pair_second_zero(Gz):
    best = (0.0, 0)
    for gx in POOL:
        c = eval_general(32, gx, 0, Gz)
        if abs(c) > abs(best[0]):
            best = (c, gx)
    return best

def best_pair(Gz):
    best = (0.0, 0, 0)
    for gx in POOL:
        for gy in POOL:
            c = eval_general(32, gx, gy, Gz)
            if abs(c) > abs(best[0]):
                best = (c, gx, gy)
    return best

def single_use_trail(Gt, rc):
    """Same chain as validate_algebra.predict, but second uses of nb1 (step 2) and nb2 (step 1) forced to 0."""
    c1, Gd = best_pair_second_zero(rotr(Gt, 7))      # d + nb2 ; nb2 second use = 0
    c2, Gcc = best_pair_second_zero(rotr(Gd, 8))     # cc + nb1 ; nb1 second use = 0
    Gpre12 = rotr(Gcc, 12)
    Gb, Gsi = Gpre12, Gpre12
    c4, GrotA, Gnb3 = best_pair(Gb)
    Ga = rotr(GrotA, 16)
    best_c6, Ga1 = 0.0, 0
    for gx in POOL:
        c = eval_const(32, gx, Ga, rc)
        if abs(c) > abs(best_c6):
            best_c6, Ga1 = c, gx
    c7, Gnb1_use1, Gnb2_use1 = best_pair(Ga1)
    predicted = c1 * c2 * c4 * best_c6 * c7
    return predicted, (Gnb1_use1, Gnb2_use1, Gnb3, Gsi)

if __name__ == "__main__":
    rc = derive_rc(0)[0]
    candidates = [1, 2, 4, 8, 0x80000000, 0x40000000, 0x3, 0x7, 0xF, 0xC0000000, 0x80000001, 0x00010001]
    print("=== single-use diagnostic: second uses of nb1, nb2 forced to mask 0 ===")
    print("(only cases with |predicted| > 0.01 would be informative)\n")
    informative = 0
    for Gt in candidates:
        pred, ext = single_use_trail(Gt, rc)
        if abs(pred) > 0.01:
            emp = empirical_correlation(ext[0], ext[1], ext[2], ext[3], Gt, rc, trials=4_000_000, seed=42)
            informative += 1
            print(f"Gt={Gt:#010x}: predicted={pred:+.5f}  empirical={emp:+.5f}  gap={emp-pred:+.5f}   [informative]", flush=True)
        else:
            print(f"Gt={Gt:#010x}: predicted={pred:+.5f}  (skipped)   [not informative: predicted ~ 0]", flush=True)
    print(f"\n{informative} informative case(s).")
    if informative == 0:
        print("As expected: forcing an operand mask to 0 makes the addition's correlation identically 0,")
        print("so this test cannot discriminate H1 from H2. The cause of the predicted/measured gap is OPEN.")
