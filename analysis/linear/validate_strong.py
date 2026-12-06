import sys, random
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin_port import eval_general, eval_const
from validate_algebra import rotr, rotl, derive_rc, empirical_correlation, MASK

def best_pair(Gz, pool, evalfn, fixed_yc=None):
    """Try all (Gx,Gy) from pool x pool (or eval_const(Gx,Gz,yc) if fixed_yc given), return the
    one maximizing |correlation|."""
    best = (0.0, 0, 0)
    if fixed_yc is not None:
        for gx in pool:
            c = eval_general(32, gx, 0, Gz) if False else None
        for gx in pool:
            c = __import__("lin_port").eval_const(32, gx, Gz, fixed_yc)
            if abs(c) > abs(best[0]):
                best = (c, gx, None)
        return best
    for gx in pool:
        for gy in pool:
            c = eval_general(32, gx, gy, Gz)
            if abs(c) > abs(best[0]):
                best = (c, gx, gy)
    return best


if __name__ == "__main__":
    random.seed(7)
    rc_row = derive_rc(0)
    rc = rc_row[0]

    # candidate pool: low Hamming-weight masks, likely to include high-correlation choices
    pool = [0, 1]
    for b in range(32):
        pool.append(1 << b)
    for b in range(31):
        pool.append((1 << b) | (1 << (b + 1)))
    pool = list(set(pool))

    print(f"=== Strong validation: greedy search for high-correlation masks, pool size {len(pool)} ===\n")

    for Gt in [1, 0x80000000, 0x00010001, 7]:
        Gsum1 = rotr(Gt, 7)
        c1, Gd, Gnb2_use2 = best_pair(Gsum1, pool, None)

        Gsum2 = rotr(Gd, 8)
        c2, Gcc, Gnb1_use2 = best_pair(Gsum2, pool, None)

        Gpre12 = rotr(Gcc, 12)
        Gb = Gpre12
        Gsi = Gpre12

        c4, GrotA, Gnb3 = best_pair(Gb, pool, None)
        Ga = rotr(GrotA, 16)

        c6, Ga1, _ = best_pair(Ga, pool, None, fixed_yc=rc)

        c7, Gnb1_use1, Gnb2_use1 = best_pair(Ga1, pool, None)

        Gnb1f = Gnb1_use1 ^ Gnb1_use2
        Gnb2f = Gnb2_use1 ^ Gnb2_use2
        Gnb3f = Gnb3
        Gsif = Gsi

        predicted = c1 * c2 * c4 * c6 * c7
        empirical = empirical_correlation(Gnb1f, Gnb2f, Gnb3f, Gsif, Gt, rc, trials=4_000_000, seed=42)

        print(f"Gt={Gt:#010x}: per-step corr = [{c1:+.4f},{c2:+.4f},{c4:+.4f},{c6:+.4f},{c7:+.4f}]")
        gap = empirical - predicted
        print(f"   predicted (product) = {predicted:+.6f}   empirical (4M samples) = {empirical:+.6f}   "
              f"gap (empirical - predicted) = {gap:+.6f}   [sampling noise ~ +-0.0015]")
        print(f"   external masks: nb1={Gnb1f:#010x} nb2={Gnb2f:#010x} nb3={Gnb3f:#010x} s_i={Gsif:#010x}\n")
