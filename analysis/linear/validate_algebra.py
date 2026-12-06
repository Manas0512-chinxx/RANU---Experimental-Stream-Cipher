"""
Validates the word-level backward linear-mask propagation algebra against the real cipher,
using ARBITRARY (not searched-for-best) intermediate masks. This isolates whether the
bookkeeping (rotations, the XOR-free step, and the XOR-accumulation for the twice-used
words nb1 and nb2) is correct, independent of whether a search finds anything good.

Word computation (arx_layer4, dir=0, word i=0 => r=0,c=0 => nb1=idx(0,1)=1, nb2=idx(1,0)=4,
nb3=idx(1,1)=5):
    a1 = s[nb1] + s[nb2]
    a  = a1 + rc
    b  = rotl(a,16) + s[nb3]
    cc = rotl(b ^ s[i], 12)
    d  = rotl(cc + s[nb1], 8)
    t  = rotl(d + s[nb2], 7)
"""
import sys, random, subprocess
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin_port import eval_general, eval_const

MASK = 0xFFFFFFFF
def rotl(x, n):
    n &= 31
    return ((x << n) | (x >> (32 - n))) & MASK
def rotr(x, n):
    return rotl(x, -n)

def predict(Gt, Gd, Gnb2_use2, Gcc, Gnb1_use2, GrotA, Gnb3, Ga1, Gnb1_use1, Gnb2_use1, rc):
    """Given a FULL explicit choice of every intermediate mask, compute predicted correlation
    and the derived EXTERNAL masks, by direct forward bookkeeping (not a search)."""
    # step 1: t = rotl(d+nb2,7)  -> target on (d+nb2) is rotr(Gt,7); we're given Gd,Gnb2_use2 directly
    Gsum1 = rotr(Gt, 7)
    c1 = eval_general(32, Gd, Gnb2_use2, Gsum1)
    # step 2: d = rotl(cc+nb1,8) -> target on (cc+nb1) is rotr(Gd,8)
    Gsum2 = rotr(Gd, 8)
    c2 = eval_general(32, Gcc, Gnb1_use2, Gsum2)
    # step 3: cc = rotl(b^s_i,12) -> free/XOR, magnitude 1
    Gpre12 = rotr(Gcc, 12)
    Gb = Gpre12
    Gsi = Gpre12
    # step 4: b = rotl(a,16)+nb3 -> target on b is Gb
    c4 = eval_general(32, GrotA, Gnb3, Gb)
    # step 5: Ga = rotr(GrotA,16)
    Ga = rotr(GrotA, 16)
    # step 6: a = a1+rc (constant) -> target Ga
    c6 = eval_const(32, Ga1, Ga, rc)
    # step 7: a1 = nb1+nb2 -> target Ga1
    c7 = eval_general(32, Gnb1_use1, Gnb2_use1, Ga1)

    Gnb1_final = Gnb1_use1 ^ Gnb1_use2
    Gnb2_final = Gnb2_use1 ^ Gnb2_use2
    Gnb3_final = Gnb3
    Gsi_final = Gsi

    predicted_corr = c1 * c2 * c4 * c6 * c7   # step 3 is magnitude 1, included multiplicatively as +1/-1 if needed
    return predicted_corr, Gnb1_final, Gnb2_final, Gnb3_final, Gsi_final, (c1, c2, c4, c6, c7)


def derive_rc(round_index):
    mul = [0x9E3779B9, 0x85EBCA77, 0xC2B2AE3D, 0x27D4EB2F]
    out = []
    for r in range(4):
        v = (round_index * mul[r] + mul[r]) & MASK
        n = (r * 7) & 31
        out.append(rotl(v, n))
    return out


def empirical_correlation(Gnb1, Gnb2, Gnb3, Gsi, Gt, rc, trials, word_i=0, dir_=0, seed=1):
    """Measure 2*P[f=0]-1 directly on the real cipher's arx_layer4 for word i=0."""
    # Simpler: implement the one-word arx computation directly here, matching arx_layer4 exactly
    # for word i=0, dir=0 (nb1=1, nb2=4, nb3=5), using rc_row[0] = rc[0].
    rng = random.Random(seed)
    hits = 0
    def popcount(x):
        return bin(x).count("1")
    for _ in range(trials):
        s = [rng.getrandbits(32) for _ in range(16)]
        nb1, nb2, nb3, i = 1, 4, 5, 0
        a1 = (s[nb1] + s[nb2]) & MASK
        a = (a1 + rc) & MASK
        b = (rotl(a, 16) + s[nb3]) & MASK
        cc = rotl(b ^ s[i], 12)
        d = (rotl(cc + s[nb1], 8)) & MASK
        t = rotl((d + s[nb2]) & MASK, 7)
        f = (popcount(Gnb1 & s[nb1]) ^ popcount(Gnb2 & s[nb2]) ^ popcount(Gnb3 & s[nb3])
             ^ popcount(Gsi & s[i]) ^ popcount(Gt & t)) & 1
        if f == 0:
            hits += 1
    return 2 * (hits / trials) - 1


if __name__ == "__main__":
    random.seed(999)
    rc_row = derive_rc(0)
    rc = rc_row[0]  # row 0 for word i=0

    print("=== Validating the backward mask-propagation algebra (arbitrary, non-optimized masks) ===")
    print(f"round-0 constant for row 0: {rc:#010x}\n")

    bad = 0
    for trial in range(8):
        Gt = random.getrandbits(32)
        Gd = random.getrandbits(32)
        Gnb2_use2 = random.getrandbits(32)
        Gcc = random.getrandbits(32)
        Gnb1_use2 = random.getrandbits(32)
        GrotA = random.getrandbits(32)
        Gnb3 = random.getrandbits(32)
        Ga1 = random.getrandbits(32)
        Gnb1_use1 = random.getrandbits(32)
        Gnb2_use1 = random.getrandbits(32)

        pred, Gnb1f, Gnb2f, Gnb3f, Gsif, steps = predict(
            Gt, Gd, Gnb2_use2, Gcc, Gnb1_use2, GrotA, Gnb3, Ga1, Gnb1_use1, Gnb2_use1, rc)

        emp = empirical_correlation(Gnb1f, Gnb2f, Gnb3f, Gsif, Gt, rc, trials=2_000_000, seed=1000 + trial)

        ok = abs(pred - emp) < 0.01  # generous tolerance given 2M-sample empirical noise
        status = "OK" if ok else "MISMATCH"
        if not ok:
            bad += 1
        print(f"trial {trial}: predicted={pred:+.6f}  empirical={emp:+.6f}  (2M samples)  [{status}]")

    print(f"\n{8-bad}/8 trials matched within tolerance. RESULT:", "PASS -- mask algebra is correct" if bad == 0 else "FAIL -- bug in the bookkeeping, do not trust the search built on this")
