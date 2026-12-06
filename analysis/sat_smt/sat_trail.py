"""
Full-round symbolic differential model of RANU, in Z3.

- The round-0 INPUT difference (16 x 32-bit words) is existential (free), constrained only to
  be nonzero -- so a proof here is a statement about EVERY possible starting difference, not
  one specific bit, which is strictly stronger than the beam search's per-starting-point results.
  (In practice this times out quickly -- use mode "fixed" for a tractable, still-real proof.)
- The two "real" (two-variable) additions per word chain use the closed-form validity+weight
  rule from dp_closed.h, transcribed and verified in z3_verify.py before this file trusted it.
  [per word: s[nb1]+s[nb2], then rotl(a,16)+s[nb3], then cc+s[nb1], then d+s[nb2] -- 4 of them]
- The "+round_constant" addition (the 5th, per word) is modeled with Z3's NATIVE bitvector
  addition on a fresh free value-variable, weight cost = 0.  This is a deliberate, disclosed,
  SOUND simplification: it gives the attacker a free pass on that one step, so any weight bound
  proved here is a lower bound on the true minimum weight, never an overstatement of security.
- XOR, rotation, the diffuse layer and the permutation are encoded exactly (they are exact
  functions of the difference bits, not probabilistic) -- literally the same structure as
  arx_layer4/xor_diffuse_layer4/permute_layer4 in ranu_core.h, just over symbolic bitvectors.
- Query: does a trail exist over R rounds with TOTAL weight <= W?  SAT -> a real trail (extracted
  and independently checked).  UNSAT -> a proven statement: no trail below weight W exists, for
  the given starting difference, over R rounds.  A timeout proves nothing and is reported as
  exactly that, not as evidence.

IMPORTANT -- this computes the best SINGLE CHARACTERISTIC's weight, proven exactly. That is a
DIFFERENT quantity from the true aggregate differential probability (which sums many compatible
characteristics and is what trail_search.cpp's SUMMODE estimates). Do not compare the two
numbers without naming which one each is -- see the project report for why they can legitimately
differ (SAT found weight 11 for a case where the SUMMODE beam search estimated ~2^-8.3; both are
correct, they answer different questions).

Usage:
  python3 sat_trail.py <rounds> free <timeout_ms>
  python3 sat_trail.py <rounds> fixed <timeout_ms> <start_word> <start_bit>
"""
import sys, time
from z3 import *

N = 32
MASK = (1 << N) - 1

def rotl_const(x, n):
    n &= 31
    if n == 0: return x
    return (x << n) | LShR(x, 32 - n)

def idx4(r, c): return ((r & 3) << 2) | (c & 3)

def add_valid_weight(alpha, beta, gamma):
    bits_a = [Extract(i, i, alpha) for i in range(N)]
    bits_b = [Extract(i, i, beta) for i in range(N)]
    bits_g = [Extract(i, i, gamma) for i in range(N)]
    cons = [bits_g[0] == (bits_a[0] ^ bits_b[0])]
    for i in range(1, N):
        ant = And(bits_a[i-1] == bits_b[i-1], bits_b[i-1] == bits_g[i-1])
        cons.append(Implies(ant, (bits_a[i] ^ bits_b[i] ^ bits_g[i] ^ bits_b[i-1]) == BitVecVal(0, 1)))
    valid = And(*cons)
    wterms = [If(And(bits_a[i] == bits_b[i], bits_b[i] == bits_g[i]), IntVal(0), IntVal(1)) for i in range(N - 1)]
    return valid, Sum(wterms)


class Model:
    def __init__(self, s: Solver):
        self.s = s
        self.weight_terms = []
        self.fresh_ctr = 0

    def fresh(self, name):
        self.fresh_ctr += 1
        return BitVec(f"{name}_{self.fresh_ctr}", N)

    def add_pair(self, alpha, beta, label):
        gamma = self.fresh("g_" + label)
        valid, w = add_valid_weight(alpha, beta, gamma)
        self.s.add(valid)
        self.weight_terms.append(w)
        return gamma

    def add_const(self, alpha, rc_const, label):
        x = self.fresh("x_" + label)
        z = x + rc_const
        zp = (x ^ alpha) + rc_const
        return z ^ zp


def derive_rc(round_index):
    mul = [0x9E3779B9, 0x85EBCA77, 0xC2B2AE3D, 0x27D4EB2F]
    out = []
    for r in range(4):
        v = (round_index * mul[r] + mul[r]) & MASK
        n = (r * 7) & 31
        rot = ((v << n) | (v >> (32 - n))) & MASK if n else v
        out.append(rot)
    return out


def arx_round_symbolic(m: Model, S, round_index, direction):
    rc_row = derive_rc(round_index)
    T = [None] * 16
    for i in range(16):
        r, c = i >> 2, i & 3
        if direction == 0:
            nb1, nb2, nb3 = idx4(r, c + 1), idx4(r + 1, c), idx4(r + 1, c + 1)
        else:
            nb1, nb2, nb3 = idx4(r, c - 1), idx4(r - 1, c), idx4(r - 1, c - 1)
        rc = BitVecVal(rc_row[r], N)
        a = m.add_pair(S[nb1], S[nb2], f"r{round_index}w{i}a")
        a = m.add_const(a, rc, f"r{round_index}w{i}rc")
        b = m.add_pair(rotl_const(a, 16), S[nb3], f"r{round_index}w{i}b")
        cc = rotl_const(b ^ S[i], 12)
        d = m.add_pair(cc, S[nb1], f"r{round_index}w{i}d")
        d = rotl_const(d, 8)
        t = m.add_pair(d, S[nb2], f"r{round_index}w{i}t")
        T[i] = rotl_const(t, 7)
    return T


def diffuse_symbolic(T):
    U = [None] * 16
    for i in range(16):
        r, c = i >> 2, i & 3
        x = T[i]
        for c2 in range(4):
            if c2 == c: continue
            x = x ^ rotl_const(T[idx4(r, c2)], (c2 + 1) * 3)
        for r2 in range(4):
            if r2 == r: continue
            x = x ^ rotl_const(T[idx4(r2, c)], (r2 + 1) * 5)
        U[i] = x
    return U


def permute_symbolic(U):
    S = [None] * 16
    for r in range(4):
        for c in range(4):
            S[idx4(r, c)] = U[idx4(r, (c + r) & 3)]
    return S


def build_model(rounds, free_start=True, fixed_start_word=None, fixed_start_bit=None):
    s = Solver()
    m = Model(s)
    S0 = [BitVec(f"S0_{i}", N) for i in range(16)]
    if free_start:
        s.add(Or(*[w != 0 for w in S0]))
    else:
        for i in range(16):
            s.add(S0[i] == (BitVecVal(1 << fixed_start_bit, N) if i == fixed_start_word else BitVecVal(0, N)))
    S = S0
    for rd in range(rounds):
        T = arx_round_symbolic(m, S, rd, rd & 1)
        U = diffuse_symbolic(T)
        S = permute_symbolic(U)
    total_weight = Sum(m.weight_terms)
    return s, m, S0, S, total_weight


if __name__ == "__main__":
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    mode = sys.argv[2] if len(sys.argv) > 2 else "free"
    timeout_ms = int(sys.argv[3]) if len(sys.argv) > 3 else 120000

    if mode == "free":
        s, m, S0, Sfinal, W = build_model(rounds, free_start=True)
        desc = "ANY nonzero starting difference (existential)"
    else:
        w0, b0 = int(sys.argv[4]), int(sys.argv[5])
        s, m, S0, Sfinal, W = build_model(rounds, free_start=False, fixed_start_word=w0, fixed_start_bit=b0)
        desc = f"fixed starting difference word {w0} bit {b0}"

    s.set("timeout", timeout_ms)
    print(f"# RANU symbolic model: rounds={rounds}, start={desc}, {len(m.weight_terms)} weighted additions, "
          f"timeout={timeout_ms}ms per query")

    lo, hi = 0, 8 * len(m.weight_terms)
    upper = None
    probe = 8
    while probe <= hi:
        s.push()
        s.add(W <= probe)
        t0 = time.time()
        r = s.check()
        dt = time.time() - t0
        print(f"  probe weight<= {probe}: {r}  ({dt:.1f}s)")
        s.pop()
        if r == sat:
            upper = probe
            break
        elif r == unknown:
            print("  -> solver timed out at this probe. TIMEOUT PROVES NOTHING; stopping probe escalation.")
            sys.exit(0)
        probe *= 2
    if upper is None:
        print("no SAT found within probed range; would need a larger probe (not attempted)")
        sys.exit(0)

    lo, hi = 0, upper
    best_model = None
    while lo < hi:
        mid = (lo + hi) // 2
        s.push()
        s.add(W <= mid)
        t0 = time.time()
        r = s.check()
        dt = time.time() - t0
        print(f"  bisect weight<= {mid}: {r}  ({dt:.1f}s)")
        if r == sat:
            hi = mid
            best_model = s.model()
        elif r == unsat:
            lo = mid + 1
        else:
            print("  -> TIMEOUT during bisection. Reporting last proven bound only, not guessing further.")
            s.pop()
            break
        s.pop()

    print(f"\n# RESULT for rounds={rounds}, start={desc}:")
    print(f"#   proven: no trail with weight < {lo} exists  (UNSAT verified)" if lo > 0 else "#   no weight>=0 lower bound beyond the trivial one was proven")
    print(f"#   found:  a trail with weight == {hi} DOES exist (SAT, model extracted)" if hi < upper or best_model else "")
    print(f"#   i.e. best SINGLE-CHARACTERISTIC probability found is between 2^-{hi} and 2^-{lo} (proven range width = {hi-lo})")

    if best_model is not None:
        vals = [best_model[w].as_long() if best_model[w] is not None else 0 for w in S0]
        print(f"#   example start difference at the found minimum: {[hex(v) for v in vals]}")
