"""
Exact backward linear-mask propagation through RANU's diffuse+permute layers.
These are pure XOR/rotation/data-movement -- no addition, no probability, no search.
For a GF(2)-linear map y = M(x), masking satisfies Gamma_y . y = (M^T Gamma_y) . x exactly
(correlation magnitude 1, always) -- this function computes that backward map directly from
the forward definitions of xor_diffuse_layer4 and permute_layer4, rather than building and
transposing the full 512x512 matrix (equivalent, just more direct).

Verified below by checking parity(Gamma_out . s_out) == parity(Gamma_t . t) for MANY random t
-- this must hold for EVERY random t, exactly, with zero exceptions, or the backward relation
is wrong (unlike the ARX layer, there is no notion of "mostly matches" here).
"""
import random

MASK = 0xFFFFFFFF
def rotl(x, n):
    n &= 31
    return ((x << n) | (x >> (32 - n))) & MASK
def rotr(x, n):
    return rotl(x, -n)
def idx4(r, c):
    return ((r & 3) << 2) | (c & 3)


def diffuse_forward(t):
    u = [0] * 16
    for i in range(16):
        r, c = i >> 2, i & 3
        x = t[i]
        for c2 in range(4):
            if c2 == c: continue
            x ^= rotl(t[idx4(r, c2)], (c2 + 1) * 3)
        for r2 in range(4):
            if r2 == r: continue
            x ^= rotl(t[idx4(r2, c)], (r2 + 1) * 5)
        u[i] = x
    return u


def permute_forward(u):
    s = [0] * 16
    for r in range(4):
        for c in range(4):
            s[idx4(r, c)] = u[idx4(r, (c + r) & 3)]
    return s


def round_output_mask_to_arx_output_mask(Gamma_out):
    """Backward through permute then diffuse: Gamma_out (mask on s_out, 16 words) -> Gamma_t
    (mask on t, the ARX layer's output, 16 words). Pure accumulation, no search."""
    # invert permute: s_out[idx(r,c)] = u[idx(r,(c+r)&3)]  => Gamma_u[idx(r,(c+r)&3)] gets
    # Gamma_out[idx(r,c)] (pure data move, mask unchanged)
    Gamma_u = [0] * 16
    for r in range(4):
        for c in range(4):
            Gamma_u[idx4(r, (c + r) & 3)] = Gamma_out[idx4(r, c)]

    # invert diffuse: u[i] = t[i] ^ (rotated row-mates) ^ (rotated col-mates)
    # => Gamma_t[j] accumulates (XOR) rotr(Gamma_u[i], shift) for every (i, shift) where t[j]
    # contributes to u[i] with that shift.
    Gamma_t = [0] * 16
    for i in range(16):
        r, c = i >> 2, i & 3
        if Gamma_u[i] == 0:
            continue
        # self term, shift 0
        Gamma_t[i] ^= rotr(Gamma_u[i], 0)
        for c2 in range(4):
            if c2 == c: continue
            j = idx4(r, c2)
            Gamma_t[j] ^= rotr(Gamma_u[i], (c2 + 1) * 3)
        for r2 in range(4):
            if r2 == r: continue
            j = idx4(r2, c)
            Gamma_t[j] ^= rotr(Gamma_u[i], (r2 + 1) * 5)
    return Gamma_t


if __name__ == "__main__":
    random.seed(321)

    def popcount(x):
        return bin(x).count("1")

    print("=== Verifying exact backward mask propagation through diffuse+permute ===")
    bad = 0
    N_TARGETS = 20
    N_T_SAMPLES = 200
    for trial in range(N_TARGETS):
        Gamma_out = [random.getrandbits(32) for _ in range(16)]
        Gamma_t = round_output_mask_to_arx_output_mask(Gamma_out)
        for _ in range(N_T_SAMPLES):
            t = [random.getrandbits(32) for _ in range(16)]
            u = diffuse_forward(t)
            s_out = permute_forward(u)
            lhs = 0
            for i in range(16):
                lhs ^= popcount(Gamma_out[i] & s_out[i]) & 1
            rhs = 0
            for i in range(16):
                rhs ^= popcount(Gamma_t[i] & t[i]) & 1
            if lhs != rhs:
                bad += 1
                if bad <= 3:
                    print(f"MISMATCH trial {trial}: parity(Gamma_out.s_out)={lhs} != parity(Gamma_t.t)={rhs}")
    print(f"\n{N_TARGETS} random target masks x {N_T_SAMPLES} random t vectors = {N_TARGETS*N_T_SAMPLES} checks, mismatches={bad}")
    print("RESULT:", "PASS -- backward relation is exact, as expected for a pure linear layer" if bad == 0 else "FAIL")
