// lin.h -- exact linear-correlation machinery for modular addition mod 2^N, derived from
// scratch (not recited from Wallen's paper), to be verified against brute force before trust.
//
// For z = x + y mod 2^N, and masks (Gx, Gy, Gz), define
//     f(x,y) = (Gx . x) xor (Gy . y) xor (Gz . z)      [ . = bitwise AND then parity (XOR-sum) ]
// Correlation C(Gx,Gy->Gz) = (1/2^{2N}) * sum_{x,y} (-1)^f(x,y)  in [-1, 1].
//
// Derivation: z_i = x_i ^ y_i ^ c_i, where c_i is the carry INTO bit i (c_0 = 0,
// c_{i+1} = maj(x_i, y_i, c_i)). Process bits LSB->MSB, tracking the carry as a 2-state
// system and accumulating the SIGNED partial sum A_i(c) = sum over all (x_0..x_{i-1},
// y_0..y_{i-1}) landing on carry-into-bit-i = c, of (-1)^{partial f so far}. Transition:
//     A_{i+1}(c') = sum_{x_i,y_i} sum_{c : maj(x_i,y_i,c)=c'} A_i(c) * (-1)^{Gx_i x_i ^ Gy_i y_i ^ Gz_i(x_i^y_i^c)}
// Final: S = A_N(0) + A_N(1) (both final-carry outcomes included -- mod-2^N addition discards
// the carry out of the top bit). C = S / 2^{2N}.
//
// "constY" variant: y is a KNOWN CONSTANT (the round-constant-addition case), not a random
// variable -- no Gy mask exists, only Gx and Gz, and the recursion sums over x_i alone using
// the actual (fixed) bit of the constant at each position. C = S / 2^N in that case.
#pragma once
#include <cstdint>

typedef uint32_t u32;
typedef long double ld;  // exact integer sums up to 2^64 representable (x86 80-bit extended)

template <int N>
struct LIN {
    // General two-variable addition. Returns exact correlation in [-1,1].
    static ld eval(u32 Gx, u32 Gy, u32 Gz) {
        ld A[2] = {1, 0}; // A[c] = partial signed sum with carry-into-current-bit = c
        for (int i = 0; i < N; ++i) {
            int gx = (Gx >> i) & 1, gy = (Gy >> i) & 1, gz = (Gz >> i) & 1;
            ld nA[2] = {0, 0};
            for (int c = 0; c < 2; ++c) {
                if (A[c] == 0) continue;
                for (int xi = 0; xi < 2; ++xi)
                    for (int yi = 0; yi < 2; ++yi) {
                        int zi = xi ^ yi ^ c;
                        int sign_exp = (gx & xi) ^ (gy & yi) ^ (gz & zi);
                        int cp = (xi & yi) | (xi & c) | (yi & c);
                        nA[cp] += A[c] * (sign_exp ? -1.0L : 1.0L);
                    }
            }
            A[0] = nA[0]; A[1] = nA[1];
        }
        ld S = A[0] + A[1];
        return S / (ld)((uint64_t)1 << N) / (ld)((uint64_t)1 << N);
    }

    // Addition of a KNOWN constant yc (round-constant addition). Only Gx, Gz; no Gy.
    static ld eval_const(u32 Gx, u32 Gz, u32 yc) {
        ld A[2] = {1, 0};
        for (int i = 0; i < N; ++i) {
            int gx = (Gx >> i) & 1, gz = (Gz >> i) & 1, yi = (yc >> i) & 1;
            ld nA[2] = {0, 0};
            for (int c = 0; c < 2; ++c) {
                if (A[c] == 0) continue;
                for (int xi = 0; xi < 2; ++xi) {
                    int zi = xi ^ yi ^ c;
                    int sign_exp = (gx & xi) ^ (gz & zi);
                    int cp = (xi & yi) | (xi & c) | (yi & c);
                    nA[cp] += A[c] * (sign_exp ? -1.0L : 1.0L);
                }
            }
            A[0] = nA[0]; A[1] = nA[1];
        }
        ld S = A[0] + A[1];
        return S / (ld)((uint64_t)1 << N);
    }
};
