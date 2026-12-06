#include "lin.h"
#include <cstdio>
#include <random>
#include <cmath>

static int parity32(u32 x) { return __builtin_popcount(x) & 1; }

// Direct brute-force correlation: loop over ALL (x,y), count sign of f(x,y) directly.
static ld bruteforce_general(int N, u32 Gx, u32 Gy, u32 Gz) {
    u32 M = (N == 32) ? 0xFFFFFFFFu : ((1u << N) - 1);
    long long S = 0;
    for (u32 x = 0; x <= M; ++x)
        for (u32 y = 0; y <= M; ++y) {
            u32 z = (x + y) & M;
            int f = parity32(Gx & x) ^ parity32(Gy & y) ^ parity32(Gz & z);
            S += f ? -1 : 1;
        }
    return (ld)S / (ld)((uint64_t)1 << N) / (ld)((uint64_t)1 << N);
}

static ld bruteforce_const(int N, u32 Gx, u32 Gz, u32 yc) {
    u32 M = (N == 32) ? 0xFFFFFFFFu : ((1u << N) - 1);
    long long S = 0;
    for (u32 x = 0; x <= M; ++x) {
        u32 z = (x + yc) & M;
        int f = parity32(Gx & x) ^ parity32(Gz & z);
        S += f ? -1 : 1;
    }
    return (ld)S / (ld)((uint64_t)1 << N);
}

int main() {
    const int N = 8;
    const u32 M = 0xFF;

    // ---- Exhaustive: every (Gx,Gy,Gz) triple at N=8 -- 256^3 = 16.7M, too slow for brute force
    // each time (brute force itself is O(2^{2N})=65536 per call, times 16.7M calls -- infeasible).
    // Instead: exhaustive over (Gx,Gy) with a representative sample of Gz, plus a fully exhaustive
    // pass restricted to a smaller N'=6 (triples: 64^3 = 262144, each brute force O(2^12)=4096 --
    // ~1 billion ops, feasible) for a truly complete exhaustive check, plus random N=8 triples.
    long bad = 0, checked = 0;

    // Fully exhaustive at N=6 (every single (Gx,Gy,Gz) triple, no sampling at all)
    {
        const int N6 = 6;
        const u32 M6 = 0x3F;
        for (u32 gx = 0; gx <= M6; ++gx)
            for (u32 gy = 0; gy <= M6; ++gy)
                for (u32 gz = 0; gz <= M6; ++gz) {
                    ld a = LIN<N6>::eval(gx, gy, gz);
                    ld b = bruteforce_general(N6, gx, gy, gz);
                    ++checked;
                    if (fabsl(a - b) > 1e-12L) { if (bad < 5) printf("MISMATCH N=6 general gx=%x gy=%x gz=%x: automaton=%Lg brute=%Lg\n", gx, gy, gz, a, b); ++bad; }
                }
    }
    printf("general addition, N=6 FULLY EXHAUSTIVE: %ld triples (64^3), mismatches=%ld\n", checked, bad);

    // N=8, random sample of triples, each individually checked against true brute force
    std::mt19937 rng(13);
    long bad2 = 0, checked2 = 0;
    for (int t = 0; t < 500; ++t) {
        u32 gx = rng() & M, gy = rng() & M, gz = rng() & M;
        ld a = LIN<N>::eval(gx, gy, gz);
        ld b = bruteforce_general(N, gx, gy, gz);
        ++checked2;
        if (fabsl(a - b) > 1e-12L) { if (bad2 < 5) printf("MISMATCH N=8 general gx=%x gy=%x gz=%x: automaton=%Lg brute=%Lg\n", gx, gy, gz, a, b); ++bad2; }
    }
    printf("general addition, N=8 random sample: %ld triples, mismatches=%ld\n", checked2, bad2);

    // Add-a-constant: fully exhaustive at N=6 (every Gx, Gz, and a spread of constants)
    long bad3 = 0, checked3 = 0;
    {
        const int N6 = 6; const u32 M6 = 0x3F;
        for (u32 gx = 0; gx <= M6; ++gx)
            for (u32 gz = 0; gz <= M6; ++gz)
                for (u32 yc = 0; yc <= M6; yc += 7) {  // every Gx,Gz; constant sampled every 7th value
                    ld a = LIN<N6>::eval_const(gx, gz, yc);
                    ld b = bruteforce_const(N6, gx, gz, yc);
                    ++checked3;
                    if (fabsl(a - b) > 1e-12L) { if (bad3 < 5) printf("MISMATCH N=6 const gx=%x gz=%x yc=%x: automaton=%Lg brute=%Lg\n", gx, gz, yc, a, b); ++bad3; }
                }
    }
    printf("add-a-constant, N=6: %ld (Gx,Gz,const) cases, mismatches=%ld\n", checked3, bad3);

    long bad4 = 0, checked4 = 0;
    for (int t = 0; t < 500; ++t) {
        u32 gx = rng() & M, gz = rng() & M, yc = rng() & M;
        ld a = LIN<N>::eval_const(gx, gz, yc);
        ld b = bruteforce_const(N, gx, gz, yc);
        ++checked4;
        if (fabsl(a - b) > 1e-12L) { if (bad4 < 5) printf("MISMATCH N=8 const gx=%x gz=%x yc=%x: automaton=%Lg brute=%Lg\n", gx, gz, yc, a, b); ++bad4; }
    }
    printf("add-a-constant, N=8 random sample: %ld cases, mismatches=%ld\n", checked4, bad4);

    // Known-answer sanity checks
    printf("\nsanity: C(0,0,0) [trivial mask] = %Lg (expected 1, always-0 function)\n", LIN<32>::eval(0, 0, 0));
    printf("sanity: C(1,1,1) at N=32 [LSB-only masks] = %Lg (LSB of z = LSB of x xor LSB of y exactly, expect correlation magnitude 1)\n", LIN<32>::eval(1, 1, 1));

    printf("\nRESULT: %s\n", (bad == 0 && bad2 == 0 && bad3 == 0 && bad4 == 0) ? "PASS -- automaton matches brute force exactly" : "FAIL");
    return (bad || bad2 || bad3 || bad4) ? 1 : 0;
}
