#include "dp.h"
#include <cstdio>
#include <cstring>
#include <vector>
#include <cmath>

int main() {
    const int N = 8;
    const u32 M = 0xFF;
    long bad = 0, checked = 0, nonzero_gammas = 0;

    // ---- General addition: every (alpha, beta), every gamma ----
    for (u32 a = 0; a <= M; ++a) {
        for (u32 b = 0; b <= M; ++b) {
            static uint32_t H[256];
            memset(H, 0, sizeof(H));
            for (u32 x = 0; x <= M; ++x)
                for (u32 y = 0; y <= M; ++y) {
                    u32 z = (x + y) & M, zp = ((x ^ a) + (y ^ b)) & M;
                    H[z ^ zp]++;
                }
            auto res = DPT<N>::topK(a, b, false, 0, 256);
            int expect = 0;
            for (int g = 0; g < 256; ++g) if (H[g]) ++expect;
            nonzero_gammas += expect;
            bool ok = ((int)res.size() == expect);
            ld prev = 2;
            for (auto& pr : res) {
                ld want = (ld)H[pr.first] / 65536.0L;
                if (pr.second != want) ok = false;      // exact equality (dyadic rationals)
                if (pr.second > prev) ok = false;       // must be non-increasing
                prev = pr.second;
            }
            // also spot-check eval() against histogram
            for (int g = 0; g < 256; g += 37)
                if (DPT<N>::eval(a, b, g, false, 0) != (ld)H[g] / 65536.0L) ok = false;
            ++checked;
            if (!ok) { if (bad < 5) printf("MISMATCH general alpha=%02x beta=%02x\n", a, b); ++bad; }
        }
    }
    printf("general addition:  %ld (alpha,beta) pairs checked exhaustively, %ld nonzero-probability gammas verified, mismatches=%ld\n",
           checked, nonzero_gammas, bad);

    // ---- Add-a-constant: every (alpha, y), every gamma ----
    long bad2 = 0, checked2 = 0, nz2 = 0;
    for (u32 a = 0; a <= M; ++a) {
        for (u32 y = 0; y <= M; ++y) {
            static uint32_t H[256];
            memset(H, 0, sizeof(H));
            for (u32 x = 0; x <= M; ++x) {
                u32 z = (x + y) & M, zp = ((x ^ a) + y) & M;
                H[z ^ zp]++;
            }
            auto res = DPT<N>::topK(a, 0, true, y, 256);
            int expect = 0;
            for (int g = 0; g < 256; ++g) if (H[g]) ++expect;
            nz2 += expect;
            bool ok = ((int)res.size() == expect);
            ld prev = 2;
            for (auto& pr : res) {
                ld want = (ld)H[pr.first] / 256.0L;
                if (pr.second != want) ok = false;
                if (pr.second > prev) ok = false;
                prev = pr.second;
            }
            ++checked2;
            if (!ok) { if (bad2 < 5) printf("MISMATCH const alpha=%02x y=%02x\n", a, y); ++bad2; }
        }
    }
    printf("add-a-constant:    %ld (alpha,constant) pairs checked exhaustively, %ld nonzero-probability gammas verified, mismatches=%ld\n",
           checked2, nz2, bad2);

    // ---- Known-answer sanity: MSB-only difference passes through addition with probability 1 ----
    ld p = DPT<32>::eval(0x80000000u, 0, 0x80000000u, false, 0);
    printf("N=32 sanity: DP(MSB,0->MSB) = %Lg (expected 1)\n", p);
    p = DPT<32>::eval(0, 0, 0, false, 0);
    printf("N=32 sanity: DP(0,0->0)     = %Lg (expected 1)\n", p);

    printf("\nRESULT: %s\n", (bad == 0 && bad2 == 0) ? "PASS -- enumerator matches brute force exactly" : "FAIL");
    return (bad || bad2) ? 1 : 0;
}
