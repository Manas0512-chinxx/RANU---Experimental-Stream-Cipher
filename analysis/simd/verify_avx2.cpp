#include "ranu_core.h"
#include "ranu_core_avx2.h"
#include <cstdio>
#include <cstring>
#include <random>

int main() {
    std::mt19937 rng(31415);
    std::uniform_int_distribution<u32> wd;

    const int TRIALS = 20000;
    int mismatches = 0;
    int first_mismatch_trial = -1;

    for (int t = 0; t < TRIALS; ++t) {
        u32 key[8], nonce[3];
        for (int i = 0; i < 8; ++i) key[i] = wd(rng);
        for (int i = 0; i < 3; ++i) nonce[i] = wd(rng);
        u32 base_ctr = wd(rng);
        int rounds = 1 + (wd(rng) % 12); // exercise a range of round counts, including odd ones

        u32 avx_out[8][16];
        ranu_block_avx2_x8(avx_out, key, nonce, base_ctr, rounds);

        for (int lane = 0; lane < 8; ++lane) {
            u32 scalar_out[16];
            // AVX2 counter wraps mod 2^32 same as scalar u32 addition would
            u32 ctr = base_ctr + (u32)lane;
            ranu_block(scalar_out, key, nonce, ctr, rounds);

            if (memcmp(avx_out[lane], scalar_out, sizeof(scalar_out)) != 0) {
                mismatches++;
                if (first_mismatch_trial == -1) {
                    first_mismatch_trial = t;
                    printf("MISMATCH at trial %d, lane %d, rounds=%d, base_ctr=%u\n", t, lane, rounds, base_ctr);
                    printf("  scalar: "); for (int w = 0; w < 16; ++w) printf("%08x ", scalar_out[w]); printf("\n");
                    printf("  avx2:   "); for (int w = 0; w < 16; ++w) printf("%08x ", avx_out[lane][w]); printf("\n");
                }
            }
        }
    }

    printf("\n=== Correctness check: %d trials x 8 lanes = %d total block comparisons ===\n", TRIALS, TRIALS * 8);
    printf("mismatches: %d\n", mismatches);
    printf("result: %s\n", mismatches == 0 ? "PASS -- bit-identical to scalar reference" : "FAIL");
    return mismatches == 0 ? 0 : 1;
}
