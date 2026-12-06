#include "ranu_core.h"
#include "ranu_core_avx2.h"
#include <cstdio>
#include <chrono>
#include <random>

int main() {
    std::mt19937 rng(7);
    std::uniform_int_distribution<u32> wd;
    u32 key[8], nonce[3];
    for (int i = 0; i < 8; ++i) key[i] = wd(rng);
    for (int i = 0; i < 3; ++i) nonce[i] = wd(rng);

    printf("rounds  scalar MB/s   AVX2 MB/s   speedup\n");
    for (int rounds : {2, 4, 6, 8, 10, 12}) {
        // --- scalar ---
        const int N_SCALAR = 1000000;
        volatile u32 sink1 = 0;
        auto t0 = std::chrono::high_resolution_clock::now();
        for (int i = 0; i < N_SCALAR; ++i) {
            u32 out[16];
            ranu_block(out, key, nonce, (u32)i, rounds);
            sink1 ^= out[0];
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double scalar_secs = std::chrono::duration<double>(t1 - t0).count();
        double scalar_mbps = (N_SCALAR * 64.0) / scalar_secs / 1e6;

        // --- AVX2, 8 blocks per call ---
        const int N_AVX2_CALLS = 1000000 / 8;
        volatile u32 sink2 = 0;
        auto t2 = std::chrono::high_resolution_clock::now();
        for (int i = 0; i < N_AVX2_CALLS; ++i) {
            u32 out[8][16];
            ranu_block_avx2_x8(out, key, nonce, (u32)(i * 8), rounds);
            sink2 ^= out[0][0];
        }
        auto t3 = std::chrono::high_resolution_clock::now();
        double avx2_secs = std::chrono::duration<double>(t3 - t2).count();
        double avx2_mbps = (N_AVX2_CALLS * 8 * 64.0) / avx2_secs / 1e6;

        printf("%3d     %8.2f     %8.2f    %.2fx\n", rounds, scalar_mbps, avx2_mbps, avx2_mbps / scalar_mbps);
    }
    return 0;
}
