#include "ranu_core.h"
#include "ranu_core_avx2.h"
#include <cstdio>
#include <cstring>

int check(const char* label, const u32 key[8], const u32 nonce[3], u32 base_ctr, int rounds) {
    u32 avx_out[8][16];
    ranu_block_avx2_x8(avx_out, key, nonce, base_ctr, rounds);
    int fails = 0;
    for (int lane = 0; lane < 8; ++lane) {
        u32 scalar_out[16];
        u32 ctr = base_ctr + (u32)lane;  // same wraparound semantics as AVX2 add
        ranu_block(scalar_out, key, nonce, ctr, rounds);
        if (memcmp(avx_out[lane], scalar_out, 64) != 0) {
            printf("  FAIL lane %d (ctr=%u)\n", lane, ctr);
            fails++;
        }
    }
    printf("%-40s rounds=%2d base_ctr=0x%08x  %s\n", label, rounds, base_ctr, fails==0?"PASS":"FAIL");
    return fails;
}

int main() {
    u32 key[8] = {1,2,3,4,5,6,7,8};
    u32 nonce[3] = {9,10,11};
    int total_fails = 0;
    total_fails += check("rounds=0 (no permutation at all)", key, nonce, 0, 0);
    total_fails += check("rounds=1", key, nonce, 0, 1);
    total_fails += check("counter wraparound (0xFFFFFFFA + lanes 0..7)", key, nonce, 0xFFFFFFFAu, 6);
    total_fails += check("base_ctr = 0", key, nonce, 0, 6);
    total_fails += check("base_ctr = UINT32_MAX", key, nonce, 0xFFFFFFFFu, 6);
    u32 zero_key[8] = {0}; u32 zero_nonce[3] = {0};
    total_fails += check("all-zero key/nonce", zero_key, zero_nonce, 0, 6);
    u32 allones_key[8]; for(int i=0;i<8;i++) allones_key[i]=0xFFFFFFFFu;
    u32 allones_nonce[3]; for(int i=0;i<3;i++) allones_nonce[i]=0xFFFFFFFFu;
    total_fails += check("all-ones key/nonce", allones_key, allones_nonce, 0xFFFFFFFFu, 12);
    printf("\ntotal failures: %d\n", total_fails);
    return total_fails ? 1 : 0;
}
