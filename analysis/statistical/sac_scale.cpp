// sac_scale.cpp -- SAC at a much larger sample size than the paper's original 20k figure.
#include "ranu_core.h"
#include <cstdio>
#include <random>
#include <vector>
int popcount32(u32 x){ return __builtin_popcount(x); }
int main(){
    std::mt19937_64 rng(202602);
    std::uniform_int_distribution<u32> wd;
    const int MAX_ROUNDS = 6;
    const long TRIALS = 2000000;  // disclosed exactly -- not 10M, still 100x the paper's original 20k
    std::vector<double> mean_bits(MAX_ROUNDS+1,0.0);
    std::vector<double> mean_active(MAX_ROUNDS+1,0.0);
    for(long t=0;t<TRIALS;++t){
        u32 s1[16], s2[16];
        for(int i=0;i<16;++i) s1[i]=wd(rng);
        for(int i=0;i<16;++i) s2[i]=s1[i];
        int bp = wd(rng) % 512;
        s2[bp/32] ^= (1u<<(bp%32));
        int hd=0, aw=0;
        for(int i=0;i<16;++i){ u32 d=s1[i]^s2[i]; hd+=popcount32(d); if(d) aw++; }
        mean_bits[0]+=hd; mean_active[0]+=aw;
        for(int r=0;r<MAX_ROUNDS;++r){
            u32 rc[4]; derive_round_constants(rc,(u32)r);
            ranu_round(s1,rc,r&1); ranu_round(s2,rc,r&1);
            hd=0; aw=0;
            for(int i=0;i<16;++i){ u32 d=s1[i]^s2[i]; hd+=popcount32(d); if(d) aw++; }
            mean_bits[r+1]+=hd; mean_active[r+1]+=aw;
        }
    }
    printf("=== SAC at %ld trials (single random-bit-flip differences) ===\n", TRIALS);
    printf("round  mean_bits/512  frac    mean_active/16\n");
    for(int r=0;r<=MAX_ROUNDS;++r)
        printf("%3d    %10.3f   %.5f   %.4f\n", r, mean_bits[r]/TRIALS, mean_bits[r]/TRIALS/512.0, mean_active[r]/TRIALS);
    for(int r=0;r<=MAX_ROUNDS;++r)
        if (mean_bits[r]/TRIALS/512.0 >= 0.5) { printf("\nfirst round with mean bit-flip ratio >= 50%%: round %d\n", r); break; }
    return 0;
}
