// full_round_search.cpp -- C++ port of full_round_search.py for real speed. Same logic,
// reuses the verified lin.h directly. See full_round_search.py's docstring for the method;
// this file adds no new theory, just performance.
#include "lin.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include <array>
#include <chrono>
#include <cmath>

typedef std::array<u32, 16> St;

inline u32 rotl(u32 x, int n) { n &= 31; return (x << n) | (x >> (32 - n)); }
inline u32 rotr(u32 x, int n) { return rotl(x, -n); }
inline int idx4(int r, int c) { return ((r & 3) << 2) | (c & 3); }

std::vector<u32> make_pool() {
    std::vector<u32> pool = {0, 1};
    for (int b = 0; b < 32; ++b) pool.push_back(1u << b);
    for (int b = 0; b < 31; ++b) pool.push_back((1u << b) | (1u << (b + 1)));
    return pool;
}

struct Pair { ld corr; u32 gx, gy; };

Pair best_pair(u32 Gz, const std::vector<u32>& pool) {
    Pair best{0, 0, 0};
    for (u32 gx : pool)
        for (u32 gy : pool) {
            ld c = LIN<32>::eval(gx, gy, Gz);
            if (fabsl(c) > fabsl(best.corr)) best = {c, gx, gy};
        }
    return best;
}

struct Single { ld corr; u32 g; };
Single best_const(u32 Gz, const std::vector<u32>& pool, u32 yc) {
    Single best{0, 0};
    for (u32 gx : pool) {
        ld c = LIN<32>::eval_const(gx, Gz, yc);
        if (fabsl(c) > fabsl(best.corr)) best = {c, gx};
    }
    return best;
}

void derive_rc(u32 rc_row[4], u32 round_index) {
    static const u32 mul[4] = {0x9E3779B9u, 0x85EBCA77u, 0xC2B2AE3Du, 0x27D4EB2Fu};
    for (int r = 0; r < 4; ++r)
        rc_row[r] = rotl(round_index * mul[r] + mul[r], (r * 7) & 31);
}

// diffuse+permute forward (for validation only)
void diffuse_forward(const u32 t[16], u32 u[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3;
        u32 x = t[i];
        for (int c2 = 0; c2 < 4; ++c2) { if (c2 == c) continue; x ^= rotl(t[idx4(r, c2)], (c2 + 1) * 3); }
        for (int r2 = 0; r2 < 4; ++r2) { if (r2 == r) continue; x ^= rotl(t[idx4(r2, c)], (r2 + 1) * 5); }
        u[i] = x;
    }
}
void permute_forward(const u32 u[16], u32 s[16]) {
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) s[idx4(r, c)] = u[idx4(r, (c + r) & 3)];
}
void arx_layer(const u32 s[16], const u32 rc_row[4], int dir, u32 t[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3, nb1, nb2, nb3;
        if (dir == 0) { nb1 = idx4(r, c + 1); nb2 = idx4(r + 1, c); nb3 = idx4(r + 1, c + 1); }
        else          { nb1 = idx4(r, c - 1); nb2 = idx4(r - 1, c); nb3 = idx4(r - 1, c - 1); }
        u32 rc = rc_row[r];
        u32 a = s[nb1] + s[nb2] + rc;
        u32 b = rotl(a, 16) + s[nb3];
        u32 cc = rotl(b ^ s[i], 12);
        u32 d = rotl(cc + s[nb1], 8);
        t[i] = rotl(d + s[nb2], 7);
    }
}

// exact backward through diffuse+permute (no search -- pure linear layer)
void round_output_mask_to_arx_output_mask(const u32 Gamma_out[16], u32 Gamma_t[16]) {
    u32 Gamma_u[16] = {0};
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) Gamma_u[idx4(r, (c + r) & 3)] = Gamma_out[idx4(r, c)];
    for (int i = 0; i < 16; ++i) Gamma_t[i] = 0;
    for (int i = 0; i < 16; ++i) {
        if (!Gamma_u[i]) continue;
        int r = i >> 2, c = i & 3;
        Gamma_t[i] ^= Gamma_u[i];
        for (int c2 = 0; c2 < 4; ++c2) { if (c2 == c) continue; Gamma_t[idx4(r, c2)] ^= rotr(Gamma_u[i], (c2 + 1) * 3); }
        for (int r2 = 0; r2 < 4; ++r2) { if (r2 == r) continue; Gamma_t[idx4(r2, c)] ^= rotr(Gamma_u[i], (r2 + 1) * 5); }
    }
}

struct WordResult { ld corr; u32 ext[16]; bool touched[16]; };

WordResult word_backward_search(int i, int dir, u32 Gt, const u32 rc_row[4], const std::vector<u32>& pool) {
    int r = i >> 2, c = i & 3, nb1, nb2, nb3;
    if (dir == 0) { nb1 = idx4(r, c + 1); nb2 = idx4(r + 1, c); nb3 = idx4(r + 1, c + 1); }
    else          { nb1 = idx4(r, c - 1); nb2 = idx4(r - 1, c); nb3 = idx4(r - 1, c - 1); }
    u32 rc = rc_row[r];

    Pair p1 = best_pair(rotr(Gt, 7), pool);          // (Gd, Gnb2_use2) for d+nb2 = rotr(Gt,7)
    Pair p2 = best_pair(rotr(p1.gx, 8), pool);        // (Gcc, Gnb1_use2) for cc+nb1 = rotr(Gd,8)
    u32 Gpre12 = rotr(p2.gx, 12);                     // free XOR step
    u32 Gb = Gpre12, Gsi = Gpre12;
    Pair p4 = best_pair(Gb, pool);                    // (GrotA, Gnb3) for rotl(a,16)+nb3 = Gb
    u32 Ga = rotr(p4.gx, 16);
    Single p6 = best_const(Ga, pool, rc);             // Ga1 for a1+rc = Ga
    Pair p7 = best_pair(p6.g, pool);                  // (Gnb1_use1, Gnb2_use1) for nb1+nb2 = Ga1

    WordResult w; w.corr = p1.corr * p2.corr * p4.corr * p6.corr * p7.corr;
    for (int k = 0; k < 16; ++k) { w.ext[k] = 0; w.touched[k] = false; }
    w.ext[nb1] ^= p7.gx ^ p2.gy; w.touched[nb1] = true;
    w.ext[nb2] ^= p7.gy ^ p1.gy; w.touched[nb2] = true;
    w.ext[nb3] ^= p4.gy;         w.touched[nb3] = true;
    w.ext[i]   ^= Gsi;           w.touched[i]   = true;
    return w;
}

ld full_round_backward(const u32 Gamma_out[16], int round_index, u32 Gamma_in[16], ld per_word_corr[16]) {
    u32 rc_row[4]; derive_rc(rc_row, (u32)round_index);
    int dir = round_index & 1;
    u32 Gamma_t[16];
    round_output_mask_to_arx_output_mask(Gamma_out, Gamma_t);
    std::vector<u32> pool = make_pool();

    for (int i = 0; i < 16; ++i) Gamma_in[i] = 0;
    ld total = 1.0L;
    for (int i = 0; i < 16; ++i) {
        if (Gamma_t[i] == 0) { per_word_corr[i] = 1.0L; continue; }
        WordResult w = word_backward_search(i, dir, Gamma_t[i], rc_row, pool);
        per_word_corr[i] = w.corr;
        total *= w.corr;
        for (int k = 0; k < 16; ++k) if (w.touched[k]) Gamma_in[k] ^= w.ext[k];
    }
    return total;
}

static int popcount32(u32 x) { return __builtin_popcount(x); }

ld empirical_round_correlation(const u32 Gamma_in[16], const u32 Gamma_out[16], int round_index, long long trials, uint64_t seed) {
    std::mt19937_64 rng(seed);
    u32 rc_row[4]; derive_rc(rc_row, (u32)round_index);
    int dir = round_index & 1;
    long long hits = 0;
    for (long long t = 0; t < trials; ++t) {
        u32 s[16], tt[16], u[16], sout[16];
        for (int i = 0; i < 16; i += 2) { uint64_t r = rng(); s[i] = (u32)r; s[i+1] = (u32)(r>>32); }
        arx_layer(s, rc_row, dir, tt);
        diffuse_forward(tt, u);
        permute_forward(u, sout);
        int lhs = 0;
        for (int i = 0; i < 16; ++i) { lhs ^= popcount32(Gamma_in[i] & s[i]) & 1; lhs ^= popcount32(Gamma_out[i] & sout[i]) & 1; }
        if (lhs == 0) ++hits;
    }
    return 2.0L * ((ld)hits / (ld)trials) - 1.0L;
}

int main(int argc, char** argv) {
    int word = argc > 1 ? atoi(argv[1]) : 12;
    int bit = argc > 2 ? atoi(argv[2]) : 31;
    long long trials = argc > 3 ? atoll(argv[3]) : 50000000LL;

    u32 Gamma_out[16] = {0}; Gamma_out[word] = 1u << bit;
    u32 Gamma_in[16]; ld per_word[16];

    auto t0 = std::chrono::high_resolution_clock::now();
    ld predicted = full_round_backward(Gamma_out, 0, Gamma_in, per_word);
    auto t1 = std::chrono::high_resolution_clock::now();
    double search_secs = std::chrono::duration<double>(t1 - t0).count();

    int active_in = 0; for (int i = 0; i < 16; ++i) if (Gamma_in[i]) active_in++;
    printf("target: word %d bit %d\n", word, bit);
    printf("predicted correlation (16-word naive product) = %.6Le   [search took %.2fs]\n", predicted, search_secs);
    printf("derived round-input mask active in %d/16 words\n", active_in);
    printf("per-word correlations:");
    for (int i = 0; i < 16; ++i) printf(" %d:%.3Lg", i, per_word[i]);
    printf("\n");

    auto t2 = std::chrono::high_resolution_clock::now();
    ld empirical = empirical_round_correlation(Gamma_in, Gamma_out, 0, trials, 12345);
    auto t3 = std::chrono::high_resolution_clock::now();
    double val_secs = std::chrono::duration<double>(t3 - t2).count();
    double noise_floor = 3.0 / sqrt((double)trials);
    printf("empirical correlation (%lld samples, %.1fs) = %.6Le   (noise floor ~ %.2e)\n", trials, val_secs, empirical, noise_floor);
    if (fabsl(empirical) > noise_floor) {
        printf("empirical correlation is ABOVE the noise floor (|C| > %.2e): a real nonzero correlation was detected.\n", noise_floor);
        if (fabsl(predicted) > 1e-300L) printf("empirical / predicted ratio = %.3Lg\n", empirical / predicted);
    } else {
        printf("empirical correlation is BELOW the noise floor: no correlation detected at this sample size.\n"
               "(An empirical/predicted ratio would be meaningless here and is deliberately not printed.)\n");
    }
    return 0;
}
