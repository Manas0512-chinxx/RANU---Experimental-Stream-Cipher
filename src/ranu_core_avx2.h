// ranu_core_avx2.h -- AVX2 SIMD implementation, 8 blocks in parallel.
//
// Strategy: "horizontal" / N-way parallel SIMD, the standard approach used by
// fast ChaCha/Salsa implementations -- NOT vectorizing a single block's
// internal cross-word operations, but running 8 INDEPENDENT blocks (same
// key/nonce, 8 consecutive counter values) side by side, one per AVX2 lane.
// Every lane executes the identical instruction sequence (same round,
// same dir, same neighbor indices) on different data, which is exactly
// the case AVX2 is built for.
//
// State representation: 16 x __m256i, one register per WORD POSITION,
// each register holding that word's value across all 8 parallel blocks.
// This is why permutation (Layer 3) needs no in-register shuffle at all --
// it only ever rearranges which of the 16 registers is "word i", never
// touches individual lanes.
//
// AVX2 has no native 32-bit vector rotate (unlike AVX512's vprold/vprord),
// so rotation is emulated via shift-left | shift-right, which is exact and
// efficient for the compile-time-constant rotation amounts used here.
#pragma once
#include <immintrin.h>
#include <cstdint>
#include <cstring>

using u32 = uint32_t;
constexpr int AVX2_LANES = 8;

inline __m256i rotl8(__m256i x, int n) {
    return _mm256_or_si256(_mm256_slli_epi32(x, n), _mm256_srli_epi32(x, 32 - n));
}

inline int idx4v(int r, int c) { return ((r & 3) << 2) | (c & 3); }

// ---- Layer 1: ARX mixing, 8 blocks at once ----
inline void arx_layer4_avx2(const __m256i s[16], const __m256i rc_row[4], int dir, __m256i t[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3;
        int nb1, nb2, nb3;
        if (dir == 0) { nb1 = idx4v(r, c + 1); nb2 = idx4v(r + 1, c); nb3 = idx4v(r + 1, c + 1); }
        else          { nb1 = idx4v(r, c - 1); nb2 = idx4v(r - 1, c); nb3 = idx4v(r - 1, c - 1); }
        __m256i rc = rc_row[r];
        __m256i a = _mm256_add_epi32(_mm256_add_epi32(s[nb1], s[nb2]), rc);
        __m256i b = _mm256_add_epi32(rotl8(a, 16), s[nb3]);
        __m256i cc = rotl8(_mm256_xor_si256(b, s[i]), 12);
        __m256i d = rotl8(_mm256_add_epi32(cc, s[nb1]), 8);
        t[i] = rotl8(_mm256_add_epi32(d, s[nb2]), 7);
    }
}

// ---- Layer 2: wide XOR diffusion, 8 blocks at once ----
inline void xor_diffuse_layer4_avx2(const __m256i t[16], __m256i u[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3;
        __m256i x = t[i];
        for (int c2 = 0; c2 < 4; ++c2) {
            if (c2 == c) continue;
            x = _mm256_xor_si256(x, rotl8(t[idx4v(r, c2)], (c2 + 1) * 3));
        }
        for (int r2 = 0; r2 < 4; ++r2) {
            if (r2 == r) continue;
            x = _mm256_xor_si256(x, rotl8(t[idx4v(r2, c)], (r2 + 1) * 5));
        }
        u[i] = x;
    }
}

// ---- Layer 3: permutation -- pure register reassignment, no shuffle needed ----
inline void permute_layer4_avx2(const __m256i u[16], __m256i s[16]) {
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            s[idx4v(r, c)] = u[idx4v(r, (c + r) & 3)];
}

inline void ranu_round_avx2(__m256i s[16], const __m256i rc_row[4], int dir) {
    __m256i t[16], u[16];
    arx_layer4_avx2(s, rc_row, dir, t);
    xor_diffuse_layer4_avx2(t, u);
    permute_layer4_avx2(u, s);
}

inline u32 rotl_scalar(u32 x, int n) { n &= 31; return (x << n) | (x >> (32 - n)); }

inline void derive_round_constants_avx2(__m256i rc_row[4], u32 round_index) {
    static const u32 mul[4] = {0x9E3779B9u, 0x85EBCA77u, 0xC2B2AE3Du, 0x27D4EB2Fu};
    for (int r = 0; r < 4; ++r) {
        u32 c = rotl_scalar(round_index * mul[r] + mul[r], (r * 7) & 31);
        rc_row[r] = _mm256_set1_epi32((int)c);
    }
}

// Initializes 8 lanes sharing the same key/nonce but consecutive counters
// (base_ctr + 0 .. base_ctr + 7) -- the standard stream-cipher usage pattern.
inline void ranu_init_avx2(__m256i s[16], const u32 key[8], const u32 nonce[3], u32 base_ctr) {
    static const u32 iv[4] = {0x52414E55u, 0x2D444956u, 0x45524745u, 0x4E434521u};
    s[0] = _mm256_set1_epi32((int)iv[0]);
    s[1] = _mm256_set1_epi32((int)iv[1]);
    s[2] = _mm256_set1_epi32((int)iv[2]);
    s[3] = _mm256_set1_epi32((int)iv[3]);
    for (int i = 0; i < 8; ++i) s[4 + i] = _mm256_set1_epi32((int)key[i]);
    __m256i base = _mm256_set1_epi32((int)base_ctr);
    __m256i lane_offsets = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    s[12] = _mm256_add_epi32(base, lane_offsets);
    for (int i = 0; i < 3; ++i) s[13 + i] = _mm256_set1_epi32((int)nonce[i]);
}

inline void ranu_permute_avx2(__m256i s[16], int rounds) {
    for (int i = 0; i < rounds; ++i) {
        __m256i rc_row[4];
        derive_round_constants_avx2(rc_row, (u32)i);
        ranu_round_avx2(s, rc_row, i & 1);
    }
}

// Produces 8 blocks' worth of output (64 u32 words total: block0[0..15], block1[0..15], ...)
inline void ranu_block_avx2_x8(u32 out[8][16], const u32 key[8], const u32 nonce[3],
                                u32 base_ctr, int rounds) {
    __m256i init[16], s[16];
    ranu_init_avx2(init, key, nonce, base_ctr);
    for (int i = 0; i < 16; ++i) s[i] = init[i];
    ranu_permute_avx2(s, rounds);

    // feed-forward, then transpose lane-major registers into per-block arrays
    alignas(32) u32 sum[16][8];
    for (int i = 0; i < 16; ++i) {
        __m256i r = _mm256_add_epi32(s[i], init[i]);
        _mm256_store_si256((__m256i*)sum[i], r);
    }
    for (int lane = 0; lane < 8; ++lane)
        for (int w = 0; w < 16; ++w)
            out[lane][w] = sum[w][lane];
}
