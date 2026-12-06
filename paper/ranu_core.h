// ranu_core.h  --  RANU reference implementation (4x4 / 512-bit, ARX + wide XOR diffusion)
//
// One round = three distinct operations, not one repeated:
//   1. ARX layer         -- nonlinear: add + rotate + xor over 3 neighbors,
//                            alternating direction (dir=0/1) every round.
//   2. XOR-diffuse layer -- linear: each word XORs in rotated copies of
//                            every OTHER word in its row and column (6
//                            neighbors, vs 3 in the ARX layer alone).
//   3. Permutation        -- explicit, AES-ShiftRows-style: row r rotated
//                            left by r positions. Fully written out.
// State: 16 x u32 (512 bits), 4x4 toroidal grid. Key 256 bits, nonce 96
// bits, 32-bit counter. Feed-forward (out = state + initial-state) after
// the round loop.
#pragma once
#include <cstdint>
#include <cstring>

using u32 = uint32_t;

constexpr int RANU_ROUNDS_DEFAULT = 6;

inline u32 rotl(u32 x, int n) { n &= 31; return (x << n) | (x >> (32 - n)); }
inline int idx4(int r, int c) { return ((r & 3) << 2) | (c & 3); }

// ---- Layer 1: ARX mixing (nonlinear). dir alternates which neighbors are used. ----
inline void arx_layer4(const u32 s[16], const u32 rc_row[4], int dir, u32 t[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3;
        int nb1, nb2, nb3;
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

// ---- Layer 2: wide XOR diffusion (linear). 6 neighbors (3 row + 3 column), not 3. ----
inline void xor_diffuse_layer4(const u32 t[16], u32 u[16]) {
    for (int i = 0; i < 16; ++i) {
        int r = i >> 2, c = i & 3;
        u32 x = t[i];
        for (int c2 = 0; c2 < 4; ++c2) {
            if (c2 == c) continue;
            x ^= rotl(t[idx4(r, c2)], (c2 + 1) * 3);
        }
        for (int r2 = 0; r2 < 4; ++r2) {
            if (r2 == r) continue;
            x ^= rotl(t[idx4(r2, c)], (r2 + 1) * 5);
        }
        u[i] = x;
    }
}

// ---- Layer 3: explicit permutation (AES ShiftRows analog). Nothing omitted. ----
inline void permute_layer4(const u32 u[16], u32 s[16]) {
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            s[idx4(r, c)] = u[idx4(r, (c + r) & 3)];
}

// One full round = ARX + wide XOR diffusion + permutation.
// s -> t -> u -> s at each stage: no aliasing, no in-place bugs.
inline void ranu_round(u32 s[16], const u32 rc_row[4], int dir) {
    u32 t[16], u[16];
    arx_layer4(s, rc_row, dir, t);
    xor_diffuse_layer4(t, u);
    permute_layer4(u, s);
}

// 4 distinct per-row round constants, derived from the round index. No repeats.
inline void derive_round_constants(u32 rc_row[4], u32 round_index) {
    static const u32 mul[4] = {0x9E3779B9u, 0x85EBCA77u, 0xC2B2AE3Du, 0x27D4EB2Fu};
    for (int r = 0; r < 4; ++r)
        rc_row[r] = rotl(round_index * mul[r] + mul[r], (r * 7) & 31);
}

// 4 distinct IV words (not one repeated), then 256-bit key, 32-bit counter, 96-bit nonce.
inline void ranu_init(u32 s[16], const u32 key[8], const u32 nonce[3], u32 ctr) {
    static const u32 iv[4] = {0x52414E55u, 0x2D444956u, 0x45524745u, 0x4E434521u};
    s[0] = iv[0]; s[1] = iv[1]; s[2] = iv[2]; s[3] = iv[3];
    memcpy(s + 4, key, 32);
    s[12] = ctr;
    memcpy(s + 13, nonce, 12);
}

// N-round permutation. One loop, one meaning of "round" -- nothing to miscount.
inline void ranu_permute(u32 s[16], int rounds = RANU_ROUNDS_DEFAULT) {
    for (int i = 0; i < rounds; ++i) {
        u32 rc_row[4];
        derive_round_constants(rc_row, (u32)i);
        ranu_round(s, rc_row, i & 1); // alternate direction every round
    }
}

// Full keystream block with feed-forward. rounds defaults to RANU_ROUNDS_DEFAULT (6).
inline void ranu_block(u32 out[16], const u32 key[8], const u32 nonce[3], u32 ctr,
                        int rounds = RANU_ROUNDS_DEFAULT) {
    u32 init[16], s[16];
    ranu_init(init, key, nonce, ctr);
    memcpy(s, init, 64);
    ranu_permute(s, rounds);
    for (int i = 0; i < 16; ++i) out[i] = s[i] + init[i];
}
