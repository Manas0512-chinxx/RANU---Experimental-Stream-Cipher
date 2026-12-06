// dp_closed.h -- exact top-K output differences for x+y mod 2^N (both operands variable), using
// the closed form  DP(a,b->g) = 2^-w,  w = #{ i in [0,N-2] : NOT(a_i == b_i == g_i) },
// valid iff  for every bit i:  (a_{i-1}==b_{i-1}==g_{i-1})  =>  (a_i ^ b_i ^ g_i ^ b_{i-1}) == 0
// (bit -1 is 0).  Because both the validity rule and the cost involve only bit i and bit i-1,
// the K best gammas come out of an exact layered dynamic program with state = g_{i-1}.
// This file is only trusted because dp_verify2.cpp checks it exhaustively against the automaton.
#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
#include <utility>
#include <cmath>
typedef uint32_t u32;

template <int N>
struct DPC {
    struct P { int cost; u32 g; };
    // Returns (gamma, cost w) with probability 2^-w, sorted by increasing w (== decreasing probability).
    static std::vector<std::pair<u32, int>> topK(u32 alpha, u32 beta, int K) {
        std::vector<P> cur[2], nxt[2];
        cur[0].push_back({0, 0});
        for (int i = 0; i < N; ++i) {
            int a = (alpha >> i) & 1, b = (beta >> i) & 1;
            int ap = i ? (alpha >> (i - 1)) & 1 : 0, bp = i ? (beta >> (i - 1)) & 1 : 0;
            nxt[0].clear(); nxt[1].clear();
            for (int sp = 0; sp < 2; ++sp)
                for (const P& p : cur[sp])
                    for (int g = 0; g < 2; ++g) {
                        if (ap == bp && bp == sp && ((a ^ b ^ g ^ bp) != 0)) continue;
                        int c = (i <= N - 2 && !(a == b && b == g)) ? 1 : 0;
                        nxt[g].push_back({p.cost + c, p.g | ((u32)g << i)});
                    }
            for (int s = 0; s < 2; ++s) {
                if ((int)nxt[s].size() > K) {
                    std::nth_element(nxt[s].begin(), nxt[s].begin() + K, nxt[s].end(), [](const P& x, const P& y) { return x.cost < y.cost; });
                    nxt[s].resize(K);
                }
                cur[s].swap(nxt[s]);
            }
        }
        std::vector<P> all;
        for (int s = 0; s < 2; ++s) all.insert(all.end(), cur[s].begin(), cur[s].end());
        std::sort(all.begin(), all.end(), [](const P& x, const P& y) { return x.cost != y.cost ? x.cost < y.cost : x.g < y.g; });
        if ((int)all.size() > K) all.resize(K);
        std::vector<std::pair<u32, int>> out;
        for (auto& p : all) out.push_back({p.g, p.cost});
        return out;
    }
};
