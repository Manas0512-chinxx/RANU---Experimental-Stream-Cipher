// dp.h -- exact differential-probability machinery for modular addition mod 2^N.
//
// Model: z = x + y, z' = (x^alpha) + (y^beta), gamma = z ^ z'.  DP(alpha,beta->gamma) is
// the probability over uniform (x,y).  Variant "constY": y is a FIXED known constant
// (the same in both computations, beta = 0) and only x is uniform -- this is the exact
// model for adding a round constant.
//
// Computation: the carry-pair automaton (state = (carry, carry') as 4 masses), processed
// LSB -> MSB.  topK() enumerates output differences gamma in DECREASING order of exact
// probability by best-first search over gamma prefixes: the mass of a prefix is an upper
// bound on the probability of every completion, so the first completed leaf popped is the
// best remaining gamma.  No heuristic candidate generation: the only approximation in the
// whole trail search is the beam width K (how many gammas are kept).
#pragma once
#include <cstdint>
#include <queue>
#include <vector>
#include <utility>

typedef uint32_t u32;
typedef long double ld;   // 64-bit mantissa: all masses here are dyadic with <= 64 significant bits -> exact

template <int N>
struct DPT {
    static_assert(N >= 1 && N <= 32, "N in [1,32]");
    struct Node { ld mass; ld st[4]; u32 g; int i; };
    struct Cmp { bool operator()(const Node& a, const Node& b) const { return a.mass < b.mass; } };

    static inline void step(const ld* in, int a, int b, int g, bool constY, int yb, ld* out) {
        out[0] = out[1] = out[2] = out[3] = 0;
        for (int s = 0; s < 4; ++s) {
            ld p = in[s];
            if (p == 0) continue;
            int c = s >> 1, cp = s & 1;
            if (!constY) {
                for (int xi = 0; xi < 2; ++xi)
                    for (int yi = 0; yi < 2; ++yi) {
                        int xpi = xi ^ a, ypi = yi ^ b;
                        int zi = xi ^ yi ^ c, zpi = xpi ^ ypi ^ cp;
                        if ((zi ^ zpi) != g) continue;
                        int nc = (xi & yi) | (xi & c) | (yi & c);
                        int ncp = (xpi & ypi) | (xpi & cp) | (ypi & cp);
                        out[nc * 2 + ncp] += p * 0.25L;
                    }
            } else {
                int yi = yb;  // fixed constant bit; same in both computations (beta = 0)
                for (int xi = 0; xi < 2; ++xi) {
                    int xpi = xi ^ a;
                    int zi = xi ^ yi ^ c, zpi = xpi ^ yi ^ cp;
                    if ((zi ^ zpi) != g) continue;
                    int nc = (xi & yi) | (xi & c) | (yi & c);
                    int ncp = (xpi & yi) | (xpi & cp) | (yi & cp);
                    out[nc * 2 + ncp] += p * 0.5L;
                }
            }
        }
    }

    // Exact DP for one specific gamma.
    static ld eval(u32 alpha, u32 beta, u32 gamma, bool constY, u32 yc) {
        ld st[4] = {1, 0, 0, 0}, nx[4];
        for (int i = 0; i < N; ++i) {
            step(st, (alpha >> i) & 1, (beta >> i) & 1, (gamma >> i) & 1, constY, (yc >> i) & 1, nx);
            for (int k = 0; k < 4; ++k) st[k] = nx[k];
        }
        return st[0] + st[1] + st[2] + st[3];
    }

    // Best-K output differences in decreasing exact probability. If maxExpand nodes are
    // expanded before K leaves are found, *capHit is set and the (shorter) list is returned.
    static std::vector<std::pair<u32, ld>> topK(u32 alpha, u32 beta, bool constY, u32 yc, int K,
                                               long maxExpand = 4000000, bool* capHit = nullptr) {
        std::priority_queue<Node, std::vector<Node>, Cmp> pq;
        Node root; root.mass = 1; root.st[0] = 1; root.st[1] = root.st[2] = root.st[3] = 0; root.g = 0; root.i = 0;
        pq.push(root);
        std::vector<std::pair<u32, ld>> res;
        long expanded = 0;
        while (!pq.empty() && (int)res.size() < K) {
            Node nd = pq.top(); pq.pop();
            if (nd.i == N) { res.push_back({nd.g, nd.mass}); continue; }
            if (++expanded > maxExpand) { if (capHit) *capHit = true; break; }
            int a = (alpha >> nd.i) & 1, b = (beta >> nd.i) & 1, yb = (yc >> nd.i) & 1;
            for (int g = 0; g < 2; ++g) {
                Node ch;
                step(nd.st, a, b, g, constY, yb, ch.st);
                ch.mass = ch.st[0] + ch.st[1] + ch.st[2] + ch.st[3];
                if (ch.mass <= 0) continue;
                ch.g = nd.g | ((u32)g << nd.i);
                ch.i = nd.i + 1;
                pq.push(ch);
            }
        }
        return res;
    }
};
