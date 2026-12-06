#include "dp.h"
#include "dp_closed.h"
#include <cstdio>
#include <map>
#include <random>

int main() {
    // ---- N=8: every (alpha,beta); full lists must be identical (gamma -> probability) ----
    long bad = 0, pairs = 0, total = 0;
    for (u32 a = 0; a < 256; ++a)
        for (u32 b = 0; b < 256; ++b) {
            auto ref = DPT<8>::topK(a, b, false, 0, 256);
            auto cl = DPC<8>::topK(a, b, 256);
            std::map<u32, ld> m1, m2;
            for (auto& p : ref) m1[p.first] = p.second;
            for (auto& p : cl) m2[p.first] = ldexpl(1.0L, -p.second);
            ++pairs; total += m1.size();
            if (m1 != m2) { if (bad < 3) printf("MISMATCH N=8 a=%02x b=%02x (ref %zu vs closed %zu)\n", a, b, m1.size(), m2.size()); ++bad; }
        }
    printf("N=8 : %ld (alpha,beta) pairs, %ld gamma->probability facts compared exhaustively, mismatches=%ld\n", pairs, total, bad);

    // ---- N=8, K-limited: top-K cost multiset must equal reference top-K probabilities ----
    long bad2 = 0, cases2 = 0;
    for (u32 a = 0; a < 256; ++a)
        for (u32 b = 0; b < 256; ++b)
            for (int K : {1, 3, 8}) {
                auto ref = DPT<8>::topK(a, b, false, 0, K);
                auto cl = DPC<8>::topK(a, b, K);
                ++cases2;
                if (ref.size() != cl.size()) { ++bad2; continue; }
                for (size_t i = 0; i < ref.size(); ++i)
                    if (ref[i].second != ldexpl(1.0L, -cl[i].second)) { ++bad2; break; }
            }
    printf("N=8 : %ld K-limited cases (K=1,3,8), probability sequences identical, mismatches=%ld\n", cases2, bad2);

    // ---- N=32: sparse inputs -> compare against automaton best-first (feasible); dense -> evaluate every returned gamma with the automaton ----
    std::mt19937 rng(2718);
    long bad3 = 0, n3 = 0, bad4 = 0, n4 = 0;
    for (int t = 0; t < 3000; ++t) {
        u32 a = 0, b = 0;
        int na = 1 + rng() % 3, nb = rng() % 3;
        for (int i = 0; i < na; ++i) a |= 1u << (rng() % 32);
        for (int i = 0; i < nb; ++i) b |= 1u << (rng() % 32);
        auto ref = DPT<32>::topK(a, b, false, 0, 6, 200000);
        auto cl = DPC<32>::topK(a, b, 6);
        ++n3;
        if (ref.size() != cl.size()) { ++bad3; continue; }
        for (size_t i = 0; i < ref.size(); ++i)
            if (ref[i].second != ldexpl(1.0L, -cl[i].second)) { ++bad3; break; }
    }
    printf("N=32: %ld sparse cases: top-6 probability sequence identical to automaton best-first, mismatches=%ld\n", n3, bad3);
    for (int t = 0; t < 3000; ++t) {
        u32 a = (u32)rng(), b = (u32)rng();
        if (t % 3 == 0) b = 0;
        auto cl = DPC<32>::topK(a, b, 8);
        ++n4;
        for (auto& p : cl)
            if (DPT<32>::eval(a, b, p.first, false, 0) != ldexpl(1.0L, -p.second)) { ++bad4; break; }
    }
    printf("N=32: %ld DENSE random cases: every returned gamma's exact automaton probability equals 2^-w, mismatches=%ld\n", n4, bad4);
    printf("\nRESULT: %s\n", (!bad && !bad2 && !bad3 && !bad4) ? "PASS" : "FAIL");
    return (bad || bad2 || bad3 || bad4) ? 1 : 0;
}
