// trail_search.cpp -- bounded beam search for differential characteristics of RANU.
//
// What is modeled (and what is not) -- read this before quoting any number from it:
//  * Differences are tracked as XOR differences of the 16-word state.  XOR, rotation, the
//    XOR-diffusion layer and the permutation propagate them DETERMINISTICALLY (probability 1),
//    using the very same functions as the cipher (linear, so applying them to a difference is exact).
//  * The only probabilistic operations are the 5 modular additions per word in the ARX layer.
//    For each one the output differences are enumerated EXACTLY (best-first over the verified
//    carry automaton, dp.h), best K kept.   [beam parameter K]
//  * The "+ round constant" addition uses the exact add-a-constant model with the real constant.
//  * A word's 5-addition chain is searched with a per-step beam of W candidates.  [beam parameter W]
//  * The per-word candidates are combined across the 16 words with a per-round beam of Bround
//    partial assignments, and rounds are chained with a global beam of Bglobal states, ranked by
//    cumulative log2-probability minus lambda*HammingWeight(next difference).  [Bround, Bglobal, lambda]
//  * A characteristic's probability is the PRODUCT of the per-addition DPs (the standard Markov /
//    independence assumption).  Several additions reuse the same input words (s[nb1], s[nb2] appear
//    twice per word), so this is an approximation; validate.cpp measures it empirically.
//  * Result = the best characteristic FOUND.  A beam search proves nothing about the absence of a
//    better one.  It is attacker-side evidence ("at least this weak"), never a security proof.
//  * SUMMODE=1 (env var) merges probabilities of different paths landing on the same local
//    difference (closer to true differential probability); default merges by MAX (a single
//    characteristic).  See the project report: SAT-proven single-characteristic weight and
//    SUMMODE beam results are DIFFERENT QUANTITIES -- do not compare them without saying so.
#include "ranu_core.h"
#include "dp.h"
#include "dp_closed.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
typedef array<u32, 16> St;

static long MAXEXP = 4000000;
static bool g_capHit = false;
static long g_calls = 0;
static bool g_sumMode = false;

struct Key { u32 a, b, y; int K; bool cy;
    bool operator==(const Key& o) const { return a == o.a && b == o.b && y == o.y && K == o.K && cy == o.cy; } };
struct KH { size_t operator()(const Key& k) const {
    uint64_t h = ((uint64_t)k.a << 32) ^ k.b; h ^= ((uint64_t)k.y << 1) * 0x9E3779B97F4A7C15ull;
    h ^= (uint64_t)(k.K * 2 + k.cy) * 0xC2B2AE3D27D4EB2Full; h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 32; return h; } };
static unordered_map<Key, vector<pair<u32, ld>>, KH> g_cache;

static const vector<pair<u32, ld>>& topKc(u32 a, u32 b, bool cy, u32 y, int K) {
    Key k{a, b, cy ? y : 0u, K, cy};
    auto it = g_cache.find(k);
    if (it != g_cache.end()) return it->second;
    ++g_calls;
    vector<pair<u32, ld>> v;
    if (!cy) {
        // general addition: closed-form K-best (verified exhaustively at N=8 and on thousands of
        // dense N=32 cases in dp_verify2.cpp) -- this is what keeps multi-round search tractable
        for (auto& p : DPC<32>::topK(a, b, K)) v.push_back({p.first, ldexpl(1.0L, -p.second)});
    } else {
        // add-a-constant: automaton best-first (exact; verified in dp_verify.cpp)
        bool cap = false;
        v = DPT<32>::topK(a, b, cy, y, K, MAXEXP, &cap);
        if (cap) g_capHit = true;
    }
    return g_cache.emplace(k, std::move(v)).first->second;
}

struct Cand { u32 diff; double lp; };

static void pruneDedupe(vector<Cand>& v, int W) {
    sort(v.begin(), v.end(), [](const Cand& x, const Cand& y) { return x.diff != y.diff ? x.diff < y.diff : x.lp > y.lp; });
    vector<Cand> o;
    for (auto& c : v) {
        if (o.empty() || o.back().diff != c.diff) o.push_back(c);
        else if (g_sumMode) {
            double a = o.back().lp, b = c.lp, m = max(a, b), n = min(a, b);
            o.back().lp = m + log2(1.0 + exp2(n - m));
        }
    }
    sort(o.begin(), o.end(), [](const Cand& x, const Cand& y) { return x.lp > y.lp; });
    if ((int)o.size() > W) o.resize(W);
    v.swap(o);
}

// The 5 additions of one output word, in the exact order and structure of arx_layer4().
static vector<Cand> wordChain(int i, int dir, const St& D, const u32 rc_row[4], int K, int W) {
    int r = i >> 2, c = i & 3, nb1, nb2, nb3;
    if (dir == 0) { nb1 = idx4(r, c + 1); nb2 = idx4(r + 1, c); nb3 = idx4(r + 1, c + 1); }
    else          { nb1 = idx4(r, c - 1); nb2 = idx4(r - 1, c); nb3 = idx4(r - 1, c - 1); }
    u32 rc = rc_row[r];
    vector<Cand> cur, nxt;
    for (auto& p : topKc(D[nb1], D[nb2], false, 0, K)) cur.push_back({p.first, (double)log2l(p.second)});
    pruneDedupe(cur, W);
    for (auto& cd : cur) for (auto& p : topKc(cd.diff, 0, true, rc, K)) nxt.push_back({p.first, cd.lp + (double)log2l(p.second)});
    pruneDedupe(nxt, W); cur.swap(nxt); nxt.clear();
    for (auto& cd : cur) for (auto& p : topKc(rotl(cd.diff, 16), D[nb3], false, 0, K)) nxt.push_back({p.first, cd.lp + (double)log2l(p.second)});
    pruneDedupe(nxt, W); cur.swap(nxt); nxt.clear();
    for (auto& cd : cur) cd.diff = rotl(cd.diff ^ D[i], 12);
    for (auto& cd : cur) for (auto& p : topKc(cd.diff, D[nb1], false, 0, K)) nxt.push_back({rotl(p.first, 8), cd.lp + (double)log2l(p.second)});
    pruneDedupe(nxt, W); cur.swap(nxt); nxt.clear();
    for (auto& cd : cur) for (auto& p : topKc(cd.diff, D[nb2], false, 0, K)) nxt.push_back({rotl(p.first, 7), cd.lp + (double)log2l(p.second)});
    pruneDedupe(nxt, W); cur.swap(nxt);
    return cur;
}

struct RoundOut { St T, Dout; double lp; };

static vector<RoundOut> expandRound(const St& D, int round, int K, int W, int Bround) {
    u32 rc_row[4]; derive_round_constants(rc_row, (u32)round);
    int dir = round & 1;
    array<vector<Cand>, 16> L;
    for (int i = 0; i < 16; ++i) L[i] = wordChain(i, dir, D, rc_row, K, W);
    struct Part { St T; double lp; };
    vector<Part> beam(1); beam[0].T.fill(0); beam[0].lp = 0;
    for (int i = 0; i < 16; ++i) {
        if (L[i].empty()) return {};
        vector<Part> nb; nb.reserve(beam.size() * L[i].size());
        for (auto& p : beam) for (auto& cd : L[i]) { Part q = p; q.T[i] = cd.diff; q.lp += cd.lp; nb.push_back(q); }
        sort(nb.begin(), nb.end(), [](const Part& a, const Part& b) { return a.lp > b.lp; });
        if ((int)nb.size() > Bround) nb.resize(Bround);
        beam.swap(nb);
    }
    vector<RoundOut> out;
    for (auto& p : beam) {
        RoundOut ro; ro.T = p.T; ro.lp = p.lp;
        u32 T[16], U[16], S[16];
        for (int i = 0; i < 16; ++i) T[i] = p.T[i];
        xor_diffuse_layer4(T, U); permute_layer4(U, S);
        for (int i = 0; i < 16; ++i) ro.Dout[i] = S[i];
        out.push_back(ro);
    }
    return out;
}

static int hw(const St& d) { int h = 0; for (u32 w : d) h += __builtin_popcount(w); return h; }
static int aw(const St& d) { int a = 0; for (u32 w : d) a += (w != 0); return a; }

static uint64_t sm_state = 88172645463325252ull;
static inline uint64_t next64() { uint64_t z = (sm_state += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }

// Empirically measure P[ARX-layer output difference == T] for the round-0 input difference D0,
// over uniformly random states, for each candidate T.  See report: empirical >= predicted is the
// expected direction (beam-limited search undercounts path multiplicity), not a bug.
static void validateRound0(const St& D0, const vector<RoundOut>& cands, int lognSamples) {
    u32 rc_row[4]; derive_round_constants(rc_row, 0);
    long long N = 1LL << lognSamples;
    vector<long long> hits(cands.size(), 0);
    for (long long s = 0; s < N; ++s) {
        u32 S[16], S2[16], T1[16], T2[16];
        for (int i = 0; i < 16; i += 2) { uint64_t r = next64(); S[i] = (u32)r; S[i + 1] = (u32)(r >> 32); }
        for (int i = 0; i < 16; ++i) S2[i] = S[i] ^ D0[i];
        arx_layer4(S, rc_row, 0, T1);
        arx_layer4(S2, rc_row, 0, T2);
        for (size_t j = 0; j < cands.size(); ++j) {
            bool eq = true;
            for (int i = 0; i < 16; ++i) if ((T1[i] ^ T2[i]) != cands[j].T[i]) { eq = false; break; }
            if (eq) hits[j]++;
        }
    }
    printf("   validation (%lld random states, actual cipher ARX layer):\n", N);
    for (size_t j = 0; j < cands.size(); ++j) {
        double pred = cands[j].lp;
        double emp = hits[j] ? log2((double)hits[j] / (double)N) : -1e9;
        printf("     candidate %zu: predicted 2^%.2f   empirical 2^%.2f  (hits=%lld)  %s\n", j, pred, hits[j] ? emp : 0.0, hits[j],
               hits[j] == 0 ? "no hits" : (emp >= pred - 0.5 ? "empirical >= predicted: consistent" : "EMPIRICAL BELOW PREDICTED: model problem"));
    }
}

struct TS { St D; double lp; vector<double> rlp; vector<int> ract; vector<int> rhw; };

int main(int argc, char** argv) {
    if (argc < 8) {
        fprintf(stderr, "usage: %s R K W Bround Bglobal lambda start[,start...] [validateLog2Samples]   (start = word:bit)\n", argv[0]);
        fprintf(stderr, "env: SUMMODE=1 to sum probabilities of paths reaching the same local difference (differential-style)\n");
        fprintf(stderr, "env: MAXEXP=N to cap per-addition automaton expansion (default 4000000)\n");
        return 1;
    }
    g_sumMode = getenv("SUMMODE") != nullptr;
    if (getenv("MAXEXP")) MAXEXP = atol(getenv("MAXEXP"));
    printf("# path merging: %s\n", g_sumMode ? "SUM over paths (differential-style)" : "MAX (single characteristic)");
    int R = atoi(argv[1]), K = atoi(argv[2]), W = atoi(argv[3]), Bround = atoi(argv[4]), Bglobal = atoi(argv[5]);
    double lambda = atof(argv[6]);
    int validateLog = (argc > 8) ? atoi(argv[8]) : 0;
    vector<pair<int, int>> starts;
    { string s = argv[7]; size_t pos = 0;
      while (pos < s.size()) { size_t e = s.find(',', pos); if (e == string::npos) e = s.size();
          string tok = s.substr(pos, e - pos); size_t c = tok.find(':');
          starts.push_back({atoi(tok.substr(0, c).c_str()), atoi(tok.substr(c + 1).c_str())}); pos = e + 1; } }

    printf("# params: R=%d K=%d W=%d Bround=%d Bglobal=%d lambda=%.2f  (K: gammas kept per addition; W: per-step beam within a word;\n"
           "#         Bround: partial assignments across the 16 words; Bglobal: states kept between rounds)\n", R, K, W, Bround, Bglobal, lambda);
    for (auto& st : starts) {
        St D0; D0.fill(0); D0[st.first] = 1u << st.second;
        vector<TS> beam(1); beam[0].D = D0; beam[0].lp = 0;
        printf("start word %d bit %d:", st.first, st.second);
        vector<TS> bestPerRound;
        for (int t = 0; t < R; ++t) {
            vector<TS> kids;
            if (g_cache.size() > 400000) g_cache.clear();
            if (t == 0 && validateLog > 0) {
                vector<RoundOut> top;
                { vector<RoundOut> all = expandRound(beam[0].D, 0, K, W, Bround);
                  sort(all.begin(), all.end(), [](const RoundOut& a, const RoundOut& b) { return a.lp > b.lp; });
                  for (auto& r : all) { bool dup = false; for (auto& q : top) if (q.T == r.T) dup = true; if (!dup) top.push_back(r); if (top.size() >= 5) break; } }
                printf("\n");
                validateRound0(beam[0].D, top, validateLog);
                printf("   ");
            }
            for (auto& par : beam) {
                for (auto& ro : expandRound(par.D, t, K, W, Bround)) {
                    TS k; k.D = ro.Dout; k.lp = par.lp + ro.lp;
                    k.rlp = par.rlp; k.rlp.push_back(ro.lp);
                    k.ract = par.ract; k.ract.push_back(aw(par.D));
                    k.rhw = par.rhw; k.rhw.push_back(hw(par.D));
                    kids.push_back(std::move(k));
                }
            }
            if (kids.empty()) { printf("  (no candidates)"); break; }
            sort(kids.begin(), kids.end(), [](const TS& a, const TS& b) { return a.D != b.D ? a.D < b.D : a.lp > b.lp; });
            vector<TS> ded;
            for (auto& k : kids) if (ded.empty() || ded.back().D != k.D) ded.push_back(k);
            const TS* bp = &ded[0];
            for (auto& k : ded) if (k.lp > bp->lp) bp = &k;
            bestPerRound.push_back(*bp);
            printf("  R%d: 2^%.1f", t + 1, bp->lp); fflush(stdout);
            sort(ded.begin(), ded.end(), [&](const TS& a, const TS& b) { return a.lp - lambda * hw(a.D) > b.lp - lambda * hw(b.D); });
            if ((int)ded.size() > Bglobal) ded.resize(Bglobal);
            beam.swap(ded);
        }
        printf("\n");
        if (!bestPerRound.empty()) {
            const TS& b = bestPerRound.back();
            printf("   best %d-round trail: per-round log2p =", (int)bestPerRound.size());
            for (double x : b.rlp) printf(" %.1f", x);
            printf(" | active words entering each round =");
            for (int x : b.ract) printf(" %d", x);
            printf(" | active bits entering each round =");
            for (int x : b.rhw) printf(" %d", x);
            printf("\n");
        }
        fflush(stdout);
    }
    printf("# unique DP enumerations computed: %ld ; per-call node-expansion cap = %ld ; cap ever hit: %s\n",
           g_calls, MAXEXP, g_capHit ? "YES (some per-addition lists were truncated)" : "no");
    return 0;
}
