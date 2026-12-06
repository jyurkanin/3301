// An End method with starting points from the 1033 and 3301 squares (attempts SQS1).
// Key k_j = f(prime stream) + c (mod 29), f = p-1 (An End) or p; collision rule + literal F; 6 conventions; each unsolved
// segment start (and the whole unsolved text from segment 7). Families (S2 already covered plain starts by index <= 10^6):
//  A  start at prime index v or at the first prime >= v, v from either square (cells, magic sums, 3301, 1033), plus a
//     constant extra shift c = 0..28;
//  B  every d-th prime, d = a square value, starting at prime index 0 or d, shift c = 0..28.
// Score: greedy 60-rune prefilter, beam (width 16) on 300 runes for the top 40 per segment; null: random v, d in [1, 3400].
#include <algorithm>
#include <atomic>
#include <mutex>
#include <cstdio>
#include <functional>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
struct Conv {
    int mode; bool atb;  // mode 0 add, 1 sub, 2 beau
    inline int E(int p, int k) const {
        if (atb) p = 28 - p;
        int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p;
        return ((c % N) + N) % N;
    }
    inline int D(int c, int k) const {
        int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c;
        p = ((p % N) + N) % N;
        return atb ? 28 - p : p;
    }
    std::string name() const { return std::string(mode == 0 ? "add" : mode == 1 ? "sub" : "beau") + (atb ? "+atbash" : ""); }
};

// greedy decode of the first n runes; returns mean log-prob
static double greedy(const int* ct, int n, const int* ks, const Conv& cv, const NGram& lm, bool literal = true) {
    int j = 0, prev = -1, a = 0, b = 0, c = 0, m = 0; double s = 0;
    for (int i = 0; i < n; i++) {
        int x = ct[i];
        int p = cv.D(x, ks[j]); double v = lm.lp(m, a, b, c, p); int adv = 1;
        if (prev >= 0) {
            int p2 = cv.D(x, ks[j + 1]);
            if (cv.E(p2, ks[j]) == prev) { double v2 = lm.lp(m, a, b, c, p2); if (v2 > v) { v = v2; p = p2; adv = 2; } }
        }
        if (literal && x == F) { double v3 = lm.lp(m, a, b, c, F) - 0.7; if (v3 > v) { v = v3; p = F; adv = 0; } }
        s += v; j += adv; prev = x; a = b; b = c; c = p; if (m < 3) m++;
    }
    return s / n;
}

struct Beam { double sc; int j; std::vector<int> pt; std::string br; };

static Beam beam(const int* ct, int n, const int* ks, const Conv& cv, const NGram& lm, int width = 16, bool literal = true) {
    std::vector<Beam> beams{{0.0, 0, {}, ""}}, nb;
    int prev = -1;
    for (int i = 0; i < n; i++) {
        int x = ct[i]; nb.clear();
        for (auto& bm : beams) {
            int m = std::min<int>(3, bm.pt.size()); int L = bm.pt.size();
            int a = L >= 3 ? bm.pt[L - 3] : 0, b = L >= 2 ? bm.pt[L - 2] : 0, c = L >= 1 ? bm.pt[L - 1] : 0;
            auto push = [&](int p, int adv, double pen, char tag) {
                Beam z{bm.sc + lm.lp(m, a, b, c, p) - pen, bm.j + adv, bm.pt, bm.br};
                z.pt.push_back(p); z.br.push_back(tag); nb.push_back(std::move(z));
            };
            push(cv.D(x, ks[bm.j]), 1, 0, '.');
            if (prev >= 0) { int p2 = cv.D(x, ks[bm.j + 1]); if (cv.E(p2, ks[bm.j]) == prev) push(p2, 2, 0, 's'); }
            if (literal && x == F) push(F, 0, 0.7, 'L');
        }
        std::sort(nb.begin(), nb.end(), [](const Beam& u, const Beam& v) { return u.sc > v.sc; });
        beams.clear();
        std::vector<std::pair<int, int>> seen;
        for (auto& z : nb) {
            int L = z.pt.size(); int key3 = (L >= 3 ? z.pt[L - 3] : 0) * N * N + (L >= 2 ? z.pt[L - 2] : 0) * N + z.pt[L - 1];
            std::pair<int, int> k{z.j, key3};
            if (std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
            seen.push_back(k); beams.push_back(std::move(z));
            if ((int)beams.size() >= width) break;
        }
        prev = x;
    }
    beams[0].sc /= n; return beams[0];
}

int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 10;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<Conv> convs; for (int m = 0; m < 3; m++) for (bool a : {false, true}) convs.push_back({m, a});
    std::vector<int64_t> P; { const uint32_t LIM = 80000000; std::vector<bool> comp(LIM + 1); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; P.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } }
    std::vector<std::pair<int, int>> starts; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) starts.push_back(C.seg_range(s));
    std::vector<long> V = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809, 3301, 272, 138, 341, 131, 151, 366, 199, 130, 320, 18, 226, 245, 91, 1033};
    struct Cand { std::string name; std::function<int64_t(long)> pidx; }; // j-th key uses prime P[pidx(j)]
    const int KL = 700;
    struct Best { double sc = -1e9; std::string d; Beam b; };
    auto run = [&](const std::vector<Cand>& cs, bool keepText) { // returns best beam score over everything
        struct Job { size_t ci; int f, c; }; std::vector<Job> jobs; for (size_t i = 0; i < cs.size(); i++) for (int f = 0; f < 2; f++) for (int c = 0; c < 29; c++) jobs.push_back({i, f, c});
        std::vector<Best> best(starts.size()); std::mutex mu; std::atomic<size_t> nx{0};
        // prefilter per (segment): keep top 40 (score, job, conv)
        std::vector<std::vector<std::tuple<double, size_t, int>>> top(starts.size());
        std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&] { std::vector<int> ks(KL); for (size_t q; (q = nx++) < jobs.size();) { auto& J = jobs[q];
            for (int j = 0; j < KL; j++) { int64_t ix = cs[J.ci].pidx(j); int64_t p = ix < (int64_t)P.size() ? P[ix] : 2; ks[j] = (int)(((p - (J.f ? 0 : 1)) + J.c) % 29); }
            for (size_t s = 0; s < starts.size(); s++) for (int cv = 0; cv < 6; cv++) { double g = greedy(C.runes.data() + starts[s].first, 60, ks.data(), convs[cv], lm);
                std::lock_guard<std::mutex> lk(mu); auto& T = top[s]; if (T.size() < 40 || g > std::get<0>(T.back())) { T.push_back({g, q, cv}); std::sort(T.begin(), T.end(), std::greater<>()); if (T.size() > 40) T.pop_back(); } } } });
        for (auto& t : th) t.join();
        double overall = -1e9; for (size_t s = 0; s < starts.size(); s++) for (auto& [g, q, cv] : top[s]) { auto& J = jobs[q]; std::vector<int> ks(KL); for (int j = 0; j < KL; j++) { int64_t ix = cs[J.ci].pidx(j); int64_t p = ix < (int64_t)P.size() ? P[ix] : 2; ks[j] = (int)(((p - (J.f ? 0 : 1)) + J.c) % 29); }
            int n = std::min(300, starts[s].second - starts[s].first); Beam b = beam(C.runes.data() + starts[s].first, n, ks.data(), convs[cv], lm);
            if (b.sc > best[s].sc) { char d[200]; std::snprintf(d, sizeof d, "%s, %s, +%d, %s", cs[J.ci].name.c_str(), J.f ? "p" : "p-1", J.c, convs[cv].name().c_str()); best[s] = {b.sc, d, b}; } overall = std::max(overall, b.sc); }
        if (keepText) for (size_t s = 0; s < starts.size(); s++) { std::string t; for (int i = 0; i < 50 && i < (int)best[s].b.pt.size(); i++) t += LAT[best[s].b.pt[i]]; std::printf("  seg %2d: %.3f  [%s]  %s\n", C.seg[starts[s].first], best[s].sc, best[s].d.c_str(), t.c_str()); }
        return overall; };
    std::mt19937 rng(3301); std::uniform_int_distribution<long> U(1, 3400);
    auto famA = [&](bool nul) { std::vector<Cand> o; for (long v0 : V) { long v = nul ? U(rng) : v0; int64_t pi = std::lower_bound(P.begin(), P.end(), (int64_t)v) - P.begin();
        o.push_back({"index " + std::to_string(v), [v](long j) { return (int64_t)v + j; }}); o.push_back({"value>=" + std::to_string(v), [pi](long j) { return pi + j; }}); } return o; };
    auto famB = [&](bool nul) { std::vector<Cand> o; for (long d0 : V) { long d = nul ? U(rng) : d0; o.push_back({"every " + std::to_string(d) + "th from 0", [d](long j) { return (int64_t)d * j; }}); o.push_back({"every " + std::to_string(d) + "th from " + std::to_string(d), [d](long j) { return (int64_t)d * (j + 1); }}); } return o; };
    for (int fam = 0; fam < 2; fam++) { std::function<std::vector<Cand>(bool)> gen; if (fam) gen = famB; else gen = famA; std::printf("== %s ==\n", fam ? "B: every d-th prime, d from the squares, + shift" : "A: start from square values (index or value) + constant shift");
        double b = run(gen(false), true); std::vector<double> nv; for (int k = 0; k < NNULL; k++) nv.push_back(run(gen(true), false)); std::sort(nv.begin(), nv.end()); int ge = 0; for (double y : nv) ge += y >= b;
        std::printf("  best overall %.3f | null median %.3f max %.3f | p %.3f | hit threshold -2.55\n", b, nv[nv.size() / 2], nv.back(), (ge + 1.0) / (nv.size() + 1)); std::fflush(stdout); }
}
