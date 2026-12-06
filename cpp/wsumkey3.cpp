// Word numbers + 3301-square keys, iteration 3 (attempts WSK3; follows WSK1-2).
// New scorer: a decrypted word number should be a number that English words OF THAT LENGTH have:
//   score = mean log P(number | word length) from Walden + Meditations (GP sums; smoothed), and
//   hits  = share of words whose number is the sum of one of the 2,000 most frequent English words of that length.
// Two ways of applying the key:
//   word mode: x_w = S_w - k, S_w + k, k - S_w (no reduction, or mod 1033 / 3301)  [one key value per word]
//   rune mode: each rune decrypted first, p = c - k, c + k, k - c (mod 29), then the word's GP sum  [one key value per rune]
// Keys from the square: the 25 cells in 30 read orders cycled (every phase); primes / totients from the c-th prime,
// every c-th prime, multiples of c (13 distinct c); running totals of read orders; decimal digits of read orders.
// Key continuous or restarting per segment. Null per family: random cell orders / random c in [100,1400] / shuffled digits.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<long> VL;
static const long SQ[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long DISTINCT[13] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
static const int MAXS = 4000, MAXL = 16;
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 60;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    // unsolved runes, word id, word length, segment
    std::vector<int> R, wid, rseg; std::vector<int> wlen, wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { wlen.push_back(0); wseg.push_back(s); } wlen.back()++; R.push_back(C.runes[i]); wid.push_back(wlen.size() - 1); rseg.push_back(s); } }
    const size_t NW = wlen.size(), NR = R.size(); VL S(NW, 0); for (size_t i = 0; i < NR; i++) S[wid[i]] += GP[R[i]];
    // English: P(sum | length) and frequent-word sum sets per length
    std::vector<std::vector<double>> LP(MAXL + 1, std::vector<double>(MAXS, 0)); std::vector<std::vector<char>> HIT(MAXL + 1, std::vector<char>(MAXS, 0));
    { auto EW = english_words(EN); std::map<std::vector<int>, int> f; for (auto& w : EW) f[w]++; std::vector<std::pair<int, std::vector<int>>> fw; for (auto& [w, c] : f) fw.push_back({c, w}); std::sort(fw.rbegin(), fw.rend());
      std::vector<int> taken(MAXL + 1, 0); for (auto& [c, w] : fw) { int L = std::min<int>(w.size(), MAXL); long g = 0; for (int r : w) g += GP[r]; if (g < MAXS) { LP[L][g] += c; if (taken[L] < 2000) { HIT[L][g] = 1; taken[L]++; } } }
      for (int L = 1; L <= MAXL; L++) { double tot = 0; for (auto& c : LP[L]) { c += 0.05; tot += c; } for (auto& c : LP[L]) c = std::log(c / tot); } }
    auto wscore = [&](const VL& x, double& hits) { double ll = 0; hits = 0; for (size_t w = 0; w < NW; w++) { int L = std::min(wlen[w], MAXL); long v = x[w]; if (v >= 0 && v < MAXS) { ll += LP[L][v]; hits += HIT[L][v]; } else ll += -25; } hits /= NW; return ll / NW; };
    { double h; double base = wscore(S, h); std::printf("baseline: cipher word numbers with no key: score %.3f, hits %.3f\n", base, h);
      auto EW = english_words(EN, 20000); VL x; std::vector<int> sl = wlen; for (size_t i = 0; i < NW; i++) { long g = 0; for (int r : EW[10000 + i]) g += GP[r]; x.push_back(g); }
      // reference with English lengths
      double ll = 0, hh = 0; for (size_t i = 0; i < NW; i++) { int L = std::min<int>(EW[10000 + i].size(), MAXL); ll += LP[L][x[i]]; hh += HIT[L][x[i]]; } std::printf("reference: real English words: score %.3f, hits %.3f\n\n", ll / NW, hh / NW); }
    std::vector<uint32_t> PR; { const uint32_t LIM = 72000000; std::vector<bool> comp(LIM + 1); PR.push_back(0); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; PR.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } }
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " rev", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 sorted", v); }
    { int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { VL v; int r = 2, c = 2, d = s, step = 1; v.push_back(SQ[r][c]);
        while (v.size() < 25) { for (int rep = 0; rep < 2 && v.size() < 25; rep++) { for (int k = 0; k < step && v.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) v.push_back(SQ[r][c]); } d = (d + (cw ? 1 : 3)) % 4; } step++; } add("spiral" + std::to_string(s) + (cw ? "cw" : "ccw"), v); } }
    struct Cand { std::string name; std::function<long(long)> k; };
    auto cyc = [](std::string n, VL v) { std::vector<Cand> o; for (size_t ph = 0; ph < v.size(); ph++) o.push_back({n + " ph" + std::to_string(ph), [v, ph](long i) { return v[(i + ph) % v.size()]; }}); return o; };
    auto cum = [](std::string n, VL v) { VL c(v.size()); std::partial_sum(v.begin(), v.end(), c.begin()); long t = c.back(); std::vector<Cand> o; for (size_t ph = 0; ph < v.size(); ph++) o.push_back({"total " + n + " ph" + std::to_string(ph), [c, t, ph](long i) { long j = i + ph; return (j / (long)c.size()) * t + c[j % c.size()]; }}); return o; };
    auto dig = [](std::string n, VL v) { std::string d; for (long x : v) d += std::to_string(x); std::vector<Cand> o; for (size_t ph = 0; ph < d.size(); ph++) o.push_back({"digits " + n + " ph" + std::to_string(ph), [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); return o; };
    auto ptem = [&](long c) { std::vector<Cand> o; std::string s = std::to_string(c);
        o.push_back({"primes from p(" + s + ")", [&, c](long i) { return (long)PR[c + i]; }}); o.push_back({"totients from p(" + s + ")", [&, c](long i) { return (long)PR[c + i] - 1; }});
        o.push_back({"every " + s + "-th prime", [&, c](long i) { return (long)PR[std::min<long>(c * (i + 1), PR.size() - 1)]; }}); o.push_back({"multiples of " + s, [c](long i) { return c * (i + 1); }}); return o; };
    // evaluate one candidate in both modes; returns best (score, hits, desc) for word mode and rune mode
    struct Best { double sc = -1e18, hits = 0; std::string d; };
    auto evalCand = [&](const Cand& cd, Best& bw, Best& br) {
        VL Kw0(NW), Kw1(NW), Kr0(NR), Kr1(NR); { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { Kw0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } Kw1[w] = cd.k(j++); } }
        { long j = 0; int ps = -1; for (size_t i = 0; i < NR; i++) { Kr0[i] = cd.k(i); if (rseg[i] != ps) { j = 0; ps = rseg[i]; } Kr1[i] = cd.k(j++); } }
        VL x(NW); const char* OP[3] = {"S-K", "S+K", "K-S"};
        for (int rs = 0; rs < 2; rs++) for (int op = 0; op < 3; op++) {
            auto& K = rs ? Kw1 : Kw0; for (long M : {0L, 1033L, 3301L}) { for (size_t w = 0; w < NW; w++) { long v = op == 0 ? S[w] - K[w] : op == 1 ? S[w] + K[w] : K[w] - S[w]; x[w] = M ? ((v % M) + M) % M : v; }
                double h, sc = wscore(x, h); if (sc > bw.sc) { char d[300]; std::snprintf(d, sizeof d, "%s, %s, %s, mod %ld", cd.name.c_str(), rs ? "restart/segment" : "continuous", OP[op], M); bw = {sc, h, d}; } }
            auto& Kr = rs ? Kr1 : Kr0; std::fill(x.begin(), x.end(), 0); for (size_t i = 0; i < NR; i++) { long k = ((Kr[i] % 29) + 29) % 29; int p = op == 0 ? (R[i] - k + 29) % 29 : op == 1 ? (R[i] + k) % 29 : (k - R[i] + 29) % 29; x[wid[i]] += GP[p]; }
            double h, sc = wscore(x, h); if (sc > br.sc) { char d[300]; std::snprintf(d, sizeof d, "%s, %s, rune %s", cd.name.c_str(), rs ? "restart/segment" : "continuous", op == 0 ? "c-k" : op == 1 ? "c+k" : "k-c"); br = {sc, h, d}; } } };
    auto bestOf = [&](const std::vector<Cand>& cs, Best& bw, Best& br) { std::vector<Best> W(cs.size()), Rr(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th;
        for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) evalCand(cs[i], W[i], Rr[i]); }); for (auto& t : th) t.join();
        for (auto& q : W) if (q.sc > bw.sc) bw = q; for (auto& q : Rr) if (q.sc > br.sc) br = q; };
    std::mt19937 rng(123); VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
    auto family = [&](const char* name, std::function<std::vector<Cand>(bool)> gen) { Best bw, br; bestOf(gen(false), bw, br); std::vector<double> nw, nr;
        for (int k = 0; k < NNULL; k++) { Best a, b; bestOf(gen(true), a, b); nw.push_back(a.sc); nr.push_back(b.sc); } std::sort(nw.begin(), nw.end()); std::sort(nr.begin(), nr.end());
        auto p = [](const std::vector<double>& v, double x) { int ge = 0; for (double y : v) ge += y >= x; return (ge + 1.0) / (v.size() + 1); };
        std::printf("== %s ==\n  word mode: best %.3f (hits %.3f) | null median %.3f max %.3f | p %.3f  [%s]\n  rune mode: best %.3f (hits %.3f) | null median %.3f max %.3f | p %.3f  [%s]\n", name, bw.sc, bw.hits, nw[nw.size() / 2], nw.back(), p(nw, bw.sc), bw.d.c_str(), br.sc, br.hits, nr[nr.size() / 2], nr.back(), p(nr, br.sc), br.d.c_str()); std::fflush(stdout); };
    family("cells cycled (30 read orders, every phase)", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } auto c = cyc(n, u); o.insert(o.end(), c.begin(), c.end()); } return o; });
    family("primes / totients / every c-th prime / multiples (13 cells)", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(100, 1400); for (long c : DISTINCT) { auto q = ptem(nul ? U(rng) : c); o.insert(o.end(), q.begin(), q.end()); } return o; });
    family("running totals of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } auto c = cum(n, u); o.insert(o.end(), c.begin(), c.end()); } return o; });
    family("decimal digits of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { std::string d; for (long x : v) d += std::to_string(x); std::shuffle(d.begin(), d.end(), rng); std::vector<Cand> c; for (size_t ph = 0; ph < d.size(); ph++) c.push_back({"shuf", [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); o.insert(o.end(), c.begin(), c.end()); continue; } auto c = dig(n, u); o.insert(o.end(), c.begin(), c.end()); } return o; });
}
