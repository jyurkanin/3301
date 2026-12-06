// Word numbers + 3301-square keys, iteration 4 (attempts WSK4; follows WSK1-3). Two number maps that decode back to text:
//  A  place value: a word of L runes is a base-29 number W (first rune most significant, or last); P = W - K, W + K or
//     K - W mod 29^L, written back as L runes (integer arithmetic, so carries cross runes, unlike a rune Vigenere).
//     K = the key value itself, or that value mod 29 repeated in every digit (rep-digit).
//  B  book cipher: n = S - K, S + K or K - S (S = GP sum) picks the n-th word of the solved Liber Primus plaintext
//     (743 words, mod 743) or the n-th rune of it (mod 2977); output = those words / runes in order.
// Keys from the 3301 square: cells cycled in 30 read orders (every phase), primes / totients from the c-th prime,
// decimal digits; continuous or restarting per segment. Score: 4-gram mean of the output. Null: random cell orders /
// random c / shuffled digits (40 each), since book-cipher output made of English words scores well even at random.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<long> VL;
static const long SQ[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long DISTINCT[13] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 40;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<std::vector<int>> W; std::vector<int> wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { W.push_back({}); wseg.push_back(s); } W.back().push_back(C.runes[i]); } }
    const size_t NW = W.size(); VL S(NW); for (size_t w = 0; w < NW; w++) { long t = 0; for (int r : W[w]) t += GP[r]; S[w] = t; }
    // solved plaintext words and runes
    std::vector<std::vector<int>> LPW; std::vector<int> LPR; { auto P = stream("lp_plain", 2977); size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++, k++) { if (i == a || C.word[i] != C.word[i - 1]) LPW.push_back({}); LPW.back().push_back(P[k]); LPR.push_back(P[k]); } } }
    std::vector<uint32_t> PR; { const uint32_t LIM = 200000; std::vector<bool> comp(LIM + 1); PR.push_back(0); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; PR.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } }
    auto score = [&](const std::vector<int>& p) { double s = 0; int A = 0, B = 0, D = 0, m = 0; for (int x : p) { s += lm.lp(m, A, B, D, x); A = B; B = D; D = x; if (m < 3) m++; } return p.empty() ? -9 : s / p.size(); };
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " rev", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 sorted", v); }
    { int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { VL v; int r = 2, c = 2, d = s, step = 1; v.push_back(SQ[r][c]);
        while (v.size() < 25) { for (int rep = 0; rep < 2 && v.size() < 25; rep++) { for (int k = 0; k < step && v.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) v.push_back(SQ[r][c]); } d = (d + (cw ? 1 : 3)) % 4; } step++; } add("spiral" + std::to_string(s) + (cw ? "cw" : "ccw"), v); } }
    struct Cand { std::string name; std::function<long(long)> k; };
    struct Best { double sc = -1e18; std::string d, txt; };
    // evaluate a candidate: returns best for A and for B
    auto evalCand = [&](const Cand& cd, Best& bA, Best& bB) {
        VL K0(NW), K1(NW); { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { K0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } K1[w] = cd.k(j++); } }
        const char* OP[3] = {"W-K", "W+K", "K-W"};
        for (int rs = 0; rs < 2; rs++) { auto& K = rs ? K1 : K0;
            for (int op = 0; op < 3; op++) {
                // A: place value
                for (int msb = 0; msb < 2; msb++) for (int rep = 0; rep < 2; rep++) { std::vector<int> out; out.reserve(13000);
                    for (size_t w = 0; w < NW; w++) { int L = W[w].size(); if (L > 12) { out.insert(out.end(), W[w].begin(), W[w].end()); continue; } __int128 mod = 1; for (int j = 0; j < L; j++) mod *= 29;
                        __int128 val = 0; for (int j = 0; j < L; j++) { int r = msb ? W[w][j] : W[w][L - 1 - j]; val = val * 29 + r; }
                        __int128 k = rep ? 0 : K[w]; if (rep) { long d = ((K[w] % 29) + 29) % 29; for (int j = 0; j < L; j++) k = k * 29 + d; }
                        __int128 p = op == 0 ? val - k : op == 1 ? val + k : k - val; p %= mod; if (p < 0) p += mod;
                        std::vector<int> dg(L); for (int j = L - 1; j >= 0; j--) { dg[j] = (int)(p % 29); p /= 29; } if (!msb) std::reverse(dg.begin(), dg.end()); out.insert(out.end(), dg.begin(), dg.end()); }
                    double sc = score(out); if (sc > bA.sc) { std::string t; for (int i = 0; i < 60; i++) t += LAT[out[i]]; char d[300]; std::snprintf(d, sizeof d, "%s, %s, %s, %s, %s", cd.name.c_str(), rs ? "restart/segment" : "continuous", OP[op], msb ? "first rune most significant" : "last rune most significant", rep ? "rep-digit key" : "plain key"); bA = {sc, d, t}; } }
                // B: book cipher
                for (int bw = 0; bw < 2; bw++) { std::vector<int> out; long N = bw ? LPR.size() : LPW.size();
                    for (size_t w = 0; w < NW; w++) { long n = op == 0 ? S[w] - K[w] : op == 1 ? S[w] + K[w] : K[w] - S[w]; n = ((n % N) + N) % N; if (bw) out.push_back(LPR[n]); else out.insert(out.end(), LPW[n].begin(), LPW[n].end()); }
                    double sc = score(out); if (sc > bB.sc) { std::string t; for (int i = 0; i < 60 && i < (int)out.size(); i++) t += LAT[out[i]]; char d[300]; std::snprintf(d, sizeof d, "%s, %s, %s on GP sums, %s", cd.name.c_str(), rs ? "restart/segment" : "continuous", OP[op], bw ? "n-th rune of solved text (one letter per word)" : "n-th word of solved text"); bB = {sc, d, t}; } } } } };
    auto bestOf = [&](const std::vector<Cand>& cs, Best& bA, Best& bB) { std::vector<Best> A(cs.size()), B(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th;
        for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) evalCand(cs[i], A[i], B[i]); }); for (auto& t : th) t.join();
        for (auto& q : A) if (q.sc > bA.sc) bA = q; for (auto& q : B) if (q.sc > bB.sc) bB = q; };
    // keyless baselines
    { std::vector<int> o1, o2; for (size_t w = 0; w < NW; w++) { long n = S[w] % LPW.size(); o1.insert(o1.end(), LPW[n].begin(), LPW[n].end()); o2.push_back(LPR[S[w] % LPR.size()]); }
      std::vector<int> ct; for (auto& w : W) ct.insert(ct.end(), w.begin(), w.end());
      std::printf("baselines (no key): ciphertext %.3f; GP sum -> n-th solved word %.3f; -> n-th solved rune %.3f; English ~ -2.1, shuffled English words ~ -2.24\n\n", score(ct), score(o1), score(o2)); }
    std::mt19937 rng(321); VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
    auto cyc = [](VL v) { std::vector<Cand> o; for (size_t ph = 0; ph < v.size(); ph++) o.push_back({"", [v, ph](long i) { return v[(i + ph) % v.size()]; }}); return o; };
    auto family = [&](const char* name, std::function<std::vector<Cand>(bool)> gen) { Best a, b; bestOf(gen(false), a, b); std::vector<double> na, nb;
        for (int k = 0; k < NNULL; k++) { Best x, y; bestOf(gen(true), x, y); na.push_back(x.sc); nb.push_back(y.sc); } std::sort(na.begin(), na.end()); std::sort(nb.begin(), nb.end());
        auto p = [](const std::vector<double>& v, double x) { int ge = 0; for (double y : v) ge += y >= x; return (ge + 1.0) / (v.size() + 1); };
        std::printf("== %s ==\n  A place value: best %.3f | null median %.3f max %.3f | p %.3f\n     [%s]\n     %s\n  B book cipher: best %.3f | null median %.3f max %.3f | p %.3f\n     [%s]\n     %s\n", name, a.sc, na[na.size() / 2], na.back(), p(na, a.sc), a.d.c_str(), a.txt.c_str(), b.sc, nb[nb.size() / 2], nb.back(), p(nb, b.sc), b.d.c_str(), b.txt.c_str()); std::fflush(stdout); };
    family("cells cycled (30 read orders, every phase)", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } auto c = cyc(u); for (size_t i = 0; i < c.size(); i++) c[i].name = n + " ph" + std::to_string(i); o.insert(o.end(), c.begin(), c.end()); } return o; });
    family("primes / totients from the c-th prime (13 cells)", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(100, 1400); for (long c0 : DISTINCT) { long c = nul ? U(rng) : c0; std::string s = std::to_string(c);
        o.push_back({"primes from p(" + s + ")", [&, c](long i) { return (long)PR[c + i]; }}); o.push_back({"totients from p(" + s + ")", [&, c](long i) { return (long)PR[c + i] - 1; }}); } return o; });
    family("decimal digits of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { std::string d; for (long x : v) d += std::to_string(x); if (nul) std::shuffle(d.begin(), d.end(), rng);
        for (size_t ph = 0; ph < d.size(); ph++) o.push_back({"digits " + n + " ph" + std::to_string(ph), [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); } return o; });
}
