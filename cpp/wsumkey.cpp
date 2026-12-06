// Word numbers decrypted with a key from the 3301 square (attempts WSK1).
// Each unsolved word -> its number (Gematria Primus sum, or sum of rune indices). Key: the 25 cells of the 3301 square
// ("An Instruction") read in many orders (rows, columns, boustrophedon, diagonals, spirals, the 13 distinct values,
// sorted), each forwards and reversed; values used raw or as the n-th prime; cycled from every phase; restarted
// at the text start or at every segment. Operations x = S - K, S + K, K - S, S xor K, reduced mod 29, 26, 256, 1033,
// 3301 or not at all. Each decryption is scored as:
//   R  x mod 29 as runes (4-gram, English ~ -2.1, random ~ -3.6)
//   L  x mod 26 as letters a-z (letter IoC x26: English ~1.73, random 1.00)
//   A  x mod 256 as bytes (share of letters and spaces)
//   W  x as a word number: log-likelihood under the distribution of English word numbers (raw, 1033, 3301 only)
// Null: the same search with 300 random orders of the same 25 values; each scorer's best is compared with the null's best.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <mutex>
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
static const double EFREQ[26] = {8.2, 1.5, 2.8, 4.3, 12.7, 2.2, 2.0, 6.1, 7.0, 0.15, 0.77, 4.0, 2.4, 6.7, 7.5, 1.9, 0.095, 6.0, 6.3, 9.1, 2.8, 0.98, 2.4, 0.15, 2.0, 0.074};
struct Res { double sc; std::string desc; };
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 300;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    // word numbers, with segment of each word
    std::vector<VL> S(2); std::vector<int> wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { S[0].push_back(0); S[1].push_back(0); wseg.push_back(s); } S[0].back() += GP[C.runes[i]]; S[1].back() += C.runes[i]; } }
    size_t NW = S[0].size();
    // English word-number distributions (GP sums and index sums), smoothed
    std::vector<std::vector<double>> LW(2, std::vector<double>(4000, 0)); { auto EW = english_words(EN); for (auto& w : EW) { long g = 0, x = 0; for (int r : w) { g += GP[r]; x += r; } if (g < 4000) LW[0][g]++; if (x < 4000) LW[1][x]++; }
        for (auto& L : LW) { double tot = 0; for (auto& c : L) { c += 0.1; tot += c; } for (auto& c : L) c = std::log(c / tot); } }
    // key orders
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " reversed", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[j % 2 ? 4 - i : i][j]); add("boustrophedon columns", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); add("main diagonal", v); }
    { VL v; for (int j = 0; j < 5; j++) v.push_back(SQ[0][j]); add("first row", v); }
    { VL v; for (int i = 0; i < 3; i++) for (int j = 0; j < 5; j++) { if (i == 2 && j > 2) break; v.push_back(SQ[i][j]); } add("13 distinct (rows 0-1 + 626 620 809)", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); std::sort(v.begin(), v.end()); add("sorted", v); v.erase(std::unique(v.begin(), v.end()), v.end()); add("sorted distinct", v); }
    { int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; const char* dn[4] = {"up", "right", "down", "left"};
      for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { VL v; int r = 2, c = 2, d = s, step = 1; v.push_back(SQ[r][c]);
          while (v.size() < 25) { for (int rep = 0; rep < 2 && v.size() < 25; rep++) { for (int k = 0; k < step && v.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) v.push_back(SQ[r][c]); } d = (d + (cw ? 1 : 3)) % 4; } step++; }
          add(std::string("spiral from centre ") + dn[s] + (cw ? " cw" : " ccw"), v); } }
    size_t NREAL = orders.size();
    std::mt19937 rng(77); { VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]); std::set<size_t> lens; for (size_t i = 0; i < NREAL; i++) lens.insert(orders[i].second.size());
        for (size_t L : lens) for (int k = 0; k < NNULL; k++) { auto v = base; std::shuffle(v.begin(), v.end(), rng); v.resize(L); orders.push_back({"random", v}); } }
    auto nthprime = [] { std::vector<long> p; for (long n = 2; p.size() < 1400; n++) { bool ok = true; for (long d = 2; d * d <= n; d++) if (n % d == 0) { ok = false; break; } if (ok) p.push_back(n); } return p; }();
    const long MODS[6] = {29, 26, 256, 1033, 3301, 0}; const char* OPN[4] = {"S-K", "S+K", "K-S", "S^K"};
    // scorer bests per (order) for each scorer
    const int NSC = 4; std::vector<std::array<Res, NSC>> best(orders.size()); for (auto& b : best) for (auto& r : b) r.sc = -1e18;
    std::atomic<size_t> nx{0};
    auto worker = [&] { std::vector<long> x(NW);
        for (size_t oi; (oi = nx++) < orders.size();) { auto& [oname, ov] = orders[oi]; auto& B = best[oi];
            for (int tr = 0; tr < 2; tr++) { VL K = ov; if (tr) for (auto& k : K) k = nthprime[k - 1]; int L = K.size();
                for (int wn = 0; wn < 2; wn++) for (int rs = 0; rs < 2; rs++) for (int ph = 0; ph < L; ph++) for (int op = 0; op < 4; op++) {
                    int idx = ph; int prevseg = -1; for (size_t w = 0; w < NW; w++) { if (rs && wseg[w] != prevseg) { idx = ph; prevseg = wseg[w]; } long k = K[idx % L], s = S[wn][w]; idx++;
                        x[w] = op == 0 ? s - k : op == 1 ? s + k : op == 2 ? k - s : (s ^ k); }
                    for (int mi = 0; mi < 6; mi++) { long M = MODS[mi]; if (M == 0 && op == 3) continue;
                        auto red = [&](long v) { return M ? ((v % M) + M) % M : v; };
                        char d[200]; std::snprintf(d, sizeof d, "%s%s, %s, %s, phase %d, %s, mod %ld", oname.c_str(), tr ? " (as n-th primes)" : "", wn ? "index sums" : "GP sums", rs ? "restart per segment" : "continuous", ph, OPN[op], M);
                        if (M == 29) { double sc = 0; int A = 0, Bq = 0, D = 0, m = 0; for (size_t w = 0; w < NW; w++) { int r = red(x[w]); sc += lm.lp(m, A, Bq, D, r); A = Bq; Bq = D; D = r; if (m < 3) m++; } sc /= NW; if (sc > B[0].sc) B[0] = {sc, d}; }
                        if (M == 26) { double h[26] = {}; for (size_t w = 0; w < NW; w++) h[red(x[w])]++; double ic = 0; for (double c : h) ic += c * (c - 1); ic = ic / ((double)NW * (NW - 1)) * 26; if (ic > B[1].sc) B[1] = {ic, d}; }
                        if (M == 256) { double ok = 0; for (size_t w = 0; w < NW; w++) { long b = red(x[w]); ok += std::isalpha((int)b) || b == ' '; } ok /= NW; if (ok > B[2].sc) B[2] = {ok, d}; }
                        if (M == 0 || M == 1033 || M == 3301) { double ll = 0; for (size_t w = 0; w < NW; w++) { long v = red(x[w]); ll += (v >= 0 && v < 4000) ? LW[wn][v] : -20; } ll /= NW; if (ll > B[3].sc) B[3] = {ll, d}; } } } } } };
    std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back(worker); for (auto& t : th) t.join();
    // baseline: true word numbers themselves under scorer W (what plaintext-like numbers would score) and English
    const char* SN[NSC] = {"R  mod 29 as runes, 4-gram", "L  mod 26 as letters, IoC x26", "A  mod 256, share letters/space", "W  as English word numbers, loglik/word"};
    for (int s = 0; s < NSC; s++) { std::printf("%s\n", SN[s]); double minp = 1; std::string mind;
        for (size_t i = 0; i < NREAL; i++) { size_t L = orders[i].second.size(); std::vector<double> nb; for (size_t j = NREAL; j < orders.size(); j++) if (orders[j].second.size() == L) nb.push_back(best[j][s].sc);
            std::sort(nb.begin(), nb.end()); int ge = 0; for (double v : nb) ge += v >= best[i][s].sc; double p = (ge + 1.0) / (nb.size() + 1); if (p < minp) { minp = p; char b[400]; std::snprintf(b, sizeof b, "%.4f (null of length-%zu keys: median %.4f, max %.4f) [%s]", best[i][s].sc, L, nb[nb.size() / 2], nb.back(), best[i][s].desc.c_str()); mind = b; } }
        std::printf("   most unusual square-derived order: p %.4f before correction for %zu orders (p x %zu = %.3f)\n   %s\n", minp, NREAL, NREAL, std::min(1.0, minp * NREAL), mind.c_str()); }
    { double ll = 0; auto EW = english_words(EN, 20000); for (size_t i = 10000; i < 12928; i++) { long g = 0; for (int r : EW[i]) g += GP[r]; ll += g < 4000 ? LW[0][g] : -20; } std::printf("\nreference: real English word numbers score W = %.3f/word;", ll / 2928);
      double l2 = 0; for (size_t w = 0; w < NW; w++) l2 += S[0][w] < 4000 ? LW[0][S[0][w]] : -20; std::printf(" the unsolved words' own numbers (no key) %.3f/word\n", l2 / NW); }
    std::printf("%zu square-derived orders x 2 value forms x 2 word-number forms x 2 restarts x phases x 4 ops x 6 moduli\n", NREAL);
}
