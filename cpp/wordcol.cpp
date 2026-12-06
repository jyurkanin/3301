// Key restarting at every word, key-blind (attempts WC1). R1 tested word restarts with known streams only. If rune j of every word uses the same
// key value K[j] (any K: a Vigenere key restarted per word), the cipher runes at word position j are shifted English (IoC ~1.77); if each word
// also has its own shift (k_w + K[j]), the within-word differences c[j+1]-c[j] at position j are shifted English differences. Per position
// j = 0..7 (counted from the word start, and separately from the word end): IoC of c and of the difference, all unsolved words. Null: random
// runes with the repair in the same word layout, 400x. Calibration: English (Walden) in the pages' layout under a word-restarted random key
// (with and without per-word shifts), fillers in 40% of words.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double ioc(const double* h) { double n = 0, t = 0; for (int i = 0; i < 29; i++) { n += h[i]; t += h[i] * (h[i] - 1); } return n > 1 ? 29 * t / (n * (n - 1)) : 1; }
// out[0..7] position IoC from start, [8..15] from end, [16..23] diff IoC from start, [24..31] diff from end
static std::vector<double> profile(const std::vector<std::vector<int>>& W) { double h[32][29] = {{0}};
    for (auto& w : W) { int L = w.size(); for (int j = 0; j < L && j < 8; j++) { h[j][w[j]]++; h[8 + j][w[L - 1 - j]]++; }
        for (int j = 0; j + 1 < L && j < 8; j++) { h[16 + j][((w[j + 1] - w[j]) % 29 + 29) % 29]++; h[24 + j][((w[L - 1 - j] - w[L - 2 - j]) % 29 + 29) % 29]++; } }
    std::vector<double> o(32); for (int k = 0; k < 32; k++) o[k] = ioc(h[k]); return o; }
int main() { Corpus C(TR); std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { W.push_back(cur); cur.clear(); } cur.push_back(C.runes[i]); } W.push_back(cur); }
    std::vector<int> lens; for (auto& w : W) lens.push_back(w.size()); auto real = profile(W);
    std::mt19937 rng(23); std::uniform_real_distribution<double> u(0, 1); std::vector<std::vector<double>> nul;
    for (int r = 0; r < 400; r++) { std::vector<std::vector<int>> S; int prev = -1; for (int L : lens) { std::vector<int> w; for (int j = 0; j < L; j++) { int x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; w.push_back(x); prev = x; } S.push_back(w); } nul.push_back(profile(S)); }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"});
    auto plant = [&](bool pershift) { std::vector<std::vector<int>> S; int K[40]; for (auto& k : K) k = rng() % 29; size_t wi = 5000 + rng() % 40000; int prev = -1;
        for (int L : lens) { (void)L; auto& pw = EW[wi++]; int Lw = pw.size(), sh = pershift ? rng() % 29 : 0; int fs = (Lw >= 2 && u(rng) < 0.4) ? (int)(rng() % (Lw + 1)) : -1; std::vector<int> w; int j = 0;
            for (int i = 0; i <= Lw; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); w.push_back(x); prev = x; } if (i == Lw) break; int x = (pw[i] + K[j] + sh) % 29; if (x == prev && u(rng) < 0.81) { j++; x = (pw[i] + K[j] + sh) % 29; } j++; w.push_back(x); prev = x; }
            S.push_back(w); } return profile(S); };
    auto P0 = plant(false), P1 = plant(true);
    const char* RN[4] = {"rune at position j from start", "rune at position j from end", "difference at j from start", "difference at j from end"};
    double maxz = 0; for (int g = 0; g < 4; g++) { std::printf("%s:\n  j  pages   null mean+-sd    z    | plant: restart  restart+per-word shift\n", RN[g]);
        for (int j = 0; j < 8; j++) { int k = g * 8 + j; double m = 0, s = 0; for (auto& v : nul) m += v[k]; m /= nul.size(); for (auto& v : nul) s += (v[k] - m) * (v[k] - m); s = std::sqrt(s / nul.size()); double z = (real[k] - m) / s; maxz = std::max(maxz, std::fabs(z));
            std::printf("  %d  %.4f  %.4f+-%.4f  %+5.1f  |  %.4f   %.4f\n", j, real[k], m, s, z, P0[k], P1[k]); } }
    std::printf("max |z| over the 32 cells: %.2f (Bonferroni 5%% for 32 cells: 3.0)\n", maxz); }
// (appended, WC1b) the one outlier cell, position 7 from the end (words of >= 8 runes): exact empirical p from 100,000 layout-matched nulls
// and which runes carry the excess.
struct WC1b { WC1b() { Corpus C(TR); std::vector<int> col, L8; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { int L = i - st; if (L >= 8) { col.push_back(C.runes[i - 8]); L8.push_back(L); } st = i; } }
    double h[29] = {0}; for (int x : col) h[x]++; double obs = ioc(h); std::mt19937 rng(99); int ge = 0, NS = 100000; for (int r = 0; r < NS; r++) { double g[29] = {0}; for (size_t i = 0; i < col.size(); i++) g[rng() % 29]++; ge += ioc(g) >= obs; }
    std::printf("\nWC1b: position 7 from end: %zu words (length >= 8), IoC %.4f; share of 100,000 uniform nulls >= it: %.5f (x32 cells: %.3f)\n  counts:", col.size(), obs, ge / (double)NS, 32.0 * ge / NS);
    for (int r = 0; r < 29; r++) std::printf(" %s%d", LAT[r], (int)h[r]); std::printf("\n"); } } wc1b_run;
