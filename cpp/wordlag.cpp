// Community claim: inside a word, runes 5 apart coincide at ~4.9% vs 1/29 = 3.45%.
// Coincidence rate for pairs (i, i+d) inside the same word, d = 1..10, unsolved segments.
// Null: shuffle runes within each word (keeps word lengths and per-word rune sets... no: full shuffle across the text,
// keeping word lengths), 2000 times; report z and empirical p, plus a look-elsewhere note over the 10 lags.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    Corpus C(TR);
    std::vector<std::vector<int>> W; std::vector<int> all;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); all.push_back(C.runes[i]); } }
    auto count = [&](const std::vector<std::vector<int>>& ws, int d, long& n) { long c = 0; n = 0; for (auto& w : ws) for (size_t i = 0; i + d < w.size(); i++) { n++; c += w[i] == w[i + d]; } return c; };
    std::mt19937 rng(9); const int T = 2000;
    std::vector<std::vector<double>> null(11);
    for (int t = 0; t < T; t++) { auto sh = all; std::shuffle(sh.begin(), sh.end(), rng); std::vector<std::vector<int>> R; size_t k = 0; for (auto& w : W) { R.push_back(std::vector<int>(sh.begin() + k, sh.begin() + k + w.size())); k += w.size(); }
        for (int d = 1; d <= 10; d++) { long n; null[d].push_back(count(R, d, n)); } }
    std::printf("lag  pairs  coincide  rate    shuffled mean  z      p(one-sided)\n");
    for (int d = 1; d <= 10; d++) { long n; long c = count(W, d, n); double m = 0, s = 0; for (double v : null[d]) m += v; m /= T; for (double v : null[d]) s += (v - m) * (v - m); s = std::sqrt(s / T);
        int ge = 0; for (double v : null[d]) ge += v >= c; std::printf("%3d  %5ld  %8ld  %.4f  %8.1f       %5.2f  %.4f\n", d, n, c, (double)c / n, m, (c - m) / s, (ge + 1.0) / (T + 1)); }
}
