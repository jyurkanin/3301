// Runs of lag-5 equalities inside words (attempts L5R1): c[i]=c[i+5], c[i+1]=c[i+6], ... Count words with a run of
// length >= 1, 2, 3; also the general version for lags 1-10 (runs >= 2). Null: runes permuted within each word
// (keeps each word's runes and length), 20,000x, and the doublet-free version (rejecting permutations that create
// adjacent doublets the word did not have... simplified: permutation null and a fresh-random-runes null).
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } }
    auto runs = [](const std::vector<std::vector<int>>& ws, int lag, int minlen) { long n = 0; for (auto& w : ws) { int r = 0, best = 0; for (int i = 0; i + lag < (int)w.size(); i++) { r = w[i] == w[i + lag] ? r + 1 : 0; best = std::max(best, r); } n += best >= minlen; } return n; };
    std::mt19937 rng(5); auto Wp = W;
    std::printf("lag  minrun  observed  perm-null mean  p(>=obs)   random-runes mean  p\n");
    for (int lag = 1; lag <= 10; lag++) for (int mr : {1, 2, 3}) { if (mr == 3 && lag != 5) continue; long o = runs(W, lag, mr); double m = 0, m2 = 0; int ge = 0, ge2 = 0; const int T = 4000;
        for (int t = 0; t < T; t++) { for (size_t k = 0; k < W.size(); k++) { Wp[k] = W[k]; std::shuffle(Wp[k].begin(), Wp[k].end(), rng); } long x = runs(Wp, lag, mr); m += x; ge += x >= o;
            for (size_t k = 0; k < W.size(); k++) for (auto& r : Wp[k]) r = rng() % 29; long y = runs(Wp, lag, mr); m2 += y; ge2 += y >= o; }
        std::printf("%3d  %6d  %8ld  %14.2f  %8.4f   %17.2f  %.4f\n", lag, mr, o, m / T, (ge + 1.0) / (T + 1), m2 / T, (ge2 + 1.0) / (T + 1)); std::fflush(stdout); }
}
