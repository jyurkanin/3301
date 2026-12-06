// Key-blind test of the per-word period-5 key: if runes j and j+5 of a word share a key value (c = p + k),
// their difference c[j+5]-c[j] = p[j+5]-p[j] follows the English distribution of lag-5 within-word letter
// differences (negated for c = k - p or Atbash). LLR of observed differences (English-diff vs uniform), both signs,
// vs 2000 shuffles keeping word lengths; with a planted per-word period-5 cipher of the same size as calibration.
// Also reports the LLR with the zero bin removed (is there signal beyond the coincidence excess?).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double LD[N];
static void stat(const std::vector<std::vector<int>>& W, int sg, bool nozero, double& out) {
    double s = 0; for (auto& w : W) for (size_t i = 0; i + 5 < w.size(); i++) { int d = (((w[i + 5] - w[i]) * sg) % N + N) % N; if (nozero && d == 0) continue; s += LD[d]; } out = s; }
int main() {
    auto EW = english_words(EN, 200000); std::vector<double> h(N, 1.0); double t = N;
    for (auto& w : EW) for (size_t i = 0; i + 5 < w.size(); i++) { h[((w[i + 5] - w[i]) % N + N) % N]++; t++; }
    for (int d = 0; d < N; d++) LD[d] = std::log(h[d] / t * N);
    std::printf("English lag-5 diff distribution: P(0)=%.4f, max over d!=0 %.4f, min %.4f\n", h[0] / t, *std::max_element(h.begin() + 1, h.end()) / t, *std::min_element(h.begin() + 1, h.end()) / t);
    Corpus C(TR); std::vector<std::vector<int>> W; std::vector<int> all;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); all.push_back(C.runes[i]); } }
    std::mt19937 rng(3);
    auto reshape = [&](const std::vector<int>& v) { std::vector<std::vector<int>> R; size_t k = 0; for (auto& w : W) { R.push_back(std::vector<int>(v.begin() + k, v.begin() + k + w.size())); k += w.size(); } return R; };
    // planted: English words with matching lengths where possible -> just take English words of the same lengths in order
    std::vector<std::vector<int>> P; { size_t e = 5000; for (auto& w : W) { while (e < EW.size() && EW[e].size() != w.size()) e++; if (e >= EW.size()) e = 5000; auto x = EW[e++]; int K[5]; for (auto& k : K) k = rng() % N; for (size_t i = 0; i < x.size(); i++) x[i] = (x[i] + K[i % 5]) % N; P.push_back(x); } }
    for (int nz = 0; nz < 2; nz++) for (int sg : {1, -1}) {
        double obs, pl; stat(W, sg, nz, obs); stat(P, sg, nz, pl); std::vector<double> nul;
        for (int r = 0; r < 2000; r++) { auto sh = all; std::shuffle(sh.begin(), sh.end(), rng); double v; stat(reshape(sh), sg, nz, v); nul.push_back(v); }
        double m = 0, sd = 0; for (double v : nul) m += v; m /= nul.size(); for (double v : nul) sd += (v - m) * (v - m); sd = std::sqrt(sd / nul.size());
        int ge = 0; for (double v : nul) ge += v >= obs;
        std::printf("%s sign %+d: unsolved LLR %.1f (z %.2f, p %.4f)   planted LLR %.1f (z %.2f)\n", nz ? "zero bin removed" : "all differences ", sg, obs, (obs - m) / sd, (ge + 1.0) / 2001, pl, (pl - m) / sd);
    }
}
