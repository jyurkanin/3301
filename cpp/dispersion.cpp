// Local balance of rune counts (attempts DSP1). An iid key makes each rune's count in a window multinomial; a deck-style key (blocks that
// are permutations) or a balanced generator can make the cipher's local counts under-dispersed, a clumpy one over-dispersed. Statistic per
// window size w: sum over runes and non-overlapping windows (within segments) of (count - expected)^2 / expected, divided by its null
// mean, i.e. a dispersion index (1 = random). Null: uniform runes with the doublet rule (q 0.81), same segment lengths, 400x. Plant: English
// through a key that is a fresh permutation of 0..28 every 29 runes, with 9% fillers.
#include <cmath>
#include <cstdio>
#include <numeric>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double chi(const std::vector<std::vector<int>>& S, int w) { double t = 0; for (auto& s : S) for (size_t a = 0; a + w <= s.size(); a += w) { int h[29] = {0}; for (int i = 0; i < w; i++) h[s[a + i]]++; double e = w / 29.0; for (int r = 0; r < 29; r++) t += (h[r] - e) * (h[r] - e) / e; } return t; }
int main() { Corpus C(TR); std::vector<std::vector<int>> S; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); S.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    std::mt19937 rng(41); std::uniform_real_distribution<double> u(0, 1); const std::vector<int> WS = {5, 10, 29, 58, 100, 290, 1000};
    auto gen = [&] { std::vector<std::vector<int>> N; for (auto& s : S) { std::vector<int> v(s.size()); int prev = -1; for (auto& x : v) { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; prev = x; } N.push_back(v); } return N; };
    std::vector<double> m(WS.size(), 0), s2(WS.size(), 0); const int NS = 400; for (int t = 0; t < NS; t++) { auto N = gen(); for (size_t k = 0; k < WS.size(); k++) { double x = chi(N, WS[k]); m[k] += x / NS; s2[k] += x * x / NS; } }
    auto E = english({"/home/justin/code/3301/data/english/walden.txt"}, 200000); std::vector<std::vector<int>> P; size_t o = 9000; for (auto& s : S) { std::vector<int> v; std::vector<int> perm(29); int pos = 29; while (v.size() < s.size()) { if (u(rng) < 0.09) { v.push_back(rng() % 29); continue; } if (pos == 29) { std::iota(perm.begin(), perm.end(), 0); std::shuffle(perm.begin(), perm.end(), rng); pos = 0; } v.push_back((E[o++] + perm[pos++]) % 29); } P.push_back(v); }
    std::vector<std::vector<int>> Q; o = 9000; for (auto& s : S) { std::vector<int> v; while (v.size() < s.size()) { if (u(rng) < 0.09) { v.push_back(rng() % 29); continue; } v.push_back((E[o++] + rng() % 29) % 29); } Q.push_back(v); }
    std::printf("window  pages D   null D (sd)    z      plant (permutation-block key) D   sanity (iid key, no doublet rule) D\n");
    for (size_t k = 0; k < WS.size(); k++) { double sd = std::sqrt(s2[k] - m[k] * m[k]), x = chi(S, WS[k]); std::printf("%6d  %.4f   1 (%.4f)   %+5.1f   %.4f                          %.4f\n", WS[k], x / m[k], sd / m[k], (x - m[k]) / sd, chi(P, WS[k]) / m[k], chi(Q, WS[k]) / m[k]); } }
