// Within-word equal pairs by rune and lag (attempts RL1). ECX1: at lag 5, S carries 11 pairs vs 2.5 expected. Is S special at every lag (a
// marker, a preferred filler) or only at lag 5 (the echo law)? For lags 1..8 and each rune r: count of word-internal pairs c[i] = c[i+d] = r.
// Null: runes shuffled across the unsolved text (word layout kept), 4,000x; per-cell p and z; also the S row against all runes.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); std::vector<int> R, W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { R.push_back(C.runes[i]); W.push_back(C.word[i]); } }
    auto count = [&](const std::vector<int>& v, int cnt[9][29]) { for (int d = 1; d <= 8; d++) for (int r = 0; r < 29; r++) cnt[d][r] = 0; for (size_t i = 0; i < v.size(); i++) for (int d = 1; d <= 8 && i + d < v.size(); d++) if (W[i] == W[i + d] && v[i] == v[i + d]) cnt[d][v[i]]++; };
    int obs[9][29]; count(R, obs); static double mean[9][29], sq[9][29]; static int ge[9][29]; std::mt19937 rng(15); auto v = R; const int NS = 4000;
    for (int k = 0; k < NS; k++) { std::shuffle(v.begin(), v.end(), rng); int c[9][29]; count(v, c); for (int d = 1; d <= 8; d++) for (int r = 0; r < 29; r++) { mean[d][r] += c[d][r]; sq[d][r] += c[d][r] * c[d][r]; ge[d][r] += c[d][r] >= obs[d][r]; } }
    std::printf("within-word equal pairs (observed / shuffle mean); cells with p <= 0.01 marked *\n lag  total(obs/exp)  S(obs/exp, p)    top cells\n");
    for (int d = 1; d <= 8; d++) { double to = 0, te = 0; std::vector<std::pair<double, int>> zs; for (int r = 0; r < 29; r++) { double m = mean[d][r] / NS, sd = std::sqrt(std::max(1e-9, sq[d][r] / NS - m * m)); to += obs[d][r]; te += m; zs.push_back({(obs[d][r] - m) / sd, r}); }
        std::sort(zs.rbegin(), zs.rend()); double ms = mean[d][15] / NS; std::printf("  %d   %4.0f/%6.1f    %3d/%4.1f p %.4f  ", d, to, te, obs[d][15], ms, (ge[d][15] + 1.0) / (NS + 1));
        for (int k = 0; k < 3; k++) { int r = zs[k].second; std::printf(" %s %d/%.1f%s", LAT[r], obs[d][r], mean[d][r] / NS, (ge[d][r] + 1.0) / (NS + 1) <= 0.01 ? "*" : ""); } std::printf("\n"); }
    int allS = 0; for (int x : R) allS += x == 15; std::printf("S is %d of %zu runes (expected %.0f)\n", allS, R.size(), R.size() / 29.0); }
// (appended, RL1b) Under the copy law the lag-5 excess should spread evenly over the 29 cipher runes (the copied rune is uniform). It doesn't
// (S, P, A). If the echo positions shared a key value K, the excess would be English lag-5 repeated letters shifted by K. Score: correlation
// over runes between the observed lag-5 excess and q(D(c, K)) for each of 6 conventions x 29 K; q = English within-word lag-5 equal-letter
// distribution. Null: the excess vector permuted over runes, 20,000x (max over conv, K each time).
struct RL1b { RL1b() { Corpus C(TR); std::vector<int> R, W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { R.push_back(C.runes[i]); W.push_back(C.word[i]); } }
    double obs[29] = {0}, mean[29] = {0}; for (size_t i = 0; i + 5 < R.size(); i++) if (W[i] == W[i + 5] && R[i] == R[i + 5]) obs[R[i]]++;
    std::mt19937 rng(16); auto v = R; for (int k = 0; k < 2000; k++) { std::shuffle(v.begin(), v.end(), rng); for (size_t i = 0; i + 5 < v.size(); i++) if (W[i] == W[i + 5] && v[i] == v[i + 5]) mean[v[i]] += 1.0 / 2000; }
    std::vector<double> ex(29); for (int r = 0; r < 29; r++) ex[r] = obs[r] - mean[r];
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}); double q[29] = {0}, nq = 0; for (auto& w : EW) for (size_t j = 0; j + 5 < w.size(); j++) if (w[j] == w[j + 5]) { q[w[j]]++; nq++; }
    for (auto& x : q) x /= nq; std::printf("\nRL1b: English within-word lag-5 repeated letters (%.0f pairs): ", nq); std::vector<std::pair<double, int>> qs; for (int r = 0; r < 29; r++) qs.push_back({q[r], r}); std::sort(qs.rbegin(), qs.rend()); for (int k = 0; k < 8; k++) std::printf(" %s %.2f", LAT[qs[k].second], qs[k].first); std::printf("\n");
    auto corr = [&](const std::vector<double>& e, int* bc, int* bk) { double best = -2; for (int cv = 0; cv < 6; cv++) for (int K = 0; K < 29; K++) { double x[29], mx = 0, me = 0; for (int c = 0; c < 29; c++) { int p = cv / 2 == 0 ? c - K : cv / 2 == 1 ? c + K : K - c; p = ((p % 29) + 29) % 29; if (cv % 2) p = 28 - p; x[c] = q[p]; mx += x[c]; me += e[c]; } mx /= 29; me /= 29;
            double s = 0, sa = 0, sb = 0; for (int c = 0; c < 29; c++) { s += (x[c] - mx) * (e[c] - me); sa += (x[c] - mx) * (x[c] - mx); sb += (e[c] - me) * (e[c] - me); } double r = s / std::sqrt(sa * sb); if (r > best) { best = r; if (bc) { *bc = cv; *bk = K; } } } return best; };
    int bc, bk; double o = corr(ex, &bc, &bk); int ge = 0; auto e2 = ex; for (int k = 0; k < 20000; k++) { std::shuffle(e2.begin(), e2.end(), rng); ge += corr(e2, nullptr, nullptr) >= o; }
    std::printf("best fixed-K fit: r = %.3f (conv %d, K %d); p (max over 174 maps, runes permuted) %.4f\n", o, bc, bk, (ge + 1.0) / 20001);
    std::printf("observed lag-5 excess by rune:"); std::vector<std::pair<double, int>> es; for (int r = 0; r < 29; r++) es.push_back({ex[r], r}); std::sort(es.rbegin(), es.rend()); for (auto [e, r] : es) std::printf(" %s%+.1f", LAT[r], e); std::printf("\n"); } } rl1b_run;
