// Autokey through an arbitrary table (attempts TA1). LAG1 covered c = sigma(p) +- c_{i-d} (linear). (a) Ciphertext form c_i = p_i + T(c_{i-d}),
// any T: given c_{i-d} = a, c_i is English shifted by T(a), so the lag-d pair IoC (x 29^2) is English-like whatever T. Scan d = 1..60 on the
// concatenated unsolved text; null = uniform runes with the doublet rule (q 0.81), 200x; plants with 9% uniform fillers. (b) Plaintext form
// c_i = p_i + T(p_{i-d}): simulate 200 random tables (d = 1, 2, 5) and report unigram IoC and the max lag-pair IoC (d' = 1..10) vs the pages.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double pioc(const std::vector<int>& c, int d) { static long h[841]; std::fill(h, h + 841, 0); long n = 0; for (size_t i = d; i < c.size(); i++) { h[c[i - d] * 29 + c[i]]++; n++; } double s = 0; for (long x : h) s += (double)x * (x - 1); return s / ((double)n * (n - 1)) * 841; }
static double uioc(const std::vector<int>& c) { double h[29] = {0}; for (int x : c) h[x]++; double s = 0; for (double x : h) s += x * (x - 1); return s / ((double)c.size() * (c.size() - 1)) * 29; }
int main() { Corpus C(TR); std::vector<int> R; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); R.insert(R.end(), C.runes.begin() + a, C.runes.begin() + b); }
    const int D = 60; std::mt19937 rng(17); std::uniform_real_distribution<double> u(0, 1); std::vector<double> m(D + 1, 0), s2(D + 1, 0); double nmax = 0; std::vector<double> nmx;
    for (int t = 0; t < 200; t++) { std::vector<int> v(R.size()); int prev = -1; for (auto& x : v) { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; prev = x; } for (int d = 1; d <= D; d++) { double x = pioc(v, d); m[d] += x / 200; s2[d] += x * x / 200; } }
    for (int t = 0; t < 200; t++) { std::vector<int> v(R.size()); int prev = -1; for (auto& x : v) { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; prev = x; } double mz = -9; for (int d = 2; d <= D; d++) mz = std::max(mz, (pioc(v, d) - m[d]) / std::sqrt(s2[d] - m[d] * m[d])); nmx.push_back(mz); }
    std::sort(nmx.begin(), nmx.end()); std::printf("(a) lag-d pair IoC, pages vs doublet-rule null; null max z over d=2..60: median %.2f, 95%% %.2f\n", nmx[100], nmx[190]);
    std::vector<std::pair<double, int>> zs; for (int d = 1; d <= D; d++) { double sd = std::sqrt(s2[d] - m[d] * m[d]), x = pioc(R, d); zs.push_back({(x - m[d]) / sd, d}); if (d <= 6) std::printf("  d=%d pages %.4f null %.4f +- %.4f z %+.1f\n", d, x, m[d], sd, (x - m[d]) / sd); }
    std::sort(zs.rbegin(), zs.rend()); std::printf("  top z: "); for (int k = 0; k < 5; k++) std::printf(" d=%d %+.1f", zs[k].second, zs[k].first); std::printf("\n");
    auto E = english({"/home/justin/code/3301/data/english/walden.txt"}, 400000);
    for (int d : {1, 7, 40}) { std::vector<int> T(29); for (auto& x : T) x = rng() % 29; std::vector<int> c; for (size_t i = 0; c.size() < R.size(); i++) { if (u(rng) < 0.09) { c.push_back(rng() % 29); continue; } int a = c.size() >= (size_t)d ? c[c.size() - d] : 0; c.push_back((E[3000 + i] + T[a]) % 29); } std::printf("  plant (a) d=%d: pair IoC at d %.3f (null %.3f)\n", d, pioc(c, d), m[d]); }
    double pu = uioc(R), pmax = 0; for (int d = 1; d <= 10; d++) pmax = std::max(pmax, pioc(R, d)); std::printf("(b) plaintext tableau autokey; pages unigram IoC %.4f, max pair IoC d'=1..10 %.4f\n", pu, pmax);
    for (int d : {1, 2, 5}) { double su = 0, mnu = 9, sp = 0, mnp = 9; int below = 0; for (int t = 0; t < 200; t++) { std::vector<int> T(29); for (auto& x : T) x = rng() % 29; size_t o = rng() % 300000; std::vector<int> c; for (size_t i = o; c.size() < R.size(); i++) c.push_back((E[i] + T[E[i - d]]) % 29);
            double x = uioc(c), y = 0; for (int dd = 1; dd <= 10; dd++) y = std::max(y, pioc(c, dd)); su += x; sp += y; mnu = std::min(mnu, x); mnp = std::min(mnp, y); below += x <= pu; }
        std::printf("  d=%d: unigram IoC mean %.4f min %.4f (%d/200 <= pages); max pair IoC mean %.3f min %.3f\n", d, su / 200, mnu, below, sp / 200, mnp); } }
