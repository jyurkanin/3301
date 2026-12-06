// Do the unsolved segments share one cipher? (attempts SEG2). Per segment: doublet rate, unigram IoC, within-word lag-5 equal rate, lag-6 law
// c[i+6] = 24 - 2c[i] rate (within words), mean word length, share of 2-rune words. Heterogeneity across the 8 segments: for rates, a
// chi-square of the 8 counts against the pooled rate (binomial); for IoC and word length, the same statistic against a permutation null
// (runes / words reassigned to segments at random, 2,000x), with the p of the observed spread.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Sig { double n1 = 0, d1 = 0, n5 = 0, e5 = 0, n6 = 0, e6 = 0, ioc = 0, wl = 0, w2 = 0, nw = 0; };
static Sig sig(const std::vector<int>& r, const std::vector<int>& w) { Sig s; double h[29] = {0}; for (int x : r) h[x]++; double t = 0; for (double c : h) t += c * (c - 1); s.ioc = t / ((double)r.size() * (r.size() - 1)) * 29;
    for (size_t i = 0; i < r.size(); i++) { if (i + 1 < r.size()) { s.n1++; s.d1 += r[i] == r[i + 1]; } if (i + 5 < r.size() && w[i] == w[i + 5]) { s.n5++; s.e5 += r[i] == r[i + 5]; } if (i + 6 < r.size() && w[i] == w[i + 6]) { s.n6++; s.e6 += r[i + 6] == ((24 - 2 * r[i]) % 29 + 29) % 29; } }
    size_t st = 0; for (size_t i = 1; i <= r.size(); i++) if (i == r.size() || w[i] != w[i - 1]) { double L = i - st; s.wl += L; s.w2 += L == 2; s.nw++; st = i; } return s; }
int main() { Corpus C(TR); std::vector<std::vector<int>> R, W; std::vector<int> ids = {7, 8, 9, 11, 12, 13, 14, 15}; for (int s : ids) { auto [a, b] = C.seg_range(s); R.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); W.push_back(std::vector<int>(C.word.begin() + a, C.word.begin() + b)); }
    std::vector<Sig> S; for (size_t k = 0; k < R.size(); k++) S.push_back(sig(R[k], W[k]));
    std::printf("seg  runes  doublet/1000  IoC     lag5 eq/1000  lag6 law/1000  words  mean len  2-rune %%\n");
    for (size_t k = 0; k < S.size(); k++) { auto& s = S[k]; std::printf("%3d  %5zu  %5.1f (%2.0f)    %.4f  %5.1f (%3.0f)    %5.1f (%3.0f)     %4.0f   %.3f     %.1f\n", ids[k], R[k].size(), 1000 * s.d1 / s.n1, s.d1, s.ioc, 1000 * s.e5 / s.n5, s.e5, 1000 * s.e6 / s.n6, s.e6, s.nw, s.wl / s.nw, 100 * s.w2 / s.nw); }
    auto chi = [&](auto get) { double D = 0, N = 0; for (auto& s : S) { auto [d, n] = get(s); D += d; N += n; } double p = D / N, c = 0; for (auto& s : S) { auto [d, n] = get(s); double e = n * p; c += (d - e) * (d - e) / (e * (1 - p)); } return c; };
    auto pchi = [](double x, int k) { /* upper tail chi2 with k df via series */ double s = 0, t = std::exp(-x / 2) * std::pow(x / 2, k / 2.0) / std::tgamma(k / 2.0 + 1); for (int j = 0; j < 400; j++) { s += t; t *= (x / 2) / (k / 2.0 + j + 1); } return 1 - s; };
    double c1 = chi([](const Sig& s) { return std::make_pair(s.d1, s.n1); }), c5 = chi([](const Sig& s) { return std::make_pair(s.e5, s.n5); }), c6 = chi([](const Sig& s) { return std::make_pair(s.e6, s.n6); }), c2 = chi([](const Sig& s) { return std::make_pair(s.w2, s.nw); });
    std::printf("\nheterogeneity across 8 segments (chi2, 7 df): doublets %.1f (p %.3f), lag-5 echo %.1f (p %.3f), lag-6 law %.1f (p %.3f), 2-rune share %.1f (p %.3f)\n", c1, pchi(c1, 7), c5, pchi(c5, 7), c6, pchi(c6, 7), c2, pchi(c2, 7));
    // permutation tests for IoC spread and mean word length spread
    std::vector<int> allR, allL; for (auto& r : R) allR.insert(allR.end(), r.begin(), r.end()); for (auto& s : S) (void)s; for (size_t k = 0; k < R.size(); k++) { size_t st = 0; for (size_t i = 1; i <= R[k].size(); i++) if (i == R[k].size() || W[k][i] != W[k][i - 1]) { allL.push_back(i - st); st = i; } }
    auto spreadI = [&](const std::vector<int>& v) { double m = 0, s2 = 0; size_t o = 0; for (auto& r : R) { double h[29] = {0}; for (size_t i = 0; i < r.size(); i++) h[v[o + i]]++; double t = 0; for (double c : h) t += c * (c - 1); double x = t / ((double)r.size() * (r.size() - 1)) * 29; m += x * r.size(); s2 += x * x * r.size(); o += r.size(); } m /= v.size(); return s2 / v.size() - m * m; };
    auto spreadL = [&](const std::vector<int>& v) { double m = 0, s2 = 0; size_t o = 0; for (auto& s : S) { double x = 0; for (size_t i = 0; i < s.nw; i++) x += v[o + i]; x /= s.nw; m += x * s.nw; s2 += x * x * s.nw; o += s.nw; } m /= v.size(); return s2 / v.size() - m * m; };
    std::mt19937 rng(43); double oI = spreadI(allR), oL = spreadL(allL); int gI = 0, gL = 0; auto vr = allR; auto vl = allL; for (int t = 0; t < 2000; t++) { std::shuffle(vr.begin(), vr.end(), rng); std::shuffle(vl.begin(), vl.end(), rng); gI += spreadI(vr) >= oI; gL += spreadL(vl) >= oL; }
    std::printf("IoC spread across segments: permutation p %.3f; mean word length spread: permutation p %.4f\n", (gI + 1.0) / 2001, (gL + 1.0) / 2001); }
