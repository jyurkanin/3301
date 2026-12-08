// Anatomy of the surviving doublets (attempts DBL3). The doublet rule suppresses c[i+1] = c[i] to ~0.19x; how it does so is open.
//  (1) which runes double: histogram of doubled runes, chi2 vs the pages' rune frequencies (exact-ish p by multinomial simulation)
//  (2) where the suppressed mass goes: step d = c[i+1] - c[i] histogram over all adjacent pairs, per-bin z vs the null
//      (uniform + spend-repair redraw, i.e. mass spread evenly); a +1 or -1 "fix" or a redraw-to-neighbour would pile up at d = +-1
//  (3) gaps between consecutive doublets (in runes): dispersion and the share of short gaps vs geometric (clustered = a hidden state)
//  (4) what surrounds a doublet: steps into and out of it (d[i-1], d[i+1]) vs all steps; triples c[i-1] = c[i+1] around a doublet
//  (5) doublet rate over stream position (deciles) and per segment
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(777);
int main() { Corpus C(TR); std::vector<std::vector<int>> S; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); S.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    auto md = [](int x) { return ((x % 29) + 29) % 29; }; double N = 0; std::vector<double> f(29, 0); for (auto& v : S) for (int x : v) { f[x]++; N++; }
    // (1)
    std::vector<double> hd(29, 0); int nd = 0; std::vector<long> dpos; long g = 0; for (auto& v : S) { for (size_t i = 0; i + 1 < v.size(); i++) if (v[i] == v[i + 1]) { hd[v[i]]++; nd++; dpos.push_back(g + i); } g += v.size() + 1000; }
    auto chi = [&](const std::vector<double>& h, int n) { double c = 0; for (int x = 0; x < 29; x++) { double e = n * f[x] / N; c += (h[x] - e) * (h[x] - e) / e; } return c; };
    double c1 = chi(hd, nd); int ge = 0; std::discrete_distribution<int> F(f.begin(), f.end()); for (int t = 0; t < 20000; t++) { std::vector<double> h(29, 0); for (int k = 0; k < nd; k++) h[F(rng)]++; ge += chi(h, nd) >= c1; }
    std::printf("(1) %d doublets; doubled runes:", nd); for (int x = 0; x < 29; x++) if (hd[x]) std::printf(" %s%.0f", LAT[x], hd[x]); std::printf("\n    chi2 vs rune frequencies %.1f (28 df), p %.3f\n", c1, (ge + 1.0) / 20001);
    // (2) step histogram vs null sims: uniform runes, doublet redrawn w.p. 0.81 (spend-repair = fresh uniform)
    std::vector<double> hs(29, 0); double ns = 0; for (auto& v : S) for (size_t i = 0; i + 1 < v.size(); i++) { hs[md(v[i + 1] - v[i])]++; ns++; }
    const int NR = 300; std::vector<double> m(29, 0), q(29, 0); std::uniform_int_distribution<int> R(0, 28); std::uniform_real_distribution<double> U(0, 1);
    for (int r = 0; r < NR; r++) { std::vector<double> h(29, 0); for (auto& v : S) { int prev = -1; for (size_t i = 0; i < v.size(); i++) { int x = R(rng); if (x == prev && U(rng) < 0.81) x = R(rng); if (prev >= 0) h[md(x - prev)]++; prev = x; } } for (int d = 0; d < 29; d++) { m[d] += h[d] / NR; q[d] += h[d] * h[d] / NR; } }
    std::printf("\n(2) step d = c[i+1]-c[i], observed (z vs uniform + 0.81 redraw):\n   "); double cs = 0; for (int d = 0; d < 29; d++) { double z = (hs[d] - m[d]) / std::sqrt(q[d] - m[d] * m[d]); if (d) cs += z * z; std::printf(" %d:%.0f(%+.1f)", d, hs[d], z); if (d % 10 == 9) std::printf("\n   "); } std::printf("\n    sum z^2 over d = 1..28: %.1f (28 df)\n", cs);
    // (3) gaps
    std::vector<double> gaps; for (size_t k = 1; k < dpos.size(); k++) { long gg = dpos[k] - dpos[k - 1]; if (gg < 900) gaps.push_back(gg); } double gm = 0; for (double x : gaps) gm += x; gm /= gaps.size(); double gv = 0; for (double x : gaps) gv += (x - gm) * (x - gm); gv /= gaps.size();
    int sh = 0; for (double x : gaps) sh += x <= 20; double pr = 1 - std::pow(1 - 1 / gm, 20);
    std::printf("\n(3) gaps between doublets: n %zu mean %.1f, CV %.2f (geometric ~%.2f), gaps <= 20: %d vs %.1f expected\n", gaps.size(), gm, std::sqrt(gv) / gm, std::sqrt(1 - 1 / gm), sh, pr * gaps.size());
    // (4)
    std::vector<double> hin(29, 0), hout(29, 0); int tri = 0, ntri = 0; for (auto& v : S) for (size_t i = 1; i + 2 < v.size(); i++) if (v[i] == v[i + 1]) { hin[md(v[i] - v[i - 1])]++; hout[md(v[i + 2] - v[i + 1])]++; ntri++; tri += v[i - 1] == v[i + 2]; }
    auto chs = [&](const std::vector<double>& h, int n) { double c = 0; for (int d = 0; d < 29; d++) { double e = n * hs[d] / ns; c += (h[d] - e) * (h[d] - e) / e; } return c; };
    std::printf("\n(4) steps into / out of a doublet vs all steps: chi2 %.1f / %.1f (28 df); into-step 0 (triplet): %.0f, out-step 0: %.0f; c[i-1] = c[i+2]: %d of %d (1/29 -> %.1f)\n", chs(hin, ntri), chs(hout, ntri), hin[0], hout[0], tri, ntri, ntri / 29.0);
    // (5)
    std::printf("\n(5) doublet rate per segment:"); for (size_t k = 0; k < S.size(); k++) { int d = 0; for (size_t i = 0; i + 1 < S[k].size(); i++) d += S[k][i] == S[k][i + 1]; std::printf(" %.4f", d / (double)(S[k].size() - 1)); }
    std::vector<int> all; for (auto& v : S) { all.insert(all.end(), v.begin(), v.end()); all.push_back(-1); } std::printf("\n    by stream decile:"); for (int k = 0; k < 10; k++) { size_t a = all.size() * k / 10, b = all.size() * (k + 1) / 10; int d = 0, n = 0; for (size_t i = a; i + 1 < b; i++) if (all[i] >= 0 && all[i + 1] >= 0) { d += all[i] == all[i + 1]; n++; } std::printf(" %.4f", d / (double)n); } std::printf("\n"); }
