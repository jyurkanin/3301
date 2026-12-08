// Which plaintext source best explains the unsolved word lengths, and does any need no fillers? (attempts LSRC1). Unsolved word-length
// histogram (lengths 1..14+, 2,926 words) vs each text's token-length distribution (in runes), alone and with fillers: +1 per word (p),
// Poisson(lambda), +1 on >= 2-rune words (p); grid fit by G (bins merged to expected >= 5). Calibration: G of a 2,926-word sample from a
// different part of the same book against that book's own distribution (+ the same model refit), i.e. the G a perfect source would give.
// Residuals per length for the best sources.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
const int CAP = 14;
using H = std::vector<double>;
static H addModel(const H& src, int model, double par) { H o(CAP + 1, 0); for (int L = 1; L < (int)src.size(); L++) { double pr = src[L]; if (pr == 0) continue; auto put = [&](int l, double w) { o[std::min(CAP, l)] += pr * w; };
        if (model == 0) put(L, 1); else if (model == 1) { put(L, 1 - par); put(L + 1, par); } else if (model == 2) { for (int k = 0; k < 8; k++) put(L + k, std::exp(-par) * std::pow(par, k) / std::tgamma(k + 1)); } else { double q = L >= 2 ? par : 0; put(L, 1 - q); put(L + 1, q); } } return o; }
static double G(const H& obs, const H& p, double n) { double g = 0, cE = 0, cO = 0; for (int L = 1; L <= CAP; L++) { cE += p[L] * n; cO += obs[L]; if (cE >= 5 || L == CAP) { if (cO > 0) g += 2 * cO * std::log(cO / std::max(cE, 1e-9)); g += 2 * (cE - cO); cE = cO = 0; } } return g; }
static std::pair<double, double> fit(const H& obs, const H& src, int model, double n) { if (model == 0) return {G(obs, addModel(src, 0, 0), n), 0}; double bg = 1e300, bp = 0; for (int i = 0; i <= 200; i++) { double p = model == 2 ? i / 100.0 : i / 200.0; double g = G(obs, addModel(src, model, p), n); if (g < bg) { bg = g; bp = p; } } return {bg, bp}; }
int main() { Corpus C(TR); H obs(CAP + 1, 0); double n = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { obs[std::min(CAP, i - st)]++; n++; st = i; } }
    std::vector<std::pair<std::string, std::string>> books = {{"walden.txt", "Walden"}, {"meditations.txt", "Meditations"}, {"pg2944.body", "Emerson Essays"}, {"pg1998.body", "Zarathustra"}, {"pg58585.body", "The Prophet"}, {"pg216.body", "Tao Te Ching"}, {"pg131.body", "Pilgrim's Progress"}, {"pg10.body", "KJV Old Testament"}, {"pg45315.body", "Marriage Heaven&Hell"}, {"pg1004.body", "Divine Comedy"}, {"pg26.body", "Paradise Lost"}, {"pg1322.body", "Leaves of Grass"}, {"pg2383.body", "Canterbury Tales"}, {"pg1934.body", "Songs Innocence"}};
    struct R { std::string nm; double mean; double g[4], p[4]; double cal; H src; }; std::vector<R> res; std::mt19937 rng(3);
    auto hist = [](const std::vector<std::vector<int>>& W, size_t a, size_t b) { H h(40, 0); double t = 0; for (size_t i = a; i < b && i < W.size(); i++) { h[std::min<int>(W[i].size(), 39)]++; t++; } for (auto& x : h) x /= t; return h; };
    for (auto& [f, nm] : books) { std::string p = std::string(f.find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; auto W = english_words({p}); if (W.size() < 10000) continue; size_t half = W.size() / 2; H src = hist(W, 2000, half);
        R r; r.nm = nm; r.src = src; r.mean = 0; for (int L = 1; L < 40; L++) r.mean += L * src[L]; for (int m = 0; m < 4; m++) { auto [g, pp] = fit(obs, src, m, n); r.g[m] = g; r.p[m] = pp; }
        // calibration: 2,926 words from the other half, best model refit (mean over 20 draws)
        double cal = 0; for (int t = 0; t < 20; t++) { H o(CAP + 1, 0); size_t st = half + rng() % (W.size() - half - 3000); for (size_t i = st; i < st + (size_t)n; i++) o[std::min<int>(W[i].size(), CAP)]++; cal += fit(o, src, 0, n).first / 20; } r.cal = cal; res.push_back(r); }
    // solved LP plaintext as a source (small: 743 words)
    { auto PL = stream("lp_plain", 2977); std::vector<std::vector<int>> W; size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { W.push_back(std::vector<int>(i - st)); st = i; } k += b - a; }
        R r; r.nm = "Cicada solved LP (743 w)"; r.src = hist(W, 0, W.size()); r.mean = 0; for (int L = 1; L < 40; L++) r.mean += L * r.src[L]; for (int m = 0; m < 4; m++) { auto [g, pp] = fit(obs, r.src, m, n); r.g[m] = g; r.p[m] = pp; } r.cal = -1; res.push_back(r); }
    std::sort(res.begin(), res.end(), [](const R& a, const R& b) { return std::min({a.g[1], a.g[2], a.g[3]}) < std::min({b.g[1], b.g[2], b.g[3]}); });
    std::printf("unsolved mean word length %.2f; G (lower = better; ~11 df); cal = G of the book's own held-out 2,926 words vs itself (no fillers)\n", [&] { double m = 0; for (int L = 1; L <= CAP; L++) m += L * obs[L] / n; return m; }());
    std::printf("  %-26s %5s | %-9s | %-16s | %-16s | %-16s | %5s\n", "source", "mean", "no filler", "+1 per word p", "Poisson lambda", "+1 on >=2 p", "cal");
    for (auto& r : res) std::printf("  %-26s %5.2f | %9.1f | %7.1f (p %.3f) | %7.1f (l %.2f) | %7.1f (p %.3f) | %5.1f\n", r.nm.c_str(), r.mean, r.g[0], r.g[1], r.p[1], r.g[2], r.p[2], r.g[3], r.p[3], r.cal);
    std::printf("\nresiduals (obs - fit)/sqrt(fit) for the 3 best sources (best of the 3 filler models):\n  length:"); for (int L = 1; L <= CAP; L++) std::printf(" %5d", L); std::printf("\n  unsolved%%:"); for (int L = 1; L <= CAP; L++) std::printf(" %5.1f", 100 * obs[L] / n); std::printf("\n");
    for (int k = 0; k < 3; k++) { auto& r = res[k]; int m = r.g[1] <= r.g[2] && r.g[1] <= r.g[3] ? 1 : r.g[2] <= r.g[3] ? 2 : 3; H f = addModel(r.src, m, r.p[m]); std::printf("  %-12.12s", r.nm.c_str()); for (int L = 1; L <= CAP; L++) { double e = f[L] * n; std::printf(" %+5.1f", (obs[L] - e) / std::sqrt(std::max(e, 1e-9))); } std::printf("\n"); } }
