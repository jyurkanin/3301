// Word-length analysis, solved vs unsolved (attempts WLEN1).
//  1. Histogram of word lengths (runes) 1..13, 14+: unsolved, solved, English (Walden + Meditations, transliterated).
//  2. Chi-square of each against English and unsolved vs solved.
//  3. Per-segment mean length and share of 1-2 rune words.
//  4. Clause position: mean length of clause-initial, clause-final and other words.
//  5. Which simple process turns English word lengths into the unsolved ones? One-parameter models fitted by chi-square:
//     random breaks (geometric), English with breaks deleted (merge), English + extra runes per word (nulls),
//     English with short words removed (drop words of length <= 2 with prob x).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const int B = 14;  // bins 1..13, 14+
typedef std::vector<double> H;
static H hist(const std::vector<int>& L) { H h(B + 1, 0); for (int x : L) h[std::min(x, B)]++; return h; }
static H norm(H h) { double s = 0; for (double x : h) s += x; for (auto& x : h) x /= s; return h; }
// chi-square of observed counts vs expected probabilities, bins merged from the top so expected >= 5
static std::pair<double, int> chi(const H& o, const H& p) { double n = 0; for (double x : o) n += x; double c = 0; int df = 0; double oo = 0, ee = 0;
    for (int k = B; k >= 1; k--) { oo += o[k]; ee += p[k] * n; if (ee >= 5 || k == 1) { c += (oo - ee) * (oo - ee) / std::max(ee, 1e-9); df++; oo = ee = 0; } } return {c, df - 1}; }
static std::pair<double, int> chi2(const H& a, const H& b) { // two-sample
    double na = 0, nb = 0; for (int k = 1; k <= B; k++) { na += a[k]; nb += b[k]; } double c = 0; int df = 0; double xa = 0, xb = 0;
    for (int k = B; k >= 1; k--) { xa += a[k]; xb += b[k]; double e = (xa + xb); if ((e * na / (na + nb) >= 5 && e * nb / (na + nb) >= 5) || k == 1) { double ea = e * na / (na + nb), eb = e * nb / (na + nb); c += (xa - ea) * (xa - ea) / ea + (xb - eb) * (xb - eb) / eb; df++; xa = xb = 0; } } return {c, df - 1}; }
static double pchi(double x, int k) { double z = (std::pow(x / k, 1.0 / 3) - (1 - 2.0 / (9 * k))) / std::sqrt(2.0 / (9 * k)); return 0.5 * std::erfc(z / std::sqrt(2.0)); }
int main() {
    Corpus C(TR); std::vector<int> U, S; std::vector<int> unsSeg = {7, 8, 9, 11, 12, 13, 14, 15}, solSeg = {0, 1, 2, 3, 4, 5, 6, 16, 17};
    struct W { int len, seg; bool first, last; }; std::vector<W> WU, WS;
    auto collect = [&](const std::vector<int>& segs, std::vector<int>& L, std::vector<W>& WW) {
        for (int s : segs) { auto [a, b] = C.seg_range(s); if (a < 0) continue; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) {
            WW.push_back({0, s, i == a || C.clause[i] != C.clause[i - 1], false}); } WW.back().len++; }
            for (size_t k = 0; k + 1 < WW.size(); k++) {} }
        // clause-final: next word starts a new clause or is in another segment
        for (size_t k = 0; k < WW.size(); k++) WW[k].last = k + 1 == WW.size() || WW[k + 1].first || WW[k + 1].seg != WW[k].seg;
        for (auto& w : WW) L.push_back(w.len); };
    collect(unsSeg, U, WU); collect(solSeg, S, WS);
    auto EW = english_words(EN, 400000); std::vector<int> E; for (auto& w : EW) E.push_back(w.size());
    H hu = hist(U), hs = hist(S), he = hist(E), pe = norm(he);
    auto mean = [](const std::vector<int>& L) { double s = 0; for (int x : L) s += x; return s / L.size(); };
    std::printf("HISTOGRAM (%% of words)  unsolved n=%zu mean %.2f | solved n=%zu mean %.2f | English n=%zu mean %.2f\n", U.size(), mean(U), S.size(), mean(S), E.size(), mean(E));
    std::printf("len  unsolved  solved  English\n");
    auto pu = norm(hu), ps = norm(hs); for (int k = 1; k <= B; k++) std::printf("%2d%s  %6.2f  %6.2f  %6.2f\n", k, k == B ? "+" : " ", 100 * pu[k], 100 * ps[k], 100 * pe[k]);
    int mu = *std::max_element(U.begin(), U.end()), ms = *std::max_element(S.begin(), S.end()); std::printf("longest word: unsolved %d, solved %d\n", mu, ms);
    { auto [c, d] = chi(hu, pe); std::printf("\nunsolved vs English: chi2 %.1f df %d p %.2g\n", c, d, pchi(c, d)); }
    { auto [c, d] = chi(hs, pe); std::printf("solved   vs English: chi2 %.1f df %d p %.2g\n", c, d, pchi(c, d)); }
    { auto [c, d] = chi2(hu, hs); std::printf("unsolved vs solved : chi2 %.1f df %d p %.2g\n", c, d, pchi(c, d)); }
    // English blocks of the solved size: how far do they scatter from English overall?
    { std::vector<double> v; for (size_t s = 0; s + S.size() <= E.size(); s += S.size()) { auto [c, d] = chi(hist(std::vector<int>(E.begin() + s, E.begin() + s + S.size())), pe); v.push_back(c); } std::sort(v.begin(), v.end());
      std::printf("English blocks of %zu words vs English: chi2 median %.1f, 95%% %.1f (n=%zu)\n", S.size(), v[v.size() / 2], v[v.size() * 95 / 100], v.size()); }
    { std::vector<double> v; for (size_t s = 0; s + U.size() <= E.size(); s += U.size()) { auto [c, d] = chi(hist(std::vector<int>(E.begin() + s, E.begin() + s + U.size())), pe); v.push_back(c); } std::sort(v.begin(), v.end());
      std::printf("English blocks of %zu words vs English: chi2 median %.1f, 95%% %.1f (n=%zu)\n", U.size(), v[v.size() / 2], v[v.size() * 95 / 100], v.size()); }

    std::printf("\nPER SEGMENT   words  mean  %%1-2 runes  %%7+ runes\n");
    for (auto* WW : {&WS, &WU}) for (int s : (WW == &WS ? solSeg : unsSeg)) { int n = 0; double sum = 0; int sh = 0, lo = 0; for (auto& w : *WW) if (w.seg == s) { n++; sum += w.len; sh += w.len <= 2; lo += w.len >= 7; }
        if (n) std::printf("  %s seg %2d %5d  %5.2f  %6.1f  %6.1f\n", WW == &WS ? "solved  " : "unsolved", s, n, sum / n, 100.0 * sh / n, 100.0 * lo / n); }

    std::printf("\nCLAUSE POSITION (clauses split at . & $ section marks)   mean length: clause-initial / clause-final / other  (counts)\n");
    for (auto* WW : {&WS, &WU}) { double a = 0, b = 0, c = 0; int na = 0, nb = 0, nc = 0; for (auto& w : *WW) { if (w.first) { a += w.len; na++; } else if (w.last) { b += w.len; nb++; } else { c += w.len; nc++; } }
        std::printf("  %s  %.2f / %.2f / %.2f   (%d / %d / %d)\n", WW == &WS ? "solved  " : "unsolved", a / na, b / nb, c / nc, na, nb, nc); }

    std::printf("\nMODELS for the unsolved histogram (fitted parameter, chi2, df, p); and same models for solved as a check\n");
    std::mt19937 rng(3); std::uniform_real_distribution<double> Uu(0, 1);
    auto fit = [&](const char* name, auto gen, const std::vector<double>& grid) { for (auto* tgt : {&hu, &hs}) { double best = 1e18, bp = 0; int bd = 0;
            for (double p : grid) { auto L = gen(p); auto [c, d] = chi(*tgt, norm(hist(L))); if (c < best) { best = c; bp = p; bd = d; } }
            std::printf("  %-38s %s: param %.3f  chi2 %7.1f df %d p %.2g\n", name, tgt == &hu ? "unsolved" : "solved  ", bp, best, bd, pchi(best, bd)); } };
    std::vector<double> g; for (double p = 0; p <= 0.6001; p += 0.005) g.push_back(p);
    fit("English as is", [&](double) { return E; }, {0});
    fit("random breaks (geometric, param = 1/mean)", [&](double p) { std::vector<int> L; std::geometric_distribution<int> gd(p); for (int i = 0; i < 300000; i++) L.push_back(gd(rng) + 1); return L; }, [] { std::vector<double> v; for (double p = 0.15; p <= 0.30; p += 0.002) v.push_back(p); return v; }());
    fit("English, each break deleted w.p. param", [&](double p) { std::vector<int> L; int cur = 0; for (int x : E) { cur += x; if (Uu(rng) >= p) { L.push_back(cur); cur = 0; } } return L; }, g);
    fit("English, each word +1 rune w.p. param", [&](double p) { std::vector<int> L; for (int x : E) L.push_back(x + (Uu(rng) < p)); return L; }, g);
    fit("English, +Poisson(param) runes per word", [&](double p) { std::vector<int> L; std::poisson_distribution<int> pd(std::max(p, 1e-9)); for (int x : E) L.push_back(x + (p > 0 ? pd(rng) : 0)); return L; }, g);
    fit("English, 1-2 rune words dropped w.p. param", [&](double p) { std::vector<int> L; for (int x : E) if (x > 2 || Uu(rng) >= p) L.push_back(x); return L; }, g);
    fit("English, 1-2 rune words merged into next", [&](double p) { std::vector<int> L; int cur = 0; for (int x : E) { cur += x; if (x > 2 || Uu(rng) >= p) { L.push_back(cur); cur = 0; } } return L; }, g);
}
