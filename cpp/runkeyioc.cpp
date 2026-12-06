// Would an English running key show in the pages' unigram statistics (attempts RK1)? Cipher = plaintext +/- key with both English in the
// book's rune spelling (Walden plaintext, Meditations / Bible / Emerson as keys). The rune distribution of p+k is a convolution of two
// English distributions and is not flat; the pages read IoC ~1.00 (SEG1). Measures: IoC (x29) and chi2 against uniform per 12,956 runes, for
// signs sub (p+k), add (p-k), Beaufort (k-p), with the soft spend repair, and with fillers at 40% of words diluting the stream. Spread from 200
// windows of the pages' length. Also the doublet rate the same streams give without repair (key and text both English).
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double ioc(const std::vector<int>& v, size_t a, size_t n) { double h[29] = {0}; for (size_t i = a; i < a + n; i++) h[v[i]]++; double s = 0; for (double x : h) s += x * (x - 1); return 29.0 * s / (n * (n - 1.0)); }
int main() {
    Corpus C(TR); std::vector<int> lp2; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) lp2.push_back(C.runes[i]); }
    size_t N = lp2.size(); std::printf("pages: %zu runes, IoC %.4f\n", N, ioc(lp2, 0, N));
    auto P = english({"/home/justin/code/3301/data/english/walden.txt"}, 3000000);
    std::vector<std::pair<std::string, std::vector<int>>> K = {{"Meditations", english({"/home/justin/code/3301/data/english/meditations.txt"}, 3000000)}, {"Bible", english({"/home/justin/code/3301/data/ext/pg10.body"}, 3000000)}, {"Emerson", english({"/home/justin/code/3301/data/ext/pg2944.body"}, 3000000)}};
    std::printf("English plaintext alone: IoC %.4f\n\n", ioc(P, 0, std::min(P.size(), (size_t)200000)));
    std::mt19937 rng(11); std::uniform_real_distribution<double> u(0, 1);
    const char* SG[3] = {"sub p+k", "add p-k", "Beaufort k-p"};
    for (auto& [kn, k] : K) for (int sg = 0; sg < 3; sg++) for (int fill = 0; fill < 2; fill++) {
        std::vector<double> v; for (int rep = 0; rep < 200; rep++) { size_t a = rng() % (P.size() - N - 10), b = rng() % (k.size() - 2 * N); std::vector<int> c; int prev = -1; size_t j = b;
            for (size_t i = a; c.size() < N; i++) { if (fill && u(rng) < 0.40 / 4.4) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); prev = x; continue; }
                auto E = [&](size_t jj) { int p = P[i], kk = k[jj]; int x = sg == 0 ? p + kk : sg == 1 ? p - kk : kk - p; return ((x % 29) + 29) % 29; };
                int x = E(j); if (x == prev && u(rng) < 0.81) { j++; x = E(j); } j++; c.push_back(x); prev = x; }
            v.push_back(ioc(c, 0, N)); }
        double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / (v.size() - 1));
        std::printf("key %-12s %-13s fillers %s: IoC %.4f +- %.4f   pages' z %+6.1f\n", kn.c_str(), SG[sg], fill ? "40%" : "no ", m, s, (ioc(lp2, 0, N) - m) / s); }
    { std::vector<double> v; for (int rep = 0; rep < 200; rep++) { std::vector<int> c(N); for (auto& x : c) x = rng() % 29; v.push_back(ioc(c, 0, N)); } double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / 199);
        std::printf("uniform key (reference): IoC %.4f +- %.4f   pages' z %+6.1f\n", m, s, (ioc(lp2, 0, N) - m) / s); }
}
// (appended) how non-uniform may the key be? key = English (Meditations) with probability lam, else uniform; sub sign; no fillers.
struct RK1b { RK1b() {
    Corpus C(TR); std::vector<int> lp2; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) lp2.push_back(C.runes[i]); } size_t N = lp2.size(); double obs = ioc(lp2, 0, N);
    auto P = english({"/home/justin/code/3301/data/english/walden.txt"}, 3000000), K = english({"/home/justin/code/3301/data/english/meditations.txt"}, 3000000); std::mt19937 rng(12); std::uniform_real_distribution<double> u(0, 1);
    std::printf("\nkey = English with probability lam, else uniform (sub sign):\n");
    for (double lam : {0.1, 0.2, 0.3, 0.5, 0.7}) { std::vector<double> v; for (int rep = 0; rep < 200; rep++) { size_t a = rng() % (P.size() - N - 10), b = rng() % (K.size() - N - 10); std::vector<int> c(N); for (size_t i = 0; i < N; i++) { int k = u(rng) < lam ? K[b + i] : (int)(rng() % 29); c[i] = (P[a + i] + k) % 29; } v.push_back(ioc(c, 0, N)); }
        double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / 199); int le = 0; for (double x : v) le += x <= obs; std::printf("  lam %.1f: IoC %.4f +- %.4f, pages' z %+5.1f, share of windows as flat as the pages %.3f\n", lam, m, s, (obs - m) / s, le / 200.0); } } } rk1b_run;
// (appended, RK1c) per segment: the pages' IoC against an English running key (Meditations, sub, fillers 40%) at that segment's length
struct RK1c { RK1c() { Corpus C(TR); auto P = english({"/home/justin/code/3301/data/english/walden.txt"}, 3000000), K = english({"/home/justin/code/3301/data/english/meditations.txt"}, 3000000); std::mt19937 rng(13); std::uniform_real_distribution<double> u(0, 1);
    std::printf("\nper segment (English running key, sub, fillers 40%%, repair):\n");
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> seg(C.runes.begin() + a, C.runes.begin() + b); size_t N = seg.size(); double obs = ioc(seg, 0, N);
        std::vector<double> v, w; for (int rep = 0; rep < 400; rep++) { size_t pa = rng() % (P.size() - N - 10), kb = rng() % (K.size() - 2 * N); std::vector<int> c, f; int prev = -1; size_t j = kb;
            for (size_t i = pa; c.size() < N; i++) { if (u(rng) < 0.40 / 4.4) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); prev = x; continue; } int x = (P[i] + K[j]) % 29; if (x == prev && u(rng) < 0.81) { j++; x = (P[i] + K[j]) % 29; } j++; c.push_back(x); prev = x; }
            v.push_back(ioc(c, 0, N)); for (size_t i = 0; i < N; i++) f.push_back(rng() % 29); w.push_back(ioc(f, 0, N)); }
        int le = 0, ge = 0; for (double x : v) le += x <= obs; for (double x : w) ge += x <= obs; double m = 0; for (double x : v) m += x; m /= v.size();
        std::printf("  seg %2d (%4zu runes): IoC %.4f | running key %.4f, share as flat %.4f | flat key: share as flat %.3f\n", s, N, obs, m, le / 400.0, ge / 400.0); } } } rk1c_run;
