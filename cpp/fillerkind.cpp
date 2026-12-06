// What are the fillers? (attempts FK1). The E56w+n model fits one inserted rune in 40% of words (~9% of runes) and decodes them as uniform.
// Alternatives with the solved pages in mind (An End leaves F unencrypted): fillers are (a) unencrypted English letters, (b) one fixed rune,
// (c) a rune drawn from a small set (e.g. the 4 most common), (d) uniform. Each changes the unigram profile of the cipher. Simulate pages of
// 12,947 runes = 91% flat (key-encrypted with the repair) + 9% fillers of each kind, 2,000x; compare the pages' IoC and unigram chi-square
// (28 df) and the max single-rune excess. Also the fraction f of English-like fillers the pages allow (95% upper bound).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct St { double ioc, chi, mx; };
static St stats(const std::vector<int>& v) { double h[29] = {0}; for (int x : v) h[x]++; double n = v.size(), t = 0, c = 0, m = 0; for (double x : h) { t += x * (x - 1); double e = n / 29; c += (x - e) * (x - e) / e; m = std::max(m, (x - e) / std::sqrt(e)); } return {29 * t / (n * (n - 1)), c, m}; }
int main() { Corpus C(TR); std::vector<int> P; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); P.insert(P.end(), C.runes.begin() + a, C.runes.begin() + b); }
    St ps = stats(P); size_t N = P.size(); std::printf("pages: %zu runes, IoC %.4f, unigram chi2 %.1f (28 df), max rune excess z %.2f\n\n", N, ps.ioc, ps.chi, ps.mx);
    auto eng = english({"/home/justin/code/3301/data/english/walden.txt"}, 2000000); double ef[29] = {0}; for (int r : eng) ef[r]++; for (auto& x : ef) x /= eng.size();
    std::mt19937 rng(17); std::uniform_real_distribution<double> u(0, 1); std::discrete_distribution<int> ed(ef, ef + 29);
    int top[4]; { std::vector<int> id(29); for (int i = 0; i < 29; i++) id[i] = i; std::sort(id.begin(), id.end(), [&](int a, int b) { return ef[a] > ef[b]; }); for (int i = 0; i < 4; i++) top[i] = id[i]; }
    auto sim = [&](int kind, double f) { std::vector<int> v; v.reserve(N); int prev = -1; for (size_t i = 0; i < N; i++) { int x;
            if (u(rng) < f) { if (kind == 0) x = ed(rng); else if (kind == 1) x = 5; else if (kind == 2) x = top[rng() % 4]; else x = rng() % 29; }
            else { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; } v.push_back(x); prev = x; } return v; };
    const char* KN[4] = {"English letters (unencrypted plaintext)", "one fixed rune", "one of the 4 commonest English runes", "uniform (the E56w+n model)"};
    for (int kind = 0; kind < 4; kind++) for (double f : {0.09, 0.045, 0.02}) { if (kind == 3 && f != 0.09) continue; std::vector<St> r; for (int k = 0; k < 2000; k++) r.push_back(stats(sim(kind, f)));
        int le_i = 0, le_c = 0; double mi = 0, mc = 0; for (auto& s : r) { le_i += s.ioc <= ps.ioc; le_c += s.chi <= ps.chi; mi += s.ioc; mc += s.chi; }
        std::printf("fillers %-40s at %4.1f%% of runes: IoC %.4f, chi2 %7.1f | share as flat as the pages: IoC %.4f, chi2 %.4f\n", KN[kind], f * 100, mi / r.size(), mc / r.size(), le_i / 2000.0, le_c / 2000.0); std::fflush(stdout); }
    std::printf("\nlargest share f of English-letter fillers the pages allow (IoC as flat in >= 5%% of 2,000 sims):\n"); for (double f = 0.0; f <= 0.061; f += 0.01) { int le = 0; for (int k = 0; k < 2000; k++) le += stats(sim(0, f)).ioc <= ps.ioc; std::printf("  f %.2f: %.4f\n", f, le / 2000.0); } }
