// Segment-level key restart, drift-tracking: Viterbi over relative key drift m (changes by +-1 at collision skips).
// Score per pair = max path log-likelihood ratio (shared key vs independent). Sum over the 28 segment pairs.
// Null and power calibrated by simulation with the real segment lengths.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int M = 40, LMAX = 1500;
static double vit(const std::vector<int>& a, const std::vector<int>& b) {
    const double H = std::log(0.059 / 0.0345), NH = std::log(0.941 / 0.9655), STEP = std::log(0.028), STAY = std::log(1 - 2 * 0.028);
    int L = std::min<int>({(int)a.size(), (int)b.size(), LMAX});
    std::vector<double> v(2 * M + 1, -1e18), nv(2 * M + 1); v[M] = 0;
    for (int i = 0; i < L; i++) {
        for (int d = 0; d <= 2 * M; d++) { double best = v[d] + STAY; if (d > 0) best = std::max(best, v[d - 1] + STEP); if (d < 2 * M) best = std::max(best, v[d + 1] + STEP);
            int j = i + d - M; double e = (j >= 0 && j < (int)b.size()) ? (a[i] == b[j] ? H : NH) : 0; nv[d] = best + e; }
        v.swap(nv);
        // allow "restart" so the score is a local alignment (never below 0 relative)
    }
    double best = -1e18; for (double x : v) best = std::max(best, x); return best; }
static double total(const std::vector<std::vector<int>>& S) { double t = 0; for (size_t x = 0; x < S.size(); x++) for (size_t y = x + 1; y < S.size(); y++) t += vit(S[x], S[y]); return t; }
int main() {
    Corpus C(TR); std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15}; std::vector<std::vector<int>> O;
    for (int s : US) { auto [a, b] = C.seg_range(s); O.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    auto eng = english(EN, 1500000); std::mt19937 rng(8); std::uniform_real_distribution<double> U01(0, 1);
    auto sim = [&](bool shared) { std::vector<int> key(40000); for (auto& k : key) k = rng() % N; std::vector<std::vector<int>> S;
        for (auto& u : O) { if (!shared) for (auto& k : key) k = rng() % N; size_t st = rng() % (eng.size() - 5000); std::vector<int> c; int prev = -1, j = 0;
            for (size_t i = 0; i < u.size(); i++) { int p = eng[st + i]; int x = (p + key[j]) % N; if (x == prev && U01(rng) < 0.8) while (x == prev) { j++; x = (p + key[j]) % N; } c.push_back(x); prev = x; j++; } S.push_back(c); }
        return S; };
    auto ms = [](std::vector<double> v) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); return std::make_pair(m, std::sqrt(s / v.size())); };
    std::vector<double> nl, pw; for (int t = 0; t < 30; t++) nl.push_back(total(sim(false))); for (int t = 0; t < 10; t++) pw.push_back(total(sim(true)));
    auto [nm, ns] = ms(nl); auto [pm, ps] = ms(pw); double o = total(O);
    std::printf("segments: observed %.1f | null %.1f +- %.1f (z %+.2f) | planted shared key %.1f +- %.1f (z vs null %+.1f)\n", o, nm, ns, (o - nm) / ns, pm, ps, (pm - nm) / ns);
}
