// Context dependence of cipher runes: G-statistic of c_i vs c_{i-d} (d = 1..30, diagonal excluded at d=1)
// and vs the pair (c_{i-1}, c_{i-2}). Compared with the null model "English + random key + leaky collision rule (q=0.8)"
// at the same lengths/segmentation. Any autokey k_i = f(c_{i-1}[, c_{i-2}]) with a secret table f would show a large excess.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double G1(const std::vector<std::vector<int>>& segs, int d) {
    std::vector<double> t(N * N, 0), r(N, 0), c(N, 0); double n = 0;
    for (auto& s : segs) for (size_t i = d; i < s.size(); i++) { int a = s[i - d], b = s[i]; if (d == 1 && a == b) continue; t[a * N + b]++; r[a]++; c[b]++; n++; }
    double g = 0;
    for (int a = 0; a < N; a++) {
        double rowoff = 0; // expected under independence, excluding diagonal for d==1
        for (int b = 0; b < N; b++) { if (d == 1 && a == b) continue; rowoff += c[b]; }
        for (int b = 0; b < N; b++) { if (d == 1 && a == b) continue; double e = r[a] * c[b] / rowoff; if (t[a * N + b] > 0) g += 2 * t[a * N + b] * std::log(t[a * N + b] / e); }
    }
    return g;
}
static double G2(const std::vector<std::vector<int>>& segs) {  // c_i vs (c_{i-2}, c_{i-1})
    std::vector<double> t(N * N * N, 0), r(N * N, 0), c(N, 0); double n = 0;
    for (auto& s : segs) for (size_t i = 2; i < s.size(); i++) { int ctx = s[i - 2] * N + s[i - 1]; t[ctx * N + s[i]]++; r[ctx]++; c[s[i]]++; n++; }
    double g = 0; for (int x = 0; x < N * N; x++) for (int b = 0; b < N; b++) { double o = t[x * N + b]; if (o > 0) g += 2 * o * std::log(o / (r[x] * c[b] / n)); }
    return g;
}
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<std::vector<int>> obs; for (int s : U) { auto [a, b] = C.seg_range(s); obs.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    auto eng = english(EN, 1500000); std::mt19937 rng(77); std::uniform_real_distribution<double> U01(0, 1);
    const int T = 40;
    std::vector<std::vector<double>> simG1(31); std::vector<double> simG2;
    for (int t = 0; t < T; t++) {
        std::vector<std::vector<int>> sim;
        for (auto& s : obs) { size_t st = rng() % (eng.size() - s.size() - 10); std::vector<int> c; int prev = -1;
            for (size_t i = 0; i < s.size(); i++) { int p = eng[st + i]; int x = (p + (int)(rng() % N)) % N; if (x == prev && U01(rng) < 0.8) { while (x == prev) x = (p + (int)(rng() % N)) % N; } c.push_back(x); prev = x; }
            sim.push_back(c); }
        for (int d = 1; d <= 30; d++) simG1[d].push_back(G1(sim, d));
        simG2.push_back(G2(sim));
    }
    auto ms = [](std::vector<double>& v) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); return std::make_pair(m, std::sqrt(s / v.size())); };
    std::printf("lag d: G obs | null mean +- sd | z\n");
    double maxz = 0; int maxd = 0;
    for (int d = 1; d <= 30; d++) { auto [m, s] = ms(simG1[d]); double z = (G1(obs, d) - m) / s; if (std::fabs(z) > std::fabs(maxz)) { maxz = z; maxd = d; }
        if (d <= 5 || d % 5 == 0) std::printf("  d=%2d: %7.1f | %7.1f +- %5.1f | %+5.2f\n", d, G1(obs, d), m, s, z); }
    std::printf("  largest |z| over d=1..30: d=%d z=%+.2f\n", maxd, maxz);
    auto [m2, s2] = ms(simG2); double g2 = G2(obs);
    std::printf("pair context (c_{i-2},c_{i-1}) -> c_i: G obs %.1f | null %.1f +- %.1f | z %+.2f\n", g2, m2, s2, (g2 - m2) / s2);
    // power check: autokey with secret S-box f on c_{i-1}: c_i = p_i + f(c_{i-1}) + (leaky rule ignored)
    std::vector<int> f(N); for (int i = 0; i < N; i++) f[i] = rng() % N;
    std::vector<std::vector<int>> ak; for (auto& s : obs) { size_t st = rng() % (eng.size() - s.size()); std::vector<int> c; int prev = 0; for (size_t i = 0; i < s.size(); i++) { int x = (eng[st + i] + f[prev]) % N; c.push_back(x); prev = x; } ak.push_back(c); }
    auto [m1, s1] = ms(simG1[1]); std::printf("power check, S-box autokey on c_{i-1}: G(d=1) %.1f vs null %.1f +- %.1f (z %+.1f)\n", G1(ak, 1), m1, s1, (G1(ak, 1) - m1) / s1);
    std::vector<int> f2(N * N); for (auto& x : f2) x = rng() % N;
    std::vector<std::vector<int>> ak2; for (auto& s : obs) { size_t st = rng() % (eng.size() - s.size()); std::vector<int> c{0, 0}; for (size_t i = 2; i < s.size(); i++) { int x = (eng[st + i] + f2[c[i - 2] * N + c[i - 1]]) % N; c.push_back(x); } ak2.push_back(c); }
    std::printf("power check, S-box autokey on (c_{i-2},c_{i-1}): G2 %.1f vs null %.1f +- %.1f (z %+.1f)\n", G2(ak2), m2, s2, (G2(ak2) - m2) / s2);
}
