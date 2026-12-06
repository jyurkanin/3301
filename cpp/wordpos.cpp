// Rune distribution by word position in the unsolved text: 1-rune words, first rune, last rune, interior.
// Flat under any uniform key; a plain (unencrypted) rune or an interrupter convention would show up.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double chi(const std::vector<double>& c) { double n = 0; for (double x : c) n += x; double e = n / N, s = 0; for (double x : c) s += (x - e) * (x - e) / e; return s; }
static double pval(double x, int df) { // Wilson-Hilferty
    double z = (std::cbrt(x / df) - (1 - 2.0 / (9 * df))) / std::sqrt(2.0 / (9 * df)); return 0.5 * std::erfc(z / std::sqrt(2)); }
int main() {
    Corpus C(TR); std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<double> one(N, 0), first(N, 0), last(N, 0), mid(N, 0);
    std::vector<std::vector<int>> W; int cur = -1;
    for (size_t i = 0; i < C.runes.size(); i++) { if (std::find(US.begin(), US.end(), C.seg[i]) == US.end()) continue; if (C.word[i] != cur) { W.push_back({}); cur = C.word[i]; } W.back().push_back(C.runes[i]); }
    for (auto& w : W) { if (w.size() == 1) { one[w[0]]++; continue; } first[w[0]]++; last[w.back()]++; for (size_t i = 1; i + 1 < w.size(); i++) mid[w[i]]++; }
    for (auto [nm, v] : std::vector<std::pair<const char*, std::vector<double>*>>{{"1-rune words", &one}, {"first rune", &first}, {"last rune", &last}, {"interior", &mid}}) {
        double n = 0; for (double x : *v) n += x; double c = chi(*v);
        std::printf("%-13s n=%5.0f chi2 %6.1f (28 df) p=%.3f | F share %.3f (exp 0.034) | top:", nm, n, c, pval(c, 28), (*v)[0] / n);
        std::vector<int> idx(N); for (int i = 0; i < N; i++) idx[i] = i; std::sort(idx.begin(), idx.end(), [&](int a, int b) { return (*v)[a] > (*v)[b]; });
        for (int k = 0; k < 4; k++) std::printf(" %s:%.0f", LAT[idx[k]], (*v)[idx[k]]); std::printf("\n"); }
    // repeated 1-rune words: expected max count under uniform
    std::mt19937 rng(4); double mx = 0; int T = 2000, ge = 0, omax = *std::max_element(one.begin(), one.end());
    double n1 = 0; for (double x : one) n1 += x;
    for (int t = 0; t < T; t++) { std::vector<int> c(N, 0); for (int i = 0; i < n1; i++) c[rng() % N]++; int m = *std::max_element(c.begin(), c.end()); mx += m; ge += m >= omax; }
    std::printf("1-rune words: most common appears %d times; uniform expectation %.1f, P(>=) = %.3f\n", omax, mx / T, (double)ge / T);
}
