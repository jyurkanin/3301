// Is the key English-like text? (plaintext autokey with any lag/primer, or a running key from any English book)
// Cipher = combination of two English rune streams (+leaky collision rule). Compare unigram chi^2 vs uniform
// against the observed unsolved text and against a uniform-key null.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double chi(const std::vector<int>& v) { std::vector<double> c(N, 0); for (int x : v) c[x]++; double e = v.size() / (double)N, s = 0; for (double x : c) s += (x - e) * (x - e) / e; return s; }
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15}, obs;
    for (int s : U) { auto [a, b] = C.seg_range(s); obs.insert(obs.end(), C.runes.begin() + a, C.runes.begin() + b); }
    const int n = obs.size(); auto eng = english(EN, 1500000); std::mt19937 rng(11); std::uniform_real_distribution<double> U01(0, 1);
    std::printf("observed unigram chi2 (28 df): %.1f  [n=%d]\n", chi(obs), n);
    auto run = [&](const char* nm, auto keyf, int conv) {
        std::vector<double> v;
        for (int t = 0; t < 40; t++) { size_t st = 16 + rng() % (eng.size() - 3 * n); std::vector<int> c; int prev = -1, j = 0;
            for (int i = 0; i < n; i++) { int p = eng[st + i]; auto E = [&](int k) { int x = conv == 0 ? p + k : conv == 1 ? p - k : k - p; return ((x % N) + N) % N; };
                int x = E(keyf(st, i, j)); if (x == prev && U01(rng) < 0.8) { while (x == prev) { j++; x = E(keyf(st, i, j)); } } c.push_back(x); prev = x; j++; }
            v.push_back(chi(c)); }
        double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / v.size());
        std::printf("%-34s conv %d: chi2 %7.1f +- %5.1f | observed z %+6.2f\n", nm, conv, m, s, (chi(obs) - m) / s); };
    size_t far = eng.size() / 2;
    for (int conv = 0; conv < 3; conv++) {
        run("uniform random key (null)", [&](size_t, int, int) { return (int)(rng() % N); }, conv);
        run("running key: other English text", [&](size_t st, int, int j) { return eng[(st + far + j) % eng.size()]; }, conv);
        run("running key: Atbash English", [&](size_t st, int, int j) { return 28 - eng[(st + far + j) % eng.size()]; }, conv);
        run("plaintext autokey lag 1", [&](size_t st, int, int j) { return eng[st + j - 1]; }, conv);
        run("plaintext autokey lag 7", [&](size_t st, int, int j) { return eng[st + j - 7]; }, conv);
        run("running key: GP primes of English", [&](size_t st, int, int j) { return GP[eng[(st + far + j) % eng.size()]] % N; }, conv);
    }
}
