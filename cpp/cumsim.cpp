// Alphabet-blind check of running-sum keys from any English text: c = s(p) + K, K_i = K_{i-1} + t(a_i), where s and t are
// unknown permutations (secret alphabets on plaintext and key text), leaky collision rule q = 0.8.
// Statistic: chi-square of the cipher first-difference distribution over d = 1..28 (d = 0 is suppressed by the rule),
// compared with the observed unsolved value. Random s, t: 300 draws; also s = t = identity.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double chi(const std::vector<int>& c) { std::vector<double> h(N, 0); double n = 0; for (size_t i = 1; i < c.size(); i++) { int d = ((c[i] - c[i - 1]) % N + N) % N; if (d) { h[d]++; n++; } } double e = n / 28, x = 0; for (int d = 1; d < N; d++) x += (h[d] - e) * (h[d] - e) / e; return x; }
int main() {
    Corpus C(TR); std::vector<int> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); U.insert(U.end(), C.runes.begin() + a, C.runes.begin() + b); }
    std::printf("observed unsolved: chi2 %.1f (28 bins less 1 -> ~27 under random)\n", chi(U));
    auto eng = english(EN, 400000); std::mt19937 rng(4); std::uniform_real_distribution<double> Uu(0, 1);
    auto sim = [&](const std::vector<int>& s, const std::vector<int>& t, int sg) { std::vector<int> c; int64_t K = 0; int prev = -1; size_t j = 200000; size_t n = U.size();
        for (size_t i = 0; i < n; i++) { int p = s[eng[i]]; K = (K + t[eng[j++]]) % N; int y = ((p + sg * K) % N + N) % N; if (y == prev && Uu(rng) < 0.8) { K = (K + t[eng[j++]]) % N; y = ((p + sg * K) % N + N) % N; } c.push_back(y); prev = y; } return chi(c); };
    std::vector<int> id(N); for (int i = 0; i < N; i++) id[i] = i;
    std::printf("identity alphabets: chi2 %.0f (add) %.0f (sub)\n", sim(id, id, 1), sim(id, id, -1));
    std::vector<double> v; for (int r = 0; r < 300; r++) { auto s = id, t = id; std::shuffle(s.begin(), s.end(), rng); std::shuffle(t.begin(), t.end(), rng); v.push_back(sim(s, t, r % 2 ? 1 : -1)); }
    std::sort(v.begin(), v.end()); std::printf("random secret alphabets (300): chi2 min %.0f, 5%% %.0f, median %.0f\n", v[0], v[15], v[150]);
    // reference: random key (no text), same rule
    std::vector<double> r0; for (int r = 0; r < 50; r++) { std::vector<int> c; int prev = -1; for (size_t i = 0; i < U.size(); i++) { int y = (eng[i] + rng() % N) % N; if (y == prev && Uu(rng) < 0.8) y = (eng[i] + rng() % N) % N; c.push_back(y); prev = y; } r0.push_back(chi(c)); }
    std::sort(r0.begin(), r0.end()); std::printf("random key reference (50): chi2 median %.1f, 95%% %.1f\n", r0[25], r0[47]);
}
