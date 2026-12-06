// Plaintext feedback through a secret table: k_i = f(p_{i-1}) / f(p_{i-1},p_{i-2}) / f(p_{i-1},p_{i-2},p_{i-3}).
// Unigram chi^2 of ciphertext (leaky collision rule: on collision use f of a shifted context = re-draw from the table row+1)
// vs observed 25.7 and random-key null ~27 +- 7. 20 random tables per order.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main() {
    auto eng = english(EN, 1500000); std::mt19937 rng(31); std::uniform_real_distribution<double> U01(0, 1); const int n = 12947;
    for (int ord = 1; ord <= 4; ord++) {
        int sz = 1; for (int i = 0; i < ord; i++) sz *= N; std::vector<double> v; int below = 0;
        for (int t = 0; t < 20; t++) {
            std::vector<uint8_t> f(sz); for (auto& x : f) x = rng() % N;
            size_t st = 10 + rng() % (eng.size() - n - 20); std::vector<double> c(N, 0); int prev = -1;
            for (int i = 0; i < n; i++) { int p = eng[st + i]; int ctx = 0; for (int d = 1; d <= ord; d++) ctx = ctx * N + eng[st + i - d];
                int x = (p + f[ctx]) % N, bump = 1; if (x == prev && U01(rng) < 0.8) while (x == prev) { x = (p + f[(ctx + bump++) % sz]) % N; } c[x]++; prev = x; }
            double e = n / (double)N, s = 0; for (double x : c) s += (x - e) * (x - e) / e; v.push_back(s); below += s <= 25.7; }
        std::sort(v.begin(), v.end()); double m = 0; for (double x : v) m += x; m /= v.size();
        std::printf("order %d (table %7d entries): chi2 mean %7.1f  min %6.1f  median %6.1f | tables as flat as observed: %d/20\n", ord, sz, m, v[0], v[10], below);
    }
}
