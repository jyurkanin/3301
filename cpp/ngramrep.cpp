// Repeated cipher n-grams (n=3,4,5) over all unsolved text: tests for ANY reused keystream (long period P, or the
// same key reused across segments), robust to the collision rule. Null: English + random key + leaky rule (q=0.8).
// Power: English + periodic random key of period P (500..5000) + leaky rule.
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <unordered_map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static long reps(const std::vector<std::vector<int>>& segs, int n) {  // number of extra occurrences of n-grams
    std::unordered_map<long, int> c; long r = 0;
    for (auto& s : segs) for (size_t i = 0; i + n <= s.size(); i++) { long k = 0; for (int j = 0; j < n; j++) k = k * N + s[i + j]; if (c[k]++) r++; }
    return r;
}
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<std::vector<int>> obs; for (int s : U) { auto [a, b] = C.seg_range(s); obs.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    auto eng = english(EN, 1500000); std::mt19937 rng(5); std::uniform_real_distribution<double> U01(0, 1);
    auto make = [&](int P) {  // P=0 random key
        std::vector<std::vector<int>> out; std::vector<int> key(P > 0 ? P : 1); for (auto& k : key) k = rng() % N;
        size_t st = rng() % (eng.size() - 20000); int j = 0;
        for (auto& s : obs) { std::vector<int> c; int prev = -1;
            for (size_t i = 0; i < s.size(); i++) { int p = eng[st++]; auto kv = [&] { return P > 0 ? key[j % P] : (int)(rng() % N); };
                int x = (p + kv()) % N; if (x == prev && U01(rng) < 0.8) { while (x == prev) { j++; x = (p + kv()) % N; } } c.push_back(x); prev = x; j++; }
            out.push_back(c); }
        return out; };
    for (int n : {3, 4, 5}) {
        long o = reps(obs, n);
        std::vector<double> nul; for (int t = 0; t < 30; t++) nul.push_back(reps(make(0), n));
        double m = 0, s = 0; for (double x : nul) m += x; m /= nul.size(); for (double x : nul) s += (x - m) * (x - m); s = std::sqrt(s / nul.size());
        std::printf("n=%d: observed repeats %ld | null %.1f +- %.1f | z %+.2f |", n, o, m, s, (o - m) / s);
        for (int P : {500, 1000, 2000, 5000}) { double pm = 0; for (int t = 0; t < 5; t++) pm += reps(make(P), n); std::printf(" P=%d: %.0f", P, pm / 5); }
        std::printf("\n");
    }
}
