// Do self-permuting-alphabet ciphers reproduce the unsolved text's signature?
// Signature: flat unigrams (IoC ~1.00), doublets at ~0.19x the random rate, and nothing else at lags 2+.
// Ciphers simulated on English (29 runes), random keys (starting alphabets):
//   chao   : Chaocipher generalised to 29 (zenith 0, nadir 14)
//   chaoN  : same with other nadir positions
//   auto-perm: c = L[p], then L rotated by c (a simple self-shuffling Alberti)
#include <algorithm>
#include <cstdio>
#include <numeric>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

struct Stat { double ioc, dbl, lag2; };
static Stat stats(const std::vector<int>& c) {
    std::vector<double> f(N); for (int x : c) f[x]++; double ioc = 0; for (double x : f) ioc += x * (x - 1); ioc = ioc / (c.size() * (c.size() - 1.0)) * N;
    long d1 = 0, d2 = 0; for (size_t i = 1; i < c.size(); i++) { d1 += c[i] == c[i - 1]; if (i > 1) d2 += c[i] == c[i - 2]; }
    return {ioc, d1 * N / (double)(c.size() - 1), d2 * N / (double)(c.size() - 2)};
}
static std::vector<int> chao(const std::vector<int>& p, std::mt19937& rng, int nadir) {
    std::vector<int> L(N), R(N); std::iota(L.begin(), L.end(), 0); std::iota(R.begin(), R.end(), 0); std::shuffle(L.begin(), L.end(), rng); std::shuffle(R.begin(), R.end(), rng);
    std::vector<int> c; c.reserve(p.size());
    for (int x : p) {
        int pos = std::find(R.begin(), R.end(), x) - R.begin(); int y = L[pos]; c.push_back(y);
        std::rotate(L.begin(), L.begin() + pos, L.end());                // y at zenith
        { int t = L[1]; L.erase(L.begin() + 1); L.insert(L.begin() + nadir, t); }
        std::rotate(R.begin(), R.begin() + pos, R.end());                // x at zenith
        std::rotate(R.begin(), R.begin() + 1, R.end());                  // one more
        { int t = R[2]; R.erase(R.begin() + 2); R.insert(R.begin() + nadir, t); }
    }
    return c;
}
static std::vector<int> autoperm(const std::vector<int>& p, std::mt19937& rng) {
    std::vector<int> L(N); std::iota(L.begin(), L.end(), 0); std::shuffle(L.begin(), L.end(), rng); std::vector<int> c;
    for (int x : p) { int y = L[x]; c.push_back(y); std::rotate(L.begin(), L.begin() + (y % N), L.end()); }
    return c;
}
int main() {
    auto eng = english(EN, 200000); std::mt19937 rng(5);
    std::vector<int> p(eng.begin(), eng.begin() + 12956);
    auto s = stats(p); std::printf("%-16s IoC %.3f  doublets %.2fx  lag-2 repeats %.2fx\n", "english", s.ioc, s.dbl, s.lag2);
    std::printf("%-16s IoC %.3f  doublets %.2fx  lag-2 repeats %.2fx\n", "unsolved (obs)", 1.00, 0.19, 1.0);
    for (int nad : {14, 15, 13, 10, 20}) { double a = 0, b = 0, d = 0; for (int t = 0; t < 10; t++) { auto c = chao(p, rng, nad); auto q = stats(c); a += q.ioc; b += q.dbl; d += q.lag2; }
        std::printf("chao nadir %-5d IoC %.3f  doublets %.2fx  lag-2 repeats %.2fx\n", nad, a / 10, b / 10, d / 10); }
    { double a = 0, b = 0, d = 0; for (int t = 0; t < 10; t++) { auto q = stats(autoperm(p, rng)); a += q.ioc; b += q.dbl; d += q.lag2; } std::printf("%-16s IoC %.3f  doublets %.2fx  lag-2 repeats %.2fx\n", "auto-perm", a / 10, b / 10, d / 10); }
}
