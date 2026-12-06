// Same key restarting at every segment / page / paragraph? Pairs of units: coincidences a[i]==b[i+m] for i<L, |m|<=W
// (drift from the collision rule), vs control lags 40<=|m|<=200. Power from simulation with planted shared key.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int L = 250, W = 4;
static std::pair<double, double> stat(const std::vector<std::vector<int>>& U) {  // returns (near rate, control rate)
    double nh = 0, nn = 0, ch = 0, cn = 0;
    for (size_t x = 0; x < U.size(); x++) for (size_t y = x + 1; y < U.size(); y++) { auto& a = U[x]; auto& b = U[y];
        for (int i = 0; i < L && i < (int)a.size(); i++) for (int m = -200; m <= 200; m++) { int j = i + m; if (j < 0 || j >= (int)b.size() || j >= L + 200) continue;
            bool h = a[i] == b[j]; if (std::abs(m) <= W) { nh += h; nn++; } else if (std::abs(m) >= 40) { ch += h; cn++; } } }
    return {nh / nn, ch / cn}; }
int main() {
    Corpus C(TR); std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15};
    auto inU = [&](int i) { return std::find(US.begin(), US.end(), C.seg[i]) != US.end(); };
    auto units = [&](const std::vector<int>& id) { std::vector<std::vector<int>> o; int cur = -1;
        for (size_t i = 0; i < C.runes.size(); i++) { if (!inU(i)) continue; if (id[i] != cur) { o.push_back({}); cur = id[i]; } o.back().push_back(C.runes[i]); }
        std::vector<std::vector<int>> r; for (auto& u : o) if (u.size() >= 60) r.push_back(u); return r; };
    auto eng = english(EN, 1500000); std::mt19937 rng(21); std::uniform_real_distribution<double> U01(0, 1);
    for (auto& [nm, id] : std::vector<std::pair<const char*, const std::vector<int>*>>{{"segment", &C.seg}, {"page", &C.page}, {"paragraph", &C.para}}) {
        auto U = units(*id); auto [near, ctl] = stat(U);
        double pairs = 0; for (size_t x = 0; x < U.size(); x++) for (size_t y = x + 1; y < U.size(); y++) pairs += std::min<size_t>(L, U[x].size()) * (2 * W + 1);
        double z = (near - ctl) / std::sqrt(ctl * (1 - ctl) / pairs);
        // power: same random key restarting each unit, leaky rule, English plaintext with these unit lengths
        std::vector<int> key(20000); for (auto& k : key) k = rng() % N; std::vector<std::vector<int>> S; size_t st = rng() % 500000;
        for (auto& u : U) { std::vector<int> c; int prev = -1, j = 0; for (size_t i = 0; i < u.size(); i++) { int p = eng[st++]; int x = (p + key[j]) % N;
            if (x == prev && U01(rng) < 0.8) while (x == prev) { j++; x = (p + key[j]) % N; } c.push_back(x); prev = x; j++; } S.push_back(c); }
        auto [sn, sc] = stat(S); double sz = (sn - sc) / std::sqrt(sc * (1 - sc) / pairs);
        std::printf("%-9s units %3zu | near-aligned match rate %.4f vs control %.4f  z %+5.2f | planted shared key: %.4f vs %.4f z %+6.1f\n", nm, U.size(), near, ctl, z, sn, sc, sz);
    }
}
