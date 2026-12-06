// What triggers the lag-5 echo? (attempts L5G1). Within-word pairs (i, i+5); echo = c[i] == c[i+5] (102 events).
// Features vs echo, chi-square with a label-shuffle null (10,000x): c[i]; c[i+4] (rune before the echo); c[i+5]-c[i+4];
// c[i+1]-c[i]; c[i-1] (i>0) or "word start"; position i; word length; distance to the nearest doublet; segment.
#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); struct P { int i, a, b; bool e; int wl, pos; }; std::vector<P> ps; std::vector<int> dbl;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) if (C.runes[i] == C.runes[i - 1]) dbl.push_back(i);
        int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { for (int j = st; j + 5 < i; j++) ps.push_back({j, st, i, C.runes[j] == C.runes[j + 5], i - st, j - st}); st = i; } }
    long E = 0; for (auto& p : ps) E += p.e; std::printf("pairs %zu, echoes %ld\n", ps.size(), E);
    auto R = [&](int i) { return C.runes[i]; };
    struct F { const char* n; int K; std::function<int(const P&)> f; };
    std::vector<F> fs = {
        {"c[i] (the echoed rune)", 29, [&](const P& p) { return R(p.i); }},
        {"c[i+4] (rune before the echo)", 29, [&](const P& p) { return R(p.i + 4); }},
        {"c[i+5]-c[i+4]", 29, [&](const P& p) { return ((R(p.i + 5) - R(p.i + 4)) % 29 + 29) % 29; }},
        {"c[i+1]-c[i]", 29, [&](const P& p) { return ((R(p.i + 1) - R(p.i)) % 29 + 29) % 29; }},
        {"c[i-1] or word start (=29)", 30, [&](const P& p) { return p.pos ? R(p.i - 1) : 29; }},
        {"position in word (0..6+)", 7, [&](const P& p) { return std::min(p.pos, 6); }},
        {"word length (6..12+)", 7, [&](const P& p) { return std::min(p.wl, 12) - 6; }},
        {"distance to nearest doublet (0-4 bins)", 5, [&](const P& p) { int d = 1 << 30; for (int x : dbl) d = std::min(d, std::abs(x - p.i)); return d < 10 ? 0 : d < 30 ? 1 : d < 100 ? 2 : d < 300 ? 3 : 4; }},
        {"segment", 8, [&](const P& p) { int s = C.seg[p.i]; return s == 7 ? 0 : s == 8 ? 1 : s == 9 ? 2 : s <= 12 ? s - 8 : s - 8; }},
        {"c[i+5]-c[i+4] == c[i+1]-c[i] (step also repeats)", 2, [&](const P& p) { return (((R(p.i + 5) - R(p.i + 4)) - (R(p.i + 1) - R(p.i))) % 29 + 29) % 29 == 0; }}};
    std::mt19937 rng(9); std::vector<bool> lab(ps.size()); for (size_t k = 0; k < ps.size(); k++) lab[k] = ps[k].e;
    for (auto& f : fs) { std::vector<int> v(ps.size()); for (size_t k = 0; k < ps.size(); k++) v[k] = f.f(ps[k]);
        auto chi = [&](const std::vector<bool>& L) { std::vector<double> all(f.K, 0), ev(f.K, 0); for (size_t k = 0; k < v.size(); k++) { all[v[k]]++; if (L[k]) ev[v[k]]++; } double c = 0; for (int x = 0; x < f.K; x++) if (all[x] > 0) { double e = E * all[x] / v.size(); c += (ev[x] - e) * (ev[x] - e) / e; } return c; };
        double c0 = chi(lab); int ge = 0; auto L = lab; for (int t = 0; t < 10000; t++) { std::shuffle(L.begin(), L.end(), rng); ge += chi(L) >= c0; }
        std::vector<double> all(f.K, 0), ev(f.K, 0); for (size_t k = 0; k < v.size(); k++) { all[v[k]]++; if (lab[k]) ev[v[k]]++; } int top = 0; double tz = -1e9; for (int x = 0; x < f.K; x++) if (all[x] > 0) { double e = E * all[x] / v.size(), z = (ev[x] - e) / std::sqrt(e); if (z > tz) { tz = z; top = x; } }
        std::printf("%-48s chi2 %6.1f  p %.4f   most over-represented value %d (%.0f vs %.1f)\n", f.n, c0, (ge + 1.0) / 10001, top, ev[top], E * all[top] / v.size()); std::fflush(stdout); }
}
