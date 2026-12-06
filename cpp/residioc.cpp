// Feedback fingerprint (attempts RK2). If c_i = p_i + k_i + a*c_(i-j) (any sign of p, k), the residual d_i = c_i - a*c_(i-j) is p_i +/- k_i:
// IoC ~1.045 for an English running key, ~1.77 for English under a constant key, 1.00 for a flat key. Scan j = 1..30, a = 1..28 (and the
// affine d_i = c_i - a*c_(i-j) - b is the same IoC for every b). Whole unsolved stream (segments concatenated, residual only within a segment)
// and within words only. IoC excluding value 0 at j = 1 too (the doublet deficit depletes d = 0 when a = 1). Null: max over the 840 cells for
// iid uniform runes with the repeat repair (flat key), 40x. Cells with fewer than 400 pairs are skipped.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Cell { double ioc; int j, a; };
static Cell scan(const std::vector<std::vector<int>>& segs, const std::vector<std::vector<int>>& wid, bool inword, bool skip0) { Cell best{0, 0, 0};
    for (int j = 1; j <= 30; j++) for (int a = 1; a < 29; a++) { double h[29] = {0}, n = 0;
        for (size_t s = 0; s < segs.size(); s++) { auto& c = segs[s]; for (size_t i = j; i < c.size(); i++) { if (inword && wid[s][i] != wid[s][i - j]) continue; int d = ((c[i] - a * c[i - j]) % 29 + 29) % 29; if (skip0 && d == 0) continue; h[d]++; n++; } }
        if (n < 400) continue; double t = 0; for (double x : h) t += x * (x - 1); double io = (skip0 ? 28.0 : 29.0) * t / (n * (n - 1)); if (io > best.ioc) best = {io, j, a}; }
    return best; }
int main() { Corpus C(TR); std::vector<std::vector<int>> S, W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); S.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); W.push_back(std::vector<int>(C.word.begin() + a, C.word.begin() + b)); }
    std::mt19937 rng(5);
    auto sim = [&]() { std::vector<std::vector<int>> o; for (auto& s : S) { std::vector<int> c; int prev = -1; for (size_t i = 0; i < s.size(); i++) { int x = rng() % 29; if (x == prev && rng() % 100 < 81) x = rng() % 29; c.push_back(x); prev = x; } o.push_back(c); } return o; };
    for (int inword = 0; inword < 2; inword++) for (int skip0 = 0; skip0 < 2; skip0++) { Cell r = scan(S, W, inword, skip0); std::vector<double> nv; for (int k = 0; k < 40; k++) nv.push_back(scan(sim(), W, inword, skip0).ioc); std::sort(nv.begin(), nv.end());
        int ge = 0; for (double x : nv) ge += x >= r.ioc; std::printf("%s, %s: max residual IoC %.4f at lag %d, a = %d | flat-key null max-of-840: median %.4f, max %.4f (p %.3f)\n", inword ? "within words" : "whole segments", skip0 ? "value 0 excluded" : "all values", r.ioc, r.j, r.a, nv[20], nv.back(), (ge + 1.0) / 41); }
    std::printf("(English running key as residual: IoC ~1.045; English under a constant key: ~1.77)\n"); }
