// Is there one 3-term relation behind both echoes? (attempts L56J1). Within-word triples (c[i-6], c[i-5], c[i]); for
// every (a, b) in 29x29 and lag pair (5,6) plus other lag pairs (d1<d2<=8) for comparison, the most common value of
// c[i] - a c[i-d1] - b c[i-d2] (mod 29) and its excess over n/29. Statistic per lag pair: max z over (a, b, value).
// Null: runes shuffled within each word (keeps word composition), 200x; p for the max z.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } }
    auto scan = [](const std::vector<std::vector<int>>& ws, int d1, int d2, int& A, int& B, int& V, int& cnt, long& n) { n = 0; std::vector<int> h(29 * 29 * 29, 0);
        for (auto& w : ws) for (size_t i = d2; i < w.size(); i++) { n++; int x = w[i], y = w[i - d1], z = w[i - d2]; for (int a = 0; a < 29; a++) { int t = (x - a * y) % 29; for (int b = 0; b < 29; b++) { int v = ((t - b * z) % 29 + 29) % 29; h[(a * 29 + b) * 29 + v]++; } } }
        double best = -1e9; for (int a = 0; a < 29; a++) for (int b = 0; b < 29; b++) { if (a == 0 && b == 0) continue; for (int v = 0; v < 29; v++) { int c = h[(a * 29 + b) * 29 + v]; double e = n / 29.0, z = (c - e) / std::sqrt(e); if (z > best) { best = z; A = a; B = b; V = v; cnt = c; } } } return best; };
    std::mt19937 rng(56); std::printf("lags (d1,d2)  triples  best relation c[i] = a*c[i-d1] + b*c[i-d2] + v   count vs exp   max z   null max-z median / 95%% / max   p\n");
    for (int d2 = 2; d2 <= 8; d2++) for (int d1 = 1; d1 < d2; d1++) { if (!(d1 == 5 && d2 == 6) && d2 > 7) continue; int A, B, V, cnt; long n; double z0 = scan(W, d1, d2, A, B, V, cnt, n);
        std::vector<double> nz; auto Wp = W; for (int t = 0; t < (d1 == 5 && d2 == 6 ? 200 : 40); t++) { for (size_t k = 0; k < W.size(); k++) { Wp[k] = W[k]; std::shuffle(Wp[k].begin(), Wp[k].end(), rng); } int a, b, v, c; long m; nz.push_back(scan(Wp, d1, d2, a, b, v, c, m)); } std::sort(nz.begin(), nz.end()); int ge = 0; for (double x : nz) ge += x >= z0;
        std::printf("  (%d,%d)  %7ld   a=%2d b=%2d v=%2d                                  %4d vs %5.1f   %5.2f   %.2f / %.2f / %.2f   %.3f\n", d1, d2, n, A, B, V, cnt, n / 29.0, z0, nz[nz.size() / 2], nz[(int)(nz.size() * 0.95)], nz.back(), (ge + 1.0) / (nz.size() + 1)); std::fflush(stdout); }
}
