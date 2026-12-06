// Per-segment profile of the unsolved sections, with heterogeneity tests:
// doublet leak ratio, mean word length, 2-rune word share, IoC. Plus the first words of each segment (title candidates).
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    double totd = 0, totp = 0, totw = 0, totlen = 0, tot2 = 0;
    struct S { int seg; double d, p, w, len, two, ioc; }; std::vector<S> v;
    for (int s : U) { auto [a, b] = C.seg_range(s); double d = 0, p = 0; std::vector<int> cnt(N, 0);
        for (int i = a; i < b; i++) { cnt[C.runes[i]]++; if (i > a) { p++; d += C.runes[i] == C.runes[i - 1]; } }
        double w = 0, two = 0; int cur = -1, len = 0; for (int i = a; i <= b; i++) { if (i == b || C.word[i] != cur) { if (len) { w++; two += len == 2; } if (i < b) { cur = C.word[i]; len = 0; } } if (i < b) len++; }
        double n = b - a, ic = 0; for (int c : cnt) ic += (double)c * (c - 1); ic = ic * N / (n * (n - 1));
        v.push_back({s, d, p, w, n, two, ic}); totd += d; totp += p; totw += w; totlen += n; tot2 += two; }
    double rate = totd / totp, ml = totlen / totw, p2 = tot2 / totw;
    double chiD = 0, chi2w = 0;
    std::printf("seg   runes words | doublets(exp at pooled rate) ratio | mean wordlen | 2-rune%% | IoC\n");
    for (auto& s : v) { double e = s.p * rate; chiD += (s.d - e) * (s.d - e) / e; double e2 = s.w * p2; chi2w += (s.two - e2) * (s.two - e2) / (e2 * (1 - p2));
        std::printf("%3d %7.0f %5.0f | %3.0f (%5.1f) %5.2f | %5.2f | %5.1f | %.3f\n", s.seg, s.len, s.w, s.d, e, s.d / (s.p / 29), s.len / s.w, 100 * s.two / s.w, s.ioc); }
    std::printf("heterogeneity: doublets chi2 %.1f (7 df, 5%% crit 14.1); 2-rune share chi2 %.1f (7 df)\n", chiD, chi2w);
    // first two words of each unsolved segment (lengths)
    std::printf("first words (rune lengths) of each segment:");
    for (int s : U) { auto [a, b] = C.seg_range(s); std::vector<int> L; int cur = C.word[a], len = 0; for (int i = a; i < b && L.size() < 4; i++) { if (C.word[i] != cur) { L.push_back(len); cur = C.word[i]; len = 0; } len++; }
        std::printf("  s%d:", s); for (int x : L) std::printf(" %d", x); }
    std::printf("\n");
}
