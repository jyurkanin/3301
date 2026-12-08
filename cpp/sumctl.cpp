// Control for THE1 (A): share of GP pair sums divisible by 3 / 6 / 12 for 2-rune words vs other adjacent rune pairs (inside longer words,
// across word breaks) in the unsolved text, and 2-rune words in the solved cipher (segments 0-6, 10, 16 where present).
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); struct Acc { long n = 0, m3 = 0, m6 = 0, m12 = 0; void add(int x, int y) { long s = GP[x] + GP[y]; n++; m3 += s % 3 == 0; m6 += s % 6 == 0; m12 += s % 12 == 0; } } two, inner, cross, solved2, wpos[4];
    auto unsolved = [](int s) { return s == 7 || s == 8 || s == 9 || s == 11 || s == 12 || s == 13 || s == 14 || s == 15; };
    for (int s = 0; s <= 17; s++) { std::pair<int, int> r; try { r = C.seg_range(s); } catch (...) { continue; } auto [a, b] = r; if (b <= a) continue; int st = a;
        for (int i = a; i < b; i++) { bool end = i + 1 == b || C.word[i + 1] != C.word[i];
            if (unsolved(s) && i + 1 < b) { if (end) cross.add(C.runes[i], C.runes[i + 1]); else { inner.add(C.runes[i], C.runes[i + 1]); int L = 0; for (int q = st; q < b && C.word[q] == C.word[st]; q++) L++; if (L >= 3) wpos[std::min(3, i - st)].add(C.runes[i], C.runes[i + 1]); } }
            if (end) { int L = i + 1 - st; if (L == 2) { if (unsolved(s)) two.add(C.runes[st], C.runes[st + 1]); else solved2.add(C.runes[st], C.runes[st + 1]); } st = i + 1; } } }
    // expectation from cipher unigrams with independent draws
    auto pr = [](const Acc& A, const char* n) { double p3 = (double)A.m3 / A.n, p6 = (double)A.m6 / A.n, p12 = (double)A.m12 / A.n; std::printf("  %-34s n %5ld   %%3: %.3f   %%6: %.3f   %%12: %.3f\n", n, A.n, p3, p6, p12); };
    pr(two, "unsolved 2-rune words"); pr(inner, "unsolved inside-word adjacent pairs"); pr(cross, "unsolved pairs across word breaks"); pr(solved2, "solved-section 2-rune cipher words");
    pr(wpos[0], "  inside words >=3: runes 1-2"); pr(wpos[1], "  inside words >=3: runes 2-3"); pr(wpos[2], "  inside words >=3: runes 3-4"); pr(wpos[3], "  inside words >=3: later");
    double p = (double)inner.m12 / inner.n; double z = (two.m12 - two.n * p) / std::sqrt(two.n * p * (1 - p)); double p3 = (double)inner.m3 / inner.n; double z3 = (two.m3 - two.n * p3) / std::sqrt(two.n * p3 * (1 - p3));
    std::printf("  2-rune words vs inside-word pairs: %%3 z %+.2f, %%12 z %+.2f\n", z3, z); }
