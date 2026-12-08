// Words with an internal doublet (two equal adjacent runes). The cipher avoids doublets (23 across 2,918 word joins vs 100.6 for random order),
// so a doublet inside a word marks something the key did not produce normally: a filler rune, a literal, or a whole filler word.
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); long pairs = 0, dbl = 0, words = 0; std::vector<int> byLen(16, 0), nByLen(16, 0);
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a;
        for (int i = a; i < b; i++) if (i + 1 == b || C.word[i + 1] != C.word[i]) { int L = i + 1 - st; words++; nByLen[std::min(L, 15)]++; int nd = 0; for (int q = st; q < i; q++) { pairs++; if (C.runes[q] == C.runes[q + 1]) { dbl++; nd++; } }
                if (nd) { byLen[std::min(L, 15)]++; std::string w; for (int q = st; q <= i; q++) w += LAT[C.runes[q]] + std::string(q < i ? "-" : ""); std::printf("  seg %2d page %2d  %s\n", s, C.page[st], w.c_str()); } st = i + 1; } }
    std::printf("inside-word doublets: %ld of %ld adjacent pairs (%.2f%%; random runes would give %.2f%% = %.0f)\n", dbl, pairs, 100.0 * dbl / pairs, 100.0 / 29, pairs / 29.0);
    std::printf("words containing one, by length:"); for (int L = 2; L <= 15; L++) if (nByLen[L]) std::printf(" %d:%d/%d", L, byLen[L], nByLen[L]); std::printf("\n"); }
