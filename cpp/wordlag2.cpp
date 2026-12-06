// Breakdown of the within-word lag-5 coincidence excess: by word length, by start position, by segment,
// and whether the pair crosses nothing else (also check lag 5 for pairs NOT in the same word).
#include <cstdio>
#include <map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    Corpus C(TR); const int d = 5;
    std::map<int, std::pair<int, int>> byLen, byPos, bySeg; long cw = 0, nw = 0, cx = 0, nx = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s);
        for (int i = a; i + d < b; i++) { bool same = C.word[i] == C.word[i + d]; bool eq = C.runes[i] == C.runes[i + d];
            if (!same) { nx++; cx += eq; continue; }
            nw++; cw += eq; int st = i; while (st > a && C.word[st - 1] == C.word[i]) st--; int en = i; while (en + 1 < b && C.word[en + 1] == C.word[i]) en++;
            int L = en - st + 1; byLen[std::min(L, 12)].first += eq; byLen[std::min(L, 12)].second++; byPos[i - st].first += eq; byPos[i - st].second++; bySeg[s].first += eq; bySeg[s].second++; } }
    std::printf("lag 5 same word: %ld/%ld = %.4f (exp %.1f); different words: %ld/%ld = %.4f (exp %.1f)\n", cw, nw, (double)cw / nw, nw / 29.0, cx, nx, (double)cx / nx, nx / 29.0);
    std::printf("by word length (12 = 12+):"); for (auto [k, v] : byLen) std::printf("  L%d %d/%d (exp %.1f)", k, v.first, v.second, v.second / 29.0); std::printf("\n");
    std::printf("by first position in word:"); for (auto [k, v] : byPos) std::printf("  %d: %d/%d (%.1f)", k, v.first, v.second, v.second / 29.0); std::printf("\n");
    std::printf("by segment:"); for (auto [k, v] : bySeg) std::printf("  s%d %d/%d (%.1f)", k, v.first, v.second, v.second / 29.0); std::printf("\n");
}
