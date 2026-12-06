// Community claim: of the 102 within-word lag-5 equal pairs, 11 are the rune S (index 15) vs ~3.5 expected.
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    Corpus C(TR); std::vector<int> cnt(29, 0), tot(29, 0); int n = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i + 5 < b; i++) if (C.word[i] == C.word[i + 5] && C.runes[i] == C.runes[i + 5]) { cnt[C.runes[i]]++; n++; } for (int i = a; i < b; i++) tot[C.runes[i]]++; }
    long T = 0; for (int x : tot) T += x;
    std::printf("lag-5 equal pairs: %d\n", n); for (int r = 0; r < 29; r++) if (cnt[r] >= 5) std::printf("  rune %d (%s): %d pairs, expected %.1f from its frequency\n", r, LAT[r], cnt[r], n * (double)tot[r] * tot[r] / ((double)T * T) * 29 / 1.0 / 29 * 29 / 29);
}
