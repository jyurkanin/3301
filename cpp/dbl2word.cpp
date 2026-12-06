// The one doublet inside a 2-rune cipher word (attempts DS1).
#include <cstdio>
#include "lp.hpp"
using namespace lp;
int main() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { if (i - st == 2 && C.runes[st] == C.runes[st + 1]) { std::printf("seg %d page %d pos %d: ", s, C.page[st], st); for (int j = std::max(a, st - 12); j < std::min(b, i + 12); j++) std::printf("%s%s%s", j == st ? "[" : "", LAT[C.runes[j]], j == i - 1 ? "]" : (j + 1 < b && C.word[j] != C.word[j + 1] ? "." : "")); std::printf("\n"); } st = i; } } }
