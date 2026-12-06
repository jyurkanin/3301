#include <cstdio>
#include "lp.hpp"
using namespace lp;
int main() {
    Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    std::vector<std::tuple<int, int, int>> W; int cur = -1, st = 0;
    for (size_t i = 0; i <= C.runes.size(); i++) { if (i == C.runes.size() || C.word[i] != cur) { if (cur >= 0) W.push_back({(int)i - st, st, C.seg[st]}); if (i < C.runes.size()) { cur = C.word[i]; st = i; } } }
    std::sort(W.begin(), W.end(), std::greater<>());
    for (int k = 0; k < 15; k++) { auto [len, s, seg] = W[k]; std::printf("len %2d  pos %5d  seg %2d  page %2d  prev-rune %-3s  ", len, s, seg, C.page[s], s ? LAT[C.runes[s - 1]] : "-");
        for (int i = s; i < s + len; i++) std::printf("%s.", LAT[C.runes[i]]); std::printf("\n"); }
}
