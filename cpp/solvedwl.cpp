// Word-length profile per segment (solved and unsolved): Cicada's own style variance vs the unsolved anomaly.
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    Corpus C(TR); int S = *std::max_element(C.seg.begin(), C.seg.end());
    std::printf("seg  words  mean   sd/sqrt(n)  2-rune%%  1-rune%%  >=7%%\n");
    for (int s = 0; s <= S; s++) { auto [a, b] = C.seg_range(s); std::vector<int> L; int cur = -1;
        for (int i = a; i < b; i++) { if (C.word[i] != cur) { L.push_back(0); cur = C.word[i]; } L.back()++; }
        if (L.size() < 15) continue; double m = 0, v = 0, two = 0, one = 0, ge7 = 0; for (int x : L) { m += x; two += x == 2; one += x == 1; ge7 += x >= 7; } m /= L.size();
        for (int x : L) v += (x - m) * (x - m); v /= L.size();
        bool uns = s >= 7 && s <= 15;
        std::printf("%3d%s %5zu  %.2f  %.2f        %5.1f   %5.1f   %5.1f\n", s, uns ? "*" : " ", L.size(), m, std::sqrt(v / L.size()), 100 * two / L.size(), 100 * one / L.size(), 100 * ge7 / L.size()); }
    std::printf("(* = unsolved)\n");
}
