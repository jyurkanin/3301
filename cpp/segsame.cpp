// Is every unsolved segment the same cipher? Per segment: doublet rate (vs 1/29), IoC, mean word length, 2-rune share,
// and the word-internal lag-5 echo (equal runes 5 apart inside words, vs 1/29). Also the solved sections for contrast.
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR);
    std::printf("seg  runes  doublets (x chance)  IoC(x29)  mean len  2-rune%%  lag-5 in-word equal (x chance, pairs)\n");
    for (int s = 0; s < C.nseg; s++) { auto [a, b] = C.seg_range(s); if (a < 0 || b - a < 50) continue; long n = b - a, d = 0; std::vector<double> h(29, 0);
        for (int i = a; i < b; i++) { h[C.runes[i]]++; if (i > a) d += C.runes[i] == C.runes[i - 1]; } double ic = 0; for (double c : h) ic += c * (c - 1); ic = ic / ((double)n * (n - 1)) * 29;
        std::vector<int> L; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) L.push_back(0); L.back()++; } double ml = (double)n / L.size(); int two = 0; for (int x : L) two += x == 2;
        long e5 = 0, p5 = 0; for (int i = a; i + 5 < b; i++) if (C.word[i] == C.word[i + 5]) { p5++; e5 += C.runes[i] == C.runes[i + 5]; }
        std::printf("%3d%s %6ld  %4ld (%.2fx)          %.3f    %.2f      %4.1f    %.2fx (%ld)\n", s, (s >= 7 && s <= 15) ? "*" : " ", n, d, d / ((n - 1) / 29.0), ic, ml, 100.0 * two / L.size(), p5 ? e5 / (p5 / 29.0) : 0, p5); }
    std::printf("* = unsolved\n"); }
