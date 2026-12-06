// Line-start anomaly follow-up (attempts LS1), step .
#include <cstdio>
#include <cmath>
#include "lp.hpp"
using namespace lp;
int main() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    double h[3][29] = {{0}}; int n[3] = {0};
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) if (i == a || C.line[i] != C.line[i - 1]) {
        int k = (i == a || C.page[i] != C.page[i - 1]) ? 0 : (C.word[i] != C.word[i - 1]) ? 1 : 2; h[k][C.runes[i]]++; n[k]++; } }
    const char* K[3] = {"page/segment start", "line starts a word", "line starts mid-word"};
    for (int k = 0; k < 3; k++) { double t = 0; for (double x : h[k]) t += x * (x - 1); std::printf("%-22s n %3d IoC %.3f :", K[k], n[k], n[k] > 1 ? 29 * t / (n[k] * (n[k] - 1.0)) : 0); for (int r = 0; r < 29; r++) if (h[k][r] >= 0.0) std::printf(" %s%d", LAT[r], (int)h[k][r]); std::printf("\n"); } }
