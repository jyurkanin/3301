// Doublets at line breaks (attempts DL2). Exp 2 noted 4 doublets across line breaks vs ~20 expected. Recount: adjacencies within segments by
// kind (inside a word / across a word separator on the same line / across a line break / across a page break), doublets and rate each.
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); double n[4] = {0}, d[4] = {0}; const char* nm[4] = {"inside word", "separator, same line", "line break", "page break"}; double lbw = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { int k = C.page[i] != C.page[i - 1] ? 3 : C.line[i] != C.line[i - 1] ? 2 : C.word[i] != C.word[i - 1] ? 1 : 0; if (k >= 2) lbw += C.word[i] == C.word[i - 1]; n[k]++; d[k] += C.runes[i] == C.runes[i - 1]; } }
    double D = d[0] + d[1] + d[2] + d[3], N = n[0] + n[1] + n[2] + n[3]; std::printf("all: %.0f doublets / %.0f (%.4f)\n", D, N, D / N);
    for (int k = 0; k < 4; k++) { double e = n[k] * D / N; std::printf("  %-22s %5.0f adjacencies, %3.0f doublets (%.4f); expected at the overall rate %.1f; Poisson p(<=obs) %.3f\n", nm[k], n[k], d[k], d[k] / n[k], e, [&] { double p = 0, t = std::exp(-e); for (int j = 0; j <= d[k]; j++) { p += t; t *= e / (j + 1); } return p; }()); }
    std::printf("line/page breaks that split a word (hyphen-free wraps): %.0f\n", lbw); }
