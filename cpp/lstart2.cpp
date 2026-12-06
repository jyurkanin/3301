// Line-start anomaly follow-up (attempts LS1), step 2.
#include <cstdio>
#include <cmath>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static double ioc(const double* h) { double n = 0, t = 0; for (int i = 0; i < 29; i++) { n += h[i]; t += h[i] * (h[i] - 1); } return n > 1 ? 29 * t / (n * (n - 1)) : 1; }
int main() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    double endw[29] = {0}, endall[29] = {0}; std::map<int, std::vector<int>> bypage; std::vector<int> lnum, rr; int lip = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { if (C.page[i] != C.page[i - 1]) lip = 0; else if (C.line[i] != C.line[i - 1]) lip++;
        if (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) { endall[C.runes[i - 1]]++; if (C.word[i] != C.word[i - 1]) { endw[C.runes[i - 1]]++; bypage[C.page[i]].push_back(C.runes[i]); lnum.push_back(lip); rr.push_back(C.runes[i]); } } } }
    std::printf("last rune of the previous line: before a word-start line IoC %.3f (n %.0f); before any line IoC %.3f\n", ioc(endw), [&] { double n = 0; for (double x : endw) n += x; return n; }(), ioc(endall));
    // concentration: per page count of word-start lines and the leave-one-page-out IoC range
    double full[29] = {0}; for (int x : rr) full[x]++; double lo = 9, hi = 0; int worst = -1;
    for (auto& [p, v] : bypage) { double h[29]; for (int r = 0; r < 29; r++) h[r] = full[r]; for (int x : v) h[x]--; double q = ioc(h); if (q < lo) { lo = q; worst = p; } hi = std::max(hi, q); }
    std::printf("word-start lines on %zu pages; leave-one-page-out IoC %.3f .. %.3f (dropping page %d gives the lowest)\n", bypage.size(), lo, hi, worst);
    // line number within page: same-line-number groups (key tied to line index?) -> pooled within-group coincidence rate vs shuffled line numbers
    auto coinc = [&](const std::vector<int>& L) { double c = 0, n = 0; for (size_t i = 0; i < rr.size(); i++) for (size_t j = i + 1; j < rr.size(); j++) if (L[i] == L[j]) { n++; c += rr[i] == rr[j]; } return 29 * c / n; };
    double obs = coinc(lnum); std::mt19937 rng(3); int ge = 0, NS = 4000; auto L2 = lnum; for (int r = 0; r < NS; r++) { std::shuffle(L2.begin(), L2.end(), rng); ge += coinc(L2) >= obs; }
    std::printf("same line number within page: coincidence x29 %.3f; p vs shuffled line numbers %.4f\n", obs, (ge + 1.0) / (NS + 1)); }
