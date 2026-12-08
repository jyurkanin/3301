// Are some fillers made by the echo rules? (attempts ECHOF1). Echo hit inside a word: lag 5, c[i+5] = c[i]; lag 6, c[i+6] = 24 - 2c[i].
// The later rune of a hit is the candidate filler ("echo rune").
//  (1) excess hits over chance (pairs/29) per lag, with sd: how many echo runes are real at most, vs the ~0.4 fillers per word (PERM1)
//  (2) where the echo runes sit: excess by index from the word start and by distance from the word end
//  (3) doublets of echo runes with their stream neighbours (left, right; across word breaks too) vs runes at the same word positions in
//      non-hit pairs: inserted after the doublet step => doublets at the chance rate 1/29; before => at the pages' rate (~0.19x)
//  (4) words with a hit vs without: length distribution (excess of 7-8-rune words, PERM1 residual)
//  Plants: English + 0.4 fillers per word + flat key + doublet rule; a share phi of fillers are echo copies (lag-5 copy or lag-6 map of the
//  cipher rune 5/6 back, placed in the last two positions of the word), inserted before or after the doublet step.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using Words = std::vector<std::vector<int>>;
static std::mt19937 rng(56);
static std::uniform_real_distribution<double> U01(0, 1);
static int md(int x) { return ((x % 29) + 29) % 29; }
static bool hit(const std::vector<int>& w, int i, int d) { return d == 5 ? w[i + 5] == w[i] : w[i + 6] == md(24 - 2 * w[i]); }
static void doublet(Words& W) { int prev = -1; for (auto& w : W) for (auto& x : w) { if (x == prev && U01(rng) < 0.81) { int y; do y = rng() % 29; while (y == prev); x = y; } prev = x; } }
struct Res { double h5, n5, h6, n6; double dblEcho, adjEcho, dblCtl, adjCtl; std::map<int, std::pair<double, double>> byEnd, byStart; double w78hit, nhit, w78no, nno; };
static Res analyse(const Words& W) { Res r{}; // flatten for neighbours
    std::vector<int> flat; std::vector<std::pair<int, int>> at; for (size_t w = 0; w < W.size(); w++) for (size_t j = 0; j < W[w].size(); j++) { flat.push_back(W[w][j]); at.push_back({(int)w, (int)j}); }
    std::vector<size_t> start(W.size()); { size_t k = 0; for (size_t w = 0; w < W.size(); w++) { start[w] = k; k += W[w].size(); } }
    for (size_t w = 0; w < W.size(); w++) { auto& c = W[w]; int L = c.size(); bool any = false; for (int d : {5, 6}) for (int i = 0; i + d < L; i++) { bool h = hit(c, i, d); (d == 5 ? r.h5 : r.h6) += h; (d == 5 ? r.n5 : r.n6)++; int e = i + d; r.byEnd[L - 1 - e].first += h; r.byEnd[L - 1 - e].second++; r.byStart[e].first += h; r.byStart[e].second++;
            size_t g = start[w] + e; for (int side : {-1, 1}) { long nb = (long)g + side; if (nb < 0 || nb >= (long)flat.size()) continue; bool dbl = flat[nb] == flat[g]; if (h) { r.dblEcho += dbl; r.adjEcho++; } else { r.dblCtl += dbl; r.adjCtl++; } } if (h) any = true; }
        if (L >= 6) { if (any) { r.nhit++; r.w78hit += L == 7 || L == 8; } else { r.nno++; r.w78no += L == 7 || L == 8; } } }
    return r; }
static void report(const char* nm, const Res& r) { double e5 = r.n5 / 29, e6 = r.n6 / 29; double x5 = r.h5 - e5, x6 = r.h6 - e6;
    std::printf("\n== %s\n  (1) lag 5: %.0f hits / %.0f pairs, chance %.1f, excess %+.1f (sd %.1f); lag 6: %.0f / %.0f, chance %.1f, excess %+.1f (sd %.1f); total excess %.0f\n", nm, r.h5, r.n5, e5, x5, std::sqrt(e5), r.h6, r.n6, e6, x6, std::sqrt(e6), x5 + x6);
    std::printf("  (2) excess by distance of the echo rune from the word end:"); for (auto& [d, c] : r.byEnd) if (d <= 5) std::printf("  %d: %+.1f (z %+.1f)", d, c.first - c.second / 29, (c.first - c.second / 29) / std::sqrt(c.second / 29 * 28 / 29)); std::printf("\n");
    std::printf("      excess by index from the word start:              "); for (auto& [d, c] : r.byStart) if (d <= 11) std::printf("  %d: %+.1f (z %+.1f)", d, c.first - c.second / 29, (c.first - c.second / 29) / std::sqrt(c.second / 29 * 28 / 29)); std::printf("\n");
    std::printf("  (3) doublets of echo runes with neighbours: %.0f / %.0f = %.4f; same positions, non-hit pairs: %.0f / %.0f = %.4f; chance 1/29 = 0.0345\n", r.dblEcho, r.adjEcho, r.dblEcho / r.adjEcho, r.dblCtl, r.adjCtl, r.dblCtl / r.adjCtl);
    std::printf("  (4) words >= 6 runes: share of 7-8-rune words among words with a hit %.3f (n %.0f), without %.3f (n %.0f)\n", r.w78hit / r.nhit, r.nhit, r.w78no / r.nno, r.nno); std::fflush(stdout); }
// plant: English + fillers; phi of fillers are echo-made at the end (last or second-to-last) when the word is long enough; flat key;
// doublet rule; echo fillers inserted after (post = 1) or before (post = 0) the doublet step
static Words plant(const Words& E, double phi, bool post) { Words C; std::vector<std::vector<std::pair<int, int>>> ins(E.size()); // (position, lag) per word
    for (size_t w = 0; w < E.size(); w++) { std::vector<int> c; for (int x : E[w]) c.push_back(md(x + (int)(rng() % 29))); if (E[w].size() >= 2 && U01(rng) < 0.4) { int L = c.size(); if (U01(rng) < phi && L >= 5) { int d = U01(rng) < 0.5 ? 5 : 6; int pos = L - (U01(rng) < 0.5 ? 0 : 1); if (pos - d < 0) pos = L; if (pos - d >= 0) ins[w].push_back({pos, d}); else c.insert(c.begin() + rng() % (L + 1), rng() % 29); } else c.insert(c.begin() + rng() % (L + 1), rng() % 29); } C.push_back(c); }
    auto apply = [&] { for (size_t w = 0; w < C.size(); w++) for (auto [pos, d] : ins[w]) { if (pos > (int)C[w].size() || pos - d < 0) continue; int v = d == 5 ? C[w][pos - d] : md(24 - 2 * C[w][pos - d]); C[w].insert(C[w].begin() + pos, v); } };
    if (!post) { apply(); doublet(C); } else { doublet(C); apply(); } return C; }
int main() { Corpus C(TR); Words U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { U.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    report("UNSOLVED", analyse(U));
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); Words E(EW.begin() + 20000, EW.begin() + 20000 + U.size());
    // average plants over 30 replicates for (1),(3),(4); print one full report per configuration
    for (auto [phi, post] : std::vector<std::pair<double, bool>>{{0.0, false}, {0.15, false}, {0.15, true}, {0.3, true}}) { char nm[160]; std::snprintf(nm, sizeof nm, "PLANT: echo-made share of fillers %.2f, inserted %s the doublet step (one replicate shown)", phi, post ? "AFTER" : "BEFORE"); report(nm, analyse(plant(E, phi, post)));
        double ex = 0, de = 0, ae = 0, dc = 0, ac = 0; for (int t = 0; t < 30; t++) { Res r = analyse(plant(E, phi, post)); ex += (r.h5 - r.n5 / 29 + r.h6 - r.n6 / 29) / 30; de += r.dblEcho; ae += r.adjEcho; dc += r.dblCtl; ac += r.adjCtl; }
        std::printf("  mean of 30 replicates: total excess %.1f; echo-rune doublet rate %.4f vs control %.4f\n", ex, de / ae, dc / ac); } }
