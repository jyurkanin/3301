// Repeated whole cipher words (attempts PERM5). Under a flat keystream a cipher word recurs only by chance. Count pairs of identical words
// (same runes) by word length, within a paragraph / within a segment / anywhere, against nulls (doublet-rule random runes, same layout,
// 1,000x). List every repeated word of >= 3 runes with its positions (segment, paragraph, word index) and distances.
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct W { std::vector<int> r; int seg, para, idx, page, line; };
int main() { Corpus C(TR); std::vector<W> Ws; int idx = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { Ws.push_back({std::vector<int>(C.runes.begin() + st, C.runes.begin() + i), s, C.para[st], idx++, C.page[st], C.line[st]}); st = i; } }
    auto count = [](const std::vector<W>& V, int scope, std::map<int, double>& byL) { // scope 0 para, 1 seg, 2 all; pairs of identical words
        std::map<std::pair<long, std::vector<int>>, int> c; for (auto& w : V) { long key = scope == 0 ? w.para : scope == 1 ? w.seg : 0; c[{key, w.r}]++; } for (auto& [k, n] : c) byL[std::min<int>(k.second.size(), 6)] += n * (n - 1) / 2.0; };
    std::mt19937 rng(77); std::uniform_real_distribution<double> u(0, 1);
    const char* SC[3] = {"within paragraph", "within segment", "anywhere"};
    for (int scope = 0; scope < 3; scope++) { std::map<int, double> o, m, q; count(Ws, scope, o); const int NR = 1000; for (int t = 0; t < NR; t++) { auto V = Ws; int prev = -1; for (auto& w : V) for (auto& x : w.r) { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; prev = x; } std::map<int, double> b; count(V, scope, b); for (int L = 1; L <= 6; L++) { m[L] += b[L] / NR; q[L] += b[L] * b[L] / NR; } }
        std::printf("identical word pairs %-17s", SC[scope]); for (int L = 1; L <= 6; L++) { double sd = std::sqrt(std::max(1e-9, q[L] - m[L] * m[L])); std::printf(" | L=%d%s %3.0f (null %6.2f, z %+5.1f)", L, L == 6 ? "+" : "", o[L], m[L], (o[L] - m[L]) / sd); } std::printf("\n"); }
    std::map<std::vector<int>, std::vector<int>> occ; for (size_t k = 0; k < Ws.size(); k++) if (Ws[k].r.size() >= 3) occ[Ws[k].r].push_back(k);
    std::printf("\nrepeated words of >= 3 runes (latin; occurrences as seg/para/word#/page/line):\n"); for (auto& [r, ks] : occ) if (ks.size() > 1) { std::string s; for (int x : r) { s += LAT[x]; s += '-'; } s.pop_back(); std::printf("  %-28s x%zu:", s.c_str(), ks.size()); for (int k : ks) std::printf("  s%d/p%d/w%d/pg%d/l%d", Ws[k].seg, Ws[k].para, Ws[k].idx, Ws[k].page, Ws[k].line); std::printf("   gaps(words):"); for (size_t j = 1; j < ks.size(); j++) std::printf(" %d", ks[j] - ks[j - 1]); std::printf("\n"); } }
