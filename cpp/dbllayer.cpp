// Footprint of a slow second key layer in the doublet positions (attempts DL1). If a shift that is constant over
// blocks is added after a doublet-avoiding step, doublets can only occur where the shift steps. Tests (unsolved segs):
//  A  doublet rate (x chance 1/29) by pair position inside the word (between runes j-1 and j) and across word breaks;
//  B  period n = 2..12 counted from word, clause, line, paragraph, page or segment start, in runes or in non-F runes:
//     are doublets concentrated on one residue? chi-square of doublet residues vs all-pair residues, and the share of
//     doublets on the busiest residue; p from 2,000 random relabellings of which pairs are doublets.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR);
    std::vector<int> pi, dbl; // index of second rune of each adjacent pair in the unsolved segments
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { pi.push_back(i); dbl.push_back(C.runes[i] == C.runes[i - 1]); } }
    long D = 0; for (int x : dbl) D += x; std::printf("pairs %zu, doublets %ld (%.2fx chance)\n\n", pi.size(), D, D / (pi.size() / 29.0));
    // A
    std::printf("A: by pair position (second rune's position in its word; 0 = across a word break)\n");
    std::vector<long> n(12, 0), d(12, 0); for (size_t k = 0; k < pi.size(); k++) { int i = pi[k]; int j = C.word[i] != C.word[i - 1] ? 0 : std::min(C.wpos[i], 11); n[j]++; d[j] += dbl[k]; }
    for (int j = 0; j < 12; j++) if (n[j]) std::printf("  pos %2d%s: pairs %5ld  doublets %3ld  (%.2fx)\n", j, j == 11 ? "+" : " ", n[j], d[j], d[j] / (n[j] / 29.0));
    // B
    std::vector<std::vector<int>> unit = {C.word, C.clause, C.line, C.para, C.page, C.seg}; const char* UN[6] = {"word", "clause", "line", "paragraph", "page", "segment"};
    std::mt19937 rng(29); std::vector<int> perm = dbl;
    auto stat = [&](const std::vector<int>& res, int nn, const std::vector<int>& db, double& top) { std::vector<double> all(nn, 0), dd(nn, 0); double tot = 0; for (size_t k = 0; k < res.size(); k++) { all[res[k]]++; if (db[k]) { dd[res[k]]++; tot++; } }
        double chi = 0; top = 0; for (int r = 0; r < nn; r++) { double e = tot * all[r] / res.size(); chi += (dd[r] - e) * (dd[r] - e) / e; top = std::max(top, dd[r] / tot); } return chi; };
    std::printf("\nB: doublets by position mod n since the start of each unit (p from 2,000 relabellings; 132 tests)\n");
    struct R { double p, chi, top; std::string d; }; std::vector<R> out;
    for (int u = 0; u < 6; u++) for (int nf = 0; nf < 2; nf++) { std::vector<int> pos(pi.size()); { int cnt = 0; for (size_t k = 0; k < pi.size(); k++) { int i = pi[k]; if (k == 0 || unit[u][i] != unit[u][pi[k - 1]] || unit[u][i] != unit[u][i - 1]) {
                // count from the unit's first rune: recompute by scanning back
                int st = i; while (st > 0 && unit[u][st - 1] == unit[u][i] && C.seg[st - 1] == C.seg[i]) st--; cnt = 0; for (int q = st; q < i; q++) cnt += nf ? (C.runes[q] != F) : 1; }
              else cnt += nf ? (C.runes[i - 1] != F) : 1; pos[k] = cnt; } }
        for (int nn = 2; nn <= 12; nn++) { std::vector<int> res(pi.size()); for (size_t k = 0; k < pi.size(); k++) res[k] = pos[k] % nn; double top; double chi = stat(res, nn, dbl, top); int ge = 0;
            for (int t = 0; t < 2000; t++) { std::shuffle(perm.begin(), perm.end(), rng); double tp; ge += stat(res, nn, perm, tp) >= chi; }
            char b[120]; std::snprintf(b, sizeof b, "%s start, %s, n=%d", UN[u], nf ? "non-F runes" : "runes", nn); out.push_back({(ge + 1.0) / 2001, chi, top, b}); } }
    std::sort(out.begin(), out.end(), [](const R& a, const R& b) { return a.p < b.p; });
    int lt05 = 0; for (auto& r : out) lt05 += r.p < 0.05; std::printf("  tests with p < 0.05: %d of %zu (chance %.1f)\n  smallest:\n", lt05, out.size(), out.size() * 0.05);
    for (int k = 0; k < 6; k++) std::printf("  p %.4f  chi2 %.1f  busiest residue %.0f%% of doublets  [%s]\n", out[k].p, out[k].chi, 100 * out[k].top, out[k].d.c_str());
    std::printf("  a block layer with steps every n would put 100%% of doublets on one residue\n");
}
