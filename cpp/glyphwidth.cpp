// Is the line-start anomaly (LS1) a typesetting effect? (attempts GW1). If the pages were set to a fixed line width, a line breaks when the
// next rune doesn't fit, so wide glyphs start lines more often. Estimate each rune's relative width from the text alone: full lines (not the
// last line of a page / paragraph / segment, and at least 85% of the page's longest line in runes) should all have about the same width, so
// least squares on sum_r n_lr w_r + s_l w_sep = 1 (s_l = word separators in the line). Then correlate the fitted widths with the line-start
// excess (observed - expected at line position 0, all sections), with a permutation p over runes; and repeat the line-start test on the solved
// sections with the width ranking fixed in advance.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static bool solve(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double>& x) { int n = b.size(); for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r; std::swap(A[c], A[p]); std::swap(b[c], b[p]); if (std::fabs(A[c][c]) < 1e-12) return false;
        for (int r = 0; r < n; r++) if (r != c) { double f = A[r][c] / A[c][c]; for (int k = c; k < n; k++) A[r][k] -= f * A[c][k]; b[r] -= f * b[c]; } } x.resize(n); for (int c = 0; c < n; c++) x[c] = b[c] / A[c][c]; return true; }
static double pearson(const std::vector<double>& a, const std::vector<double>& b) { double ma = 0, mb = 0; int n = a.size(); for (int i = 0; i < n; i++) { ma += a[i]; mb += b[i]; } ma /= n; mb /= n; double s = 0, sa = 0, sb = 0; for (int i = 0; i < n; i++) { s += (a[i] - ma) * (b[i] - mb); sa += (a[i] - ma) * (a[i] - ma); sb += (b[i] - mb) * (b[i] - mb); } return s / std::sqrt(sa * sb); }
int main() { Corpus C(TR); size_t T = C.runes.size();
    // lines: [start, end) in rune indices
    std::vector<std::pair<size_t, size_t>> L; size_t st = 0; for (size_t i = 1; i <= T; i++) if (i == T || C.line[i] != C.line[i - 1] || C.page[i] != C.page[i - 1]) { L.push_back({st, i}); st = i; }
    std::map<int, int> pagemax; for (auto [a, b] : L) pagemax[C.page[a]] = std::max(pagemax[C.page[a]], (int)(b - a));
    std::vector<std::vector<double>> rows; for (size_t li = 0; li < L.size(); li++) { auto [a, b] = L[li]; bool last = li + 1 == L.size() || C.page[L[li + 1].first] != C.page[a] || C.para[L[li + 1].first] != C.para[a] || C.seg[L[li + 1].first] != C.seg[a];
        if (last || (b - a) < 0.85 * pagemax[C.page[a]]) continue; std::vector<double> r(30, 0); for (size_t i = a; i < b; i++) { r[C.runes[i]]++; if (i > a && C.word[i] != C.word[i - 1]) r[29]++; } rows.push_back(r); }
    std::vector<std::vector<double>> A(30, std::vector<double>(30, 0)); std::vector<double> bb(30, 0); for (auto& r : rows) for (int i = 0; i < 30; i++) { bb[i] += r[i]; for (int j = 0; j < 30; j++) A[i][j] += r[i] * r[j]; }
    for (int i = 0; i < 30; i++) A[i][i] += 1e-3; std::vector<double> w; solve(A, bb, w); double mw = 0; for (int r = 0; r < 29; r++) mw += w[r]; mw /= 29;
    double rss = 0, tss = 0, my = 1; for (auto& r : rows) { double y = 0; for (int i = 0; i < 30; i++) y += r[i] * w[i]; rss += (1 - y) * (1 - y); } (void)tss; (void)my;
    std::printf("%zu full lines used; fitted widths (relative to the mean rune), separator %.2f; rms line-width error %.3f\n ", rows.size(), w[29] / mw, std::sqrt(rss / rows.size()));
    std::vector<int> ord(29); for (int r = 0; r < 29; r++) ord[r] = r; std::sort(ord.begin(), ord.end(), [&](int a, int b) { return w[a] > w[b]; }); for (int r : ord) std::printf(" %s%.2f", LAT[r], w[r] / mw); std::printf("\n");
    // line-start excess at position 0 (not page starts), by section group, against same-word-position pools
    auto excess = [&](bool unsolved) { std::vector<double> ex(29, 0); double pI[29] = {0}, pM[29] = {0}, nI = 0, nM = 0; std::vector<std::pair<int, bool>> ls; auto inU = [&](int s) { return s == 7 || s == 8 || s == 9 || (s >= 11 && s <= 15); };
        for (size_t i = 1; i < T; i++) { if (inU(C.seg[i]) != unsolved || C.seg[i] != C.seg[i - 1]) continue; bool ws = C.word[i] != C.word[i - 1]; (ws ? pI : pM)[C.runes[i]]++; (ws ? nI : nM)++; if (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) ls.push_back({C.runes[i], ws}); }
        for (auto [r, ws] : ls) { ex[r] += 1; for (int q = 0; q < 29; q++) ex[q] -= ws ? pI[q] / nI : pM[q] / nM; } return std::make_pair(ex, ls); };
    std::vector<double> wv(w.begin(), w.begin() + 29); std::mt19937 rng(2);
    for (int u = 1; u >= 0; u--) { auto [ex, ls] = excess(u); double r = pearson(wv, ex); int ge = 0; auto e2 = ex; for (int k = 0; k < 20000; k++) { std::shuffle(e2.begin(), e2.end(), rng); ge += pearson(wv, e2) >= r; }
        double mwid = 0; for (auto [x, ws] : ls) mwid += w[x] / mw; mwid /= ls.size();
        std::printf("%s: %zu line starts; correlation of fitted width with line-start excess r = %+.3f (permutation p %.4f); mean width of line-start runes %.3f\n", u ? "unsolved" : "solved  ", ls.size(), r, (ge + 1.0) / 20001, mwid); } }
