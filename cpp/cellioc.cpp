// Any key that is a fixed table over page positions (attempts GK2; key-blind generalisation of GK1). If k = T(cell) for the same table on
// every page, runes in the same cell on different pages share a key, so their equal-pair rate is English-like (IoC ~1.7) instead of 1.0.
// Cells: (line in page, rune column), (line, slot column counting separators), rune index within the page. Unsolved pages only (whole
// pages inside segments 7-15 excluding 10). Statistic: IoC x 29 over all same-cell pairs from different pages. Null: shuffle which page a
// line's runes come from is not needed; the expected value under any flat key is 1 exactly, and we report the binomial z plus a
// permutation null (runes shuffled over the unsolved text, 1,000x). Plant: English through a random cell table, fillers in 40% of words.
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); std::vector<int> R; std::vector<long> K[3]; auto inU = [](int s) { return s == 7 || s == 8 || s == 9 || (s >= 11 && s <= 15); };
    std::map<int, bool> pageU; for (size_t i = 0; i < C.runes.size(); i++) { int p = C.page[i]; bool u = inU(C.seg[i]); if (!pageU.count(p)) pageU[p] = u; else pageU[p] = pageU[p] && u; }
    int col = 0, slot = 0, idx = 0, ln = 0; for (size_t i = 0; i < C.runes.size(); i++) { bool np = i == 0 || C.page[i] != C.page[i - 1], nl = np || C.line[i] != C.line[i - 1];
        if (np) { idx = 0; ln = 0; } else if (nl) ln++; if (nl) { col = 0; slot = 0; } else { col++; slot += 1 + (C.word[i] != C.word[i - 1]); }
        if (pageU[C.page[i]]) { R.push_back(C.runes[i]); K[0].push_back((long)ln * 1000 + col); K[1].push_back((long)ln * 1000 + slot); K[2].push_back(idx); } idx++; }
    std::vector<int> pg; for (size_t i = 0; i < C.runes.size(); i++) if (pageU[C.page[i]]) pg.push_back(C.page[i]);
    auto stat = [&](const std::vector<int>& r, int k) { std::map<long, std::vector<std::pair<int, int>>> cells; for (size_t i = 0; i < r.size(); i++) cells[K[k][i]].push_back({pg[i], r[i]}); double eq = 0, tot = 0;
        for (auto& [c, v] : cells) for (size_t a = 0; a < v.size(); a++) for (size_t b = a + 1; b < v.size(); b++) if (v[a].first != v[b].first) { tot++; eq += v[a].second == v[b].second; } return std::make_pair(eq / tot * 29, tot); };
    const char* nm[3] = {"(line, rune column)", "(line, slot column)", "index within page"}; int np = 0; for (auto& [p, u] : pageU) np += u; std::printf("%zu runes on %d whole unsolved pages\n", R.size(), np);
    std::mt19937 rng(3); for (int k = 0; k < 3; k++) { auto [o, tot] = stat(R, k); double m = 0, s2 = 0; auto v = R; for (int t = 0; t < 300; t++) { std::shuffle(v.begin(), v.end(), rng); double x = stat(v, k).first; m += x / 300; s2 += x * x / 300; } double sd = std::sqrt(s2 - m * m);
        // plant: English, key = random table per cell, keep the pages' cell layout (fillers would occupy cells too, so they don't shift the key)
        auto E = english({"/home/justin/code/3301/data/english/walden.txt"}, 200000); std::map<long, int> T; std::vector<int> c(R.size()); std::uniform_real_distribution<double> u(0, 1);
        for (size_t i = 0; i < R.size(); i++) { if (!T.count(K[k][i])) T[K[k][i]] = rng() % 29; int p = u(rng) < 0.09 ? (int)(rng() % 29) : E[5000 + i]; c[i] = (p + T[K[k][i]]) % 29; }
        std::printf("%-22s pairs %.0f  pages IoC %.4f  null %.4f +- %.4f (z %+.1f)  plant %.3f\n", nm[k], tot, o, m, sd, (o - m) / sd, stat(c, k).first); } }
// (appended, GK2b) the slot-column excess: is it typesetting (line starts, word starts)? Statistic without column 0, and a null that
// shuffles runes only within classes (line start / word start / word interior), 300x.
struct GK2b { GK2b() { Corpus C(TR); auto inU = [](int s) { return s == 7 || s == 8 || s == 9 || (s >= 11 && s <= 15); }; std::map<int, bool> pageU; for (size_t i = 0; i < C.runes.size(); i++) { int p = C.page[i]; bool u = inU(C.seg[i]); if (!pageU.count(p)) pageU[p] = u; else pageU[p] = pageU[p] && u; }
    std::vector<int> R, pg, cls; std::vector<long> K[3]; int col = 0, slot = 0, idx = 0, ln = 0;
    for (size_t i = 0; i < C.runes.size(); i++) { bool np = i == 0 || C.page[i] != C.page[i - 1], nl = np || C.line[i] != C.line[i - 1]; if (np) { idx = 0; ln = 0; } else if (nl) ln++; if (nl) { col = 0; slot = 0; } else { col++; slot += 1 + (C.word[i] != C.word[i - 1]); }
        if (pageU[C.page[i]]) { R.push_back(C.runes[i]); pg.push_back(C.page[i]); cls.push_back(nl ? 0 : (i > 0 && C.word[i] != C.word[i - 1]) ? 1 : 2); K[0].push_back((long)ln * 1000 + col); K[1].push_back((long)ln * 1000 + slot); K[2].push_back(idx); } idx++; }
    auto stat = [&](const std::vector<int>& r, int k, bool skip0) { std::map<long, std::vector<std::pair<int, int>>> cells; for (size_t i = 0; i < r.size(); i++) if (!(skip0 && cls[i] == 0)) cells[K[k][i]].push_back({pg[i], r[i]}); double eq = 0, tot = 0;
        for (auto& [c, v] : cells) for (size_t a = 0; a < v.size(); a++) for (size_t b = a + 1; b < v.size(); b++) if (v[a].first != v[b].first) { tot++; eq += v[a].second == v[b].second; } return eq / tot * 29; };
    std::vector<std::vector<size_t>> byc(3); for (size_t i = 0; i < R.size(); i++) byc[cls[i]].push_back(i); std::mt19937 rng(4);
    const char* nm[3] = {"(line, rune column)", "(line, slot column)", "index within page"}; std::printf("\nGK2b: class-preserving null (line start / word start / interior)\n");
    for (int k = 0; k < 3; k++) for (int s0 = 0; s0 < 2; s0++) { double o = stat(R, k, s0), m = 0, s2 = 0; for (int t = 0; t < 300; t++) { auto v = R; for (auto& ix : byc) { std::vector<int> vals; for (size_t i : ix) vals.push_back(R[i]); std::shuffle(vals.begin(), vals.end(), rng); for (size_t j = 0; j < ix.size(); j++) v[ix[j]] = vals[j]; } double x = stat(v, k, s0); m += x / 300; s2 += x * x / 300; }
        std::printf("  %-22s %s  pages %.4f  null %.4f +- %.4f (z %+.1f)\n", nm[k], s0 ? "col 0 dropped" : "all cells    ", o, m, std::sqrt(s2 - m * m), (o - m) / std::sqrt(s2 - m * m)); } } } gk2b_run;
// (appended, GK3) table key plus a page shift: k = T(cell) + g(page). Same-cell runes on pages a, b differ by p' - p + (g_a - g_b), so per
// page pair the differences follow the English difference distribution QD shifted by one constant. Statistic: sum over page pairs of
// max_s sum log(29 QD(d - s)) (also the subtractive / Beaufort sign: QD is symmetric). Null: shuffles (100x); plant: random T and g.
struct GK3 { GK3() { Corpus C(TR); auto inU = [](int s) { return s == 7 || s == 8 || s == 9 || (s >= 11 && s <= 15); }; std::map<int, bool> pageU; for (size_t i = 0; i < C.runes.size(); i++) { int p = C.page[i]; bool u = inU(C.seg[i]); if (!pageU.count(p)) pageU[p] = u; else pageU[p] = pageU[p] && u; }
    std::vector<int> R, pg; std::vector<long> K[3]; int col = 0, slot = 0, idx = 0, ln = 0;
    for (size_t i = 0; i < C.runes.size(); i++) { bool np = i == 0 || C.page[i] != C.page[i - 1], nl = np || C.line[i] != C.line[i - 1]; if (np) { idx = 0; ln = 0; } else if (nl) ln++; if (nl) { col = 0; slot = 0; } else { col++; slot += 1 + (C.word[i] != C.word[i - 1]); }
        if (pageU[C.page[i]]) { R.push_back(C.runes[i]); pg.push_back(C.page[i]); K[0].push_back((long)ln * 1000 + col); K[1].push_back((long)ln * 1000 + slot); K[2].push_back(idx); } idx++; }
    auto E = english({"/home/justin/code/3301/data/english/walden.txt"}, 200000); double f[29] = {0}; for (int r : E) f[r] += 1.0 / E.size(); double LQ[29]; for (int d = 0; d < 29; d++) { double q = 0; for (int p = 0; p < 29; p++) q += f[p] * f[(p + d) % 29]; LQ[d] = std::log(29 * q); }
    std::map<int, int> pid; for (int p : pg) if (!pid.count(p)) { int n = pid.size(); pid[p] = n; } int NP = pid.size();
    auto stat = [&](const std::vector<int>& r, int k) { std::map<long, std::vector<std::pair<int, int>>> cells; for (size_t i = 0; i < r.size(); i++) cells[K[k][i]].push_back({pid[pg[i]], r[i]});
        std::vector<std::array<int, 29>> H(NP * NP); for (auto& h : H) h.fill(0); for (auto& [c, v] : cells) for (size_t a = 0; a < v.size(); a++) for (size_t b = 0; b < v.size(); b++) if (v[a].first < v[b].first) H[v[a].first * NP + v[b].first][((v[b].second - v[a].second) % 29 + 29) % 29]++;
        double tot = 0; for (auto& h : H) { double best = -1e18; for (int s = 0; s < 29; s++) { double l = 0; for (int d = 0; d < 29; d++) l += h[d] * LQ[((d - s) % 29 + 29) % 29]; best = std::max(best, l); } tot += best; } return tot; };
    std::mt19937 rng(5); std::uniform_real_distribution<double> u(0, 1); const char* nm[3] = {"(line, rune column)", "(line, slot column)", "index within page"}; std::printf("\nGK3: table key + page shift (sum over page pairs of best-shift LLR)\n");
    for (int k = 0; k < 3; k++) { double o = stat(R, k), m = 0, s2 = 0, mx = -1e18; auto v = R; for (int t = 0; t < 100; t++) { std::shuffle(v.begin(), v.end(), rng); double x = stat(v, k); m += x / 100; s2 += x * x / 100; mx = std::max(mx, x); }
        std::map<long, int> T; std::vector<int> g(NP); for (auto& x : g) x = rng() % 29; std::vector<int> c(R.size()); for (size_t i = 0; i < R.size(); i++) { if (!T.count(K[k][i])) T[K[k][i]] = rng() % 29; int p = u(rng) < 0.09 ? (int)(rng() % 29) : E[7000 + i]; c[i] = (p + T[K[k][i]] + g[pid[pg[i]]]) % 29; }
        std::printf("  %-22s pages %.1f  null %.1f +- %.1f (max %.1f; z %+.1f)  plant %.1f\n", nm[k], o, m, std::sqrt(s2 - m * m), mx, (o - m) / std::sqrt(s2 - m * m), stat(c, k)); } } } gk3_run;
