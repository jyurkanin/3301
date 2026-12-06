// Line-start anomaly follow-up (attempts LS1), step 3.
#include <cstdio>
#include <cmath>
#include <random>
#include "lp.hpp"
using namespace lp;
// line-starting words vs all word starts, within a set of segments: permutation test of the subset's chi-square distance from the pool, and P/Y counts
static void run(const Corpus& C, const std::vector<int>& segs, const char* name) { std::vector<int> ws; std::vector<char> isl;
    for (int s : segs) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) if (C.word[i] != C.word[i - 1]) { ws.push_back(C.runes[i]); isl.push_back(C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]); } }
    double pool[29] = {0}; for (int x : ws) pool[x]++; double n = ws.size(); auto chi = [&](const std::vector<char>& L) { double h[29] = {0}, m = 0; for (size_t i = 0; i < ws.size(); i++) if (L[i]) { h[ws[i]]++; m++; } double c = 0; for (int r = 0; r < 29; r++) { double e = m * pool[r] / n; if (e > 0) c += (h[r] - e) * (h[r] - e) / e; } return c; };
    double obs = chi(isl); std::mt19937 rng(8); auto L = isl; int ge = 0, NS = 20000; for (int r = 0; r < NS; r++) { std::shuffle(L.begin(), L.end(), rng); ge += chi(L) >= obs; }
    int m = 0, p = 0, y = 0, pp = 0, py = 0; for (size_t i = 0; i < ws.size(); i++) { if (isl[i]) { m++; p += ws[i] == 13; y += ws[i] == 26; } pp += ws[i] == 13; py += ws[i] == 26; }
    std::printf("%-26s word starts %5.0f, line-starting %4d: chi2 vs pool %6.1f, perm p %.4f | P %d (exp %.1f), Y %d (exp %.1f)\n", name, n, m, obs, (ge + 1.0) / (NS + 1), p, m * pp / n, y, m * py / n); }
int main() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    run(C, {7, 8, 9, 11, 12, 13, 14, 15}, "unsolved (7-9, 11-15)"); run(C, {7, 8, 9, 11}, "unsolved first half"); run(C, {12, 13, 14, 15}, "unsolved second half");
    std::vector<int> sol; for (int s = 0; s < C.nseg; s++) if (s != 7 && s != 8 && s != 9 && s != 11 && s != 12 && s != 13 && s != 14 && s != 15) sol.push_back(s); run(C, sol, "solved sections"); }
// (appended, LS1b) hold-out check: lines that start mid-word (not used to define the LS1 subset) vs all word-internal runes, and the second
// rune of line-starting words vs all second runes of words.
struct LS1b { LS1b() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    auto test = [&](const char* name, auto pick) { std::vector<int> v; std::vector<char> sel; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { int k = pick(i, a); if (k >= 0) { v.push_back(C.runes[i]); sel.push_back(k); } } }
        double pool[29] = {0}; for (int x : v) pool[x]++; double n = v.size(); auto chi = [&](const std::vector<char>& L) { double h[29] = {0}, m = 0; for (size_t i = 0; i < v.size(); i++) if (L[i]) { h[v[i]]++; m++; } double c = 0; for (int r = 0; r < 29; r++) { double e = m * pool[r] / n; c += (h[r] - e) * (h[r] - e) / e; } return c; };
        double obs = chi(sel); std::mt19937 rng(12); auto L = sel; int ge = 0, NS = 20000, m = 0; for (char x : sel) m += x; for (int r = 0; r < NS; r++) { std::shuffle(L.begin(), L.end(), rng); ge += chi(L) >= obs; }
        std::printf("%-46s pool %5.0f, subset %3d: chi2 %5.1f, perm p %.4f\n", name, n, m, obs, (ge + 1.0) / (NS + 1)); };
    std::printf("\nLS1b hold-out checks:\n");
    test("mid-word line starts vs all word-internal runes", [&](int i, int) { if (C.word[i] != C.word[i - 1]) return -1; return (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) ? 1 : 0; });
    test("2nd rune of line-starting words vs all 2nd runes", [&](int i, int a) { if (i - 1 <= a || C.word[i] != C.word[i - 1] || C.word[i - 1] == C.word[i - 2]) return -1; return (C.line[i - 1] != C.line[i - 2] && C.page[i - 1] == C.page[i - 2]) ? 1 : 0; }); } } ls1b_run;
