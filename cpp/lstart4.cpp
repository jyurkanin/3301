// Line-start anomaly follow-up (attempts LS1), step 4.
#include <cstdio>
#include <cmath>
#include <random>
#include "lp.hpp"
using namespace lp;
// Are the line-starting word-initial runes English word-initial letters under one fixed key (c = p+k, p-k... 6 conventions x 29 k)?
// Score: max over (conv, k) of mean log-lik ratio vs uniform, under a mixture lam*English-initial + (1-lam)*uniform, lam fitted on a grid.
int main() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}); double ei[29] = {0}; double ne = 0; for (auto& w : EW) if (!w.empty()) { ei[w[0]]++; ne++; } for (auto& x : ei) x /= ne;
    std::vector<int> ls, ws; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) if (C.word[i] != C.word[i - 1]) { ws.push_back(C.runes[i]); if (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) ls.push_back(C.runes[i]); } }
    auto best = [&](const std::vector<int>& v, int* bc, int* bk, double* bl) { double b = -1e9; for (int cv = 0; cv < 6; cv++) for (int k = 0; k < 29; k++) for (double lam : {0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0}) { double s = 0;
            for (int c : v) { int x = cv / 2 == 0 ? c - k : cv / 2 == 1 ? c + k : k - c; x = ((x % 29) + 29) % 29; if (cv % 2) x = 28 - x; s += std::log(lam * ei[x] + (1 - lam) / 29.0) - std::log(1 / 29.0); }
            if (s > b) { b = s; *bc = cv; *bk = k; *bl = lam; } } return b; };
    int cv, k; double lam; double obs = best(ls, &cv, &k, &lam); std::printf("line-starting words (n %zu): best fixed-key fit %.2f nats (conv %d, k %d, English share %.1f)\n", ls.size(), obs, cv, k, lam);
    std::mt19937 rng(4); std::vector<double> nv; for (int r = 0; r < 2000; r++) { std::vector<int> v; for (size_t i = 0; i < ls.size(); i++) v.push_back(ws[rng() % ws.size()]); int a, b2; double l; nv.push_back(best(v, &a, &b2, &l)); }
    std::sort(nv.begin(), nv.end()); int ge = 0; for (double x : nv) ge += x >= obs; std::printf("null (149 random word-initial runes): median %.2f, 95%% %.2f, max %.2f; p %.4f\n", nv[1000], nv[1900], nv.back(), (ge + 1.0) / 2001);
    // what a real fixed key would give: English word-initial letters + k, 149 of them, mixed at the fitted share
    double s = 0; for (int r = 0; r < 200; r++) { std::vector<int> v; for (size_t i = 0; i < ls.size(); i++) { int x; if ((rng() % 1000) < lam * 1000) x = (EW[rng() % EW.size()][0] + 7) % 29; else x = rng() % 29; v.push_back(x); } int a, b2; double l; s += best(v, &a, &b2, &l); } std::printf("plant at that share: mean %.2f nats\n", s / 200); }
// (appended, LS1c) all line starts (word-start and mid-word, not page starts): residuals per rune against the matching pool (word-initial or
// word-internal runes), and a fixed-key fit with English word-initial letters for word starts and English word-internal letters otherwise.
struct LS1c { LS1c() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004");
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}); double ei[29] = {0}, em[29] = {0}, ni = 0, nm = 0;
    for (auto& w : EW) for (size_t j = 0; j < w.size(); j++) { if (j == 0) { ei[w[j]]++; ni++; } else { em[w[j]]++; nm++; } } for (int r = 0; r < 29; r++) { ei[r] /= ni; em[r] /= nm; }
    double obs[29] = {0}, exp_[29] = {0}, pI[29] = {0}, pM[29] = {0}, nI = 0, nM = 0; std::vector<std::pair<int, bool>> ls; std::vector<std::pair<int, bool>> allpos;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { bool ws = C.word[i] != C.word[i - 1]; (ws ? pI : pM)[C.runes[i]]++; (ws ? nI : nM)++; allpos.push_back({C.runes[i], ws}); if (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) ls.push_back({C.runes[i], ws}); } }
    for (auto [r, ws] : ls) { obs[r]++; for (int q = 0; q < 29; q++) exp_[q] += ws ? pI[q] / nI : pM[q] / nM; }
    std::printf("\nLS1c: all %zu line starts (not page starts), observed - expected (z):\n ", ls.size()); std::vector<std::pair<double, int>> zs; for (int r = 0; r < 29; r++) zs.push_back({(obs[r] - exp_[r]) / std::sqrt(exp_[r]), r}); std::sort(zs.rbegin(), zs.rend());
    for (auto [z, r] : zs) std::printf(" %s%+.1f", LAT[r], z); std::printf("\n");
    auto fit = [&](const std::vector<std::pair<int, bool>>& v, int* bc, int* bk, double* bl) { double b = -1e9; for (int cv = 0; cv < 6; cv++) for (int k = 0; k < 29; k++) for (double lam : {0.05, 0.1, 0.2, 0.3, 0.5}) { double s = 0;
            for (auto [c, ws] : v) { int x = cv / 2 == 0 ? c - k : cv / 2 == 1 ? c + k : k - c; x = ((x % 29) + 29) % 29; if (cv % 2) x = 28 - x; s += std::log(lam * (ws ? ei[x] : em[x]) + (1 - lam) / 29.0) - std::log(1 / 29.0); }
            if (s > b) { b = s; *bc = cv; *bk = k; *bl = lam; } } return b; };
    int cv, k; double lam; double o = fit(ls, &cv, &k, &lam); std::mt19937 rng(6); int ge = 0; const int NS = 1000;
    for (int r = 0; r < NS; r++) { std::vector<std::pair<int, bool>> v; for (auto [c, ws] : ls) { std::pair<int, bool> q; do q = allpos[rng() % allpos.size()]; while (q.second != ws); v.push_back(q); } int a, b2; double l; ge += fit(v, &a, &b2, &l) >= o; }
    std::printf("fixed key on English letters, all line starts: %.2f nats (conv %d, k %d, share %.2f); p vs runes drawn from the same word-position pools %.4f\n", o, cv, k, lam, (ge + 1.0) / (NS + 1)); } } ls1c_run;
// (appended, LS1d) is the line-start excess a shift toward high rune indices? Mean Gematria index (0-28) of line-start runes vs runes drawn
// from the same word-position pools; split by segment halves; and by position 0..3 of the line (does it fade?).
struct LS1d { LS1d() { Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004"); std::mt19937 rng(10);
    std::printf("\nLS1d: mean rune index at line position j (not page starts) vs same-word-position pools (expected ~14.0), 20,000 draws:\n");
    for (auto segs : std::vector<std::vector<int>>{{7, 8, 9, 11, 12, 13, 14, 15}, {7, 8, 9, 11}, {12, 13, 14, 15}}) for (int j = 0; j < 4; j++) {
        std::vector<int> pI, pM; std::vector<char> sel; double sum = 0; int n = 0; std::vector<bool> wsv;
        for (int s : segs) { auto [a, b] = C.seg_range(s); int lstart = a; for (int i = a + 1; i < b; i++) { bool ws = C.word[i] != C.word[i - 1]; (ws ? pI : pM).push_back(C.runes[i]); if (C.line[i] != C.line[i - 1]) lstart = (C.page[i] == C.page[i - 1]) ? i : -1;
                if (lstart >= 0 && i == lstart + j) { sum += C.runes[i]; n++; wsv.push_back(ws); } } }
        double obs = sum / n; int ge = 0, NS = 20000; double mm = 0; for (int r = 0; r < NS; r++) { double t = 0; for (bool ws : wsv) t += ws ? pI[rng() % pI.size()] : pM[rng() % pM.size()]; t /= n; mm += t; ge += t >= obs; }
        std::printf("  segments %s, line position %d: n %3d, mean index %.2f (null %.2f), p(>=) %.4f\n", segs.size() == 8 ? "all  " : segs[0] == 7 ? "7-11 " : "12-15", j, n, obs, mm / NS, (ge + 1.0) / (NS + 1)); } } } ls1d_run;
