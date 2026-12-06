// Static polygraphic substitution? (attempts PG1). A fixed n-gram table (Playfair/Hill analogues, any bijection on 29^n) maps equal plaintext
// n-grams to equal cipher n-grams, so the n-gram IoC at the encryption alignment keeps the English n-gram concentration whatever the table.
// Key-blind test for n = 2, 3: n-gram IoC (x 29^n) of non-overlapping n-grams at each global alignment, and word-aligned (n-grams starting at
// word positions 0, n, 2n.. fully inside a word). Null: runes shuffled over the unsolved text with the word layout kept, 200x. Plants: English
// (Walden) through a random n-gram bijection, global and word-aligned, then with E56 fillers (one filler in 40% of words of >= 2 letters).
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double ioc(const std::vector<int>& g, int n) { std::map<long, long> m; for (long x : g) m[x]++; double s = 0, N = g.size(); for (auto& [k, c] : m) s += (double)c * (c - 1); return s / (N * (N - 1)) * std::pow(29.0, n); }
// global alignment a: n-grams starting at a, a+n, ...; word-aligned: inside words from word start
static std::vector<int> grams(const std::vector<int>& r, const std::vector<int>& w, int n, int a) { std::vector<int> g; if (a >= 0) { for (size_t i = a; i + n <= r.size(); i += n) { int v = 0; for (int k = 0; k < n; k++) v = v * 29 + r[i + k]; g.push_back(v); } return g; }
    size_t st = 0; for (size_t i = 1; i <= r.size(); i++) if (i == r.size() || w[i] != w[i - 1]) { for (size_t j = st; j + n <= i; j += n) { int v = 0; for (int k = 0; k < n; k++) v = v * 29 + r[j + k]; g.push_back(v); } st = i; } return g; }
static void report(const char* name, const std::vector<int>& r, const std::vector<int>& w, const double (*nm)[4], const double (*ns)[4]) {
    std::printf("%-34s", name); for (int n = 2; n <= 3; n++) { for (int a = -1; a < n; a++) { double v = ioc(grams(r, w, n, a), n); if (nm) std::printf(" %s%.3f(%+.1f)", a < 0 ? "w" : "", v, (v - nm[n][a + 1]) / ns[n][a + 1]); else std::printf(" %s%.3f", a < 0 ? "w" : "", v); } std::printf(" |"); } std::printf("\n"); }
int main() { Corpus C(TR); std::vector<int> R, W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { R.push_back(C.runes[i]); W.push_back(C.word[i]); } }
    std::printf("columns per n: word-aligned (w), then global alignments 0..n-1; IoC x 29^n (z vs shuffle)\n");
    std::mt19937 rng(7); double nm[4][4] = {{0}}, ns[4][4] = {{0}}; const int NS = 200; auto v = R;
    for (int k = 0; k < NS; k++) { std::shuffle(v.begin(), v.end(), rng); for (int n = 2; n <= 3; n++) for (int a = -1; a < n; a++) { double x = ioc(grams(v, W, n, a), n); nm[n][a + 1] += x / NS; ns[n][a + 1] += x * x / NS; } }
    for (int n = 2; n <= 3; n++) for (int a = 0; a <= n; a++) ns[n][a] = std::sqrt(std::max(1e-12, ns[n][a] - nm[n][a] * nm[n][a]));
    report("unsolved", R, W, nm, ns); std::printf("%-34s", "shuffle mean (sd)"); for (int n = 2; n <= 3; n++) { for (int a = 0; a <= n; a++) std::printf(" %s%.3f(%.3f)", a == 0 ? "w" : "", nm[n][a], ns[n][a]); std::printf(" |"); } std::printf("\n");
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::uniform_real_distribution<double> u(0, 1);
    for (int n = 2; n <= 3; n++) for (int mode = 0; mode < 4; mode++) { bool wordal = mode & 1, fill = mode & 2; long M = 1; for (int k = 0; k < n; k++) M *= 29; std::vector<int> perm(M); for (long i = 0; i < M; i++) perm[i] = i; std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<int> sub1(29); for (int i = 0; i < 29; i++) sub1[i] = i; std::shuffle(sub1.begin(), sub1.end(), rng);
        std::vector<int> pr, pw; size_t wi = 5000; while (pr.size() < R.size()) { auto& w = EW[wi]; for (int x : w) { pr.push_back(x); pw.push_back(wi); } wi++; }
        std::vector<int> cr(pr.size()), cw = pw; auto enc = [&](size_t i, int len) { if (len < n) { for (int k = 0; k < len; k++) cr[i + k] = sub1[pr[i + k]]; return; } long v = 0; for (int k = 0; k < n; k++) v = v * 29 + pr[i + k]; long y = perm[v]; for (int k = n - 1; k >= 0; k--) { cr[i + k] = y % 29; y /= 29; } };
        if (!wordal) { size_t i = 0; for (; i + n <= pr.size(); i += n) enc(i, n); enc(i, pr.size() - i); }
        else { size_t st = 0; for (size_t i = 1; i <= pr.size(); i++) if (i == pr.size() || pw[i] != pw[i - 1]) { size_t j = st; for (; j + n <= i; j += n) enc(j, n); enc(j, i - j); st = i; } }
        if (fill) { std::vector<int> r2, w2; size_t st = 0; for (size_t i = 1; i <= cr.size(); i++) if (i == cr.size() || cw[i] != cw[i - 1]) { int L = i - st; int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; for (int k = 0; k <= L; k++) { if (k == fs) { r2.push_back(rng() % 29); w2.push_back(cw[st]); } if (k < L) { r2.push_back(cr[st + k]); w2.push_back(cw[st]); } } st = i; } cr = r2; cw = w2; }
        char nmb[64]; std::snprintf(nmb, sizeof nmb, "plant n=%d %s%s", n, wordal ? "word-aligned" : "global", fill ? " +fillers" : ""); report(nmb, cr, cw, nullptr, nullptr); } }
// (appended, PG1b) null with the doublet rule: uniform runes, a rune equal to the previous one redrawn with prob 0.81 (E56 repair), word
// layout of the pages kept; 200x; z of the pages' digram/trigram IoC against it.
struct PG1b { PG1b() { Corpus C(TR); std::vector<int> R, W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { R.push_back(C.runes[i]); W.push_back(C.word[i]); } }
    std::mt19937 rng(11); std::uniform_real_distribution<double> u(0, 1); double m[4][4] = {{0}}, s2[4][4] = {{0}}; const int NS = 200;
    for (int k = 0; k < NS; k++) { std::vector<int> v(R.size()); int prev = -1; for (auto& x : v) { x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; prev = x; }
        for (int n = 2; n <= 3; n++) for (int a = -1; a < n; a++) { double x = ioc(grams(v, W, n, a), n); m[n][a + 1] += x / NS; s2[n][a + 1] += x * x / NS; } }
    std::printf("\nPG1b: z against a doublet-rule null (q 0.81)\n%-34s", "unsolved"); for (int n = 2; n <= 3; n++) { for (int a = -1; a < n; a++) { double sd = std::sqrt(s2[n][a + 1] - m[n][a + 1] * m[n][a + 1]), x = ioc(grams(R, W, n, a), n); std::printf(" %s%.3f/%.3f(%+.1f)", a < 0 ? "w" : "", x, m[n][a + 1], (x - m[n][a + 1]) / sd); } std::printf(" |"); } std::printf("\n"); } } pg1b_run;
// (appended, PG1c) unigram IoC (x 29) survives any transposition. For each table kind, the unigram IoC of English (Walden, pages' length)
// encrypted with a fresh table, 100 tables each: random pair / triple bijection, Hill 2x2 / 3x3 (random invertible mod 29). Pages: 0.9998.
struct PG1c { PG1c() { Corpus C(TR); size_t NR = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); NR += b - a; }
    auto E = english({"/home/justin/code/3301/data/english/walden.txt"}, 400000); std::mt19937 rng(13); auto u1 = [&](const std::vector<int>& v) { double h[29] = {0}; for (int x : v) h[x]++; double s = 0; for (double c : h) s += c * (c - 1); return s / ((double)v.size() * (v.size() - 1)) * 29; };
    auto inv = [](std::vector<long>& M, int n) { long d; if (n == 2) d = M[0] * M[3] - M[1] * M[2]; else d = M[0] * (M[4] * M[8] - M[5] * M[7]) - M[1] * (M[3] * M[8] - M[5] * M[6]) + M[2] * (M[3] * M[7] - M[4] * M[6]); return ((d % 29) + 29) % 29 != 0; };
    std::printf("\nPG1c: unigram IoC (x29) after the table, 100 tables x random start; pages 0.9998, flat-key sd ~0.004\n");
    for (int kind = 0; kind < 4; kind++) { int n = kind % 2 ? 3 : 2; bool hill = kind >= 2; double s = 0, s2 = 0, mn = 9, mx = 0; for (int t = 0; t < 100; t++) { size_t o = rng() % (E.size() - NR - 10); std::vector<int> c; c.reserve(NR);
            if (!hill) { long M = n == 2 ? 841 : 24389; std::vector<int> perm(M); for (long i = 0; i < M; i++) perm[i] = i; std::shuffle(perm.begin(), perm.end(), rng); for (size_t i = o; c.size() + n <= NR; i += n) { long v = 0; for (int k = 0; k < n; k++) v = v * 29 + E[i + k]; long y = perm[v]; int b[3]; for (int k = n - 1; k >= 0; k--) { b[k] = y % 29; y /= 29; } for (int k = 0; k < n; k++) c.push_back(b[k]); } }
            else { std::vector<long> M(n * n); do { for (auto& x : M) x = rng() % 29; } while (!inv(M, n)); for (size_t i = o; c.size() + n <= NR; i += n) for (int r = 0; r < n; r++) { long v = 0; for (int k = 0; k < n; k++) v += M[r * n + k] * E[i + k]; c.push_back(v % 29); } }
            double x = u1(c); s += x; s2 += x * x; mn = std::min(mn, x); mx = std::max(mx, x); }
        double m = s / 100, sd = std::sqrt(s2 / 100 - m * m); std::printf("  %-22s mean %.4f sd %.4f  min %.4f max %.4f  (pages z %+.1f)\n", hill ? (n == 2 ? "Hill 2x2" : "Hill 3x3") : (n == 2 ? "random pair table" : "random triple table"), m, sd, mn, mx, (0.9998 - m) / sd); } } } pg1c_run;
