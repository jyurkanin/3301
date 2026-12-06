// Keys borne by the page grid (attempts GK1). The key of a rune depends on where it sits on the page, (line L within the page, column C),
// not on its place in the stream, so fillers cannot desynchronise it. Two column readings: rune index in the line, and slot index counting
// word separators as slots. Families, every page, 6 conventions (sub, add, Beaufort, each with Atbash):
//   A  k = a*L + b*C + c (mod 29), all 29^3 (a, b, c)
//   B  k = cell mod 29 of a square at ((L + r0) mod n, (C + c0) mod n): 3301 square, 1033 square, the page-30 4x4 grid; also transposed
//   C  k = prime(a*L + b*C + c) mod 29 for a, b in 0..28, c in 0..28 (the GP alphabet's own primes extended)
// Score: unigram English score picks the best 50 keys per page and family; those are re-scored by the 4-gram mean per rune. Null: the same family on the page's runes shuffled within the page (10 shuffles), giving a
// per-page z of the real best against the shuffled bests. Plant: an English page laid into a real page's layout, keyed by family A and B,
// with one filler in 40% of words.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
static inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
static const long SQ1[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long SQ2[5][5] = {{272, 138, 341, 131, 151}, {366, 199, 130, 320, 18}, {226, 245, 91, 245, 226}, {18, 320, 130, 199, 366}, {151, 131, 341, 138, 272}};
struct Page { int id; std::vector<int> c, L, C1, C2, wid; };
int main() {
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); auto EW = english_words(EN);
    auto ng = [&](const std::vector<int>& p) { double s = 0; int A = 0, B = 0, D = 0, m = 0; for (int x : p) { s += lm.lp(m, A, B, D, x); A = B; B = D; D = x; if (m < 3) m++; } return s / p.size(); };
    // pages of the unsolved segments, with line-in-page and two column readings
    std::vector<Page> pages; { std::map<int, int> at;
        for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { int pg = C.page[i]; if (!at.count(pg)) { at[pg] = pages.size(); pages.push_back({pg, {}, {}, {}, {}, {}}); } pages[at[pg]].c.push_back(C.runes[i]); pages[at[pg]].wid.push_back(C.word[i]);
            pages[at[pg]].L.push_back(C.line[i]); } }
        for (auto& P : pages) { int l0 = P.L[0], prevL = -1, c1 = 0, c2 = 0; for (size_t i = 0; i < P.c.size(); i++) { if (P.L[i] != prevL) { c1 = 0; c2 = 0; prevL = P.L[i]; } else { c1++; c2++; if (P.wid[i] != P.wid[i - 1]) c2++; }
            P.L[i] -= l0; P.C1.push_back(c1); P.C2.push_back(c2); } } }
    // page-30 grid: |3301 - p_k| spiral (facts.md); rebuild from primes: k-1 = Fibonacci 0,1,2,3,5,8,...,987 read clockwise from the centre
    long G[4][4]; { auto pr = primes(1000); long fib[16]; fib[0] = 0; fib[1] = 1; fib[2] = 2; for (int i = 3; i < 16; i++) fib[i] = fib[i - 1] + fib[i - 2];
        int r = 1, c = 1, dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}, d = 0, step = 1, n = 0; G[r][c] = std::labs(3301 - pr[fib[0]]); n = 1;
        while (n < 16) { for (int rep = 0; rep < 2 && n < 16; rep++) { for (int k = 0; k < step && n < 16; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 4 && c >= 0 && c < 4) G[r][c] = std::labs(3301 - pr[fib[n++]]); } d = (d + 1) % 4; } step++; } }
    std::printf("page-30 grid (rebuilt, for reference; exact layout only matters up to the (r0,c0) and transpose search):"); for (auto& row : G) for (long x : row) std::printf(" %ld", x); std::printf("\n");
    auto pr = primes(4000);
    // family evaluation: returns best score and description for page runes c with layout
    struct Best { double s = -1e9; std::string d; };
    double U[29]; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    auto evalPage = [&](const std::vector<int>& c, const Page& P, int fam) { std::vector<int> p(c.size()), kv(c.size()); char buf[200];
        struct Top { double u; std::vector<int> p; std::string d; }; std::vector<Top> top; const size_t K = 50;
        for (int col = 0; col < 2; col++) { auto& CC = col ? P.C2 : P.C1;
            auto tryk = [&](auto kf, const char* nm, int x1, int x2, int x3) { for (size_t i = 0; i < c.size(); i++) kv[i] = kf(P.L[i], CC[i]);
                for (int cv = 0; cv < 6; cv++) { double u = 0; for (size_t i = 0; i < c.size(); i++) { p[i] = Dc(c[i], kv[i], cv / 2, cv % 2); u += U[p[i]]; }
                if (top.size() < K || u > top.back().u) { std::snprintf(buf, sizeof buf, "%s %d %d %d, col%d, conv %d", nm, x1, x2, x3, col + 1, cv); top.push_back({u, p, buf});
                    std::sort(top.begin(), top.end(), [](const Top& a, const Top& b) { return a.u > b.u; }); if (top.size() > K) top.pop_back(); } } };
            if (fam == 0) for (int a = 0; a < 29; a++) for (int bb = 0; bb < 29; bb++) for (int cc = 0; cc < 29; cc++) tryk([&](int L, int Cc) { return (a * L + bb * Cc + cc) % 29; }, "affine", a, bb, cc);
            if (fam == 1) { for (int sq = 0; sq < 3; sq++) for (int tr = 0; tr < 2; tr++) { int n = sq == 2 ? 4 : 5; for (int r0 = 0; r0 < n; r0++) for (int c0 = 0; c0 < n; c0++)
                tryk([&](int L, int Cc) { int r = (L + r0) % n, q = (Cc + c0) % n; if (tr) std::swap(r, q); long v = sq == 0 ? SQ1[r][q] : sq == 1 ? SQ2[r][q] : G[r][q]; return (int)(v % 29); }, sq == 0 ? "3301sq" : sq == 1 ? "1033sq" : "grid30", tr, r0, c0); } }
            if (fam == 2) for (int a = 0; a < 29; a++) for (int bb = 0; bb < 29; bb++) for (int cc = 0; cc < 29; cc++) tryk([&](int L, int Cc) { return (int)(pr[a * L + bb * Cc + cc] % 29); }, "prime(aL+bC+c)", a, bb, cc); }
        Best b; for (auto& t : top) { double s = ng(t.p); if (s > b.s) b = {s, t.d}; } return b; };
    const char* FN[3] = {"A affine", "B squares", "C primes"};
    std::mt19937 rng(9191);
    // plants: page 0's layout with English and a fam-A key / fam-B key, fillers in 40% of words
    for (int pf = 0; pf < 2; pf++) { const Page& P = pages[3]; std::vector<int> pc; size_t wi = 50000 + rng() % 100000; std::vector<int> plain; std::vector<char> isF;
        // build plaintext with fillers word by word to the page's word layout
        std::vector<int> wl; { int st = 0; for (size_t i = 1; i <= P.c.size(); i++) if (i == P.c.size() || P.wid[i] != P.wid[i - 1]) { wl.push_back(i - st); st = i; } }
        for (int L : wl) { std::vector<int> w; while (true) { auto& e = EW[wi++]; int el = e.size(); if (el == L || (el == L - 1 && L >= 2 && rng() % 10 < 4)) { w = e; break; } }
            int f = (int)w.size() < L ? (int)(rng() % L) : -1; for (int i = 0, j = 0; i < L; i++) { if (i == f) { plain.push_back(rng() % 29); isF.push_back(1); } else { plain.push_back(w[j++]); isF.push_back(0); } } }
        int a = 7, bb = 19, cc = 4, r0 = 2, c0 = 3; for (size_t i = 0; i < plain.size(); i++) { int k = pf == 0 ? (a * P.L[i] + bb * P.C2[i] + cc) % 29 : (int)(SQ1[(P.L[i] + r0) % 5][(P.C1[i] + c0) % 5] % 29); pc.push_back(isF[i] ? plain[i] : Ec(plain[i], k, 0, false)); }
        for (int fam : {0, 1}) { Best r = evalPage(pc, P, fam); std::printf("plant (%s key, page %d layout) family %s: best %.3f [%s]\n", pf ? "3301 square" : "affine 7 19 4 col2", P.id, FN[fam], r.s, r.d.c_str()); } }
    std::printf("\npage  runes | family: real best, shuffled-page best mean +- sd (10), z\n"); std::fflush(stdout);
    std::vector<std::vector<double>> Z(3); std::vector<std::string> lines(pages.size()); std::atomic<size_t> nx{0};
    std::vector<std::vector<double>> zz(pages.size(), std::vector<double>(3)); std::vector<std::vector<Best>> rb(pages.size(), std::vector<Best>(3));
    std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back([&, t] { std::mt19937 rg(1000 + t); for (size_t q; (q = nx++) < pages.size() * 3;) { size_t pi = q / 3; int fam = q % 3; const Page& P = pages[pi];
        Best r = evalPage(P.c, P, fam); std::vector<double> nv; for (int k = 0; k < 10; k++) { auto sh = P.c; std::shuffle(sh.begin(), sh.end(), rg); nv.push_back(evalPage(sh, P, fam).s); }
        double m = 0, v = 0; for (double x : nv) m += x; m /= nv.size(); for (double x : nv) v += (x - m) * (x - m); double sd = std::sqrt(v / (nv.size() - 1)); zz[pi][fam] = (r.s - m) / sd; rb[pi][fam] = r;
        char buf[300]; std::snprintf(buf, sizeof buf, "  %s %.3f vs %.3f+-%.3f z %+.2f [%s]", FN[fam], r.s, m, sd, zz[pi][fam], r.d.c_str()); lines[pi] += buf; } });
    for (auto& x : th) x.join();
    for (size_t pi = 0; pi < pages.size(); pi++) std::printf("%3d %5zu |%s\n", pages[pi].id, pages[pi].c.size(), lines[pi].c_str());
    for (int fam = 0; fam < 3; fam++) { double mx = -1e9; int at = 0, over3 = 0; for (size_t pi = 0; pi < pages.size(); pi++) { if (zz[pi][fam] > mx) { mx = zz[pi][fam]; at = pages[pi].id; } over3 += zz[pi][fam] > 3; }
        std::printf("family %s: max z %+.2f (page %d), pages with z > 3: %d of %zu (about %.1f expected from %zu pages if z were normal)\n", FN[fam], mx, at, over3, pages.size(), pages.size() * 0.00135, pages.size()); }
}
