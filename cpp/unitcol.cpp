// Key restarting at every line / clause / paragraph / page, key-blind (attempts UC1; WC1 did words). If rune j of every unit uses K[j], the
// runes at unit position j are shifted English. Statistic: mean over j = 0..J-1 of the column IoC (and of the difference c[j+1]-c[j], which
// also catches a per-unit shift), J = 12 / 24 / 48. Null: random runes with the repair in the same layout, 400x. Plant: English under a
// unit-restarted random key with fillers (~9% of runes, no key consumed) and the repair, same layout.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static double ioc(const double* h) { double n = 0, t = 0; for (int i = 0; i < 29; i++) { n += h[i]; t += h[i] * (h[i] - 1); } return n > 1 ? 29 * t / (n * (n - 1)) : 1; }
static void stat(const std::vector<std::vector<int>>& U, int J, double& a, double& d) { a = d = 0; for (int j = 0; j < J; j++) { double h[29] = {0}, g[29] = {0};
        for (auto& u : U) { if ((int)u.size() > j) h[u[j]]++; if ((int)u.size() > j + 1) g[((u[j + 1] - u[j]) % 29 + 29) % 29]++; } a += ioc(h); d += ioc(g); } a /= J; d /= J; }
int main() { Corpus C(TR); auto eng = english({"/home/justin/code/3301/data/english/walden.txt"}, 2000000); std::mt19937 rng(41); std::uniform_real_distribution<double> u(0, 1);
    const char* UN[4] = {"line", "clause", "paragraph", "page"};
    for (int un = 0; un < 4; un++) { const std::vector<int>& id = un == 0 ? C.line : un == 1 ? C.clause : un == 2 ? C.para : C.page; std::vector<std::vector<int>> U;
        for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> cur; for (int i = a; i < b; i++) { if (i > a && id[i] != id[i - 1]) { U.push_back(cur); cur.clear(); } cur.push_back(C.runes[i]); } U.push_back(cur); }
        std::vector<int> lens; double ml = 0; for (auto& x : U) { lens.push_back(x.size()); ml += x.size(); } ml /= U.size();
        std::printf("%s: %zu units, mean %.1f runes\n", UN[un], U.size(), ml);
        for (int J : {12, 24, 48}) { double ra, rd; stat(U, J, ra, rd); std::vector<double> na, nd; for (int r = 0; r < 400; r++) { std::vector<std::vector<int>> S; int prev = -1; for (int L : lens) { std::vector<int> w; for (int j = 0; j < L; j++) { int x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; w.push_back(x); prev = x; } S.push_back(w); } double a, d; stat(S, J, a, d); na.push_back(a); nd.push_back(d); }
            std::vector<std::vector<int>> P; std::vector<int> K(*std::max_element(lens.begin(), lens.end()) * 2 + 100); for (auto& k : K) k = rng() % 29; size_t pos = rng() % 1000000; int prev = -1;
            for (int L : lens) { std::vector<int> w; int j = 0; while ((int)w.size() < L) { if (u(rng) < 0.09) { int x; do x = rng() % 29; while (x == prev); w.push_back(x); prev = x; continue; } int x = (eng[pos] + K[j]) % 29; if (x == prev && u(rng) < 0.81) { j++; x = (eng[pos] + K[j]) % 29; } j++; pos++; w.push_back(x); prev = x; } P.push_back(w); }
            double pa, pd; stat(P, J, pa, pd); auto ms = [](const std::vector<double>& v, double x) { double m = 0, s = 0; for (double y : v) m += y; m /= v.size(); for (double y : v) s += (y - m) * (y - m); s = std::sqrt(s / v.size()); return std::make_pair(m, (x - m) / s); };
            auto [ma, za] = ms(na, ra); auto [md, zd] = ms(nd, rd); auto [ma2, zpa] = ms(na, pa); auto [md2, zpd] = ms(nd, pd); (void)ma2; (void)md2;
            std::printf("  J %2d: column IoC pages %.4f (null %.4f, z %+5.1f; plant z %+6.1f) | difference IoC pages %.4f (null %.4f, z %+5.1f; plant z %+6.1f)\n", J, ra, ma, za, zpa, rd, md, zd, zpd); std::fflush(stdout); } } }
// (appended, UC1b) the line-level excess: per-position column IoC for lines (j = 0..23) with empirical p from 4,000 layout-matched nulls,
// and the empirical p of the J = 12 / 24 means (column and difference).
struct UC1b { UC1b() { Corpus C(TR); std::vector<std::vector<int>> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> cur; for (int i = a; i < b; i++) { if (i > a && C.line[i] != C.line[i - 1]) { U.push_back(cur); cur.clear(); } cur.push_back(C.runes[i]); } U.push_back(cur); }
    std::vector<int> lens; for (auto& x : U) lens.push_back(x.size()); auto cols = [](const std::vector<std::vector<int>>& V, int J, std::vector<double>& c, std::vector<double>& d) { c.assign(J, 0); d.assign(J, 0);
        for (int j = 0; j < J; j++) { double h[29] = {0}, g[29] = {0}; for (auto& u : V) { if ((int)u.size() > j) h[u[j]]++; if ((int)u.size() > j + 1) g[((u[j + 1] - u[j]) % 29 + 29) % 29]++; } c[j] = ioc(h); d[j] = ioc(g); } };
    const int J = 24, NS = 4000; std::vector<double> rc, rd; cols(U, J, rc, rd); std::vector<int> gec(J, 0), ged(J, 0); int g12c = 0, g24c = 0, g12d = 0, g24d = 0; auto mean = [](const std::vector<double>& v, int n) { double s = 0; for (int i = 0; i < n; i++) s += v[i]; return s / n; };
    std::mt19937 rng(77); std::uniform_real_distribution<double> u(0, 1);
    for (int r = 0; r < NS; r++) { std::vector<std::vector<int>> S; int prev = -1; for (int L : lens) { std::vector<int> w; for (int j = 0; j < L; j++) { int x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; w.push_back(x); prev = x; } S.push_back(w); }
        std::vector<double> c, d; cols(S, J, c, d); for (int j = 0; j < J; j++) { gec[j] += c[j] >= rc[j]; ged[j] += d[j] >= rd[j]; } g12c += mean(c, 12) >= mean(rc, 12); g24c += mean(c, 24) >= mean(rc, 24); g12d += mean(d, 12) >= mean(rd, 12); g24d += mean(d, 24) >= mean(rd, 24); }
    std::printf("\nUC1b lines, empirical p (4,000 nulls): mean column IoC J=12 %.4f, J=24 %.4f; mean difference IoC J=12 %.4f, J=24 %.4f\n  j  lines  column IoC  p      | difference IoC  p\n", (g12c + 1.0) / (NS + 1), (g24c + 1.0) / (NS + 1), (g12d + 1.0) / (NS + 1), (g24d + 1.0) / (NS + 1));
    for (int j = 0; j < J; j++) { int n = 0; for (int L : lens) n += L > j; std::printf("  %2d %4d   %.4f   %.4f  |  %.4f   %.4f\n", j, n, rc[j], (gec[j] + 1.0) / (NS + 1), rd[j], (ged[j] + 1.0) / (NS + 1)); } } } uc1b_run;
