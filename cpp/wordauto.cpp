// Word-level ciphertext autokey (attempts WAK1): each word keyed by an earlier cipher word, rune by rune. LAG1/TA1 covered fixed lags;
// here the lag follows the word breaks. Key rune for position j of word w, from cipher word u:
//   S  u = w-1, aligned at the start, j < len(u) only          C  u = w-1, aligned at the start, cyclic j mod len(u)
//   E  u = w-1, aligned at the end                              R  u = w-1 read backwards (j-th from its end)
//   S2 / C2  the same from the word two back
// Statistics on the pairs (c, k): IoC of c - k and of c + k (any sigma before the key: plaintext IoC ~1.7), and the table-blind form
// c = sigma(p) + T(k), any T: mean IoC of c within each key value k (normalised, weighted). z vs words shuffled within segments, 400x.
// Plants: English + 0.4 fillers through scheme C (diff) and through C with a random table T, to show power.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(31);
using Words = std::vector<std::vector<int>>; using Segs = std::vector<Words>;
static const char* NM[6] = {"S", "C", "E", "R", "S2", "C2"};
static int keyAt(const Words& W, size_t w, size_t j, int v) { int back = v >= 4 ? 2 : 1; if (w < (size_t)back) return -1; const auto& u = W[w - back]; size_t L = u.size(), Lw = W[w].size();
    switch (v) { case 0: case 4: return j < L ? u[j] : -1; case 1: case 5: return u[j % L]; case 2: { long t = (long)L - (long)Lw + (long)j; return t >= 0 ? u[t] : -1; } case 3: return (j < L && !(getenv("WAK_R0") && j == 0)) ? u[L - 1 - j] : -1; } return -1; }
static std::vector<double> stats(const Segs& S) { std::vector<double> o; for (int v = 0; v < 6; v++) { std::vector<double> hd(29, 0), hs(29, 0), tab(29 * 29, 0); double n = 0;
        for (auto& W : S) for (size_t w = 0; w < W.size(); w++) for (size_t j = 0; j < W[w].size(); j++) { int k = keyAt(W, w, j, v); if (k < 0) continue; int c = W[w][j]; hd[(c - k + 29) % 29]++; hs[(c + k) % 29]++; tab[k * 29 + c]++; n++; }
        auto ioc = [&](const std::vector<double>& h, double N) { double s = 0; for (double x : h) s += x * (x - 1); return N > 1 ? 29 * s / (N * (N - 1)) : 1; };
        double t = 0, tw = 0; for (int k = 0; k < 29; k++) { std::vector<double> h(tab.begin() + k * 29, tab.begin() + k * 29 + 29); double N = 0; for (double x : h) N += x; if (N > 1) { t += ioc(h, N) * N; tw += N; } }
        o.push_back(ioc(hd, n)); o.push_back(ioc(hs, n)); o.push_back(t / tw); } return o; }
static void report(const char* nm, const Segs& S) { auto o = stats(S); const int NR = 400; std::vector<double> m(o.size(), 0), q(o.size(), 0); for (int r = 0; r < NR; r++) { Segs X = S; for (auto& W : X) std::shuffle(W.begin(), W.end(), rng); auto x = stats(X); for (size_t k = 0; k < o.size(); k++) { m[k] += x[k] / NR; q[k] += x[k] * x[k] / NR; } }
    std::printf("  %-30s", nm); double mx = 0; for (int v = 0; v < 6; v++) { std::printf(" %s", NM[v]); for (int s = 0; s < 3; s++) { size_t k = v * 3 + s; double z = (o[k] - m[k]) / std::sqrt(std::max(1e-12, q[k] - m[k] * m[k])); mx = std::max(mx, std::fabs(z)); std::printf(" %+4.1f", z); } } std::printf("   max|z| %.1f\n", mx); std::fflush(stdout); }
int main() { Corpus C(TR); Segs U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); Words W; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { W.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } U.push_back(W); }
    std::printf("z per scheme: [c-k  c+k  any-table]; null = words shuffled within segments (400x)\n"); report("UNSOLVED", U);
    for (int v = 0; v < 6; v++) { auto o = stats(U); std::printf("    %-2s raw IoC c-k %.3f c+k %.3f table %.3f\n", NM[v], o[v * 3], o[v * 3 + 1], o[v * 3 + 2]); }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::uniform_real_distribution<double> u(0, 1);
    for (int tbl = 0; tbl < 2; tbl++) { std::vector<int> T(29); for (int i = 0; i < 29; i++) T[i] = i; if (tbl) std::shuffle(T.begin(), T.end(), rng); Segs P; size_t off = 20000;
        for (auto& Wu : U) { Words W; for (size_t w = 0; w < Wu.size(); w++) { auto p = EW[off++]; if (p.size() >= 2 && u(rng) < 0.4) p.insert(p.begin() + rng() % (p.size() + 1), rng() % 29); std::vector<int> c(p.size());
                for (size_t j = 0; j < p.size(); j++) { int k = w ? W[w - 1][j % W[w - 1].size()] : (int)(rng() % 29); c[j] = (p[j] + T[k]) % 29; } W.push_back(c); } P.push_back(W); }
        report(tbl ? "plant: scheme C, random table" : "plant: scheme C, c = p + k", P); } }
