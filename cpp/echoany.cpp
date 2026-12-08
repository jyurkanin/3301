// Any-function echoes inside words (attempts EANY1). ECHO1/EUN1/ESP1 searched affine laws only. If a rune is made from the rune d back
// through any table f (an echo-made filler, any form), the 29x29 table of (c[i], c[i+d]) gains a concentrated cell in each row.
// Statistic: G (2 * N * plug-in MI) of the contingency, and its "row-max" form (sum over x of the largest count in row x: catches a
// function y = f(x) without fixing f). Pair sets: all within-word pairs at lag d, pairs whose later rune is a word's last rune, and pairs
// whose later rune is the second to last; also with the known lag-5 equalities and lag-6 law hits removed (what's left beyond them).
// z vs runes shuffled within words, 400x; look-elsewhere over 10 lags x 3 sets. Plant: English + fillers + flat key where 20% of words
// of >= 4 runes end with f(c[end-3]) for a random table f.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(77);
using Words = std::vector<std::vector<int>>;
static std::vector<double> stat(const Words& W, bool dropKnown) { std::vector<double> o;
    for (int set = 0; set < 3; set++) for (int d = 1; d <= 10; d++) { std::vector<double> t(29 * 29, 0); double n = 0;
            for (auto& w : W) for (size_t i = 0; i + d < w.size(); i++) { size_t j = i + d; if (set == 1 && j != w.size() - 1) continue; if (set == 2 && j + 2 != w.size()) continue;
                    if (dropKnown && ((d == 5 && w[i] == w[j]) || (d == 6 && w[j] == ((24 - 2 * w[i]) % 29 + 29) % 29))) continue; t[w[i] * 29 + w[j]]++; n++; }
            double rm = 0; for (int x = 0; x < 29; x++) rm += *std::max_element(t.begin() + x * 29, t.begin() + x * 29 + 29); o.push_back(rm); } return o; }
static void run(const char* nm, const Words& W, bool dk) { auto o = stat(W, dk); const int NR = 400; size_t M = o.size(); std::vector<std::vector<double>> nl(NR); for (int r = 0; r < NR; r++) { Words X = W; for (auto& w : X) std::shuffle(w.begin(), w.end(), rng); nl[r] = stat(X, dk); }
    std::vector<double> m(M, 0), sd(M, 0); for (auto& v : nl) for (size_t k = 0; k < M; k++) m[k] += v[k] / NR; for (auto& v : nl) for (size_t k = 0; k < M; k++) sd[k] += (v[k] - m[k]) * (v[k] - m[k]) / NR; for (auto& s : sd) s = std::sqrt(std::max(s, 1e-9));
    std::printf("%s\n", nm); const char* SN[3] = {"all pairs", "later = last rune", "later = 2nd last"}; double best = -1e9; for (int s = 0; s < 3; s++) { std::printf("  %-18s", SN[s]); for (int d = 0; d < 10; d++) { size_t k = s * 10 + d; double z = (o[k] - m[k]) / sd[k]; best = std::max(best, z); std::printf(" %+5.1f", z); } std::printf("\n"); }
    int ge = 0; for (auto& v : nl) { double b = -1e9; for (size_t k = 0; k < M; k++) b = std::max(b, (v[k] - m[k]) / sd[k]); ge += b >= best; } std::printf("  (lags 1..10) max z %+.1f, look-elsewhere p %.3f\n", best, (ge + 1.0) / (NR + 1)); std::fflush(stdout); }
int main() { Corpus C(TR); Words U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { U.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    std::printf("row-max statistic (any function y = f(x)), z per lag 1..10 vs within-word shuffles\n"); run("UNSOLVED", U, false); run("UNSOLVED, known lag-5 / lag-6 hits removed", U, true);
    std::vector<int> f(29); for (auto& x : f) x = rng() % 29; std::uniform_real_distribution<double> u(0, 1); Words P;
    for (auto& w : U) { std::vector<int> c(w.size()); for (auto& x : c) x = rng() % 29; if (c.size() >= 4 && u(rng) < 0.2) c.back() = f[c[c.size() - 4]]; P.push_back(c); }
    run("PLANT: 20% of words >= 4 runes end with f(rune 3 back)", P, false); }
