// Does any cipher rune sit where a plaintext letter sits? (attempts FIX1). A cipher whose keyed table fixes a symbol (c = p*k mod 29 fixes
// index 0 = F; any keyed permutation family with a common fixed point; a symbol left unenciphered, like the solved pages' literal F) puts
// that cipher rune exactly at the plaintext letter's positions, though its frequency can look flat. Per cipher rune: counts at word-initial,
// word-final, interior positions and as a 1-rune word; chi2 (3 df) of that rune's profile vs all other runes; max over 29 runes, p vs
// runes permuted over the stream (layout kept), 2,000x. Also adjacency: each rune's rate of following/preceding a word break
// asymmetry. Plants: English + 0.4 fillers + doublet rule under (a) c = p*k, k uniform 1..28; (b) a fresh random permutation per rune that
// fixes one rune (S); (c) additive key with F left unenciphered (the solved-page convention).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(1234);
using Words = std::vector<std::vector<int>>;
// profile[r][0..3] = initial (len>=2), final (len>=2), interior, single
static std::vector<double> chis(const Words& W) { std::vector<std::array<double, 4>> P(29); for (auto& w : W) { size_t L = w.size(); for (size_t j = 0; j < L; j++) { int k = L == 1 ? 3 : j == 0 ? 0 : j == L - 1 ? 1 : 2; P[w[j]][k]++; } }
    std::array<double, 4> T{}; for (auto& p : P) for (int k = 0; k < 4; k++) T[k] += p[k]; double NT = T[0] + T[1] + T[2] + T[3]; std::vector<double> o(29);
    for (int r = 0; r < 29; r++) { double nr = P[r][0] + P[r][1] + P[r][2] + P[r][3]; double c = 0; for (int k = 0; k < 4; k++) { double e = nr * T[k] / NT; if (e > 0) c += (P[r][k] - e) * (P[r][k] - e) / e; } o[r] = c; } return o; }
static void report(const char* nm, const Words& W) { auto o = chis(W); int arg = std::max_element(o.begin(), o.end()) - o.begin(); double mx = o[arg]; double sum = 0; for (double x : o) sum += x;
    std::vector<int> flat; for (auto& w : W) for (int x : w) flat.push_back(x); int geM = 0, geS = 0; const int NR = 2000;
    for (int t = 0; t < NR; t++) { std::shuffle(flat.begin(), flat.end(), rng); Words X = W; size_t k = 0; for (auto& w : X) for (auto& x : w) x = flat[k++]; auto c = chis(X); double m = *std::max_element(c.begin(), c.end()), s = 0; for (double x : c) s += x; geM += m >= mx; geS += s >= sum; }
    std::printf("  %-44s max chi2 %6.1f (rune %-2s) p %.4f | sum over runes %6.1f p %.4f\n", nm, mx, LAT[arg], (geM + 1.0) / (NR + 1), sum, (geS + 1.0) / (NR + 1)); std::fflush(stdout); }
int main() { Corpus C(TR); Words U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { U.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    std::printf("per-rune position profile (initial / final / interior / 1-rune word) vs other runes; null: runes permuted over the stream\n"); report("UNSOLVED", U);
    { auto o = chis(U); std::vector<int> id(29); for (int r = 0; r < 29; r++) id[r] = r; std::sort(id.begin(), id.end(), [&](int a, int b) { return o[a] > o[b]; }); std::printf("    top runes:"); for (int k = 0; k < 6; k++) std::printf(" %s %.1f", LAT[id[k]], o[id[k]]); std::printf("\n"); }
    { std::vector<double> h(29, 0); int n = 0; for (auto& w : U) if (w.size() == 1) { h[w[0]]++; n++; } std::printf("    1-rune words (%d):", n); for (int r = 0; r < 29; r++) if (h[r]) std::printf(" %s%.0f", LAT[r], h[r]); std::printf("\n"); }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::uniform_real_distribution<double> u(0, 1);
    for (int mode = 0; mode < 3; mode++) { Words P; size_t off = 20000; int prev = -1; for (size_t w = 0; w < U.size(); w++) { auto p = EW[off++]; bool hasF = false; if (p.size() >= 2 && u(rng) < 0.4) p.insert(p.begin() + rng() % (p.size() + 1), rng() % 29); std::vector<int> c;
            for (int x : p) { auto enc = [&]() { if (mode == 0) return (int)((long)x * (1 + rng() % 28) % 29); if (mode == 1) { std::vector<int> perm; for (int r = 0; r < 29; r++) if (r != 15) perm.push_back(r); std::shuffle(perm.begin(), perm.end(), rng); if (x == 15) return 15; int k = x < 15 ? x : x - 1; return perm[k]; } if (x == 0) return 0; return (int)((x + rng() % 29) % 29); };
                int y = enc(); if (y == prev && u(rng) < 0.81) y = enc(); c.push_back(y); prev = y; (void)hasF; } P.push_back(c); }
        const char* nm[3] = {"plant: c = p*k (F fixed)", "plant: random table fixing one rune", "plant: additive key, F unenciphered"}; report(nm[mode], P); } }
