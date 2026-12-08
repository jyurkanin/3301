// Per-word key schemes, key-blind (attempts WKB1). Each word w is encrypted with its own key k_w(j) (j = position in the word). Each test
// is blind to the per-word key values and has a plant of its own kind (English words + ~0.4 fillers per word at random positions + the
// doublet rule on the final stream). All statistics are within words; z against 100 nulls (doublet-rule random runes, same layout).
//   REP   identical cipher words (>= 3 runes): a per-word key with few states (chosen independently of the word) repeats words
//   ISO   equal runes at lags 2,3,4,6 inside words: any per-word substitution (secret alphabet per word) keeps letter-equality patterns
//   D1/D2/D3  English distribution of k-th order differences inside words: key polynomial in j of degree k-1 per word
//         (D1: constant shift per word [= WS1], D2: k_j = a_w + s_w j (Trithemius-by-word, random step), D3: quadratic); both signs
//   GEO   x = c[j+1] - g c[j] (g = 2..28): key k_j = b_w g^j per word (geometric progression); max over g
//   AFF   ratio (c2-c1)/(c1-c0): per-word affine c = a_w p + b_w (any a_w, b_w)
//   MOD   (word index mod m, j) column coincidences, m = 1..200: key vector repeating every m words; max over m
//   WAUTO word-level ciphertext autokey: c_w[j] = p_w[j] +/- c_{w-1}[...] (aligned from start / from end), or minus the previous word's
//         GP value; IoC of the recovered stream; max over variants
// Plus the REP capacity bound: plants whose per-word key is one of K random vectors, K = 10..10^6, against the unsolved count.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using Words = std::vector<std::vector<int>>;
static std::mt19937 rng(29);
static std::uniform_real_distribution<double> U01(0, 1);
static int md(long x) { return (int)(((x % 29) + 29) % 29); }
static int INV[29];
// English reference distributions (symmetrised for sign conventions)
static std::array<double, 29> PD[4], PA; static std::array<std::array<double, 29>, 29> PG;
static void train(const Words& E) { for (auto& a : PD) a.fill(1e-3); PA.fill(1e-3); for (auto& g : PG) g.fill(1e-3);
    for (auto& w : E) { int L = w.size(); for (int j = 0; j + 1 < L; j++) { PD[1][md(w[j + 1] - w[j])]++; for (int g = 2; g < 29; g++) PG[g][md(w[j + 1] - (long)g * w[j])]++; } for (int j = 0; j + 2 < L; j++) { PD[2][md(w[j + 2] - 2 * w[j + 1] + w[j])]++; int d0 = md(w[j + 1] - w[j]), d1 = md(w[j + 2] - w[j + 1]); if (d0) PA[md((long)d1 * INV[d0])]++; } for (int j = 0; j + 3 < L; j++) PD[3][md(w[j + 3] - 3 * w[j + 2] + 3 * w[j + 1] - w[j])]++; }
    auto sym = [](std::array<double, 29>& a) { std::array<double, 29> b; for (int x = 0; x < 29; x++) b[x] = a[x] + a[md(-x)]; double t = 0; for (double v : b) t += v; for (int x = 0; x < 29; x++) a[x] = b[x] / t; };
    for (int k = 1; k <= 3; k++) sym(PD[k]); for (int g = 2; g < 29; g++) sym(PG[g]); double t = 0; for (double v : PA) t += v; for (auto& v : PA) v /= t; // ratio is sign-invariant already
    PD[1][0] = 0; t = 0; for (double v : PD[1]) t += v; for (auto& v : PD[1]) v /= t; }  // D1 without the zero bin (the doublet rule acts on it)
// REC2: key obeys k[j+2] = a k[j+1] + b k[j] inside each word (any start values per word): x = c[j+2] - a c[j+1] - b c[j] has the English
// distribution of the same combination of plaintext letters (symmetrised for sign). Covers Fibonacci/Lucas-type, linear (a=2,b=-1),
// geometric with offset (a=g+1, b=-g), constant (a=1,b=0 is D1-like).
static std::vector<std::array<double, 29>> PR2(29 * 29); static int FILL = 0;
static void trainRec(const Words& E) { for (int a = 0; a < 29; a++) for (int b = 1; b < 29; b++) { auto& P = PR2[a * 29 + b]; P.fill(1e-3); for (auto& w : E) for (int j = 0; j + 2 < (int)w.size(); j++) P[md(w[j + 2] - (long)a * w[j + 1] - (long)b * w[j])]++; std::array<double, 29> q; for (int x = 0; x < 29; x++) q[x] = P[x] + P[md(-x)]; double s2 = 0; for (double v : q) s2 += v; for (int x = 0; x < 29; x++) P[x] = q[x] / s2; } }
// ---- statistics; returns named values
static const std::vector<std::string> NM = {"REP", "ISO", "D1", "D2", "D3", "AFF", "GEO", "MOD", "WAUTO", "REC2", "UNI"};
struct St { std::vector<double> v; int geoArg = 0, modArg = 0, wArg = 0, recArg = 0; };
static St stats(const Words& W) { St s; s.v.assign(11, 0);
    { double best = -1e9; std::vector<std::array<int, 3>> H; for (auto& w : W) for (int j = 0; j + 2 < (int)w.size(); j++) H.push_back({w[j], w[j + 1], w[j + 2]}); for (int a = 0; a < 29; a++) for (int b = 1; b < 29; b++) { auto& P = PR2[a * 29 + b]; double l = 0; for (auto& t : H) l += std::log2(P[md(t[2] - (long)a * t[1] - (long)b * t[0])] * 29); if (l / H.size() > best) { best = l / H.size(); s.recArg = a * 29 + b; } } s.v[9] = best; }
    { double h[29] = {0}, n = 0; for (auto& w : W) for (int x : w) { h[x]++; n++; } double c = 0; for (double x : h) c += (x - n / 29) * (x - n / 29) / (n / 29); s.v[10] = c; }
    { std::map<std::vector<int>, int> c; for (auto& w : W) if (w.size() >= 3) c[w]++; double p = 0; for (auto& [k, n] : c) p += n * (n - 1) / 2.0; s.v[0] = p; }
    { double h = 0, n = 0; for (auto& w : W) for (int d : {2, 3, 4, 6}) for (int j = 0; j + d < (int)w.size(); j++) { h += w[j] == w[j + d]; n++; } s.v[1] = h / n; }
    for (int k = 1; k <= 3; k++) { double l = 0, n = 0; for (auto& w : W) for (int j = 0; j + k < (int)w.size(); j++) { int x = k == 1 ? md(w[j + 1] - w[j]) : k == 2 ? md(w[j + 2] - 2 * w[j + 1] + w[j]) : md(w[j + 3] - 3 * w[j + 2] + 3 * w[j + 1] - w[j]); if (k == 1 && x == 0) continue; l += std::log2(PD[k][x] * (k == 1 ? 28 : 29)); n++; } s.v[1 + k] = l / n; }
    { double l = 0, n = 0; for (auto& w : W) for (int j = 0; j + 2 < (int)w.size(); j++) { int d0 = md(w[j + 1] - w[j]), d1 = md(w[j + 2] - w[j + 1]); if (!d0) continue; l += std::log2(PA[md((long)d1 * INV[d0])] * 29); n++; } s.v[5] = l / n; }
    { double best = -1e9; for (int g = 2; g < 29; g++) { double l = 0, n = 0; for (auto& w : W) for (int j = 0; j + 1 < (int)w.size(); j++) { l += std::log2(PG[g][md(w[j + 1] - (long)g * w[j])] * 29); n++; } if (l / n > best) { best = l / n; s.geoArg = g; } } s.v[6] = best; }  // raw max; z via nulls of the max
    { double best = -1e9; for (int m = 1; m <= 200; m++) { std::map<std::pair<int, int>, std::array<int, 29>> G; for (size_t w = 0; w < W.size(); w++) for (int j = 0; j < (int)W[w].size() && j < 12; j++) G[{(int)(w % m), j}][W[w][j]]++; double C = 0, E = 0; for (auto& [k, h] : G) { double n = 0; for (int x : h) { C += x * (x - 1) / 2.0; n += x; } E += n * (n - 1) / 2 / 29; } double z = (C - E) / std::sqrt(E * 28 / 29); if (z > best) { best = z; s.modArg = m; } } s.v[7] = best; }
    { double best = -1e9; for (int var = 0; var < 5; var++) { int h[29] = {0}; double n = 0; for (size_t w = 1; w < W.size(); w++) { auto& c = W[w]; auto& q = W[w - 1]; int Lq = q.size(); long val = 0; for (int x : q) val += GP[x]; for (int j = 0; j < (int)c.size(); j++) { int k = var == 0 || var == 1 ? q[j % Lq] : var == 2 || var == 3 ? q[Lq - 1 - (j % Lq)] : md(val); int x = var % 2 == 0 || var == 4 ? md(c[j] - k) : md(c[j] + k); h[x]++; n++; } } double t = 0; for (int x : h) t += (double)x * (x - 1); double ioc = t / (n * (n - 1)) * 29; if (ioc > best) { best = ioc; s.wArg = var; } } s.v[8] = best; }
    return s; }
// ---- text builders
static void doublet(Words& W) { int prev = -1; for (auto& w : W) for (auto& x : w) { if (x == prev && U01(rng) < 0.81) { int y; do y = rng() % 29; while (y == prev); x = y; } prev = x; } }
static Words nullOf(const Words& W) { Words o = W; for (auto& w : o) for (auto& x : w) x = rng() % 29; doublet(o); return o; }
// FILL 0: filler at a random position in the word; 1: at the word end; 2: no fillers
static Words withFillers(const Words& E) { Words o; for (auto w : E) { if (FILL < 2 && w.size() >= 2 && U01(rng) < 0.4) w.insert(FILL == 0 ? w.begin() + rng() % (w.size() + 1) : w.end(), rng() % 29); o.push_back(w); } return o; }
enum Scheme { FLAT, KSTATES, ISO_S, LIN, QUAD, GEO_S, AFF_S, MOD_S, WAUTO_S, FIB_S, PTAUTO_S, KWORD_S };
static Words KW;  // English keywords for KWORD_S (one random keyword per word, repeated across the word)
static Words plant(const Words& Pin, Scheme sc, long K = 0) { Words P = withFillers(Pin), C = P; std::vector<std::vector<int>> keys; if (sc == KSTATES || sc == MOD_S) { long n = sc == MOD_S ? 37 : K; keys.resize(std::min<long>(n, 2000000)); for (auto& k : keys) { k.resize(24); for (auto& x : k) x = rng() % 29; } }
    for (size_t w = 0; w < P.size(); w++) { auto& p = P[w]; auto& c = C[w]; int a = rng() % 29, s = rng() % 29, q = rng() % 29, A = 1 + rng() % 28; std::vector<int> sig(29); std::iota(sig.begin(), sig.end(), 0); if (sc == ISO_S) std::shuffle(sig.begin(), sig.end(), rng); const std::vector<int>* kv = sc == KSTATES ? &keys[rng() % keys.size()] : sc == MOD_S ? &keys[w % 37] : nullptr; long gp = 1; int k0 = rng() % 29, k1 = rng() % 29; const std::vector<int>& kw = KW[rng() % KW.size()];
        for (size_t j = 0; j < p.size(); j++) { int x = p[j]; switch (sc) { case FLAT: c[j] = md(x + (int)(rng() % 29)); break; case KSTATES: case MOD_S: c[j] = md(x + (*kv)[j % 24]); break; case ISO_S: c[j] = sig[x]; break; case LIN: c[j] = md(x + a + (long)s * j); break; case QUAD: c[j] = md(x + a + (long)s * j + (long)q * j * j); break; case GEO_S: c[j] = md(x + (long)(a ? a : 1) * gp); gp = gp * 3 % 29; break; case AFF_S: c[j] = md((long)A * x + a); break; case WAUTO_S: c[j] = w ? md(x + C[w - 1][j % C[w - 1].size()]) : md(x + (int)(rng() % 29)); break;
            case FIB_S: { int k = j == 0 ? k0 : j == 1 ? k1 : md(k0 + k1); if (j >= 2) { k0 = k1; k1 = k; } c[j] = md(x + k); break; }  // Fibonacci-type key per word, random start pair
            case PTAUTO_S: c[j] = w ? md(x + P[w - 1][j % P[w - 1].size()]) : md(x + (int)(rng() % 29)); break;  // previous plaintext word as key
            case KWORD_S: c[j] = md(x + kw[j % kw.size()]); break; } } }
    doublet(C); return C; }
int main() { for (int a = 1; a < 29; a++) for (int b = 1; b < 29; b++) if (a * b % 29 == 1) INV[a] = b;
    Corpus C(TR); Words U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { U.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); Words Etrain(EW.begin() + 60000, EW.end()), Eplant(EW.begin() + 20000, EW.begin() + 20000 + U.size()); train(Etrain); trainRec(Etrain);
    for (auto& w : Etrain) if (w.size() >= 4 && w.size() <= 10) KW.push_back(w);
    auto run = [&](const std::string& nm, const Words& W) { St o = stats(W); const int NR = 60; std::vector<double> m(11, 0), q(11, 0); for (int r = 0; r < NR; r++) { St x = stats(nullOf(W)); for (int k = 0; k < 11; k++) { m[k] += x.v[k] / NR; q[k] += x.v[k] * x.v[k] / NR; } }
        std::printf("  %-36s", nm.c_str()); for (int k = 0; k < 11; k++) { double sd = std::sqrt(std::max(1e-12, q[k] - m[k] * m[k])); double z = (o.v[k] - m[k]) / sd; if (k == 0) z = (o.v[k] - m[k]) / std::sqrt(std::max(1.0, m[k])); std::printf(" %s %+6.1f", NM[k].c_str(), z); } std::printf("  (g=%d m=%d v%d rec a=%d b=%d; REP %.0f/%.1f)\n", o.geoArg, o.modArg, o.wArg, o.recArg / 29, o.recArg % 29, o.v[0], m[0]); std::fflush(stdout); };
    std::printf("z against doublet-rule random runes in the same layout (60x); REP z = (obs - null)/sqrt(null); positive = the scheme's structure\n");
    run("UNSOLVED", U);
    const char* FN[3] = {"fillers at random positions", "fillers at word ends", "no fillers"};
    for (FILL = 0; FILL < 3; FILL++) { std::printf("\n-- plants, %s\n", FN[FILL]);
        run("plant: flat key (no structure)", plant(Eplant, FLAT));
        run("plant: key one of 1,000 vectors", plant(Eplant, KSTATES, 1000));
        run("plant: secret alphabet per word", plant(Eplant, ISO_S));
        run("plant: linear key a+s*j per word", plant(Eplant, LIN));
        run("plant: quadratic key per word", plant(Eplant, QUAD));
        run("plant: geometric key b*3^j per word", plant(Eplant, GEO_S));
        run("plant: Fibonacci-type key per word", plant(Eplant, FIB_S));
        run("plant: affine a*p+b per word", plant(Eplant, AFF_S));
        run("plant: key vector repeats every 37 wds", plant(Eplant, MOD_S));
        run("plant: word ciphertext autokey", plant(Eplant, WAUTO_S));
        run("plant: word plaintext autokey", plant(Eplant, PTAUTO_S));
        run("plant: English keyword per word", plant(Eplant, KWORD_S));
        run("English plaintext (no key)", withFillers(Eplant)); }
    FILL = 0;
    // capacity bound
    std::printf("\nREP capacity: identical words (>= 3 runes) when each word's key is one of K random vectors (20 plants each)\n"); St uo = stats(U); double nm = 0; for (int r = 0; r < 100; r++) nm += stats(nullOf(U)).v[0] / 100; std::printf("  UNSOLVED %.0f; random-rune null %.1f\n", uo.v[0], nm);
    for (long K : {10L, 100L, 1000L, 10000L, 100000L, 1000000L}) { double t = 0, t2 = 0; for (int r = 0; r < 20; r++) { double x = stats(plant(Eplant, KSTATES, K)).v[0]; t += x / 20; t2 += x * x / 20; } std::printf("  K = %7ld: %.1f (sd %.1f)\n", K, t, std::sqrt(std::max(0.0, t2 - t * t))); std::fflush(stdout); } }
