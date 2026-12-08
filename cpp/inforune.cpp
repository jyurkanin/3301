// Rune-level information content (attempts INF1; analysis items 1-4, 13-16, 17-18). Every statistic is compared with a null of the same
// length and word layout: uniform runes with the doublet rule (q 0.81) - i.e. what a generator with no message produces. Texts: unsolved
// cipher; calibration: solved cipher (mixed weak ciphers), solved plaintext, English; power plants: English + flat key + fillers (the E56
// model: should be invisible), English + a repeating key of period 1,000 with 9% fillers (structure a good test should see).
//  (1) conditional block entropies h_k = H(x | k previous runes), k = 0..3, Miller-Madow corrected
//  (2) adaptive code lengths (bits/rune) of KT context models: order 0-3, within-word lag-5 and lag-6 contexts, and their Bayesian mixture
//  (3) Lempel-Ziv match-length entropy-rate estimate (Kontoyiannis)
//  (4) mutual information I(d) between runes d apart, d = 1..2,000 (pairs inside a segment), z per lag against the null; counts of large z
//  (13) positional streams (first / second / last rune of each word): IoC and order-1 conditional entropy
//  (14) difference streams c[i+d] - c[i] inside words, d = 1..6: IoC of the differences
//  (15) bit streams (index parity, prime mod 4, low/high half): conditional entropy with 1-12 bits of context
//  (16) words as base-29 numbers mod 2, 3, 5, 7: chi-square
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <unordered_map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Text { std::vector<int> r, w, s; };  // runes, word id, segment id
static std::mt19937 rng(31415);
static std::uniform_real_distribution<double> U01(0, 1);
static Text nullOf(const Text& T) { Text o = T; int prev = -1; for (size_t i = 0; i < o.r.size(); i++) { int x = rng() % 29; if (x == prev && U01(rng) < 0.81) x = rng() % 29; o.r[i] = x; prev = x; } return o; }
// ---------- statistics: each returns a vector of named numbers
static double blockH(const std::vector<int>& r, int k, const std::vector<int>& s, int A = 29) { std::unordered_map<uint64_t, double> c; double n = 0; for (size_t i = 0; i + k <= r.size(); i++) { if (k && s[i] != s[i + k - 1]) continue; uint64_t key = 0; for (int j = 0; j < k; j++) key = key * A + r[i + j]; c[key]++; n++; } double h = 0; for (auto& [x, m] : c) h -= m / n * std::log2(m / n); return k ? h + (c.size() - 1) / (2 * n * std::log(2)) : 0; }
static std::vector<double> sBlock(const Text& T) { std::vector<double> o; for (int k = 0; k <= 3; k++) o.push_back(blockH(T.r, k + 1, T.s) - blockH(T.r, k, T.s)); return o; }
static std::vector<double> sCode(const Text& T) { // KT models, adaptive; returns bits/rune for 6 models + mixture
    const int NM = 6; std::vector<std::unordered_map<uint64_t, std::array<float, 30>>> tab(NM); std::vector<double> L(NM, 0); double mixL = 0; std::vector<double> lw(NM, -std::log2((double)NM));
    for (size_t i = 0; i < T.r.size(); i++) { int x = T.r[i]; double pm[NM]; for (int m = 0; m < NM; m++) { uint64_t ctx; if (m <= 3) { ctx = m; for (int j = 1; j <= m; j++) ctx = ctx * 30 + (i >= (size_t)j && T.s[i - j] == T.s[i] ? T.r[i - j] : 29); } else { int lag = m == 4 ? 5 : 6; ctx = 1000 + (i >= (size_t)lag && T.w[i - lag] == T.w[i] ? T.r[i - lag] : 29); }
            auto& e = tab[m][ctx]; double p = (e[x] + 0.5) / (e[29] + 14.5); pm[m] = p; L[m] -= std::log2(p); e[x]++; e[29]++; }
        double mx = -1e300; for (int m = 0; m < NM; m++) mx = std::max(mx, lw[m]); double z = 0, pmix = 0; for (int m = 0; m < NM; m++) { double w = std::exp2(lw[m] - mx); z += w; pmix += w * pm[m]; } pmix /= z; mixL -= std::log2(pmix);
        for (int m = 0; m < NM; m++) lw[m] += std::log2(pm[m]); }
    std::vector<double> o; for (double l : L) o.push_back(l / T.r.size()); o.push_back(mixL / T.r.size()); return o; }
static std::vector<double> sLZ(const Text& T) { const auto& x = T.r; size_t n = x.size(); double acc = 0; for (size_t i = 1; i < n; i++) { size_t best = 0; for (size_t j = 0; j < i; j++) { size_t l = 0; while (i + l < n && x[j + l] == x[i + l]) l++; best = std::max(best, l); } acc += (best + 1) / std::log2((double)i + 1); } return {(double)(n - 1) / acc}; }
static std::vector<double> sMI(const Text& T, int D) { std::vector<double> o(D + 1, 0); for (int d = 1; d <= D; d++) { static double c[29][29]; double a[29] = {0}, b[29] = {0}, n = 0; std::fill(&c[0][0], &c[0][0] + 29 * 29, 0); for (size_t i = 0; i + d < T.r.size(); i++) { if (T.s[i] != T.s[i + d]) continue; c[T.r[i]][T.r[i + d]]++; a[T.r[i]]++; b[T.r[i + d]]++; n++; } double m = 0; for (int p = 0; p < 29; p++) for (int q = 0; q < 29; q++) if (c[p][q] > 0) m += c[p][q] / n * std::log2(c[p][q] * n / (a[p] * b[q])); o[d] = m; } return o; }
static double ioc(const std::vector<int>& v, int A = 29) { std::vector<double> h(A, 0); for (int x : v) h[x]++; double s = 0; for (double c : h) s += c * (c - 1); return s / ((double)v.size() * (v.size() - 1)) * A; }
static double condH1(const std::vector<int>& v, int A = 29) { std::vector<int> s(v.size(), 0); return blockH(v, 2, s, A) - blockH(v, 1, s, A); }
static std::vector<double> sPos(const Text& T) { std::vector<int> f, sc, l; for (size_t i = 0; i < T.r.size(); i++) { bool st = i == 0 || T.w[i] != T.w[i - 1], en = i + 1 == T.r.size() || T.w[i + 1] != T.w[i]; if (st) f.push_back(T.r[i]); if (en) l.push_back(T.r[i]); if (!st && (i < 2 || T.w[i - 2] != T.w[i])) sc.push_back(T.r[i]); } return {ioc(f), condH1(f), ioc(sc), ioc(l), condH1(l)}; }
static std::vector<double> sDiff(const Text& T) { std::vector<double> o; for (int d = 1; d <= 6; d++) { std::vector<int> v; for (size_t i = 0; i + d < T.r.size(); i++) if (T.w[i] == T.w[i + d]) v.push_back(((T.r[i + d] - T.r[i]) % 29 + 29) % 29); o.push_back(ioc(v)); } return o; }
static std::vector<double> sBits(const Text& T) { std::vector<double> o; for (int kind = 0; kind < 3; kind++) { std::vector<int> b; for (int x : T.r) b.push_back(kind == 0 ? x & 1 : kind == 1 ? (GP[x] % 4 == 3) : x >= 15); std::vector<int> s(b.size(), 0); for (int k : {1, 4, 8, 12}) o.push_back(blockH(b, k + 1, s, 2) - blockH(b, k, s, 2)); } return o; }
static std::vector<double> sBase(const Text& T) { std::vector<double> o; for (int p : {2, 3, 5, 7}) { std::vector<double> h(p, 0); double n = 0; long v = 0; for (size_t i = 0; i < T.r.size(); i++) { v = (v * 29 + T.r[i]) % p; bool en = i + 1 == T.r.size() || T.w[i + 1] != T.w[i]; if (en) { h[v]++; n++; v = 0; } } double c = 0; for (double x : h) c += (x - n / p) * (x - n / p) / (n / p); o.push_back(c); } return o; }
// ---------- driver
using Fn = std::vector<double> (*)(const Text&);
static void block(const char* title, const std::vector<std::string>& names, Fn f, const std::vector<std::pair<std::string, Text>>& texts, int NR) {
    std::printf("\n== %s\n", title); for (auto& [nm, T] : texts) { auto o = f(T); std::vector<double> m(o.size(), 0), s2(o.size(), 0); for (int r = 0; r < NR; r++) { auto x = f(nullOf(T)); for (size_t k = 0; k < o.size(); k++) { m[k] += x[k] / NR; s2[k] += x[k] * x[k] / NR; } }
        std::printf("  %-26s", nm.c_str()); for (size_t k = 0; k < o.size(); k++) { double sd = std::sqrt(std::max(1e-18, s2[k] - m[k] * m[k])); std::printf(" %s %.4f(%+.1f)", names[k].c_str(), o[k], (o[k] - m[k]) / sd); } std::printf("\n"); std::fflush(stdout); } }
int main() { Corpus C(TR); auto mk = [&](std::initializer_list<int> segs, const std::vector<int>* alt = nullptr) { Text T; size_t k = 0; for (int s : segs) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { T.r.push_back(alt ? (*alt)[k + i - a] : C.runes[i]); T.w.push_back(C.word[i]); T.s.push_back(s); } k += b - a; } return T; };
    Text Ut = mk({7, 8, 9, 11, 12, 13, 14, 15}), Sc = mk({0, 1, 2, 3, 4, 5, 6, 16, 17}); auto PL = stream("lp_plain", 2977); Text Sp = mk({0, 1, 2, 3, 4, 5, 6, 16, 17}, &PL);
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); Text En, Ef, Ep; { size_t wi = 30000; int id = 0; while (En.r.size() < Ut.r.size()) { for (int x : EW[wi]) { En.r.push_back(x); En.w.push_back(id); En.s.push_back(0); } wi++; id++; } En.r.resize(Ut.r.size()); En.w.resize(Ut.r.size()); En.s.resize(Ut.r.size()); }
    // E56-like plant: English word layout + fillers, flat key with repair => runes uniform up to the rule (layout from English + fillers)
    { int id = 0; size_t wi = 40000; while (Ef.r.size() < Ut.r.size()) { int L = EW[wi].size() + ((EW[wi].size() >= 2 && U01(rng) < 0.4) ? 1 : 0); for (int k = 0; k < L; k++) { Ef.r.push_back(0); Ef.w.push_back(id); Ef.s.push_back(0); } wi++; id++; } Ef.r.resize(Ut.r.size()); Ef.w.resize(Ut.r.size()); Ef.s.resize(Ut.r.size()); Ef = nullOf(Ef); }
    // periodic-key plant: English + key of period 1,000, fillers 9%, repair 0.81
    { std::vector<int> key(1000); for (auto& k : key) k = rng() % 29; Ep = En; long j = 0; int prev = -1; for (size_t i = 0; i < Ep.r.size(); i++) { int y; if (U01(rng) < 0.09) { do y = rng() % 29; while (y == prev); } else { y = (En.r[i] + key[j % 1000]) % 29; if (y == prev && U01(rng) < 0.81) { j++; y = (En.r[i] + key[j % 1000]) % 29; } j++; } Ep.r[i] = y; prev = y; } }
    std::vector<std::pair<std::string, Text>> all = {{"UNSOLVED", Ut}, {"solved cipher", Sc}, {"solved plaintext", Sp}, {"English", En}, {"plant E56 (flat key)", Ef}, {"plant period-1000 key", Ep}};
    std::printf("log2(29) = %.4f bits; z against the doublet-rule null with the same layout\n", std::log2(29.0));
    block("(1) conditional entropy h_k (bits), Miller-Madow", {"h0", "h1", "h2", "h3"}, sBlock, all, 100);
    block("(2) adaptive code length (bits/rune)", {"o0", "o1", "o2", "o3", "lag5w", "lag6w", "mix"}, sCode, all, 60);
    block("(13) positional streams: IoC first, H1 first, IoC second, IoC last, H1 last", {"IoCf", "H1f", "IoC2", "IoCl", "H1l"}, sPos, all, 200);
    block("(14) IoC of within-word differences c[i+d]-c[i], d=1..6", {"d1", "d2", "d3", "d4", "d5", "d6"}, sDiff, all, 200);
    block("(15) bit streams: conditional entropy with 1/4/8/12 bits of context (parity, prime mod 4, high half)", {"par1", "par4", "par8", "par12", "p4_1", "p4_4", "p4_8", "p4_12", "hi1", "hi4", "hi8", "hi12"}, sBits, all, 60);
    block("(16) words as base-29 numbers mod 2/3/5/7: chi-square", {"m2", "m3", "m5", "m7"}, sBase, all, 200);
    { std::vector<std::pair<std::string, Text>> sub = {{"UNSOLVED", Ut}, {"English", En}, {"plant period-1000 key", Ep}}; block("(3) Lempel-Ziv match-length entropy rate (bits/rune)", {"H_LZ"}, sLZ, sub, 20); }
    // (4) MI spectrum
    std::printf("\n== (4) mutual information I(d), d = 1..2000, z against 40 nulls\n"); const int D = 2000;
    for (auto& [nm, T] : std::vector<std::pair<std::string, Text>>{{"UNSOLVED", Ut}, {"plant period-1000 key", Ep}}) { auto o = sMI(T, D); std::vector<double> m(D + 1, 0), s2(D + 1, 0); const int NR = 40; for (int r = 0; r < NR; r++) { auto x = sMI(nullOf(T), D); for (int d = 1; d <= D; d++) { m[d] += x[d] / NR; s2[d] += x[d] * x[d] / NR; } }
        std::vector<std::pair<double, int>> z; int n3 = 0, n4 = 0; for (int d = 1; d <= D; d++) { double sd = std::sqrt(std::max(1e-18, s2[d] - m[d] * m[d])), zz = (o[d] - m[d]) / sd; z.push_back({zz, d}); n3 += zz > 3; n4 += zz > 4; } std::sort(z.rbegin(), z.rend());
        std::printf("  %-26s lags with z>3: %d (Gaussian expectation ~2.7), z>4: %d; top:", nm.c_str(), n3, n4); for (int k = 0; k < 8; k++) std::printf(" d=%d %+.1f", z[k].second, z[k].first); std::printf("\n"); std::fflush(stdout); } }
