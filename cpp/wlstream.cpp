// Word-length stream of the unsolved text (punctuation ignored: every separator just ends a word), written to
// results/wordlen_stream.txt, then searched for patterns. Every test is run on the unsolved stream, the solved
// stream and an English stream of the unsolved size, each against 2,000 shuffles of its own lengths (attempts WLS1).
//   A  autocorrelation, lags 1-40
//   B  periodicity: mean length by phase i mod P, P = 2..200 (chi-square-like F over phases), best P
//   C  mutual information between consecutive lengths (bins 1..8+), and between lengths 2 apart
//   D  repeated length n-grams (n = 4..10) and the longest repeated run
//   E  equal-neighbour pairs, longest run of one length, runs up/down
//   F  lengths as digits: best-offset matches against pi, e, phi, sqrt2 (12,000 digits; 0 read as 10, pilish style)
//   G  word-start positions that are prime (rune index from the start of each segment and from the start of the text)
//   H  length parity as bits -> bytes (8 alignments): share of printable ASCII
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <gmp.h>
#include <map>
#include <random>
#include <set>
#include <thread>
#include <unordered_map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<int> V;
// ---------- digits via GMP fixed point ----------
static void atan_inv(mpz_t r, unsigned long x, const mpz_t scale) { mpz_t t, term; mpz_inits(t, term, nullptr); mpz_set_ui(r, 0); mpz_tdiv_q_ui(t, scale, x); unsigned long x2 = x * x;
    for (unsigned long k = 1; mpz_sgn(t); k += 2) { mpz_tdiv_q_ui(term, t, k); if ((k / 2) % 2) mpz_sub(r, r, term); else mpz_add(r, r, term); mpz_tdiv_q_ui(t, t, x2); } mpz_clears(t, term, nullptr); }
static V digits(const std::string& which, int n) {
    mpz_t sc, r, a, b; mpz_inits(sc, r, a, b, nullptr); mpz_ui_pow_ui(sc, 10, n + 20);
    if (which == "pi") { atan_inv(a, 5, sc); atan_inv(b, 239, sc); mpz_mul_ui(a, a, 16); mpz_mul_ui(b, b, 4); mpz_sub(r, a, b); }
    else if (which == "e") { mpz_set(a, sc); mpz_set(r, sc); for (unsigned long k = 1; mpz_sgn(a); k++) { mpz_tdiv_q_ui(a, a, k); mpz_add(r, r, a); } }
    else if (which == "sqrt2") { mpz_mul(a, sc, sc); mpz_mul_ui(a, a, 2); mpz_sqrt(r, a); }
    else { mpz_mul(a, sc, sc); mpz_mul_ui(a, a, 5); mpz_sqrt(r, a); mpz_add(r, r, sc); mpz_tdiv_q_ui(r, r, 2); } // phi
    char* s = mpz_get_str(nullptr, 10, r); V d; for (int i = 0; i < n; i++) d.push_back(s[i] - '0'); free(s); mpz_clears(sc, r, a, b, nullptr); return d; }
// ---------- statistics ----------
static double mean(const V& L) { double s = 0; for (int x : L) s += x; return s / L.size(); }
static double acf(const V& L, int d) { double m = mean(L), sxx = 0, sxy = 0; for (int x : L) sxx += (x - m) * (x - m); for (size_t i = 0; i + d < L.size(); i++) sxy += (L[i] - m) * (L[i + d] - m); return (sxy / (L.size() - d)) / (sxx / L.size()); }
static double phaseF(const V& L, int P) { double m = mean(L), v = 0; for (int x : L) v += (x - m) * (x - m); v /= L.size(); std::vector<double> s(P, 0), c(P, 0); for (size_t i = 0; i < L.size(); i++) { s[i % P] += L[i]; c[i % P]++; }
    double f = 0; for (int p = 0; p < P; p++) { double d = s[p] / c[p] - m; f += c[p] * d * d / v; } return (f - (P - 1)) / std::sqrt(2.0 * (P - 1)); } // ~z
static double mi(const V& L, int d) { const int B = 8; std::vector<double> j(B * B, 0), a(B, 0), b(B, 0); double n = 0; for (size_t i = 0; i + d < L.size(); i++) { int x = std::min(L[i], B) - 1, y = std::min(L[i + d], B) - 1; j[x * B + y]++; a[x]++; b[y]++; n++; }
    double s = 0; for (int x = 0; x < B; x++) for (int y = 0; y < B; y++) if (j[x * B + y] > 0) s += j[x * B + y] / n * std::log2(j[x * B + y] * n / (a[x] * b[y])); return s; }
static long repeats(const V& L, int k) { std::unordered_map<uint64_t, int> c; for (size_t i = 0; i + k <= L.size(); i++) { uint64_t h = 0; for (int t = 0; t < k; t++) h = h * 16 + std::min(L[i + t], 15); c[h]++; } long r = 0; for (auto& [h, n] : c) r += n - 1; return r; }
static int longestRepeat(const V& L) { for (int k = 4; k < 60; k++) if (repeats(L, k) == 0) return k - 1; return 60; }
static double eqnb(const V& L) { long e = 0; for (size_t i = 1; i < L.size(); i++) e += L[i] == L[i - 1]; return e; }
static double longestSame(const V& L) { int b = 1, c = 1; for (size_t i = 1; i < L.size(); i++) { c = L[i] == L[i - 1] ? c + 1 : 1; b = std::max(b, c); } return b; }
static double runsUD(const V& L) { long r = 0; int prev = 0; for (size_t i = 1; i < L.size(); i++) { int s = (L[i] > L[i - 1]) - (L[i] < L[i - 1]); if (s && s != prev) { r++; prev = s; } } return r; }
static double asciiShare(const V& L) { double best = 0; for (int al = 0; al < 8; al++) { long ok = 0, n = 0; for (size_t i = al; i + 8 <= L.size(); i += 8) { int byte = 0; for (int t = 0; t < 8; t++) byte = byte * 2 + (L[i + t] & 1); n++; ok += byte >= 32 && byte < 127; } best = std::max(best, (double)ok / n); } return best; }
struct Text { std::string name; V L; std::vector<std::vector<int>> segL; };
int main() {
    Corpus C(TR); std::vector<Text> T(3); T[0].name = "unsolved"; T[1].name = "solved"; T[2].name = "English";
    auto get = [&](std::vector<int> segs, Text& t) { for (int s : segs) { auto [a, b] = C.seg_range(s); V sl; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) sl.push_back(0); sl.back()++; } t.segL.push_back(sl); t.L.insert(t.L.end(), sl.begin(), sl.end()); } };
    get({7, 8, 9, 10, 11, 12, 13, 14, 15}, T[0]); get({0, 1, 2, 3, 4, 5, 6, 16, 17}, T[1]);
    { auto EW = english_words(EN, 400000); V sl; for (size_t i = 5000; i < 5000 + T[0].L.size(); i++) sl.push_back(EW[i].size()); T[2].L = sl; T[2].segL = {sl}; }
    { FILE* f = fopen("/home/justin/code/3301/cpp/results/wordlen_stream.txt", "w"); std::fprintf(f, "# unsolved word lengths in runes, segments 7-15 in order, punctuation ignored (%zu words, %ld runes)\n# one line per segment, then the whole stream on the last line\n", T[0].L.size(), (long)std::accumulate(T[0].L.begin(), T[0].L.end(), 0L));
      int sg = 7; for (auto& sl : T[0].segL) { std::fprintf(f, "seg%d:", sg++); for (size_t i = 0; i < sl.size(); i++) std::fprintf(f, "%s%d", i ? "," : "", sl[i]); std::fprintf(f, "\n"); }
      std::fprintf(f, "all:"); for (size_t i = 0; i < T[0].L.size(); i++) std::fprintf(f, "%s%d", i ? "," : "", T[0].L[i]); std::fprintf(f, "\n"); fclose(f); }
    std::printf("stream written: results/wordlen_stream.txt (%zu words)\nfirst 60: ", T[0].L.size()); for (int i = 0; i < 60; i++) std::printf("%d ", T[0].L[i]); std::printf("\n");
    const int NS = 2000; std::mt19937 rng(17);
    // generic: observed value vs shuffle distribution; two-sided p via rank, report z
    auto test = [&](const char* label, std::function<double(const V&)> f, Text& t, bool lowIsSignal = false) {
        double o = f(t.L); std::vector<double> v(NS); std::vector<std::thread> th; std::atomic<int> nx{0};
        for (int w = 0; w < 8; w++) th.emplace_back([&, w] { std::mt19937 r(1000 + w * 7919); for (int k; (k = nx++) < NS;) { V X = t.L; std::shuffle(X.begin(), X.end(), r); v[k] = f(X); } }); for (auto& x : th) x.join();
        double m = 0, s = 0; for (double x : v) m += x; m /= NS; for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / NS); int hi = 0, lo = 0; for (double x : v) { hi += x >= o; lo += x <= o; }
        double p = std::min(1.0, 2.0 * (std::min(hi, lo) + 1.0) / (NS + 1)); (void)lowIsSignal;
        std::printf("    %-46s obs %9.4f  shuffled %9.4f ± %-8.4f z %+6.2f  p(two-sided) %.3f%s\n", label, o, m, s, s > 0 ? (o - m) / s : 0, p, p < 0.01 ? "  *" : ""); };
    for (auto& t : T) {
        std::printf("\n=== %s (%zu words, mean %.2f) ===\n", t.name.c_str(), t.L.size(), mean(t.L));
        std::printf("  A autocorrelation (lags with |z| > 2.5 listed; 40 lags tested)\n");
        { std::vector<std::vector<double>> v(41); for (int k = 0; k < 400; k++) { V X = t.L; std::shuffle(X.begin(), X.end(), rng); for (int d = 1; d <= 40; d++) v[d].push_back(acf(X, d)); }
          int listed = 0; double maxz = 0; int md = 0; for (int d = 1; d <= 40; d++) { double m = 0, s = 0; for (double x : v[d]) m += x; m /= v[d].size(); for (double x : v[d]) s += (x - m) * (x - m); s = std::sqrt(s / v[d].size()); double z = (acf(t.L, d) - m) / s;
            if (std::fabs(z) > std::fabs(maxz)) { maxz = z; md = d; } if (std::fabs(z) > 2.5) { std::printf("    lag %2d  r %+.3f  z %+.2f\n", d, acf(t.L, d), z); listed++; } }
          std::printf("    largest |z| %.2f at lag %d (max of 40 lags under noise: ~2.5-3.0)\n", std::fabs(maxz), md); }
        test("B best periodicity z over P = 2..200", [](const V& L) { double b = -1e9; for (int P = 2; P <= 200; P++) b = std::max(b, phaseF(L, P)); return b; }, t);
        { double b = -1e9; int bp = 0; for (int P = 2; P <= 200; P++) { double z = phaseF(t.L, P); if (z > b) { b = z; bp = P; } } std::printf("      (best period %d)\n", bp); }
        test("C mutual information L(i), L(i+1) [bits]", [](const V& L) { return mi(L, 1); }, t);
        test("C mutual information L(i), L(i+2) [bits]", [](const V& L) { return mi(L, 2); }, t);
        for (int k : {4, 5, 6, 8, 10}) { char l[64]; std::snprintf(l, sizeof l, "D repeated %d-grams of lengths", k); test(l, [k](const V& L) { return (double)repeats(L, k); }, t); }
        test("D longest repeated run of lengths", [](const V& L) { return (double)longestRepeat(L); }, t);
        test("E equal neighbouring lengths", eqnb, t);
        test("E longest run of one length", longestSame, t);
        test("E runs up/down (turning points)", runsUD, t);
        test("H parity bits -> printable ASCII share (best of 8)", asciiShare, t);
    }
    // F: digits
    std::printf("\n=== F lengths as digits (best offset 0..9000; 0 read as 10) ===\n");
    for (std::string c : {"pi", "e", "phi", "sqrt2"}) { V d = digits(c, 12100); for (auto& x : d) if (x == 0) x = 10;
        for (int ti = 0; ti < 3; ti++) { auto& L = T[ti].L; int n = std::min<int>(L.size(), 3000);
            auto best = [&](const V& X, int& bo) { int b = -1; for (int o = 0; o + n <= (int)d.size() && o <= 9000; o++) { int m = 0; for (int i = 0; i < n; i++) m += X[i] == d[o + i]; if (m > b) { b = m; bo = o; } } return b; };
            int bo; int ob = best(L, bo); std::vector<double> v(40); std::atomic<int> nx{0}; std::vector<std::thread> th;
            for (int w = 0; w < 8; w++) th.emplace_back([&, w] { std::mt19937 r(50 + w); for (int k; (k = nx++) < 40;) { V X(L.begin(), L.begin() + n); std::shuffle(X.begin(), X.end(), r); int q; v[k] = best(X, q); } }); for (auto& x : th) x.join();
            double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / v.size());
            std::printf("  %-6s %-9s best %d matches of %d at offset %d; shuffled best %.1f ± %.1f (z %+.2f)\n", c.c_str(), T[ti].name.c_str(), ob, n, bo, m, s, (ob - m) / s); } }
    // G: prime word-start positions
    std::printf("\n=== G word starts at prime rune positions (unsolved) ===\n");
    { auto isp = [](long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; };
      auto count = [&](const std::vector<V>& segL, bool global, bool oneBased) { long c = 0, pos = 0; for (auto& sl : segL) { long p = global ? pos : 0; for (int x : sl) { c += isp(p + oneBased); p += x; } pos += std::accumulate(sl.begin(), sl.end(), 0L); } return (double)c; };
      for (int g = 0; g < 2; g++) for (int ob = 0; ob < 2; ob++) { double o = count(T[0].segL, g, ob); std::vector<double> v; for (int k = 0; k < 500; k++) { auto S = T[0].segL; for (auto& sl : S) std::shuffle(sl.begin(), sl.end(), rng); v.push_back(count(S, g, ob)); }
        double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / v.size());
        std::printf("  positions from %s start, %s-based: %.0f prime word starts, shuffled %.1f ± %.1f (z %+.2f)\n", g ? "text" : "segment", ob ? "1" : "0", o, m, s, (o - m) / s); } }
}
