// Are the word breaks real? (1) rune totals; (2) word-length distribution: unsolved vs solved LP (cipher word lengths =
// plaintext word lengths there) vs English; (3) consecutive word-length correlation; (4) words per sentence;
// (5) the word-internal echoes (lag-5 equality, lag-6 c' = 24 - 2c) with the TRUE breaks vs breaks re-placed at random
// (a) word lengths shuffled, (b) breaks thrown uniformly with the same count. If echoes need the true breaks, the breaks carry cipher structure.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> UNS = {7, 8, 9, 10, 11, 12, 13, 14, 15}, SOL = {0, 1, 2, 3, 4, 5, 6, 16, 17};
static void lens(const Corpus& C, const std::vector<int>& segs, std::vector<int>& L, std::vector<int>& sentW) {
    for (int s : segs) { auto [a, b] = C.seg_range(s); int cnt = 0; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { L.push_back(0); if (i > a && C.clause[i] != C.clause[i - 1]) { sentW.push_back(cnt); cnt = 0; } cnt++; } L.back()++; } if (cnt) sentW.push_back(cnt); } }
static void dist(const char* lab, const std::vector<int>& L) {
    std::map<int, int> h; double m = 0; for (int x : L) { h[std::min(x, 12)]++; m += x; } m /= L.size();
    std::printf("%-22s words %6zu  mean %.2f  |", lab, L.size(), m); for (int k = 1; k <= 12; k++) std::printf(" %4.1f", 100.0 * h[k] / L.size()); std::printf("\n"); }
static double corr(const std::vector<int>& L) { double mx = 0, sxx = 0, sxy = 0; int n = L.size() - 1; for (int x : L) mx += x; mx /= L.size(); for (size_t i = 0; i + 1 < L.size(); i++) { sxy += (L[i] - mx) * (L[i + 1] - mx); } for (int x : L) sxx += (x - mx) * (x - mx); return (sxy / n) / (sxx / L.size()); }
static std::pair<double, double> echo(const std::vector<int>& R, const std::vector<int>& L) {  // z of lag-5 equality and lag-6 map within words given breaks L over runes R
    long e5 = 0, n5 = 0, e6 = 0, n6 = 0; size_t k = 0; for (int len : L) { for (int j = 0; j + 5 < len; j++) { n5++; e5 += R[k + j] == R[k + j + 5]; } for (int j = 0; j + 6 < len; j++) { n6++; e6 += R[k + j + 6] == ((24 - 2 * R[k + j]) % 29 + 29) % 29; } k += len; }
    double x5 = n5 / 29.0, x6 = n6 / 29.0; return {(e5 - x5) / std::sqrt(x5), (e6 - x6) / std::sqrt(x6)}; }
int main() {
    Corpus C(TR); std::printf("runes: whole transcription %zu", C.runes.size()); long u = 0; for (int s : UNS) { auto [a, b] = C.seg_range(s); u += b - a; } std::printf("; unsolved segments 7-15 %ld", u); long so = 0; for (int s : SOL) { auto [a, b] = C.seg_range(s); so += b - a; } std::printf("; solved %ld\n", so);
    std::vector<int> LU, SU, LS, SS; lens(C, UNS, LU, SU); lens(C, SOL, LS, SS);
    std::vector<int> LE; { auto EW = english_words(EN, 60000); for (auto& w : EW) LE.push_back(w.size()); }
    std::printf("word length %% (1..11, 12+):\n"); dist("unsolved", LU); dist("solved LP plaintext", LS); dist("English (Walden+Med.)", LE);
    // chi2 unsolved vs solved distribution
    { std::map<int, double> hu, hs; for (int x : LU) hu[std::min(x, 12)]++; for (int x : LS) hs[std::min(x, 12)]++; double ch = 0; for (int k = 1; k <= 12; k++) { double e = hs[k] / LS.size() * LU.size(); if (e > 0) ch += (hu[k] - e) * (hu[k] - e) / e; } std::printf("chi2 unsolved vs solved-LP shape: %.0f (11 df)\n", ch); }
    std::printf("consecutive word-length correlation: unsolved %.3f, solved %.3f, English %.3f\n", corr(LU), corr(LS), corr(LE));
    auto mean = [](const std::vector<int>& v) { double s = 0; for (int x : v) s += x; return s / v.size(); };
    std::printf("words per clause/sentence: unsolved %.1f (%zu), solved %.1f (%zu)\n", mean(SU), SU.size(), mean(SS), SS.size());
    // echoes with true vs random breaks (unsolved segments 7-15 except the 9-rune seg 10)
    std::vector<int> R, LW; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) LW.push_back(0); LW.back()++; R.push_back(C.runes[i]); } }
    auto [t5, t6] = echo(R, LW); std::printf("echo z with TRUE breaks: lag-5 equality %.2f, lag-6 map %.2f\n", t5, t6);
    std::mt19937 rng(8); const int T = 1000; std::vector<double> a5, a6, b5, b6;
    for (int t = 0; t < T; t++) { auto L2 = LW; std::shuffle(L2.begin(), L2.end(), rng); auto [x, y] = echo(R, L2); a5.push_back(x); a6.push_back(y);
        std::vector<int> cut(R.size() - 1); for (size_t i = 0; i < cut.size(); i++) cut[i] = i + 1; std::shuffle(cut.begin(), cut.end(), rng); cut.resize(LW.size() - 1); std::sort(cut.begin(), cut.end());
        std::vector<int> L3; int prev = 0; for (int c : cut) { L3.push_back(c - prev); prev = c; } L3.push_back(R.size() - prev); auto [p, q] = echo(R, L3); b5.push_back(p); b6.push_back(q); }
    auto rep = [&](const char* lab, std::vector<double> v5, std::vector<double> v6) { int g5 = 0, g6 = 0, g56 = 0; for (int i = 0; i < T; i++) { g5 += v5[i] >= t5; g6 += v6[i] >= t6; g56 += v5[i] >= t5 && v6[i] >= t6; }
        std::sort(v5.begin(), v5.end()); std::sort(v6.begin(), v6.end()); std::printf("  %-34s lag-5 z median %5.2f 95%% %5.2f (p %.3f) | lag-6 z median %5.2f 95%% %5.2f (p %.3f) | both p %.3f\n", lab, v5[T / 2], v5[T * 95 / 100], (g5 + 1.0) / (T + 1), v6[T / 2], v6[T * 95 / 100], (g6 + 1.0) / (T + 1), (g56 + 1.0) / (T + 1)); };
    std::printf("same runes, breaks re-placed (%d each):\n", T); rep("word lengths shuffled", a5, a6); rep("breaks thrown at random", b5, b6);
}
