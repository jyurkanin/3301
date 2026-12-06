// Side-by-side: unsolved cipher | solved cipher | solved plaintext | English (block the size of the unsolved text).
// Per text: word-length profile; consecutive word-length correlation with a word-order-shuffle null (1000) and an
// English-block reference of the same size; within- vs across-word equality at lags 1-6; lag-5 equality and lag-6 map
// (c' = 24 - 2c) inside words with true breaks vs (a) word lengths shuffled (b) breaks thrown at random (1000 each).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
struct Text { std::string name; std::vector<int> R, L; };
static double corr(const std::vector<int>& L) { double mx = 0, sxx = 0, sxy = 0; for (int x : L) mx += x; mx /= L.size(); for (size_t i = 0; i + 1 < L.size(); i++) sxy += (L[i] - mx) * (L[i + 1] - mx); for (int x : L) sxx += (x - mx) * (x - mx); return (sxy / (L.size() - 1)) / (sxx / L.size()); }
static std::pair<double, double> echo(const std::vector<int>& R, const std::vector<int>& L) {
    long e5 = 0, n5 = 0, e6 = 0, n6 = 0; size_t k = 0; for (int len : L) { for (int j = 0; j + 5 < len; j++) { n5++; e5 += R[k + j] == R[k + j + 5]; } for (int j = 0; j + 6 < len; j++) { n6++; e6 += R[k + j + 6] == ((24 - 2 * R[k + j]) % 29 + 29) % 29; } k += len; }
    double x5 = n5 / 29.0, x6 = n6 / 29.0; return {(e5 - x5) / std::sqrt(x5), (e6 - x6) / std::sqrt(x6)}; }
static std::vector<int> randbreaks(size_t n, size_t words, std::mt19937& rng) { std::vector<int> cut(n - 1); for (size_t i = 0; i < cut.size(); i++) cut[i] = i + 1; std::shuffle(cut.begin(), cut.end(), rng); cut.resize(words - 1); std::sort(cut.begin(), cut.end()); std::vector<int> L; int p = 0; for (int c : cut) { L.push_back(c - p); p = c; } L.push_back(n - p); return L; }
int main() {
    Corpus C(TR); std::vector<Text> T(4); T[0].name = "unsolved cipher"; T[1].name = "solved cipher"; T[2].name = "solved plaintext"; T[3].name = "English";
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) T[0].L.push_back(0); T[0].L.back()++; T[0].R.push_back(C.runes[i]); } }
    for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) T[1].L.push_back(0); T[1].L.back()++; T[1].R.push_back(C.runes[i]); } }
    T[2].L = T[1].L; T[2].R = stream("lp_plain", T[1].R.size());
    auto EW = english_words(EN, 300000); { size_t st = 5000; while (T[3].R.size() < T[0].R.size()) { auto& w = EW[st++]; T[3].L.push_back(w.size()); T[3].R.insert(T[3].R.end(), w.begin(), w.end()); } }
    std::vector<int> LE; for (auto& w : EW) LE.push_back(w.size());
    std::mt19937 rng(12); const int NS = 1000;
    std::printf("%-18s %6s %6s %5s | %% words of 1/2/3/4/5/6/7/8+ runes\n", "", "runes", "words", "mean");
    for (auto& t : T) { std::map<int, int> h; long n = 0; for (int x : t.L) { h[std::min(x, 8)]++; n += x; } std::printf("%-18s %6ld %6zu %5.2f |", t.name.c_str(), n, t.L.size(), (double)n / t.L.size()); for (int k = 1; k <= 8; k++) std::printf(" %4.1f", 100.0 * h[k] / t.L.size()); std::printf("\n"); }
    std::printf("\nconsecutive word-length correlation (word-order shuffle null; English blocks of the same word count):\n");
    for (auto& t : T) { double r = corr(t.L); std::vector<double> v; for (int i = 0; i < NS; i++) { auto L = t.L; std::shuffle(L.begin(), L.end(), rng); v.push_back(corr(L)); } std::sort(v.begin(), v.end());
        int le = 0; for (double x : v) le += x <= r; std::vector<double> e; for (size_t s = 0; s + t.L.size() <= LE.size() && e.size() < 200; s += t.L.size()) e.push_back(corr(std::vector<int>(LE.begin() + s, LE.begin() + s + t.L.size()))); std::sort(e.begin(), e.end());
        std::printf("  %-18s r %+.3f | shuffled: 2.5%% %+.3f median %+.3f 97.5%% %+.3f, p(as negative) %.3f | English same size: %+.3f .. %+.3f (median %+.3f)\n", t.name.c_str(), r, v[NS / 40], v[NS / 2], v[NS - NS / 40], (le + 1.0) / (NS + 1), e.front(), e.back(), e[e.size() / 2]); }
    std::printf("\nequal runes at lag d, inside one word vs across a word break (x 29, so 1.00 = chance):\n");
    for (auto& t : T) { std::printf("  %-18s", t.name.c_str()); std::vector<int> wid; for (size_t w = 0; w < t.L.size(); w++) for (int j = 0; j < t.L[w]; j++) wid.push_back(w);
        for (int d = 1; d <= 6; d++) { long ei = 0, ni = 0, ex = 0, nx = 0; for (size_t i = 0; i + d < t.R.size(); i++) { bool eq = t.R[i] == t.R[i + d]; if (wid[i] == wid[i + d]) { ni++; ei += eq; } else { nx++; ex += eq; } } std::printf("  d%d %.2f/%.2f", d, ni ? 29.0 * ei / ni : 0, 29.0 * ex / nx); } std::printf("\n"); }
    std::printf("\nword-internal echoes, z (true breaks) and p vs re-placed breaks:\n");
    for (auto& t : T) { auto [z5, z6] = echo(t.R, t.L); int g5a = 0, g6a = 0, g5b = 0, g6b = 0; double m5a = 0, m6a = 0, m5b = 0, m6b = 0;
        for (int i = 0; i < NS; i++) { auto L = t.L; std::shuffle(L.begin(), L.end(), rng); auto [a5, a6] = echo(t.R, L); g5a += a5 >= z5; g6a += a6 >= z6; m5a += a5; m6a += a6; auto L3 = randbreaks(t.R.size(), t.L.size(), rng); auto [b5, b6] = echo(t.R, L3); g5b += b5 >= z5; g6b += b6 >= z6; m5b += b5; m6b += b6; }
        std::printf("  %-18s lag-5 equality z %5.2f (shuffled lengths mean %5.2f p %.3f; random breaks mean %5.2f p %.3f) | lag-6 map z %5.2f (%5.2f p %.3f; %5.2f p %.3f)\n", t.name.c_str(), z5, m5a / NS, (g5a + 1.0) / (NS + 1), m5b / NS, (g5b + 1.0) / (NS + 1), z6, m6a / NS, (g6a + 1.0) / (NS + 1), m6b / NS, (g6b + 1.0) / (NS + 1)); }
}
