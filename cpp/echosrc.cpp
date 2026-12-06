// Where do the word-internal echoes come from? Rates (hits / pairs) inside words for the lag-6 map c' = 24 - 2c and
// lag-5 equality, in unsolved cipher vs solved plaintext vs English; and which first-rune values contribute (top 6),
// with an expectation from each text's own rune frequencies (so uneven English letters are not counted as signal).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static void run(const char* name, const std::vector<std::vector<int>>& W) {
    for (int lag : {5, 6}) { auto f = [&](int x) { return lag == 5 ? x : ((24 - 2 * x) % 29 + 29) % 29; };
        std::vector<long> hx(29, 0), mx(29, 0), my(29, 0); long n = 0, h = 0;
        for (auto& w : W) for (size_t i = 0; i + lag < w.size(); i++) { n++; mx[w[i]]++; my[w[i + lag]]++; if (w[i + lag] == f(w[i])) { h++; hx[w[i]]++; } }
        double e = 0; std::vector<double> ex(29); for (int x = 0; x < 29; x++) { ex[x] = (double)mx[x] * my[f(x)] / n; e += ex[x]; }
        std::printf("%-17s lag-%d %s: %ld of %ld pairs = %.2f%%, expected from own rune frequencies %.1f (%.2f%%), excess %+.1f, z %.2f; top:", name, lag, lag == 5 ? "equality" : "map 24-2c", h, n, 100.0 * h / n, e, 100.0 * e / n, h - e, (h - e) / std::sqrt(e));
        std::vector<std::pair<double, int>> v; for (int x = 0; x < 29; x++) v.push_back({hx[x] - ex[x], x}); std::sort(v.rbegin(), v.rend());
        for (int k = 0; k < 6; k++) std::printf(" %s->%s %+.1f", LAT[v[k].second], LAT[f(v[k].second)], v[k].first); std::printf("\n"); }
}
int main() {
    Corpus C(TR); std::vector<std::vector<int>> U, S;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) U.push_back({}); U.back().push_back(C.runes[i]); } }
    auto P = stream("lp_plain", 2977); size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) S.push_back({}); S.back().push_back(P[k++]); } }
    auto EW = english_words(EN, 300000); std::vector<std::vector<int>> E(EW.begin(), EW.end());
    run("unsolved cipher", U); run("solved plaintext", S); run("English (all)", E);
}
