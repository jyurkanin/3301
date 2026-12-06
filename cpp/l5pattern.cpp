// Pattern words for the lag-5 runs (attempts L5P1). Under a key with period 5 inside the word, c[i]=c[i+5] iff
// p[i]=p[i+5]. For each cipher word with a lag-5 run >= 2, list English words (runes) of the same length with exactly the
// same lag-5 equality pattern, and two-word sequences from running English with the same pattern (breaks hidden).
// Baseline: share of English word tokens / running-text windows of each length with a lag-5 run >= 2.
#include <algorithm>
#include <cstdio>
#include <map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static std::string pat(const std::vector<int>& w) { std::string s; for (size_t i = 0; i + 5 < w.size(); i++) s += w[i] == w[i + 5] ? '=' : '.'; return s; }
static int run(const std::vector<int>& w) { int r = 0, b = 0; for (size_t i = 0; i + 5 < w.size(); i++) { r = w[i] == w[i + 5] ? r + 1 : 0; b = std::max(b, r); } return b; }
int main() { Corpus C(TR); auto EW = english_words(EN); std::map<std::vector<int>, int> f; for (auto& w : EW) f[w]++;
    std::vector<int> txt; std::vector<int> wstart; for (auto& w : EW) { wstart.push_back(txt.size()); txt.insert(txt.end(), w.begin(), w.end()); }
    std::printf("baseline: English word tokens with a lag-5 run >= 2, by length:"); for (int L = 7; L <= 10; L++) { long n = 0, h = 0; for (auto& w : EW) if ((int)w.size() == L) { n++; h += run(w) >= 2; } std::printf("  L%d %.4f (%ld/%ld)", L, n ? (double)h / n : 0, h, n); }
    std::printf("\n          unsolved cipher words:"); { std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } }
        for (int L = 7; L <= 10; L++) { long n = 0, h = 0; for (auto& w : W) if ((int)w.size() == L) { n++; h += run(w) >= 2; } std::printf("  L%d %.4f (%ld/%ld)", L, n ? (double)h / n : 0, h, n); } }
    std::printf("\n          running English windows starting at a word start:"); for (int L = 7; L <= 10; L++) { long n = 0, h = 0; for (size_t s : wstart) { if (s + L > txt.size()) break; std::vector<int> w(txt.begin() + s, txt.begin() + s + L); n++; h += run(w) >= 2; } std::printf("  L%d %.4f", L, (double)h / n); }
    std::printf("\n\n");
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { std::vector<int> w(C.runes.begin() + st, C.runes.begin() + i); st = i; if (run(w) < 2) continue;
            std::string p = pat(w); std::printf("cipher "); for (size_t k = 0; k < w.size(); k++) std::printf("%s%s", LAT[w[k]], k + 1 < w.size() ? "-" : ""); std::printf("  pattern %s\n", p.c_str());
            std::vector<std::pair<int, std::string>> m; for (auto& [x, c] : f) if (x.size() == w.size() && pat(x) == p) { std::string t; for (int r : x) t += LAT[r]; m.push_back({c, t}); } std::sort(m.rbegin(), m.rend());
            std::printf("   single words (%zu):", m.size()); for (size_t k = 0; k < m.size() && k < 8; k++) std::printf(" %s(%d)", m[k].second.c_str(), m[k].first);
            std::map<std::string, int> two; for (size_t k = 0; k + 1 < EW.size(); k++) { if (EW[k].size() >= w.size()) continue; std::vector<int> x = EW[k]; for (size_t j = k + 1; j < EW.size() && x.size() < w.size(); j++) { size_t need = w.size() - x.size(); if (EW[j].size() > need) { x.clear(); break; } x.insert(x.end(), EW[j].begin(), EW[j].end()); if (x.size() == w.size()) { if (pat(x) == p) { std::string t; for (size_t q = k; q <= j; q++) { for (int r : EW[q]) t += LAT[r]; t += q < j ? "_" : ""; } two[t]++; } break; } } }
            std::vector<std::pair<int, std::string>> m2; for (auto& [t, c] : two) m2.push_back({c, t}); std::sort(m2.rbegin(), m2.rend()); std::printf("\n   word sequences (%zu):", m2.size()); for (size_t k = 0; k < m2.size() && k < 8; k++) std::printf(" %s(%d)", m2[k].second.c_str(), m2[k].first); std::printf("\n"); } }
}
