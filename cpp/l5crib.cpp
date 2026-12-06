// Cribs for words with lag-5 runs under "the key repeats at lag 5 across the word" (attempts L5C1). Required for every i:
// c[i+5] - c[i] = s * (p[i+5] - p[i]) mod 29, s = +1 (c = p +- k) or -1 (Beaufort, or Atbash before the key).
// Candidates: English single words and sequences of up to 4 words (breaks hidden) from Walden + Meditations, every
// running-text start. Expected survivors by chance = candidates x 29^-(lag-5 pairs). Also all unsolved words of 6-12
// runes with no lag-5 run as a control (survivor rate should be at chance there too if the hypothesis is special).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main() { Corpus C(TR); auto EW = english_words(EN); std::vector<int> txt; std::vector<size_t> ws; for (auto& w : EW) { ws.push_back(txt.size()); txt.insert(txt.end(), w.begin(), w.end()); }
    // index of sequences: for each start word k, lengths reachable with 1-4 words
    auto cands = [&](size_t L, std::map<std::string, int>& out, const std::vector<int>& c, int s) { std::vector<int> d(L - 5); for (size_t i = 0; i + 5 < L; i++) d[i] = ((c[i + 5] - c[i]) % 29 + 29) % 29;
        for (size_t k = 0; k < EW.size(); k++) { size_t len = 0; for (size_t j = k; j < EW.size() && j < k + 4; j++) { len += EW[j].size(); if (len > L) break; if (len == L) { const int* p = &txt[ws[k]]; bool ok = true; for (size_t i = 0; i + 5 < L && ok; i++) ok = ((s * (p[i + 5] - p[i])) % 29 + 29) % 29 == d[i];
                    if (ok) { std::string t; for (size_t q = k; q <= j; q++) { for (int r : EW[q]) t += LAT[r]; if (q < j) t += "_"; } out[t]++; } break; } } } };
    long nseq[13] = {0}; for (size_t L = 6; L <= 12; L++) for (size_t k = 0; k < EW.size(); k++) { size_t len = 0; for (size_t j = k; j < EW.size() && j < k + 4; j++) { len += EW[j].size(); if (len == L) { nseq[L]++; break; } if (len > L) break; } }
    std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } }
    auto run = [](const std::vector<int>& w) { int r = 0, b = 0; for (size_t i = 0; i + 5 < w.size(); i++) { r = w[i] == w[i + 5] ? r + 1 : 0; b = std::max(b, r); } return b; };
    double expT = 0, obsT = 0, expC = 0, obsC = 0; int nctrl = 0;
    for (auto& w : W) { if (w.size() < 7 || w.size() > 12) continue; bool lead = run(w) >= 2; if (!lead && nctrl >= 300) continue; if (!lead) nctrl++;
        for (int s : {1, -1}) { std::map<std::string, int> m; cands(w.size(), m, w, s); long tot = 0; for (auto& [t, c] : m) tot += c; double e = nseq[w.size()] * std::pow(29.0, -(double)(w.size() - 5));
            if (lead) { expT += e; obsT += tot; std::printf("cipher "); for (size_t k = 0; k < w.size(); k++) std::printf("%s%s", LAT[w[k]], k + 1 < w.size() ? "-" : ""); std::printf(" sign %+d: %ld survivors (chance %.2f)", s, tot, e);
                std::vector<std::pair<int, std::string>> v; for (auto& [t, c] : m) v.push_back({c, t}); std::sort(v.rbegin(), v.rend()); for (size_t k = 0; k < v.size() && k < 10; k++) std::printf(" %s(%d)", v[k].second.c_str(), v[k].first); std::printf("\n"); }
            else { expC += e; obsC += tot; } } }
    std::printf("\nlag-5-run words: survivors %.0f vs chance %.1f | control (%d other 7-12-rune words): survivors %.0f vs chance %.1f\n", obsT, expT, nctrl, obsC, expC);
}
