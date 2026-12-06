// Plaintext candidates for the eight lag-5 run words under E56w+n (attempts E56C1). Under that rule an echoed cipher pair at emitted lag 5
// means the two plaintext runes are equal, and a filler (one unkeyed rune, at most one per word) shifts plaintext positions. For each run
// word: every English word of length L or L-1 (filler at any slot) whose plaintext runes are equal at every pair in the run. Ranked by
// corpus frequency; also the share of English word tokens of that length that fit (how informative the crib is).
#include <algorithm>
#include <cstdio>
#include <map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
    for (auto p : {"pg10", "pg131", "pg1322", "pg26", "pg2383"}) EN.push_back(std::string("/home/justin/code/3301/data/ext/") + p + ".body");
    auto EW = english_words(EN); std::map<std::vector<int>, long> freq; for (auto& w : EW) freq[w]++;
    std::printf("English: %zu tokens, %zu types\n", EW.size(), freq.size());
    Corpus C(TR);
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a;
        for (int i = a + 1; i <= b; i++) { if (i != b && C.word[i] == C.word[i - 1]) continue; std::vector<int> w(C.runes.begin() + st, C.runes.begin() + i); st = i; int L = w.size();
            std::vector<int> pairs; for (int j = 5; j + 1 < L; j++) if (w[j] == w[j - 5] && w[j + 1] == w[j - 4]) { pairs.push_back(j); pairs.push_back(j + 1); }
            if (pairs.empty()) continue; std::sort(pairs.begin(), pairs.end()); pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
            std::printf("\n== page %d: ", C.page[a + (i - a) - 1]); for (int x : w) std::printf("%s-", LAT[x]); std::printf("  (echo at emitted positions"); for (int j : pairs) std::printf(" %d", j); std::printf(")\n");
            // candidates
            std::vector<std::pair<long, std::string>> cand; long tokL = 0, fitTok = 0;
            for (auto& [pw, n] : freq) { int pl = pw.size(); if (pl != L && pl != L - 1) continue; tokL += n; bool any = false; std::string how;
                for (int fs = (pl == L ? -1 : 0); fs < (pl == L ? 0 : L); fs++) { // fs = emitted slot of the filler
                    auto at = [&](int e) { return fs < 0 ? e : e < fs ? e : e == fs ? -1 : e - 1; };
                    bool ok = true; for (int j : pairs) { int x = at(j), y = at(j - 5); if (x < 0 || y < 0 || pw[x] != pw[y]) { ok = false; break; } }
                    if (ok) { any = true; how = fs < 0 ? "no filler" : "filler at " + std::to_string(fs); break; } }
                if (any) { fitTok += n; std::string t; for (int x : pw) t += LAT[x]; cand.push_back({n, t + " (" + how + ")"}); } }
            std::sort(cand.rbegin(), cand.rend());
            std::printf("  %zu word types fit, %.4f of English tokens of length %d-%d:", cand.size(), tokL ? (double)fitTok / tokL : 0, L - 1, L);
            for (size_t k = 0; k < cand.size() && k < 25; k++) std::printf(" %s x%ld;", cand[k].second.c_str(), cand[k].first); std::printf("\n"); } }
}
