// Key-blind test: one shift per word (c = sigma(p) + k_w, any sigma, any k_w sequence, also Beaufort).
// Within a word the neighbour differences c[i+1]-c[i] = sigma(p[i+1]) - sigma(p[i]) do not depend on the key,
// so repeated plaintext words give identical difference patterns (up to sign for Beaufort).
// Statistic: number of pairs of words (length >= Lmin) with identical within-word difference pattern.
// Compared with: (a) the same count after shuffling runes (random level), (b) English encrypted this way.
#include <algorithm>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

static long pairs(const std::vector<std::vector<int>>& words, int Lmin) {
    std::map<std::vector<int>, long> cnt;
    for (auto& w : words) { if ((int)w.size() < Lmin) continue; std::vector<int> d; for (size_t i = 1; i < w.size(); i++) d.push_back(((w[i] - w[i - 1]) % N + N) % N); cnt[d]++; }
    long p = 0; for (auto& [k, v] : cnt) p += v * (v - 1) / 2; return p;
}
int main() {
    Corpus C(TR); std::mt19937 rng(3);
    std::vector<std::vector<int>> W; std::vector<int> all;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); all.push_back(C.runes[i]); } }
    // English with the same word-length profile: take English words in order, encrypt each with sigma + random shift
    for (int Lmin : {3, 4, 5}) {
        long obs = pairs(W, Lmin);
        double rs = 0, rs2 = 0; int T = 200;
        for (int t = 0; t < T; t++) { auto sh = all; std::shuffle(sh.begin(), sh.end(), rng); std::vector<std::vector<int>> R; size_t k = 0; for (auto& w : W) { R.push_back(std::vector<int>(sh.begin() + k, sh.begin() + k + w.size())); k += w.size(); } double v = pairs(R, Lmin); rs += v; rs2 += v * v; }
        double m = rs / T, sd = std::sqrt(rs2 / T - m * m);
        std::printf("Lmin %d: identical within-word difference patterns, pairs observed %ld; shuffled runes %.1f +- %.1f (z %.2f)\n", Lmin, obs, m, sd, (obs - m) / sd);
    }
    // English expectation: real English words (from a word list built from the corpus text files)
    auto EW = english_words(EN, W.size());
    for (int Lmin : {3, 4, 5}) std::printf("Lmin %d: English, %zu words in order, any sigma + per-word shift: pairs %ld\n", Lmin, EW.size(), pairs(EW, Lmin));
}
