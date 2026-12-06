// Context for the lag-5 within-word excess: English plaintext rate, solved segments (ciphertext), and planted models.
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static void rate(const char* lab, const std::vector<std::vector<int>>& W) { for (int d : {2, 3, 4, 5, 6}) { long c = 0, n = 0; for (auto& w : W) for (size_t i = 0; i + d < w.size(); i++) { n++; c += w[i] == w[i + d]; } std::printf("%s lag %d: %.4f (%ld pairs)  ", lab, d, (double)c / n, n); } std::printf("\n"); }
int main() {
    auto EW = english_words(EN, 200000); rate("English plaintext", EW);
    Corpus C(TR);
    for (int s : {1, 3, 5, 16}) { std::vector<std::vector<int>> W; auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } char l[32]; std::snprintf(l, sizeof l, "solved seg %d cipher", s); rate(l, W); }
    // model: word-internal key with period 5 (k depends on position mod 5 in the word, random per word) -> plaintext rate at lag 5
    std::mt19937 rng(2); std::vector<std::vector<int>> M; for (size_t w = 0; w < 50000 && w < EW.size(); w++) { int K[5]; for (auto& k : K) k = rng() % 29; std::vector<int> c; for (size_t i = 0; i < EW[w].size(); i++) c.push_back((EW[w][i] + K[i % 5]) % 29); M.push_back(c); }
    rate("model per-word period-5 key", M);
}
