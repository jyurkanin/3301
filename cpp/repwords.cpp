// Repeated cipher words: count words (by rune string) that occur more than once, by length, in the unsolved text,
// vs a null of uniformly random runes with the identical word-length layout (500 shuffles). Also solved-polyalphabetic control.
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::vector<std::vector<int>> words(const Corpus& C, const std::vector<int>& segs) {
    std::vector<std::vector<int>> W; int cur = -1;
    for (size_t i = 0; i < C.runes.size(); i++) { if (std::find(segs.begin(), segs.end(), C.seg[i]) == segs.end()) continue;
        if (C.word[i] != cur) { W.push_back({}); cur = C.word[i]; } W.back().push_back(C.runes[i]); }
    return W;
}
static std::map<int, int> repeats(const std::vector<std::vector<int>>& W) {  // length -> number of extra occurrences
    std::map<std::vector<int>, int> c; for (auto& w : W) c[w]++;
    std::map<int, int> r; for (auto& [w, n] : c) if (n > 1) r[w.size()] += n - 1; return r;
}
int main() {
    Corpus C(TR);
    for (auto& [name, segs] : std::vector<std::pair<std::string, std::vector<int>>>{{"unsolved 7-15", {7, 8, 9, 11, 12, 13, 14, 15}}, {"solved poly 1,5,16", {1, 5, 16}}}) {
        auto W = words(C, segs); auto obs = repeats(W);
        std::mt19937 rng(1); std::map<int, double> mean, sd2; std::map<int, int> ge; const int T = 500;
        std::vector<std::map<int, int>> sims;
        for (int t = 0; t < T; t++) { auto R = W; for (auto& w : R) for (auto& x : w) x = rng() % N; sims.push_back(repeats(R)); }
        std::printf("%s (%zu words): length: observed extra repeats | random mean | P(random >= obs)\n", name.c_str(), W.size());
        for (int L = 1; L <= 6; L++) {
            double m = 0; int g = 0; for (auto& s : sims) { m += s[L]; g += s[L] >= obs[L]; }
            std::printf("  L=%d: %4d | %7.1f | %.3f\n", L, obs[L], m / T, (double)g / T);
        }
        // list repeated words of length >= 3
        std::map<std::vector<int>, int> c; for (auto& w : W) c[w]++;
        std::printf("  repeated words len>=3:"); for (auto& [w, n] : c) if (n > 1 && w.size() >= 3) std::printf(" %s(x%d)", to_lat(w).c_str(), n); std::printf("\n");
    }
}
