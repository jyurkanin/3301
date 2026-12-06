// Which words have the Gematria Primus sums of the numeric cells of the 1033 and 3301 squares? (attempts SQ1)
// Vocabulary: the solved Liber Primus plaintext (word breaks of the solved section), and Walden + Meditations.
#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main() {
    Corpus C(TR); auto P = stream("lp_plain", 2977); std::map<long, std::set<std::string>> lpw, enw; std::map<std::string, int> enf;
    { size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string w; long sum = 0; for (int i = a; i < b; i++, k++) { if (i > a && C.word[i] != C.word[i - 1]) { lpw[sum].insert(w); w.clear(); sum = 0; } w += LAT[P[k]]; sum += GP[P[k]]; } lpw[sum].insert(w); } }
    auto EW = english_words(EN); for (auto& w : EW) { std::string s; long sum = 0; for (int r : w) { s += LAT[r]; sum += GP[r]; } enw[sum].insert(s); enf[s]++; }
    for (auto [name, vals] : {std::make_pair("1033 square numeric cells", std::vector<long>{272, 138, 131, 151, 18, 226, 245}), std::make_pair("1033 square word cells (check)", std::vector<long>{341, 366, 199, 130, 320, 91}), std::make_pair("3301 square cells", std::vector<long>{434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809})}) {
        std::printf("\n%s:\n", name);
        for (long v : vals) { std::printf("  %5ld  LP words: ", v); int c = 0; for (auto& w : lpw[v]) { if (c++ < 12) std::printf("%s ", w.c_str()); } if (c > 12) std::printf("(+%d)", c - 12);
            std::vector<std::pair<int, std::string>> e; for (auto& w : enw[v]) e.push_back({enf[w], w}); std::sort(e.rbegin(), e.rend()); std::printf("\n         English (most frequent of %zu): ", e.size()); for (size_t i = 0; i < e.size() && i < 10; i++) std::printf("%s ", e[i].second.c_str()); std::printf("\n"); } }
}
