// Direct version of the consecutive word-length correlation (attempts SPACE1-2): after a long word (>= 6 runes),
// how often is the next word short (<= 2 runes)? And after a short word, how often is the next long?
// Compared with a word-order shuffle (2000) for unsolved, solved, and English blocks of the unsolved size.
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
struct R { double ls, sl, ss, ll; };
static R rates(const std::vector<int>& L) { long nl = 0, ls = 0, ns = 0, sl = 0, ss = 0, ll = 0;
    for (size_t i = 0; i + 1 < L.size(); i++) { if (L[i] >= 6) { nl++; ls += L[i + 1] <= 2; ll += L[i + 1] >= 6; } if (L[i] <= 2) { ns++; sl += L[i + 1] >= 6; ss += L[i + 1] <= 2; } }
    return {100.0 * ls / nl, 100.0 * sl / ns, 100.0 * ss / ns, 100.0 * ll / nl}; }
int main() {
    Corpus C(TR); std::vector<int> U, S;
    auto get = [&](std::vector<int> segs, std::vector<int>& L) { for (int s : segs) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) L.push_back(0); L.back()++; } } };
    get({7, 8, 9, 11, 12, 13, 14, 15}, U); get({0, 1, 2, 3, 4, 5, 6, 16, 17}, S);
    auto EW = english_words(EN, 400000); std::vector<int> E; for (size_t i = 5000; i < 5000 + U.size(); i++) E.push_back(EW[i].size());
    std::mt19937 rng(4); const int T = 2000;
    std::printf("%-9s %6s | %-34s | %-34s | %-30s | %-30s\n", "", "words", "short (<=2) right after long (>=6)", "long right after short", "short after short", "long after long");
    for (auto [name, L] : {std::make_pair("unsolved", U), std::make_pair("solved", S), std::make_pair("English", E)}) {
        R r = rates(L); std::vector<R> v; for (int t = 0; t < T; t++) { auto X = L; std::shuffle(X.begin(), X.end(), rng); v.push_back(rates(X)); }
        auto col = [&](double obs, double R::*f, bool low) { std::vector<double> x; for (auto& q : v) x.push_back(q.*f); std::sort(x.begin(), x.end()); int k = 0; for (double y : x) k += low ? y <= obs : y >= obs;
            char b[64]; std::snprintf(b, sizeof b, "%5.1f%% (shuffled %4.1f%%, p %.3f)", obs, x[T / 2], (k + 1.0) / (T + 1)); return std::string(b); };
        std::printf("%-9s %6zu | %-34s | %-34s | %-30s | %-30s\n", name, L.size(), col(r.ls, &R::ls, false).c_str(), col(r.sl, &R::sl, false).c_str(), col(r.ss, &R::ss, true).c_str(), col(r.ll, &R::ll, true).c_str());
    }
}
