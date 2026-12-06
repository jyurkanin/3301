// Derive candidate keys from the page-30 spiral grid and
//  (1) print them as rep: stream names for search/nullsearch,
//  (2) decrypt the 9 runes of segment 10 with each (all conventions), scoring with the 4-gram model.
#include <cstdio>
#include <cstdint>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

int main(int argc, char** argv) {
    bool names_only = argc > 1 && std::string(argv[1]) == "names";
    int g[4][4] = {{3258, 3222, 3152, 3038}, {3278, 3299, 3298, 2838}, {3288, 3294, 3296, 2472}, {4516, 1206, 708, 1820}};
    int path[16][2] = {{1,1},{1,2},{2,2},{2,1},{2,0},{1,0},{0,0},{0,1},{0,2},{0,3},{1,3},{2,3},{3,3},{3,2},{3,1},{3,0}};
    int K[16] = {1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988};
    auto P = primes(1000);
    std::vector<std::pair<std::string, std::vector<int64_t>>> keys;
    std::vector<int64_t> spiral, rowmaj, pk, pk1, kk, signed_, dk;
    for (int i = 0; i < 16; i++) { spiral.push_back(g[path[i][0]][path[i][1]]); pk.push_back(P[K[i] - 1]); pk1.push_back(P[K[i] - 1] - 1); kk.push_back(K[i]); signed_.push_back(3301 - P[K[i] - 1]); }
    for (auto& r : g) for (int x : r) rowmaj.push_back(x);
    int fib[16] = {1,1,1,1,2,3,5,8,13,21,34,55,89,144,233,377}; for (int x : fib) dk.push_back(x);
    // rune index of a prime that is a Gematria Primus value (else -1 -> skip key)
    keys = {{"cells_spiral", spiral}, {"cells_rowmajor", rowmaj}, {"p_k", pk}, {"p_k_minus1", pk1}, {"k", kk}, {"3301_minus_p_signed", signed_}, {"dk_fib", dk}};
    // also reversed (outside-in spiral)
    size_t base = keys.size();
    for (size_t i = 0; i < base; i++) { auto v = keys[i].second; std::reverse(v.begin(), v.end()); keys.push_back({keys[i].first + "_rev", v}); }
    if (names_only) {
        for (size_t i = 0; i < keys.size(); i++) { std::string s = "rep"; for (auto x : keys[i].second) s += ":" + std::to_string(x); std::printf("%s%s", i ? "," : "", s.c_str()); }
        std::printf("\n"); return 0;
    }
    Corpus C(TR); auto eng = english(EN, 800000); NGram lm(eng);
    auto [a, b] = C.seg_range(10);
    std::vector<int> ct(C.runes.begin() + a, C.runes.begin() + b);
    std::printf("segment 10 ciphertext: %s (%zu runes)\n", to_lat(ct).c_str(), ct.size());
    struct R { double s; std::string desc, txt; }; std::vector<R> res;
    for (auto& [nm, kv] : keys) {
        auto k = mod29(kv);
        for (int mode = 0; mode < 3; mode++) for (bool atb : {false, true}) for (int off = 0; off < 16; off++) {
            std::vector<int> pt; double s = 0; int m = 0, x1 = 0, x2 = 0, x3 = 0;
            for (size_t i = 0; i < ct.size(); i++) {
                int kk2 = k[(i + off) % 16]; int c = ct[i];
                int p = mode == 0 ? c - kk2 : mode == 1 ? c + kk2 : kk2 - c; p = ((p % N) + N) % N; if (atb) p = 28 - p;
                s += lm.lp(m, x1, x2, x3, p); x1 = x2; x2 = x3; x3 = p; if (m < 3) m++; pt.push_back(p);
            }
            char d[128]; std::snprintf(d, 128, "%s %s%s off%d", nm.c_str(), mode == 0 ? "sub-key" : mode == 1 ? "add-key" : "beau", atb ? "+atb" : "", off);
            res.push_back({s / ct.size(), d, to_lat(pt)});
        }
    }
    std::sort(res.begin(), res.end(), [](auto& x, auto& y) { return x.s > y.s; });
    std::printf("top 25 of %zu decryptions of segment 10 (English ~ -2.0, random ~ -3.4; 9 runes is very short):\n", res.size());
    for (int i = 0; i < 25; i++) std::printf("  %.2f  %-40s %s\n", res[i].s, res[i].desc.c_str(), res[i].txt.c_str());
}
