// Is the lag-6 echo law simpler in another number system? (attempts ESP1). The index law c' = 24 - 2c is (c'-8) = -2(c-8) mod 29 (fixed
// point 8 = H). Within-word pairs (x, y) at lag d = 1..10; for each representation, the best law and its hit count:
//   IDX   y = a x + b mod 29 on indices (reference)
//   GPm   GP[y] = a GP[x] + b mod m, m in {29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 1033, 3301}
//   XORi  y xor x = K on 5-bit indices;  XORg  GP[y] xor GP[x] = K on GP values;  SUMg  GP[x] + GP[y] = K exactly (integers)
// z vs runes shuffled within words (300x), each space's best law; look-elsewhere p over lags (and a, b) in that space.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(5);
static const int MS[] = {29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 1033, 3301};
static const int NM = sizeof MS / sizeof MS[0];
// best hits per (space, lag); spaces: 0 IDX, 1..NM GPm, NM+1 XORi, NM+2 XORg, NM+3 SUMg
struct Best { int hits, d, a, b; };
static std::vector<Best> stat(const std::vector<std::vector<int>>& W, bool full) { int NS = NM + 4; std::vector<Best> o(NS * 10, {0, 0, 0, 0});
    for (int d = 1; d <= 10; d++) { std::vector<std::pair<int, int>> pr; for (auto& w : W) for (size_t i = 0; i + d < w.size(); i++) pr.push_back({w[i], w[i + d]});
        auto upd = [&](int s, int h, int a, int b) { Best& B = o[s * 10 + d - 1]; if (h > B.hits) B = {h, d, a, b}; };
        for (int a = 1; a < 29; a++) { int h[29] = {0}; for (auto [x, y] : pr) h[((y - a * x) % 29 + 29) % 29]++; for (int b = 0; b < 29; b++) upd(0, h[b], a, b); }
        for (int mi = 0; mi < NM; mi++) { int m = MS[mi]; if (!full && m > 200) { } std::vector<int> h(m); for (int a = 1; a < m; a++) { std::fill(h.begin(), h.end(), 0); for (auto [x, y] : pr) h[(((long)GP[y] - (long)a * GP[x]) % m + m) % m]++; int b = std::max_element(h.begin(), h.end()) - h.begin(); upd(1 + mi, h[b], a, b); } }
        { int h[32] = {0}; for (auto [x, y] : pr) h[x ^ y]++; for (int k = 0; k < 32; k++) upd(NM + 1, h[k], 0, k); }
        { std::map<int, int> h; for (auto [x, y] : pr) h[GP[x] ^ GP[y]]++; for (auto [k, v] : h) upd(NM + 2, v, 0, k); }
        { std::map<int, int> h; for (auto [x, y] : pr) h[GP[x] + GP[y]]++; for (auto [k, v] : h) upd(NM + 3, v, 0, k); } } return o; }
int main() { Corpus C(TR); std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { W.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    auto o = stat(W, true); const int NR = 300; int NS = NM + 4; std::vector<std::vector<Best>> nul(NR); for (int r = 0; r < NR; r++) { auto X = W; for (auto& w : X) std::shuffle(w.begin(), w.end(), rng); nul[r] = stat(X, true); }
    std::printf("space         best law (lag, a, b)        hits  null mean   z    | lag-6 best z | look-elsewhere p (max z over lags)\n");
    for (int s = 0; s < NS; s++) { std::vector<double> m(10, 0), sd(10, 0); for (auto& v : nul) for (int d = 0; d < 10; d++) m[d] += v[s * 10 + d].hits / (double)NR; for (auto& v : nul) for (int d = 0; d < 10; d++) sd[d] += std::pow(v[s * 10 + d].hits - m[d], 2) / NR; for (auto& x : sd) x = std::sqrt(std::max(x, 0.25));
        int bd = 0; double bz = -1e9; for (int d = 0; d < 10; d++) { double z = (o[s * 10 + d].hits - m[d]) / sd[d]; if (z > bz) { bz = z; bd = d; } } int ge = 0; for (auto& v : nul) { double b = -1e9; for (int d = 0; d < 10; d++) b = std::max(b, (v[s * 10 + d].hits - m[d]) / sd[d]); ge += b >= bz; }
        char nm[32]; if (s == 0) std::snprintf(nm, 32, "IDX mod 29"); else if (s <= NM) std::snprintf(nm, 32, "GP mod %d", MS[s - 1]); else std::snprintf(nm, 32, s == NM + 1 ? "XOR index" : s == NM + 2 ? "XOR GP" : "GP sum");
        auto& B = o[s * 10 + bd]; std::printf("%-12s  lag %2d a %4d b %4d           %4d  %7.1f  %+5.1f | %+5.1f | %.3f\n", nm, B.d, B.a, B.b, B.hits, m[bd], bz, (o[s * 10 + 5].hits - m[5]) / sd[5], (ge + 1.0) / (NR + 1)); std::fflush(stdout); } }
