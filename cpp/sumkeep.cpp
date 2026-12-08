// Sum-preservation test (attempts SUM3): if encryption kept each word's GP value (V(c_w) = V(p_w)), cipher word sums of each length would
// follow English word sums, not uniform-rune sums. Compares, per length 1..8, the mean and SD of GP sums: unsolved cipher vs English
// (solved LP plaintext + Gutenberg-free dictionary from the WOS model's training text: Cicada solved plaintext) vs uniform random runes.
#include <cstdio>
#include <cmath>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR);
    auto words = [&](std::vector<int> segs) { std::vector<std::vector<int>> W; for (int s : segs) { auto [a, b] = C.seg_range(s); std::vector<int> cur; for (int i = a; i < b; i++) { cur.push_back(C.runes[i]); if (i + 1 == b || C.word[i + 1] != C.word[i]) { W.push_back(cur); cur.clear(); } } } return W; };
    auto U = words({7, 8, 9, 11, 12, 13, 14, 15});
    // English: solved LP plaintext words (Cicada's own style), from the lp_plain corpus split on word ids is unavailable; use the WOS training text instead
    auto toks = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); std::vector<std::vector<int>> E; for (auto& t : toks) { auto p = translit(t, 0); if (!p.empty()) E.push_back(p); }
    double mu = 0, m2 = 0; for (int x = 0; x < 29; x++) { mu += GP[x]; m2 += GP[x] * GP[x]; } mu /= 29; m2 = m2 / 29 - mu * mu;
    std::printf("len |  cipher n  mean    sd  | English n   mean    sd  | uniform mean    sd | cipher-uniform z | English-uniform z\n");
    for (int L = 1; L <= 8; L++) { auto st = [&](const std::vector<std::vector<int>>& W, long& n, double& m, double& sd) { n = 0; double s = 0, q = 0; for (auto& w : W) if ((int)w.size() == L) { double v = 0; for (int x : w) v += GP[x]; s += v; q += v * v; n++; } m = s / n; sd = std::sqrt(q / n - m * m); };
        long nc, ne; double mc, sc, me, se; st(U, nc, mc, sc); st(E, ne, me, se); double mu_L = mu * L, sd_L = std::sqrt(m2 * L);
        std::printf("%3d | %6ld %7.1f %6.1f | %7ld %7.1f %6.1f | %7.1f %6.1f | %+8.2f | %+8.2f\n", L, nc, mc, sc, ne, me, se, mu_L, sd_L, (mc - mu_L) / (sd_L / std::sqrt(nc)), (me - mu_L) / (sd_L / std::sqrt(nc))); } }
