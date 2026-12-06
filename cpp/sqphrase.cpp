// Are the 3301 square's cells the GP sums of phrases from the solved text? (attempts SQP1). Every run of 1-8 consecutive
// solved plaintext words; matches per cell, by segment; segment 6 ("An Instruction", the square's own page) and
// segment 5 counted; null: 13 random values with the same size spread (each cell +-15%), 2,000x, matches in seg 5/6.
#include <algorithm>
#include <cstdio>
#include <map>
#include <random>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); auto PL = stream("lp_plain", 3000);
    struct W { std::string t; long g; int seg; }; std::vector<W> ws; { size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) ws.push_back({"", 0, s}); ws.back().t += LAT[PL[k]]; ws.back().g += GP[PL[k]]; k++; } } }
    std::vector<long> cells = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
    std::map<long, std::vector<std::string>> hit; std::map<long, int> nseg6;
    std::vector<std::pair<long, int>> phr; // (sum, segment) for all phrases within a segment
    for (size_t i = 0; i < ws.size(); i++) { long g = 0; std::string t; for (size_t L = 0; L < 8 && i + L < ws.size() && ws[i + L].seg == ws[i].seg; L++) { g += ws[i + L].g; t += (L ? " " : "") + ws[i + L].t; phr.push_back({g, ws[i].seg});
            for (long c : cells) if (g == c) { char b[300]; std::snprintf(b, sizeof b, "[seg %d] %s", ws[i].seg, t.c_str()); hit[c].push_back(b); if (ws[i].seg == 6 || ws[i].seg == 5) nseg6[c]++; } } }
    std::printf("solved words %zu, phrases (1-8 words) %zu\n", ws.size(), phr.size()); int tot = 0, tot6 = 0, cov6 = 0;
    for (long c : cells) { std::printf("%5ld: %2zu phrases, %d in segs 5-6", c, hit[c].size(), nseg6[c]); tot += hit[c].size(); tot6 += nseg6[c]; cov6 += nseg6[c] > 0; int k = 0; for (auto& s : hit[c]) if (k++ < 4) std::printf("  | %s", s.c_str()); std::printf("\n"); }
    std::mt19937 rng(13); std::uniform_real_distribution<double> U(0.85, 1.15); int ge = 0, geC = 0; double mt = 0;
    std::multiset<long> s56, sall; for (auto& [g, s] : phr) { sall.insert(g); if (s == 5 || s == 6) s56.insert(g); }
    for (int t = 0; t < 2000; t++) { int a = 0, cov = 0; for (long c : cells) { long v = std::lround(c * U(rng)); int n = s56.count(v); a += n; cov += n > 0; } ge += a >= tot6; geC += cov >= cov6; mt += a; }
    std::printf("matches in segs 5-6 (An Instruction pages): %d, cells covered %d of 13 | random values: mean %.1f, p(matches) %.3f, p(cover) %.3f\n", tot6, cov6, mt / 2000, (ge + 1.0) / 2001, (geC + 1.0) / 2001);
}
