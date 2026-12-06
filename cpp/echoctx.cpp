// Two open items from the community record (cicada-ioc §81), key-blind (attempts ECX1):
//  (1) the contexts of the S..S lag-5 pairs inside words: which words, where, and which runes carry the lag-5 excess;
//  (2) is the lag-6 relation c[i+6] = 24 - 2c[i] (mod 29) one law or two: hits by the value of c[i], chi-square vs
//      expected from the pairs available, and by parity / halves of the alphabet.
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR);
    std::vector<std::pair<int, int>> words; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { words.push_back({st, i}); st = i; } }
    auto wstr = [&](int a, int b) { std::string t; for (int i = a; i < b; i++) { t += LAT[C.runes[i]]; t += i + 1 < b ? "-" : ""; } return t; };
    std::vector<long> eq5(29, 0), n5(29, 0); long E = 0, N = 0;
    std::printf("(1) lag-5 equal pairs inside words, by rune (observed vs expected = pairs whose first rune is r / 29)\n");
    std::vector<std::string> sctx;
    for (auto [a, b] : words) for (int i = a; i + 5 < b; i++) { int r = C.runes[i]; n5[r]++; N++; if (C.runes[i + 5] == r) { eq5[r]++; E++; if (LAT[r] == std::string("s")) { char buf[200]; std::snprintf(buf, sizeof buf, "    seg %2d page %2d  pos %d  %s", C.seg[i], C.page[i], i - a, wstr(a, b).c_str()); sctx.push_back(buf); } } }
    std::printf("  total %ld vs %.1f\n", E, N / 29.0); std::vector<std::pair<double, int>> z; for (int r = 0; r < 29; r++) { double e = n5[r] / 29.0; z.push_back({(eq5[r] - e) / std::sqrt(e), r}); } std::sort(z.rbegin(), z.rend());
    for (int k = 0; k < 6; k++) { int r = z[k].second; std::printf("  %-3s %3ld vs %5.1f  (z %+.1f)\n", LAT[r], eq5[r], n5[r] / 29.0, z[k].first); }
    std::printf("  the S..S words (%zu):\n", sctx.size()); for (auto& s : sctx) std::printf("%s\n", s.c_str());
    // which runes sit between the two S's? and is S at a fixed word position?
    std::printf("\n(2) lag-6 hits c[i+6] = 24 - 2c[i] mod 29, by c[i]\n");
    std::vector<long> h6(29, 0), n6(29, 0); long H = 0, M = 0; for (auto [a, b] : words) for (int i = a; i + 6 < b; i++) { int r = C.runes[i]; n6[r]++; M++; if (C.runes[i + 6] == ((24 - 2 * r) % 29 + 29) % 29) { h6[r]++; H++; } }
    double chi = 0; for (int r = 0; r < 29; r++) { double e = n6[r] * (double)H / M; chi += (h6[r] - e) * (h6[r] - e) / e; }
    std::printf("  total %ld vs %.1f; spread of hits over c[i]: chi2 %.1f (28 df; 41.3 = p 0.05)\n", H, M / 29.0, chi);
    for (int r = 0; r < 29; r++) std::printf("  %-3s->%-3s %2ld/%4ld%s", LAT[r], LAT[((24 - 2 * r) % 29 + 29) % 29], h6[r], n6[r], r % 4 == 3 ? "\n" : ""); std::printf("\n");
    auto split = [&](const char* nm, auto pred) { long ha = 0, na = 0, hb = 0, nb = 0; for (int r = 0; r < 29; r++) (pred(r) ? (ha += h6[r], na += n6[r]) : (hb += h6[r], nb += n6[r]));
        std::printf("  %-34s hit rate x chance: %.2f (%ld) vs %.2f (%ld)\n", nm, ha / (na / 29.0), ha, hb / (nb / 29.0), hb); };
    split("c[i] even / odd index", [](int r) { return r % 2 == 0; });
    split("c[i] in 0-14 / 15-28", [](int r) { return r < 15; });
    split("no wrap (2c<=24) / wrap", [](int r) { return 2 * r <= 24; });
    split("fixed point c=8 (24-16=8) / rest", [](int r) { return r == 8; });
}
