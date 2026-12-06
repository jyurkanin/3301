// The "Some Wisdom" square (segment 2, transcription page 3): words written in runes, numbers in digits.
// Replace each word by its Gematria Primus sum and look at the square: row/column/diagonal sums, symmetry,
// and where the words sit relative to the numbers (attempts SQ1).
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() {
    std::string t = read_file(TR); size_t a = t.find("272-138-"); size_t b = t.find("138-272", a) + 7; std::string sq = t.substr(a, b - a);
    std::vector<std::vector<std::string>> rows(1); std::string cur;
    for (size_t i = 0; i <= sq.size(); i++) { char c = i < sq.size() ? sq[i] : '/'; if (c == '-' || c == '/' || c == '\n') { if (!cur.empty()) rows.back().push_back(cur); cur.clear(); if (c == '/' && i < sq.size()) rows.push_back({}); } else cur += c; }
    while (!rows.empty() && rows.back().empty()) rows.pop_back();
    std::vector<std::vector<long>> V; std::vector<std::vector<bool>> isw;
    std::printf("cell contents (word: transliteration = GP sum):\n");
    for (auto& r : rows) { V.push_back({}); isw.push_back({}); for (auto& c : r) { if (std::isdigit((unsigned char)c[0])) { V.back().push_back(std::stol(c)); isw.back().push_back(false); std::printf("  %-26s", c.c_str()); }
            else { auto cps = utf8_decode(c); long s = 0; std::string lat, idx; for (auto cp : cps) { int ri = rune_index(cp); if (ri < 0) continue; s += GP[ri]; lat += LAT[ri]; idx += std::to_string(GP[ri]) + "+"; } V.back().push_back(s); isw.back().push_back(true); char buf[64]; std::snprintf(buf, sizeof buf, "%s=%ld", lat.c_str(), s); std::printf("  %-26s", buf); } }
        std::printf("\n"); }
    int n = V.size(); std::printf("\nas numbers (* = word):\n"); for (int i = 0; i < n; i++) { for (int j = 0; j < (int)V[i].size(); j++) std::printf(" %5ld%s", V[i][j], isw[i][j] ? "*" : " "); long s = 0; for (long x : V[i]) s += x; std::printf("   row sum %ld\n", s); }
    std::printf("col sums:"); for (int j = 0; j < n; j++) { long s = 0; for (int i = 0; i < n; i++) s += V[i][j]; std::printf(" %ld", s); } long d1 = 0, d2 = 0; for (int i = 0; i < n; i++) { d1 += V[i][i]; d2 += V[i][n - 1 - i]; } std::printf("\ndiagonals: %ld %ld\n", d1, d2);
    std::printf("\nsymmetry: cell (i,j) vs (n-1-i, n-1-j) [180-degree]:\n"); for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) std::printf(" %s", V[i][j] == V[n - 1 - i][n - 1 - j] ? "=" : "x"); std::printf("\n"); }
    std::printf("transpose symmetry (i,j)==(j,i):\n"); for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) std::printf(" %s", V[i][j] == V[j][i] ? "=" : "x"); std::printf("\n"); }
    std::printf("anti-transpose (i,j)==(n-1-j,n-1-i):\n"); for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) std::printf(" %s", V[i][j] == V[n - 1 - j][n - 1 - i] ? "=" : "x"); std::printf("\n"); }
    std::printf("\nlayout (W = word, N = number):\n"); for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) std::printf(" %c", isw[i][j] ? 'W' : 'N'); std::printf("\n"); }
}
