// Are words handled in pairs? (attempts PAIR1). Follows MARK1b (marks after even-numbered words 99 vs 68). Word index from the segment
// start (1-based); a break after an odd word is "inside a pair" (1|2, 3|4 ...), after an even word "between pairs". Compare the two kinds
// of break: lag-5 equality and lag-6 law across the break (pairs spanning exactly that one break), doublets across it, length
// correlation of the two words, word-length means by parity, and the same split with the pairing offset by one (control).
#include <cmath>
#include <cstdio>
#include <vector>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); struct W { std::vector<int> r; int seg, idx; }; std::vector<W> ws;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a, k = 0; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { ws.push_back({std::vector<int>(C.runes.begin() + st, C.runes.begin() + i), s, ++k}); st = i; } }
    for (int offset = 0; offset < 2; offset++) { std::printf("\n%s\n", offset ? "CONTROL: pairing shifted by one (2|3, 4|5 ...)" : "pairing from the segment start (1|2, 3|4 ...)");
        double h5[2] = {0}, n5[2] = {0}, h6[2] = {0}, n6[2] = {0}, d[2] = {0}, nd[2] = {0}, sxy[2] = {0}, sx[2] = {0}, sy[2] = {0}, sxx[2] = {0}, syy[2] = {0}, np[2] = {0};
        for (size_t k = 0; k + 1 < ws.size(); k++) { if (ws[k].seg != ws[k + 1].seg) continue; int kind = ((ws[k].idx + offset) % 2 == 1) ? 0 : 1; // 0 inside pair, 1 between
            auto& A = ws[k].r; auto& B = ws[k + 1].r; std::vector<int> j(A); j.insert(j.end(), B.begin(), B.end()); int La = A.size();
            for (int lag : {5, 6}) for (int i = 0; i + lag < (int)j.size(); i++) { if (!(i < La && i + lag >= La)) continue; bool hh = lag == 5 ? j[i] == j[i + 5] : j[i + 6] == ((24 - 2 * j[i]) % 29 + 29) % 29; if (lag == 5) { h5[kind] += hh; n5[kind]++; } else { h6[kind] += hh; n6[kind]++; } }
            d[kind] += A.back() == B.front(); nd[kind]++; double x = A.size(), y = B.size(); sxy[kind] += x * y; sx[kind] += x; sy[kind] += y; sxx[kind] += x * x; syy[kind] += y * y; np[kind]++; }
        const char* K[2] = {"inside a pair ", "between pairs "}; for (int k = 0; k < 2; k++) { double r = (sxy[k] / np[k] - sx[k] / np[k] * sy[k] / np[k]) / std::sqrt((sxx[k] / np[k] - sx[k] * sx[k] / np[k] / np[k]) * (syy[k] / np[k] - sy[k] * sy[k] / np[k] / np[k])); auto z = [](double h, double n) { double e = n / 29; return (h - e) / std::sqrt(e * 28 / 29); };
            std::printf("  %s breaks %4.0f | lag-5 across %3.0f/%5.0f (z %+.1f) | lag-6 law across %3.0f/%5.0f (z %+.1f) | doublets %2.0f (%.4f) | length r %+.3f (SE %.3f)\n", K[k], np[k], h5[k], n5[k], z(h5[k], n5[k]), h6[k], n6[k], z(h6[k], n6[k]), d[k], d[k] / nd[k], r, 1 / std::sqrt(np[k])); } }
    double lo = 0, no = 0, le = 0, ne = 0; for (auto& w : ws) { if (w.idx % 2) { lo += w.r.size(); no++; } else { le += w.r.size(); ne++; } } std::printf("\nmean word length: odd-numbered words %.3f (n %.0f), even-numbered %.3f (n %.0f)\n", lo / no, no, le / ne, ne); }
