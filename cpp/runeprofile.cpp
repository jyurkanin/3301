// Is any rune special to the cipher (attempts RP1)? A rune that acts as a marker, switch or key-reset would change what follows it or
// where it sits. Per rune r over the unsolved segments: (1) share of r at word starts and at word ends; (2) chi2 of the step
// d = c[i+1] - c[i] (mod 29) after r, inside words, against its pooled distribution over all runes; (3) the same for the step into r.
// Null: runes shuffled within each word (keeps word structure and rune counts; destroys order) and, for (2)/(3), the K-fixed constraint is
// approximated by rejecting shuffles that change the word's doublet count. 500 nulls; z and p per rune; max over 29 runes reported with
// the null distribution of the max.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
typedef std::vector<std::vector<int>> W;
static int dbl(const std::vector<int>& w) { int d = 0; for (size_t i = 1; i < w.size(); i++) d += w[i] == w[i - 1]; return d; }
// stats[r] = {start share, end share, chi2 after, chi2 before}
static std::vector<std::array<double, 4>> stats(const W& ws) {
    double n[29] = {0}, st[29] = {0}, en[29] = {0}; static double aft[29][29], bef[29][29]; std::memset(aft, 0, sizeof aft); std::memset(bef, 0, sizeof bef); double tot[29] = {0}, T = 0;
    for (auto& w : ws) { int L = w.size(); for (int i = 0; i < L; i++) { n[w[i]]++; if (L > 1 && i == 0) st[w[i]]++; if (L > 1 && i == L - 1) en[w[i]]++; }
        for (int i = 0; i + 1 < L; i++) { int d = ((w[i + 1] - w[i]) % 29 + 29) % 29; aft[w[i]][d]++; bef[w[i + 1]][d]++; tot[d]++; T++; } }
    std::vector<std::array<double, 4>> o(29);
    for (int r = 0; r < 29; r++) { double na = 0, nb = 0; for (int d = 0; d < 29; d++) { na += aft[r][d]; nb += bef[r][d]; } double ca = 0, cb = 0;
        for (int d = 0; d < 29; d++) { double ea = na * tot[d] / T, eb = nb * tot[d] / T; if (ea > 0) ca += (aft[r][d] - ea) * (aft[r][d] - ea) / ea; if (eb > 0) cb += (bef[r][d] - eb) * (bef[r][d] - eb) / eb; }
        o[r] = {st[r] / n[r], en[r] / n[r], ca, cb}; }
    return o; }
int main() { Corpus C(TR); W ws; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) ws.push_back({}); ws.back().push_back(C.runes[i]); } }
    auto obs = stats(ws); const int NN = 500; std::mt19937 rng(29); std::vector<std::vector<std::array<double, 4>>> nul;
    for (int k = 0; k < NN; k++) { W s = ws; for (auto& w : s) { int d0 = dbl(w); for (int t = 0; t < 50; t++) { std::shuffle(w.begin(), w.end(), rng); if (dbl(w) == d0) break; } } nul.push_back(stats(s)); }
    const char* SN[4] = {"word-start share", "word-end share", "chi2 of step after", "chi2 of step before"};
    for (int q = 0; q < 4; q++) { std::printf("== %s ==\n", SN[q]); std::vector<double> z(29); double zmax = -1e9; int rmax = 0;
        for (int r = 0; r < 29; r++) { double m = 0, v = 0; for (auto& x : nul) m += x[r][q]; m /= NN; for (auto& x : nul) v += (x[r][q] - m) * (x[r][q] - m); double sd = std::sqrt(v / (NN - 1)); z[r] = (obs[r][q] - m) / sd; if (std::fabs(z[r]) > zmax) { zmax = std::fabs(z[r]); rmax = r; } }
        std::vector<double> nm; for (int k = 0; k < NN; k++) { double mx = 0; for (int r = 0; r < 29; r++) { double m = 0, v = 0; for (auto& x : nul) m += x[r][q]; m /= NN; for (auto& x : nul) v += (x[r][q] - m) * (x[r][q] - m); mx = std::max(mx, std::fabs((nul[k][r][q] - m) / std::sqrt(v / (NN - 1)))); } nm.push_back(mx); }
        int ge = 0; for (double x : nm) ge += x >= zmax; std::printf("  largest |z| %.2f at %s (value %.3f); family-wise p %.3f\n  ", zmax, LAT[rmax], obs[rmax][q], (ge + 1.0) / (NN + 1));
        for (int r = 0; r < 29; r++) if (std::fabs(z[r]) >= 2) std::printf("%s %+.1f  ", LAT[r], z[r]); std::printf("\n"); }
}
