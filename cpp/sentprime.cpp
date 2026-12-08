// Prime sentence sums in the unsolved cipher, broken down (attempts SUM2b). Cicada's solved plaintext has prime GP sentence sums 46% of
// the time (Emerson 14%); the unsolved cipher shows 18.6% vs a 13.0% re-deal null (z +2.3). Breakdown by segment and sentence size, with
// the null computed the same way (runes re-dealt within segment, 2,000x); plus paragraph sums.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::vector<char> SV; static bool isp(long x) { return x >= 2 && !SV[x]; }
int main() { SV.assign(2000000, 0); SV[0] = SV[1] = 1; for (long i = 2; i * i < 2000000; i++) if (!SV[i]) for (long j = i * i; j < 2000000; j += i) SV[j] = 1;
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15}; std::vector<int> idx; for (int s : U) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) idx.push_back(i); }
    // units: sentence (clause) and paragraph; per unit: segment, number of words, rune positions
    struct Unit { int seg, nw, a, b; }; auto units = [&](const std::vector<int>& id) { std::vector<Unit> o; for (size_t k = 0; k < idx.size(); k++) { int i = idx[k]; if (k == 0 || id[i] != id[idx[k - 1]] || C.seg[i] != C.seg[idx[k - 1]]) o.push_back({C.seg[i], 0, (int)k, (int)k}); o.back().b = k + 1; if (k == 0 || C.word[i] != C.word[idx[k - 1]]) o.back().nw++; } return o; };
    std::vector<int> R; for (int i : idx) R.push_back(C.runes[i]); std::mt19937 rng(7);
    for (int which = 0; which < 2; which++) { auto Us = units(which ? C.para : C.clause); const int NB = 6; const char* BN[NB] = {"1-3 words", "4-6", "7-10", "11-15", "16-25", "26+"}; auto bk = [](int n) { return n <= 3 ? 0 : n <= 6 ? 1 : n <= 10 ? 2 : n <= 15 ? 3 : n <= 25 ? 4 : 5; };
        auto count = [&](const std::vector<int>& r, std::vector<double>& bySeg, std::vector<double>& bySz) { double t = 0; bySeg.assign(18, 0); bySz.assign(NB, 0); for (auto& u : Us) { long s = 0; for (int k = u.a; k < u.b; k++) s += GP[r[k]]; if (isp(s)) { t++; bySeg[u.seg]++; bySz[bk(u.nw)]++; } } return t; };
        std::vector<double> oS, oZ, mS(18, 0), qS(18, 0), mZ(NB, 0), qZ(NB, 0), a, b; double ot = count(R, oS, oZ), mt = 0, qt = 0; const int NR = 2000;
        for (int r = 0; r < NR; r++) { auto X = R; size_t k = 0; for (int s : U) { auto [a0, b0] = C.seg_range(s); std::shuffle(X.begin() + k, X.begin() + k + (b0 - a0), rng); k += b0 - a0; } double t = count(X, a, b); mt += t / NR; qt += t * t / NR; for (int i = 0; i < 18; i++) { mS[i] += a[i] / NR; qS[i] += a[i] * a[i] / NR; } for (int i = 0; i < NB; i++) { mZ[i] += b[i] / NR; qZ[i] += b[i] * b[i] / NR; } }
        auto z = [](double o, double m, double q) { return (o - m) / std::sqrt(std::max(1e-9, q - m * m)); };
        std::vector<int> nS(18, 0), nZ(NB, 0); for (auto& u : Us) { nS[u.seg]++; nZ[bk(u.nw)]++; }
        std::printf("\n== %s sums prime: %.0f of %zu (null %.1f, z %+.2f)\n", which ? "PARAGRAPH" : "SENTENCE", ot, Us.size(), mt, z(ot, mt, qt));
        for (int s : U) std::printf("  segment %2d: %3.0f of %3d  null %5.1f  z %+5.2f\n", s, oS[s], nS[s], mS[s], z(oS[s], mS[s], qS[s]));
        for (int i = 0; i < NB; i++) std::printf("  %-10s: %3.0f of %3d  null %5.1f  z %+5.2f\n", BN[i], oZ[i], nZ[i], mZ[i], z(oZ[i], mZ[i], qZ[i]));
        if (!which) { std::printf("  short sentences (<= 6 words):\n"); for (auto& u : Us) if (u.nw <= 6) { long s = 0; std::string t; int pw = -1; for (int k = u.a; k < u.b; k++) { if (pw >= 0 && C.word[idx[k]] != pw) t += "-"; pw = C.word[idx[k]]; s += GP[R[k]]; t += LAT[R[k]]; } std::printf("    seg %2d page %2d %5ld%s  %d w  %s\n", u.seg, C.page[idx[u.a]], s, isp(s) ? "*" : " ", u.nw, t.c_str()); } } } }
