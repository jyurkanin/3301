// Local or global word scrambling? (attempts LOC1). Word-length statistics that react differently to the scale of a word permutation:
//   r1, r2, r3     correlation of word lengths at lags 1-3 (English r1 ~ -0.12): killed by any shuffle beyond a few words
//   CLw            clustering of word length on scale w (w = 25, 50, 100, 200 words): variance of window means / its value under a
//                  shuffle within the segment; English prose varies in style (dialogue, lists, argument), so CL > 1, and a shuffle inside
//                  blocks much smaller than w keeps it, a shuffle over the whole segment removes it
// z against 1,000 within-segment shuffles. Texts: unsolved (per-segment shuffles), solved LP, 12 English books (2,926-word blocks with the
// unsolved segment sizes), and English + 0.4 fillers shuffled inside blocks of b = 2, 3, 5, 10, 25, 50, 100 words and over the segment.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(8080);
static std::uniform_real_distribution<double> U01(0, 1);
using Segs = std::vector<std::vector<double>>;  // word lengths per segment
static const int WS[4] = {25, 50, 100, 200};
static std::vector<double> stats(const Segs& S) { double m = 0, n = 0; for (auto& s : S) for (double x : s) { m += x; n++; } m /= n; double v = 0; for (auto& s : S) for (double x : s) v += (x - m) * (x - m); v /= n;
    std::vector<double> o; for (int lag = 1; lag <= 3; lag++) { double c = 0, np = 0; for (auto& s : S) for (size_t i = 0; i + lag < s.size(); i++) { c += (s[i] - m) * (s[i + lag] - m); np++; } o.push_back(c / np / v); }
    for (int w : WS) { double t = 0, nw = 0; for (auto& s : S) for (size_t a = 0; a + w <= s.size(); a += w) { double mm = 0; for (int i = 0; i < w; i++) mm += s[a + i]; mm /= w; t += (mm - m) * (mm - m); nw++; } o.push_back(nw ? t / nw : 0); } return o; }
static Segs shuf(Segs S) { for (auto& s : S) std::shuffle(s.begin(), s.end(), rng); return S; }
static void report(const char* nm, const Segs& S) { auto o = stats(S); const int NR = 1000; std::vector<double> m(o.size(), 0), q(o.size(), 0); for (int r = 0; r < NR; r++) { auto x = stats(shuf(S)); for (size_t k = 0; k < o.size(); k++) { m[k] += x[k] / NR; q[k] += x[k] * x[k] / NR; } }
    std::printf("  %-40s", nm); const char* N[] = {"r1", "r2", "r3", "CL25", "CL50", "CL100", "CL200"}; for (size_t k = 0; k < o.size(); k++) { double sd = std::sqrt(std::max(1e-12, q[k] - m[k] * m[k])); if (k < 3) std::printf(" %s %+.3f(%+5.1f)", N[k], o[k], (o[k] - m[k]) / sd); else std::printf(" %s %.2f(%+5.1f)", N[k], o[k] / m[k], (o[k] - m[k]) / sd); } std::printf("\n"); std::fflush(stdout); }
int main() { Corpus C(TR); std::vector<int> sizes; Segs U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<double> v; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { v.push_back(i - st); st = i; } sizes.push_back(v.size()); U.push_back(v); }
    Segs S; { std::vector<double> v; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { v.push_back(i - st); st = i; } } S.push_back(v); }
    std::printf("value (z vs within-segment shuffles); CL = variance of window means / shuffled\n"); report("UNSOLVED", U); report("solved LP (one block, 743 words)", S);
    auto block = [&](const std::vector<std::vector<int>>& EW, size_t off, bool fill) { Segs E; for (int n : sizes) { std::vector<double> v; for (int k = 0; k < n; k++) v.push_back(EW[off + k].size() + (fill && EW[off + k].size() >= 2 && U01(rng) < 0.4 ? 1 : 0)); off += n; E.push_back(v); } return E; };
    std::printf("\nEnglish books, unsolved segment sizes, + 0.4 fillers\n"); for (const char* f : {"walden.txt", "meditations.txt", "pg2944.body", "pg1998.body", "pg131.body", "pg10.body", "pg58585.body", "pg216.body"}) { std::string p = std::string(std::string(f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; auto EW = english_words({p}); if (EW.size() < 8000) continue; report(f, block(EW, 3000, true)); }
    std::printf("\nWalden + 0.4 fillers, words shuffled inside consecutive blocks of b words (within segments)\n"); auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); Segs E = block(EW, 3000, true);
    for (int b : {2, 3, 5, 10, 25, 50, 100, 100000}) { Segs X = E; for (auto& s : X) for (size_t a = 0; a < s.size(); a += b) std::shuffle(s.begin() + a, s.begin() + std::min(s.size(), a + b), rng); char nm[64]; std::snprintf(nm, sizeof nm, b > 10000 ? "whole segment" : "b = %d", b); report(nm, X); } }
