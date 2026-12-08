// Bulk crib "THE" (attempts THE1). In Gematria Primus "the" is 2 runes, TH (index 2, GP 5) + E (index 18, GP 67). Every 2-rune cipher word is
// a candidate. Analyses:
//  A. GP sums of 2-rune cipher words: mean, prime share, sum mod 2..13 and 29, most common sums, vs a null of rune pairs drawn from the cipher's
//     own unigrams (word positions re-dealt, 2,000x).
//  B. Rune difference d = c2 - c1 (mod 29) of 2-rune words, vs inside-word adjacent pairs of longer words and vs the null. Under "the" with key
//     step g = k2 - k1, d = 16 + g (c = p + k), 16 - g (c = p - k), g - 16 (c = k - p); Atbash flips 16 to -16. A stream key with structured
//     steps (prime gaps are even) would make d peak.
//  C. Crib drag: for each stream, convention and offset o, the number of 2-rune words w (at rune index i) that decrypt to "the" with key
//     S[o + i], S[o + i + 1]; i counted continuously over the unsolved text, and from each segment's start. Expected count per offset is
//     n/841; a running-stream key would put every surviving "the" at the true offset.
//  D. Repeated 2-rune cipher words (a per-word key with few states would turn every "the" into one or a few cipher words).
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static bool isp(long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
static inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
int main() { Corpus C(TR); std::mt19937 rng(29);
    struct W2 { int c1, c2; long gi, si; int seg; }; std::vector<W2> T; std::vector<int> all; std::vector<std::pair<int, int>> inner; long gi = 0; int nwords = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a;
        for (int i = a; i < b; i++) { all.push_back(C.runes[i]); if (i + 1 == b || C.word[i + 1] != C.word[i]) { int L = i + 1 - st; nwords++;
                if (L == 2) T.push_back({C.runes[st], C.runes[st + 1], gi + (st - a), (long)(st - a), s}); else if (L >= 3) for (int q = st; q < i; q++) inner.push_back({C.runes[q], C.runes[q + 1]}); st = i + 1; } }
        gi += b - a; }
    int n = T.size(); std::printf("%d words, %d of 2 runes (%.1f%%)\n\n", nwords, n, 100.0 * n / nwords);
    // ---- A. sums
    auto stats = [&](const std::vector<std::pair<int, int>>& P, std::vector<double>& out) { out.assign(20, 0); for (auto [x, y] : P) { long s = GP[x] + GP[y]; out[0] += s; out[1] += isp(s); for (int m = 2; m <= 13; m++) out[m] += s % m == 0; out[14] += s % 29 == 0; out[15] += s % 2; } for (auto& v : out) v /= P.size(); };
    std::vector<std::pair<int, int>> obs; for (auto& t : T) obs.push_back({t.c1, t.c2}); std::vector<double> so; stats(obs, so);
    const int R = 2000; std::vector<std::vector<double>> nul(R); for (int r = 0; r < R; r++) { std::vector<std::pair<int, int>> P; for (int k = 0; k < n; k++) P.push_back({all[rng() % all.size()], all[rng() % all.size()]}); stats(P, nul[r]); }
    const char* SN[16] = {"mean GP sum", "sum prime", "sum even", "sum %3==0", "sum %4==0", "sum %5==0", "sum %6==0", "sum %7==0", "sum %8==0", "sum %9==0", "sum %10==0", "sum %11==0", "sum %12==0", "sum %13==0", "sum %29==0", "sum odd"};
    std::printf("A. GP sums of 2-rune cipher words vs random rune pairs (cipher unigrams, %dx)\n", R);
    for (int q : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14}) { double m = 0, v = 0; for (auto& x : nul) m += x[q]; m /= R; for (auto& x : nul) v += (x[q] - m) * (x[q] - m); v = std::sqrt(v / R);
        std::printf("   %-12s observed %8.3f   null %8.3f +- %6.3f   z %+5.2f\n", SN[q], so[q], m, v, (so[q] - m) / v); }
    std::map<int, int> sc; for (auto [x, y] : obs) sc[GP[x] + GP[y]]++; std::vector<std::pair<int, int>> top; for (auto [k, v] : sc) top.push_back({v, k}); std::sort(top.rbegin(), top.rend());
    std::printf("   most common sums:"); for (int k = 0; k < 10; k++) std::printf(" %d(x%d%s)", top[k].second, top[k].first, isp(top[k].second) ? "*" : ""); std::printf("   [plain 'the' = 72]\n\n");
    // ---- B. differences
    auto dh = [](const std::vector<std::pair<int, int>>& P) { std::vector<double> h(29, 0); for (auto [x, y] : P) h[((y - x) % 29 + 29) % 29]++; return h; };
    auto ho = dh(obs), hi = dh(inner); double chi = 0, e = n / 29.0; for (int d = 0; d < 29; d++) chi += (ho[d] - e) * (ho[d] - e) / e;
    double chi2 = 0; for (int d = 0; d < 29; d++) { double ex = hi[d] / inner.size() * n; chi2 += (ho[d] - ex) * (ho[d] - ex) / ex; }
    std::printf("B. d = c2 - c1 of 2-rune words: chi2 vs uniform %.1f, vs inside-word pairs of longer words %.1f (28 df; 5%% point 41.3)\n   d: count (inside-word expectation)\n   ", chi, chi2);
    for (int d = 0; d < 29; d++) std::printf("%2d:%3.0f(%3.0f)%s", d, ho[d], hi[d] / inner.size() * n, d % 7 == 6 ? "\n   " : "  "); std::printf("\n   'the' with no key step: d = 16 (c=p+k / c=p-k), 13 (c=k-p); Atbash 13 / 16\n\n");
    // ---- C. crib drag
    const size_t NS = 400000; std::printf("C. crib drag: 2-rune words read as 'the' against stream keys, offsets 0..%zu\n", NS - 20000);
    std::printf("   %-16s %-5s  global: best count @offset (expected max ~)   per segment: best count, segment, offset\n", "stream", "conv");
    for (auto sn : {"primes", "totient", "phi_n", "sigma_n", "naturals", "fib", "pi29", "e29", "emirp", "prime_cumsum", "inv3301", "RANDOM"}) { std::vector<int> S;
        if (std::string(sn) == "RANDOM") { S.resize(NS); for (auto& x : S) x = rng() % 29; } else { try { S = stream(sn, std::string(sn) == "pi29" || std::string(sn) == "e29" ? 60000 : NS); } catch (...) { continue; } }
        long M = S.size() > 20000 ? S.size() - 20000 : S.size() / 2; std::vector<std::vector<long>> pos(841); for (long q = 0; q + 1 < (long)S.size(); q++) pos[S[q] * 29 + S[q + 1]].push_back(q);
        for (int cv = 0; cv < 6; cv++) { int mode = cv / 2; bool atb = cv % 2; int t1 = 2, t2 = 18; std::vector<int> hg(M + gi, 0); std::map<int, std::vector<int>> hs;
            // key needed: c = Ec(p, k) -> search k with Ec(p,k)==c
            int bestS = 0, bsSeg = 0; long bsO = 0;
            std::map<int, std::vector<int>> segh; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) segh[s].assign(M, 0);
            for (auto& t : T) { int k1 = -1, k2 = -1; for (int k = 0; k < 29; k++) { if (Ec(t1, k, mode, atb) == t.c1) k1 = k; if (Ec(t2, k, mode, atb) == t.c2) k2 = k; }
                for (long q : pos[k1 * 29 + k2]) { long og = q - t.gi; if (og >= 0 && og < M) hg[og]++; long os = q - t.si; if (os >= 0 && os < M) { int& h = segh[t.seg][os]; h++; if (h > bestS) { bestS = h; bsSeg = t.seg; bsO = os; } } } }
            long bo = 0; for (long o = 0; o < M; o++) if (hg[o] > hg[bo]) bo = o;
            std::printf("   %-16s %d      %3d @%-8ld (mean %.2f)          %3d  seg %2d  @%ld\n", sn, cv, hg[bo], bo, (double)n / 841, bestS, bsSeg, bsO); } }
    // ---- D. repeats
    std::map<int, int> rep; for (auto& t : T) rep[t.c1 * 29 + t.c2]++; std::vector<std::pair<int, int>> rt; for (auto [k, v] : rep) rt.push_back({v, k}); std::sort(rt.rbegin(), rt.rend());
    double nr = 0; for (int r = 0; r < 200; r++) { std::map<int, int> m; int mx = 0; for (int k = 0; k < n; k++) mx = std::max(mx, ++m[all[rng() % all.size()] * 29 + all[rng() % all.size()]]); nr += mx; }
    std::printf("\nD. most repeated 2-rune cipher words:"); for (int k = 0; k < 8; k++) std::printf(" %s%s x%d", LAT[rt[k].second / 29], LAT[rt[k].second % 29], rt[k].first); std::printf("   (null: most common pair appears %.1f times on average)\n", nr / 200); }
