// Transposition-blind running-key search (attempts FQ3, redoes FQ1-2 with an exact skip-pattern decoder): FQ1's unigram scorer with running keys: the LP itself, the
// 256-byte block, both squares, and external texts Cicada pointed at, at every offset. Plant validated with a book key.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double U[29];
static inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
static inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
static const int DMAX = 8;
// exact max over skip patterns: drift d = skips so far (key index i + d), skip allowed only where the collision rule could have fired
static double score(const int* ct, int n, const int* ks, int mode, bool atb) { double cur[DMAX + 1], nx[DMAX + 1]; for (int d = 0; d <= DMAX; d++) cur[d] = d ? -1e9 : 0;
    for (int i = 0; i < n; i++) { int x = ct[i]; for (int d = 0; d <= DMAX; d++) nx[d] = cur[d] + U[Dc(x, ks[i + d], mode, atb)];
        if (i) { int prev = ct[i - 1]; for (int d = 0; d < DMAX; d++) { if (cur[d] < -1e8) continue; int p2 = Dc(x, ks[i + d + 1], mode, atb); if (Ec(p2, ks[i + d], mode, atb) == prev) nx[d + 1] = std::max(nx[d + 1], cur[d] + U[p2]); } }
        for (int d = 0; d <= DMAX; d++) cur[d] = nx[d]; }
    double b = -1e9; for (int d = 0; d <= DMAX; d++) b = std::max(b, cur[d]); return b / n; }
int main(int argc, char** argv) { const int NR = 150; Corpus C(TR); auto eng = english(EN, 900000); { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    std::vector<std::pair<int, int>> segs; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) segs.push_back(C.seg_range(s));
    auto searchAll = [&](const std::vector<int>& ct, const std::vector<int>& ks, long off, long& bo, int& bc) { std::vector<double> best(16, -1e9); std::vector<long> bo8(16); std::vector<int> bc8(16); std::atomic<long> nx{0};
        std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back([&, t] { for (long o; (o = nx++) < off;) for (int cv = 0; cv < 6; cv++) { double s = score(ct.data(), (int)std::min<size_t>(NR, ct.size()), ks.data() + o, cv / 2, cv % 2); if (s > best[t]) { best[t] = s; bo8[t] = o; bc8[t] = cv; } } });
        for (auto& x : th) x.join(); int w = std::max_element(best.begin(), best.end()) - best.begin(); bo = bo8[w]; bc = bc8[w]; return best[w]; };
    // key sources: (name, base sequence, period-wrapping?)
    std::vector<std::pair<std::string, std::vector<int>>> src;
    for (std::string n : {"lp_text", "lp_plain", "lp_text_gp", "lp_plain_gp", "lp_text_gpsum", "lp_plain_gpsum"}) { auto v = stream(n, 1); size_t L = 0; { auto w = stream(n, 200000); /* find period */ for (size_t p = 1000; p < 100000; p++) { bool ok = true; for (size_t i = 0; i < 2000 && ok; i++) ok = w[i] == w[i + p]; if (ok) { L = p; break; } } src.push_back({n, std::vector<int>(w.begin(), w.begin() + (L ? L : 100000))}); } (void)v; }
    for (std::string n : {std::string(argv[1]), std::string("rep:434:1311:312:278:966:204:812:934:280:1071:626:620:809:620:626:1071:280:934:812:204:966:278:312:1311:434"), std::string("rep:272:138:341:131:151:366:199:130:320:18:226:245:91:245:226:18:320:130:199:366:151:131:341:138:272")}) {
        int cnt = std::count(n.begin(), n.end(), ':'); src.push_back({n.size() > 60 ? (cnt == 256 ? "256-byte block" : cnt == 25 && n.find("1311") != std::string::npos ? "3301 square rows" : "1033 square rows") : n, stream(n, cnt)}); }
    for (auto& p : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) { std::string f = std::string("/home/justin/code/3301/data/ext/") + p + ".body"; auto r = english({f}, 20000000);
        src.push_back({std::string(p) + " runes", r}); std::vector<int> g; for (int x : r) g.push_back(GP[x] % 29); src.push_back({std::string(p) + " GP", g}); }
    for (std::string n : {"totient", "primes", "phi_n", "sigma_n", "prime_cumsum", "totient_cumsum", "prime_indexed_primes", "primes_stride2", "primes_stride3", "totient_stride2", "totient_stride3"}) src.push_back({n, stream(n, 100000)});
    std::mt19937 rng(303);
    for (int which : {(int)src.size() - 11, 1, 6, (int)src.size() - 14}) { auto& bk = src[which].second; std::vector<int> ks = bk; for (int i = 0; i < 2000; i++) ks.push_back(bk[i % bk.size()]); std::vector<int> pt(eng.begin() + 300000 + which * 1000, eng.begin() + 300000 + which * 1000 + NR); std::shuffle(pt.begin(), pt.end(), rng);
      long o0 = rng() % bk.size(); long j = o0; int prev = -1; std::vector<int> ct; for (int p : pt) { int c = Ec(p, ks[j], 1, false); if (c == prev && rng() % 10 < 8) { j++; c = Ec(p, ks[j], 1, false); } ct.push_back(c); prev = c; j++; }
      long bo; int bc; double s = searchAll(ct, ks, bk.size(), bo, bc); std::printf("validation: shuffled English, key %s offset %ld (sub) -> found %ld conv %d score %.3f %s\n", src[which].first.c_str(), o0, bo, bc, s, bo == o0 ? "OK" : "MISSED"); std::fflush(stdout); }
    std::printf("\nkey source             length    best over 8 segments (seg, offset, conv) | shuffled-key null (same search)\n");
    for (auto& [nm, base] : src) { std::vector<int> ks = base; for (int i = 0; i < 2000; i++) ks.push_back(base[i % base.size()]); long off = base.size(); std::vector<int> sh = base; std::shuffle(sh.begin(), sh.end(), rng); for (int i = 0; i < 2000; i++) sh.push_back(sh[i]);
        double B = -1e9, NB = -1e9; long Bo = 0; int Bc = 0, Bs = 0; for (size_t s = 0; s < segs.size(); s++) { std::vector<int> ct(C.runes.begin() + segs[s].first, C.runes.begin() + segs[s].second); long o, no; int c, nc;
            double b = searchAll(ct, ks, off, o, c); if (b > B) { B = b; Bo = o; Bc = c; Bs = C.seg[segs[s].first]; } NB = std::max(NB, searchAll(ct, sh, off, no, nc)); }
        std::printf("%-20s %9ld   %.3f (seg %d, %ld, %d)   | %.3f%s\n", nm.c_str(), off, B, Bs, Bo, Bc, NB, B > -3.60 ? "   <== look" : ""); std::fflush(stdout); }
}
