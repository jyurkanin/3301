// Do the echo laws carry a per-unit constant? (attempts EUN1). Within-word pairs at lag d = 1..10; maps c[i+d] = a*c[i] + K mod 29,
// a = 1..28. Pooled statistic: max over K of hits over all words (one global law). Unit statistic: sum over units (segment, or page) of
// each unit's own max over K, i.e. a law whose constant is a per-unit key setting. Both as z vs runes shuffled within words (word
// composition kept), 300x; then the max over all (d, a) of each z, with its null distribution from the same shuffles (look-elsewhere).
// Plant check: English + 0.4 fillers + flat key, with 15% of lag-6 pairs made to obey c' = K_u - 2c, K_u random per segment.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(66);
struct Wd { std::vector<int> r; int seg, page; };
static int NU[2];
// returns for each (d,a): pooled max-K hits, unit-sum (segment), unit-sum (page)
static std::vector<double> stat(const std::vector<Wd>& W) { std::vector<double> o; o.reserve(10 * 28 * 3);
    for (int d = 1; d <= 10; d++) for (int a = 1; a < 29; a++) { std::vector<int> pool(29, 0), us(NU[0] * 29, 0), up(NU[1] * 29, 0);
            for (auto& w : W) for (size_t i = 0; i + d < w.r.size(); i++) { int K = ((w.r[i + d] - a * w.r[i]) % 29 + 29) % 29; pool[K]++; us[w.seg * 29 + K]++; up[w.page * 29 + K]++; }
            o.push_back(*std::max_element(pool.begin(), pool.end())); double s = 0; for (int u = 0; u < NU[0]; u++) s += *std::max_element(us.begin() + u * 29, us.begin() + u * 29 + 29); o.push_back(s);
            s = 0; for (int u = 0; u < NU[1]; u++) s += *std::max_element(up.begin() + u * 29, up.begin() + u * 29 + 29); o.push_back(s); } return o; }
static void run(const char* nm, const std::vector<Wd>& W) { auto o = stat(W); const int NR = getenv("EUN_NR") ? atoi(getenv("EUN_NR")) : 300; size_t M = o.size(); std::vector<std::vector<double>> nul(NR);
    for (int r = 0; r < NR; r++) { auto X = W; for (auto& w : X) std::shuffle(w.r.begin(), w.r.end(), rng); nul[r] = stat(X); }
    std::vector<double> m(M, 0), sd(M, 0); for (auto& v : nul) for (size_t k = 0; k < M; k++) m[k] += v[k] / NR; for (auto& v : nul) for (size_t k = 0; k < M; k++) sd[k] += (v[k] - m[k]) * (v[k] - m[k]) / NR; for (auto& s : sd) s = std::sqrt(std::max(s, 1e-9));
    const char* kn[3] = {"pooled (one K)", "K per segment", "K per page"}; std::printf("%s\n", nm);
    for (int t = 0; t < 3; t++) { double best = -1e9; size_t bk = 0; for (size_t k = t; k < M; k += 3) { double z = (o[k] - m[k]) / sd[k]; if (z > best) { best = z; bk = k; } }
        int ge = 0; for (auto& v : nul) { double b = -1e9; for (size_t k = t; k < M; k += 3) b = std::max(b, (v[k] - m[k]) / sd[k]); ge += b >= best; }
        int idx = bk / 3, d = idx / 28 + 1, a = idx % 28 + 1; size_t k6 = ((6 - 1) * 28 + (27 - 1)) * 3 + t, k5 = ((5 - 1) * 28 + 0) * 3 + t;
        std::printf("  %-16s best z %+5.1f at lag %2d a %2d (look-elsewhere p %.3f) | lag-6 a=27(-2): %+5.1f | lag-5 a=1: %+5.1f\n", kn[t], best, d, a, (ge + 1.0) / (NR + 1), (o[k6] - m[k6]) / sd[k6], (o[k5] - m[k5]) / sd[k5]); }
    std::fflush(stdout); }
int main() { Corpus C(TR); std::vector<Wd> W; int pmin = 1 << 30, pmax = 0; int si = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { W.push_back({std::vector<int>(C.runes.begin() + st, C.runes.begin() + i), si, C.page[st]}); pmin = std::min(pmin, C.page[st]); pmax = std::max(pmax, C.page[st]); st = i; } si++; }
    for (auto& w : W) w.page -= pmin; NU[0] = si; NU[1] = pmax - pmin + 1; run("UNSOLVED", W);
    // plant
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::uniform_real_distribution<double> u(0, 1); std::vector<Wd> P; size_t off = 20000; int Ku[8]; for (int k = 0; k < 8; k++) Ku[k] = rng() % 29;
    for (auto& w : W) { auto p = EW[off++]; if (p.size() >= 2 && u(rng) < 0.4) p.insert(p.begin() + rng() % (p.size() + 1), rng() % 29); std::vector<int> c; for (size_t j = 0; j < p.size(); j++) { int x = rng() % 29; if (j >= 6 && u(rng) < 0.15) x = ((Ku[w.seg] - 2 * c[j - 6]) % 29 + 29) % 29; c.push_back(x); } P.push_back({c, w.seg, w.page}); }
    run("PLANT: 15% of lag-6 pairs obey K_seg - 2c, K random per segment", P); }
