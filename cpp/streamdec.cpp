// Number and constant streams under the E56w+n decoder (attempts CONST1). C29 and K1 ran these streams only through decoders blind to the
// fillers (power ~0.02 at the fitted filler rate); E56P1 puts the filler-aware decoder's recall at >= 0.97. Here every stream from lp::stream
// named on the command line (default: the constants and number-theory list below), offsets 0 .. N-KL (N = 60,000), the 8 unsolved segment
// starts, 6 conventions; stage-1 top 40 per stream to stage 2. Per stream: a plant (English under the full rule at a random offset of that
// stream, searched on its own) and a null (the same stream shuffled, run on the pages).
// Usage: streamdec [stream ...]
#include <atomic>
#include <cstdio>
#include <random>
#include <thread>
#include "e56core.hpp"
using namespace e56;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const size_t NS = 60000; static const int KL = NR2 + 70;
int main(int argc, char** argv) {
    std::vector<std::string> names; for (int i = 1; i < argc; i++) names.push_back(argv[i]);
    if (names.empty()) names = {"pi29", "e29", "inv3301", "inv1033", "c29_phi", "c29_sqrt2", "c29_sqrt3", "c29_sqrt5", "c29_sqrt7", "c29_sqrt11", "c29_sqrt13", "c29_sqrt29", "c29_sqrt1033", "c29_sqrt3301",
        "cat29_primes", "cat29_pm1", "cat29_naturals", "nt_pp1", "nt_pq", "nt_psq", "nt_phi_pq", "nt_carm", "nt_phi_2n1", "nt_phi_p1", "nt_phi_pm1", "nt_pmodk", "nt_gap_cum2", "nt_p_xor_k", "nt_p_rev", "nt_p_digsum", "nt_p_b29rev", "nt_p_div29", "nt_p3", "nt_pinv"};
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    std::vector<Win> wins; std::vector<int> wseg; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); wins.push_back(mkwin(std::vector<int>(C.runes.begin() + a, C.runes.begin() + a + NR2), std::vector<int>(C.word.begin() + a, C.word.begin() + a + NR2))); wseg.push_back(s); }
    auto sweep = [&](const std::vector<int>& ks, const std::vector<Win>& W, std::string* desc, std::string* txt, long* boff) { const int T = 16, K = 40; std::vector<std::vector<std::pair<double, uint64_t>>> top(T); std::atomic<long> nx{0}; long n = ks.size() - KL;
        std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back([&, t] { auto& tp = top[t]; for (long o; (o = nx++) < n;) for (size_t w = 0; w < W.size(); w++) for (int cv = 0; cv < 6; cv++) {
                double v = stage1(W[w], ks.data() + o, cv / 2, cv % 2); if ((int)tp.size() < K || v > tp.back().first) { tp.push_back({v, ((uint64_t)o << 16) | (w << 4) | cv}); std::sort(tp.rbegin(), tp.rend()); if ((int)tp.size() > K) tp.pop_back(); } } });
        for (auto& x : th) x.join(); std::vector<std::pair<double, uint64_t>> all; for (auto& tp : top) all.insert(all.end(), tp.begin(), tp.end()); std::sort(all.rbegin(), all.rend()); all.resize(std::min<size_t>(K, all.size()));
        double best = -1e9; for (auto& [v, code] : all) { long o = code >> 16; int w = (code >> 4) & 0xfff, cv = code & 15; std::string t; int nf; double s2 = stage2(W[w], ks.data() + o, cv / 2, cv % 2, &t, &nf);
            if (s2 > best) { best = s2; char d[160]; std::snprintf(d, sizeof d, "off %ld, seg %d, conv %d", o, wseg.size() > (size_t)w ? wseg[w] : -1, cv); *desc = d; *txt = t; *boff = o; } } return best; };
    auto EW = english_words(EN); std::mt19937 rng(9090); std::uniform_real_distribution<double> u(0, 1); int ok = 0;
    std::printf("%-16s %8s %8s %8s  %s\n", "stream", "plant", "real", "null", "best real (offset, segment, convention) / text");
    for (auto& nm : names) { std::vector<int> ks; try { ks = stream(nm, NS); } catch (std::exception& e) { std::printf("%-16s skipped: %s\n", nm.c_str(), e.what()); continue; }
        long o0 = rng() % (NS - KL); int cv = rng() % 6; long j = o0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % (EW.size() - 30000);
        for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); wid.push_back(wi); prev = x; } if (i == L) break;
            int x = Ec(pw[i], ks[j], cv / 2, cv % 2); if (x == prev && u(rng) < 0.81) { j++; x = Ec(pw[i], ks[j], cv / 2, cv % 2); } j++; c.push_back(x); wid.push_back(wi); prev = x; } }
        c.resize(NR2); wid.resize(NR2); std::string pd, pt, rd, rt, nd, nt; long po, ro, no; double ps = sweep(ks, {mkwin(c, wid)}, &pd, &pt, &po); bool hit = std::equal(ks.begin() + po, ks.begin() + po + KL, ks.begin() + o0); ok += hit;
        double rs = sweep(ks, wins, &rd, &rt, &ro); auto sh = ks; std::shuffle(sh.begin(), sh.end(), rng); double ns = sweep(sh, wins, &nd, &nt, &no);
        std::printf("%-16s %8.3f%s %8.3f %8.3f  [%s] %.60s\n", nm.c_str(), ps, hit ? " " : "!", rs, ns, rd.c_str(), rt.c_str()); std::fflush(stdout); }
    std::printf("plants recovered at the true offset: %d of %zu (! marks a miss)\n", ok, names.size()); }
