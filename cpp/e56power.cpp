// Power of the two-stage E56w+n decoder (attempts E56P1). E56D6 lost one of six plants at stage 1. Here: 30 plants (English under the full
// rule: fillers 40%, echoes, spend repair, conventions cycled) keyed by random offsets of a 300k-rune text key (Emerson runes, as is and as
// running sum). For each: the rank of the true (offset, convention) among all offsets x 6 conventions under stage 1 at window lengths 120 and
// 200 runes. Recall at shortlist K = 20 / 100 / 500, and whether stage 2 then reads it (score > -2.8 at the true key).
// E56P_FCONS=1: plant fillers that consume a key value (the decoder assumes they do not); plain-text key only (attempts E56P2).
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cstdio>
#include <random>
#include <thread>
#include "e56core.hpp"
using namespace e56;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main() { const bool FCONS = std::getenv("E56P_FCONS") != nullptr; const int NCUM = FCONS ? 1 : 2; if (FCONS) std::printf("fillers consume a key value (E56P_FCONS)\n");
    auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    auto EW = english_words(EN); auto em = english({"/home/justin/code/3301/data/ext/pg2944.body"}, 300000);
    for (int cum = 0; cum < NCUM; cum++) { std::vector<int> base = em; if (cum) { int s = 0; for (auto& x : base) { s = (s + x) % 29; x = s; } } std::vector<int> ks = base; for (int i = 0; i < 400; i++) ks.push_back(base[i]);
        std::mt19937 rng(77 + cum); std::uniform_real_distribution<double> u(0, 1); int r20[2] = {0}, r100[2] = {0}, r500[2] = {0}, read = 0; const int NP = 30;
        for (int pl = 0; pl < NP; pl++) { long o0 = rng() % base.size(); int cv = pl % 6; long j = o0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % (EW.size() - 30000);
            for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); bool gate = u(rng) < 0.5; int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; std::vector<int> cw, pp;
                for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); cw.push_back(x); pp.push_back(-1); prev = x; if (FCONS) j++; } if (i == L) break; int p = pw[i], nn = cw.size(), out = -1;
                    if (gate && nn >= 5 && pp[nn - 5] == p && cw[nn - 5] != prev) out = cw[nn - 5]; else if (gate && nn >= 6 && pp[nn - 6] == p) { int e = ((24 - 2 * cw[nn - 6]) % 29 + 29) % 29; if (e != prev) out = e; }
                    if (out < 0) { out = Ec(p, ks[j], cv / 2, cv % 2); if (out == prev && u(rng) < 0.81) { j++; out = Ec(p, ks[j], cv / 2, cv % 2); } } j++; cw.push_back(out); pp.push_back(p); prev = out; }
                for (int x : cw) { c.push_back(x); wid.push_back(wi); } }
            c.resize(NR2); wid.resize(NR2); Win w = mkwin(c, wid);
            for (int len = 0; len < 2; len++) { Win ww = w; if (len == 0) { ww.c.resize(NR1); ww.ws.resize(NR1); ww.wl.resize(NR1); }
                double tv = stage1(ww, ks.data() + o0, cv / 2, cv % 2); std::atomic<long> better{0}, nx{0}; std::vector<std::thread> th;
                for (int t = 0; t < 16; t++) th.emplace_back([&] { long b = 0; for (long o; (o = nx++) < (long)base.size();) for (int k = 0; k < 6; k++) { if (o == o0 && k == cv) continue; if (stage1(ww, ks.data() + o, k / 2, k % 2) > tv) b++; } better += b; });
                for (auto& x : th) x.join(); long rank = better + 1; r20[len] += rank <= 20; r100[len] += rank <= 100; r500[len] += rank <= 500; }
            read += stage2(w, ks.data() + o0, cv / 2, cv % 2) > -2.8; }
        std::printf("%s key: stage-1 recall at K=20/100/500: window 120 runes %d/%d/%d of %d, window 200 runes %d/%d/%d of %d; stage 2 reads the true key (>-2.8): %d of %d\n", cum ? "running-sum" : "plain text", r20[0], r100[0], r500[0], NP, r20[1], r100[1], r500[1], NP, read, NP); std::fflush(stdout); } }
