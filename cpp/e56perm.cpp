// Did the E56 decoders lose power if the plaintext words are permuted? (attempts E56P1). E56D1-4 scored candidates with a 4-gram model whose
// context runs across word breaks. If the plaintext words were permuted before a stream key (the PERM/FSIG picture), cross-word 4-grams
// are noise. Plants: English words (in order, or shuffled within the window) -> e56sim's rule (keyed runes, spend-repair skips, 0.4
// fillers per word, echo gate) under an English running key. Scores with the true key at the true offset vs 40 wrong offsets of the same
// key text: stage 1 (unigram DP, order-free), stage 2 as used (4-gram across breaks), stage 2R (context reset at every word start).
// Separation z = (true - mean wrong) / sd wrong, and the rank of the truth among 2,000 wrong offsets for stage 1 (the prefilter).
#include <cstdio>
#include <random>
#include "e56core.hpp"
using namespace e56;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
// stage 2 with the LM context reset at word starts (copy of e56::stage2 with one change)
static double stage2R(const Win& w, const int* ks, int mode, bool atb) {
    const int B = 48; int n = std::min<int>(NR2, w.c.size()); std::vector<std::vector<Hyp>> st(n + 1); Hyp h0{}; h0.d = -DMIN; h0.bp = -1; h0.p = -1; st[0].push_back(h0);
    for (int i = 0; i < n; i++) { int x = w.c[i], prev = i ? w.c[i - 1] : -1; std::vector<Hyp> nx; nx.reserve(st[i].size() * 5);
        for (size_t hi = 0; hi < st[i].size(); hi++) { Hyp H = st[i][hi]; if (w.ws[i]) { H.f = 0; H.e = 0; H.m = 0; } int ki = i + H.d + DMIN; if (ki < 0) continue; int k = ks[ki];
            auto push = [&](int p, double add, int dd, int ff) { Hyp N = H; N.sc += add; N.d = dd; N.f = ff; N.bp = hi; N.p = p; if (N.e < 24) N.h[(int)N.e] = p; N.e++;
                if (p >= 0) { N.sc += LM->lp(N.m, N.a, N.b, N.c, p); N.a = N.b; N.b = N.c; N.c = p; if (N.m < 3) N.m++; } nx.push_back(N); };
            int p = Dc(x, k, mode, atb); push(p, x == prev ? L1Q : 0, H.d, H.f);
            if (i && H.d + 1 < ND) { int p2 = Dc(x, ks[ki + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) push(p2, LQ, H.d + 1, H.f); }
            if (!H.f && w.wl[i] >= 2 && H.d > 0 && x != prev) push(-1, FILL, H.d - 1, 1);
            int e = H.e; if (e >= 5 && e < 24 && i >= 5 && x == w.c[i - 5] && H.h[e - 5] >= 0) push(H.h[e - 5], std::log(0.5), H.d, H.f);
            if (e >= 6 && e < 24 && i >= 6 && x == ((24 - 2 * w.c[i - 6]) % 29 + 29) % 29 && H.h[e - 6] >= 0) push(H.h[e - 6], std::log(0.5), H.d, H.f); }
        std::sort(nx.begin(), nx.end(), [](const Hyp& a, const Hyp& b) { return a.sc > b.sc; });
        std::vector<Hyp>& o = st[i + 1]; for (auto& h : nx) { bool dup = false; for (auto& g : o) if (g.d == h.d && g.f == h.f && g.c == h.c && g.b == h.b && g.e == h.e && g.m == h.m) { dup = true; break; } if (!dup) o.push_back(h); if ((int)o.size() >= B) break; } }
    return st[n].empty() ? -1e9 : st[n][0].sc / n; }
int main() { auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    auto EW = english_words(EN); auto KEY = english({"/home/justin/code/3301/data/ext/pg2944.body"}, 400000); std::mt19937 rng(9); std::uniform_real_distribution<double> u(0, 1);
    for (int perm = 0; perm < 2; perm++) { double z1 = 0, z2 = 0, z2r = 0, rank1 = 0, t1 = 0, t2 = 0, t2r = 0, w2 = 0, w2r = 0; const int NP = 10;
        for (int pl = 0; pl < NP; pl++) { long o0 = MARG + rng() % (KEY.size() - 5000); long j = o0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % (EW.size() - 21000);
            std::vector<size_t> order; for (size_t k = 0; k < 120; k++) order.push_back(st + k); if (perm) std::shuffle(order.begin(), order.end(), rng);
            for (size_t oi = 0; c.size() < (size_t)NR2 && oi < order.size(); oi++) { size_t wi = order[oi]; auto& pw = EW[wi]; int L = pw.size(); bool gate = u(rng) < 0.5; int fslot = (L >= 2 && u(rng) < 0.40) ? (int)(rng() % (L + 1)) : -1; std::vector<int> cw, pp;
                for (int i = 0; i <= L; i++) { if (i == fslot) { int x; do x = rng() % 29; while (x == prev); cw.push_back(x); pp.push_back(-1); prev = x; } if (i == L) break;
                    int p = pw[i], nn = cw.size(), out = -1;
                    if (gate && nn >= 5 && pp[nn - 5] == p && cw[nn - 5] != prev) out = cw[nn - 5]; else if (gate && nn >= 6 && pp[nn - 6] == p) { int e = ((24 - 2 * cw[nn - 6]) % 29 + 29) % 29; if (e != prev) out = e; }
                    if (out < 0) { out = Ec(p, KEY[j], 0, false); if (out == prev && u(rng) < 0.81) { j++; out = Ec(p, KEY[j], 0, false); } }
                    j++; cw.push_back(out); pp.push_back(p); prev = out; }
                for (int x : cw) { c.push_back(x); wid.push_back(wi); } }
            c.resize(NR2); wid.resize(NR2); Win w = mkwin(c, wid);
            double s1 = stage1(w, &KEY[o0], 0, false), s2 = stage2(w, &KEY[o0], 0, false), s2r = stage2R(w, &KEY[o0], 0, false);
            std::vector<double> a1, a2, a2r; for (int k = 0; k < 40; k++) { long o = MARG + rng() % (KEY.size() - 5000); a2.push_back(stage2(w, &KEY[o], 0, false)); a2r.push_back(stage2R(w, &KEY[o], 0, false)); }
            int above = 0; for (int k = 0; k < 2000; k++) { long o = MARG + rng() % (KEY.size() - 5000); double x = stage1(w, &KEY[o], 0, false); a1.push_back(x); above += x >= s1; }
            auto zz = [](const std::vector<double>& v, double o) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); return std::make_pair((o - m) / std::sqrt(s / v.size()), m); };
            auto [za, ma] = zz(a1, s1); auto [zb, mb] = zz(a2, s2); auto [zc, mc] = zz(a2r, s2r); z1 += za / NP; z2 += zb / NP; z2r += zc / NP; rank1 += above / (double)NP; t1 += s1 / NP; t2 += s2 / NP; t2r += s2r / NP; w2 += mb / NP; w2r += mc / NP; }
        std::printf("%s: stage 1 true %.3f, z %+.1f, wrong offsets scoring above the truth %.1f of 2,000 | stage 2 true %.3f vs wrong %.3f, z %+.1f | stage 2R (reset at word starts) true %.3f vs wrong %.3f, z %+.1f\n", perm ? "words PERMUTED" : "words in order", t1, z1, rank1, t2, w2, z2, t2r, w2r, z2r); std::fflush(stdout); } }
