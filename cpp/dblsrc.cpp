// Where do the surviving doublets come from? (attempts DS1). E56w+n: the repair compares each encrypted rune with the previous rune in the
// stream (fillers included) and works 81% of the time. Alternative HF: the encrypter's own runes are perfectly doublet-free (repair always
// works, compared with the previous *encrypted* rune), and the fillers are inserted afterwards with no check, so every surviving doublet
// touches a filler. Discriminator: under HF the two runes on either side of a filler were adjacent before insertion, so they are never equal,
// which lowers the lag-2 equal rate. Simulate both (flat key, so cipher runes are uniform up to the rules) at the pages' segment lengths, with
// each model's free rate tuned so its doublet rate matches the pages; compare lag-2 and lag-3 equal rates with the pages (within segments).
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct R { double d1, d2, d3; long n1, n2, n3; };
static R rates(const std::vector<std::vector<int>>& S) { R r{0, 0, 0, 0, 0, 0}; for (auto& s : S) for (size_t i = 0; i < s.size(); i++) { if (i + 1 < s.size()) { r.n1++; r.d1 += s[i] == s[i + 1]; } if (i + 2 < s.size()) { r.n2++; r.d2 += s[i] == s[i + 2]; } if (i + 3 < s.size()) { r.n3++; r.d3 += s[i] == s[i + 3]; } } return r; }
int main() { Corpus C(TR); std::vector<std::vector<int>> P; std::vector<size_t> L; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); P.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); L.push_back(b - a); }
    R pr = rates(P); std::printf("pages: lag1 %.0f/%ld (%.4f), lag2 %.0f/%ld (%.4f), lag3 %.0f/%ld (%.4f)\n", pr.d1, pr.n1, pr.d1 / pr.n1, pr.d2, pr.n2, pr.d2 / pr.n2, pr.d3, pr.n3, pr.d3 / pr.n3);
    std::mt19937 rng(3); std::uniform_real_distribution<double> u(0, 1);
    // model E: per rune, filler with prob f (uniform != prev); else uniform, if == prev redraw with prob q
    auto simE = [&](double q, double f) { std::vector<std::vector<int>> S; for (size_t len : L) { std::vector<int> s; int prev = -1; while (s.size() < len) { int x; if (u(rng) < f) { do x = rng() % 29; while (x == prev); } else { x = rng() % 29; if (x == prev && u(rng) < q) x = rng() % 29; } s.push_back(x); prev = x; } S.push_back(s); } return S; };
    // model HF: real runes perfectly avoid the previous real rune; fillers (prob f per slot) uniform, unchecked
    auto simH = [&](double f) { std::vector<std::vector<int>> S; for (size_t len : L) { std::vector<int> s; int preal = -1; while (s.size() < len) { if (u(rng) < f) { s.push_back(rng() % 29); continue; } int x; do x = rng() % 29; while (x == preal); s.push_back(x); preal = x; } S.push_back(s); } return S; };
    auto report = [&](const char* name, auto gen) { double a1 = 0, a2 = 0, a3 = 0, s2 = 0; const int NS = 300; for (int k = 0; k < NS; k++) { R r = rates(gen()); a1 += r.d1 / r.n1; a2 += r.d2 / r.n2; a3 += r.d3 / r.n3; s2 += (r.d2 / r.n2) * (r.d2 / r.n2); }
        a1 /= NS; a2 /= NS; a3 /= NS; double sd2 = std::sqrt(s2 / NS - a2 * a2); std::printf("%-44s lag1 %.4f  lag2 %.4f (+-%.4f; pages z %+.1f)  lag3 %.4f\n", name, a1, a2, sd2, (pr.d2 / pr.n2 - a2) / sd2, a3); };
    // tune: E with q = 0.81, f = 0.0909 (as fitted); HF: find f giving the pages' lag-1 rate
    report("E56 (q 0.81, fillers 9.1%, checked)", [&] { return simE(0.81, 0.0909); });
    double target = pr.d1 / pr.n1, bf = 0.09, be = 1; for (double f = 0.02; f <= 0.20; f += 0.005) { double m = 0; for (int k = 0; k < 20; k++) { R r = rates(simH(f)); m += r.d1 / r.n1; } m /= 20; if (std::fabs(m - target) < be) { be = std::fabs(m - target); bf = f; } }
    char nm[96]; std::snprintf(nm, sizeof nm, "HF (perfect repair, fillers %.1f%% unchecked)", bf * 100); report(nm, [&] { return simH(bf); });
    report("HF at the E56 filler rate (9.1%)", [&] { return simH(0.0909); });
    report("no rule (iid uniform)", [&] { return simE(0.0, 0.0); }); }
// (appended, DS1b) doublet rate by cipher word length, both models with real English word lengths and E56 per-word fillers (one filler in
// 40% of words of >= 2 runes, at a random slot). E: the encrypted rune is checked against the previous rune incl. fillers (q 0.81); HF:
// checked against the previous encrypted rune only (q = 1), fillers unchecked. Doublets inside cipher words, by cipher length; Poisson
// log-likelihood of the pages' counts under each model (rates from 200 simulated books).
struct DS1b { DS1b() { Corpus C(TR); std::vector<int> cnt(16, 0), dbl(16, 0); for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { int Lw = std::min(i - st, 15); cnt[Lw]++; for (int j = st + 1; j < i; j++) dbl[Lw] += C.runes[j] == C.runes[j - 1]; st = i; } }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::mt19937 rng(9); std::uniform_real_distribution<double> u(0, 1); size_t NW = 0; for (int x : cnt) NW += x;
    auto sim = [&](bool hf, std::vector<double>& rc, std::vector<double>& rd) { size_t wi = 1000 + rng() % 100000; int prev = -1, preal = -1;
        for (size_t w = 0; w < NW; w++) { auto& pw = EW[wi++]; int L = pw.size(); int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; std::vector<int> cw;
            for (int i = 0; i <= L; i++) { if (i == fs) { int f = rng() % 29; if (!hf) { while (f == prev) f = rng() % 29; } cw.push_back(f); prev = f; } if (i == L) break;
                int x = rng() % 29; if (hf) { while (x == preal) x = rng() % 29; preal = x; } else { if (x == prev && u(rng) < 0.81) x = rng() % 29; } cw.push_back(x); prev = x; }
            int Lc = std::min((int)cw.size(), 15); rc[Lc]++; for (size_t j = 1; j < cw.size(); j++) rd[Lc] += cw[j] == cw[j - 1]; } };
    std::printf("\nDS1b: within-word doublets per word by cipher word length\n  len  words  pages   E56 rate  HF rate\n"); std::vector<double> rE(16, 0), rH(16, 0);
    for (int m = 0; m < 2; m++) { std::vector<double> rc(16, 0), rd(16, 0); for (int k = 0; k < 200; k++) sim(m == 1, rc, rd); for (int l = 0; l < 16; l++) (m ? rH : rE)[l] = rc[l] > 0 ? rd[l] / rc[l] : 0; }
    double llE = 0, llH = 0; for (int l = 1; l < 16; l++) { if (!cnt[l]) continue; double mE = rE[l] * cnt[l], mH = rH[l] * cnt[l]; llE += dbl[l] * std::log(mE + 1e-9) - mE; llH += dbl[l] * std::log(mH + 1e-9) - mH;
        std::printf("  %2d%s  %5d  %2d (%.3f)  %.3f    %.3f\n", l, l == 15 ? "+" : " ", cnt[l], dbl[l], (double)dbl[l] / cnt[l], rE[l], rH[l]); }
    std::printf("  total doublets: pages %d; E56 expects %.1f, HF %.1f; log-likelihood HF - E56 = %+.2f\n", [&] { int t = 0; for (int x : dbl) t += x; return t; }(), [&] { double t = 0; for (int l = 0; l < 16; l++) t += rE[l] * cnt[l]; return t; }(), [&] { double t = 0; for (int l = 0; l < 16; l++) t += rH[l] * cnt[l]; return t; }(), llH - llE); } } ds1b_run;
// (appended, DS1c) can 1-letter words take fillers? Cipher word-length histogram (1..11, 12+) of English (Walden) words with one filler in a
// share r of eligible words: eligible = words of >= 2 letters (E56) or all words (needed by HF for the 2-rune doublet "thth"). r fitted to
// the pages' mean word length; chi-square of the pages' histogram against each model (expected counts from 400k simulated words).
struct DS1c { DS1c() { Corpus C(TR); std::vector<double> ph(13, 0); double pn = 0, ps = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { int L = i - st; ph[std::min(L, 12)]++; pn++; ps += L; st = i; } }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}); std::mt19937 rng(2); std::uniform_real_distribution<double> u(0, 1);
    auto hist = [&](int minL, double r, std::vector<double>& h) { h.assign(13, 0); double s = 0; const int NW = 400000; for (int k = 0; k < NW; k++) { auto& w = EW[rng() % EW.size()]; int L = w.size(); if (L == 0) { k--; continue; } if (L >= minL && u(rng) < r) L++; h[std::min(L, 12)]++; s += L; } for (auto& x : h) x /= NW; return s / NW; };
    std::printf("\nDS1c: pages %0.f words, mean length %.3f, 1-rune words %.0f, 2-rune %.0f\n", pn, ps / pn, ph[1], ph[2]);
    for (int minL : {2, 1}) { double lo = 0, hi = 1; std::vector<double> h; for (int it = 0; it < 18; it++) { double m = (lo + hi) / 2; if (hist(minL, m, h) < ps / pn) lo = m; else hi = m; } double r = (lo + hi) / 2; hist(minL, r, h);
        double chi = 0; for (int L = 1; L <= 12; L++) { double e = h[L] * pn; chi += (ph[L] - e) * (ph[L] - e) / e; } std::printf("  fillers in words of >= %d letters: share %.3f; expected 1-rune %.0f, 2-rune %.0f; chi2 %.1f (11 df)\n", minL, r, h[1] * pn, h[2] * pn, chi); } } } ds1c_run;
// (appended, DS1d) as DS1c but word lengths from the solved LP plaintext (sections 0-6, 16, 17), the vocabulary closest to the pages.
struct DS1d { DS1d() { Corpus C(TR); std::vector<double> ph(13, 0); double pn = 0, ps = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { int L = i - st; ph[std::min(L, 12)]++; pn++; ps += L; st = i; } }
    std::vector<int> WL; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { WL.push_back(i - st); st = i; } }
    std::mt19937 rng(3); std::uniform_real_distribution<double> u(0, 1);
    auto hist = [&](int minL, double r, std::vector<double>& h) { h.assign(13, 0); double s = 0; const int NW = 400000; for (int k = 0; k < NW; k++) { int L = WL[rng() % WL.size()]; if (L >= minL && u(rng) < r) L++; h[std::min(L, 12)]++; s += L; } for (auto& x : h) x /= NW; return s / NW; };
    double ms = 0; for (int x : WL) ms += x; std::printf("\nDS1d: solved LP words: %zu, mean length %.3f (pages %.3f)\n", WL.size(), ms / WL.size(), ps / pn);
    for (double r1 : {-1.0, 0.0, 0.15, 0.3}) { double lo = 0, hi = 1; std::vector<double> h; auto H = [&](double r) { if (r1 < 0) return hist(1, r, h); /* minL 2 with partial 1-letter rate r1 */ h.assign(13, 0); double s = 0; const int NW = 400000; for (int k = 0; k < NW; k++) { int L = WL[rng() % WL.size()]; double rr = L >= 2 ? r : r1; if (u(rng) < rr) L++; h[std::min(L, 12)]++; s += L; } for (auto& x : h) x /= NW; return s / NW; };
        for (int it = 0; it < 18; it++) { double m = (lo + hi) / 2; if (H(m) < ps / pn) lo = m; else hi = m; } double r = (lo + hi) / 2; H(r); double chi = 0; for (int L = 1; L <= 12; L++) { double e = h[L] * pn; chi += (ph[L] - e) * (ph[L] - e) / e; }
        if (r1 < 0) std::printf("  same share in all words: %.3f", r); else std::printf("  1-letter share %.2f, longer words %.3f", r1, r); std::printf("; expected 1-rune %.0f, 2-rune %.0f; chi2 %.1f\n", h[1] * pn, h[2] * pn, chi); } } } ds1d_run;
// (appended, DS1e) where do doublets sit? Categories: first pair of a word (positions 0-1), last pair, interior pairs, across a separator.
// Pages vs simulations of E56 (leaky repair, filler slot uniform) and HF (unchecked fillers, slot uniform; 1-letter words share 0.2),
// with solved-LP word lengths. Expected counts scaled to the pages' total doublets.
struct DS1e { DS1e() { Corpus C(TR); double pc[4] = {0}; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) if (C.runes[i] == C.runes[i - 1]) {
        if (C.word[i] != C.word[i - 1]) { pc[3]++; continue; } bool first = i - 1 == a || C.word[i - 2] != C.word[i - 1], last = i + 1 == b || C.word[i + 1] != C.word[i]; pc[first ? 0 : last ? 1 : 2]++; } }
    std::vector<int> WL; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { WL.push_back(i - st); st = i; } }
    std::mt19937 rng(4); std::uniform_real_distribution<double> u(0, 1);
    auto sim = [&](bool hf, double* cat) { int prev = -1, preal = -1; for (int w = 0; w < 300000; w++) { int L = WL[rng() % WL.size()]; double r = L >= 2 ? 0.43 : (hf ? 0.2 : 0.0); int fs = u(rng) < r ? (int)(rng() % (L + 1)) : -1; std::vector<int> cw;
            for (int i = 0; i <= L; i++) { if (i == fs) { int f = rng() % 29; if (!hf) while (f == prev) f = rng() % 29; cw.push_back(f); prev = f; } if (i == L) break; int x = rng() % 29; if (hf) { while (x == preal) x = rng() % 29; preal = x; } else if (x == prev && u(rng) < 0.81) x = rng() % 29; cw.push_back(x); prev = x; }
            static int lastr = -1; if (lastr >= 0 && !cw.empty() && cw[0] == lastr) cat[3]++; int n = cw.size(); for (int j = 1; j < n; j++) if (cw[j] == cw[j - 1]) cat[j == 1 ? 0 : j == n - 1 ? 1 : 2]++; if (!cw.empty()) lastr = cw.back(); } };
    double tot = pc[0] + pc[1] + pc[2] + pc[3]; std::printf("\nDS1e: doublet positions (first pair / last pair / interior / across separator)\n  pages        %3.0f %3.0f %3.0f %3.0f\n", pc[0], pc[1], pc[2], pc[3]);
    for (int m = 0; m < 2; m++) { double c[4] = {0}; sim(m == 1, c); double t = c[0] + c[1] + c[2] + c[3], chi = 0; std::printf("  %-12s", m ? "HF" : "E56"); for (int k = 0; k < 4; k++) { double e = c[k] / t * tot; chi += (pc[k] - e) * (pc[k] - e) / e; std::printf(" %5.1f", e); } std::printf("   chi2 %.1f (3 df)\n", chi); } } } ds1e_run;
