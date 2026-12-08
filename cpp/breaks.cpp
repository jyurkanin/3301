// Are the word breaks predictable from the visible runes or stream position? (attempts BRK1)
//  (1) break positions mod n (n = 2..120) counted in runes from the segment start / page start / global start: max chi2/df vs nulls that
//      keep the word lengths but shuffle word order within each segment (2,000x)
//  (2) the step across a break d = first(next) - last(prev) vs the step inside words: chi-square of the two distributions (perm p)
//  (3) length code: contingency of word-length class (1..7+) with the word's first rune, second rune, last rune, GP sum mod 29, index sum
//      mod 29, previous word's last rune, next word's first rune; chi2 with a permutation p (length labels shuffled among words, 2,000x)
//  (4) length vs runes inside: mean rune index and mean GP value by word length (a rule like "stop when the running sum passes X")
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(404);
int main() { Corpus C(TR); struct W { std::vector<int> r; int seg, pageStart, globalStart, segStart; }; std::vector<W> ws;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { int ps = st; while (ps > 0 && C.page[ps - 1] == C.page[st]) ps--; ws.push_back({std::vector<int>(C.runes.begin() + st, C.runes.begin() + i), s, st - ps, st, st - a}); st = i; } }
    // (1)
    std::printf("(1) break positions mod n (max chi2/df over n = 2..120; null: word order shuffled within segments)\n");
    for (int origin = 0; origin < 3; origin++) { auto score = [&](const std::vector<int>& order) { // order: permutation of word indices per segment; positions recomputed
            std::vector<int> brk; int pos = 0, prevSeg = -1, pageOff = 0; for (int k : order) { if (ws[k].seg != prevSeg) { prevSeg = ws[k].seg; pos = origin == 0 ? 0 : origin == 1 ? ws[k].segStart : ws[k].globalStart; } pos += ws[k].r.size(); brk.push_back(pos); (void)pageOff; }
            double best = 0; int bn = 0; for (int n = 2; n <= 120; n++) { std::vector<double> h(n, 0); for (int b : brk) h[b % n]++; double e = brk.size() / (double)n, c = 0; for (double x : h) c += (x - e) * (x - e) / e; c /= n - 1; if (c > best) { best = c; bn = n; } } return std::make_pair(best, bn); };
        std::vector<int> ord(ws.size()); for (size_t k = 0; k < ws.size(); k++) ord[k] = k; auto [o, on] = score(ord); int ge = 0; for (int t = 0; t < 2000; t++) { size_t i = 0; auto o2 = ord; while (i < o2.size()) { size_t j = i; while (j < o2.size() && ws[o2[j]].seg == ws[o2[i]].seg) j++; std::shuffle(o2.begin() + i, o2.begin() + j, rng); i = j; } ge += score(o2).first >= o; }
        const char* on_[3] = {"segment start", "segment start (same; page origin unavailable after shuffling)", "global rune index"}; if (origin == 1) continue; std::printf("  from %-18s max chi2/df %.2f at n = %d, p %.3f\n", on_[origin], o, on, (ge + 1.0) / 2001); }
    // (2)
    auto md = [](int x) { return ((x % 29) + 29) % 29; }; std::vector<double> hb(29, 0), hw(29, 0); for (size_t k = 0; k < ws.size(); k++) { auto& w = ws[k].r; for (size_t j = 0; j + 1 < w.size(); j++) hw[md(w[j + 1] - w[j])]++; if (k + 1 < ws.size() && ws[k + 1].seg == ws[k].seg) hb[md(ws[k + 1].r[0] - w.back())]++; }
    auto chi2 = [](const std::vector<double>& a, const std::vector<double>& b) { double na = 0, nb = 0; for (int x = 0; x < 29; x++) { na += a[x]; nb += b[x]; } double c = 0; for (int x = 0; x < 29; x++) { double t = a[x] + b[x]; if (t == 0) continue; double ea = t * na / (na + nb), eb = t * nb / (na + nb); c += (a[x] - ea) * (a[x] - ea) / ea + (b[x] - eb) * (b[x] - eb) / eb; } return c; };
    double c2 = chi2(hb, hw); std::printf("\n(2) step c[i+1]-c[i] across breaks vs inside words: chi2 %.1f (28 df; 99%% point 48.3); across-break steps:", c2); for (int x = 0; x < 29; x++) std::printf(" %.0f", hb[x]); std::printf("\n");
    // (3)
    auto lc = [](int L) { return std::min(L, 7) - 1; };
    std::vector<std::pair<std::string, std::function<int(size_t)>>> feats = {{"first rune", [&](size_t k) { return ws[k].r[0]; }}, {"second rune", [&](size_t k) { return ws[k].r.size() > 1 ? ws[k].r[1] : -1; }}, {"last rune", [&](size_t k) { return ws[k].r.back(); }}, {"GP sum mod 29", [&](size_t k) { long s = 0; for (int x : ws[k].r) s += GP[x]; return (int)(s % 29); }}, {"index sum mod 29", [&](size_t k) { long s = 0; for (int x : ws[k].r) s += x; return (int)(s % 29); }}, {"previous word's last rune", [&](size_t k) { return k && ws[k - 1].seg == ws[k].seg ? ws[k - 1].r.back() : -1; }}, {"next word's first rune", [&](size_t k) { return k + 1 < ws.size() && ws[k + 1].seg == ws[k].seg ? ws[k + 1].r[0] : -1; }}};
    std::printf("\n(3) length class (1..7+) vs a rune feature: contingency chi2, permutation p (2,000x)\n");
    for (auto& [nm, f] : feats) { std::vector<int> F, L; for (size_t k = 0; k < ws.size(); k++) { int v = f(k); if (v < 0) continue; F.push_back(v); L.push_back(lc(ws[k].r.size())); }
        auto cs = [&](const std::vector<int>& Ls) { std::vector<double> t(7 * 29, 0), rL(7, 0), rF(29, 0); for (size_t i = 0; i < F.size(); i++) { t[Ls[i] * 29 + F[i]]++; rL[Ls[i]]++; rF[F[i]]++; } double c = 0, n = F.size(); for (int a = 0; a < 7; a++) for (int b = 0; b < 29; b++) { double e = rL[a] * rF[b] / n; if (e > 0) c += (t[a * 29 + b] - e) * (t[a * 29 + b] - e) / e; } return c; };
        double o = cs(L); int ge = 0; auto L2 = L; for (int t = 0; t < 2000; t++) { std::shuffle(L2.begin(), L2.end(), rng); ge += cs(L2) >= o; } std::printf("  %-28s chi2 %6.1f (168 df) p %.3f\n", nm.c_str(), o, (ge + 1.0) / 2001); }
    // (4)
    std::printf("\n(4) mean rune index / GP value by word length (uniform: 14.0 / 51.0)\n"); for (int L = 1; L <= 10; L++) { double si = 0, sg = 0, n = 0; for (auto& w : ws) if ((int)w.r.size() == L) for (int x : w.r) { si += x; sg += GP[x]; n++; } if (n) std::printf("  L=%2d  n runes %5.0f  mean index %.2f (SE %.2f)  mean GP %.1f\n", L, n, si / n, 8.37 / std::sqrt(n), sg / n); } }
