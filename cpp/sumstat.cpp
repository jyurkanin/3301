// Gematria Primus word sums: statistics and sum-driven word permutations (attempts SUM2).
// Part A (statistics). Word sum S = sum of GP primes of its runes. Unsolved (segments 7-9, 11-15) vs a null that re-deals the runes of each
// segment into the same layout (1,000x), so word lengths, sentence/page layout and rune frequencies are kept and only the values move.
// Same statistics on the solved plaintext (Cicada's English) and solved cipher, each against its own re-deal null, as controls.
//   prime share (all, and by word length), emirps, sums mod m (m = 2..13, 29: chi-square), sentence / line / page sums prime,
//   prime-sum words at sentence start / end, clustering of prime-sum words (runs), and two "sums encode the order" tests:
//   (i) sentences whose sums are all distinct mod n (n = words in the sentence; S mod n would then name each word's slot),
//   (ii) position-sum and position-length Kendall tau inside sentences (a cipher laid out sorted by sum or length shows a trend).
// Part B (permutations). Cipher words reordered by sum-driven rules inside each sentence / page / segment, forward and inverse:
//   sort by S, by S mod 29, by S mod n; slot (i + S_i) mod n with probing; slot S_i mod n with probing; Josephus with step S.
// Scored by structure a correct un-permutation should restore: neighbour word-length correlation (English -0.09..-0.12, cipher now -0.01),
// last word of a sentence longer than average (sentence unit), and lag-5 / lag-6 echoes across the new word joins (chance 3.45%).
// z vs 200 random reorders in the same units. Plant: Emerson sentences (+0.4 fillers), random cipher runes, laid out so that sorting by S
// restores English order; the sort rule must score.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::vector<char> SV;
static bool isp(long x) { return x >= 2 && x < (long)SV.size() && !SV[x]; }
static long rev(long x) { long r = 0; while (x) { r = r * 10 + x % 10; x /= 10; } return r; }
static std::mt19937 rng(3301);
struct Lay { std::vector<int> wst, wlen, sent, line, page, seg; };  // per word: start index into runes, length, ids
struct Text { std::vector<int> r; Lay L; };
static Text build(const Corpus& C, const std::vector<int>& segs, const std::vector<int>* sub) {
    Text T; size_t k = 0; for (int s : segs) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a; i < b; i++) { T.r.push_back(sub ? (*sub)[k++] : C.runes[i]);
            if (i + 1 == b || C.word[i + 1] != C.word[i]) { int off = T.r.size() - (i - st + 1); T.L.wst.push_back(off); T.L.wlen.push_back(i - st + 1); T.L.sent.push_back(C.clause[i]); T.L.line.push_back(C.line[i]); T.L.page.push_back(C.page[i]); T.L.seg.push_back(s); st = i + 1; } } }
    return T; }
static std::vector<long> sums(const Text& T) { std::vector<long> S(T.L.wst.size()); for (size_t w = 0; w < S.size(); w++) { long s = 0; for (int j = 0; j < T.L.wlen[w]; j++) s += GP[T.r[T.L.wst[w] + j]]; S[w] = s; } return S; }
static double tau(const std::vector<double>& x) { int c = 0, d = 0; for (size_t i = 0; i < x.size(); i++) for (size_t j = i + 1; j < x.size(); j++) { if (x[j] > x[i]) c++; else if (x[j] < x[i]) d++; } int n = x.size(); return n < 2 ? 0 : double(c - d) / (n * (n - 1) / 2); }
static std::vector<std::vector<int>> groups(const std::vector<int>& id) { std::vector<std::vector<int>> g; for (size_t w = 0; w < id.size(); w++) { if (w == 0 || id[w] != id[w - 1]) g.push_back({}); g.back().push_back(w); } return g; }
// ---------- Part A ----------
static const std::vector<int> MODS = {2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 29};
static std::vector<double> statsA(const Text& T, std::vector<std::string>* names) {
    auto S = sums(T); size_t n = S.size(); std::vector<double> o; auto add = [&](const char* nm, double v) { if (names) names->push_back(nm); o.push_back(v); };
    double p = 0, e = 0; for (long s : S) { p += isp(s); e += isp(s) && isp(rev(s)) && rev(s) != s; } add("prime share", p / n); add("emirp share", e / n);
    static const char* LN[7] = {"prime share, 2-rune", "prime share, 3-rune", "prime share, 4-rune", "prime share, 5-rune", "prime share, 6-rune", "prime share, 7-rune", "prime share, 8+-rune"};
    for (int L = 2; L <= 8; L++) { double a = 0, b = 0; for (size_t w = 0; w < n; w++) if (T.L.wlen[w] == L || (L == 8 && T.L.wlen[w] > 8)) { a++; b += isp(S[w]); } add(LN[L - 2], a ? b / a : 0); }
    static std::vector<std::string> MN; if (MN.empty()) for (int m : MODS) MN.push_back("chi2 of sums mod " + std::to_string(m));
    for (size_t k = 0; k < MODS.size(); k++) { int m = MODS[k]; std::vector<double> h(m, 0); for (long s : S) h[s % m]++; double c = 0; for (double x : h) c += (x - double(n) / m) * (x - double(n) / m) / (double(n) / m); add(MN[k].c_str(), c); }
    auto unitPrime = [&](const std::vector<int>& id) { double a = 0, b = 0; for (auto& g : groups(id)) { long s = 0; for (int w : g) s += S[w]; a++; b += isp(s); } return b / a; };
    add("sentence sums prime", unitPrime(T.L.sent)); add("line sums prime", unitPrime(T.L.line)); add("page sums prime", unitPrime(T.L.page));
    double fs = 0, ls = 0, ns = 0, dist = 0, nd = 0, ts = 0, tl = 0, nt = 0, dis = 0;
    for (auto& g : groups(T.L.sent)) { if (g.size() >= 2) { ns++; fs += isp(S[g.front()]); ls += isp(S[g.back()]); }
        if (g.size() >= 3) { std::vector<char> seen(g.size(), 0); bool ok = true; for (int w : g) { int r = S[w] % g.size(); if (seen[r]) ok = false; seen[r] = 1; } nd++; dist += ok;
            std::vector<long> v; for (int w : g) v.push_back(S[w]); std::sort(v.begin(), v.end()); dis += std::adjacent_find(v.begin(), v.end()) == v.end();
            std::vector<double> x, y; for (int w : g) { x.push_back(S[w]); y.push_back(T.L.wlen[w]); } ts += tau(x); tl += tau(y); nt++; } }
    add("sentence-first word prime", fs / ns); add("sentence-last word prime", ls / ns); add("sentences: sums distinct mod n", dist / nd); add("sentences: all sums distinct", dis / nd);
    add("mean tau(position, sum) in sentences", ts / nt); add("mean tau(position, length) in sentences", tl / nt);
    double runs = 1; for (size_t w = 1; w < n; w++) runs += isp(S[w]) != isp(S[w - 1]); add("runs of prime/non-prime words", runs);
    return o; }
static void partA(const char* title, const Text& T, int NR, const std::vector<int>& unit) {
    std::vector<std::string> nm; auto o = statsA(T, &nm); std::vector<double> m(o.size(), 0), q(o.size(), 0);
    for (int r = 0; r < NR; r++) { Text X = T; for (auto& g : groups(unit)) { int a = X.L.wst[g.front()], b = X.L.wst[g.back()] + X.L.wlen[g.back()]; std::shuffle(X.r.begin() + a, X.r.begin() + b, rng); }
        auto v = statsA(X, nullptr); for (size_t k = 0; k < v.size(); k++) { m[k] += v[k] / NR; q[k] += v[k] * v[k] / NR; } }
    std::printf("\n== %s (%zu words, %zu runes); null = runes re-dealt within each segment, %d x\n", title, T.L.wst.size(), T.r.size(), NR);
    for (size_t k = 0; k < o.size(); k++) { double sd = std::sqrt(std::max(1e-12, q[k] - m[k] * m[k])); std::printf("  %-42s %9.4f  null %9.4f  z %+6.2f\n", nm[k].c_str(), o[k], m[k], (o[k] - m[k]) / sd); } std::fflush(stdout); }
// ---------- Part B ----------
// a rule maps a group (word ids in current order, with their sums) to a new order (list of word ids)
using Rule = std::function<std::vector<int>(const std::vector<int>&, const std::vector<long>&)>;
static std::vector<int> probe(const std::vector<int>& g, std::function<long(int)> slot) { int n = g.size(); std::vector<int> o(n, -1); for (int i = 0; i < n; i++) { int s = ((slot(i) % n) + n) % n; while (o[s] >= 0) s = (s + 1) % n; o[s] = g[i]; } return o; }
static std::vector<int> inv(const std::vector<int>& g, const std::vector<int>& f) { // f is a reorder of g; return the inverse reorder
    std::map<int, int> pos; for (size_t i = 0; i < g.size(); i++) pos[g[i]] = i; std::vector<int> o(g.size()); for (size_t i = 0; i < g.size(); i++) o[pos[f[i]]] = g[i]; return o; }
struct Score { double nc, last, e5, e6; };
static Score score(const Text& T, const std::vector<int>& ord, bool sentUnit, const std::vector<std::vector<int>>& G) {
    std::vector<double> L; for (int w : ord) L.push_back(T.L.wlen[w]); double mx = 0, my = 0, sxy = 0, sxx = 0, syy = 0; size_t n = L.size() - 1;
    for (size_t i = 0; i < n; i++) { mx += L[i] / n; my += L[i + 1] / n; } for (size_t i = 0; i < n; i++) { sxy += (L[i] - mx) * (L[i + 1] - my); sxx += (L[i] - mx) * (L[i] - mx); syy += (L[i + 1] - my) * (L[i + 1] - my); }
    Score s{sxy / std::sqrt(sxx * syy), 0, 0, 0};
    if (sentUnit) { double a = 0, b = 0; size_t k = 0; for (auto& g : G) { if (g.size() >= 2) { double mean = 0; for (size_t j = 0; j < g.size(); j++) mean += T.L.wlen[ord[k + j]]; mean /= g.size(); a += T.L.wlen[ord[k + g.size() - 1]] - mean; b++; } k += g.size(); } s.last = a / b; }
    // echoes across exactly one new join: last runes of word A vs first runes of the next word B
    for (size_t i = 0; i + 1 < ord.size(); i++) { if (T.L.seg[ord[i]] != T.L.seg[ord[i + 1]]) continue; int a = ord[i], b = ord[i + 1]; int la = T.L.wlen[a], lb = T.L.wlen[b];
        for (int x = 0; x < la; x++) { int ca = T.r[T.L.wst[a] + x]; int d5 = 5 - (la - x), d6 = 6 - (la - x); if (d5 >= 0 && d5 < lb) s.e5 += T.r[T.L.wst[b] + d5] == ca; if (d6 >= 0 && d6 < lb) s.e6 += T.r[T.L.wst[b] + d6] == ((24 - 2 * ca) % 29 + 29) % 29; } }
    return s; }
static void partB(const Text& T, const char* label) {
    auto S = sums(T); std::vector<std::pair<std::string, Rule>> R;
    auto byKey = [&](std::function<long(int, int)> key) { return [key](const std::vector<int>& g, const std::vector<long>& S) { std::vector<int> o = g; int n = g.size(); std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return key(S[a], n) < key(S[b], n); }); return o; }; };
    R.push_back({"sort by S", byKey([](long s, int) { return s; })}); R.push_back({"sort by S descending", byKey([](long s, int) { return -s; })});
    R.push_back({"sort by S mod 29", byKey([](long s, int) { return s % 29; })}); R.push_back({"sort by S mod n", byKey([](long s, int n) { return s % n; })});
    R.push_back({"slot S mod n", [](const std::vector<int>& g, const std::vector<long>& S) { return probe(g, [&](int i) { return S[g[i]]; }); }});
    R.push_back({"slot (i + S) mod n", [](const std::vector<int>& g, const std::vector<long>& S) { return probe(g, [&](int i) { return i + S[g[i]]; }); }});
    R.push_back({"slot (i - S) mod n", [](const std::vector<int>& g, const std::vector<long>& S) { return probe(g, [&](int i) { return i - S[g[i]]; }); }});
    R.push_back({"Josephus, step = S of last taken", [](const std::vector<int>& g, const std::vector<long>& S) { std::vector<int> pool = g, o; size_t p = 0; while (!pool.empty()) { p %= pool.size(); o.push_back(pool[p]); long st = S[pool[p]]; pool.erase(pool.begin() + p); if (!pool.empty()) p = (p + st - 1) % pool.size(); } return o; }});
    R.push_back({"primes first, then others", byKey([](long s, int) { return isp(s) ? 0 : 1; })});
    const char* UN[3] = {"sentence", "page", "segment"};
    std::printf("\n== Part B (%s): sum-driven reorders; z vs 200 random reorders in the same units (+ = more English-like; nc: English is negative, so -z is good)\n", label);
    for (int u = 0; u < 3; u++) { const auto& id = u == 0 ? T.L.sent : u == 1 ? T.L.page : T.L.seg; auto G = groups(id);
        std::vector<Score> nul; for (int r = 0; r < 200; r++) { std::vector<int> ord; for (auto g : G) { std::shuffle(g.begin(), g.end(), rng); ord.insert(ord.end(), g.begin(), g.end()); } nul.push_back(score(T, ord, u == 0, G)); }
        auto zz = [&](const Score& s) { double v[4] = {s.nc, s.last, s.e5, s.e6}, z[4]; for (int k = 0; k < 4; k++) { double m = 0, q = 0; for (auto& x : nul) { double y = k == 0 ? x.nc : k == 1 ? x.last : k == 2 ? x.e5 : x.e6; m += y / nul.size(); q += y * y / nul.size(); } z[k] = (v[k] - m) / std::sqrt(std::max(1e-12, q - m * m)); } return std::array<double, 4>{z[0], z[1], z[2], z[3]}; };
        std::vector<int> id0(T.L.wst.size()); std::iota(id0.begin(), id0.end(), 0); auto z0 = zz(score(T, id0, u == 0, G));
        std::printf(" unit %-8s current order:                     nc %+.3f (z %+5.2f) last z %+5.2f  echo5 z %+5.2f  echo6 z %+5.2f\n", UN[u], score(T, id0, u == 0, G).nc, z0[0], z0[1], z0[2], z0[3]);
        for (auto& [nm, rule] : R) for (int dir = 0; dir < 2; dir++) { std::vector<int> ord; for (auto& g : G) { auto f = rule(g, S); if (dir) f = inv(g, f); ord.insert(ord.end(), f.begin(), f.end()); } auto sc = score(T, ord, u == 0, G); auto z = zz(sc);
            std::printf("   %-34s %-8s nc %+.3f (z %+5.2f) last z %+5.2f  echo5 z %+5.2f  echo6 z %+5.2f\n", nm.c_str(), dir ? "inverse" : "forward", sc.nc, z[0], z[1], z[2], z[3]); } std::fflush(stdout); } }
int main() { SV.assign(4000000, 0); SV[0] = SV[1] = 1; for (long i = 2; i * i < (long)SV.size(); i++) if (!SV[i]) for (long j = i * i; j < (long)SV.size(); j += i) SV[j] = 1;
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15}, SOL = {0, 1, 2, 3, 4, 5, 6, 16, 17};
    Text TU = build(C, U, nullptr); std::vector<int> PL; { size_t tot = 0; for (int s : SOL) { auto [a, b] = C.seg_range(s); tot += b - a; } PL = corpus_stream("lp_plain", tot); }
    Text TP = build(C, SOL, &PL), TC = build(C, SOL, nullptr);
    std::printf("segment sums (unsolved): "); for (auto& g : groups(TU.L.seg)) { long s = 0; auto S = sums(TU); for (int w : g) s += S[w]; std::printf("%ld%s ", s, isp(s) ? "(prime)" : ""); } std::printf("\n");
    partA("UNSOLVED cipher", TU, 1000, TU.L.seg); partA("SOLVED plaintext (Cicada English, control)", TP, 1000, TP.L.seg); partA("SOLVED cipher (control)", TC, 1000, TC.L.seg);
    partB(TU, "UNSOLVED");
    // doublets at word joins in the current order (a post-encryption word shuffle would bring these back to 1/29 per join)
    { double d = 0, j = 0; for (size_t w = 0; w + 1 < TU.L.wst.size(); w++) if (TU.L.seg[w] == TU.L.seg[w + 1]) { j++; d += TU.r[TU.L.wst[w] + TU.L.wlen[w] - 1] == TU.r[TU.L.wst[w + 1]]; } std::printf("\ndoublets across word joins, current order: %.0f of %.0f joins (random order: %.1f expected)\n", d, j, j / 29); }
    // calibration: Emerson words with fillers and random runes, in English order and laid in the unsolved sentence layout (what a correct
    // un-permutation should look like), vs the same words shuffled within sentences
    { auto EW = english_words({"/home/justin/code/3301/data/ext/pg2944.body"}); Text P = TU; std::uniform_real_distribution<double> uu(0, 1); size_t wi = 5000; P.r.clear();
        for (size_t w = 0; w < TU.L.wst.size(); w++) { int L = EW[wi++].size(); if (L >= 2 && uu(rng) < 0.4) L++; P.L.wst[w] = P.r.size(); P.L.wlen[w] = L; for (int k = 0; k < L; k++) P.r.push_back(rng() % 29); }
        partB(P, "CALIBRATION: Emerson words (+0.4 fillers) in true English order"); }
    // solved plaintext sentences and their sums
    { auto S = sums(TP); std::printf("\n== Solved plaintext sentences (GP sum; * = prime)\n"); int k = 0; for (auto& g : groups(TP.L.sent)) { long s = 0; std::string t; for (int w : g) { s += S[w]; for (int j = 0; j < TP.L.wlen[w]; j++) t += LAT[TP.r[TP.L.wst[w] + j]]; t += ' '; }
            std::printf("  seg %2d %6ld%s %3zu w  %.90s\n", TP.L.seg[g[0]], s, isp(s) ? "*" : " ", g.size(), t.c_str()); k++; } }
    // English control (Emerson Essays, Gematria spelling), sentence = text between . ! ?
    { std::string path = "/home/justin/code/3301/data/ext/pg2944.body"; std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
        Text E; int sid = 0; for (size_t k = 0; k < std::min(EW.size(), endS.size()) && E.L.wst.size() < 12000; k++) { E.L.wst.push_back(E.r.size()); E.L.wlen.push_back(EW[k].size()); for (int x : EW[k]) E.r.push_back(x); E.L.sent.push_back(sid); E.L.line.push_back(E.L.wst.size() / 10); E.L.page.push_back(E.L.wst.size() / 60); E.L.seg.push_back(E.L.wst.size() / 3000); if (endS[k]) sid++; }
        partA("ENGLISH control: Emerson Essays, first 12,000 words", E, 300, E.L.seg); } }
