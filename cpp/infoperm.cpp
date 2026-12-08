// Tests of the "word permutation, then keystream" model (attempts PERM1-3).
//  PERM1  word-length model: can plaintext word lengths (English; Cicada's solved prose) plus fillers reproduce the unsolved word-length
//         histogram? Models: none; +1 per word with prob p; +1 per word of >= 2 runes; Binomial(L, r) (each rune followed by a filler);
//         Poisson(lambda); +1 / +2 with (p1, p2); geometric lengths (breaks unrelated to words). Grid fit by G; parametric bootstrap p
//         (refit each replicate).
//  PERM2  key-blind search for the word order: each candidate rule reorders the unsolved words (punctuation left at its word positions);
//         score = English signatures restored: word before "." longer, first word shorter, negative neighbour-length correlation.
//         z against the same rule applied after a random shuffle of the words within each segment (so rules that couple order to value
//         or length get their own baseline). Every rule is tried in both directions (o and o^-1). Power: a planted English text with real
//         sentence marks, permuted by known rules, 0.4 fillers per word.
//  PERM3  where the lag-5 / lag-6 echoes sit: inside a word / across one break / across more; by start position in the word and word
//         length (are they at word ends, as fillers made from earlier runes would be?); across word boundaries in the best PERM2 orders.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <array>
#include <unordered_map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(1033);
static std::uniform_real_distribution<double> U01(0, 1);
const int CAP = 15;  // length bins 1..CAP (CAP = CAP or longer)
using Hist = std::vector<double>;
// ---------------------------------------------------------------- PERM1
static Hist addK(const Hist& src, const std::function<double(int L, int k)>& pk, int K) { Hist o(CAP + 1, 0); for (int L = 1; L <= CAP + 10 && L < (int)src.size(); L++) for (int k = 0; k <= K; k++) o[std::min(CAP, L + k)] += src[L] * pk(L, k); return o; }
static double G(const Hist& obs, const Hist& p, double n) { double g = 0, cE = 0, cO = 0; for (int L = 1; L <= CAP; L++) { cE += p[L] * n; cO += obs[L]; if (cE >= 5 || L == CAP) { if (cO > 0) g += 2 * cO * std::log(cO / std::max(cE, 1e-9)); g += 2 * (cE - cO); cE = cO = 0; } } return g; }
struct Model { std::string name; std::vector<Hist> grid; std::vector<std::string> par; };
static Model makeModel(const std::string& nm, const Hist& src) { Model m; m.name = nm; auto binom = [](int n, int k, double r) { double c = 1; for (int i = 0; i < k; i++) c = c * (n - i) / (i + 1); return c * std::pow(r, k) * std::pow(1 - r, n - k); };
    char b[64];
    if (nm == "none") { m.grid.push_back(addK(src, [](int, int k) { return k == 0 ? 1.0 : 0.0; }, 0)); m.par.push_back("-"); }
    if (nm == "+1 per word (p)") for (int i = 0; i <= 100; i++) { double p = i / 100.0; m.grid.push_back(addK(src, [p](int, int k) { return k ? p : 1 - p; }, 1)); std::snprintf(b, 64, "p=%.2f", p); m.par.push_back(b); }
    if (nm == "+1 per word of >=2 runes (p)") for (int i = 0; i <= 100; i++) { double p = i / 100.0; m.grid.push_back(addK(src, [p](int L, int k) { double q = L >= 2 ? p : 0; return k ? q : 1 - q; }, 1)); std::snprintf(b, 64, "p=%.2f", p); m.par.push_back(b); }
    if (nm == "Binomial(L, r) per rune") for (int i = 0; i <= 100; i++) { double r = i / 200.0; m.grid.push_back(addK(src, [r, binom](int L, int k) { return k <= L ? binom(L, k, r) : 0.0; }, 12)); std::snprintf(b, 64, "r=%.3f", r); m.par.push_back(b); }
    if (nm == "Poisson(lambda)") for (int i = 0; i <= 100; i++) { double l = i / 100.0; m.grid.push_back(addK(src, [l](int, int k) { return std::exp(-l) * std::pow(l, k) / std::tgamma(k + 1); }, 8)); std::snprintf(b, 64, "lambda=%.2f", l); m.par.push_back(b); }
    if (nm == "+1/+2 (p1, p2)") for (int i = 0; i <= 50; i++) for (int j = 0; i + j <= 50; j++) { double p1 = i / 50.0, p2 = j / 50.0; m.grid.push_back(addK(src, [p1, p2](int, int k) { return k == 0 ? 1 - p1 - p2 : k == 1 ? p1 : p2; }, 2)); std::snprintf(b, 64, "p1=%.2f p2=%.2f", p1, p2); m.par.push_back(b); }
    if (nm == "geometric (random breaks)") for (int i = 1; i <= 100; i++) { double q = i / 200.0 + 0.05; Hist h(CAP + 1, 0); for (int L = 1; L <= 60; L++) h[std::min(CAP, L)] += q * std::pow(1 - q, L - 1); m.grid.push_back(h); std::snprintf(b, 64, "break p=%.3f", q); m.par.push_back(b); }
    return m; }
static std::pair<int, double> fit(const Model& m, const Hist& obs, double n) { int bi = 0; double bg = 1e300; for (size_t i = 0; i < m.grid.size(); i++) { double g = G(obs, m.grid[i], n); if (g < bg) { bg = g; bi = i; } } return {bi, bg}; }
static void perm1(const Corpus& C) {
    std::printf("==== PERM1: word-length model (unsolved histogram vs plaintext lengths + fillers)\n");
    Hist obs(CAP + 1, 0); double n = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { obs[std::min(CAP, i - st)]++; n++; st = i; } }
    auto histOf = [](const std::vector<std::vector<int>>& W) { Hist h(40, 0); for (auto& w : W) h[std::min<int>(w.size(), 39)]++; double t = std::accumulate(h.begin(), h.end(), 0.0); for (auto& x : h) x /= t; return h; };
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::vector<std::vector<int>> EWs(EW.begin() + 2000, EW.end());
    std::vector<std::string> ext; for (const char* id : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) ext.push_back(std::string("/home/justin/code/3301/data/ext/") + id + ".body"); auto EX = english_words(ext);
    std::vector<std::vector<int>> SL; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { SL.push_back(std::vector<int>(i - st)); st = i; } }
    std::vector<std::pair<std::string, Hist>> srcs = {{"English Walden", histOf(EWs)}, {"English 12 books", histOf(EX)}, {"Cicada solved prose (743 words)", histOf(SL)}};
    std::printf("length:        "); for (int L = 1; L <= CAP; L++) std::printf(" %5d", L); std::printf("   mean\nunsolved %%:    "); double mu = 0; for (int L = 1; L <= CAP; L++) { std::printf(" %5.1f", 100 * obs[L] / n); mu += L * obs[L] / n; } std::printf("   %.2f (n %.0f)\n", mu, n);
    for (auto& [nm, h] : srcs) { std::printf("%-15.15s", nm.c_str()); double m = 0; for (int L = 1; L <= CAP; L++) { double x = L < CAP ? h[L] : std::accumulate(h.begin() + CAP, h.end(), 0.0); std::printf(" %5.1f", 100 * x); m += L * h[L]; } for (int L = CAP + 1; L < 40; L++) m += L * h[L]; std::printf("   %.2f\n", m); }
    for (auto& [snm, src] : srcs) { std::printf("\n-- source: %s\n", snm.c_str());
        for (std::string mn : {"none", "+1 per word (p)", "+1 per word of >=2 runes (p)", "Binomial(L, r) per rune", "Poisson(lambda)", "+1/+2 (p1, p2)", "geometric (random breaks)"}) { Model m = makeModel(mn, mn == "geometric (random breaks)" ? Hist(40, 0) : src); auto [bi, bg] = fit(m, obs, n);
            // parametric bootstrap with refit
            int ge = 0; const int NB = 300; std::discrete_distribution<int> dd(m.grid[bi].begin(), m.grid[bi].end()); for (int t = 0; t < NB; t++) { Hist h(CAP + 1, 0); for (int k = 0; k < n; k++) h[dd(rng)]++; ge += fit(m, h, n).second >= bg; }
            std::printf("  %-30s best %-16s G %7.1f  bootstrap p %.3f\n", mn.c_str(), m.par[bi].c_str(), bg, (ge + 1.0) / (NB + 1));
            if (mn == "+1/+2 (p1, p2)" || mn == "Binomial(L, r) per rune") { std::printf("      fitted %%: "); for (int L = 1; L <= CAP; L++) std::printf(" %5.1f", 100 * m.grid[bi][L]); std::printf("\n      obs-fit (z):"); for (int L = 1; L <= CAP; L++) { double e = m.grid[bi][L] * n; std::printf(" %+5.1f", e > 0 ? (obs[L] - e) / std::sqrt(e) : 0.0); } std::printf("\n"); } }
        if (snm == "English 12 books") break; }
    std::printf("\n-- calibration: each book (2,926 words, +1 per word with p 0.40) fitted by \x27+1 per word\x27 from the Walden source and from the 12-book pool (minus that book)\n");
    for (size_t b = 0; b < ext.size(); b++) { auto W = english_words({ext[b]}); if (W.size() < 8000) continue; Hist h(CAP + 1, 0); for (int k = 0; k < n; k++) { int L = W[5000 + k].size() + (U01(rng) < 0.40); h[std::min(CAP, L)]++; } std::vector<std::string> rest; for (size_t c = 0; c < ext.size(); c++) if (c != b) rest.push_back(ext[c]); Hist pool = histOf(english_words(rest));
        Model m1 = makeModel("+1 per word (p)", srcs[0].second), m2 = makeModel("+1 per word (p)", pool); auto f1 = fit(m1, h, n), f2 = fit(m2, h, n); std::printf("  %-12s  Walden source: %s G %6.1f   pool source: %s G %6.1f\n", ext[b].substr(ext[b].rfind('/') + 1).c_str(), m1.par[f1.first].c_str(), f1.second, m2.par[f2.first].c_str(), f2.second); } // the solved-prose source is too small to fit 2-parameter models reliably; Walden + 12 books suffice
    std::fflush(stdout); }
// ---------------------------------------------------------------- PERM2
struct WText { std::vector<int> len, seg, cl, para, page; std::vector<long> val; std::vector<std::vector<int>> runes; std::vector<char> fin; };  // fin[k]: a clause mark follows word position k
using Order = std::vector<int>;  // order[k] = index of the word placed at position k
struct Rule { std::string name; std::function<Order(const WText&)> f; };
static Order invert(const Order& o) { Order r(o.size()); for (size_t k = 0; k < o.size(); k++) r[o[k]] = k; return r; }
// apply a local generator g(n, idx-list) -> local order, unit by unit
static Order byUnit(const WText& T, const std::vector<int>& unit, const std::function<Order(const std::vector<int>&)>& g, bool inv) { Order out; size_t i = 0; while (i < unit.size()) { size_t j = i; while (j < unit.size() && unit[j] == unit[i]) j++; std::vector<int> idx; for (size_t k = i; k < j; k++) idx.push_back(k); Order lo = g(idx); if (inv) lo = invert(lo); for (int x : lo) out.push_back(idx[x]); i = j; } return out; }
static Order columnar(int n, int w) { Order o; for (int c = 0; c < w; c++) for (int r = c; r < n; r += w) o.push_back(r); return o; }
static Order rail(int n, int d) { std::vector<Order> rows(d); int r = 0, dir = 1; for (int i = 0; i < n; i++) { rows[r].push_back(i); if (d > 1) { if (r == 0) dir = 1; else if (r == d - 1) dir = -1; r += dir; } } Order o; for (auto& x : rows) o.insert(o.end(), x.begin(), x.end()); return o; }
static Order josephus(int n, const std::function<int(int)>& step) { Order rem(n), o; std::iota(rem.begin(), rem.end(), 0); size_t p = 0; while (!rem.empty()) { p = (p + step(rem.size())) % rem.size(); o.push_back(rem[p]); rem.erase(rem.begin() + p); } return o; }
struct Sig { double dfin, dini, r1; };
static Sig signature(const WText& T, const Order& o) { double sf = 0, nf = 0, si = 0, ni = 0, so = 0, no = 0; size_t n = o.size(); for (size_t k = 0; k < n; k++) { int L = T.len[o[k]]; bool ini = k == 0 || T.fin[k - 1], f = T.fin[k]; if (f) { sf += L; nf++; } if (ini) { si += L; ni++; } if (!f && !ini) { so += L; no++; } }
    double m = 0; for (int x : T.len) m += x; m /= n; double c = 0, v = 0, np = 0; for (size_t k = 0; k + 1 < n; k++) { if (T.seg[k] != T.seg[k + 1]) continue; c += (T.len[o[k]] - m) * (T.len[o[k + 1]] - m); np++; } for (int x : T.len) v += (x - m) * (x - m); v /= n;
    return {sf / nf - so / no, si / ni - so / no, c / np / v}; }
static std::vector<Rule> rules() { std::vector<Rule> R; auto add = [&](std::string nm, std::function<Order(const WText&)> f) { R.push_back({nm, f}); };
    add("identity", [](const WText& T) { Order o(T.len.size()); std::iota(o.begin(), o.end(), 0); return o; });
    for (int inv = 0; inv < 2; inv++) { std::string sfx = inv ? " [inv]" : "";
        for (auto [un, sel] : std::vector<std::pair<std::string, int>>{{"clause", 0}, {"para", 1}, {"segment", 2}, {"page", 3}}) { auto U = [sel](const WText& T) -> const std::vector<int>& { return sel == 0 ? T.cl : sel == 1 ? T.para : sel == 2 ? T.seg : T.page; };
            if (!inv) add("reverse in " + un, [=](const WText& T) { return byUnit(T, U(T), [](const std::vector<int>& id) { Order o(id.size()); std::iota(o.rbegin(), o.rend(), 0); return o; }, false); });
            for (int k = 1; k <= 3; k++) if (sel <= 1) add("rotate " + std::to_string(k) + " in " + un + sfx, [=](const WText& T) { return byUnit(T, U(T), [k](const std::vector<int>& id) { int n = id.size(); Order o(n); for (int i = 0; i < n; i++) o[i] = (i + k) % n; return o; }, inv); });
            if (!inv && sel == 0) add("swap pairs in clause", [=](const WText& T) { return byUnit(T, U(T), [](const std::vector<int>& id) { int n = id.size(); Order o(n); for (int i = 0; i < n; i++) o[i] = (i ^ 1) < n ? (i ^ 1) : i; return o; }, false); });
            if (sel >= 1) for (int w = 2; w <= 12; w++) add("columnar w" + std::to_string(w) + " in " + un + sfx, [=](const WText& T) { return byUnit(T, U(T), [w](const std::vector<int>& id) { return columnar(id.size(), w); }, inv); });
            if (sel >= 1) for (int d = 2; d <= 6; d++) add("rail " + std::to_string(d) + " in " + un + sfx, [=](const WText& T) { return byUnit(T, U(T), [d](const std::vector<int>& id) { return rail(id.size(), d); }, inv); });
            if (sel == 2) for (int s = 2; s <= 13; s++) add("decimate/josephus step " + std::to_string(s) + " in segment" + sfx, [=](const WText& T) { return byUnit(T, U(T), [s](const std::vector<int>& id) { return josephus(id.size(), [s](int) { return s - 1; }); }, inv); });
            if (sel <= 1) for (int dir = 0; dir < 2; dir++) add(std::string("sort by GP value ") + (dir ? "desc" : "asc") + " in " + un + sfx, [=](const WText& T) { return byUnit(T, U(T), [&T, dir](const std::vector<int>& id) { Order o(id.size()); std::iota(o.begin(), o.end(), 0); std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return dir ? T.val[id[a]] > T.val[id[b]] : T.val[id[a]] < T.val[id[b]]; }); return o; }, inv); });
            if (sel == 2 || sel == 1) add("value chain (Josephus step = word value) in " + un + sfx, [=](const WText& T) { return byUnit(T, U(T), [&T](const std::vector<int>& id) { Order rem(id.size()), o; std::iota(rem.begin(), rem.end(), 0); size_t p = 0; while (!rem.empty()) { long v = T.val[id[rem[p]]]; o.push_back(rem[p]); rem.erase(rem.begin() + p); if (rem.empty()) break; p = (p + v) % rem.size(); } return o; }, inv); }); } }
    for (int s = -6; s <= 6; s++) if (s) add("marks shifted " + std::string(s > 0 ? "+" : "") + std::to_string(s) + " words (rotate in segment)", [=](const WText& T) { return byUnit(T, T.seg, [s](const std::vector<int>& id) { int n = id.size(); Order o(n); for (int i = 0; i < n; i++) o[i] = ((i + s) % n + n) % n; return o; }, false); });
    return R; }
static WText shuffled(const WText& T) { std::vector<int> p(T.len.size()); std::iota(p.begin(), p.end(), 0); size_t i = 0; while (i < p.size()) { size_t j = i; while (j < p.size() && T.seg[j] == T.seg[i]) j++; std::shuffle(p.begin() + i, p.begin() + j, rng); i = j; } WText o = T; for (size_t k = 0; k < p.size(); k++) { o.len[k] = T.len[p[k]]; o.val[k] = T.val[p[k]]; o.runes[k] = T.runes[p[k]]; } return o; }
struct Scored { std::string name; Sig s; double zf, zi, zr, score; Order o; };
static std::vector<Scored> search(const WText& T, int NR, const char* title, int show) { auto R = rules(); std::vector<Scored> out; std::vector<WText> nulls; for (int r = 0; r < NR; r++) nulls.push_back(shuffled(T));
    for (auto& rule : R) { Order o = rule.f(T); Sig s = signature(T, o); double m[3] = {0}, q[3] = {0}; for (auto& N : nulls) { Sig x = signature(N, rule.f(N)); double v[3] = {x.dfin, x.dini, x.r1}; for (int k = 0; k < 3; k++) { m[k] += v[k] / NR; q[k] += v[k] * v[k] / NR; } } double v[3] = {s.dfin, s.dini, s.r1}, z[3]; for (int k = 0; k < 3; k++) z[k] = (v[k] - m[k]) / std::sqrt(std::max(1e-12, q[k] - m[k] * m[k]));
        out.push_back({rule.name, s, z[0], z[1], z[2], (z[0] - z[1] - z[2]) / std::sqrt(3.0), o}); }
    std::vector<Scored> srt = out; std::sort(srt.begin(), srt.end(), [](auto& a, auto& b) { return a.score > b.score; });
    std::printf("\n-- %s: %zu rules; score = (z_final - z_initial - z_r1)/sqrt3 (English direction positive)\n", title, R.size()); auto pr = [](const Scored& x) { std::printf("    %-58s score %+5.1f | final-other %+.2f (z %+.1f) initial-other %+.2f (z %+.1f) r1 %+.3f (z %+.1f)\n", x.name.c_str(), x.score, x.s.dfin, x.zf, x.s.dini, x.zi, x.s.r1, x.zr); };
    for (auto& x : out) if (x.name == "identity") { std::printf("  identity:\n"); pr(x); } std::printf("  top %d:\n", show); for (int k = 0; k < show && k < (int)srt.size(); k++) pr(srt[k]);
    int n3 = 0; for (auto& x : out) n3 += x.score > 3; std::printf("  rules with score > 3: %d of %zu\n", n3, out.size()); std::fflush(stdout); return srt; }
static WText fromCorpus(const Corpus& C) { WText T; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { std::vector<int> w(C.runes.begin() + st, C.runes.begin() + i); long v = 0; for (int r : w) v += GP[r]; T.len.push_back(w.size()); T.val.push_back(v); T.runes.push_back(w); T.seg.push_back(s); T.cl.push_back(C.clause[st]); T.para.push_back(C.para[st]); T.page.push_back(C.page[st]); T.fin.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; } } return T; }
// English plant with real sentence marks, the unsolved segment/paragraph word counts, rune lengths; permuted by a known rule, then fillers
static WText englishPlant(const WText& U, const Rule* scramble) { std::string t = read_file("/home/justin/code/3301/data/english/walden.txt"); auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"});
    std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st0 = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en0 = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st0; i <= en0; i++) { char c = i < en0 ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
    WText P = U; size_t off = 20000, n = U.len.size(); int cl = 0; for (size_t k = 0; k < n; k++) { auto& w = EW[off + k]; P.runes[k] = w; P.len[k] = w.size(); long v = 0; for (int r : w) v += GP[r]; P.val[k] = v; P.fin[k] = endS[off + k] || k + 1 == n || U.seg[k + 1] != U.seg[k]; P.cl[k] = cl; if (P.fin[k]) cl++; }
    // paragraphs: keep the unsolved paragraph ids (unit sizes only matter for para rules)
    if (scramble) { Order o = scramble->f(P); WText Q = P; for (size_t k = 0; k < n; k++) { Q.len[k] = P.len[o[k]]; Q.val[k] = P.val[o[k]]; Q.runes[k] = P.runes[o[k]]; } P = Q; }  // marks stay at their positions; words move
    for (size_t k = 0; k < n; k++) if (P.len[k] >= 2 && U01(rng) < 0.4) { P.len[k]++; P.runes[k].push_back(rng() % 29); } return P; }
// ---------------------------------------------------------------- PERM3
static void echoes(const std::vector<int>& r, const std::vector<int>& w, const char* title) {  // w: word id per rune
    std::printf("\n-- %s\n", title); for (int lag : {5, 6}) { auto hit = [&](size_t i) { return lag == 5 ? r[i] == r[i + lag] : r[i + lag] == ((24 - 2 * r[i]) % 29 + 29) % 29; };
        double h[3] = {0}, n[3] = {0}; for (size_t i = 0; i + lag < r.size(); i++) { int nb = 0; for (int k = 0; k < lag; k++) nb += w[i + k + 1] != w[i + k]; int c = std::min(nb, 2); h[c] += hit(i); n[c]++; }
        std::printf("  lag %d (%s): ", lag, lag == 5 ? "c[i+5] = c[i]" : "c[i+6] = 24 - 2c[i]"); const char* nm[3] = {"inside a word", "across 1 break", "across >= 2 breaks"}; for (int c = 0; c < 3; c++) { double e = n[c] / 29; std::printf(" %s %.0f/%.0f = %.4f (z %+.1f);", nm[c], h[c], n[c], h[c] / n[c], (h[c] - e) / std::sqrt(e * 28 / 29)); } std::printf("  (chance 1/29 = 0.0345)\n"); } }
static void echoTables(const Corpus& C) { std::vector<int> r, w; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { r.push_back(C.runes[i]); w.push_back(C.word[i]); } }
    echoes(r, w, "PERM3a: echoes by whether the pair crosses word breaks (cipher order)");
    for (int lag : {5, 6}) { std::printf("\n-- PERM3b: lag-%d echo rate inside words by word length (rows) and start position i of the pair (cols; i, i+%d); cell = hits/pairs, z\n", lag, lag);
        std::map<int, std::map<int, std::pair<double, double>>> T; std::map<int, std::pair<double, double>> byEnd; size_t st = 0; for (size_t i = 1; i <= r.size(); i++) if (i == r.size() || w[i] != w[i - 1]) { int L = i - st; for (int p = 0; p + lag < L; p++) { size_t a = st + p; bool h = lag == 5 ? r[a] == r[a + lag] : r[a + lag] == ((24 - 2 * r[a]) % 29 + 29) % 29; T[std::min(L, 12)][p].first += h; T[std::min(L, 12)][p].second++; int fromEnd = L - 1 - (p + lag); byEnd[fromEnd].first += h; byEnd[fromEnd].second++; } st = i; }
        for (auto& [L, row] : T) { double H = 0, N = 0; for (auto& [p, c] : row) { H += c.first; N += c.second; } std::printf("  L=%2d%s total %3.0f/%5.0f z %+4.1f |", L, L == 12 ? "+" : " ", H, N, (H - N / 29) / std::sqrt(N / 29 * 28 / 29)); for (auto& [p, c] : row) std::printf(" i%d %2.0f/%4.0f(%+.1f)", p, c.first, c.second, (c.first - c.second / 29) / std::sqrt(c.second / 29 * 28 / 29)); std::printf("\n"); }
        std::printf("  by distance of the later rune from the word end:"); for (auto& [d, c] : byEnd) if (d <= 6) std::printf("  %d: %.0f/%.0f (z %+.1f)", d, c.first, c.second, (c.first - c.second / 29) / std::sqrt(c.second / 29 * 28 / 29)); std::printf("\n"); } }
static void perm4(); static void perm4diag(); static void perm4one();
int main() { Corpus C(TR); if (getenv("PERM4_ONLY")) { perm4(); return 0; } if (getenv("PERM4_DIAG")) { perm4diag(); return 0; } if (getenv("PERM4_ONE")) { perm4one(); return 0; } perm1(C);
    std::printf("\n==== PERM2: key-blind search for the word order\n"); WText U = fromCorpus(C); auto R = rules();
    auto find = [&](const std::string& nm) -> const Rule* { for (auto& r : R) if (r.name == nm) return &r; return nullptr; };
    // power: plants scrambled by known rules (scrambling with rule X; the search should find X [inv] or its equivalent)
    search(englishPlant(U, nullptr), 100, "POWER plant: English in order (marks real), fillers 0.4", 3);
    search(englishPlant(U, find("columnar w7 in segment")), 100, "POWER plant: English scrambled by 'columnar w7 in segment'", 3);
    search(englishPlant(U, find("rotate 1 in clause")), 100, "POWER plant: English scrambled by 'rotate 1 in clause'", 3);
    search(englishPlant(U, find("sort by GP value asc in clause")), 100, "POWER plant: English scrambled by 'sort by GP value asc in clause' (not invertible from cipher values)", 3);
    { WText P = englishPlant(U, nullptr); WText S = shuffled(P); for (size_t k = 0; k < S.len.size(); k++) S.fin[k] = P.fin[k]; search(S, 100, "POWER plant: English words shuffled at random in segment (no rule can undo)", 3); }
    auto best = search(U, 200, "UNSOLVED", 15);
    std::printf("\n==== PERM3: echoes\n"); echoTables(C);
    for (int k = 0; k < 3; k++) { std::vector<int> r, w; int id = 0; for (int x : best[k].o) { for (int y : U.runes[x]) { r.push_back(y); w.push_back(id); } id++; } echoes(r, w, ("PERM3c: echoes after reordering by '" + best[k].name + "'").c_str()); } }
// ---------------------------------------------------------------- PERM4 (appended)
// Key-structure tests after each candidate un-permutation. If a structured keystream (periodic, Vigenere-like) was applied BEFORE a word
// permutation, it shows only in the correct un-permuted order; if applied AFTER, it shows in the cipher order (identity). Stats on the rune
// stream rebuilt in the candidate order: (a) periodicity: max over p = 2..200 of z_p, z_p from coincident pairs in the p columns;
// (b) adaptive order-2 KT code length (bits/rune); (c) summed mutual information at lags 1..20. Each against 20 nulls (doublet-rule random
// runes in the same layout, reordered by the same rule). Plants: English + 0.4 fillers, words scrambled by 'columnar w7 in segment', with a
// period-37 or period-500 key (or a flat key) applied before / after the scramble.
struct KS { double maxz, code, mi; int bestp; };
static KS keystats(const std::vector<int>& r) { KS s{-1e9, 0, 0, 0}; size_t n = r.size();
    for (int p = 2; p <= 200; p++) { double C = 0, E = 0; for (int c = 0; c < p; c++) { int h[29] = {0}; double m = 0; for (size_t i = c; i < n; i += p) { h[r[i]]++; m++; } for (int x : h) C += x * (x - 1) / 2.0; E += m * (m - 1) / 2 / 29; } double z = (C - E) / std::sqrt(E * 28 / 29); if (z > s.maxz) { s.maxz = z; s.bestp = p; } }
    { std::unordered_map<int, std::array<float, 30>> t; double L = 0; for (size_t i = 0; i < n; i++) { int ctx = (i >= 1 ? r[i - 1] : 29) * 30 + (i >= 2 ? r[i - 2] : 29); auto& e = t[ctx]; double p = (e[r[i]] + 0.5) / (e[29] + 14.5); L -= std::log2(p); e[r[i]]++; e[29]++; } s.code = L / n; }
    for (int d = 1; d <= 20; d++) { static double c[29][29]; double a[29] = {0}, b[29] = {0}, m = 0; std::fill(&c[0][0], &c[0][0] + 29 * 29, 0); for (size_t i = 0; i + d < n; i++) { c[r[i]][r[i + d]]++; a[r[i]]++; b[r[i + d]]++; m++; } for (int x = 0; x < 29; x++) for (int y = 0; y < 29; y++) if (c[x][y] > 0) s.mi += c[x][y] / m * std::log2(c[x][y] * m / (a[x] * b[y])); }
    return s; }
static std::vector<int> streamOf(const WText& T, const Order& o) { std::vector<int> r; for (int x : o) r.insert(r.end(), T.runes[x].begin(), T.runes[x].end()); return r; }
static WText nullRunes(const WText& T) { WText o = T; int prev = -1; for (size_t k = 0; k < o.runes.size(); k++) { long v = 0; for (auto& x : o.runes[k]) { x = rng() % 29; if (x == prev && U01(rng) < 0.81) x = rng() % 29; prev = x; v += GP[x]; } o.val[k] = v; } return o; }
static void keySearch(const WText& T, const char* title, int show) { auto R = rules(); struct Res { std::string nm; KS s; double zp, zc, zm; }; std::vector<Res> out; std::vector<WText> nulls; for (int k = 0; k < 20; k++) nulls.push_back(nullRunes(T));
    for (auto& rule : R) { Order o = rule.f(T); KS s = keystats(streamOf(T, o)); double m[3] = {0}, q[3] = {0}; for (auto& N : nulls) { KS x = keystats(streamOf(N, rule.f(N))); double v[3] = {x.maxz, x.code, x.mi}; for (int k = 0; k < 3; k++) { m[k] += v[k] / 20; q[k] += v[k] * v[k] / 20; } } double v[3] = {s.maxz, s.code, s.mi}, z[3]; for (int k = 0; k < 3; k++) z[k] = (v[k] - m[k]) / std::sqrt(std::max(1e-12, q[k] - m[k] * m[k])); out.push_back({rule.name, s, z[0], -z[1], z[2]}); }
    std::printf("\n-- %s (%zu rules; z > 0 = more structure than the null)\n", title, R.size()); auto pr = [](const Res& x) { std::printf("    %-58s periodic max z %5.1f at p=%3d (vs null %+5.1f) | code %.4f b/r (%+5.1f) | MI(1..20) %.4f (%+5.1f)\n", x.nm.c_str(), x.s.maxz, x.s.bestp, x.zp, x.s.code, x.zc, x.s.mi, x.zm); };
    for (auto& x : out) if (x.nm == "identity") { std::printf("  identity:\n"); pr(x); }
    for (int which = 0; which < 3; which++) { auto srt = out; std::sort(srt.begin(), srt.end(), [which](const Res& a, const Res& b) { double va = which == 0 ? a.zp : which == 1 ? a.zc : a.zm, vb = which == 0 ? b.zp : which == 1 ? b.zc : b.zm; return va > vb; }); std::printf("  top by %s:\n", which == 0 ? "periodicity" : which == 1 ? "compression" : "short-lag MI"); for (int k = 0; k < show; k++) pr(srt[k]); }
    std::fflush(stdout); }
static void perm4() { Corpus C(TR); WText U = fromCorpus(C); auto R = rules(); const Rule* scr = nullptr; for (auto& r : R) if (r.name == "columnar w7 in segment") scr = &r;
    std::printf("\n==== PERM4: key structure after each candidate un-permutation\n");
    auto key = [&](std::vector<int>& s, int period) { std::vector<int> K(period); for (auto& k : K) k = rng() % 29; for (size_t i = 0; i < s.size(); i++) s[i] = (s[i] + (period ? K[i % period] : (int)(rng() % 29))) % 29; };
    auto encWords = [&](WText& P, int period) { std::vector<int> s; for (auto& w : P.runes) s.insert(s.end(), w.begin(), w.end()); key(s, period); size_t k = 0; for (auto& w : P.runes) for (auto& x : w) x = s[k++]; };
    auto permute = [&](const WText& P) { Order o = scr->f(P); WText Q = P; for (size_t k = 0; k < o.size(); k++) { Q.runes[k] = P.runes[o[k]]; Q.len[k] = P.len[o[k]]; Q.val[k] = P.val[o[k]]; } return Q; };
    auto dbl = [&](WText& Q) { int prev = -1; for (auto& w : Q.runes) for (auto& x : w) { if (x == prev && U01(rng) < 0.81) { int y; do y = rng() % 29; while (y == prev); x = y; } prev = x; } for (size_t k = 0; k < Q.runes.size(); k++) { long v = 0; for (int x : Q.runes[k]) v += GP[x]; Q.val[k] = v; } };
    for (int period : {37, 500, 0}) { char t[160];
        { WText P = englishPlant(U, nullptr); encWords(P, period); WText Q = permute(P); dbl(Q); std::snprintf(t, sizeof t, "PLANT key BEFORE permutation: English, %s key, then words scrambled by columnar w7 in segment", period ? ("period-" + std::to_string(period)).c_str() : "flat random"); keySearch(Q, t, 3); }
        if (period == 37) { WText P = englishPlant(U, nullptr); WText Q = permute(P); encWords(Q, period); dbl(Q); keySearch(Q, "PLANT key AFTER permutation: English, words scrambled by columnar w7, then period-37 key", 3); } }
    keySearch(U, "UNSOLVED", 6); }
// PERM4b diagnostic: per-lag MI for 'sort by GP value desc/asc in para' vs nulls; and how many adjacent words (in that order) are identical
static void perm4diag() { Corpus C(TR); WText U = fromCorpus(C); auto R = rules(); for (auto& rule : R) { if (rule.name.rfind("sort by GP value", 0) != 0 || rule.name.find("para") == std::string::npos || rule.name.find("inv") != std::string::npos) continue;
    auto lagMI = [](const std::vector<int>& r, int d) { static double c[29][29]; double a[29] = {0}, b[29] = {0}, m = 0; std::fill(&c[0][0], &c[0][0] + 29 * 29, 0); for (size_t i = 0; i + d < r.size(); i++) { c[r[i]][r[i + d]]++; a[r[i]]++; b[r[i + d]]++; m++; } double s = 0; for (int x = 0; x < 29; x++) for (int y = 0; y < 29; y++) if (c[x][y] > 0) s += c[x][y] / m * std::log2(c[x][y] * m / (a[x] * b[y])); return s; };
    auto eqRate = [](const std::vector<int>& r, int d) { double h = 0; for (size_t i = 0; i + d < r.size(); i++) h += r[i] == r[i + d]; return h / (r.size() - d); };
    Order o = rule.f(U); auto s = streamOf(U, o); std::vector<double> m(21, 0), q(21, 0), me(21, 0), qe(21, 0); const int NR = 100; double dupN = 0; for (int t = 0; t < NR; t++) { WText N = nullRunes(U); auto x = streamOf(N, rule.f(N)); for (int d = 1; d <= 20; d++) { double v = lagMI(x, d), e = eqRate(x, d); m[d] += v / NR; q[d] += v * v / NR; me[d] += e / NR; qe[d] += e * e / NR; } Order on = rule.f(N); for (size_t k = 0; k + 1 < on.size(); k++) dupN += N.runes[on[k]] == N.runes[on[k + 1]]; }
    int dup = 0; for (size_t k = 0; k + 1 < o.size(); k++) dup += U.runes[o[k]] == U.runes[o[k + 1]];
    std::printf("\n%s: adjacent identical words %d (null mean %.2f)\n  lag:  MI z / equal-rune rate z\n", rule.name.c_str(), dup, dupN / NR);
    for (int d = 1; d <= 20; d++) { double v = lagMI(s, d), e = eqRate(s, d); std::printf("  d=%2d  MI z %+5.1f   eq %.4f z %+5.1f\n", d, (v - m[d]) / std::sqrt(q[d] - m[d] * m[d]), e, (e - me[d]) / std::sqrt(qe[d] - me[d] * me[d])); } } }
static void perm4one() { Corpus C(TR); WText U = fromCorpus(C); auto R = rules(); for (auto& rule : R) { if (rule.name != "columnar w12 in segment [inv]" && rule.name != "identity") continue; KS o = keystats(streamOf(U, rule.f(U))); int ge = 0, ge53 = 0; const int NR = 500; for (int t = 0; t < NR; t++) { WText N = nullRunes(U); auto s = streamOf(N, rule.f(N)); KS x = keystats(s); ge += x.maxz >= o.maxz; }
    // z at p = 53 only, and at multiples 106, 159
    auto s = streamOf(U, rule.f(U)); for (int p : {53, 106, 159, 26}) { double Cc = 0, E = 0; for (int c = 0; c < p; c++) { int h[29] = {0}; double m = 0; for (size_t i = c; i < s.size(); i += p) { h[s[i]]++; m++; } for (int x : h) Cc += x * (x - 1) / 2.0; E += m * (m - 1) / 2 / 29; } std::printf("  %s p=%d z %+.1f\n", rule.name.c_str(), p, (Cc - E) / std::sqrt(E * 28 / 29)); }
    std::printf("%s: max periodic z %.2f at p=%d; null P(max >= obs) = %.3f (500 nulls); x162 rules -> look-elsewhere %.2f\n", rule.name.c_str(), o.maxz, o.bestp, (ge + 1.0) / (NR + 1), std::min(1.0, 162 * (ge + 1.0) / (NR + 1))); } }
