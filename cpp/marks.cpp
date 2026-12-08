// Where do the sentence marks come from? (attempts MARK1). Sentence = words up to a '.', paragraph or segment mark (transcription).
//  (1) Sentence lengths: log-likelihood per sentence of the unsolved lengths under (a) marks dropped at random word breaks (geometric with
//      the same mean) and (b) the empirical sentence-length distributions of English books with similar means (smoothed); the solved LP
//      too. Also the share of sentences of <= 2 / <= 5 words.
//  (2) Runes next to a mark: last rune before it and first rune after it vs all word-final / word-initial runes (chi-square, perm p);
//      doublets across marks vs across ordinary word breaks.
//  (3) Layout: share of marks at a line end / line start vs the share of word breaks there; marks at page ends.
//  (4) Regularity: mark positions mod n (n = 2..60) counted in runes and in words from the segment start (max chi-square vs shuffles).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(77);
static std::vector<double> bookLens(const std::string& path, bool semi) { std::string t = read_file(path); size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::vector<double> L; int w = 0, tot = 0; std::string cur, last;
    for (size_t i = st; i < en; i++) { char c = t[i]; if (std::isalpha((unsigned char)c)) { cur += std::tolower((unsigned char)c); continue; } if (!cur.empty()) { w++; tot++; last = cur; cur.clear(); } bool end = c == '.' || c == '!' || c == '?' || (semi && (c == ';' || c == ':')); if (end && w > 0 && !(c == '.' && (last == "mr" || last == "mrs" || last == "dr" || last == "st"))) { if (tot > 2000) L.push_back(w); w = 0; } } return L; }
static double llEmp(const std::vector<double>& x, const std::vector<double>& ref) { std::map<int, double> c; for (double r : ref) c[(int)r]++; double n = ref.size(), ll = 0; for (double v : x) { // smoothed: pool +-1 neighbours, add-0.5
        double k = 0; for (int d = -1; d <= 1; d++) k += c.count((int)v + d) ? c[(int)v + d] : 0; ll += std::log((k + 0.5) / (3 * n + 0.5 * 300) ); } return ll / x.size(); }
static double llGeo(const std::vector<double>& x, double mean) { double p = 1 / mean, ll = 0; for (double v : x) ll += std::log(p) + (v - 1) * std::log(1 - p); return ll / x.size(); }
int main() { Corpus C(TR); struct W { int seg, len, line, page; bool fin; int first, last, runeStart; }; std::vector<W> ws;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { ws.push_back({s, i - st, C.line[st], C.page[st], i == b || C.clause[i] != C.clause[i - 1], C.runes[st], C.runes[i - 1], st - a}); st = i; } }
    std::vector<double> U; { int w = 0; for (auto& x : ws) { w++; if (x.fin) { U.push_back(w); w = 0; } } } double mu = 0; for (double v : U) mu += v; mu /= U.size();
    std::vector<double> S; { int w = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) w++; if (i + 1 == b || C.clause[i + 1] != C.clause[i]) { S.push_back(w); w = 0; } } } }
    // (1)
    std::printf("(1) sentence lengths: mean log-likelihood per sentence (higher = better fit); unsolved n %zu, mean %.1f\n", U.size(), mu);
    auto share = [](const std::vector<double>& v, double t) { double c = 0; for (double x : v) c += x <= t; return 100 * c / v.size(); };
    std::printf("  random marks (geometric, mean %.1f): LL %.3f   [<=2 words: model %.1f%%, <=5: %.1f%%]\n", mu, llGeo(U, mu), 100 * (1 - std::pow(1 - 1 / mu, 2)), 100 * (1 - std::pow(1 - 1 / mu, 5)));
    std::printf("  unsolved observed: <=2 words %.1f%%, <=5 %.1f%%\n", share(U, 2), share(U, 5));
    struct B { const char* f; const char* nm; bool semi; }; std::vector<B> books = {{"pg1998.body", "Zarathustra", false}, {"pg131.body", "Pilgrim's Progress", false}, {"pg58585.body", "The Prophet", false}, {"meditations.txt", "Meditations (. ! ? ; :)", true}, {"pg2944.body", "Emerson (. ! ? ; :)", true}, {"pg2383.body", "Canterbury (. ! ? ; :)", true}, {"pg1004.body", "Divine Comedy (. ! ? ; :)", true}, {"meditations.txt", "Meditations", false}, {"pg2944.body", "Emerson", false}};
    // calibration: how well does a random 167-sentence sample of each book fit the geometric vs its own book (held-out halves)?
    for (auto& b : books) { std::string p = std::string(std::string(b.f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + b.f; auto L = bookLens(p, b.semi); double m = 0; for (double v : L) m += v; m /= L.size();
        // held-out: book sentences 167 drawn from the second half, reference = first half
        std::vector<double> ref(L.begin(), L.begin() + L.size() / 2), test; double llE = 0, llG = 0; int R = 50; for (int r = 0; r < R; r++) { test.clear(); for (int k = 0; k < (int)U.size(); k++) test.push_back(L[L.size() / 2 + rng() % (L.size() / 2)]); double tm = 0; for (double v : test) tm += v; tm /= test.size(); llE += llEmp(test, ref) / R; llG += llGeo(test, tm) / R; }
        std::printf("  %-28s mean %5.1f, <=2 %4.1f%% | unsolved LL under this book %.3f (vs geometric %+.3f) | book's own held-out sample: LL book %.3f vs geometric %.3f (%+.3f)\n", b.nm, m, share(L, 2), llEmp(U, L), llEmp(U, L) - llGeo(U, mu), llE, llG, llE - llG); }
    { double sm = 0; for (double v : S) sm += v; sm /= S.size(); std::printf("  solved LP: mean %.1f, <=2 %.1f%%, LL own geometric %.3f\n", sm, share(S, 2), llGeo(S, sm)); }
    // (2) runes next to marks
    auto chi = [](const std::vector<int>& sub, const std::vector<int>& all) { double h[29] = {0}, g[29] = {0}; for (int x : sub) h[x]++; for (int x : all) g[x]++; double c = 0; for (int r = 0; r < 29; r++) { double e = g[r] / all.size() * sub.size(); c += (h[r] - e) * (h[r] - e) / e; } return c; };
    std::vector<int> lastM, lastAll, firstM, firstAll; for (size_t k = 0; k < ws.size(); k++) { lastAll.push_back(ws[k].last); if (ws[k].fin) lastM.push_back(ws[k].last); if (k) { firstAll.push_back(ws[k].first); if (ws[k - 1].fin) firstM.push_back(ws[k].first); } }
    auto permp = [&](const std::vector<int>& all, size_t n, double obs) { int ge = 0; auto v = all; for (int t = 0; t < 5000; t++) { std::shuffle(v.begin(), v.end(), rng); std::vector<int> sub(v.begin(), v.begin() + n); ge += chi(sub, all) >= obs; } return (ge + 1.0) / 5001; };
    double c1 = chi(lastM, lastAll), c2 = chi(firstM, firstAll); std::printf("\n(2) last rune before a mark: chi2 %.1f (perm p %.3f); first rune after a mark: chi2 %.1f (p %.3f)\n", c1, permp(lastAll, lastM.size(), c1), c2, permp(firstAll, firstM.size(), c2));
    double dm = 0, nm = 0, dw = 0, nw = 0; for (size_t k = 0; k + 1 < ws.size(); k++) { if (ws[k].seg != ws[k + 1].seg) continue; bool d = ws[k].last == ws[k + 1].first; if (ws[k].fin) { dm += d; nm++; } else { dw += d; nw++; } } std::printf("    doublets across marks %.0f / %.0f = %.4f; across plain word breaks %.0f / %.0f = %.4f\n", dm, nm, dm / nm, dw, nw, dw / nw);
    // (3) layout
    double mLineEnd = 0, bLineEnd = 0, nMarks = 0, nB = 0, mPageEnd = 0, bPageEnd = 0; for (size_t k = 0; k + 1 < ws.size(); k++) { if (ws[k].seg != ws[k + 1].seg) continue; bool le = ws[k + 1].line != ws[k].line, pe = ws[k + 1].page != ws[k].page; if (ws[k].fin) { nMarks++; mLineEnd += le; mPageEnd += pe; } else { nB++; bLineEnd += le; bPageEnd += pe; } }
    std::printf("\n(3) marks followed by a line break: %.0f / %.0f = %.3f; plain word breaks: %.0f / %.0f = %.3f; page break after a mark %.0f (plain %.3f)\n", mLineEnd, nMarks, mLineEnd / nMarks, bLineEnd, nB, bLineEnd / nB, mPageEnd, bPageEnd / nB);
    // (4) regularity
    std::printf("\n(4) mark positions mod n from the segment start (max over n = 2..60 of chi2/df; perm by moving marks to random word breaks)\n");
    for (int unit = 0; unit < 2; unit++) { auto score = [&](const std::vector<char>& fin) { double best = 0; int bn = 0; for (int n = 2; n <= 60; n++) { std::vector<double> h(n, 0), g(n, 0); int wi = 0, prevSeg = -1; for (size_t k = 0; k < ws.size(); k++) { if (ws[k].seg != prevSeg) { wi = 0; prevSeg = ws[k].seg; } int pos = unit ? wi + 1 : ws[k].runeStart + ws[k].len; g[pos % n]++; if (fin[k]) h[pos % n]++; wi++; } double tot = 0, gt = 0; for (int r = 0; r < n; r++) { tot += h[r]; gt += g[r]; } double c = 0; for (int r = 0; r < n; r++) { double e = g[r] / gt * tot; if (e > 0) c += (h[r] - e) * (h[r] - e) / e; } c /= (n - 1); if (c > best) { best = c; bn = n; } } return std::make_pair(best, bn); };
        std::vector<char> fin; for (auto& x : ws) fin.push_back(x.fin); auto [o, on] = score(fin); int ge = 0; for (int t = 0; t < 500; t++) { auto f = fin; std::shuffle(f.begin(), f.end(), rng); ge += score(f).first >= o; } std::printf("  counted in %s: max chi2/df %.2f at n = %d, perm p %.3f\n", unit ? "words" : "runes", o, on, (ge + 1.0) / 501); } }
// (appended, MARK1b) parity of the word count at each mark, per segment; also the parity of each sentence's length, and of words from
// the paragraph start
struct MARK1b { MARK1b() { Corpus C(TR); std::printf("\nMARK1b: marks by parity of the word index (1-based, from the segment start / paragraph start)\n");
    double tE = 0, tO = 0, bE = 0, bO = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int wi = 0, pw = 0, st = a; double e = 0, o = 0, pe = 0, po = 0, se = 0, so = 0, ln = 0; int prevPara = C.para[a];
        for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { wi++; if (C.para[st] != prevPara) { pw = 0; prevPara = C.para[st]; } pw++; ln++; bool fin = i == b || C.clause[i] != C.clause[i - 1]; if (fin) { (wi % 2 ? o : e)++; (pw % 2 ? po : pe)++; ((int)ln % 2 ? so : se)++; ln = 0; } (wi % 2 ? bO : bE)++; st = i; }
        tE += e; tO += o; std::printf("  seg %2d: marks after an even word %2.0f, odd %2.0f | from paragraph start even %2.0f odd %2.0f | sentence length even %2.0f odd %2.0f\n", s, e, o, pe, po, se, so); }
    double n = tE + tO, p = bE / (bE + bO); std::printf("  total even %.0f odd %.0f (all words: even share %.3f); binomial z %+.2f\n", tE, tO, p, (tE - n * p) / std::sqrt(n * p * (1 - p))); } } mark1b_run;
