// Can fillers hide the English word-order signatures? (attempts FSIG1). Signatures: sentence-final word longer than other words (z vs the
// same marks re-placed at random), sentence-initial word shorter, consecutive word-length correlation r1 (z vs word-order shuffles).
// (A) English (Walden) with real sentence marks, 2,926 words, plus fillers under several models: +1 with prob p per word; Poisson(lambda);
//     +1 with prob p on words >= 2 runes; pad-to-minimum (short words padded to length m); fillers inversely weighted by length; each at
//     several rates, 20 replicates. Also the length-histogram fit (G vs the unsolved histogram) to see which models fit lengths too.
// (B) the unsolved text with likely fillers removed: last rune of words >= T runes deleted; echo runes deleted; a random rune deleted from a
//     random 40% of words >= 2 runes.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(5150);
static std::uniform_real_distribution<double> U01(0, 1);
struct T { std::vector<int> len; std::vector<char> fin; };
static std::array<double, 3> sig(const T& t) { size_t n = t.len.size(); auto means = [&](const std::vector<char>& e) { double sf = 0, nf = 0, si = 0, ni = 0, so = 0, no = 0; for (size_t i = 0; i < n; i++) { bool ini = i == 0 || e[i - 1], f = e[i]; if (f) { sf += t.len[i]; nf++; } if (ini) { si += t.len[i]; ni++; } if (!f && !ini) { so += t.len[i]; no++; } } return std::make_pair(sf / nf - so / no, si / ni - so / no); };
    auto r1 = [&](const std::vector<int>& L) { double m = 0; for (int x : L) m += x; m /= n; double c = 0, v = 0; for (size_t i = 0; i < n; i++) { v += (L[i] - m) * (L[i] - m); if (i + 1 < n) c += (L[i] - m) * (L[i + 1] - m); } return c / v * n / (n - 1); };
    auto [f0, i0] = means(t.fin); double r0 = r1(t.len); int nm = 0; for (char x : t.fin) nm += x; std::vector<double> F, I, R; std::vector<int> idx(n - 1); for (size_t i = 0; i + 1 < n; i++) idx[i] = i; auto L = t.len;
    for (int k = 0; k < 300; k++) { std::shuffle(idx.begin(), idx.end(), rng); std::vector<char> e(n, 0); for (int j = 0; j < nm - 1; j++) e[idx[j]] = 1; e[n - 1] = 1; auto [f, i] = means(e); F.push_back(f); I.push_back(i); std::shuffle(L.begin(), L.end(), rng); R.push_back(r1(L)); }
    auto z = [](const std::vector<double>& v, double o) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); return (o - m) / std::sqrt(s / v.size()); };
    return {z(F, f0), z(I, i0), z(R, r0)}; }
static std::vector<double> UH; static double UN = 0;
static double lenG(const T& t) { std::vector<double> h(16, 0); for (int x : t.len) h[std::min(15, x)]++; double n = t.len.size(), g = 0; for (int L = 1; L <= 15; L++) { double e = h[L] / n * UN, o = UH[L]; if (e < 1) e = 1; if (o > 0) g += 2 * o * std::log(o / e); g += 2 * (e - o); } return g; }
int main() { Corpus C(TR);
    // unsolved words
    std::vector<std::vector<int>> UW; T U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { UW.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); U.len.push_back(i - st); U.fin.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; } }
    UH.assign(16, 0); for (int x : U.len) UH[std::min(15, x)]++; UN = U.len.size();
    // English with real marks (header-aligned with english_words)
    std::string path = "/home/justin/code/3301/data/english/walden.txt", t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
    if (endS.size() != EW.size()) std::printf("warning: mark alignment %zu vs %zu\n", endS.size(), EW.size());
    T E; for (size_t k = 0; k < U.len.size(); k++) { E.len.push_back(EW[20000 + k].size()); E.fin.push_back(endS[20000 + k]); } E.fin.back() = 1;
    auto pr = [&](const char* nm, const std::vector<std::array<double, 3>>& v, const std::vector<double>& g, double meanLen) { double m[3] = {0}, G = 0; for (auto& x : v) for (int k = 0; k < 3; k++) m[k] += x[k] / v.size(); for (double x : g) G += x / g.size(); std::printf("  %-52s final z %+5.1f  initial z %+5.1f  r1 z %+5.1f | mean length %.2f, length-fit G %.0f\n", nm, m[0], m[1], m[2], meanLen, G); std::fflush(stdout); };
    auto one = [&](const char* nm, const T& x) { double ml = 0; for (int y : x.len) ml += y; pr(nm, {sig(x)}, {lenG(x)}, ml / x.len.size()); };
    std::printf("English word-order signatures (positive final z, negative initial z, negative r1 z = English-like); unsolved for reference\n"); one("UNSOLVED", U); one("English (Walden), no fillers", E);
    // (A) filler models
    using Model = std::function<int(int L)>;  // returns number of fillers for a word of length L
    struct M { std::string nm; Model f; }; std::vector<M> models;
    for (double p : {0.4, 0.7, 1.0}) models.push_back({"+1 with prob " + std::to_string(p).substr(0, 4) + " per word", [p](int) { return U01(rng) < p ? 1 : 0; }});
    for (double l : {0.4, 1.0, 2.0, 4.0}) models.push_back({"Poisson(" + std::to_string(l).substr(0, 3) + ") per word", [l](int) { std::poisson_distribution<int> d(l); return d(rng); }});
    for (int m : {3, 4, 5}) models.push_back({"pad short words to length " + std::to_string(m) + " (+0.4 random)", [m](int L) { return std::max(0, m - L) + (U01(rng) < 0.4 ? 1 : 0); }});
    for (double c : {1.0, 2.0}) models.push_back({"fillers ~ Poisson(" + std::to_string(c).substr(0, 3) + " x 4/L) (more on short words)", [c](int L) { std::poisson_distribution<int> d(c * 4.0 / L); return d(rng); }});
    std::printf("\n(A) English + fillers, 20 replicates each\n");
    for (auto& md : models) { std::vector<std::array<double, 3>> v; std::vector<double> g; double ml = 0; for (int r = 0; r < 20; r++) { T x = E; for (auto& L : x.len) L += md.f(L); v.push_back(sig(x)); g.push_back(lenG(x)); for (int y : x.len) ml += y / (20.0 * x.len.size()); } pr(md.nm.c_str(), v, g, ml); }
    // (B) deletions on the unsolved text
    std::printf("\n(B) unsolved text with likely fillers deleted\n");
    for (int Tm : {3, 4, 5, 6, 7}) { T x = U; for (auto& L : x.len) if (L >= Tm) L--; char nm[80]; std::snprintf(nm, sizeof nm, "delete one rune from every word >= %d runes", Tm); one(nm, x); }
    { T x = U; for (size_t k = 0; k < UW.size(); k++) { auto& w = UW[k]; int L = w.size(), del = 0; for (int d : {5, 6}) for (int i = 0; i + d < L; i++) if (d == 5 ? w[i + 5] == w[i] : w[i + 6] == ((24 - 2 * w[i]) % 29 + 29) % 29) del = 1; x.len[k] -= del; } one("delete echo runes (one per word with a hit)", x); }
    { std::vector<std::array<double, 3>> v; std::vector<double> g; for (int r = 0; r < 20; r++) { T x = U; for (auto& L : x.len) if (L >= 2 && U01(rng) < 0.4) L--; v.push_back(sig(x)); g.push_back(lenG(x)); } pr("delete 1 rune from a random 40% of words >= 2 (20x)", v, g, 0); } }
// (appended, FSIG1b) per segment and per paragraph-group: do any parts keep English word-order signatures? English blocks of the same
// sizes as calibration.
struct FSIG1b { FSIG1b() { Corpus C(TR); std::printf("\nFSIG1b: signatures per unsolved segment (English block of the same word count alongside)\n");
    std::string path = "/home/justin/code/3301/data/english/walden.txt", t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
    size_t off = 30000; double sumF = 0, sumR = 0;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { T x; auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { x.len.push_back(i - st); x.fin.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; }
        T e; for (size_t k = 0; k < x.len.size(); k++) { e.len.push_back(EW[off + k].size() + (U01(rng) < 0.4)); e.fin.push_back(endS[off + k]); } e.fin.back() = 1; off += x.len.size() + 500;
        auto zs = sig(x), ze = sig(e); sumF += zs[0]; sumR += zs[2]; std::printf("  segment %2d (%4zu words): final z %+5.1f initial z %+5.1f r1 z %+5.1f   | English block (+0.4 fillers): final %+5.1f initial %+5.1f r1 %+5.1f\n", s, x.len.size(), zs[0], zs[1], zs[2], ze[0], ze[1], ze[2]); }
    std::printf("  sum over segments / sqrt(8): final %+.1f, r1 %+.1f\n", sumF / std::sqrt(8.0), sumR / std::sqrt(8.0)); } } fsig1b_run;
