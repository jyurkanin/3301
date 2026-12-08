// Are the marks real sentence ends with the words shuffled inside sentences? (attempts SSET1). Statistics that a within-sentence shuffle
// keeps but random mark placement destroys:
//   F     ANOVA F of word length by sentence (between-sentence variance of the mean / within), i.e. do sentences differ in word length
//   rNL   correlation over sentences of word count with mean word length
//   rAdj  correlation of the mean word length of consecutive sentences
// z against the same marks re-placed at random word breaks (same count, word order kept), 2,000x. English books (sentences ended by
// . ! ?, 2,926-word blocks, + 0.4 fillers on >= 2-rune words; and with words shuffled inside each sentence to show the invariance) and
// Cicada's solved LP as calibration.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::mt19937 rng(42);
static std::uniform_real_distribution<double> U01(0, 1);
struct T { std::vector<double> len; std::vector<char> fin; };
static std::array<double, 3> st(const T& t) { std::vector<std::vector<double>> S; std::vector<double> cur; for (size_t i = 0; i < t.len.size(); i++) { cur.push_back(t.len[i]); if (t.fin[i]) { S.push_back(cur); cur.clear(); } } if (!cur.empty()) S.push_back(cur);
    double gm = 0, n = 0; for (auto& s : S) for (double x : s) { gm += x; n++; } gm /= n; double ssb = 0, ssw = 0; std::vector<double> mn, cnt; for (auto& s : S) { double m = 0; for (double x : s) m += x; m /= s.size(); mn.push_back(m); cnt.push_back(s.size()); ssb += s.size() * (m - gm) * (m - gm); for (double x : s) ssw += (x - m) * (x - m); }
    double F = (ssb / (S.size() - 1)) / (ssw / (n - S.size()));
    auto corr = [](const std::vector<double>& a, const std::vector<double>& b) { double ma = 0, mb = 0; for (size_t i = 0; i < a.size(); i++) { ma += a[i]; mb += b[i]; } ma /= a.size(); mb /= b.size(); double c = 0, va = 0, vb = 0; for (size_t i = 0; i < a.size(); i++) { c += (a[i] - ma) * (b[i] - mb); va += (a[i] - ma) * (a[i] - ma); vb += (b[i] - mb) * (b[i] - mb); } return c / std::sqrt(va * vb); };
    std::vector<double> a(mn.begin(), mn.end() - 1), b(mn.begin() + 1, mn.end()); return {F, corr(cnt, mn), corr(a, b)}; }
static void report(const char* nm, const T& t) { auto o = st(t); int nm1 = 0; for (char x : t.fin) nm1 += x; size_t n = t.len.size(); std::vector<double> v[3]; std::vector<int> idx(n - 1); for (size_t i = 0; i + 1 < n; i++) idx[i] = i;
    for (int r = 0; r < 2000; r++) { std::shuffle(idx.begin(), idx.end(), rng); T x = t; std::fill(x.fin.begin(), x.fin.end(), 0); for (int k = 0; k < nm1 - 1; k++) x.fin[idx[k]] = 1; x.fin[n - 1] = 1; auto s = st(x); for (int k = 0; k < 3; k++) v[k].push_back(s[k]); }
    std::printf("  %-44s", nm); const char* N[3] = {"F", "rNL", "rAdj"}; for (int k = 0; k < 3; k++) { double m = 0, s = 0; for (double x : v[k]) m += x; m /= v[k].size(); for (double x : v[k]) s += (x - m) * (x - m); s = std::sqrt(s / v[k].size()); std::printf("  %s %+.3f (null %+.3f, z %+5.1f)", N[k], o[k], m, (o[k] - m) / s); } std::printf("\n"); std::fflush(stdout); }
static T book(const std::string& path, size_t skip, size_t nw, bool fill, bool shufIn) { std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
    T x; size_t s0 = skip; while (s0 < endS.size() && !endS[s0 - 1]) s0++; for (size_t k = s0; k < s0 + nw && k < EW.size(); k++) { double L = EW[k].size(); if (fill && L >= 2 && U01(rng) < 0.4) L++; x.len.push_back(L); x.fin.push_back(endS[k]); } x.fin.back() = 1;
    if (shufIn) { size_t a = 0; for (size_t i = 0; i < x.len.size(); i++) if (x.fin[i]) { std::shuffle(x.len.begin() + a, x.len.begin() + i + 1, rng); a = i + 1; } } return x; }
int main() { Corpus C(TR); auto mk = [&](std::initializer_list<int> segs) { T x; for (int s : segs) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { x.len.push_back(i - st); x.fin.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; } } return x; };
    std::printf("z vs the same number of marks placed at random word breaks (word order kept)\n"); report("UNSOLVED", mk({7, 8, 9, 11, 12, 13, 14, 15})); report("solved LP (Cicada's prose)", mk({0, 1, 2, 3, 4, 5, 6, 16, 17}));
    std::printf("\nEnglish, 2,926 words, + 0.4 fillers on >= 2-rune words\n");
    for (const char* f : {"walden.txt", "meditations.txt", "pg2944.body", "pg1998.body", "pg58585.body", "pg216.body", "pg131.body", "pg10.body"}) { std::string p = std::string(std::string(f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; report(f, book(p, 5000, 2926, true, false)); }
    std::printf("\nsame, words shuffled inside each sentence (statistics should be unchanged)\n");
    for (const char* f : {"walden.txt", "pg2944.body", "pg1998.body"}) { std::string p = std::string(std::string(f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; std::string nm = std::string(f) + " (shuffled in sentence)"; report(nm.c_str(), book(p, 5000, 2926, true, true)); } }
