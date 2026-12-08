// Sentence-length distributions, unsolved vs solved LP (attempts SENT1). A sentence ends at '.', a paragraph, segment or chapter mark
// (transcription; commas are written as word breaks and can't be used). Lengths in words (unaffected by fillers) and in runes. Summary
// statistics, quantiles, histogram; two-sample tests by permutation (pool the sentences, re-split 20,000x): difference of means, of
// medians, Kolmogorov-Smirnov D, and of log-length sd (shape after removing scale). Variant: drop sentences of <= 3 words in both texts
// (the solved text has red titles such as "A WARNING", "SOME WISDOM" that end in a mark). Also: unsolved lengths rescaled to the solved mean
// (is it only a scale difference?), and the share of the unsolved text that would need extra marks to match.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Sent { int words, runes, seg; };
static std::vector<Sent> sents(const Corpus& C, std::initializer_list<int> segs) { std::vector<Sent> out; for (int s : segs) { auto [a, b] = C.seg_range(s); int w = 0, r = 0; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) w++; r++; if (i + 1 == b || C.clause[i + 1] != C.clause[i]) { out.push_back({w, r, s}); w = r = 0; } } } return out; }
static double mean(const std::vector<double>& v) { double m = 0; for (double x : v) m += x; return m / v.size(); }
static double median(std::vector<double> v) { std::sort(v.begin(), v.end()); size_t n = v.size(); return n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2; }
static double sdlog(const std::vector<double>& v) { double m = 0; for (double x : v) m += std::log(x); m /= v.size(); double s = 0; for (double x : v) s += (std::log(x) - m) * (std::log(x) - m); return std::sqrt(s / v.size()); }
static double ks(std::vector<double> a, std::vector<double> b) { std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end()); size_t i = 0, j = 0; double d = 0; while (i < a.size() && j < b.size()) { double x = std::min(a[i], b[j]); while (i < a.size() && a[i] <= x) i++; while (j < b.size() && b[j] <= x) j++; d = std::max(d, std::fabs((double)i / a.size() - (double)j / b.size())); } return d; }
static void describe(const char* nm, const std::vector<double>& v) { auto s = v; std::sort(s.begin(), s.end()); auto q = [&](double p) { return s[std::min(s.size() - 1, (size_t)(p * s.size()))]; }; double m = mean(v), sd = 0; for (double x : v) sd += (x - m) * (x - m); sd = std::sqrt(sd / v.size());
    std::printf("  %-34s n %4zu  mean %6.2f  sd %6.2f  CV %.2f  min %3.0f  q10 %3.0f  q25 %3.0f  median %5.1f  q75 %3.0f  q90 %3.0f  max %4.0f  sd(log) %.2f\n", nm, v.size(), m, sd, sd / m, s[0], q(.1), q(.25), median(v), q(.75), q(.9), s.back(), sdlog(v)); }
static void compare(const char* title, const std::vector<double>& U, const std::vector<double>& S) { std::printf("\n-- %s\n", title); describe("unsolved", U); describe("solved", S);
    auto stats = [](const std::vector<double>& a, const std::vector<double>& b) { return std::array<double, 4>{mean(a) - mean(b), median(a) - median(b), ks(a, b), sdlog(a) - sdlog(b)}; };
    auto o = stats(U, S); std::vector<double> pool = U; pool.insert(pool.end(), S.begin(), S.end()); std::mt19937 rng(7); int ge[4] = {0}; const int NR = 20000;
    for (int t = 0; t < NR; t++) { std::shuffle(pool.begin(), pool.end(), rng); std::vector<double> a(pool.begin(), pool.begin() + U.size()), b(pool.begin() + U.size(), pool.end()); auto x = stats(a, b); for (int k = 0; k < 4; k++) ge[k] += std::fabs(x[k]) >= std::fabs(o[k]); }
    const char* nm[4] = {"mean diff", "median diff", "KS D", "sd(log) diff (shape)"}; std::printf("  permutation tests (two-sided, 20,000x):"); for (int k = 0; k < 4; k++) std::printf("  %s %+.2f p %.4f;", nm[k], o[k], (ge[k] + 1.0) / (NR + 1)); std::printf("\n");
    // scale-free: compare log lengths after centring each sample on its own median
    std::vector<double> a, b; double mu = median(U), ms = median(S); for (double x : U) a.push_back(x / mu); for (double x : S) b.push_back(x / ms); std::vector<double> p2 = a; p2.insert(p2.end(), b.begin(), b.end()); double d0 = ks(a, b); int g = 0; for (int t = 0; t < NR; t++) { std::shuffle(p2.begin(), p2.end(), rng); std::vector<double> x(p2.begin(), p2.begin() + a.size()), y(p2.begin() + a.size(), p2.end()); g += ks(x, y) >= d0; }
    std::printf("  after dividing each sample by its own median (same shape, different scale?): KS D %.3f p %.4f\n", d0, (g + 1.0) / (NR + 1)); }
int main() { Corpus C(TR); auto Us = sents(C, {7, 8, 9, 11, 12, 13, 14, 15}), Ss = sents(C, {0, 1, 2, 3, 4, 5, 6, 16, 17});
    auto col = [](const std::vector<Sent>& v, bool runes, int minW) { std::vector<double> o; for (auto& s : v) if (s.words > minW) o.push_back(runes ? s.runes : s.words); return o; };
    std::printf("sentence = run of words ending at '.', paragraph, segment or chapter mark\n");
    compare("length in WORDS, all sentences", col(Us, false, 0), col(Ss, false, 0));
    compare("length in WORDS, sentences of >= 4 words only (drops titles)", col(Us, false, 3), col(Ss, false, 3));
    compare("length in RUNES, all sentences", col(Us, true, 0), col(Ss, true, 0));
    // histogram in words (bins)
    int edges[] = {1, 2, 3, 4, 6, 9, 13, 19, 28, 41, 61, 1000}; std::printf("\nhistogram (words)        "); for (int k = 0; k + 1 < 12; k++) std::printf(" %3d-%-4d", edges[k], edges[k + 1] - 1); std::printf("\n");
    for (auto [nm, v] : std::vector<std::pair<const char*, std::vector<Sent>*>>{{"unsolved %", &Us}, {"solved %", &Ss}}) { std::printf("  %-22s", nm); for (int k = 0; k + 1 < 12; k++) { double c = 0; for (auto& s : *v) c += s.words >= edges[k] && s.words < edges[k + 1]; std::printf(" %8.1f", 100 * c / v->size()); } std::printf("\n"); }
    // per segment
    std::printf("\nper segment (words): seg n mean median\n"); for (auto* v : {&Us, &Ss}) for (int s = 0; s <= 17; s++) { std::vector<double> x; for (auto& t : *v) if (t.seg == s) x.push_back(t.words); if (x.empty()) continue; std::printf("  %s seg %2d  n %3zu  mean %5.1f  median %4.1f\n", v == &Us ? "unsolved" : "solved  ", s, x.size(), mean(x), median(x)); }
    // the solved sentences themselves (in words), to eyeball titles
    std::printf("\nsolved sentence lengths in order (words):"); for (auto& s : Ss) std::printf(" %d", s.words); std::printf("\n");
    // marks per word
    double wu = 0, ws = 0; for (auto& s : Us) wu += s.words; for (auto& s : Ss) ws += s.words; std::printf("\nmarks per 100 words: unsolved %.2f (%zu marks / %.0f words), solved %.2f (%zu / %.0f); the unsolved text would need %.0f more marks for the solved rate\n", 100 * Us.size() / wu, Us.size(), wu, 100 * Ss.size() / ws, Ss.size(), ws, wu * Ss.size() / ws - Us.size()); }
// (appended, SENT1b) "dropped marks" model: unsolved sentence = solved-style sentences joined when a mark is omitted. Each mark kept with
// prob q (fitted so the mean matches); simulate 167-sentence samples by drawing solved lengths (>= 1 word) and merging; compare KS D and
// CV with the observed against the model's own sampling spread. Variants: draw from all solved sentences, or only those >= 4 words.
struct SENT1b { SENT1b() { Corpus C(TR); auto Us = sents(C, {7, 8, 9, 11, 12, 13, 14, 15}), Ss = sents(C, {0, 1, 2, 3, 4, 5, 6, 16, 17}); std::vector<double> U; for (auto& s : Us) U.push_back(s.words); std::mt19937 rng(11);
    std::printf("\nSENT1b: dropped-marks model (solved sentences merged when a mark is omitted, mark kept with prob q)\n");
    for (int minW : {0, 3}) { std::vector<double> S; for (auto& s : Ss) if (s.words > minW) S.push_back(s.words); double ms = mean(S), q = ms / mean(U);
        auto sample = [&](size_t n) { std::vector<double> o; while (o.size() < n) { double L = 0; do L += S[rng() % S.size()]; while (std::uniform_real_distribution<double>(0, 1)(rng) > q); o.push_back(L); } return o; };
        std::vector<double> big = sample(200000); double dObs = ks(U, big); auto cv = [](const std::vector<double>& v) { double m = mean(v), s = 0; for (double x : v) s += (x - m) * (x - m); return std::sqrt(s / v.size()) / m; };
        int ge = 0, geCV = 0, leCV = 0; const int NR = 5000; double cvo = cv(U); for (int t = 0; t < NR; t++) { auto x = sample(U.size()); ge += ks(x, big) >= dObs; double c = cv(x); geCV += c >= cvo; leCV += c <= cvo; }
        auto qs = [](std::vector<double> v, double p) { std::sort(v.begin(), v.end()); return v[(size_t)(p * v.size())]; };
        std::printf("  source: solved sentences %s: q %.2f  model median %.1f q90 %.0f CV %.2f | observed median %.1f q90 %.0f CV %.2f | KS D %.3f p %.3f; CV p(>=) %.3f p(<=) %.3f\n", minW ? ">= 4 words" : "all", q, qs(big, .5), qs(big, .9), cv(big), median(U), qs(U, .9), cvo, dObs, (ge + 1.0) / (NR + 1), (geCV + 1.0) / (NR + 1), (leCV + 1.0) / (NR + 1)); } } } sent1b_run;
// (appended, SENT2) English reference books: whole-book sentence lengths in words (ends . ! ?, not after Mr Mrs Dr St; variant also ; :),
// Gutenberg header/footer stripped, first 2,000 words skipped. KS D vs unsolved and vs solved (asymptotic two-sample p), and scale-free KS
// vs unsolved (each sample divided by its median). Unsolved is treated as fixed; p's use the effective n = n1 n2 / (n1 + n2).
static double ksP(double d, double n1, double n2) { double ne = n1 * n2 / (n1 + n2), l = (std::sqrt(ne) + 0.12 + 0.11 / std::sqrt(ne)) * d, s = 0; for (int j = 1; j <= 100; j++) s += 2 * ((j % 2) ? 1 : -1) * std::exp(-2 * j * j * l * l); return std::min(1.0, std::max(0.0, s)); }
struct SENT2 { SENT2() { Corpus C(TR); std::vector<double> U, S; for (auto& s : sents(C, {7, 8, 9, 11, 12, 13, 14, 15})) U.push_back(s.words); for (auto& s : sents(C, {0, 1, 2, 3, 4, 5, 6, 16, 17})) S.push_back(s.words);
    std::vector<std::pair<std::string, std::string>> books = {{"walden.txt", "Walden (Thoreau)"}, {"meditations.txt", "Meditations (Aurelius)"}, {"pg2944.body", "Essays (Emerson)"}, {"pg1998.body", "Zarathustra (Nietzsche)"}, {"pg58585.body", "The Prophet (Gibran)"}, {"pg216.body", "Tao Te Ching"}, {"pg131.body", "Pilgrim's Progress"}, {"pg10.body", "Bible KJV (OT)"}, {"pg45315.body", "Marriage of Heaven & Hell"}, {"pg1004.body", "Divine Comedy (verse)"}, {"pg26.body", "Paradise Lost (verse)"}, {"pg1322.body", "Leaves of Grass (verse)"}, {"pg2383.body", "Canterbury Tales (verse)"}, {"pg1934.body", "Songs of Innocence (verse)"}};
    auto qs = [](std::vector<double> v, double p) { std::sort(v.begin(), v.end()); return v[(size_t)(p * v.size())]; }; auto cv = [](const std::vector<double>& v) { double m = mean(v), s = 0; for (double x : v) s += (x - m) * (x - m); return std::sqrt(s / v.size()) / m; };
    auto share = [](const std::vector<double>& v, double t) { double c = 0; for (double x : v) c += x > t; return 100 * c / v.size(); };
    for (int variant = 0; variant < 2; variant++) { std::printf("\nSENT2: English books, sentence ends %s (whole book after the first 2,000 words)\n  %-28s %6s %6s %6s %5s %5s %6s %6s | %-15s %-15s %-15s\n", variant ? ". ! ? ; :" : ". ! ?", "text", "n", "mean", "median", "q90", "CV", ">27w%", ">40w%", "KS vs unsolved", "KS vs solved", "scale-free vs U");
        auto row = [&](const std::string& nm, const std::vector<double>& v, bool ref) { double mu = median(U), mv = median(v); std::vector<double> a, b; for (double x : U) a.push_back(x / mu); for (double x : v) b.push_back(x / mv); double d1 = ks(U, v), d2 = ks(S, v), d3 = ks(a, b);
            std::printf("  %-28s %6zu %6.1f %6.1f %5.0f %5.2f %6.1f %6.1f |", nm.c_str(), v.size(), mean(v), median(v), qs(v, .9), cv(v), share(v, 27), share(v, 40)); if (ref) std::printf(" D %.2f p %.3f   D %.2f p %.3f   D %.2f p %.3f\n", d1, ksP(d1, U.size(), v.size()), d2, ksP(d2, S.size(), v.size()), d3, ksP(d3, U.size(), v.size())); else std::printf("\n"); };
        row("UNSOLVED LP", U, false); row("solved LP", S, false);
        for (auto& [f, nm] : books) { std::string path = (f.find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; std::string t = read_file(path); size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0;
            std::vector<double> L; int w = 0, tot = 0; std::string cur, last; for (size_t i = st; i < en; i++) { char c = t[i]; if (std::isalpha((unsigned char)c)) { cur += std::tolower((unsigned char)c); continue; } if (!cur.empty()) { w++; tot++; last = cur; cur.clear(); }
                bool end = c == '.' || c == '!' || c == '?' || (variant && (c == ';' || c == ':')); if (end && w > 0 && !(c == '.' && (last == "mr" || last == "mrs" || last == "dr" || last == "st"))) { if (tot > 2000) L.push_back(w); w = 0; } }
            if (L.size() > 50) row(nm, L, true); } } } } sent2_run;
