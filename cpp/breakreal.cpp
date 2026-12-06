// Are the unsolved word breaks real units, or decoration? (attempts BRK1)
// Null in every test: the same runes with the breaks re-placed (word lengths shuffled within each segment), so any
// difference between true and re-placed breaks means the breaks are tied to the rune content.
//   A  omnibus: distribution of differences c[i+d] - c[i] (mod 29) for pairs inside one word vs pairs across a break,
//      d = 1..8 (chi-square, inside vs across). Catches any pairwise word-internal structure, not only the echoes.
//   B  rune frequencies by word position: first rune, last rune, runes of 1-rune words, 2-rune words (chi-square vs the rest)
//   C  word length vs content: mutual information between word length and first / last rune; and sum of runes mod 29
//   D  sentence structure: words per sentence ('.' separated) vs English sentences, solved sentences and periods
//      placed at random among the word breaks (the red-herring null). Shares of 1-2 word sentences, mean, CV.
//   E  line ends: share of line ends falling at a word break (unsolved, solved), vs break density
// Controls: the solved section (true English breaks; mostly plaintext/Atbash/Vigenere) through the same tests.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
struct Seg { std::vector<int> R, L; };
static double chi_two(const std::vector<double>& a, const std::vector<double>& b) { double na = 0, nb = 0; for (size_t k = 0; k < a.size(); k++) { na += a[k]; nb += b[k]; } double c = 0;
    for (size_t k = 0; k < a.size(); k++) { double t = a[k] + b[k]; if (t == 0) continue; double ea = t * na / (na + nb), eb = t * nb / (na + nb); c += (a[k] - ea) * (a[k] - ea) / ea + (b[k] - eb) * (b[k] - eb) / eb; } return c; }
static double mi(const std::vector<std::pair<int, int>>& xy, int nx, int ny) { std::vector<double> j(nx * ny, 0), a(nx, 0), b(ny, 0); double n = xy.size(); for (auto [x, y] : xy) { j[x * ny + y]++; a[x]++; b[y]++; }
    double s = 0; for (int x = 0; x < nx; x++) for (int y = 0; y < ny; y++) if (j[x * ny + y]) s += j[x * ny + y] / n * std::log2(j[x * ny + y] * n / (a[x] * b[y])); return s; }
// statistics computed from (runes, lengths) per segment
static double statA(const std::vector<Seg>& S, int d) { std::vector<double> in(29, 0), ac(29, 0); for (auto& s : S) { std::vector<int> wid; for (size_t w = 0; w < s.L.size(); w++) for (int j = 0; j < s.L[w]; j++) wid.push_back(w);
        for (size_t i = 0; i + d < s.R.size(); i++) { int df = ((s.R[i + d] - s.R[i]) % 29 + 29) % 29; (wid[i] == wid[i + d] ? in : ac)[df]++; } } return chi_two(in, ac); }
static double statB(const std::vector<Seg>& S, int which) { std::vector<double> sel(29, 0), rest(29, 0); for (auto& s : S) { size_t k = 0; for (int len : s.L) { for (int j = 0; j < len; j++) { bool f = which == 0 ? j == 0 : which == 1 ? j == len - 1 : which == 2 ? len == 1 : len == 2; (f ? sel : rest)[s.R[k + j]]++; } k += len; } } return chi_two(sel, rest); }
static double statC(const std::vector<Seg>& S, int which) { std::vector<std::pair<int, int>> xy; for (auto& s : S) { size_t k = 0; for (int len : s.L) { int y = which == 0 ? s.R[k] : which == 1 ? s.R[k + len - 1] : [&] { int t = 0; for (int j = 0; j < len; j++) t += s.R[k + j]; return t % 29; }(); xy.push_back({std::min(len, 8) - 1, y}); k += len; } } return mi(xy, 8, 29); }
int main() {
    Corpus C(TR);
    auto load = [&](std::vector<int> segs) { std::vector<Seg> S; for (int s : segs) { auto [a, b] = C.seg_range(s); Seg g; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) g.L.push_back(0); g.L.back()++; g.R.push_back(C.runes[i]); } S.push_back(g); } return S; };
    auto U = load({7, 8, 9, 11, 12, 13, 14, 15}), Sv = load({0, 1, 2, 3, 4, 5, 6, 16, 17});
    std::mt19937 rng(23); const int NS = 1000;
    auto run = [&](const char* label, std::vector<Seg>& S, std::function<double(const std::vector<Seg>&)> f) { double o = f(S); std::vector<double> v; auto X = S;
        for (int t = 0; t < NS; t++) { for (size_t q = 0; q < X.size(); q++) { X[q].L = S[q].L; std::shuffle(X[q].L.begin(), X[q].L.end(), rng); } v.push_back(f(X)); }
        double m = 0, s = 0; for (double x : v) m += x; m /= NS; for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / NS); int ge = 0; for (double x : v) ge += x >= o;
        std::printf("    %-44s obs %8.3f  re-placed breaks %8.3f ± %-7.3f z %+6.2f  p %.3f%s\n", label, o, m, s, (o - m) / s, (ge + 1.0) / (NS + 1), (ge + 1.0) / (NS + 1) < 0.01 ? "  *" : ""); };
    for (auto* S : {&U, &Sv}) { std::printf("\n=== %s ===\n", S == &U ? "UNSOLVED" : "SOLVED (control)");
        std::printf("  A difference distribution inside vs across words (chi-square, 28 df)\n");
        for (int d = 1; d <= 8; d++) { char l[64]; std::snprintf(l, sizeof l, "lag %d", d); run(l, *S, [d](const std::vector<Seg>& X) { return statA(X, d); }); }
        run("lags 1-8 summed", *S, [](const std::vector<Seg>& X) { double t = 0; for (int d = 1; d <= 8; d++) t += statA(X, d); return t; });
        std::printf("  B rune frequencies at word positions vs all other runes (chi-square, 28 df)\n");
        const char* nb[] = {"first rune of word", "last rune of word", "1-rune words", "2-rune words"}; for (int w = 0; w < 4; w++) run(nb[w], *S, [w](const std::vector<Seg>& X) { return statB(X, w); });
        std::printf("  C word length vs content (mutual information, bits)\n");
        const char* nc[] = {"length vs first rune", "length vs last rune", "length vs rune sum mod 29"}; for (int w = 0; w < 3; w++) run(nc[w], *S, [w](const std::vector<Seg>& X) { return statC(X, w); });
    }
    // D sentences
    std::printf("\n=== D words per sentence ('.' and paragraph/section marks end a sentence) ===\n");
    auto sentences = [&](std::vector<int> segs) { std::vector<int> out; for (int s : segs) { auto [a, b] = C.seg_range(s); int cur = 0; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { if (i != a && C.clause[i] != C.clause[i - 1]) { out.push_back(cur); cur = 0; } cur++; } } out.push_back(cur); } return out; };
    auto Us = sentences({7, 8, 9, 11, 12, 13, 14, 15}), Ss = sentences({0, 1, 2, 3, 4, 5, 6, 16, 17});
    std::vector<int> Es; { std::string t; for (auto& p : EN) t += read_file(p); int cur = 0; bool inw = false; for (char ch : t) { bool al = std::isalpha((unsigned char)ch); if (al && !inw) cur++; inw = al; if ((ch == '.' || ch == '!' || ch == '?') && cur) { Es.push_back(cur); cur = 0; } } }
    auto desc = [](const char* name, const std::vector<int>& v) { double m = 0, s = 0; int le2 = 0, le4 = 0, ge40 = 0; for (int x : v) { m += x; le2 += x <= 2; le4 += x <= 4; ge40 += x >= 40; } m /= v.size(); for (int x : v) s += (x - m) * (x - m); s = std::sqrt(s / v.size());
        std::printf("  %-34s n %5zu  mean %5.1f  CV %.2f  <=2 words %5.1f%%  <=4 words %5.1f%%  >=40 words %4.1f%%\n", name, v.size(), m, s / m, 100.0 * le2 / v.size(), 100.0 * le4 / v.size(), 100.0 * ge40 / v.size()); };
    desc("unsolved", Us); desc("solved", Ss); desc("English (Walden + Meditations)", Es);
    // red-herring null: same number of sentences, sentence ends at random word breaks
    for (auto [name, V] : {std::make_pair("unsolved", Us), std::make_pair("solved", Ss)}) { long W = 0; for (int x : V) W += x; std::vector<double> le2v, cvv; double o2 = 0, ocv; { double m = (double)W / V.size(), s = 0; for (int x : V) { o2 += x <= 2; s += (x - m) * (x - m); } o2 /= V.size(); ocv = std::sqrt(s / V.size()) / m; }
        int g2 = 0, gcv = 0; for (int t = 0; t < 2000; t++) { std::vector<int> cut(W - 1); for (long i = 0; i < W - 1; i++) cut[i] = i + 1; std::shuffle(cut.begin(), cut.end(), rng); cut.resize(V.size() - 1); std::sort(cut.begin(), cut.end()); std::vector<int> L; int p = 0; for (int c : cut) { L.push_back(c - p); p = c; } L.push_back(W - p);
            double m = (double)W / L.size(), s = 0, l2 = 0; for (int x : L) { l2 += x <= 2; s += (x - m) * (x - m); } l2 /= L.size(); double cv = std::sqrt(s / L.size()) / m; le2v.push_back(l2); cvv.push_back(cv); g2 += l2 <= o2; gcv += cv <= ocv; }
        std::sort(le2v.begin(), le2v.end()); std::sort(cvv.begin(), cvv.end());
        std::printf("  random-period null for %-8s: <=2-word share median %.1f%% (obs %.1f%%, p(as low) %.4f); CV median %.2f (obs %.2f, p(as low) %.4f)\n", name, 100 * le2v[1000], 100 * o2, (g2 + 1.0) / 2001, cvv[1000], ocv, (gcv + 1.0) / 2001); }
    // E line ends
    std::printf("\n=== E line ends at word breaks ===\n");
    for (auto [name, segs] : {std::make_pair("unsolved", std::vector<int>{7, 8, 9, 11, 12, 13, 14, 15}), std::make_pair("solved", std::vector<int>{0, 1, 2, 3, 4, 5, 6, 16, 17})}) { long ends = 0, atb = 0, runes = 0, breaks = 0;
        for (int s : segs) { auto [a, b] = C.seg_range(s); for (int i = a + 1; i < b; i++) { runes++; bool wb = C.word[i] != C.word[i - 1]; breaks += wb; if (C.line[i] != C.line[i - 1] && C.page[i] == C.page[i - 1]) { ends++; atb += wb; } } }
        std::printf("  %-8s %ld line ends inside a page, %ld at a word break (%.1f%%); breaks occur at %.1f%% of rune gaps overall\n", name, ends, atb, 100.0 * atb / ends, 100.0 * breaks / runes); }
}
