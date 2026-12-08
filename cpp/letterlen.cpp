// Are the "fillers" a spelling artefact? (attempts LET1). The filler inference (PERM1, LSRC1) compared unsolved word lengths with English
// transliterated by Gematria digraphs (TH NG EA EO OE AE IA IO = one rune). Here English word lengths under other spellings, no fillers:
//   runes   project transliteration (english_words)            letters  one rune per letter
//   nodig   digraph runes only for TH and NG                   dedup    letters with doubled letters written once
// G vs the unsolved histogram (as LSRC1), and the best +1-filler fit for comparison; plus mean, 1/2/3-rune shares.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
const int CAP = 14; using H = std::vector<double>;
static H addF(const H& src, double par) { H o(CAP + 1, 0); for (int L = 1; L < (int)src.size(); L++) { double q = L >= 2 ? par : 0; o[std::min(CAP, L)] += src[L] * (1 - q); o[std::min(CAP, L + 1)] += src[L] * q; } return o; }
static double G(const H& obs, const H& p, double n) { double g = 0, cE = 0, cO = 0; for (int L = 1; L <= CAP; L++) { cE += p[L] * n; cO += obs[L]; if (cE >= 5 || L == CAP) { if (cO > 0) g += 2 * cO * std::log(cO / std::max(cE, 1e-9)); g += 2 * (cE - cO); cE = cO = 0; } } return g; }
static int len(const std::string& w, int sp) { if (sp == 1) return w.size(); std::string x = w; if (sp == 3) { x.clear(); for (char c : w) if (x.empty() || x.back() != c) x += c; return x.size(); } int n = 0;
    for (size_t i = 0; i < x.size(); i++) { if (i + 1 < x.size()) { std::string d = x.substr(i, 2); bool dg = sp == 2 ? (d == "th" || d == "ng") : (d == "th" || d == "ng" || d == "ea" || d == "eo" || d == "oe" || d == "ae" || d == "io" || d == "ia"); if (dg) i++; } n++; } return n; }
int main() { Corpus C(TR); H obs(CAP + 1, 0); double n = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { obs[std::min(CAP, i - st)]++; n++; st = i; } }
    double om = 0; for (int L = 1; L <= CAP; L++) om += L * obs[L] / n; std::printf("unsolved: mean %.2f  1-rune %.1f%%  2-rune %.1f%%  3-rune %.1f%%\n", om, 100 * obs[1] / n, 100 * obs[2] / n, 100 * obs[3] / n);
    const char* SN[4] = {"runes (Gematria digraphs)", "letters (1 rune/letter)", "TH/NG digraphs only", "letters, doubles merged"};
    for (const char* f : {"pg2944.body", "walden.txt", "meditations.txt", "pg1998.body"}) { std::string path = std::string(std::string(f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; std::string t = read_file(path);
        size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::vector<std::string> W; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') w += c; else if (!w.empty()) { W.push_back(w); w.clear(); } }
        std::printf("\n%s (%zu words)\n", f, W.size());
        for (int sp = 0; sp < 4; sp++) { H h(40, 0); for (auto& x : W) h[std::min(39, len(x, sp))]++; for (auto& x : h) x /= W.size(); double m = 0; for (int L = 1; L < 40; L++) m += L * h[L];
            double g0 = G(obs, addF(h, 0), n), bg = 1e300, bp = 0; for (int i = 0; i <= 100; i++) { double g = G(obs, addF(h, i / 200.0), n); if (g < bg) { bg = g; bp = i / 200.0; } }
            std::printf("  %-28s mean %.2f 1:%4.1f%% 2:%4.1f%% 3:%4.1f%% | G no fillers %6.1f | best fillers p %.3f G %6.1f\n", SN[sp], m, 100 * h[1], 100 * h[2], 100 * h[3], g0, bp, bg); } } }
