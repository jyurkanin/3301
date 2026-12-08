// Could the plaintext be a non-prose list rather than permuted prose? (attempts LIST1). Word-length fit (as LSRC1: G vs the unsolved
// histogram, alone and with +1 filler on a share p of >= 2-rune words) for list-like sources built from 4 books:
//   types      distinct words in first-occurrence order (a glossary / vocabulary list)
//   types-f    distinct words weighted by sqrt(frequency) (a list biased to common words)
//   content    prose tokens with the 100 commonest words removed (keywords only, "telegram style")
//   content50  prose tokens with half the occurrences of the 100 commonest words removed
//   tokens     ordinary prose tokens (reference, = LSRC1)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
const int CAP = 14; using H = std::vector<double>;
static H addModel(const H& src, double par) { H o(CAP + 1, 0); for (int L = 1; L < (int)src.size(); L++) { double pr = src[L]; if (pr == 0) continue; double q = L >= 2 ? par : 0; o[std::min(CAP, L)] += pr * (1 - q); o[std::min(CAP, L + 1)] += pr * q; } return o; }
static double G(const H& obs, const H& p, double n) { double g = 0, cE = 0, cO = 0; for (int L = 1; L <= CAP; L++) { cE += p[L] * n; cO += obs[L]; if (cE >= 5 || L == CAP) { if (cO > 0) g += 2 * cO * std::log(cO / std::max(cE, 1e-9)); g += 2 * (cE - cO); cE = cO = 0; } } return g; }
int main() { Corpus C(TR); H obs(CAP + 1, 0); double n = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { obs[std::min(CAP, i - st)]++; n++; st = i; } }
    std::mt19937 rng(9); std::printf("G (lower = better; a perfect source ~25-40); best filler share p on >= 2-rune words\n  %-34s %6s %9s %16s\n", "source", "mean", "no filler", "+filler");
    for (const char* f : {"pg2944.body", "walden.txt", "meditations.txt", "pg1998.body"}) { std::string path = std::string(std::string(f).find("pg") == 0 ? "/home/justin/code/3301/data/ext/" : "/home/justin/code/3301/data/english/") + f; auto W = english_words({path});
        std::map<std::vector<int>, int> cnt; for (auto& w : W) cnt[w]++; std::vector<std::pair<int, std::vector<int>>> top; for (auto& [w, c] : cnt) top.push_back({c, w}); std::sort(top.rbegin(), top.rend()); std::map<std::vector<int>, bool> stop; for (int k = 0; k < 100 && k < (int)top.size(); k++) stop[top[k].second] = true;
        for (int kind = 0; kind < 5; kind++) { H h(40, 0); double t = 0; std::uniform_real_distribution<double> u(0, 1);
            if (kind == 0 || kind == 1) { for (auto& [w, c] : cnt) { double wt = kind == 0 ? 1 : std::sqrt(c); h[std::min<int>(w.size(), 39)] += wt; t += wt; } }
            else for (auto& w : W) { bool sw = stop.count(w); if (kind == 2 && sw) continue; if (kind == 3 && sw && u(rng) < 0.5) continue; h[std::min<int>(w.size(), 39)]++; t++; }
            for (auto& x : h) x /= t; double mean = 0; for (int L = 1; L < 40; L++) mean += L * h[L]; double g0 = G(obs, addModel(h, 0), n), bg = 1e300, bp = 0; for (int i = 0; i <= 200; i++) { double g = G(obs, addModel(h, i / 200.0), n); if (g < bg) { bg = g; bp = i / 200.0; } }
            const char* KN[5] = {"types", "types-f (sqrt freq)", "content (top-100 removed)", "content50 (half removed)", "tokens (prose)"}; char nm[80]; std::snprintf(nm, 80, "%.10s %s", f, KN[kind]); std::printf("  %-34s %6.2f %9.1f %8.1f (p %.3f)\n", nm, mean, g0, bg, bp); } } }
