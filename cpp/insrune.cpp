// Where are the extra runes inserted? (attempts INS1)
//  1. Value-made fillers: is some rune of a word a function of the word's other runes (prefix / suffix / other-runes sums, in index or GP values,
//     +-, compared as index or GP mod 29), or of its two predecessors / the first rune / the word length? Hits counted by distance from the word
//     end (0..4, 5+) and from the start; null: the same word lengths filled with uniform runes under the doublet rule (redraw 80% of doublets),
//     200x. Plant: 20% of >=3-rune words end in a rune made by one relation.
//  2. Extra runes by place: mean word length by sentence / line position, unsolved vs solved (whose cipher lengths are Cicada's plaintext lengths).
//  3. Candidate words: internal doublets and word-final echo hits (c[i+5]=c[i], c[i+6]=24-2c[i]); positions of the doublets from the word end.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int m29(long x) { return ((x % 29) + 29) % 29; }
struct Wd { std::vector<int> r; int seg, page, line; bool ss, se, ls, le; };
// relation: predicted value for position j of word r; -1 = n/a
struct Rel { std::string name; std::function<int(const std::vector<int>&, int)> f; };
int main() { Corpus C(TR); std::mt19937_64 rng(29);
    auto uns = [](int s) { return s == 7 || s == 8 || s == 9 || s == 11 || s == 12 || s == 13 || s == 14 || s == 15; };
    std::vector<Wd> U, S;
    for (int s = 0; s <= 17; s++) { std::pair<int, int> rg; try { rg = C.seg_range(s); } catch (...) { continue; } auto [a, b] = rg; if (b <= a) continue; int st = a;
        for (int i = a; i < b; i++) if (i + 1 == b || C.word[i + 1] != C.word[i]) { Wd w; w.r.assign(C.runes.begin() + st, C.runes.begin() + i + 1); w.seg = s; w.page = C.page[st]; w.line = C.line[st];
                w.ls = st == a || C.line[st - 1] != C.line[st]; w.le = i + 1 == b || C.line[i + 1] != C.line[i]; w.ss = st == a || C.clause[st - 1] != C.clause[st]; w.se = i + 1 == b || C.clause[i + 1] != C.clause[i];
                (uns(s) ? U : S).push_back(w); st = i + 1; } }
    // ---------------- relations
    std::vector<Rel> R;
    for (int meas = 0; meas < 2; meas++) for (int part = 0; part < 3; part++) for (int sg = 0; sg < 2; sg++) for (int tgt = 0; tgt < 2; tgt++) {
        const char* pn[3] = {"prefix", "suffix", "others"}; std::string nm = std::string(tgt ? "GP(c_j)" : "c_j") + " = " + (sg ? "-" : "") + pn[part] + (meas ? " GP-sum" : " idx-sum");
        R.push_back({nm, [=](const std::vector<int>& r, int j) { long s = 0; int L = r.size(); if (part == 0 && j == 0) return -1; if (part == 1 && j == L - 1) return -1;
            for (int i = 0; i < L; i++) { if (i == j) continue; if (part == 0 && i > j) continue; if (part == 1 && i < j) continue; s += meas ? GP[r[i]] : r[i]; }
            int v = m29(sg ? -s : s); if (!tgt) return v; for (int q = 0; q < 29; q++) if (GP[q] % 29 == v) return q; return -1; }}); }
    for (int add = 0; add <= 1; add++) R.push_back({std::string("c_j = others idx-sum ") + (add ? "+ L" : "- L"), [=](const std::vector<int>& r, int j) { long s = 0; for (size_t i = 0; i < r.size(); i++) if ((int)i != j) s += r[i]; return m29(add ? s + (long)r.size() : s - (long)r.size()); }});
    R.push_back({"c_j = c_{j-1} + c_{j-2}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(r[j - 1] + r[j - 2]); }});
    R.push_back({"c_j = c_{j-1} - c_{j-2}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(r[j - 1] - r[j - 2]); }});
    R.push_back({"c_j = c_{j-2} - c_{j-1}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(r[j - 2] - r[j - 1]); }});
    R.push_back({"c_j = c_{j-1} * c_{j-2}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(r[j - 1] * r[j - 2]); }});
    R.push_back({"c_j = GP c_{j-1} + GP c_{j-2}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(GP[r[j - 1]] + GP[r[j - 2]]); }});
    R.push_back({"c_j = c_{j-1} + c_{j+1}", [](const std::vector<int>& r, int j) { return j < 1 || j + 1 >= (int)r.size() ? -1 : m29(r[j - 1] + r[j + 1]); }});
    R.push_back({"c_j = (c_{j-1} + c_{j+1})/2", [](const std::vector<int>& r, int j) { return j < 1 || j + 1 >= (int)r.size() ? -1 : m29((r[j - 1] + r[j + 1]) * 15); }});
    R.push_back({"c_j = c_0 (first rune)", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : r[0]; }});
    R.push_back({"c_j = c_0 + c_{j-1}", [](const std::vector<int>& r, int j) { return j < 2 ? -1 : m29(r[0] + r[j - 1]); }});
    R.push_back({"c_j = L", [](const std::vector<int>& r, int) { return m29(r.size()); }}); R.push_back({"c_j = L - 1", [](const std::vector<int>& r, int) { return m29(r.size() - 1); }});
    R.push_back({"c_j = j", [](const std::vector<int>&, int j) { return m29(j); }}); R.push_back({"c_j = GP(L) mod 29", [](const std::vector<int>& r, int) { return r.size() <= 29 ? GP[r.size() - 1] % 29 : -1; }});
    R.push_back({"c_j = 0 (F)", [](const std::vector<int>&, int) { return 0; }});
    int NR = R.size(); const int NB = 6;  // bins: distance from end 0..4, 5+
    auto count = [&](const std::vector<Wd>& V, std::vector<double>& out, std::vector<double>& outS) { out.assign(NR * NB, 0); outS.assign(NR * NB, 0);
        for (auto& w : V) { int L = w.r.size(); if (L < 3) continue; for (int j = 0; j < L; j++) { int be = std::min(L - 1 - j, NB - 1), bs = std::min(j, NB - 1);
                for (int k = 0; k < NR; k++) { int v = R[k].f(w.r, j); if (v >= 0 && v == w.r[j]) { out[k * NB + be]++; outS[k * NB + bs]++; } } } } };
    auto gen = [&](const std::vector<Wd>& V) { std::vector<Wd> o = V; int prev = -1; for (auto& w : o) for (auto& x : w.r) { int c = rng() % 29; if (c == prev && (rng() % 100) < 80) { do c = rng() % 29; while (c == prev); } x = c; prev = c; } return o; };
    std::vector<double> ob, obS; count(U, ob, obS); const int NN = 200; std::vector<double> m(NR * NB, 0), v2(NR * NB, 0), mS(NR * NB, 0), vS(NR * NB, 0), mt(NR, 0), vt(NR, 0);
    for (int it = 0; it < NN; it++) { std::vector<double> a, b; count(gen(U), a, b); for (int q = 0; q < NR * NB; q++) { m[q] += a[q]; v2[q] += a[q] * a[q]; mS[q] += b[q]; vS[q] += b[q] * b[q]; }
        for (int k = 0; k < NR; k++) { double t = 0; for (int q = 0; q < NB; q++) t += a[k * NB + q]; mt[k] += t; vt[k] += t * t; } }
    auto z = [&](double o, double s, double ss) { double mu = s / NN, var = ss / NN - mu * mu; return var > 1e-9 ? (o - mu) / std::sqrt(var) : 0.0; };
    std::printf("1. Value-made fillers: %d relations x %d positions, words of >= 3 runes, null = uniform runes + doublet rule (%dx)\n", NR, NB, NN);
    std::printf("   %-32s  total obs (exp)  z   |  z by distance from word end: last, 2nd-last, 3rd, 4th, 5th, 6th+ |  z by index from start 0..5+\n", "relation");
    int big = 0; double zmax = 0; std::string zarg;
    for (int k = 0; k < NR; k++) { double t = 0; for (int q = 0; q < NB; q++) t += ob[k * NB + q]; double zt = z(t, mt[k], vt[k]);
        std::printf("   %-32s  %5.0f (%6.1f) %+5.1f |", R[k].name.c_str(), t, mt[k] / NN, zt);
        for (int q = 0; q < NB; q++) { double zz = z(ob[k * NB + q], m[k * NB + q], v2[k * NB + q]); std::printf(" %+5.1f", zz); if (std::fabs(zz) > 3) big++; if (std::fabs(zz) > std::fabs(zmax)) { zmax = zz; zarg = R[k].name + " end-" + std::to_string(q); } }
        std::printf("  |"); for (int q = 0; q < NB; q++) { double zz = z(obS[k * NB + q], mS[k * NB + q], vS[k * NB + q]); std::printf(" %+5.1f", zz); if (std::fabs(zz) > 3) big++; if (std::fabs(zz) > std::fabs(zmax)) { zmax = zz; zarg = R[k].name + " start-" + std::to_string(q); } }
        std::printf("\n"); }
    std::printf("   cells with |z| > 3: %d of %d (expected ~%.1f); largest %+.2f (%s)\n", big, 2 * NR * NB, 2 * NR * NB * 0.0027, zmax, zarg.c_str());
    // plant: for 3 relations, a generated text where 20% of >=3-rune words get one rune appended made by the relation
    for (int k : {20, 2, NR - 7}) { auto P = gen(U); int planted = 0; for (auto& w : P) if (w.r.size() >= 3 && rng() % 5 == 0) { auto r = w.r; r.push_back(0); int v = R[k].f(r, r.size() - 1); if (v < 0) continue; r.back() = v; w.r = r; planted++; }
        std::vector<double> a, b; count(P, a, b); std::printf("   plant (%d words end in '%s'): last-rune z %+.1f\n", planted, R[k].name.c_str(), z(a[k * NB], m[k * NB], v2[k * NB])); }
    // ---------------- 2. mean length by place
    auto ml = [](const std::vector<Wd>& V, std::function<bool(const Wd&)> f, double& n) { double s = 0; n = 0; for (auto& w : V) if (f(w)) { s += w.r.size(); n++; } return n ? s / n : 0; };
    std::printf("\n2. Mean word length by place (solved = Cicada's plaintext lengths); extra = unsolved - solved\n   %-28s %8s %6s %8s %6s %7s\n", "place", "unsolved", "n", "solved", "n", "extra");
    std::vector<std::pair<std::string, std::function<bool(const Wd&)>>> places = {{"all", [](const Wd&) { return true; }}, {"sentence start", [](const Wd& w) { return w.ss; }}, {"sentence end", [](const Wd& w) { return w.se; }},
        {"sentence middle", [](const Wd& w) { return !w.ss && !w.se; }}, {"line start", [](const Wd& w) { return w.ls; }}, {"line end", [](const Wd& w) { return w.le; }}, {"line middle", [](const Wd& w) { return !w.ls && !w.le; }}};
    for (auto& [nm, f] : places) { double n1, n2; double a = ml(U, f, n1), b = ml(S, f, n2); std::printf("   %-28s %8.2f %6.0f %8.2f %6.0f %+7.2f\n", nm.c_str(), a, n1, b, n2, a - b); }
    std::printf("   by segment:"); for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { double n; double a = ml(U, [s](const Wd& w) { return w.seg == s; }, n); std::printf("  s%d %.2f", s, a); } std::printf("\n");
    // ---------------- 3. candidate words
    std::printf("\n3. Candidate words with an inserted rune (uppercase = suspect rune; D = internal doublet, E5/E6 = word-final lag-5/6 echo)\n");
    std::vector<double> dpos(8, 0), dexp(8, 0); int nd = 0; std::vector<std::string> both, dl, el;
    for (auto& w : U) { int L = w.r.size(); std::vector<int> mark(L, 0); std::string tag;
        for (int j = 1; j < L; j++) if (w.r[j] == w.r[j - 1]) { mark[j] = 1; tag += " D"; dpos[std::min(L - 1 - j, 7)]++; nd++; }
        for (int j = 1; j < L; j++) dexp[std::min(L - 1 - j, 7)] += 1;  // pair slots (later rune) by distance from end
        for (int j = std::max(0, L - 2); j < L; j++) { if (j >= 5 && w.r[j] == w.r[j - 5]) { mark[j] = 2; tag += " E5"; } if (j >= 6 && w.r[j] == m29(24 - 2 * w.r[j - 6])) { mark[j] = 3; tag += " E6"; } }
        if (tag.empty()) continue; std::string s; for (int j = 0; j < L; j++) { std::string t = LAT[w.r[j]]; if (mark[j]) for (auto& ch : t) ch = std::toupper(ch); s += (j ? "-" : "") + t; }
        char buf[200]; std::snprintf(buf, sizeof buf, "s%dp%d %s%s", w.seg, w.page, s.c_str(), tag.c_str()); bool d = tag.find('D') != std::string::npos, e = tag.find('E') != std::string::npos;
        (d && e ? both : d ? dl : el).push_back(buf); }
    std::printf("   doublet + echo (%zu):\n", both.size()); for (auto& x : both) std::printf("     %s\n", x.c_str());
    std::printf("   doublet only (%zu):\n", dl.size()); for (size_t k = 0; k < dl.size(); k++) std::printf("%s%-34s", k % 4 == 0 ? "\n     " : "", dl[k].c_str());
    std::printf("\n   echo only (%zu), first 40:\n", el.size()); for (size_t k = 0; k < el.size() && k < 40; k++) std::printf("%s%-34s", k % 4 == 0 ? "\n     " : "", el[k].c_str());
    std::printf("\n\n   internal doublets by position of the 2nd rune from the word end (share of doublets vs share of pair slots):\n");
    double tot = 0; for (double x : dexp) tot += x; for (int q = 0; q < 8; q++) std::printf("     %s%d: %3.0f doublets  %5.1f%%  vs slots %5.1f%%\n", q == 7 ? ">=" : "", q, dpos[q], 100 * dpos[q] / nd, 100 * dexp[q] / tot);
}
