// Idea 2: grid numbers as positions. Read the runes at origin + s (s in a grid-derived set, 0- or 1-based), for
// origins: book start, unsolved start (seg 7), seg 10 start, seg 11 start (after the grid), page 30 start; and word-level
// variant (first rune of word number s). Score the 16-rune readout under identity/Atbash x 29 shifts with the 4-gram LM.
// Null: same procedure from every other origin (calibrated rank).
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main() {
    Corpus C(TR); auto eng = english(EN, 800000); NGram lm(eng);
    std::vector<std::pair<std::string, std::vector<long>>> sets = {
        {"grid primes", {2,3,5,7,13,23,43,79,149,263,463,829,1481,2593,4507,7817}},
        {"grid prime idx k", {1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988}},
        {"grid cells", {3299,3298,3296,3294,3288,3278,3258,3222,3152,3038,2838,2472,1820,708,1206,4516}},
        {"fibonacci", {0,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987}}};
    // word starts
    std::vector<int> ws; { int cur = -1; for (size_t i = 0; i < C.runes.size(); i++) if (C.word[i] != cur) { ws.push_back(i); cur = C.word[i]; } }
    auto readout = [&](long origin, const std::vector<long>& S, int base, bool words, std::vector<int>& out) {
        out.clear(); for (long s : S) { long q = origin + s - base; if (words) { if (q < 0 || q >= (long)ws.size()) return false; out.push_back(C.runes[ws[q]]); } else { if (q < 0 || q >= (long)C.runes.size()) return false; out.push_back(C.runes[q]); } } return true; };
    auto best = [&](const std::vector<int>& r, std::string* txt = nullptr) { double b = -1e9; for (int atb = 0; atb < 2; atb++) for (int sh = 0; sh < N; sh++) {
        double s = 0; int m = 0, a = 0, bb = 0, c = 0; std::string t; for (int x : r) { int p = ((atb ? 28 - x : x) + sh) % N; s += lm.lp(m, a, bb, c, p); a = bb; bb = c; c = p; if (m < 3) m++; t += LAT[p]; }
        s /= r.size(); if (s > b) { b = s; if (txt) *txt = t + (atb ? " (atbash" : " (") + std::string(" shift ") + std::to_string(sh) + ")"; } } return b; };
    auto [s7, e7] = C.seg_range(7); auto [s10, e10] = C.seg_range(10); auto [s11, e11] = C.seg_range(11);
    int p30 = 0; while (C.page[p30] != 30) p30++;
    int w7 = 0; while (ws[w7] < s7) w7++; int w10 = 0; while (ws[w10] < s10) w10++; int w11 = 0; while (ws[w11] < s11) w11++;
    std::vector<std::pair<std::string, long>> origins = {{"book", 0}, {"unsolved", s7}, {"seg10", s10}, {"seg11", s11}, {"page30", p30}};
    std::vector<std::pair<std::string, long>> worigins = {{"book", 0}, {"unsolved", w7}, {"seg10", w10}, {"seg11", w11}};
    int tested = 0;
    for (auto& [sn, S] : sets) for (int base = 0; base < 2; base++) for (int words = 0; words < 2; words++) {
        auto& O = words ? worigins : origins; long lim = words ? ws.size() : C.runes.size();
        std::vector<double> all; std::vector<int> r; for (long o = 0; o < lim; o++) if (readout(o, S, base, words, r)) all.push_back(best(r)); std::sort(all.begin(), all.end());
        for (auto& [on, o] : O) { if (!readout(o, S, base, words, r)) continue; std::string t; double sc = best(r, &t); tested++;
            double rank = (all.end() - std::upper_bound(all.begin(), all.end(), sc)) / (double)all.size();
            std::printf("%-17s base %d %-5s origin %-8s score %.3f  frac of origins better %.3f  %s\n", sn.c_str(), base, words ? "words" : "runes", on.c_str(), sc, rank, t.c_str()); } }
    std::printf("special readouts tested: %d (expect ~%d with frac<0.05 by chance)\n", tested, tested / 20);
}
