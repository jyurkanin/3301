// Counts per range of unsolved pages (unsolved page k = transcription page 15 + k), to look for "coincidences"
// like the community note: range 40-55 has 3,316 runes on 15 rune-bearing pages -> 3,316 - 15 = 3,301 in-page pairs.
// Per range: runes, rune-bearing pages, words, lines, clauses, and derived counts (in-page/in-word/in-line pairs),
// doublets (restarting at pages), shuffle-within-page null, sums of rune values (index and Gematria prime).
// Then flags every count equal to a Cicada number and estimates how many such hits chance gives.
//
//   rangecount
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <set>
#include <string>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static bool isprime(long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
static long rev(long n) { long r = 0; while (n) { r = r * 10 + n % 10; n /= 10; } return r; }
int main() {
    Corpus C(TR); const int OFF = 15;
    std::vector<std::pair<int, int>> R = {{0, 2}, {3, 7}, {8, 14}, {15, 22}, {23, 26}, {27, 32}, {33, 39}, {40, 55}};
    std::set<long> special = {3301, 1033, 29, 1311, 3313, 761, 167}; // 3301 and reversal; 29 runes; GP-sum primes are judged separately
    std::mt19937 rng(7);
    std::printf("Runes per unsolved page (k = transcription page - 15):\n");
    std::map<int, int> perpage; for (size_t i = 0; i < C.runes.size(); i++) if (C.seg[i] >= 7 && C.seg[i] <= 15) perpage[C.page[i] - OFF]++;
    for (auto [p, n] : perpage) std::printf("  %d:%d", p, n); std::printf("\n\n");
    struct Q { std::string name; long v; }; std::vector<std::vector<Q>> all;
    std::printf("%-7s %6s %5s %6s %5s %6s %8s %8s %8s %6s %6s %7s %9s %9s\n", "pages", "runes", "pgs", "words", "lines", "clause", "R-pgs", "R-words", "R-lines", "dblPg", "null", "dblAll", "sumIdx", "sumGP");
    for (auto [a, b] : R) {
        std::vector<int> idx; for (size_t i = 0; i < C.runes.size(); i++) if (C.seg[i] >= 7 && C.seg[i] <= 15 && C.page[i] - OFF >= a && C.page[i] - OFF <= b) idx.push_back(i);
        std::set<int> pg, wd, ln, cl; long si = 0, sg = 0; for (int i : idx) { pg.insert(C.page[i]); wd.insert(C.word[i]); ln.insert(C.line[i]); cl.insert(C.clause[i]); si += C.runes[i]; sg += GP[C.runes[i]]; }
        long n = idx.size(), dp = 0, da = 0; for (size_t k = 1; k < idx.size(); k++) { bool eq = C.runes[idx[k]] == C.runes[idx[k - 1]]; da += eq; if (C.page[idx[k]] == C.page[idx[k - 1]]) dp += eq; }
        // shuffle within page
        double nm = 0; int le = 0; const int T = 2000; for (int t = 0; t < T; t++) { long d = 0; size_t s = 0; while (s < idx.size()) { size_t e = s; std::vector<int> v; while (e < idx.size() && C.page[idx[e]] == C.page[idx[s]]) v.push_back(C.runes[idx[e++]]); std::shuffle(v.begin(), v.end(), rng); for (size_t k = 1; k < v.size(); k++) d += v[k] == v[k - 1]; s = e; } nm += d; le += d <= dp; }
        char lab[16]; std::snprintf(lab, sizeof lab, "%d-%d", a, b);
        std::printf("%-7s %6ld %5zu %6zu %5zu %6zu %8ld %8ld %8ld %6ld %6.1f %7ld %9ld %9ld\n", lab, n, pg.size(), wd.size(), ln.size(), cl.size(), n - (long)pg.size(), n - (long)wd.size(), n - (long)ln.size(), dp, nm / T, da, si, sg);
        all.push_back({{"runes", n}, {"pages", (long)pg.size()}, {"words", (long)wd.size()}, {"lines", (long)ln.size()}, {"clauses", (long)cl.size()}, {"runes-pages", n - (long)pg.size()}, {"runes-words", n - (long)wd.size()}, {"runes-lines", n - (long)ln.size()}, {"doublets(page)", dp}, {"doublets(all)", da}, {"sum idx", si}, {"sum GP", sg}});
    }
    std::printf("\nHits on Cicada numbers {3301, 1033, 1311, 29, 3313, 761, 167}, and digit-pattern / prime properties:\n");
    int hits = 0, tot = 0;
    for (size_t r = 0; r < all.size(); r++) for (auto& q : all[r]) { tot++; bool sp = special.count(q.v); hits += sp;
        bool pr = isprime(q.v), em = pr && isprime(rev(q.v)) && rev(q.v) != q.v;
        if (sp || q.v % 3301 == 0 || q.v % 1033 == 0 || (em && q.v > 100)) std::printf("  pages %d-%d  %-15s %ld%s%s%s\n", R[r].first, R[r].second, q.name.c_str(), q.v, sp ? "  <== Cicada number" : "", q.v % 3301 == 0 && !sp ? "  multiple of 3301" : q.v % 1033 == 0 && !sp ? "  multiple of 1033" : "", em ? "  emirp" : ""); }
    // chance: for each quantity, P(hit) ~ (#special numbers within +-50% of the value) / (width of plausible range)
    double exp = 0; for (auto& rr : all) for (auto& q : rr) { double lo = q.v * 0.5, hi = q.v * 1.5 + 2; int k = 0; for (long s : special) if (s >= lo && s <= hi) k++; for (long m = 3301; m <= hi; m += 3301) if (m >= lo && !special.count(m)) k++; for (long m = 1033; m <= hi; m += 1033) if (m >= lo && !special.count(m)) k++; exp += k / (hi - lo); }
    std::printf("\n%d quantities checked, %d exact hits on the special set; expected by chance ~%.2f (each value treated as uniform within +-50%%)\n", tot, hits, exp);
}
