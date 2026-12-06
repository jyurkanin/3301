// Gematria sums of words around the page-30 grid, and how often words land on grid primes by chance.
#include <cstdio>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static bool isprime(long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
int main() {
    Corpus C(TR);
    std::set<long> G = {2,3,5,7,13,23,43,79,149,263,463,829,1481,2593,4507,7817};
    std::set<long> cells = {3258,3222,3152,3038,3278,3299,3298,2838,3288,3294,3296,2472,4516,1206,708,1820};
    // words list with sums
    std::vector<std::tuple<int,int,long,std::string>> W; // seg, page, sum, latin
    int cur = -1;
    for (size_t i = 0; i < C.runes.size(); i++) {
        if (C.word[i] != cur) { W.push_back({C.seg[i], C.page[i], 0, ""}); cur = C.word[i]; }
        std::get<2>(W.back()) += GP[C.runes[i]]; std::get<3>(W.back()) += LAT[C.runes[i]];
    }
    std::printf("words of segment 10 and first 12 of segment 11:\n");
    int shown = 0;
    for (auto& [s, p, sum, lat] : W) if (s == 10 || (s == 11 && shown++ < 12))
        std::printf("  seg %2d page %d  %-14s sum %5ld %s%s%s\n", s, p, lat.c_str(), sum, isprime(sum) ? "prime " : "", G.count(sum) ? "GRID-PRIME " : "", cells.count(sum) ? "GRID-CELL" : "");
    long tot = 0; for (auto& [s, p, sum, lat] : W) if (s == 10) tot += sum;
    std::printf("segment 10 total %ld %s; 3301-total %ld\n", tot, isprime(tot) ? "prime" : "", 3301 - tot);
    // base rate over unsolved words
    long n = 0, hit = 0, pr = 0;
    for (auto& [s, p, sum, lat] : W) if (s >= 7 && s <= 15 && s != 10) { n++; hit += G.count(sum); pr += isprime(sum); }
    std::printf("unsolved words: %ld; sum is a grid prime: %ld (%.1f%%); sum is prime: %.1f%%\n", n, hit, 100.0 * hit / n, 100.0 * pr / n);
}
