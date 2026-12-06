// Follow-up: consecutive word-length correlation. English ~ -0.12; unsolved ~ 0. Which plaintext changes give ~0?
// (a) nulls: one random extra rune in a fraction f of words; (b) word order shuffled within sentences / globally;
// (c) words split/merged at random; also bootstrap SE and per-segment values for the unsolved text.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double corr(const std::vector<int>& L) { double mx = 0, sxx = 0, sxy = 0; for (int x : L) mx += x; mx /= L.size(); for (size_t i = 0; i + 1 < L.size(); i++) sxy += (L[i] - mx) * (L[i + 1] - mx); for (int x : L) sxx += (x - mx) * (x - mx); return (sxy / (L.size() - 1)) / (sxx / L.size()); }
int main() {
    Corpus C(TR); std::printf("unsolved per segment:"); std::vector<int> all;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> L; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) L.push_back(0); L.back()++; } all.insert(all.end(), L.begin(), L.end()); std::printf("  s%d %.3f (%zu)", s, corr(L), L.size()); } std::printf("\n");
    std::printf("unsolved overall %.3f, SE for n=%zu about %.3f\n", corr(all), all.size(), 1 / std::sqrt((double)all.size()));
    auto EW = english_words(EN, 200000); std::vector<int> LE; for (auto& w : EW) LE.push_back(w.size()); std::mt19937 rng(5); std::uniform_real_distribution<double> U(0, 1);
    // English blocks of the unsolved size: spread of the statistic
    std::vector<double> v; for (size_t s = 0; s + all.size() <= LE.size(); s += all.size()) v.push_back(corr(std::vector<int>(LE.begin() + s, LE.begin() + s + all.size()))); std::sort(v.begin(), v.end());
    std::printf("English, %zu blocks of %zu words: min %.3f median %.3f max %.3f\n", v.size(), all.size(), v.front(), v[v.size() / 2], v.back());
    for (double f : {0.4, 0.8}) { auto L = LE; for (auto& x : L) if (U(rng) < f) x++; std::printf("English + one null in %.0f%% of words: %.3f\n", f * 100, corr(L)); }
    { auto L = LE; for (auto& x : L) x += (int)(U(rng) * 3); std::printf("English + 0-2 nulls per word: %.3f\n", corr(L)); }
    { auto L = LE; std::shuffle(L.begin(), L.end(), rng); std::printf("English, word order shuffled: %.3f\n", corr(L)); }
    { // breaks re-thrown at random over the English rune stream (word spacing unrelated to plaintext)
      long n = 0; for (int x : LE) n += x; std::vector<int> cut; for (long i = 1; i < n; i++) if (U(rng) < (double)LE.size() / n) cut.push_back(i); std::vector<int> L; long p = 0; for (int c : cut) { L.push_back(c - p); p = c; } std::printf("English runes, random breaks: %.3f\n", corr(L)); }
    { // short function words merged into the next word ~ half the time (a "joined words" convention)
      std::vector<int> L; for (size_t i = 0; i < LE.size(); i++) { if (LE[i] <= 2 && i + 1 < LE.size() && U(rng) < 0.5) { L.push_back(LE[i] + LE[i + 1]); i++; } else L.push_back(LE[i]); } std::printf("English, 50%% of 1-2-rune words joined to next: %.3f, 2-rune share %.1f%%, mean %.2f\n", corr(L), 100.0 * std::count(L.begin(), L.end(), 2) / L.size(), [&] { double s = 0; for (int x : L) s += x; return s / L.size(); }()); }
}
