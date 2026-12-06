// Key-blind scan for ciphertext autokey (or any key that is the ciphertext d runes back) at every lag d:
// if c_i = p_i + c_{i-d} (or p_i - c_{i-d}, c_{i-d} - p_i, with or without Atbash), then c_i -/+ c_{i-d}
// is plaintext (up to a fixed map), whose IoC is ~1.7 instead of 1.0. Also run on the solved Vigenere pages as a sanity check
// of the noise level, and with a planted autokey cipher to show the test fires.
#include <algorithm>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

static double ioc(const std::vector<int>& cnt, long n) { double s = 0; for (int x : cnt) s += x * (x - 1.0); return s / (n * (n - 1.0)) * N; }
static void scan(const char* label, const std::vector<int>& c, int dmax) {
    std::vector<std::tuple<double, int, int>> top;
    for (int d = 1; d <= dmax && d < (int)c.size() - 200; d++) for (int sg = 0; sg < 2; sg++) {
        std::vector<int> cnt(N, 0); long n = 0;
        for (size_t i = d; i < c.size(); i++) { int v = sg ? c[i] + c[i - d] : c[i] - c[i - d]; cnt[((v % N) + N) % N]++; n++; }
        top.push_back({ioc(cnt, n), d, sg});
    }
    std::sort(top.rbegin(), top.rend());
    std::printf("%s: %zu runes, lags 1..%d: best IoC", label, c.size(), dmax); for (int i = 0; i < 5; i++) std::printf("  %.3f (d %d, %s)", std::get<0>(top[i]), std::get<1>(top[i]), std::get<2>(top[i]) ? "sum" : "diff"); std::printf("\n");
}
int main() {
    Corpus C(TR);
    std::vector<int> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); U.insert(U.end(), C.runes.begin() + a, C.runes.begin() + b); }
    scan("unsolved (concatenated)", U, 6000);
    for (int s : {8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> v(C.runes.begin() + a, C.runes.begin() + b); char l[32]; std::snprintf(l, sizeof l, "segment %d", s); scan(l, v, (int)v.size() - 200); }
    // planted: English under ciphertext autokey with lag 137 (diff convention) -> should light up
    auto eng = english(EN, 20000); std::vector<int> pc(eng.size()); for (size_t i = 0; i < eng.size(); i++) pc[i] = (eng[i] + (i >= 137 ? pc[i - 137] : (int)(i * 7 % N))) % N;
    std::vector<int> pcs(pc.begin(), pc.begin() + 12956); scan("planted autokey lag 137", pcs, 6000);
}
