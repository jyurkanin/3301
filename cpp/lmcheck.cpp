// Does the English 4-gram rune LM (Walden+Meditations) recognise Cicada's own solved plaintext?
// Per-rune log-prob of solved plaintext segments vs held-out English vs random runes, in 60-rune windows.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double sc(const NGram& lm, const int* p, int n) { double s = 0; int m = 0, a = 0, b = 0, c = 0; for (int i = 0; i < n; i++) { s += lm.lp(m, a, b, c, p[i]); a = b; b = c; c = p[i]; if (m < 3) m++; } return s / n; }
int main() {
    auto eng = english(EN, 900000); size_t cut = eng.size() * 9 / 10; std::vector<int> tr(eng.begin(), eng.begin() + cut), te(eng.begin() + cut, eng.end()); NGram lm(tr);
    auto P = corpus_stream("lp_plain", 4000); // wraps; take its true length
    Corpus C("/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004"); size_t len = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); len += b - a; } auto full = corpus_stream("lp_plain", len);
    std::vector<int> cic(full.begin(), full.begin() + len); std::mt19937 rng(2);
    auto windows = [&](const std::vector<int>& v, const char* nm) { std::vector<double> s; for (size_t i = 0; i + 60 <= v.size(); i += 60) s.push_back(sc(lm, v.data() + i, 60));
        std::sort(s.begin(), s.end()); double m = 0; for (double x : s) m += x; m /= s.size();
        std::printf("%-26s windows %4zu  mean %.3f  5th pct %.3f  min %.3f  share above -2.55: %.3f\n", nm, s.size(), m, s[s.size() / 20], s[0], (double)(s.end() - std::upper_bound(s.begin(), s.end(), -2.55)) / s.size()); };
    windows(cic, "Cicada solved plaintext"); windows(te, "held-out English");
    std::vector<int> rnd(6000); for (auto& x : rnd) x = rng() % N; windows(rnd, "random runes");
    (void)P;
}
