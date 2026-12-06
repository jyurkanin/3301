// E56w+n reimplemented from the community record's description (attempts E56S1), and tested on cells the record did not register:
// where the lag-5 runs sit in the word, trigram runs, and runs that start at the word's first rune.
// Rule (cioc README s47/s58): English plaintext words, iid uniform key, c = p + k. Spend repair: an encryption that would repeat the previous
// cipher rune advances the key with probability q = 0.81. Gate: a word echoes with probability r = 0.5; inside such a word a plaintext rune
// equal to the one 5 back is written as the cipher rune 5 back, else one equal to the one 6 back is written as 24 - 2c (6 back); an echo that
// would make a doublet is not used. Filler: in a fraction f = 0.40 of words of >= 2 runes one unkeyed rune (any rune but the previous cipher
// rune) is inserted at a uniform slot; lags are counted on the emitted word, as the page statistics are.
// Usage: e56sim [reps=200] [r=0.5] [f=0.40] [q=0.81]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const int S = 15;
static const int NS = 12;
static const char* SN[NS] = {"doublets", "doublets inside words", "lag-5 equal (in word)", "lag-5 S..S", "lag-6 c=24-2c'", "lag-5 bigram runs", "lag-5 trigram runs",
                             "bigram runs at word start", "words with a run", "lag-4 equal (in word)", "mean word length", "2-rune word share"};
static std::vector<double> stats(const std::vector<std::vector<int>>& W) {
    std::vector<double> s(NS, 0); int prev = -1; double nr = 0, two = 0;
    for (auto& w : W) { int L = w.size(); nr += L; two += L == 2;
        for (int i = 0; i < L; i++) { if (w[i] == prev) { s[0]++; if (i) s[1]++; } prev = w[i]; }
        bool has = false;
        for (int i = 5; i < L; i++) { if (w[i] == w[i - 5]) { s[2]++; if (w[i] == S) s[3]++; if (i + 1 < L && w[i + 1] == w[i - 4]) { s[5]++; has = true; if (i == 5) s[7]++; if (i + 2 < L && w[i + 2] == w[i - 3]) s[6]++; } } }
        for (int i = 6; i < L; i++) if (w[i] == ((24 - 2 * w[i - 6]) % 29 + 29) % 29) s[4]++;
        for (int i = 4; i < L; i++) if (w[i] == w[i - 4]) s[9]++;
        s[8] += has; }
    s[10] = nr / W.size(); s[11] = two / W.size(); return s; }
int main(int argc, char** argv) {
    int REPS = argc > 1 ? std::stoi(argv[1]) : 200; double R = argc > 2 ? std::stod(argv[2]) : 0.5, F = argc > 3 ? std::stod(argv[3]) : 0.40, Q = argc > 4 ? std::stod(argv[4]) : 0.81;
    Corpus C(TR); std::vector<std::vector<int>> LW;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) LW.push_back({}); LW.back().push_back(C.runes[i]); } }
    auto obs = stats(LW); auto EW = english_words(EN); std::mt19937 rng(5656); std::uniform_real_distribution<double> u(0, 1);
    std::printf("LP2: %zu words, %d runes; E56w+n with r %.2f f %.2f q %.2f, %d replicates of %zu English words\n\n", LW.size(), (int)(obs[10] * LW.size() + 0.5), R, F, Q, REPS, LW.size());
    std::vector<std::vector<double>> sim(NS);
    for (int rep = 0; rep < REPS; rep++) { size_t st = rng() % (EW.size() - LW.size()); std::vector<std::vector<int>> W; int prev = -1;
        for (size_t w = 0; w < LW.size(); w++) { auto& pw = EW[st + w]; int L = pw.size(); bool gate = u(rng) < R; int fslot = (L >= 2 && u(rng) < F) ? (int)(rng() % (L + 1)) : -1;
            std::vector<int> c, p; // p = -1 marks a filler slot
            auto emit = [&](int x, int pl) { c.push_back(x); p.push_back(pl); prev = x; };
            for (int i = 0; i <= L; i++) { if (i == fslot) { int x; do x = rng() % 29; while (x == prev); emit(x, -1); } if (i == L) break;
                int pl = pw[i], n = c.size(), out = -1;
                if (gate && n >= 5 && p[n - 5] == pl && c[n - 5] != prev) out = c[n - 5];
                else if (gate && n >= 6 && p[n - 6] == pl) { int e = ((24 - 2 * c[n - 6]) % 29 + 29) % 29; if (e != prev) out = e; }
                if (out < 0) { out = (pl + (int)(rng() % 29)) % 29; if (out == prev && u(rng) < Q) out = (pl + (int)(rng() % 29)) % 29; }
                emit(out, pl); }
            W.push_back(c); }
        auto s = stats(W); for (int k = 0; k < NS; k++) sim[k].push_back(s[k]); }
    std::printf("%-28s %9s %9s %7s %7s  %s\n", "statistic", "LP2", "sim mean", "sd", "z", "P(sim >= LP2)");
    for (int k = 0; k < NS; k++) { double m = 0, v = 0; for (double x : sim[k]) m += x; m /= REPS; for (double x : sim[k]) v += (x - m) * (x - m); double sd = std::sqrt(v / (REPS - 1)); int ge = 0; for (double x : sim[k]) ge += x >= obs[k] - 1e-9;
        std::printf("%-28s %9.3f %9.3f %7.3f %+7.2f  %.3f\n", SN[k], obs[k], m, sd, sd > 0 ? (obs[k] - m) / sd : 0, (ge + 1.0) / (REPS + 1)); }
}
