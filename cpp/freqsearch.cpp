// Transposition-blind key search (attempts FQ1). If the plaintext was permuted (any rune-level transposition) before a
// stream cipher with the collision rule, the right key still yields English rune FREQUENCIES. Score = mean English
// unigram log-prob of the decrypted runes (greedy collision-rule + literal-F decoding, choices by unigram prob), over the
// first 500 runes of each unsolved segment, every offset < OFF, 6 conventions, number-theoretic streams.
// Validation: English, rune-shuffled, encrypted with the rule (q 0.8) at a random offset, must be found.
// Null for the max: same search on the stream shuffled (keeps its value distribution).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double U[29];
static inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
static inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
static double score(const int* ct, int n, const int* ks, int mode, bool atb) { int j = 0, prev = -1; double s = 0;
    for (int i = 0; i < n; i++) { int x = ct[i]; int p = Dc(x, ks[j], mode, atb); double v = U[p]; int adv = 1;
        if (prev >= 0) { int p2 = Dc(x, ks[j + 1], mode, atb); if (Ec(p2, ks[j], mode, atb) == prev && U[p2] > v) { v = U[p2]; adv = 2; } }
        if (x == F && U[F] - 0.7 > v) { v = U[F] - 0.7; adv = 0; }
        s += v; j += adv; prev = x; } return s / n; }
int main(int argc, char** argv) { int OFF = argc > 1 ? std::stoi(argv[1]) : 100000; const int NR = 500;
    Corpus C(TR); auto eng = english(EN, 900000); { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    double eu = 0; for (int r = 0; r < 29; r++) eu += std::exp(U[r]) * U[r]; double un = 0; for (int r = 0; r < 29; r++) un += U[r] / 29; std::printf("unigram score: English %.3f, uniform runes %.3f\n", eu, un);
    std::vector<std::string> names = {"totient", "primes", "phi_n", "sigma_n", "prime_cumsum", "totient_cumsum", "prime_indexed_primes", "primes_stride2", "primes_stride3", "totient_stride2", "totient_stride3"};
    std::vector<std::pair<int, int>> segs; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) segs.push_back(C.seg_range(s));
    auto searchAll = [&](const std::vector<int>& ct, const std::vector<int>& ks, int off, int& bo, int& bc) { std::vector<double> best(8, -1e9); std::vector<int> bo8(8), bc8(8); std::atomic<int> nx{0};
        std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&, t] { (void)t; for (int o; (o = nx++) < off;) for (int cv = 0; cv < 6; cv++) { double s = score(ct.data(), (int)std::min<size_t>(NR, ct.size()), ks.data() + o, cv / 2, cv % 2); int w = o % 8; if (s > best[w]) { best[w] = s; bo8[w] = o; bc8[w] = cv; } } });
        for (auto& x : th) x.join(); int w = std::max_element(best.begin(), best.end()) - best.begin(); bo = bo8[w]; bc = bc8[w]; return best[w]; };
    std::mt19937 rng(301);
    { auto ks = stream("totient", OFF + 2000); std::vector<int> pt(eng.begin() + 300000, eng.begin() + 300000 + NR); std::shuffle(pt.begin(), pt.end(), rng); int o0 = rng() % OFF, j = o0, prev = -1; std::vector<int> ct;
      for (int p : pt) { int c = Ec(p, ks[j], 0, false); if (c == prev && rng() % 10 < 8) { j++; c = Ec(p, ks[j], 0, false); } ct.push_back(c); prev = c; j++; }
      int bo, bc; double s = searchAll(ct, ks, OFF, bo, bc); std::printf("validation (shuffled English, totient, offset %d, add): found offset %d conv %d score %.3f\n\n", o0, bo, bc, s); }
    std::printf("stream                  seg   best    offset conv | shuffled-stream null max\n");
    for (auto& nm : names) { auto ks = stream(nm, OFF + 2000); auto sh = ks; std::shuffle(sh.begin(), sh.end(), rng);
        for (size_t s = 0; s < segs.size(); s++) { std::vector<int> ct(C.runes.begin() + segs[s].first, C.runes.begin() + segs[s].second); int bo, bc, no, nc;
            double b = searchAll(ct, ks, OFF, bo, bc); double nb = searchAll(ct, sh, OFF, no, nc);
            std::printf("%-22s %4d  %.3f  %7d  %d   | %.3f%s\n", nm.c_str(), C.seg[segs[s].first], b, bo, bc, nb, b > eu - 0.3 ? "   <== HIT" : ""); std::fflush(stdout); } }
}
