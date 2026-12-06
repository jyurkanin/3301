// Screen key streams: period, key-letter evenness, first-difference evenness, and the pooled difference-law LLR test
// against the unsolved text (the C++ port of sim/exp6 with plain English plaintext law; c = p + k, p - k, k - p).
#include <cmath>
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main(int argc, char** argv) {
    Corpus C(TR); auto eng = english(EN, 400000);
    std::vector<double> D(N, 0); for (size_t i = 1; i < eng.size(); i++) D[((eng[i] - eng[i - 1]) % N + N) % N]++; for (auto& x : D) x /= eng.size() - 1;
    std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<std::vector<double>> obs; for (int s : U) { auto [a, b] = C.seg_range(s); std::vector<double> h(N, 0); for (int i = a + 1; i < b; i++) h[((C.runes[i] - C.runes[i - 1]) % N + N) % N]++; obs.push_back(h); }
    std::printf("%-16s %7s %8s %8s | pooled diff-LLR per convention (alt expectation ~ n*KL)\n", "stream", "period", "keyIoC", "dkChi2");
    for (int ai = 1; ai < argc; ai++) {
        std::string nm = argv[ai]; size_t M = 20000; auto k = stream(nm, M);
        int per = 0; for (int t = 1; t <= 4000 && !per; t++) { bool eq = true; for (size_t i = 0; i + t < 8000 && eq; i++) eq = k[i] == k[i + t]; if (eq) per = t; }
        std::vector<double> kc(N, 0), dk(N, 0); for (size_t i = 0; i < M; i++) kc[k[i]]++; for (size_t i = 1; i < M; i++) dk[((k[i] - k[i - 1]) % N + N) % N]++;
        double kioc = 0; for (auto c : kc) kioc += c * (c - 1); kioc = kioc * N / ((double)M * (M - 1));
        double chi = 0, e = (M - 1.0) / N; for (auto c : dk) chi += (c - e) * (c - e) / e;
        std::printf("%-16s %7s %8.4f %8.0f |", nm.c_str(), per ? std::to_string(per).c_str() : "-", kioc, chi);
        for (auto [sp, sk] : std::vector<std::pair<int, int>>{{1, 1}, {1, -1}, {-1, 1}}) {
            std::vector<double> G(N); for (int i = 0; i < N; i++) G[i] = dk[i] / (M - 1);
            std::vector<double> P(N, 0); for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) P[((sp * a + sk * b) % N + N) % N] += D[a] * G[b];
            double s1 = 0; for (int d = 1; d < N; d++) s1 += P[d];
            double llr = 0, kl = 0, nn = 0; for (auto& h : obs) for (int d = 1; d < N; d++) { double q = P[d] / s1; llr += h[d] * std::log(q * 28); nn += h[d]; }
            for (int d = 1; d < N; d++) { double q = P[d] / s1; kl += q * std::log(q * 28); }
            std::printf("  obs %7.1f vs exp %6.1f", llr, nn * kl);
        }
        std::printf("\n");
    }
}
