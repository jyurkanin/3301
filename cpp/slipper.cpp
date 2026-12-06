// Repeating key of period P + leaky collision rule (key skips) + possibly a plaintext transposition.
// Skips desynchronise the key, so exact-lag period tests and repeated n-grams fail. But rune i and rune i+P+s
// (s = skips in between, ~Poisson) are under the same key letter: c_i == c_{i+P+s} with prob ~0.066 instead of 1/29.
// So coincidences vs lag show a broadened bump just above P. Smooth the coincidence count over windows of lags
// and look for the best z. Unigram-only argument, so it is blind to any plaintext transposition.
//
//   slipper [maxlag]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

static void scan(const char* label, const std::vector<int>& c, int maxlag) {
    std::vector<double> co(maxlag + 1, 0), nn(maxlag + 1, 0);
    for (int d = 2; d <= maxlag; d++) { for (size_t i = 0; i + d < c.size(); i++) co[d] += c[i] == c[i + d]; nn[d] = c.size() - d; }
    std::printf("%s:", label);
    for (int W : {1, 5, 15, 40}) {
        double best = -1e9; int bd = 0;
        for (int d = 2; d + W - 1 <= maxlag; d++) { double o = 0, e = 0; for (int k = 0; k < W; k++) { o += co[d + k]; e += nn[d + k] / 29.0; } double z = (o - e) / std::sqrt(e * (1 - 1 / 29.0)); if (z > best) { best = z; bd = d; } }
        // look-elsewhere: number of independent windows ~ maxlag / W
        std::printf("  W%-2d best z %.2f at lags %d-%d (expected max of %d windows ~%.1f)", W, best, bd, bd + W - 1, maxlag / W, std::sqrt(2 * std::log((double)maxlag / W)));
    }
    std::printf("\n");
}
int main(int argc, char** argv) {
    int maxlag = argc > 1 ? std::stoi(argv[1]) : 3000;
    Corpus C(TR);
    std::vector<int> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); U.insert(U.end(), C.runes.begin() + a, C.runes.begin() + b); }
    scan("unsolved", U, maxlag);
    { std::mt19937 r2(5); for (int t = 0; t < 8; t++) { auto S = U; std::shuffle(S.begin(), S.end(), r2); char l[32]; std::snprintf(l, sizeof l, "shuffled %d", t); scan(l, S, maxlag); } }
    // planted: English (shuffled in blocks of 50 = a transposition) + random repeating key of period P + collision rule q=0.8
    auto eng = english(EN, 20000); std::mt19937 rng(11); std::uniform_real_distribution<double> Uu(0, 1);
    for (int P : {50, 200, 500, 1000, 2000}) {
        std::vector<int> p(eng.begin(), eng.begin() + 12956);
        for (size_t b = 0; b + 50 <= p.size(); b += 50) std::shuffle(p.begin() + b, p.begin() + b + 50, rng);
        std::vector<int> key(P); for (auto& k : key) k = rng() % N;
        std::vector<int> c; long j = 0; int prev = -1;
        for (int x : p) { int y = (x + key[j % P]) % N; if (y == prev && Uu(rng) < 0.8) { j++; y = (x + key[j % P]) % N; } c.push_back(y); prev = y; j++; }
        char l[64]; std::snprintf(l, sizeof l, "planted P=%d", P); scan(l, c, maxlag);
    }
}
