// Community claim (RiskAverseTech cicada-ioc §42/§80/§82): inside words, c[i+6] = 24 - 2 c[i] (mod 29) holds 77 times vs 44 expected.
// Replicate: for within-word pairs at lag d = 1..10, count hits of every affine map y = a x + b (a 1..28, b 0..28; 812 maps),
// in both directions (later = f(earlier), earlier = f(later)). Report the claimed map, the best map per lag, and a family-wise
// null from shuffles (runes shuffled across the text keeping word lengths). Also: same map across word boundaries.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Best { double z; int d, a, b, dir; long hits; double exp; };
static Best scan(const std::vector<std::vector<int>>& W, int dmin, int dmax, long* claimed = nullptr) {
    Best B{-1e9, 0, 0, 0, 0, 0, 0};
    for (int d = dmin; d <= dmax; d++) {
        // joint counts of (x, y) for pairs inside words
        static long J[29][29]; for (auto& r : J) for (auto& v : r) v = 0; long n = 0;
        std::vector<long> mx(29, 0), my(29, 0);
        for (auto& w : W) for (size_t i = 0; i + d < w.size(); i++) { J[w[i]][w[i + d]]++; mx[w[i]]++; my[w[i + d]]++; n++; }
        for (int dir = 0; dir < 2; dir++) for (int a = 1; a < 29; a++) for (int b = 0; b < 29; b++) {
            long h = 0; double e = 0;
            for (int x = 0; x < 29; x++) { int y = ((a * x + b) % 29); if (dir == 0) { h += J[x][y]; e += (double)mx[x] * my[y] / n; } else { h += J[y][x]; e += (double)mx[y] * my[x] / n; } }
            double z = (h - e) / std::sqrt(e);
            if (claimed && d == 6 && dir == 0 && a == 27 && b == 24) *claimed = h;
            if (z > B.z) B = {z, d, a, b, dir, h, e};
        }
    }
    return B;
}
int main() {
    Corpus C(TR); std::vector<std::vector<int>> W; std::vector<int> all;
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); all.push_back(C.runes[i]); } }
    // claimed map at lag 6: y = 24 - 2x = 27x + 24
    { const int d = 6; long h = 0, n = 0; std::vector<long> mx(29, 0), my(29, 0); for (auto& w : W) for (size_t i = 0; i + d < w.size(); i++) { n++; mx[w[i]]++; my[w[i + d]]++; h += w[i + d] == ((24 - 2 * w[i]) % 29 + 29) % 29; }
      double e = 0; for (int x = 0; x < 29; x++) e += (double)mx[x] * my[((24 - 2 * x) % 29 + 29) % 29] / n;
      std::printf("claimed map c[i+6] = 24 - 2c[i], within words: %ld hits of %ld pairs, expected %.1f (z %.2f)\n", h, n, e, (h - e) / std::sqrt(e));
      // across words (pairs at distance 6 in the running text, not in one word)
      long hx = 0, nx = 0; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i + d < b; i++) if (C.word[i] != C.word[i + d]) { nx++; hx += C.runes[i + d] == ((24 - 2 * C.runes[i]) % 29 + 29) % 29; } }
      std::printf("same map across word boundaries: %ld of %ld, expected ~%.1f\n", hx, nx, nx / 29.0); }
    auto B = scan(W, 1, 10);
    std::printf("best of 812 maps x 2 directions x lags 1-10: lag %d, y = %d x + %d (%s), %ld hits vs %.1f, z %.2f\n", B.d, B.a, B.b, B.dir ? "earlier = f(later)" : "later = f(earlier)", B.hits, B.exp, B.z);
    for (int d = 1; d <= 10; d++) { auto b = scan(W, d, d); std::printf("  lag %2d best: y = %2d x + %2d dir %d  %3ld vs %5.1f  z %.2f\n", d, b.a, b.b, b.dir, b.hits, b.exp, b.z); }
    std::mt19937 rng(17); std::vector<double> nz, nz6; int ge = 0, ge6 = 0; const int T = 300;
    for (int t = 0; t < T; t++) { auto sh = all; std::shuffle(sh.begin(), sh.end(), rng); std::vector<std::vector<int>> R; size_t k = 0; for (auto& w : W) { R.push_back(std::vector<int>(sh.begin() + k, sh.begin() + k + w.size())); k += w.size(); }
        auto b = scan(R, 1, 10); nz.push_back(b.z); ge += b.z >= B.z; auto b6 = scan(R, 6, 6); nz6.push_back(b6.z); ge6 += b6.z >= scan(W, 6, 6).z; }
    std::sort(nz.begin(), nz.end()); std::sort(nz6.begin(), nz6.end());
    std::printf("shuffle null (%d): family-wise max z median %.2f, 95%% %.2f, 99%% %.2f -> p %.3f\n", T, nz[T / 2], nz[T * 95 / 100], nz[T * 99 / 100], (ge + 1.0) / (T + 1));
    std::printf("lag 6 only, max over maps: null median %.2f, 95%% %.2f -> p %.3f\n", nz6[T / 2], nz6[T * 95 / 100], (ge6 + 1.0) / (T + 1));
}
