// Order-2 linear-recurrence key (attempts LRS1). A key k_i = a*k_(i-j1) + b*k_(i-j2) + e (mod 29) is flat (passes RK1) and is not one
// cipher-feedback term (RK2). Its annihilator applied to the cipher, d_i = c_i - a*c_(i-j1) - b*c_(i-j2), cancels the key under any sign
// convention and leaves +-(p_i - a*p_(i-j1) - b*p_(i-j2)) (+ const), whose IoC is above 1 for English. Scan 1 <= j1 < j2 <= 8, a, b = 1..28
// (21,952 cells) on the 8 unsolved segments (residual only within a segment). Calibration: English (Walden) under a random order-2 key with
// fillers (40% of words) and spend repair, same length: IoC at the true cell and the max-cell. Null: max over cells for flat keys, 30x.
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct Cell { double ioc; int j1, j2, a, b; };
static double cellioc(const std::vector<std::vector<int>>& S, int j1, int j2, int a, int b) { double h[29] = {0}, n = 0;
    for (auto& c : S) for (size_t i = j2; i < c.size(); i++) { int d = ((c[i] - a * c[i - j1] - b * c[i - j2]) % 29 + 29 * 29 * 2) % 29; h[d]++; n++; }
    double t = 0; for (double x : h) t += x * (x - 1); return 29.0 * t / (n * (n - 1)); }
static Cell scan(const std::vector<std::vector<int>>& S) { Cell best{0, 0, 0, 0, 0};
    for (int j2 = 2; j2 <= 8; j2++) for (int j1 = 1; j1 < j2; j1++) for (int a = 1; a < 29; a++) for (int b = 1; b < 29; b++) { double v = cellioc(S, j1, j2, a, b); if (v > best.ioc) best = {v, j1, j2, a, b}; }
    return best; }
int main() { Corpus C(TR); std::vector<std::vector<int>> S; std::vector<size_t> L; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); S.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); L.push_back(b - a); }
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); std::mt19937 rng(31); std::uniform_real_distribution<double> u(0, 1);
    auto plant = [&](int j1, int j2, int a, int b, int e, double fr) { std::vector<std::vector<int>> o; size_t wi = 1000 + rng() % 50000; for (size_t len : L) { std::vector<int> k(len * 2 + 20), c; for (int i = 0; i < j2; i++) k[i] = rng() % 29;
            for (size_t i = j2; i < k.size(); i++) k[i] = ((a * k[i - j1] + b * k[i - j2] + e) % 29 + 29) % 29; size_t j = 0; int prev = -1;
            while (c.size() < len) { auto& w = EW[wi++]; int Lw = w.size(); int fs = (Lw >= 2 && u(rng) < fr) ? (int)(rng() % (Lw + 1)) : -1;
                for (int i = 0; i <= Lw && c.size() < len; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); prev = x; } if (i == Lw) break;
                    int x = (w[i] + k[j]) % 29; if (x == prev && u(rng) < 0.81) { j++; x = (w[i] + k[j]) % 29; } j++; c.push_back(x); prev = x; } }
            o.push_back(c); } return o; };
    std::printf("calibration (English under an order-2 key, segment lengths as the pages):\n");
    for (double fr : {0.0, 0.4}) for (auto [j1, j2] : std::vector<std::pair<int, int>>{{1, 2}, {1, 3}, {2, 5}}) { int a = 1 + rng() % 28, b = 1 + rng() % 28, e = rng() % 29; auto P = plant(j1, j2, a, b, e, fr); Cell m = scan(P);
        std::printf("  fillers %.0f%%, lags (%d,%d) a %2d b %2d: true-cell IoC %.4f | max cell %.4f at (%d,%d) a %d b %d %s\n", fr * 100, j1, j2, a, b, cellioc(P, j1, j2, a, b), m.ioc, m.j1, m.j2, m.a, m.b, (m.j1 == j1 && m.j2 == j2 && m.a == a && m.b == b) ? "FOUND" : "missed"); std::fflush(stdout); }
    { auto P = plant(1, 2, 1, 1, 0, 0.4); Cell m = scan(P); std::printf("  fillers 40%%, Fibonacci key (1,2) a 1 b 1: true-cell IoC %.4f | max cell %.4f at (%d,%d) a %d b %d\n", cellioc(P, 1, 2, 1, 1), m.ioc, m.j1, m.j2, m.a, m.b); }
    std::vector<double> nv; for (int r = 0; r < 30; r++) { std::vector<std::vector<int>> o; for (size_t len : L) { std::vector<int> c; int prev = -1; for (size_t i = 0; i < len; i++) { int x = rng() % 29; if (x == prev && u(rng) < 0.81) x = rng() % 29; c.push_back(x); prev = x; } o.push_back(c); } nv.push_back(scan(o).ioc); }
    std::sort(nv.begin(), nv.end()); Cell r = scan(S); int ge = 0; for (double x : nv) ge += x >= r.ioc;
    std::printf("\npages: max cell IoC %.4f at lags (%d,%d) a %d b %d | flat-key null max over 21,952 cells: median %.4f, max %.4f (p %.3f)\n", r.ioc, r.j1, r.j2, r.a, r.b, nv[15], nv.back(), (ge + 1.0) / 31);
    std::printf("pages, Fibonacci cell (1,2) a 1 b 1: %.4f\n", cellioc(S, 1, 2, 1, 1)); }
