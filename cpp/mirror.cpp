// Mirrored ("Mobius") key reuse (attempts MIR1). Clues: MOBIUS and OBSCURA in the 1033 square, both squares 180-degree symmetric, the
// mirrored 5-dot figure, image 05 = file + reversed file. If unit B was enciphered with unit A's key run backwards, A forward and B reversed
// line up with English plaintext coincidence (~0.066) instead of 1/29 wherever the key coincides. Fillers and skips shift the alignment, so
// the test is a local alignment (Smith-Waterman): match +ln(.066/.0345), mismatch ln(.934/.9655), a shift costs G. Every pair of the 8
// unsolved segments, A forward vs B reversed, plus each segment against its own reverse (a palindromic key inside a segment; cells within
// 20 runes of the trivial self-pairing excluded), and A vs B forward for comparison (free offset, unlike R3). Null: B's runes shuffled (20x)
// -> z of the best local score. Plant: English under the E56w+n rule with B's key = A's key reversed.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const double MA = std::log(0.066 / 0.0345), MI = std::log(0.934 / 0.9655), G = -2.5;
// self: a and b are the same sequence reversed; exclude cells where a[i] and b[j] are the same rune position or near it
static double sw(const std::vector<int>& a, const std::vector<int>& b, bool self) { int n = a.size(), m = b.size(); std::vector<double> prev(m + 1, 0), cur(m + 1, 0); double best = 0;
    for (int i = 1; i <= n; i++) { cur[0] = 0; for (int j = 1; j <= m; j++) { if (self && std::abs((i - 1) - (m - j)) < 20) { cur[j] = 0; continue; }
            double v = std::max({0.0, prev[j - 1] + (a[i - 1] == b[j - 1] ? MA : MI), prev[j] + G, cur[j - 1] + G}); cur[j] = v; if (v > best) best = v; } std::swap(prev, cur); }
    return best; }
int main() {
    Corpus C(TR); std::vector<std::vector<int>> U; std::vector<int> segs = {7, 8, 9, 11, 12, 13, 14, 15};
    for (int s : segs) { auto [a, b] = C.seg_range(s); U.push_back(std::vector<int>(C.runes.begin() + a, C.runes.begin() + b)); }
    for (size_t i = 0; i < U.size(); i++) std::printf("seg %d: %zu runes\n", segs[i], U[i].size());
    auto test = [&](const std::vector<int>& A, const std::vector<int>& B, bool rev, bool self, std::mt19937& rng, double& z) { std::vector<int> b = B; if (rev) std::reverse(b.begin(), b.end()); double r = sw(A, b, self);
        std::vector<double> nv; for (int k = 0; k < 20; k++) { auto s = b; std::shuffle(s.begin(), s.end(), rng); nv.push_back(sw(A, s, false)); } double m = 0, v = 0; for (double x : nv) m += x; m /= nv.size(); for (double x : nv) v += (x - m) * (x - m); double sd = std::sqrt(v / (nv.size() - 1)); z = (r - m) / sd; return r; };
    // plant
    { auto EW = english_words(EN); std::mt19937 rng(1); std::uniform_real_distribution<double> u(0, 1); std::vector<int> key(4000); for (auto& k : key) k = rng() % 29;
        for (double FR : {0.0, 0.4}) for (int n : {300, 600, 1200}) { std::vector<int> ka(key.begin(), key.begin() + n + 200); std::vector<int> kb(ka.rbegin(), ka.rend());
            auto encK = [&](size_t w0, const std::vector<int>& K) { std::vector<int> c; long j = 0; int prev = -1; for (size_t w = w0; (int)c.size() < n; w++) { auto& pw = EW[w]; int L = pw.size(); int fs = (L >= 2 && u(rng) < FR) ? rng() % (L + 1) : -1;
                    for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); prev = x; } if (i == L) break; int x = (pw[i] + K[j]) % 29; if (x == prev && u(rng) < 0.81) { j++; x = (pw[i] + K[j]) % 29; } j++; c.push_back(x); prev = x; } } c.resize(n); return c; };
            auto A = encK(1000, ka), B = encK(90000, kb); double z; std::mt19937 r2(5); double s = test(A, B, true, false, r2, z); double zf; double sf = test(A, B, false, false, r2, zf);
            std::printf("plant n=%d (B keyed by A's key reversed, fillers %.1f, skips): mirrored score %.1f z %+.1f | forward %.1f z %+.1f\n", n, FR, s, z, sf, zf); } }
    std::printf("\npair                 mirrored (A vs B reversed)   forward (A vs B)\n"); std::fflush(stdout);
    std::vector<std::string> out(U.size() * U.size()); std::vector<std::thread> th; std::vector<std::pair<double, double>> Z(U.size() * U.size(), {0, 0});
    for (size_t a = 0; a < U.size(); a++) for (size_t b = a; b < U.size(); b++) th.emplace_back([&, a, b] { std::mt19937 rng(a * 31 + b); double zm, zf = 0; double sm = test(U[a], U[b], true, a == b, rng, zm); double sf = 0; if (a != b) sf = test(U[a], U[b], false, false, rng, zf);
        char buf[200]; std::snprintf(buf, sizeof buf, "seg %2d vs %2d%s   %7.1f z %+5.2f       %s", segs[a], segs[b], a == b ? " (self)" : "       ", sm, zm, a == b ? "-" : (std::to_string(sf).substr(0, 5) + " z " + std::to_string(zf).substr(0, 5)).c_str()); out[a * U.size() + b] = buf; Z[a * U.size() + b] = {zm, zf}; });
    for (auto& t : th) t.join(); double mx = -9, mf = -9; for (size_t a = 0; a < U.size(); a++) for (size_t b = a; b < U.size(); b++) { std::printf("%s\n", out[a * U.size() + b].c_str()); mx = std::max(mx, Z[a * U.size() + b].first); if (a != b) mf = std::max(mf, Z[a * U.size() + b].second); }
    std::printf("max z: mirrored %+.2f over 36 tests, forward %+.2f over 28 (the max of ~30 null z's is about +2.0 to +2.5)\n", mx, mf);
}
