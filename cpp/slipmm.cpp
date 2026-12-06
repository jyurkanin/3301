// Long-period repeating key under the leaky collision rule, tracked with an HMM (complements slipper).
// Key index of rune i is j(i) = i + S(i), S = cumulative skips. The rune under the same key letter one period later
// sits at i + P - s(i), s(i) = skips in between, which drifts slowly (+-1 steps). HMM over i with hidden s:
// emission "c_i == c_{i+P-s}" has prob ~0.066 (two English letters, any transposition) vs 1/29 under the null.
// Forward algorithm (scaled) gives LLR(P) = log P(c | period P) - log P(c | random). Compared with shuffled text.
//
//   slipmm <Pmin> <Pmax> [threads]
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const double RSKIP = 0.8 / 29;          // skips per rune
static const double PM = 0.066;                // match prob under the model
// SLIP_FILL=1 (attempts SLIP3): E56-style fillers (~1 rune in 11, random, no key consumed) push the same-key partner forward. Offset
// d = fillers - skips between the pair: prior normal, mean (RF - RSKIP) P, variance (RF + RSKIP) P; moves +-1 at rate 2 (RF + RSKIP).
// Plants then carry fillers as well.
static const bool FILLM = getenv("SLIP_FILL") != nullptr; static const double RF = 0.0909;

// SLIP_SHIFT=1 (attempts SLIP4): progressive key k_i = K[i mod P] + floor(i/P)*s; runes one key period apart differ by p' - p + s, so the
// emission is 29*QD[(c_j - c_i - s) mod 29] with QD the difference distribution of two independent English letters; max over s = 0..28.
static const bool SHIFTM = getenv("SLIP_SHIFT") != nullptr; static double QD[29]; static int BESTS[100000];
// SLIP_AFF=1 (attempts SLIP5): affine progression per period, k_{i+P} = m k_i + s, so c_j - m c_i - s = p' - m p; emission 29*QM[m][.] with
// QM[m][d] = P(p' - m p = d) for independent English letters; maximum over m = 1..28, s = 0..28. Plants use m = 3, s = 7.
static const bool AFFM = getenv("SLIP_AFF") != nullptr; static double QM[29][29]; static int BESTM[100000];
static double llr(const std::vector<int>& c, int P, int sh = 0, int mm = 1) {
    int n = c.size(); double mu = RSKIP * P; int smax = (int)(mu + 5 * std::sqrt(mu + 1) + 3); if (smax >= P) smax = P - 1;
    if (FILLM) { double m = (RF - RSKIP) * P, sd = std::sqrt((RF + RSKIP) * P); int lo = (int)std::floor(m - 5 * sd - 3), hi = (int)std::ceil(m + 5 * sd + 3); int ns = hi - lo + 1; double mv2 = 2 * (RF + RSKIP); if (mv2 > 0.9) mv2 = 0.9;
        std::vector<double> a(ns), b(ns); double tot = 0; for (int s = 0; s < ns; s++) { double d = lo + s; a[s] = std::exp(-0.5 * (d - m) * (d - m) / (sd * sd)); tot += a[s]; } for (auto& x : a) x /= tot;
        double ll = 0; const double em1 = PM * N, em0 = (1 - PM) / (1 - 1.0 / N);
        for (int i = 0; i < n; i++) { double z = 0; for (int s = 0; s < ns; s++) { long j = i + P + lo + s; double e = (j >= 0 && j < n) ? (SHIFTM ? 29 * QM[mm][((c[j] - mm * c[i] - sh) % 29 + 29) % 29] : (c[i] == c[j] ? em1 : em0)) : 1.0; a[s] *= e; z += a[s]; } ll += std::log(z); for (auto& x : a) x /= z;
            for (int s = 0; s < ns; s++) { double v = a[s] * (1 - mv2); if (s > 0) v += a[s - 1] * mv2 / 2; if (s + 1 < ns) v += a[s + 1] * mv2 / 2; b[s] = v; } std::swap(a, b); }
        return ll; }
    double mv = 2 * RSKIP;                       // rate of +-1 moves of s
    std::vector<double> a(smax + 1), b(smax + 1);
    // prior on s: Poisson(mu)
    double tot = 0; for (int s = 0; s <= smax; s++) { a[s] = std::exp(-mu + s * std::log(mu + 1e-12) - std::lgamma(s + 1.0)); tot += a[s]; } for (auto& x : a) x /= tot;
    double ll = 0; const double em1 = PM * N, em0 = (1 - PM) / (1 - 1.0 / N);
    for (int i = 0; i < n; i++) {
        // emission
        double z = 0; for (int s = 0; s <= smax; s++) { int j = i + P - s; double e = (j < n) ? (c[i] == c[j] ? em1 : em0) : 1.0; a[s] *= e; z += a[s]; }
        ll += std::log(z); for (auto& x : a) x /= z;
        // transition
        for (int s = 0; s <= smax; s++) { double v = a[s] * (1 - mv); if (s > 0) v += a[s - 1] * mv / 2; if (s < smax) v += a[s + 1] * mv / 2; b[s] = v; }
        std::swap(a, b);
    }
    return ll;
}
static void run(const char* label, const std::vector<int>& c, int Pmin, int Pmax, int nth, bool verbose) {
    std::vector<double> L(Pmax + 1, 0); std::atomic<int> nx{Pmin};
    std::vector<std::thread> th; for (int t = 0; t < nth; t++) th.emplace_back([&] { for (int P; (P = nx++) <= Pmax;) { if (!SHIFTM) { L[P] = llr(c, P); continue; } double b = -1e18; for (int mm = 1; mm < (AFFM ? 29 : 2); mm++) for (int sh = 0; sh < 29; sh++) { double v = llr(c, P, sh, mm); if (v > b) { b = v; BESTS[P] = sh; BESTM[P] = mm; } } L[P] = b; } }); for (auto& t : th) t.join();
    std::vector<std::pair<double, int>> v; for (int P = Pmin; P <= Pmax; P++) v.push_back({L[P], P}); std::sort(v.rbegin(), v.rend());
    std::printf("%s: best LLR", label); for (int i = 0; i < (verbose ? 5 : 3); i++) { std::printf("  %.1f (P %d", v[i].first, v[i].second); if (SHIFTM) std::printf(" m %d s %d", BESTM[v[i].second], BESTS[v[i].second]); std::printf(")"); } std::printf("\n"); std::fflush(stdout);
}
int main(int argc, char** argv) {
    int Pmin = std::stoi(argv[1]), Pmax = std::stoi(argv[2]), nth = argc > 3 ? std::stoi(argv[3]) : 16;
    Corpus C(TR); { auto e = english(EN, 200000); double f[29] = {0}; for (int r : e) f[r] += 1.0 / e.size(); for (int d = 0; d < 29; d++) { QD[d] = 0; for (int p = 0; p < 29; p++) QD[d] += f[p] * f[(p + d) % 29]; } for (int m = 1; m < 29; m++) for (int p = 0; p < 29; p++) for (int q = 0; q < 29; q++) QM[m][((q - m * p) % 29 + 29) % 29] += f[p] * f[q]; }
    std::vector<int> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); U.insert(U.end(), C.runes.begin() + a, C.runes.begin() + b); }
    run("unsolved", U, Pmin, Pmax, nth, true);
    std::mt19937 rng(21); int NSH = getenv("SLIP_NSH") ? atoi(getenv("SLIP_NSH")) : 30; for (int t = 0; t < NSH; t++) { auto S = U; std::shuffle(S.begin(), S.end(), rng); char l[32]; std::snprintf(l, sizeof l, "shuffled %d", t); run(l, S, Pmin, Pmax, nth, false); }
    auto eng = english(EN, 20000); std::uniform_real_distribution<double> Uu(0, 1);
    for (int P : {30, 60, 100, 150, 250, 500, 500, 500, 1000, 1000, 1000, 1000, 1000, 2000, 2000, 2000, 2000, 2000, 4000, 4000, 4000, 8000, 8000, 8000}) { if (P < Pmin || P > Pmax) continue;
        std::vector<int> p(eng.begin(), eng.begin() + U.size()); for (size_t b = 0; b + 50 <= p.size(); b += 50) std::shuffle(p.begin() + b, p.begin() + b + 50, rng);
        std::vector<int> key(P); for (auto& k : key) k = rng() % N; std::vector<int> c; long j = 0; int prev = -1;
        for (int x : p) { if (FILLM && Uu(rng) < RF) { int f; do f = rng() % N; while (f == prev); c.push_back(f); prev = f; } if (AFFM && key.size() == (size_t)P) { key.resize(40000); for (size_t q = P; q < key.size(); q++) key[q] = (3 * key[q - P] + 7) % N; } auto kv = [&](long jj) { return AFFM ? key[jj] : (int)((key[jj % P] + (SHIFTM ? (jj / P) * 7 : 0)) % N); }; int y = (x + kv(j)) % N; if (y == prev && Uu(rng) < 0.8) { j++; y = (x + kv(j)) % N; } c.push_back(y); prev = y; j++; }
        c.resize(p.size());
        char l[32]; std::snprintf(l, sizeof l, "planted P=%d", P); run(l, c, Pmin, Pmax, nth, false); }
}
