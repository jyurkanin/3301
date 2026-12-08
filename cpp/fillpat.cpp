// Filler-word patterns (attempts FPAT1). Hypothesis: whole filler words, with a roughly even length distribution, were mixed into the unsolved
// cipher text and carry a mark (prime GP sum, a residue, a first rune, a position...).
//  A. Mixture fit: unsolved word lengths = (1-f) x reference + f x Uniform[a..b]; reference = Cicada's solved plaintext word lengths (or English).
//     Likelihood-ratio vs f = 0, calibrated by parametric bootstrap (a new reference sample and a new unsolved sample drawn from the reference).
//  B. Pattern removal: for each predicate, remove the matching cipher words and score the kept words' length distribution under the reference
//     (mean log-likelihood per word, and the gain over the full text). Null: runes shuffled over the whole unsolved text and word lengths permuted
//     over positions (keeps unigrams, length counts and positional flags), predicate applied the same way. A filler mark would make the real gain
//     beat the null. Also reports the fraction removed and its excess over the null, and the removed words' length profile.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const int LM = 13;  // lengths 1..12, 13 = 13+
static bool isp(long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
static long rev(long n) { long r = 0; while (n) { r = r * 10 + n % 10; n /= 10; } return r; }
static bool isfib(long n) { long a = 1, b = 2; if (n == 1) return true; while (b < n) { long t = a + b; a = b; b = t; } return b == n; }
static bool issq(long n) { long r = std::lround(std::sqrt((double)n)); return r * r == n; }
static bool istri(long n) { long k = std::lround((std::sqrt(8.0 * n + 1) - 1) / 2); return k * (k + 1) / 2 == n; }
static int dsum(long n) { int s = 0; while (n) { s += n % 10; n /= 10; } return s; }
struct W { std::vector<int> r; int L; long S; int I; bool ls, le, ss, se, ps; int wi, pi, li; };
struct Pred { std::string name; std::function<bool(const W&)> f; };
static void fill(W& w) { w.L = w.r.size(); w.S = 0; w.I = 0; for (int x : w.r) { w.S += GP[x]; w.I += x; } }
static int lb(int L) { return std::min(L, LM); }
int main() { Corpus C(TR); std::mt19937_64 rng(3301);
    auto uns = [](int s) { return s == 7 || s == 8 || s == 9 || s == 11 || s == 12 || s == 13 || s == 14 || s == 15; };
    std::vector<W> U; std::vector<double> ref(LM + 1, 0.5), eng(LM + 1, 0.5); double nref = 0, neng = 0; std::vector<int> refL;
    for (int s = 0; s <= 17; s++) { std::pair<int, int> rg; try { rg = C.seg_range(s); } catch (...) { continue; } auto [a, b] = rg; if (b <= a) continue; int st = a, wi = 0, pi = 0, li = 0;
        for (int i = a; i < b; i++) if (i + 1 == b || C.word[i + 1] != C.word[i]) { int L = i + 1 - st;
                if (uns(s)) { W w; w.r.assign(C.runes.begin() + st, C.runes.begin() + i + 1); fill(w);
                    w.ls = st == a || C.line[st - 1] != C.line[st]; w.le = i + 1 == b || C.line[i + 1] != C.line[i];
                    w.ss = st == a || C.clause[st - 1] != C.clause[st]; w.se = i + 1 == b || C.clause[i + 1] != C.clause[i]; w.ps = st == a || C.page[st - 1] != C.page[st];
                    if (w.ps) pi = 0; if (w.ls) li = 0; w.wi = wi++; w.pi = pi++; w.li = li++; U.push_back(w); }
                else { ref[lb(L)]++; nref++; refL.push_back(lb(L)); } st = i + 1; } }
    for (auto& t : tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt"))) { auto p = translit(t, 0); if (p.empty()) continue; eng[lb(p.size())]++; neng++; }
    { double z = 0; for (int L = 1; L <= LM; L++) z += ref[L]; for (int L = 1; L <= LM; L++) ref[L] /= z; z = 0; for (int L = 1; L <= LM; L++) z += eng[L]; for (int L = 1; L <= LM; L++) eng[L] /= z; }
    int n = U.size(); std::vector<double> hu(LM + 1, 0); for (auto& w : U) hu[lb(w.L)]++;
    std::printf("%d unsolved words, reference %0.f solved-Cicada words, %0.f English words\n\n", n, nref, neng);
    // ---------------- A. mixture fit
    auto fit = [&](const std::vector<double>& h, const std::vector<double>& R, double& bf, int& ba, int& bb) { double l0 = 0; for (int L = 1; L <= LM; L++) l0 += h[L] * std::log(R[L]);
        double best = l0; bf = 0; ba = bb = 0;
        for (int a = 1; a <= LM; a++) for (int b = a; b <= LM; b++) for (int fi = 1; fi <= 120; fi++) { double f = fi * 0.005, l = 0;
                    for (int L = 1; L <= LM; L++) if (h[L] > 0) l += h[L] * std::log((1 - f) * R[L] + (L >= a && L <= b ? f / (b - a + 1) : 0)); if (l > best) { best = l; bf = f; ba = a; bb = b; } }
        return best - l0; };
    for (int which = 0; which < 2; which++) { auto& R = which ? eng : ref; double bf; int ba, bb; double lr = fit(hu, R, bf, ba, bb);
        std::printf("A. mixture vs %s: best filler share %.3f, uniform over lengths %d..%d%s, log-LR %.2f\n", which ? "English" : "solved Cicada", bf, ba, bb, bb == LM ? "+" : "", lr);
        std::vector<double> nul; for (int r = 0; r < 300; r++) { std::vector<double> R2(LM + 1, 0.5), h2(LM + 1, 0); std::discrete_distribution<int> D(R.begin() + 1, R.end());
            if (!which) { for (int k = 0; k < nref; k++) R2[1 + D(rng)]++; double z = 0; for (int L = 1; L <= LM; L++) z += R2[L]; for (int L = 1; L <= LM; L++) R2[L] /= z; } else R2 = R;
            for (int k = 0; k < n; k++) h2[1 + D(rng)]++; double f2; int a2, b2; nul.push_back(fit(h2, R2, f2, a2, b2)); }
        std::sort(nul.begin(), nul.end()); int ge = 0; for (double x : nul) ge += x >= lr;
        std::printf("   bootstrap null log-LR: median %.2f, 95%% %.2f, 99%% %.2f, max %.2f -> p = %.3f\n", nul[150], nul[285], nul[297], nul[299], (ge + 1) / 301.0);
        // implied kept distribution at the best fit
        std::printf("   L    obs%%   ref%%   implied real%%  implied filler count\n");
        for (int L = 1; L <= LM; L++) { double fl = (L >= ba && L <= bb) ? bf / (bb - ba + 1) * n : 0; std::printf("   %2d%s %5.1f  %5.1f  %5.1f          %5.0f\n", L, L == LM ? "+" : " ", 100 * hu[L] / n, 100 * R[L], 100 * (hu[L] - fl) / (n - bf * n), fl); }
        std::printf("\n"); }
    // ---------------- A2. which filler model explains the lengths best (vs solved Cicada): whole uniform words, per-rune inserted runes, per-word extra runes
    { auto conv = [&](int kind, double p, double f, int a, int b) { std::vector<double> q(LM + 1, 0);
            for (int L = 1; L <= LM; L++) { // true length L (13 treated as 13)
                std::vector<double> ex(30, 0); if (kind == 1) { double c = 1; for (int k = 0; k <= L; k++) { ex[k] = c * std::pow(p, k) * std::pow(1 - p, L - k); c = c * (L - k) / (k + 1); } }
                else if (kind == 2) { double t = std::exp(-p); for (int k = 0; k < 30; k++) { ex[k] = t; t *= p / (k + 1); } } else ex[0] = 1;
                for (int k = 0; k < 30; k++) q[lb(L + k)] += (1 - f) * ref[L] * ex[k]; }
            if (f > 0) for (int L = a; L <= b; L++) q[L] += f / (b - a + 1);
            double l = 0; for (int L = 1; L <= LM; L++) l += hu[L] * std::log(q[L]); return l; };
        double l0 = conv(0, 0, 0, 1, 1); std::printf("A2. filler models vs solved-Cicada lengths (log-lik gain over no filler; AIC penalty = params)\n");
        double b1 = -1e18, p1 = 0; for (int i = 1; i <= 400; i++) { double l = conv(1, i * 0.001, 0, 1, 1); if (l > b1) { b1 = l; p1 = i * 0.001; } }
        double b2 = -1e18, p2 = 0; for (int i = 1; i <= 400; i++) { double l = conv(2, i * 0.005, 0, 1, 1); if (l > b2) { b2 = l; p2 = i * 0.005; } }
        double b3 = -1e18, f3 = 0, q3 = 0; int a3 = 0, c3 = 0; for (int a = 1; a <= LM; a++) for (int b = a; b <= LM; b++) for (int fi = 1; fi <= 60; fi++) { double f = fi * 0.005, l = conv(0, 0, f, a, b); if (l > b3) { b3 = l; f3 = f; a3 = a; c3 = b; } }
        double b4 = -1e18, p4 = 0, f4 = 0; int a4 = 0, c4 = 0; for (int i = 0; i <= 100; i += 2) for (int a = 1; a <= LM; a++) for (int b = a; b <= LM; b++) for (int fi = 0; fi <= 50; fi += 2) {
                        double f = fi * 0.005, l = conv(1, i * 0.001 + 1e-9, f, a, b); if (l > b4) { b4 = l; p4 = i * 0.001; f4 = f; a4 = a; c4 = b; } }
        std::printf("   per-rune inserted runes, rate %.3f per rune:       gain %6.2f (1 param, AIC gain %6.2f)\n", p1, b1 - l0, b1 - l0 - 1);
        std::printf("   per-word Poisson extra runes, mean %.3f per word:  gain %6.2f (1 param, AIC gain %6.2f)\n", p2, b2 - l0, b2 - l0 - 1);
        std::printf("   whole filler words, %.3f uniform over %d..%d:     gain %6.2f (3 params, AIC gain %6.2f)\n", f3, a3, c3, b3 - l0, b3 - l0 - 3);
        std::printf("   both: runes at %.3f + words %.3f over %d..%d:      gain %6.2f (4 params, AIC gain %6.2f)\n\n", p4, f4, a4, c4, b4 - l0, b4 - l0 - 4); (void)q3; }
    // ---------------- B. predicates
    std::vector<Pred> P;
    auto add = [&](std::string nm, std::function<bool(const W&)> f) { P.push_back({nm, f}); };
    add("S prime", [](const W& w) { return isp(w.S); }); add("S composite", [](const W& w) { return !isp(w.S); });
    add("S emirp", [](const W& w) { return isp(w.S) && isp(rev(w.S)) && rev(w.S) != w.S; }); add("S palindrome", [](const W& w) { return rev(w.S) == w.S; });
    add("S square", [](const W& w) { return issq(w.S); }); add("S triangular", [](const W& w) { return istri(w.S); }); add("S Fibonacci", [](const W& w) { return isfib(w.S); });
    add("S semiprime", [](const W& w) { long s = w.S; for (long d = 2; d * d <= s; d++) if (s % d == 0) return isp(s / d); return false; });
    add("S is a GP prime", [](const W& w) { for (int g : GP) if (g == w.S) return true; return false; });
    add("S digit-sum prime", [](const W& w) { return isp(dsum(w.S)); }); add("S reversed prime", [](const W& w) { return isp(rev(w.S)); });
    add("S divides 3301*k? (3301%S==0 or S%3301==0)", [](const W& w) { return 3301 % w.S == 0 || w.S % 3301 == 0; });
    add("I prime", [](const W& w) { return isp(w.I); }); add("I+L prime", [](const W& w) { return isp(w.I + w.L); });
    for (int m : {2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 29}) for (int r = 0; r < m; r++) add("S%" + std::to_string(m) + "==" + std::to_string(r), [m, r](const W& w) { return w.S % m == r; });
    for (int r = 0; r < 29; r++) add("I%29==" + std::to_string(r), [r](const W& w) { return w.I % 29 == r; });
    for (int d = 0; d < 10; d++) add("S ends in " + std::to_string(d), [d](const W& w) { return w.S % 10 == d; });
    add("S%29==L", [](const W& w) { return w.S % 29 == w.L % 29; }); add("I%29==L", [](const W& w) { return w.I % 29 == w.L % 29; });
    add("S%L==0", [](const W& w) { return w.S % w.L == 0; }); add("I%L==0", [](const W& w) { return w.I % w.L == 0; });
    for (int r = 0; r < 29; r++) { add(std::string("first ") + LAT[r], [r](const W& w) { return w.r[0] == r; }); add(std::string("last ") + LAT[r], [r](const W& w) { return w.r.back() == r; });
        add(std::string("contains ") + LAT[r], [r](const W& w) { return std::find(w.r.begin(), w.r.end(), r) != w.r.end(); });
        add(std::string("lacks ") + LAT[r] + " (L>=4)", [r](const W& w) { return w.L >= 4 && std::find(w.r.begin(), w.r.end(), r) == w.r.end(); }); }
    add("first==last", [](const W& w) { return w.L > 1 && w.r[0] == w.r.back(); }); add("doublet inside", [](const W& w) { for (int i = 1; i < w.L; i++) if (w.r[i] == w.r[i - 1]) return true; return false; });
    add("palindrome", [](const W& w) { if (w.L < 2) return false; for (int i = 0; i < w.L / 2; i++) if (w.r[i] != w.r[w.L - 1 - i]) return false; return true; });
    add("repeated rune", [](const W& w) { std::vector<int> c(29, 0); for (int x : w.r) if (c[x]++) return true; return false; });
    add("all runes distinct (L>=4)", [](const W& w) { if (w.L < 4) return false; std::vector<int> c(29, 0); for (int x : w.r) if (c[x]++) return false; return true; });
    add("ascending", [](const W& w) { if (w.L < 2) return false; for (int i = 1; i < w.L; i++) if (w.r[i] <= w.r[i - 1]) return false; return true; });
    add("descending", [](const W& w) { if (w.L < 2) return false; for (int i = 1; i < w.L; i++) if (w.r[i] >= w.r[i - 1]) return false; return true; });
    add("first+last%29==0", [](const W& w) { return (w.r[0] + w.r.back()) % 29 == 0; }); add("first==L-1 index", [](const W& w) { return w.r[0] == w.L - 1; });
    add("all GP primes of runes odd-indexed", [](const W& w) { for (int x : w.r) if (x % 2 == 0) return false; return true; });
    add("all runes even-indexed", [](const W& w) { for (int x : w.r) if (x % 2) return false; return true; });
    add("product GP %29==1", [](const W& w) { long p = 1; for (int x : w.r) p = p * GP[x] % 29; return p == 1; });
    add("xor GP ==0", [](const W& w) { int x = 0; for (int r : w.r) x ^= GP[r]; return x == 0; }); add("xor GP prime", [](const W& w) { int x = 0; for (int r : w.r) x ^= GP[r]; return isp(x); });
    add("alt sum %29==0", [](const W& w) { int s = 0; for (int i = 0; i < w.L; i++) s += i % 2 ? -w.r[i] : w.r[i]; return ((s % 29) + 29) % 29 == 0; });
    add("max rune index >= 26", [](const W& w) { return *std::max_element(w.r.begin(), w.r.end()) >= 26; });
    add("min rune index <= 2", [](const W& w) { return *std::min_element(w.r.begin(), w.r.end()) <= 2; });
    // positional
    add("line start", [](const W& w) { return w.ls; }); add("line end", [](const W& w) { return w.le; }); add("sentence start", [](const W& w) { return w.ss; });
    add("sentence end", [](const W& w) { return w.se; }); add("page start", [](const W& w) { return w.ps; });
    add("seg word index prime", [](const W& w) { return isp(w.wi); }); add("page word index prime", [](const W& w) { return isp(w.pi); });
    add("line word index prime", [](const W& w) { return isp(w.li); }); add("seg word index Fibonacci", [](const W& w) { return w.wi > 0 && isfib(w.wi); });
    add("seg word index+1 prime", [](const W& w) { return isp(w.wi + 1); }); add("page word index+1 prime", [](const W& w) { return isp(w.pi + 1); });
    for (int k = 2; k <= 7; k++) for (int r = 0; r < k; r++) add("seg word idx%" + std::to_string(k) + "==" + std::to_string(r), [k, r](const W& w) { return w.wi % k == r; });
    for (int k = 2; k <= 5; k++) for (int r = 0; r < k; r++) add("line word idx%" + std::to_string(k) + "==" + std::to_string(r), [k, r](const W& w) { return w.li % k == r; });
    // combos with S prime
    add("S prime & line start", [](const W& w) { return isp(w.S) && w.ls; }); add("S prime & sentence end", [](const W& w) { return isp(w.S) && w.se; });
    add("S prime & seg idx prime", [](const W& w) { return isp(w.S) && isp(w.wi); }); add("S%29==0 or S prime", [](const W& w) { return w.S % 29 == 0 || isp(w.S); });
    int NP = P.size();
    // statistics for one word list: per predicate: removed count, kept mean LL (ref), gain over all-words mean LL, kept LL (English)
    std::vector<double> lr(LM + 1), le(LM + 1); for (int L = 1; L <= LM; L++) { lr[L] = std::log(ref[L]); le[L] = std::log(eng[L]); }
    auto stats = [&](const std::vector<W>& V, std::vector<std::array<double, 4>>& o) { o.assign(NP, {0, 0, 0, 0}); double all = 0; for (auto& w : V) all += lr[lb(w.L)]; all /= V.size();
        for (int p = 0; p < NP; p++) { double rm = 0, kl = 0, ke = 0, nk = 0; for (auto& w : V) { if (P[p].f(w)) rm++; else { kl += lr[lb(w.L)]; ke += le[lb(w.L)]; nk++; } }
            o[p] = {rm / V.size(), nk ? kl / nk : 0, nk ? kl / nk - all : 0, nk ? ke / nk : 0}; } };
    std::vector<std::array<double, 4>> real; stats(U, real);
    const int R = 400; std::vector<std::vector<std::array<double, 4>>> nul(R);
    std::vector<int> allr; std::vector<int> lens; for (auto& w : U) { for (int x : w.r) allr.push_back(x); lens.push_back(w.L); }
    for (int r = 0; r < R; r++) { std::shuffle(allr.begin(), allr.end(), rng); std::shuffle(lens.begin(), lens.end(), rng); std::vector<W> V = U; size_t q = 0;
        for (size_t k = 0; k < V.size(); k++) { V[k].r.assign(allr.begin() + q, allr.begin() + q + lens[k]); q += lens[k]; fill(V[k]); } stats(V, nul[r]); }
    struct Row { int p; double zg, zf, ze; };
    std::vector<Row> rows;
    for (int p = 0; p < NP; p++) { double m[4] = {0}, v[4] = {0}; for (auto& x : nul) for (int k = 0; k < 4; k++) m[k] += x[p][k] / R; for (auto& x : nul) for (int k = 0; k < 4; k++) v[k] += (x[p][k] - m[k]) * (x[p][k] - m[k]) / R;
        auto z = [&](int k) { return v[k] > 1e-15 ? (real[p][k] - m[k]) / std::sqrt(v[k]) : 0.0; }; rows.push_back({p, z(2), z(0), z(3)}); }
    double all = 0; for (auto& w : U) all += lr[lb(w.L)]; all /= n; double refself = 0; for (int L = 1; L <= LM; L++) refself += ref[L] * lr[L];
    std::printf("B. %d predicates, null = %d rune/length shuffles. Mean log-lik per word under solved-Cicada lengths: all unsolved words %.4f, reference itself %.4f\n", NP, R, all, refself);
    { double lo = 0, hi = 8; for (int it = 0; it < 60; it++) { double m = (lo + hi) / 2; if (std::erfc(m / std::sqrt(2.0)) > 0.05 / NP) lo = m; else hi = m; }
        std::printf("   (Bonferroni 5%% over %d predicates: |z| > %.2f)\n", NP, lo); }
    auto show = [&](const char* title, std::function<bool(const Row&, const Row&)> cmp, int k) { auto v = rows; std::sort(v.begin(), v.end(), cmp);
        std::printf("\n   %s\n   %-40s removed  (null)   kept LL   gain    z(gain)  z(removed)  z(EnglishLL)\n", title, "predicate");
        for (int i = 0; i < k && i < (int)v.size(); i++) { int p = v[i].p; double mf = 0; for (auto& x : nul) mf += x[p][0] / R;
            std::printf("   %-40s %5.1f%%  (%5.1f%%)  %.4f  %+.4f  %+6.2f   %+6.2f      %+6.2f\n", P[p].name.c_str(), 100 * real[p][0], 100 * mf, real[p][1], real[p][2], v[i].zg, v[i].zf, v[i].ze); } };
    show("top 25 by z(gain): removing these words makes the rest look most like Cicada's word lengths", [](const Row& a, const Row& b) { return a.zg > b.zg; }, 25);
    show("top 15 by z(removed): predicates matched more often than chance", [](const Row& a, const Row& b) { return a.zf > b.zf; }, 15);
    show("bottom 10 by z(removed)", [](const Row& a, const Row& b) { return a.zf < b.zf; }, 10);
    // z distribution sanity: how many beyond 3
    int g3 = 0, f3 = 0; for (auto& r : rows) { g3 += std::fabs(r.zg) > 3; f3 += std::fabs(r.zf) > 3; } std::printf("\n   |z(gain)|>3: %d of %d, |z(removed)|>3: %d of %d (expected ~%.1f each)\n", g3, NP, f3, NP, NP * 0.0027);
    // removed-length profile of top 5 by gain
    auto v = rows; std::sort(v.begin(), v.end(), [](const Row& a, const Row& b) { return a.zg > b.zg; });
    std::printf("\n   length profile of removed / kept words for the top 5 by gain (and the reference):\n   L  ");
    for (int i = 0; i < 5; i++) std::printf(" | %-22.22s", P[v[i].p].name.c_str()); std::printf(" | ref%%\n");
    std::vector<std::vector<double>> hr(5, std::vector<double>(LM + 1, 0)), hk = hr; std::vector<double> nr(5, 0), nk(5, 0);
    for (int i = 0; i < 5; i++) for (auto& w : U) if (P[v[i].p].f(w)) { hr[i][lb(w.L)]++; nr[i]++; } else { hk[i][lb(w.L)]++; nk[i]++; }
    for (int L = 1; L <= LM; L++) { std::printf("   %2d ", L); for (int i = 0; i < 5; i++) std::printf(" | rm %5.1f%% kept %5.1f%%", 100 * hr[i][L] / nr[i], 100 * hk[i][L] / nk[i]); std::printf(" | %5.1f\n", 100 * ref[L]); }
}
