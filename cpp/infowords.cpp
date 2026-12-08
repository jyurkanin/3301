// Information content of word values (attempts INF2; analysis list items 5-11, 17, 18). Value of a word = sum of the Gematria Primus primes
// of its runes (the method behind the 1033/3301 squares; WSUM1), variant: sum of rune indices. For each text, statistics of the word-value
// sequence are compared with a null that has the same word lengths but random runes (uniform, doublet rule q 0.81), 300 replicates:
//   coinc   value coincidence rate (two random words share a value), as a ratio to the null mean
//   G       goodness of fit of the value distribution per word length against the null's pooled distribution (lumpiness)
//   distinct number of distinct values
//   MIq     mutual information (bits) between consecutive words' value quantiles (4 bins per length, null-defined)
//   MI29    mutual information between consecutive values mod 29
//   PE3/PE4 permutation entropy (order 3/4) of the raw value sequence
//   prime, div29  shares of prime values / multiples of 29
//   ioc29   IoC x 29 of the values mod 29 (one rune per word)
// Texts: unsolved cipher; calibration: solved cipher, solved plaintext (same breaks), An End cipher (segment 16, totient key), English words
// (Walden); power plants: English encrypted with a flat key + E56 fillers (should look like the null), and "codebook" text where each
// cipher word is random runes chosen so the word's GP sum equals the plaintext word's GP sum (hypothesis: runes meaningless, values carry
// the message). Then sums over larger units (clause, line, page) for the unsolved text.
#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using Words = std::vector<std::vector<int>>;
static bool isprime(long v) { if (v < 2) return false; for (long d = 2; d * d <= v; d++) if (v % d == 0) return false; return true; }
static int MODE = 0;  // 0: GP prime sum, 1: index sum
static long val(const std::vector<int>& w) { long s = 0; for (int r : w) s += MODE ? r : GP[r]; return s; }
static std::mt19937 rng(2718);
static std::uniform_real_distribution<double> U01(0, 1);
static Words nullOf(const Words& W) { Words o; int prev = -1; for (auto& w : W) { std::vector<int> v(w.size()); for (auto& x : v) { x = rng() % 29; if (x == prev && U01(rng) < 0.81) x = rng() % 29; prev = x; } o.push_back(v); } return o; }
// null-defined quantile boundaries per length (filled once from many null words)
static std::map<int, std::vector<long>> QB;
static void buildQB() { for (int L = 1; L <= 20; L++) { std::vector<long> v; for (int k = 0; k < 20000; k++) { long s = 0; for (int i = 0; i < L; i++) s += MODE ? (int)(rng() % 29) : GP[rng() % 29]; v.push_back(s); } std::sort(v.begin(), v.end()); QB[L] = {v[5000], v[10000], v[15000]}; } }
static int qbin(const std::vector<int>& w) { int L = std::min<int>(w.size(), 20); if (L < 1) return 0; long s = val(w); auto& b = QB[L]; return (s > b[0]) + (s > b[1]) + (s > b[2]); }
static double mi(const std::vector<int>& a, const std::vector<int>& b, int K) { std::vector<double> j(K * K, 0), pa(K, 0), pb(K, 0); double n = a.size(); for (size_t i = 0; i < a.size(); i++) { j[a[i] * K + b[i]]++; pa[a[i]]++; pb[b[i]]++; } double m = 0; for (int x = 0; x < K; x++) for (int y = 0; y < K; y++) if (j[x * K + y] > 0) m += j[x * K + y] / n * std::log2(j[x * K + y] * n / (pa[x] * pb[y])); return m; }
static double permEnt(const std::vector<long>& v, int m) { std::map<std::vector<int>, double> c; double n = 0; for (size_t i = 0; i + m <= v.size(); i++) { std::vector<int> idx(m); for (int k = 0; k < m; k++) idx[k] = k; std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return v[i + a] < v[i + b]; }); c[idx]++; n++; } double h = 0; for (auto& [k, x] : c) h -= x / n * std::log2(x / n); return h; }
struct Stats { double coinc, G, distinct, MIq, MI29, PE3, PE4, prime, div29, ioc29; };
static const char* SN[] = {"coinc", "G", "distinct", "MIq", "MI29", "PE3", "PE4", "prime", "div29", "ioc29"};
static std::map<int, std::map<long, double>> POOL;  // per length: pooled null value distribution (probabilities)
static void buildPool(const Words& W) { POOL.clear(); std::map<int, double> tot; for (int k = 0; k < 200; k++) for (auto& w : nullOf(W)) { int L = std::min<int>(w.size(), 12); POOL[L][val(w)]++; tot[L]++; } for (auto& [L, m] : POOL) for (auto& [v, x] : m) x /= tot[L]; }
static Stats stats(const Words& W) { Stats s{}; std::vector<long> v; for (auto& w : W) v.push_back(val(w)); double n = v.size();
    std::map<long, double> c; for (long x : v) c[x]++; double t = 0; for (auto& [k, x] : c) t += x * (x - 1); s.coinc = t / (n * (n - 1)); s.distinct = c.size();
    // G per length against the pooled null distribution, bins merged so each expected count >= 5
    s.G = 0; std::map<int, std::vector<long>> byL; for (auto& w : W) byL[std::min<int>(w.size(), 12)].push_back(val(w));
    for (auto& [L, vs] : byL) { auto& P = POOL[L]; std::map<long, double> o; for (long x : vs) o[x]++; double cumE = 0, cumO = 0; for (auto& [x, p] : P) { cumE += p * vs.size(); cumO += o.count(x) ? o[x] : 0; if (cumE >= 5) { if (cumO > 0) s.G += 2 * cumO * std::log(cumO / cumE); s.G -= 0; s.G += 2 * (cumE - cumO); cumE = cumO = 0; } } }
    std::vector<int> qa, qb, ma, mb; for (size_t i = 0; i + 1 < W.size(); i++) { qa.push_back(qbin(W[i])); qb.push_back(qbin(W[i + 1])); ma.push_back(val(W[i]) % 29); mb.push_back(val(W[i + 1]) % 29); }
    s.MIq = mi(qa, qb, 4); s.MI29 = mi(ma, mb, 29); s.PE3 = permEnt(v, 3); s.PE4 = permEnt(v, 4);
    double pr = 0, d29 = 0, h[29] = {0}; for (long x : v) { pr += isprime(x); d29 += x % 29 == 0; h[x % 29]++; } s.prime = pr / n; s.div29 = d29 / n; double ic = 0; for (double x : h) ic += x * (x - 1); s.ioc29 = ic / (n * (n - 1)) * 29; return s; }
static double get(const Stats& s, int k) { const double* p = &s.coinc; return p[k]; }
static void report(const char* name, const Words& W, int NR = 300) { buildPool(W); Stats o = stats(W); std::vector<double> m(10, 0), s2(10, 0); for (int r = 0; r < NR; r++) { Stats x = stats(nullOf(W)); for (int k = 0; k < 10; k++) { m[k] += get(x, k) / NR; s2[k] += get(x, k) * get(x, k) / NR; } }
    std::printf("%-30s %5zu words |", name, W.size()); for (int k = 0; k < 10; k++) { double sd = std::sqrt(std::max(1e-18, s2[k] - m[k] * m[k])); std::printf(" %s %+.1f", SN[k], (get(o, k) - m[k]) / sd); } std::printf("\n");
    std::printf("%-30s       raw   | coinc %.5f (null %.5f, x%.2f)  distinct %.0f (%.0f)  MIq %.4f (%.4f)  MI29 %.4f (%.4f)  PE4 %.3f (%.3f)  prime %.3f (%.3f)\n", "", o.coinc, m[0], o.coinc / m[0], o.distinct, m[2], o.MIq, m[3], o.MI29, m[4], o.PE4, m[6], o.prime, m[7]); std::fflush(stdout); }
// codebook plant: random runes of length L' whose GP sum equals the target
static std::vector<int> withSum(int L, long T) { static std::map<std::pair<int, long>, double> memo; std::function<double(int, long)> ways = [&](int l, long t) -> double { if (l == 0) return t == 0; if (t < 2 * l || t > 109 * l) return 0; auto key = std::make_pair(l, t); auto it = memo.find(key); if (it != memo.end()) return it->second; double s = 0; for (int r = 0; r < 29; r++) s += ways(l - 1, t - (MODE ? r : GP[r])); return memo[key] = s; };
    if (ways(L, T) == 0) return {}; std::vector<int> o; long t = T; for (int l = L; l > 0; l--) { double tot = ways(l, t), u = U01(rng) * tot; for (int r = 0; r < 29; r++) { double w = ways(l - 1, t - (MODE ? r : GP[r])); if (u < w || r == 28) { if (w == 0) continue; o.push_back(r); t -= MODE ? r : GP[r]; break; } u -= w; } } return o; }
int main(int argc, char** argv) { MODE = argc > 1 ? std::atoi(argv[1]) : 0; buildQB(); Corpus C(TR);
    auto wordsOf = [&](std::initializer_list<int> segs, const std::vector<int>* alt = nullptr, std::vector<int>* unitClause = nullptr) { Words W; size_t k = 0; for (int s : segs) { auto [a, b] = C.seg_range(s); size_t st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { std::vector<int> w; for (size_t j = st; j < (size_t)i; j++) w.push_back(alt ? (*alt)[k + j - a] : C.runes[j]); W.push_back(w); st = i; } k += b - a; } return W; };
    std::printf("word value = %s\n", MODE ? "sum of rune indices" : "sum of GP primes");
    Words Uw = wordsOf({7, 8, 9, 11, 12, 13, 14, 15}); auto PL = stream("lp_plain", 4000); size_t ns = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); ns += b - a; } std::printf("solved runes %zu, lp_plain %zu\n", ns, PL.size());
    Words Sc = wordsOf({0, 1, 2, 3, 4, 5, 6, 16, 17}), Sp = wordsOf({0, 1, 2, 3, 4, 5, 6, 16, 17}, &PL), AE = wordsOf({16});
    auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); Words En(EW.begin() + 20000, EW.begin() + 20000 + Uw.size());
    // flat-key + fillers plant (E56-like): uniform runes in English+filler lengths
    Words Ef; for (auto& w : En) { size_t L = w.size() + ((w.size() >= 2 && U01(rng) < 0.4) ? 1 : 0); Ef.push_back(std::vector<int>(L, 0)); } Ef = nullOf(Ef);
    Words Cb; for (auto& w : En) { int L = w.size() + ((w.size() >= 2 && U01(rng) < 0.4) ? 1 : 0); auto c = withSum(L, val(w)); if (c.empty()) c = withSum(w.size(), val(w)); Cb.push_back(c); }
    std::printf("\nz-scores against the length-matched random-rune null (300x); raw values below each line\n");
    report("UNSOLVED cipher", Uw); report("solved cipher (all)", Sc); report("solved plaintext", Sp); report("An End cipher (totient key)", AE); report("English (Walden)", En); report("plant: flat key + fillers", Ef); report("plant: codebook (sum = word's)", Cb);
    // larger units for the unsolved text: clause, line, page sums treated as "words"
    auto unitWords = [&](const std::vector<int>& id) { Words W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); size_t st = a; for (int i = a + 1; i <= b; i++) if (i == b || id[i] != id[i - 1]) { W.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } } return W; };
    std::printf("\nlarger units of the unsolved text (value = sum over the unit)\n"); report("clauses", unitWords(C.clause)); report("lines", unitWords(C.line)); report("pages", unitWords(C.page), 200);
    // top values
    std::map<long, int> cnt; for (auto& w : Uw) cnt[val(w)]++; std::vector<std::pair<int, long>> tv; for (auto& [v, c] : cnt) tv.push_back({c, v}); std::sort(tv.rbegin(), tv.rend()); std::printf("\nunsolved most frequent word values:"); for (int k = 0; k < 12; k++) std::printf(" %ld(x%d)", tv[k].second, tv[k].first); std::printf("\n");
    std::map<long, int> ce; for (auto& w : Sp) ce[val(w)]++; tv.clear(); for (auto& [v, c] : ce) tv.push_back({c, v}); std::sort(tv.rbegin(), tv.rend()); std::printf("solved plaintext most frequent:   "); for (int k = 0; k < 12; k++) std::printf(" %ld(x%d)", tv[k].second, tv[k].first); std::printf("\n"); }
