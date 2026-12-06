// Word numbers + 3301 square, iteration 5 (attempts WSK5; follows WSK1-4).
//  H  the square as a 5x5 Hill matrix on blocks of 5 word numbers: y = M x or M^-1 x (mod 29: numbers mod 29 -> runes;
//     mod 1033 / 3301: raw GP sums -> length-aware English word-number score). Blocks from the text start or each segment,
//     every block offset 0-4, matrix as printed or transposed. Null: the same 25 cells shuffled into random matrices.
//  D  dictionary decoding: x = S - K, S + K, K - S (no reduction / mod 1033 / 3301); each x is replaced by the most frequent
//     English word with that length and GP sum; the decoded text is scored with the 4-gram model (words with no match
//     are dropped and counted). Keys: constant (each cell, 3301, 1033), cells cycled in 30 read orders x every phase,
//     primes / totients from the c-th prime, decimal digits. Null: random orders / random c / shuffled digits.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<long> VL;
static const long SQ[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long DISTINCT[13] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
static const int MAXS = 4000, MAXL = 16;
static long md(long a, long m) { return ((a % m) + m) % m; }
static long inv(long a, long m) { long g = m, x = 0, x1 = 1, b = md(a, m); while (b) { long q = g / b; long t = g - q * b; g = b; b = t; t = x - q * x1; x = x1; x1 = t; } return g == 1 ? md(x, m) : -1; }
// inverse of 5x5 mod prime m (29, 1033, 3301 are all prime); returns false if singular
static bool matinv(const long A[5][5], long m, long Inv[5][5]) { long a[5][10]; for (int i = 0; i < 5; i++) for (int j = 0; j < 10; j++) a[i][j] = j < 5 ? md(A[i][j], m) : (j - 5 == i);
    for (int c = 0; c < 5; c++) { int p = -1; for (int r = c; r < 5; r++) if (a[r][c]) { p = r; break; } if (p < 0) return false; for (int j = 0; j < 10; j++) std::swap(a[c][j], a[p][j]);
        long iv = inv(a[c][c], m); for (int j = 0; j < 10; j++) a[c][j] = md(a[c][j] * iv, m); for (int r = 0; r < 5; r++) if (r != c && a[r][c]) { long f = a[r][c]; for (int j = 0; j < 10; j++) a[r][j] = md(a[r][j] - f * a[c][j], m); } }
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) Inv[i][j] = a[i][j + 5]; return true; }
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 40;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<int> wlen, wseg; VL S;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { wlen.push_back(0); wseg.push_back(s); S.push_back(0); } wlen.back()++; S.back() += GP[C.runes[i]]; } }
    const size_t NW = S.size();
    std::vector<std::vector<double>> LP(MAXL + 1, std::vector<double>(MAXS, 0)); std::vector<std::vector<std::vector<int>>> DICT(MAXL + 1, std::vector<std::vector<int>>(MAXS)); std::vector<std::vector<int>> DF(MAXL + 1, std::vector<int>(MAXS, 0));
    { auto EW = english_words(EN); std::map<std::vector<int>, int> f; for (auto& w : EW) f[w]++;
      for (auto& [w, c] : f) { int L = std::min<int>(w.size(), MAXL); long g = 0; for (int r : w) g += GP[r]; if (g >= MAXS) continue; LP[L][g] += c; if (c > DF[L][g]) { DF[L][g] = c; DICT[L][g] = w; } }
      for (int L = 1; L <= MAXL; L++) { double tot = 0; for (auto& c : LP[L]) { c += 0.05; tot += c; } for (auto& c : LP[L]) c = std::log(c / tot); } }
    auto wscore = [&](const VL& x) { double ll = 0; for (size_t w = 0; w < NW; w++) { int L = std::min(wlen[w], MAXL); long v = x[w]; ll += (v >= 0 && v < MAXS) ? LP[L][v] : -25; } return ll / NW; };
    auto ngram = [&](const std::vector<int>& p) { double s = 0; int A = 0, B = 0, D = 0, m = 0; for (int x : p) { s += lm.lp(m, A, B, D, x); A = B; B = D; D = x; if (m < 3) m++; } return p.empty() ? -9 : s / p.size(); };
    auto dictdecode = [&](const VL& x, double& cover, std::string* txt = nullptr) { std::vector<int> out; long ok = 0; for (size_t w = 0; w < NW; w++) { int L = std::min(wlen[w], MAXL); long v = x[w]; if (v >= 0 && v < MAXS && !DICT[L][v].empty()) { ok++; out.insert(out.end(), DICT[L][v].begin(), DICT[L][v].end()); if (txt && txt->size() < 160) { for (int r : DICT[L][v]) *txt += LAT[r]; *txt += ' '; } } } cover = (double)ok / NW; return ngram(out); };
    { double cv; std::string t; double sc = dictdecode(S, cv, &t); std::printf("baselines: length-aware word-number score, no key %.3f (English -3.84)\n           dictionary decoding with no key: 4-gram %.3f, %.0f%% of words decodable\n           %s\n\n", wscore(S), sc, 100 * cv, t.c_str()); }
    std::mt19937 rng(555);
    // ---------------- H: Hill ----------------
    { std::printf("== H: the square as a 5x5 Hill matrix on blocks of 5 word numbers ==\n");
      auto hill = [&](const long M[5][5], long m, int off, bool perSeg, double& bestRunes, double& bestW) { // apply M (already chosen direction) and score
          VL x(NW); for (size_t w = 0; w < NW; w++) x[w] = m == 29 ? md(S[w], 29) : md(S[w], m);
          VL y = x; size_t w = 0; while (w < NW) { size_t segEnd = w; if (perSeg) { while (segEnd < NW && wseg[segEnd] == wseg[w]) segEnd++; } else segEnd = NW;
              size_t st = w + (size_t)off; for (size_t b = st; b + 5 <= segEnd; b += 5) for (int i = 0; i < 5; i++) { long t = 0; for (int j = 0; j < 5; j++) t += md(M[i][j], m) * x[b + j] % m; y[b + i] = t % m; } w = segEnd; }
          if (m == 29) { std::vector<int> r(y.begin(), y.end()); bestRunes = std::max(bestRunes, ngram(r)); } else bestW = std::max(bestW, wscore(y)); };
      auto runAll = [&](const long A[5][5], double& br, double& bw, int& nInv) { for (int tr = 0; tr < 2; tr++) { long M[5][5]; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) M[i][j] = tr ? A[j][i] : A[i][j];
              for (long m : {29L, 1033L, 3301L}) { long I[5][5]; bool hasInv = matinv(M, m, I); nInv += hasInv; for (int dir = 0; dir < 2; dir++) { if (dir && !hasInv) continue; for (int off = 0; off < 5; off++) for (int ps = 0; ps < 2; ps++) hill(dir ? I : M, m, off, ps, br, bw); } } } };
      double br = -9, bw = -1e9; int ni = 0; runAll(SQ, br, bw, ni); std::printf("  square: invertible in %d of 6 (orientation x modulus) cases\n", ni);
      std::vector<double> nr, nw; VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
      for (int k = 0; k < NNULL; k++) { std::shuffle(base.begin(), base.end(), rng); long A[5][5]; for (int i = 0; i < 25; i++) A[i / 5][i % 5] = base[i]; double a = -9, b = -1e9; int q = 0; runAll(A, a, b, q); nr.push_back(a); nw.push_back(b); }
      std::sort(nr.begin(), nr.end()); std::sort(nw.begin(), nw.end()); auto p = [](const std::vector<double>& v, double x) { int ge = 0; for (double y : v) ge += y >= x; return (ge + 1.0) / (v.size() + 1); };
      std::printf("  mod 29 -> runes, 4-gram: square %.3f | shuffled-cell matrices median %.3f max %.3f | p %.3f\n", br, nr[nr.size() / 2], nr.back(), p(nr, br));
      std::printf("  mod 1033/3301 -> word numbers, length-aware score: square %.3f | null median %.3f max %.3f | p %.3f\n\n", bw, nw[nw.size() / 2], nw.back(), p(nw, bw)); std::fflush(stdout); }
    // ---------------- D: dictionary decoding ----------------
    std::vector<uint32_t> PR; { const uint32_t LIM = 200000; std::vector<bool> comp(LIM + 1); PR.push_back(0); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; PR.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } }
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " rev", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 sorted", v); }
    struct Cand { std::string name; std::function<long(long)> k; };
    struct Best { double sc = -1e18, cover = 0; std::string d, txt; };
    auto evalCand = [&](const Cand& cd, Best& B) { VL K0(NW), K1(NW); { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { K0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } K1[w] = cd.k(j++); } }
        VL x(NW); const char* OP[3] = {"S-K", "S+K", "K-S"};
        for (int rs = 0; rs < 2; rs++) for (int op = 0; op < 3; op++) for (long M : {0L, 1033L, 3301L}) { auto& K = rs ? K1 : K0; for (size_t w = 0; w < NW; w++) { long v = op == 0 ? S[w] - K[w] : op == 1 ? S[w] + K[w] : K[w] - S[w]; x[w] = M ? md(v, M) : v; }
            double cv; double sc = dictdecode(x, cv); if (cv < 0.25) continue; if (sc > B.sc) { std::string t; dictdecode(x, cv, &t); char d[260]; std::snprintf(d, sizeof d, "%s, %s, %s, mod %ld", cd.name.c_str(), rs ? "restart/segment" : "continuous", OP[op], M); B = {sc, cv, d, t}; } } };
    auto bestOf = [&](const std::vector<Cand>& cs) { std::vector<Best> r(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) evalCand(cs[i], r[i]); }); for (auto& t : th) t.join();
        Best B; for (auto& q : r) if (q.sc > B.sc) B = q; return B; };
    VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
    auto family = [&](const char* name, std::function<std::vector<Cand>(bool)> gen) { Best b = bestOf(gen(false)); std::vector<double> nv; for (int k = 0; k < NNULL; k++) nv.push_back(bestOf(gen(true)).sc); std::sort(nv.begin(), nv.end());
        int ge = 0; for (double y : nv) ge += y >= b.sc; std::printf("== D: %s ==\n  best 4-gram %.3f (%.0f%% decodable) | null median %.3f max %.3f | p %.3f\n  [%s]\n  %s\n", name, b.sc, 100 * b.cover, nv[nv.size() / 2], nv.back(), (ge + 1.0) / (nv.size() + 1), b.d.c_str(), b.txt.c_str()); std::fflush(stdout); };
    family("constant keys (13 cells, 3301, 1033)", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(100, 3400); std::vector<long> cs(DISTINCT, DISTINCT + 13); cs.push_back(3301); cs.push_back(1033); for (long c0 : cs) { long c = nul ? U(rng) : c0; o.push_back({"constant " + std::to_string(c), [c](long) { return c; }}); } return o; });
    family("cells cycled (read orders, every phase)", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } for (size_t ph = 0; ph < u.size(); ph++) o.push_back({n + " ph" + std::to_string(ph), [u, ph](long i) { return u[(i + ph) % u.size()]; }}); } return o; });
    family("primes / totients from the c-th prime", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(100, 1400); for (long c0 : DISTINCT) { long c = nul ? U(rng) : c0; std::string s = std::to_string(c);
        o.push_back({"primes from p(" + s + ")", [&, c](long i) { return (long)PR[c + i]; }}); o.push_back({"totients from p(" + s + ")", [&, c](long i) { return (long)PR[c + i] - 1; }}); } return o; });
    family("decimal digits of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { std::string d; for (long x : v) d += std::to_string(x); if (nul) std::shuffle(d.begin(), d.end(), rng);
        for (size_t ph = 0; ph < d.size(); ph++) o.push_back({"digits " + n + " ph" + std::to_string(ph), [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); } return o; });
}
