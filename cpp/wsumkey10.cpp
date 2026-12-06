// Word numbers + 3301 square, iteration 10 (attempts WSK10): word numbers first reordered in blocks of 25 by a permutation from the square (rank of the 25 cells, ties forward or backward; 5x5 columnar with a row or column as key; each forward or inverse), then keyed as in WSK7.
// Word -> number by 8 maps: GP sum, index sum, (index+1) sum, Atbash GP sum (GP of 28-r), position-weighted GP sum
// (sum of (j+1)*GP), first rune, last rune, word length. Decrypt x = y - k, y + k, k - y (mod 29), read x as a rune:
// a hidden message of one letter per word (acrostic-like). Keys from the 3301 square: cells cycled in read orders x
// every phase, primes / totients from the c-th prime, decimal digits; continuous or per segment. Score: 4-gram mean
// over the 2,928-rune message (English ~ -2.1). Null: random cell orders / random c / shuffled digits (40 each).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<long> VL;
static const long SQ[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long DISTINCT[13] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 40;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<std::vector<int>> W; std::vector<int> wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { W.push_back({}); wseg.push_back(s); } W.back().push_back(C.runes[i]); } }
    const size_t NW = W.size(); const char* MN[8] = {"GP sum", "index sum", "(index+1) sum", "Atbash GP sum", "position-weighted GP sum", "first rune", "last rune", "length"};
    std::vector<VL> Y(8, VL(NW)); for (size_t w = 0; w < NW; w++) { auto& v = W[w]; long a = 0, b = 0, c = 0, d = 0, e = 0; for (size_t j = 0; j < v.size(); j++) { a += GP[v[j]]; b += v[j]; c += v[j] + 1; d += GP[28 - v[j]]; e += (j + 1) * GP[v[j]]; }
        Y[0][w] = a; Y[1][w] = b; Y[2][w] = c; Y[3][w] = d; Y[4][w] = e; Y[5][w] = v.front(); Y[6][w] = v.back(); Y[7][w] = v.size(); }
    { auto rankp = [](const VL& b, bool rev) { std::vector<int> idx(b.size()); for (size_t i = 0; i < b.size(); i++) idx[i] = i; std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return b[x] != b[y] ? b[x] < b[y] : (rev ? x > y : x < y); }); return idx; };
      VL cells; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) cells.push_back(SQ[i][j]); std::vector<std::vector<int>> perms;
      for (int rv = 0; rv < 2; rv++) perms.push_back(rankp(cells, rv));
      for (int r = 0; r < 5; r++) for (int col = 0; col < 2; col++) { VL key; for (int j = 0; j < 5; j++) key.push_back(col ? SQ[j][r] : SQ[r][j]); auto ord = rankp(key, false); std::vector<int> P; for (int c : ord) for (int rr = 0; rr < 5; rr++) P.push_back(rr * 5 + c); perms.push_back(P); }
      size_t np = perms.size(); for (size_t i = 0; i < np; i++) { std::vector<int> q(25); for (int k = 0; k < 25; k++) q[perms[i][k]] = k; perms.push_back(q); }
      int pick = std::getenv("WSK_PERM") ? std::atoi(std::getenv("WSK_PERM")) : 0; auto& P = perms[pick % perms.size()];
      for (auto& y : Y) { VL o = y; for (size_t s = 0; s + 25 <= NW; s += 25) for (int k = 0; k < 25; k++) o[s + k] = y[s + P[k]]; y = o; }
      std::printf("permutation %d of %zu\n", pick, perms.size()); }
    auto ngram = [&](const std::vector<int>& p) { double s = 0; int A = 0, B = 0, D = 0, m = 0; for (int x : p) { s += lm.lp(m, A, B, D, x); A = B; B = D; D = x; if (m < 3) m++; } return s / p.size(); };
    std::printf("no key, each map mod 29 as runes:"); for (int m = 0; m < 8; m++) { std::vector<int> p; for (long y : Y[m]) p.push_back(y % 29); std::printf("  %s %.3f", MN[m], ngram(p)); } std::printf("\n(English ~ -2.1, random ~ -3.6)\n\n");
    std::vector<uint32_t> PR; { const uint32_t LIM = 200000; std::vector<bool> comp(LIM + 1); PR.push_back(0); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; PR.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } }
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " rev", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 sorted", v); }
    { int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { VL v; int r = 2, c = 2, d = s, step = 1; v.push_back(SQ[r][c]);
        while (v.size() < 25) { for (int rep = 0; rep < 2 && v.size() < 25; rep++) { for (int k = 0; k < step && v.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) v.push_back(SQ[r][c]); } d = (d + (cw ? 1 : 3)) % 4; } step++; } add("spiral" + std::to_string(s) + (cw ? "cw" : "ccw"), v); } }
    struct Cand { std::string name; std::function<long(long)> k; };
    struct Best { double sc = -1e18; std::string d, txt; };
    auto evalCand = [&](const Cand& cd, Best& B) { VL K0(NW), K1(NW); { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { K0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } K1[w] = cd.k(j++); } }
        std::vector<int> p(NW); const char* OP[3] = {"y-k", "y+k", "k-y"};
        for (int m = 0; m < 8; m++) for (int rs = 0; rs < 2; rs++) for (int op = 0; op < 3; op++) { auto& K = rs ? K1 : K0; for (size_t w = 0; w < NW; w++) { long y = Y[m][w], k = K[w]; long v = op == 0 ? y - k : op == 1 ? y + k : k - y; p[w] = ((v % 29) + 29) % 29; }
            double sc = ngram(p); if (sc > B.sc) { std::string t; for (int i = 0; i < 60; i++) t += LAT[p[i]]; char d[260]; std::snprintf(d, sizeof d, "%s, %s, %s, %s", cd.name.c_str(), MN[m], rs ? "restart/segment" : "continuous", OP[op]); B = {sc, d, t}; } } };
    auto bestOf = [&](const std::vector<Cand>& cs) { std::vector<Best> r(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) evalCand(cs[i], r[i]); }); for (auto& t : th) t.join();
        Best B; for (auto& q : r) if (q.sc > B.sc) B = q; return B; };
    std::mt19937 rng(707); VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
    auto family = [&](const char* name, std::function<std::vector<Cand>(bool)> gen) { Best b = bestOf(gen(false)); std::vector<double> nv; for (int k = 0; k < NNULL; k++) nv.push_back(bestOf(gen(true)).sc); std::sort(nv.begin(), nv.end());
        int ge = 0; for (double y : nv) ge += y >= b.sc; std::printf("== %s ==\n  best %.3f | null median %.3f max %.3f | p %.3f\n  [%s]\n  %s\n", name, b.sc, nv[nv.size() / 2], nv.back(), (ge + 1.0) / (nv.size() + 1), b.d.c_str(), b.txt.c_str()); std::fflush(stdout); };
    family("cells cycled (read orders, every phase)", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } for (size_t ph = 0; ph < u.size(); ph++) o.push_back({n + " ph" + std::to_string(ph), [u, ph](long i) { return u[(i + ph) % u.size()]; }}); } return o; });
    family("primes / totients from the c-th prime", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(100, 1400); for (long c0 : DISTINCT) { long c = nul ? U(rng) : c0; std::string s = std::to_string(c);
        o.push_back({"primes from p(" + s + ")", [&, c](long i) { return (long)PR[c + i]; }}); o.push_back({"totients from p(" + s + ")", [&, c](long i) { return (long)PR[c + i] - 1; }}); } return o; });
    family("decimal digits of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { std::string d; for (long x : v) d += std::to_string(x); if (nul) std::shuffle(d.begin(), d.end(), rng);
        for (size_t ph = 0; ph < d.size(); ph++) o.push_back({"digits " + n + " ph" + std::to_string(ph), [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); } return o; });
}
