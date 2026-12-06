// Word numbers + 3301 square, iteration 6 (attempts WSK6; follows WSK1-5): multiplicative and exponent keys.
// Word number y = f(word) mod m, f = GP sum or GP product, m = 29, 1033 or 3301 (all prime).
// Decryption x = y*k, y*k^-1, y^k, y^(k^-1 mod m-1) (mod m) [plus y-k for reference], k from the 3301 square:
// constants (13 distinct cells), cells cycled in read orders x every phase, decimal digits of read orders.
// Score: mean log P(f(word) mod m = x | word length) under English (Walden + Meditations), vs no key and vs English.
// Only invertible keys are used (k != 0 mod m for products, gcd(k, m-1) = 1 for powers): a cipher must be reversible.
// Null: random keys in [2, 3300] / random cell orders / shuffled digits (40 each).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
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
static const int MAXL = 16;
static long md(long a, long m) { return ((a % m) + m) % m; }
static long pw(long b, long e, long m) { long r = 1 % m; b = md(b, m); while (e > 0) { if (e & 1) r = r * b % m; b = b * b % m; e >>= 1; } return r; }
static long inv(long a, long m) { long g = m, x = 0, x1 = 1, b = md(a, m); while (b) { long q = g / b, t = g - q * b; g = b; b = t; t = x - q * x1; x = x1; x1 = t; } return g == 1 ? md(x, m) : -1; }
int main(int argc, char** argv) {
    int NNULL = argc > 1 ? std::stoi(argv[1]) : 40;
    Corpus C(TR); std::vector<std::vector<int>> W; std::vector<int> wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { W.push_back({}); wseg.push_back(s); } W.back().push_back(C.runes[i]); } }
    const size_t NW = W.size(); auto EW = english_words(EN);
    const long MODS[3] = {29, 1033, 3301};
    // per (f, m): word values y, and English log P(value | length)
    struct Setup { int f; long m; VL y; std::vector<int> L; std::vector<std::vector<double>> lp; };
    std::vector<Setup> setups;
    for (int f = 0; f < 2; f++) for (long m : MODS) { Setup s; s.f = f; s.m = m; auto val = [&](const std::vector<int>& w) { long v = f ? 1 : 0; for (int r : w) v = f ? v * GP[r] % m : (v + GP[r]) % m; return v; };
        for (auto& w : W) { s.y.push_back(val(w)); s.L.push_back(std::min<int>(w.size(), MAXL)); }
        s.lp.assign(MAXL + 1, std::vector<double>(m, 0)); for (auto& w : EW) s.lp[std::min<int>(w.size(), MAXL)][val(w)]++;
        for (auto& row : s.lp) { double t = 0; for (auto& c : row) { c += 0.05; t += c; } for (auto& c : row) c = std::log(c / t); } setups.push_back(s); }
    auto score = [&](const Setup& s, const VL& x) { double ll = 0; for (size_t w = 0; w < NW; w++) ll += s.lp[s.L[w]][x[w]]; return ll / NW; };
    // reference: English words themselves, and the ciphertext with no key
    std::printf("setup                 no key    English words\n");
    for (auto& s : setups) { double e = 0; for (size_t i = 0; i < NW; i++) { auto& w = EW[20000 + i]; long v = s.f ? 1 : 0; for (int r : w) v = s.f ? v * GP[r] % s.m : (v + GP[r]) % s.m; e += s.lp[std::min<int>(w.size(), MAXL)][v]; }
        std::printf("%-7s mod %-6ld   %7.3f   %7.3f\n", s.f ? "product" : "sum", s.m, score(s, s.y), e / NW); }
    std::printf("\n");
    struct Cand { std::string name; std::function<long(long)> k; };
    struct Best { double sc = -1e18; std::string d; };
    const char* OPN[5] = {"y*k", "y*k^-1", "y^k", "y^(k^-1)", "y-k"};
    auto evalCand = [&](const Cand& cd, Best& B) { VL K0(NW), K1(NW); { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { K0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } K1[w] = cd.k(j++); } }
        VL x(NW); for (auto& s : setups) for (int rs = 0; rs < 2; rs++) for (int op = 0; op < 5; op++) { auto& K = rs ? K1 : K0; bool ok = true;
            for (size_t w = 0; w < NW && ok; w++) { long k = K[w], y = s.y[w], m = s.m;
                if ((op <= 1 && md(k, m) == 0) || (op >= 2 && op <= 3 && std::gcd(md(k, m - 1), m - 1) != 1)) { ok = false; break; }
                switch (op) { case 0: x[w] = y * md(k, m) % m; break; case 1: { long ik = inv(k, m); if (ik < 0) { ok = false; break; } x[w] = y * ik % m; break; }
                    case 2: x[w] = pw(y, md(k, m - 1) ? md(k, m - 1) : m - 1, m); break; case 3: { long ik = inv(k, m - 1); if (ik < 0) { ok = false; break; } x[w] = pw(y, ik, m); break; } default: x[w] = md(y - k, m); } }
            if (!ok) continue; double sc = score(s, x) - score(s, s.y); // gain over no key, comparable across setups
            if (sc > B.sc) { char d[260]; std::snprintf(d, sizeof d, "%s, %s mod %ld, %s, %s", cd.name.c_str(), s.f ? "product" : "sum", s.m, rs ? "restart/segment" : "continuous", OPN[op]); B = {sc, d}; } } };
    auto bestOf = [&](const std::vector<Cand>& cs) { std::vector<Best> r(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) evalCand(cs[i], r[i]); }); for (auto& t : th) t.join();
        Best B; for (auto& q : r) if (q.sc > B.sc) B = q; return B; };
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " rev", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 sorted", v); }
    std::mt19937 rng(606); VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
    auto family = [&](const char* name, std::function<std::vector<Cand>(bool)> gen) { Best b = bestOf(gen(false)); std::vector<double> nv; for (int k = 0; k < NNULL; k++) nv.push_back(bestOf(gen(true)).sc); std::sort(nv.begin(), nv.end());
        int ge = 0; for (double y : nv) ge += y >= b.sc; std::printf("== %s ==\n  best gain over no key %+.3f/word | null median %+.3f max %+.3f | p %.3f\n  [%s]\n", name, b.sc, nv[nv.size() / 2], nv.back(), (ge + 1.0) / (nv.size() + 1), b.d.c_str()); std::fflush(stdout); };
    family("constant keys (13 cells)", [&](bool nul) { std::vector<Cand> o; std::uniform_int_distribution<long> U(2, 3300); for (long c0 : DISTINCT) { long c = nul ? U(rng) : c0; o.push_back({"constant " + std::to_string(c), [c](long) { return c; }}); } return o; });
    family("cells cycled (read orders, every phase)", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { VL u = v; if (nul) { u = base; std::shuffle(u.begin(), u.end(), rng); u.resize(v.size()); } for (size_t ph = 0; ph < u.size(); ph++) o.push_back({n + " ph" + std::to_string(ph), [u, ph](long i) { return u[(i + ph) % u.size()]; }}); } return o; });
    family("decimal digits of read orders", [&](bool nul) { std::vector<Cand> o; for (auto& [n, v] : orders) { std::string d; for (long x : v) d += std::to_string(x); if (nul) std::shuffle(d.begin(), d.end(), rng);
        for (size_t ph = 0; ph < d.size(); ph++) o.push_back({"digits " + n + " ph" + std::to_string(ph), [d, ph](long i) { return (long)(d[(i + ph) % d.size()] - '0'); }}); } return o; });
}
