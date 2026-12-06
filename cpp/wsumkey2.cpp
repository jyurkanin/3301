// Word numbers decrypted with keystreams GENERATED from the 3301 square (attempts WSK2; follows WSK1).
// Families (c = one of the 13 distinct cells; each key value used for one word):
//   P  primes from the c-th prime: k_i = p(c+i)                   T  totients (An End): k_i = p(c+i) - 1
//   E  every c-th prime: k_i = p(c*(i+1))                         M  multiples: k_i = c*(i+1)
//   C  running total of the cells in one of 36 read orders (cycled)
//   D  the square's decimal digits in row / column / spiral order, one digit per word (cycled, every phase)
// Word numbers: GP sums or rune-index sums; key continuous or restarting per segment; x = S-K, S+K, K-S, S xor K;
// reduced mod 29 / 26 / 256 / 1033 / 3301 / none; scored as in WSK1 (runes 4-gram, letters IoC, ASCII letters, English
// word numbers). Nulls: P/T/E/M with 13 random c in [100, 1400] (200 draws); C with random cell orders; D with shuffled digits.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<long> VL;
static const long SQ[5][5] = {{434, 1311, 312, 278, 966}, {204, 812, 934, 280, 1071}, {626, 620, 809, 620, 626}, {1071, 280, 934, 812, 204}, {966, 278, 312, 1311, 434}};
static const long DISTINCT[13] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809};
int main() {
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<VL> S(2); std::vector<int> wseg;
    for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) { S[0].push_back(0); S[1].push_back(0); wseg.push_back(s); } S[0].back() += GP[C.runes[i]]; S[1].back() += C.runes[i]; } }
    const size_t NW = S[0].size();
    std::vector<std::vector<double>> LW(2, std::vector<double>(4000, 0)); { auto EW = english_words(EN); for (auto& w : EW) { long g = 0, x = 0; for (int r : w) { g += GP[r]; x += r; } if (g < 4000) LW[0][g]++; if (x < 4000) LW[1][x]++; }
        for (auto& L : LW) { double tot = 0; for (auto& c : L) { c += 0.1; tot += c; } for (auto& c : L) c = std::log(c / tot); } }
    // primes up to index 1400 * 2930 (~4.1M primes, p ~ 70M)
    std::vector<uint32_t> PR; { const uint32_t LIM = 72000000; std::vector<bool> comp(LIM + 1); PR.push_back(0); for (uint32_t i = 2; i <= LIM; i++) { if (comp[i]) continue; PR.push_back(i); for (uint64_t j = (uint64_t)i * i; j <= LIM; j += i) comp[j] = true; } } // PR[n] = n-th prime
    // read orders of the 25 cells (as in WSK1)
    std::vector<std::pair<std::string, VL>> orders; auto add = [&](std::string n, VL v) { orders.push_back({n, v}); VL r(v.rbegin(), v.rend()); orders.push_back({n + " reversed", r}); };
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][j]); add("rows", v); }
    { VL v; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) v.push_back(SQ[i][j]); add("columns", v); }
    { VL v; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v.push_back(SQ[i][i % 2 ? 4 - j : j]); add("boustrophedon rows", v); }
    { VL v; for (int i = 0; i < 5; i++) v.push_back(SQ[i][i]); for (int i = 0; i < 5; i++) v.push_back(SQ[i][4 - i]); add("diagonals", v); }
    { VL v(DISTINCT, DISTINCT + 13); add("13 distinct", v); std::sort(v.begin(), v.end()); add("13 distinct sorted", v); }
    { int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { VL v; int r = 2, c = 2, d = s, step = 1; v.push_back(SQ[r][c]);
        while (v.size() < 25) { for (int rep = 0; rep < 2 && v.size() < 25; rep++) { for (int k = 0; k < step && v.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) v.push_back(SQ[r][c]); } d = (d + (cw ? 1 : 3)) % 4; } step++; } add("spiral " + std::to_string(s) + (cw ? "cw" : "ccw"), v); } }
    // a "candidate" = name + per-word key generator (index i = word index from start, or from segment start)
    struct Cand { std::string name; std::function<long(long)> k; };
    auto famPTEM = [&](char f, long c) -> Cand { switch (f) {
        case 'P': return {"primes from p(" + std::to_string(c) + ")", [&, c](long i) { return (long)PR[c + i]; }};
        case 'T': return {"totients from p(" + std::to_string(c) + ")", [&, c](long i) { return (long)PR[c + i] - 1; }};
        case 'E': return {"every " + std::to_string(c) + "-th prime", [&, c](long i) { return (long)PR[c * (i + 1)]; }};
        default: return {"multiples of " + std::to_string(c), [c](long i) { return c * (i + 1); }}; } };
    auto famC = [&](const std::string& n, const VL& v) -> std::vector<Cand> { std::vector<Cand> o; VL cum(v.size()); std::partial_sum(v.begin(), v.end(), cum.begin()); long tot = cum.back();
        for (size_t ph = 0; ph < v.size(); ph++) o.push_back({"running total of " + n + ", phase " + std::to_string(ph), [cum, tot, ph](long i) { long j = i + ph; return (j / (long)cum.size()) * tot + cum[j % cum.size()]; }}); return o; };
    auto famD = [&](const std::string& n, const std::string& dg) -> std::vector<Cand> { std::vector<Cand> o; for (size_t ph = 0; ph < dg.size(); ph++) o.push_back({"digits of " + n + ", phase " + std::to_string(ph), [dg, ph](long i) { return (long)(dg[(i + ph) % dg.size()] - '0'); }}); return o; };
    auto digits = [](const VL& v) { std::string d; for (long x : v) d += std::to_string(x); return d; };
    // scoring: best over word forms, restarts, ops, moduli, for one candidate; returns 4 scorer bests (+desc)
    const long MODS[6] = {29, 26, 256, 1033, 3301, 0}; const char* OPN[4] = {"S-K", "S+K", "K-S", "S^K"};
    struct Best { double sc[4]; std::string d[4]; };
    auto evalCand = [&](const Cand& cd) { Best B; for (int s = 0; s < 4; s++) B.sc[s] = -1e18; std::vector<long> K0(NW), K1(NW), x(NW);
        { long j = 0; int ps = -1; for (size_t w = 0; w < NW; w++) { K0[w] = cd.k(w); if (wseg[w] != ps) { j = 0; ps = wseg[w]; } K1[w] = cd.k(j++); } }
        for (int wn = 0; wn < 2; wn++) for (int rs = 0; rs < 2; rs++) for (int op = 0; op < 4; op++) { auto& K = rs ? K1 : K0;
            for (size_t w = 0; w < NW; w++) { long s = S[wn][w], k = K[w]; x[w] = op == 0 ? s - k : op == 1 ? s + k : op == 2 ? k - s : (s ^ k); }
            for (int mi = 0; mi < 6; mi++) { long M = MODS[mi]; if (M == 0 && op == 3) continue; auto red = [&](long v) { return M ? ((v % M) + M) % M : v; };
                auto desc = [&] { char d[260]; std::snprintf(d, sizeof d, "%s, %s, %s, %s, mod %ld", cd.name.c_str(), wn ? "index sums" : "GP sums", rs ? "restart per segment" : "continuous", OPN[op], M); return std::string(d); };
                if (M == 29) { double sc = 0; int A = 0, Bq = 0, D = 0, m = 0; for (size_t w = 0; w < NW; w++) { int r = red(x[w]); sc += lm.lp(m, A, Bq, D, r); A = Bq; Bq = D; D = r; if (m < 3) m++; } sc /= NW; if (sc > B.sc[0]) { B.sc[0] = sc; B.d[0] = desc(); } }
                if (M == 26) { double h[26] = {}; for (size_t w = 0; w < NW; w++) h[red(x[w])]++; double ic = 0; for (double c : h) ic += c * (c - 1); ic = ic / ((double)NW * (NW - 1)) * 26; if (ic > B.sc[1]) { B.sc[1] = ic; B.d[1] = desc(); } }
                if (M == 256) { double ok = 0; for (size_t w = 0; w < NW; w++) { long b = red(x[w]); ok += std::isalpha((int)b) || b == ' '; } ok /= NW; if (ok > B.sc[2]) { B.sc[2] = ok; B.d[2] = desc(); } }
                if (M == 0 || M == 1033 || M == 3301) { double ll = 0; for (size_t w = 0; w < NW; w++) { long v = red(x[w]); ll += (v >= 0 && v < 4000) ? LW[wn][v] : -20; } ll /= NW; if (ll > B.sc[3]) { B.sc[3] = ll; B.d[3] = desc(); } } } }
        return B; };
    auto bestOf = [&](const std::vector<Cand>& cs) { std::vector<Best> r(cs.size()); std::atomic<size_t> nx{0}; std::vector<std::thread> th; for (int t = 0; t < 8; t++) th.emplace_back([&] { for (size_t i; (i = nx++) < cs.size();) r[i] = evalCand(cs[i]); }); for (auto& t : th) t.join();
        Best B; for (int s = 0; s < 4; s++) { B.sc[s] = -1e18; for (auto& q : r) if (q.sc[s] > B.sc[s]) { B.sc[s] = q.sc[s]; B.d[s] = q.d[s]; } } return B; };
    const char* SN[4] = {"runes (mod 29) 4-gram", "letters (mod 26) IoC", "ASCII letter share", "English word-number loglik"};
    std::mt19937 rng(91); const int NNULL = 200;
    auto report = [&](const char* fam, const Best& real, const std::vector<Best>& nul) { std::printf("\n== %s ==\n", fam);
        for (int s = 0; s < 4; s++) { std::vector<double> v; for (auto& q : nul) v.push_back(q.sc[s]); std::sort(v.begin(), v.end()); int ge = 0; for (double x : v) ge += x >= real.sc[s];
            std::printf("  %-28s square %.4f | null median %.4f, max %.4f | p %.3f   [%s]\n", SN[s], real.sc[s], v[v.size() / 2], v.back(), (ge + 1.0) / (v.size() + 1), real.d[s].c_str()); } std::fflush(stdout); };
    for (char f : {'P', 'T', 'E', 'M'}) { std::vector<Cand> cs; for (long c : DISTINCT) cs.push_back(famPTEM(f, c)); Best real = bestOf(cs);
        std::vector<Best> nul; std::uniform_int_distribution<long> U(100, 1400); for (int k = 0; k < NNULL; k++) { std::vector<Cand> r; for (int j = 0; j < 13; j++) r.push_back(famPTEM(f, U(rng))); nul.push_back(bestOf(r)); }
        report(f == 'P' ? "P primes from the c-th prime" : f == 'T' ? "T totients from the c-th prime (An End method)" : f == 'E' ? "E every c-th prime" : "M multiples of c", real, nul); }
    { std::vector<Cand> cs; for (auto& [n, v] : orders) { auto c = famC(n, v); cs.insert(cs.end(), c.begin(), c.end()); } Best real = bestOf(cs);
        std::vector<Best> nul; VL base; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) base.push_back(SQ[i][j]);
        for (int k = 0; k < NNULL; k++) { std::vector<Cand> r; for (size_t j = 0; j < orders.size(); j++) { VL v = base; std::shuffle(v.begin(), v.end(), rng); v.resize(orders[j].second.size()); auto c = famC("random", v); r.insert(r.end(), c.begin(), c.end()); } nul.push_back(bestOf(r)); }
        report("C running totals of read orders", real, nul); }
    { std::vector<Cand> cs; for (auto& [n, v] : orders) { auto c = famD(n, digits(v)); cs.insert(cs.end(), c.begin(), c.end()); } Best real = bestOf(cs);
        std::vector<Best> nul; for (int k = 0; k < NNULL; k++) { std::vector<Cand> r; for (auto& [n, v] : orders) { std::string d = digits(v); std::shuffle(d.begin(), d.end(), rng); auto c = famD("shuffled", d); r.insert(r.end(), c.begin(), c.end()); } nul.push_back(bestOf(r)); }
        report("D decimal digits of read orders", real, nul); }
}
