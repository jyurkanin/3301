// Fibonacci-style keys from the previous two words or runes (attempts FIB1). The 3301 grid steps through the primes by Fibonacci numbers,
// F(n) = F(n-1) + F(n-2); here the same rule is applied to the text itself.
// (A) Cipher-word Fibonacci, deterministic: word n's key = A(c_{n-1}) op B(c_{n-2}), op in {+, -, b-a}; each word read cyclically from its
//     start, aligned at its end, or reversed; plus one shift per word = (S_{n-1} + S_{n-2}) mod 29 for GP sums and index sums. 6 conventions.
//     Score: mean WOS word score (best filler option) over all words n >= 2 of the 8 unsolved segments; null = the same after shuffling word
//     order within segments (60x); plant: held-out English encrypted by the rule must stand out.
// (B) Plaintext-word Fibonacci: word n keyed by p_{n-1} + p_{n-2} (cyclic, start-aligned), or p_{n-1} - p_{n-2}; seeds = top 20 simple
//     decryptions of words 1 and 2 (constant / position keys, Vigenere keywords, affine, as FW1) -> 400 seed pairs x 6 conventions; beam 48
//     over filler deletions, 30 words per segment; null = runes re-dealt within the segment.
// (C) Rune-level Fibonacci autokey: k_i = x_{i-1} + x_{i-2} with x = cipher (deterministic) or x = plaintext (seeded by the first two key
//     values, 29^2 x 6), continuous across word breaks; WOS word scores on the first 30 words.
#include <algorithm>
#include <cstdio>
#include <functional>
#include <random>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static const Model* MM; using V = std::vector<int>; using Seg = std::vector<V>;
static double wsc(const V& p, V* best = nullptr) { double b = MM->wllr(p.data(), p.size()) + (p.size() >= 2 ? std::log(0.6) : 0); if (best) *best = p;
    if (p.size() >= 2) for (size_t f = 0; f < p.size(); f++) { V q; for (size_t i = 0; i < p.size(); i++) if (i != f) q.push_back(p[i]); double s = MM->wllr(q.data(), q.size()) + std::log(0.4 / p.size()); if (s > b) { b = s; if (best) *best = q; } } return b; }
static std::string str(const V& p) { std::string s; for (int x : p) s += LAT[x]; return s; }
static int rd(const V& w, int j, int L, int al) { int n = w.size(); if (al == 0) return w[j % n]; if (al == 1) return w[((n - L + j) % n + n) % n]; return w[n - 1 - (j % n)]; }
static V wordKey(const V& a, const V& b, int L, int op, int al) { V k(L); for (int j = 0; j < L; j++) { int x = rd(a, j, L, al), y = rd(b, j, L, al); k[j] = op == 0 ? (x + y) % 29 : op == 1 ? (x - y + 29) % 29 : (y - x + 29) % 29; } return k; }
int main() { Corpus C(TR); Model M; { M = load(); } MM = &M; std::mt19937 rng(55); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<Seg> SG; for (int s : U) { auto [a, b] = C.seg_range(s); Seg W; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } SG.push_back(W); }
    auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); auto eng = [&](size_t st, int n) { Seg P; for (size_t k = st; (int)P.size() < n; k++) { auto p = translit(hw[k], 0); if (!p.empty()) P.push_back(p); } return P; };
    // ---------- (A) ----------
    std::printf("== (A) cipher-word Fibonacci keys (deterministic); mean word score, real vs word-order-shuffled null\n");
    struct RA { std::string n; std::function<V(const V&, const V&, int)> key; };
    std::vector<RA> R; const char* ON[3] = {"+", "-", "b-a"}; const char* AN[3] = {"start", "end", "reversed"};
    for (int op = 0; op < 3; op++) for (int al = 0; al < 3; al++) R.push_back({std::string("words ") + ON[op] + " " + AN[al], [op, al](const V& a, const V& b, int L) { return wordKey(a, b, L, op, al); }});
    for (int g = 0; g < 2; g++) for (int op = 0; op < 3; op++) R.push_back({std::string(g ? "GP sums " : "index sums ") + ON[op], [g, op](const V& a, const V& b, int L) { int x = 0, y = 0; for (int r : a) x += g ? GP[r] : r; for (int r : b) y += g ? GP[r] : r; int s = op == 0 ? x + y : op == 1 ? x - y : y - x; return V(L, ((s % 29) + 29) % 29); }});
    auto evalA = [&](const std::vector<Seg>& S, const RA& r, int cv) { double t = 0; int n = 0; for (auto& W : S) for (size_t k = 2; k < W.size(); k++) { V key = r.key(W[k - 1], W[k - 2], W[k].size()); V p(W[k].size()); for (size_t j = 0; j < p.size(); j++) p[j] = Dc(W[k][j], key[j], cv / 2, cv % 2); t += wsc(p); n++; } return t / n; };
    { // plant: 300 English words, rule "words + start", conv 0
        Seg P = eng(2000, 300), Cw = P; for (size_t k = 2; k < P.size(); k++) { V key = wordKey(Cw[k - 1], Cw[k - 2], P[k].size(), 0, 0); for (size_t j = 0; j < P[k].size(); j++) Cw[k][j] = Ec(P[k][j], key[j], 0, false); } std::vector<Seg> PS = {Cw};
        std::printf("  plant (words + start, conv 0): %+.2f per word (random-text level ~ -20)\n", evalA(PS, R[0], 0)); }
    double gbest = -1e9; for (auto& r : R) for (int cv = 0; cv < 6; cv++) { double o = evalA(SG, r, cv), m = 0, q = 0; const int NR = 60;
            for (int i = 0; i < NR; i++) { auto S = SG; for (auto& W : S) std::shuffle(W.begin(), W.end(), rng); double v = evalA(S, r, cv); m += v / NR; q += v * v / NR; }
            double z = (o - m) / std::sqrt(std::max(1e-9, q - m * m)); gbest = std::max(gbest, z); if (cv == 0 || z > 2.5) std::printf("  %-22s conv %d: %+.3f per word (null %+.3f, z %+.2f)\n", r.n.c_str(), cv, o, m, z); }
    std::printf("  largest z over %zu rules x 6 conventions: %+.2f\n", R.size(), gbest); std::fflush(stdout);
    // ---------- (B) ----------
    std::printf("\n== (B) plaintext-word Fibonacci chains seeded by simple decryptions of words 1 and 2\n");
    auto seeds = [&](const V& c) { std::vector<std::pair<double, V>> o; static std::vector<int> P; if (P.empty()) for (int x = 2; P.size() < 40; x++) { bool ok = true; for (int d = 2; d * d <= x; d++) if (x % d == 0) ok = false; if (ok) P.push_back(x); }
        for (int cv = 0; cv < 6; cv++) for (int s = 0; s < 29; s++) for (int ty = 0; ty < 3; ty++) { V p(c.size()); for (size_t j = 0; j < c.size(); j++) { int k = ty == 0 ? s : ty == 1 ? (P[j] + s) % 29 : (int)(j + s) % 29; p[j] = Dc(c[j], k, cv / 2, cv % 2); } V b; double sc = wsc(p, &b); o.push_back({sc, b}); }
        for (int a = 2; a < 29; a++) { int ai = 1; while (ai * a % 29 != 1) ai++; for (int bb = 0; bb < 29; bb++) { V p(c.size()); for (size_t j = 0; j < c.size(); j++) p[j] = ((c[j] - bb + 29) % 29) * ai % 29; V b; double sc = wsc(p, &b); o.push_back({sc, b}); } }
        std::sort(o.begin(), o.end(), [](auto& x, auto& y) { return x.first > y.first; }); o.resize(20); return o; };
    auto chainB = [&](const Seg& W, int op, int cv, const V& s1, const V& s2, double s0, std::string* out) {
        struct B { double sc; V a, b; std::string t; }; std::vector<B> beam = {{s0, s2, s1, out ? str(s1) + "." + str(s2) : ""}}; int nw = std::min<int>(30, W.size());
        for (int k = 2; k < nw; k++) { std::vector<B> nx; int L = W[k].size(); for (auto& b : beam) { if (b.a.empty() || b.b.empty()) continue; V key = wordKey(b.a, b.b, L, op, 0);
                for (int f = -1; f < (L >= 2 ? L : 0); f++) { V p; int kj = 0; for (int j = 0; j < L; j++) { if (j == f) continue; p.push_back(Dc(W[k][j], key[kj++], cv / 2, cv % 2)); } double s = MM->wllr(p.data(), p.size()) + (f < 0 ? (L >= 2 ? std::log(0.6) : 0) : std::log(0.4 / L)); nx.push_back({b.sc + s, p, b.a, out ? b.t + "." + str(p) : ""}); } }
            std::sort(nx.begin(), nx.end(), [](const B& x, const B& y) { return x.sc > y.sc; }); if (nx.size() > 48) nx.resize(48); beam = nx; if (beam.empty()) return -1e9; }
        if (out) *out = beam[0].t; return beam[0].sc / nw; };
    auto runB = [&](const Seg& W, std::string* t, std::string* nm) { auto A = seeds(W[0]), Bs = seeds(W[1]); double best = -1e9;
        for (auto& a : A) for (auto& b : Bs) for (int op = 0; op < 2; op++) for (int cv = 0; cv < 6; cv++) { double s = chainB(W, op, cv, a.second, b.second, a.first + b.first, nullptr); if (s > best) { best = s; if (t) { chainB(W, op, cv, a.second, b.second, a.first + b.first, t); *nm = std::string(op ? "p1 - p2" : "p1 + p2") + " conv " + std::to_string(cv); } } } return best; };
    { Seg P = eng(8000, 30), Cw = P; for (auto& x : Cw[0]) x = (x + 5) % 29; for (auto& x : Cw[1]) x = (x + 5) % 29; for (size_t k = 2; k < P.size(); k++) { V key = wordKey(P[k - 1], P[k - 2], P[k].size(), 0, 0); for (size_t j = 0; j < P[k].size(); j++) Cw[k][j] = Ec(P[k][j], key[j], 0, false); }
        std::string t, n; double s = runB(Cw, &t, &n); std::printf("  plant (p1 + p2, seeds const 5): %+.2f per word  %s  %.90s\n", s, n.c_str(), t.c_str()); std::fflush(stdout); }
    for (size_t si = 0; si < SG.size(); si++) { std::string t, n; double s = runB(SG[si], &t, &n); double m = 0, q = 0; const int NR = 4;
        for (int r = 0; r < NR; r++) { Seg W = SG[si]; V all; for (auto& w : W) for (int x : w) all.push_back(x); std::shuffle(all.begin(), all.end(), rng); size_t k = 0; for (auto& w : W) for (auto& x : w) x = all[k++]; double v = runB(W, nullptr, nullptr); m += v / NR; q += v * v / NR; }
        std::printf("  seg %2d: %+.2f per word (null %+.2f +- %.2f)  %s  %.90s\n", U[si], s, m, std::sqrt(std::max(1e-6, q - m * m)), n.c_str(), t.c_str()); std::fflush(stdout); }
    // ---------- (C) ----------
    std::printf("\n== (C) rune-level Fibonacci autokey k_i = x_{i-1} op x_{i-2}, continuous across words, first 30 words of each segment\n");
    auto decC = [&](const Seg& W, int src, int op, int cv, int k0, int k1, Seg* outP) { V c; for (auto& w : W) for (int x : w) c.push_back(x); V p(c.size()), k(c.size());
        for (size_t i = 0; i < c.size(); i++) { int kk; if (i == 0) kk = k0; else if (i == 1) kk = k1; else { const V& x = src ? p : c; kk = op == 0 ? (x[i - 1] + x[i - 2]) % 29 : op == 1 ? (x[i - 1] - x[i - 2] + 29) % 29 : (x[i - 2] - x[i - 1] + 29) % 29; } p[i] = Dc(c[i], kk, cv / 2, cv % 2); }
        double t = 0; size_t q = 0; int nw = 0; for (auto& w : W) { if (nw >= 30) break; V pw(p.begin() + q, p.begin() + q + w.size()); q += w.size(); t += wsc(pw); nw++; if (outP) outP->push_back(pw); } return t / nw; };
    { Seg P = eng(14000, 30), Cw = P; V flat; for (auto& w : P) for (int x : w) flat.push_back(x); V cf(flat.size()); for (size_t i = 0; i < flat.size(); i++) { int kk = i < 2 ? 7 : (flat[i - 1] + flat[i - 2]) % 29; cf[i] = Ec(flat[i], kk, 0, false); } size_t q = 0; for (auto& w : Cw) for (auto& x : w) x = cf[q++];
        double best = -1e9; for (int k0 = 0; k0 < 29; k0++) for (int k1 = 0; k1 < 29; k1++) best = std::max(best, decC(Cw, 1, 0, 0, k0, k1, nullptr)); std::printf("  plant (plaintext +, seeds 7,7): best %+.2f per word\n", best); }
    for (size_t si = 0; si < SG.size(); si++) { double bc = -1e9, bp = -1e9; std::string bn; Seg bt;
        for (int op = 0; op < 3; op++) for (int cv = 0; cv < 6; cv++) { for (int k0 = 0; k0 < 29; k0++) for (int k1 = 0; k1 < 29; k1++) { double s = decC(SG[si], 1, op, cv, k0, k1, nullptr); if (s > bp) { bp = s; bn = "plain op" + std::to_string(op) + " conv" + std::to_string(cv); bt.clear(); decC(SG[si], 1, op, cv, k0, k1, &bt); } }
            bc = std::max(bc, decC(SG[si], 0, op, cv, 0, 0, nullptr)); }
        std::string t; for (auto& w : bt) t += str(w) + "."; std::printf("  seg %2d: cipher-fed best %+.2f, plaintext-fed best %+.2f (%s)  %.80s\n", U[si], bc, bp, bn.c_str(), t.c_str()); std::fflush(stdout); } }
