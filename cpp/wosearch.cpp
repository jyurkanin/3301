// Keystream search with the word-order-invariant scorer (attempts WOS1, WOS2). See wos.hpp for the scorer.
//   wosearch cal                      calibration: plants (shuffled English, variants) and nulls; power and early-abort threshold
//   wosearch run <set> [O]            search key families of <set> (num | text | lp | all), offsets 0..O-1 for number families
// Windows: the first NW words of each unsolved segment (8) and, for number families, of each unsolved page; every window takes its own
// best offset, so a key that restarts per segment, per page, or runs continuously is covered. 6 conventions (c = p + k, p - k, k - p;
// with or without Atbash) and key shifts {0, +1, -1}. Each hit is compared with the null maximum for that window (random keys, same O).
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <functional>
#include <gmpxx.h>
#include <map>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::string GD = "/home/justin/code/3301/data/gutenberg/raw/";
static const char* HELDOUT = "14209";  // Kybalion: plant text, never in the model
static int NW = 12, ABORT_AT = 2; static double ABORT_THR = -3;
static int NTH = 16;
static int RST_KIND = 0;  // key restarts inside windows: 0 none, 1 each line, 2 each sentence
static const std::vector<int> USEG = {7, 8, 9, 11, 12, 13, 14, 15}, SSEG = {0, 1, 2, 3, 4, 5, 6, 16, 17};
// ---------------- corpus helpers ----------------
static std::vector<std::vector<int>> solvedPlainWords(const Corpus& C) { size_t tot = 0; for (int s : SSEG) { auto [a, b] = C.seg_range(s); tot += b - a; } auto PL = corpus_stream("lp_plain", tot);
    std::vector<std::vector<int>> W; size_t k = 0; for (int s : SSEG) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(PL[k++]); } } return W; }
static std::vector<Win> windows(const Corpus& C, int pages) { std::vector<Win> o;
    for (int s : USEG) { auto [a, b] = C.seg_range(s); std::vector<int> st; for (int i = a; i < b; i++) if (i == a || C.word[i] != C.word[i - 1]) st.push_back(i); st.push_back(b);
        for (size_t wi = 0; wi + 1 < st.size(); wi++) { int i = st[wi]; bool isStart = wi == 0; bool pageStart = wi > 0 && (pages == 2 ? C.clause[i] != C.clause[st[wi - 1]] : C.page[i] != C.page[st[wi - 1]]); if (!isStart && !(pages && pageStart)) continue;
            Win w; w.seg = s; w.page = C.page[i]; w.start = i; w.prev = wi ? C.runes[i - 1] : -1; for (size_t k = wi; k + 1 < st.size() && (int)(k - wi) < NW; k++) { w.rst.push_back(RST_KIND == 1 ? C.line[st[k]] != C.line[st[k] - 1] : RST_KIND == 2 ? C.clause[st[k]] != C.clause[st[k] - 1] : 0); w.ws.push_back(st[k] - i); w.wl.push_back(st[k + 1] - st[k]); for (int j = st[k]; j < st[k + 1]; j++) w.c.push_back(C.runes[j]); }
            if ((int)w.ws.size() < NW) continue;
            o.push_back(w); } } return o; }
// ---------------- model (cached) ----------------
static Model getModel(const Corpus& C) {
    std::string path = "/home/justin/code/3301/cpp/results/wos_model.bin"; Model M;
    if (FILE* f = fopen(path.c_str(), "rb")) { M.T.resize(30 * 30 * 30 * 30); size_t n = 0; bool ok = fread(M.T.data(), 4, M.T.size(), f) == M.T.size(); ok &= fread(M.plen, 4, 64, f) == 64; ok &= fread(&M.llam, 4, 1, f) == 1; ok &= fread(&M.l1lam, 4, 1, f) == 1; ok &= fread(&n, 8, 1, f) == 1;
        for (size_t i = 0; ok && i < n; i++) { uint64_t h; float v; ok &= fread(&h, 8, 1, f) == 1; ok &= fread(&v, 4, 1, f) == 1; M.D[h] = v; } fclose(f); if (ok) return M; }
    std::vector<std::string> files; for (auto f : {"pg2944", "pg1998", "pg10", "pg216", "pg26", "pg1004", "pg131", "pg1322", "pg1934", "pg2383", "pg45315", "pg58585"}) files.push_back(std::string("/home/justin/code/3301/data/ext/") + f + ".body");
    files.push_back("/home/justin/code/3301/data/english/walden.txt"); files.push_back("/home/justin/code/3301/data/english/meditations.txt");
    std::vector<std::string> g; if (DIR* d = opendir(GD.c_str())) { while (auto* e = readdir(d)) { std::string n = e->d_name; if (n.size() > 4 && n != std::string(HELDOUT) + ".txt") g.push_back(n); } closedir(d); } std::sort(g.begin(), g.end());
    for (size_t i = 0; i < g.size(); i += 20) files.push_back(GD + g[i]);
    M = build_model(files, solvedPlainWords(C), 0.6, 30000000);
    if (FILE* f = fopen(path.c_str(), "wb")) { fwrite(M.T.data(), 4, M.T.size(), f); fwrite(M.plen, 4, 64, f); fwrite(&M.llam, 4, 1, f); fwrite(&M.l1lam, 4, 1, f); size_t n = M.D.size(); fwrite(&n, 8, 1, f); for (auto& [h, v] : M.D) { fwrite(&h, 8, 1, f); fwrite(&v, 4, 1, f); } fclose(f); }
    return M; }
// ---------------- key families ----------------
struct Fam { std::string name; std::function<std::vector<int64_t>(size_t)> gen; };
static std::vector<int64_t> PR;  // primes
static void needPrimes(size_t n) { if (PR.size() >= n) return; size_t lim = 100; while ((double)lim / std::log((double)lim) < 1.15 * n + 100) lim *= 2; std::vector<char> c(lim + 1, 0); PR.clear(); for (size_t i = 2; i <= lim; i++) { if (c[i]) continue; PR.push_back(i); for (size_t j = i * i; j <= lim; j += i) c[j] = 1; } }
static std::vector<int> SPF; static void needSpf(size_t n) { if (SPF.size() > n) return; SPF.assign(n + 1, 0); for (size_t i = 2; i <= n; i++) if (!SPF[i]) for (size_t j = i; j <= n; j += i) if (!SPF[j]) SPF[j] = i; }
static int64_t phiN(int64_t x) { int64_t r = x; while (x > 1) { int p = SPF[x]; r -= r / p; while (x % p == 0) x /= p; } return r; }
static int64_t sigmaN(int64_t x) { int64_t r = 1; while (x > 1) { int p = SPF[x]; int64_t s = 1, pk = 1; while (x % p == 0) { x /= p; pk *= p; s += pk; } r *= s; } return r; }
static int64_t tauN(int64_t x) { int64_t r = 1; while (x > 1) { int p = SPF[x], e = 0; while (x % p == 0) { x /= p; e++; } r *= e + 1; } return r; }
static int muN(int64_t x) { int r = 1; while (x > 1) { int p = SPF[x], e = 0; while (x % p == 0) { x /= p; e++; } if (e > 1) return 0; r = -r; } return r; }
static int OmegaN(int64_t x) { int r = 0; while (x > 1) { x /= SPF[x]; r++; } return r; }
static int omegaN(int64_t x) { int r = 0; while (x > 1) { int p = SPF[x]; while (x % p == 0) x /= p; r++; } return r; }
static int64_t sopfr(int64_t x) { int64_t r = 0; while (x > 1) { r += SPF[x]; x /= SPF[x]; } return r; }
static int64_t lpf(int64_t x) { int64_t r = 1; while (x > 1) { r = SPF[x]; x /= SPF[x]; } return r; }
static bool isPrime(int64_t x) { if (x < 2) return false; for (int64_t d = 2; d * d <= x; d++) if (x % d == 0) return false; return true; }
static int64_t revd(int64_t x) { int64_t r = 0; while (x) { r = r * 10 + x % 10; x /= 10; } return r; }
static std::vector<int64_t> digitsOf(const std::string& which, size_t n, int base) {  // GMP fixed point
    mpz_class one; mpz_ui_pow_ui(one.get_mpz_t(), base, n + 10); mpz_class v;
    auto atanInv = [&](unsigned long x) { mpz_class s = 0, t = one / x, x2 = (unsigned long)(x * x); for (unsigned long k = 0; t != 0; k++) { mpz_class term = t / (2 * k + 1); if (k % 2) s -= term; else s += term; t /= x2; } return s; };
    if (which == "pi") v = 16 * atanInv(5) - 4 * atanInv(239);
    else if (which == "e") { mpz_class t = one; v = 0; for (unsigned long k = 1; t != 0; k++) { v += t; t /= k; } }
    else if (which == "phi") { mpz_class s = 5 * one * one; mpz_sqrt(s.get_mpz_t(), s.get_mpz_t()); v = (s + one) / 2; }
    else { unsigned long r = std::stoul(which.substr(4)); mpz_class s = r * one * one; mpz_sqrt(s.get_mpz_t(), s.get_mpz_t()); v = s; }
    std::string str = v.get_str(base); std::vector<int64_t> o; for (char c : str) { if (o.size() >= n) break; o.push_back(c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'z' ? c - 'a' + 10 : c - 'A' + 36); } return o; }
static std::vector<Fam> numFamilies() { std::vector<Fam> F;
    for (int r = 0; r < 3; r++) F.push_back({"RANDOM control " + std::to_string(r), [r](size_t n) { std::mt19937 g(777 + r); std::vector<int64_t> v(n); for (auto& x : v) x = g() % 29; return v; }});
    auto add = [&](std::string n, std::function<int64_t(size_t)> f) { F.push_back({n, [f](size_t n) { std::vector<int64_t> v(n); for (size_t i = 0; i < n; i++) v[i] = f(i); return v; }}); };
    // n runs 1, 2, 3, ... (i = n - 1); primes p_1 = 2
    add("primes", [](size_t i) { return PR[i]; }); add("naturals", [](size_t i) { return (int64_t)i + 1; }); add("naturals0", [](size_t i) { return (int64_t)i; });
    add("phi(n)", [](size_t i) { return phiN(i + 1); }); add("sigma(n)", [](size_t i) { return sigmaN(i + 1); }); add("tau(n)", [](size_t i) { return tauN(i + 1); });
    add("mu(n)", [](size_t i) { return (int64_t)muN(i + 1); }); add("Omega(n)", [](size_t i) { return (int64_t)OmegaN(i + 1); }); add("omega(n)", [](size_t i) { return (int64_t)omegaN(i + 1); });
    add("sopfr(n)", [](size_t i) { return sopfr(i + 1); }); add("lpf(n)", [](size_t i) { return lpf(i + 1); }); add("spf(n)", [](size_t i) { return (int64_t)(i + 1 >= 2 ? SPF[i + 1] : 1); });
    add("liouville(n)", [](size_t i) { return (int64_t)(OmegaN(i + 1) % 2 ? -1 : 1); });
    add("squares", [](size_t i) { return (int64_t)((i + 1) * (i + 1)); }); add("cubes", [](size_t i) { return (int64_t)((i + 1) * (i + 1) % 29 * (i + 1)); }); add("triangular", [](size_t i) { return (int64_t)((i + 1) * (i + 2) / 2); });
    add("phi(p)=p-1 x p", [](size_t i) { return (PR[i] - 1) % 29 * (PR[i] % 29); }); add("p^2", [](size_t i) { return (PR[i] % 29) * (PR[i] % 29); }); add("n*p_n", [](size_t i) { return (int64_t)((i + 1) % 29) * (PR[i] % 29); });
    add("p_n*p_n+1", [](size_t i) { return (PR[i] % 29) * (PR[i + 1] % 29); }); add("p_n+p_n+1", [](size_t i) { return PR[i] + PR[i + 1]; }); add("prime gaps", [](size_t i) { return PR[i + 1] - PR[i]; });
    add("prime digit sum", [](size_t i) { int64_t x = PR[i], s = 0; while (x) { s += x % 10; x /= 10; } return s; }); add("prime reversed", [](size_t i) { return revd(PR[i]); });
    add("prime index of p (p_p_n)", [](size_t i) { return PR[PR[i] - 1]; }); add("phi(p_n+1)", [](size_t i) { return phiN(PR[i] + 1); }); add("phi(2n+1)", [](size_t i) { return phiN(2 * i + 3); });
    add("pi(n)", [](size_t i) { return (int64_t)(std::upper_bound(PR.begin(), PR.end(), (int64_t)i + 1) - PR.begin()); });
    add("phi(phi(n))", [](size_t i) { return phiN(phiN(i + 1)); }); add("phi(n)*n", [](size_t i) { return phiN(i + 1) % 29 * ((i + 1) % 29); }); add("sigma(n)-n", [](size_t i) { return sigmaN(i + 1) - (int64_t)(i + 1); });
    add("n-phi(n)", [](size_t i) { return (int64_t)(i + 1) - phiN(i + 1); }); add("collatz steps", [](size_t i) { int64_t x = i + 1, s = 0; while (x != 1) { x = x % 2 ? 3 * x + 1 : x / 2; s++; } return s; });
    // sequences built by recurrence
    auto addR = [&](std::string n, std::function<std::vector<int64_t>(size_t)> g) { F.push_back({n, g}); };
    addR("fibonacci", [](size_t n) { std::vector<int64_t> v(n); int64_t a = 1, b = 1; for (size_t i = 0; i < n; i++) { v[i] = a; int64_t c = (a + b) % 29; a = b; b = c; } return v; });
    addR("lucas", [](size_t n) { std::vector<int64_t> v(n); int64_t a = 2, b = 1; for (size_t i = 0; i < n; i++) { v[i] = a; int64_t c = (a + b) % 29; a = b; b = c; } return v; });
    addR("tribonacci", [](size_t n) { std::vector<int64_t> v(n); int64_t a = 0, b = 0, c = 1; for (size_t i = 0; i < n; i++) { v[i] = c; int64_t d = (a + b + c) % 29; a = b; b = c; c = d; } return v; });
    addR("pell", [](size_t n) { std::vector<int64_t> v(n); int64_t a = 0, b = 1; for (size_t i = 0; i < n; i++) { v[i] = b; int64_t c = (2 * b + a) % 29; a = b; b = c; } return v; });
    addR("prime cumsum", [](size_t n) { std::vector<int64_t> v(n); int64_t s = 0; for (size_t i = 0; i < n; i++) { s = (s + PR[i]) % 29; v[i] = s; } return v; });
    addR("phi cumsum", [](size_t n) { std::vector<int64_t> v(n); int64_t s = 0; for (size_t i = 0; i < n; i++) { s = (s + phiN(i + 1)) % 29; v[i] = s; } return v; });
    addR("mertens", [](size_t n) { std::vector<int64_t> v(n); int64_t s = 0; for (size_t i = 0; i < n; i++) { s += muN(i + 1); v[i] = s; } return v; });
    addR("partitions", [](size_t n) { std::vector<int64_t> p(n + 1, 0); p[0] = 1; for (size_t m = 1; m <= n; m++) { int64_t s = 0; for (int64_t k = 1;; k++) { int64_t g1 = k * (3 * k - 1) / 2, g2 = k * (3 * k + 1) / 2; if (g1 > (int64_t)m) break; int sg = k % 2 ? 1 : -1; s += sg * p[m - g1]; if (g2 <= (int64_t)m) s += sg * p[m - g2]; } p[m] = ((s % 29) + 29) % 29; } return std::vector<int64_t>(p.begin() + 1, p.end()); });
    addR("2^n", [](size_t n) { std::vector<int64_t> v(n); int64_t x = 1; for (size_t i = 0; i < n; i++) { v[i] = x; x = x * 2 % 29; } return v; });
    addR("3301^n", [](size_t n) { std::vector<int64_t> v(n); int64_t x = 1; for (size_t i = 0; i < n; i++) { v[i] = x; x = x * 3301 % 29; } return v; });
    addR("GP cycle", [](size_t n) { std::vector<int64_t> v(n); for (size_t i = 0; i < n; i++) v[i] = GP[i % 29]; return v; });
    auto subseq = [&](std::string n, std::function<bool(int64_t)> keep, bool usePrimes) { F.push_back({n, [keep, usePrimes](size_t n) { std::vector<int64_t> v; if (usePrimes) { for (size_t i = 0; v.size() < n && i < PR.size(); i++) if (keep(PR[i])) v.push_back(PR[i]); } else { for (int64_t x = 1; v.size() < n; x++) if (keep(x)) v.push_back(x); } while (v.size() < n) v.push_back(0); return v; }}); };
    subseq("emirps", [](int64_t p) { int64_t r = revd(p); return r != p && isPrime(r); }, true); subseq("twin primes (lower)", [](int64_t p) { return isPrime(p + 2); }, true);
    subseq("sophie germain", [](int64_t p) { return isPrime(2 * p + 1); }, true); subseq("safe primes", [](int64_t p) { return p > 2 && isPrime((p - 1) / 2); }, true);
    subseq("primes 3 mod 4", [](int64_t p) { return p % 4 == 3; }, true); subseq("primes 1 mod 4", [](int64_t p) { return p % 4 == 1; }, true); subseq("palindromic primes", [](int64_t p) { return revd(p) == p; }, true);
    subseq("composites", [](int64_t x) { return x > 3 && !isPrime(x); }, false); subseq("semiprimes", [](int64_t x) { return x > 3 && OmegaN(x) == 2; }, false); subseq("squarefree", [](int64_t x) { return muN(x) != 0; }, false);
    for (std::string d : {"pi", "e", "phi", "sqrt2", "sqrt3", "sqrt5"}) for (int b : {10, 29}) { std::string w = d; F.push_back({d + " digits b" + std::to_string(b), [w, b](size_t n) { return digitsOf(w, n, b); }}); }
    return F; }
static std::vector<Fam> lpFamilies() { std::vector<Fam> F;
    for (std::string n : {"lp_text", "lp_plain", "lp_text_gp", "lp_plain_gp", "lp_text_gpsum", "lp_plain_gpsum", "lp_hash_b29", "lp_hash_b29r", "lp_hash_bytes", "inv3301", "inv1033", "pi29", "e29", "b60", "hex", "hash", "gfib_pstep_cyc", "gfib_pstep_mod29", "gfib_blocks", "gfib_blocks_cells"})
        F.push_back({n, [n](size_t k) { std::vector<int64_t> v; try { auto s = stream(n, k); v.assign(s.begin(), s.end()); } catch (...) {} return v; }});
    for (std::string seed : {"hash", "hex", "b60"}) for (std::string m : {"chain", "ctr"}) for (std::string r : {"", "_rej"}) { std::string n = "lp_sha_" + seed + "_" + m + r; F.push_back({n, [n](size_t k) { auto s = corpus_stream(n, k); return std::vector<int64_t>(s.begin(), s.end()); }}); }
    return F; }
static std::vector<std::pair<std::string, std::string>> textKeys() { std::vector<std::pair<std::string, std::string>> o; std::string E = "/home/justin/code/3301/data/ext/";
    for (auto [n, f] : std::vector<std::pair<std::string, std::string>>{{"Self-Reliance", GD + "68189.txt"}, {"Emerson Essays", E + "pg2944.body"}, {"Marriage of Heaven and Hell", E + "pg45315.body"}, {"Tao Te Ching", E + "pg216.body"},
             {"Meditations (Long)", "/home/justin/code/3301/data/english/meditations.txt"}, {"Meditations 2680", GD + "2680.txt"}, {"Zarathustra", E + "pg1998.body"}, {"Leviathan", GD + "3207.txt"}, {"Kybalion", GD + "14209.txt"},
             {"Upanishads", GD + "3283.txt"}, {"Dhammapada", GD + "2017.txt"}, {"Bhagavad Gita", GD + "2388.txt"}, {"Book of the Dead", GD + "7145.txt"}, {"KJV Bible", E + "pg10.body"}, {"Walden", "/home/justin/code/3301/data/english/walden.txt"},
             {"Whitman", GD + "59813.txt"}, {"Blake 30526", GD + "30526.txt"}, {"Divine Comedy?", E + "pg1004.body"}, {"pg131", E + "pg131.body"}, {"Leaves of Grass?", E + "pg1322.body"}, {"pg1934", E + "pg1934.body"}, {"pg2383", E + "pg2383.body"}, {"Paradise Lost", E + "pg26.body"}, {"pg58585", E + "pg58585.body"},
             {"Emerald Tablets?", GD + "41667.txt"}, {"Art of War", GD + "66706.txt"}, {"Republic", GD + "150.txt"}, {"Golden Bough", GD + "3623.txt"}})
        o.push_back({n, f}); return o; }
static std::vector<int> textRunes(const std::string& f, int mode) {  // mode 0: rune index, 1: GP prime mod 29, 2: running sum of index, 3: running sum of GP
    std::vector<int> o; int64_t s = 0; for (auto& t : tokens(read_file(f))) for (int r : translit(t, 0)) { int v = mode == 0 ? r : mode == 1 ? GP[r] % 29 : 0; if (mode == 2) { s = (s + r) % 29; v = s; } if (mode == 3) { s = (s + GP[r]) % 29; v = s; } o.push_back(v); } return o; }
// ---------------- search core ----------------
struct Hit { double sc; std::string fam; int shift, conv, win; long off; };
// best score per (window, conv) over offsets [0, O) for key K (values 0..28); results into best[w*6+conv], off[w*6+conv]
static void scan(const Scorer& S, const std::vector<Win>& W, const std::vector<int>& K, long O, std::vector<double>& best, std::vector<long>& boff) {
    best.assign(W.size() * 6, -1e30); boff.assign(W.size() * 6, -1); std::mutex mu; std::atomic<long> nx{0}; const long CH = 128; long need = 0; for (auto& w : W) need = std::max<long>(need, w.c.size() * 2 + 64);
    long Oe = std::min<long>(O, (long)K.size() - need); if (Oe <= 0) return;
    auto work = [&]() { std::vector<double> lb(W.size() * 6, -1e30); std::vector<long> lo(W.size() * 6, -1);
        for (;;) { long a = nx.fetch_add(CH); if (a >= Oe) break; long b = std::min(Oe, a + CH);
            for (long o = a; o < b; o++) for (size_t wi = 0; wi < W.size(); wi++) for (int cv = 0; cv < 6; cv++) { double s = S.run<false>(W[wi], K.data(), K.size(), o, cv / 2, cv % 2, NW, ABORT_AT, ABORT_THR); if (s > lb[wi * 6 + cv]) { lb[wi * 6 + cv] = s; lo[wi * 6 + cv] = o; } } }
        std::lock_guard<std::mutex> g(mu); for (size_t k = 0; k < lb.size(); k++) if (lb[k] > best[k]) { best[k] = lb[k]; boff[k] = lo[k]; } };
    std::vector<std::thread> th; for (int t = 0; t < NTH; t++) th.emplace_back(work); for (auto& t : th) t.join(); }
static std::vector<int> mod29(const std::vector<int64_t>& v, int shift) { std::vector<int> o(v.size()); for (size_t i = 0; i < v.size(); i++) o[i] = (int)((((v[i] + shift) % 29) + 29) % 29); return o; }
// ---------------- plants ----------------
// variant: 0 standard (Gematria spelling, fillers 0.4 not consuming key, repair q .81), 1 one-rune-per-letter spelling, 2 fillers consume key,
// 3 no fillers, 4 fillers 0.6 incl. some 2-filler words, 5 literal F kept (F plaintext unenciphered, key not used), 6 no repair (doublets allowed)
static Win plant(const std::vector<std::string>& words, std::mt19937& rng, const std::vector<int>& K, long off, int conv, int variant, int nw) {
    std::uniform_real_distribution<double> u(0, 1); Win w; w.prev = -1; long j = off; int prev = -1;
    for (int k = 0; k < nw; k++) { auto pw = translit(words[rng() % words.size()], variant == 1 ? 1 : 0); if (pw.empty()) { k--; continue; } int L = pw.size();
        double fr = variant == 3 ? 0 : variant == 4 ? 0.6 : 0.4; std::vector<int> fpos; if (L >= 2 && u(rng) < fr) fpos.push_back(rng() % (L + 1)); if (variant == 4 && L >= 4 && u(rng) < 0.2) fpos.push_back(rng() % (L + 1));
        w.ws.push_back(w.c.size()); for (int i = 0; i <= L; i++) { for (int f : fpos) if (f == i) { int x; do x = rng() % 29; while (x == prev); w.c.push_back(x); prev = x; if (variant == 2) j++; }
            if (i == L) break; int p = pw[i]; if (variant == 5 && p == 0) { w.c.push_back(0); prev = 0; continue; } int out = Ec(p, K[j], conv / 2, conv % 2); if (variant != 6 && out == prev && u(rng) < 0.81) { j++; out = Ec(p, K[j], conv / 2, conv % 2); } j++; w.c.push_back(out); prev = out; }
        w.wl.push_back(w.c.size() - w.ws.back()); } return w; }
int main(int argc, char** argv) { if (argc < 2) { std::fprintf(stderr, "usage: wosearch cal | run <num|lp|text|all> [O]\n"); return 1; } std::string mode = argv[1];
    if (const char* e = getenv("WOS_NW")) NW = atoi(e); if (const char* e = getenv("WOS_THR")) ABORT_THR = atof(e); if (const char* e = getenv("WOS_AT")) ABORT_AT = atoi(e); if (const char* e = getenv("WOS_TH")) NTH = atoi(e);
    wos::ABT[1] = -6; wos::ABT[4] = 2; Corpus C(TR); Model M = getModel(C); Scorer S(&M); std::mt19937 rng(3301);
    std::printf("model: %zu dictionary words; NW %d, abort after %d words below %.1f\n", M.D.size(), NW, ABORT_AT, ABORT_THR); std::fflush(stdout);
    auto hw = tokens(read_file(GD + HELDOUT + ".txt"));
    if (mode == "bench") { needPrimes(200000); auto K = mod29(std::vector<int64_t>(PR.begin(), PR.begin() + 60000), 0); auto W = windows(C, 0);
        for (int at : {1, 2, 3, 4, 6, 8}) { std::vector<double> nul, tru; auto t0 = std::chrono::steady_clock::now(); int ne = 0;
            for (int r = 0; r < 3000; r++) { auto& w = W[r % W.size()]; long o = rng() % 50000; int cv = rng() % 6; nul.push_back(S.run<false>(w, K.data(), K.size(), o, cv / 2, cv % 2, at, 0, 0)); ne++; }
            double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / ne;
            for (int v = 0; v < 7; v++) for (int r = 0; r < 30; r++) { int cv = rng() % 6; Win w = plant(hw, rng, K, 5000, cv, v, at); tru.push_back(S.run<false>(w, K.data(), K.size(), 5000, cv / 2, cv % 2, at, 0, 0)); }
            std::sort(nul.begin(), nul.end()); std::sort(tru.begin(), tru.end());
            std::printf("  %d words: null median %+.1f, 99%% %+.1f, 99.9%% %+.1f, max %+.1f | plants (7 variants) min %+.1f, 1%% %+.1f, median %+.1f | %.1f us/eval\n", at, nul[1500], nul[2970], nul[2997], nul.back(), tru[0], tru[2], tru[105], us); std::fflush(stdout); }
        return 0; }
    if (mode == "cal") {
        // (1) word scores: true decryptions vs random
        { double a = 0, b = 0, n = 0; for (int r = 0; r < 20000; r++) { auto w = translit(hw[rng() % hw.size()], 0); if (w.empty()) continue; std::vector<int> x(w.size()); for (auto& y : x) y = rng() % 29; a += M.wllr(w.data(), w.size()); b += M.wllr(x.data(), x.size()); n++; } std::printf("mean word score: held-out English %+.2f, random runes %+.2f\n", a / n, b / n); }
        // (2) plants: key = primes stream at offset 5,000; window score at the true key vs best over 20,000 wrong offsets; partial at ABORT words
        needPrimes(200000); auto K = mod29(std::vector<int64_t>(PR.begin(), PR.begin() + 60000), 0); const char* VN[7] = {"standard", "1 rune/letter spelling", "fillers consume key", "no fillers", "fillers 0.6 + doubles", "literal F", "no doublet repair"};
        for (int v = 0; v < 7; v++) for (int nw : {12}) { double minTrue = 1e9, sumT = 0, sumW = 0, minPart = 1e9; int wins = 0; const int NP = 10;
                for (int r = 0; r < NP; r++) { int conv = rng() % 6; Win w = plant(hw, rng, K, 5000, conv, v, nw); double t = S.run<false>(w, K.data(), K.size(), 5000, conv / 2, conv % 2, nw, 0, 0); double part = S.run<false>(w, K.data(), K.size(), 5000, conv / 2, conv % 2, std::min(nw, ABORT_AT), 0, 0);
                    std::vector<Win> one = {w}; std::vector<double> bb; std::vector<long> bo; int oldNW = NW; NW = nw; double thr = ABORT_THR; scan(S, one, std::vector<int>(K.begin() + 20000, K.begin() + 41000), 20000, bb, bo); ABORT_THR = thr; NW = oldNW;
                    double wrong = *std::max_element(bb.begin(), bb.end()); wins += t > wrong; minTrue = std::min(minTrue, t); sumT += t / NP; sumW += wrong / NP; minPart = std::min(minPart, part); }
                std::printf("  plant %-24s %2d words: true %+7.1f (min %+7.1f), best of 120k wrong %+7.1f; true wins %2d/%d; min partial at %d words %+6.1f\n", VN[v], nw, sumT, minTrue, sumW, wins, NP, ABORT_AT, minPart); std::fflush(stdout); }
        // (3) the real windows under random keys (null): distribution of the window max over 20,000 offsets x 6 conventions
        { auto W = windows(C, 0); std::vector<int> R(21000); for (auto& x : R) x = rng() % 29; std::vector<double> bb; std::vector<long> bo; double thr = ABORT_THR; scan(S, W, R, 20000, bb, bo); ABORT_THR = thr;
            std::printf("null (random key, 120k tries per window), segment windows:"); for (size_t i = 0; i < W.size(); i++) std::printf(" %+.1f", *std::max_element(bb.begin() + i * 6, bb.begin() + i * 6 + 6)); std::printf("\n"); }
        return 0; }
    if (mode == "run") { std::string set = argc > 2 ? argv[2] : "all"; long O = argc > 3 ? atol(argv[3]) : 100000;
        auto WS = windows(C, 0), WP = windows(C, 1); std::printf("windows: %zu segment starts, %zu segment+page starts\n", WS.size(), WP.size());
        // null maxima per window from random keys (3 random streams) for both window sets
        auto nullMax = [&](const std::vector<Win>& W, long OO, int reps) { std::vector<double> m(W.size(), 0), q(W.size(), 0); for (int r = 0; r < reps; r++) { std::vector<int> R(OO + 2000); for (auto& x : R) x = rng() % 29; std::vector<double> bb; std::vector<long> bo; scan(S, W, R, OO, bb, bo);
                for (size_t i = 0; i < W.size(); i++) { double x = *std::max_element(bb.begin() + i * 6, bb.begin() + i * 6 + 6); m[i] += x / reps; q[i] += x * x / reps; } } for (size_t i = 0; i < W.size(); i++) q[i] = std::sqrt(std::max(1.0, q[i] - m[i] * m[i])); return std::make_pair(m, q); };
        std::vector<Hit> hits; std::pair<std::vector<double>, std::vector<double>> nmP, nm;
        // raw score: a real key gives > +20 on 12 words (plants), noise stays below about -10; aborted candidates are < -1e5
        auto report = [&](const std::string& fam, int shift, const std::vector<Win>& W, const std::vector<int>& K, const std::vector<double>& bb, const std::vector<long>& bo, const std::pair<std::vector<double>, std::vector<double>>&) {
            int bk = std::max_element(bb.begin(), bb.end()) - bb.begin(); int npass = 0; for (double x : bb) npass += x > -1e5;
            std::string txt; int wi = bk / 6, cv = bk % 6; if (bo[bk] >= 0) S.run<true>(W[wi], K.data(), K.size(), bo[bk], cv / 2, cv % 2, NW, 0, 0, &txt);
            std::printf("  %-34s shift %+d  best %+8.1f %s  passed %3d/%zu  seg %2d page %2d conv %d off %ld  %.60s\n", fam.c_str(), shift > 14 ? shift - 29 : shift, bb[bk] > -1e5 ? bb[bk] : -999.0, bb[bk] > 10 ? "HIT" : "   ", npass, bb.size(), W[wi].seg, W[wi].page, cv, bo[bk], txt.c_str()); std::fflush(stdout);
            hits.push_back({bb[bk], fam, shift, cv, wi, bo[bk]}); };
        if (set == "num" || set == "lp" || set == "all") { 
            needPrimes(O + 4000); needPrimes(PR[O + 2000] + 10); needSpf(std::max<long>(2 * O + 8000, PR[O + 2000] + 10));
            std::vector<Fam> F; if (set != "lp") F = numFamilies(); if (set != "num") { auto L = lpFamilies(); F.insert(F.end(), L.begin(), L.end()); }
            static bool skipping = getenv("WOS_FROM") != nullptr; for (auto& f : F) { if (skipping) { if (f.name == getenv("WOS_FROM")) skipping = false; else continue; } auto raw = f.gen(O + 1500); if (raw.size() < 2000) { std::printf("  %-34s (unavailable)\n", f.name.c_str()); continue; } long OO = std::min<long>(O, raw.size() - 1000);
                for (int sh : {0, 1, 28}) { auto K = mod29(raw, sh); std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, OO, bb, bo); report(f.name + " [seg]", sh, WS, K, bb, bo, nmP); scan(S, WP, K, std::min<long>(OO, 5000), bb, bo); report(f.name + " [page]", sh, WP, K, bb, bo, nmP); } } }
        if (set == "combo") { needPrimes(O + 4000); needSpf(std::max<long>(2 * O + 8000, PR[O + 2000] + 10)); auto F = numFamilies(); std::map<std::string, std::vector<int64_t>> core;
            for (auto& f : F) for (std::string n : {"primes", "phi(n)", "naturals", "fibonacci", "sigma(n)", "pi digits b10", "GP cycle", "prime cumsum", "lucas", "squares"}) if (f.name == n) core[n] = f.gen(O + 1500);
            std::vector<std::string> KW = {"divinity", "firfumferenfe", "circumference", "cicada", "instar", "parable", "primus", "liber", "koan", "welcome", "pilgrim", "emergence", "wisdom", "sacred", "totient", "primes", "consumption", "preservation", "adherence", "selfreliance", "mobius", "obscura", "aethereal", "interconnectedness", "deepweb", "anend", "warning", "truth", "within", "emerge", "shed", "surface", "enlightened", "deception", "knowthis", "liberprimus", "gematriaprimus", "threethreezeroone"};
            auto go = [&](const std::string& nm, const std::vector<int>& K) { std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, O, bb, bo); report(nm + " [seg]", 0, WS, K, bb, bo, nmP); scan(S, WP, K, std::min<long>(O, 5000), bb, bo); report(nm + " [page]", 0, WP, K, bb, bo, nmP); };
            std::vector<std::string> names; for (auto& [n, v] : core) names.push_back(n);
            for (size_t a = 0; a < names.size(); a++) for (size_t b = a + 1; b < names.size(); b++) for (int sg : {1, -1}) { auto& A = core[names[a]]; auto& B = core[names[b]]; std::vector<int64_t> v(A.size()); for (size_t i = 0; i < v.size(); i++) v[i] = (A[i] % 29) + sg * (B[i] % 29); go(names[a] + (sg > 0 ? " + " : " - ") + names[b], mod29(v, 0)); }
            for (auto& n : names) for (auto& kw : KW) { auto k = translit(kw, 0); auto& A = core[n]; for (int sg : {1, -1}) { std::vector<int64_t> v(A.size()); for (size_t i = 0; i < v.size(); i++) v[i] = (A[i] % 29) + sg * k[i % k.size()]; go(n + (sg > 0 ? " + vig " : " - vig ") + kw, mod29(v, 0)); } } }
        if (set == "rline" || set == "rsent") { RST_KIND = set == "rline" ? 1 : 2; auto WR = windows(C, 1); int nr = 0; for (auto& w : WR) for (char x : w.rst) nr += x; std::printf("restart-%s windows: %zu, %d restarts inside them, offsets 0..%ld\n", set.c_str(), WR.size(), nr, O);
            needPrimes(400000); needSpf(PR[300000] + 10);
            { auto K = mod29(std::vector<int64_t>(PR.begin(), PR.begin() + 5000), 28); auto hw = tokens(read_file(GD + HELDOUT + ".txt")); Win w; int prev = -1;
                for (int k = 0; k < NW; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty()) { k--; continue; } bool r = k % 3 == 0; w.rst.push_back(r); static long j = 0; if (r) j = 0; w.ws.push_back(w.c.size()); for (int x : p) { int o = Ec(x, K[j], 0, false); if (o == prev) { j++; o = Ec(x, K[j], 0, false); } j++; w.c.push_back(o); prev = o; } w.wl.push_back(w.c.size() - w.ws.back()); }
                std::string tt; double sc = S.run<true>(w, K.data(), K.size(), 0, 0, false, NW, 0, 0, &tt); std::printf("plant (primes - 1, restart every 3 words): score %+.1f  %s\n", sc, tt.c_str()); std::fflush(stdout); if (getenv("WOS_PLANTONLY")) return 0; }
            auto F = numFamilies(); auto L = lpFamilies(); F.insert(F.end(), L.begin(), L.end());
            for (auto& f : F) { auto raw = f.gen(O + 1500); if (raw.size() < 1000) continue; for (int sh : {0, 1, 28}) { auto K = mod29(raw, sh); std::vector<double> bb; std::vector<long> bo; scan(S, WR, K, O, bb, bo); report(f.name + " [" + set + "]", sh, WR, K, bb, bo, nmP); } } }
        if (set == "decim") { needPrimes(O * 14 + 4000); needPrimes(PR[O + 2000] + 10); needSpf(std::max<long>(28 * O + 8000, PR[O + 2000] + 10)); auto F = numFamilies(); auto L = lpFamilies(); F.insert(F.end(), L.begin(), L.end());
            std::set<std::string> core = {"RANDOM control 0", "primes", "phi(n)", "naturals", "fibonacci", "sigma(n)", "pi digits b10", "pi digits b29", "e digits b29", "prime cumsum", "lucas", "tau(n)", "mu(n)", "prime gaps", "lp_plain_gp", "lp_text", "lp_sha_hash_chain", "inv3301"};
            for (auto& f : F) { if (!core.count(f.name)) continue; for (int s : {2, 3, 4, 5, 6, 7, 8, 11, 13}) { long Os = O / s; auto raw = f.gen(s * (Os + 1500)); if ((long)raw.size() < s * (Os + 1500)) continue; for (int r = 0; r < s; r++) { std::vector<int64_t> v; for (long i = r; i < (long)raw.size(); i += s) v.push_back(raw[i]); auto K = mod29(v, 0); std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, Os, bb, bo); report(f.name + " every " + std::to_string(s) + "th from " + std::to_string(r), 0, WS, K, bb, bo, nmP); } } } }
        if (set == "diff") { needPrimes(O + 4000); needPrimes(PR[O + 2000] + 10); needSpf(std::max<long>(2 * O + 8000, PR[O + 2000] + 10)); auto F = numFamilies(); auto L = lpFamilies(); F.insert(F.end(), L.begin(), L.end());
            for (int dm = 0; dm < 3; dm++) { std::vector<Win> WD = WS; for (auto& w : WD) { std::vector<int> c = w.c; int pv = w.prev; for (size_t i = 0; i < c.size(); i++) { int prev = i ? w.c[i - 1] : pv; if (prev < 0) prev = 0; c[i] = dm == 0 ? (w.c[i] - prev + 29) % 29 : dm == 1 ? (w.c[i] + prev) % 29 : (prev - w.c[i] + 29) % 29; } w.c = c; w.prev = -1; }
                static const char* DN[3] = {"c-c_prev", "c+c_prev", "c_prev-c"};
                for (auto& f : F) { auto raw = f.gen(O + 1500); if (raw.size() < 2000) continue; long OO = std::min<long>(O, raw.size() - 1000); for (int sh : {0, 1, 28}) { auto K = mod29(raw, sh); std::vector<double> bb; std::vector<long> bo; scan(S, WD, K, OO, bb, bo); report(f.name + " [diff " + DN[dm] + "]", sh, WD, K, bb, bo, nmP); } } } }
        if (set == "big") { std::vector<std::pair<std::string, mpz_class>> N; mpz_class x;
            mpz_ui_pow_ui(x.get_mpz_t(), 3301, 3301); N.push_back({"3301^3301", x}); mpz_ui_pow_ui(x.get_mpz_t(), 1033, 1033); N.push_back({"1033^1033", x}); mpz_ui_pow_ui(x.get_mpz_t(), 2, 3301); N.push_back({"2^3301", x}); mpz_ui_pow_ui(x.get_mpz_t(), 2, 1033); N.push_back({"2^1033", x});
            mpz_fac_ui(x.get_mpz_t(), 3301); N.push_back({"3301!", x}); mpz_fac_ui(x.get_mpz_t(), 1033); N.push_back({"1033!", x}); mpz_primorial_ui(x.get_mpz_t(), 3301); N.push_back({"primorial(3301)", x}); mpz_ui_pow_ui(x.get_mpz_t(), 3301, 1033); N.push_back({"3301^1033", x}); mpz_ui_pow_ui(x.get_mpz_t(), 1033, 3301); N.push_back({"1033^3301", x});
            x.set_str("36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4", 16); N.push_back({"An End hash", x}); { mpz_class y; mpz_pow_ui(y.get_mpz_t(), x.get_mpz_t(), 40); N.push_back({"An End hash^40", y}); }
            for (auto& [n, v] : N) for (int b : {10, 29}) for (int rv = 0; rv < 2; rv++) { std::string s = v.get_str(b); if (rv) std::reverse(s.begin(), s.end()); std::vector<int64_t> d; for (char c : s) d.push_back(c <= 57 ? c - 48 : c <= 90 ? c - 55 : c - 87); if (d.size() < 1200) continue; auto K = mod29(d, 0); long OO = (long)K.size() - 600; std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, OO, bb, bo); report(n + " b" + std::to_string(b) + (rv ? " reversed" : ""), 0, WS, K, bb, bo, nmP); }
            size_t tot = 20000; for (std::string n : {"lp_text", "lp_plain", "lp_text_gp", "lp_plain_gp"}) { auto v = corpus_stream(n, 16000); if (n.find("plain") != std::string::npos) v.resize(5500); for (int t = 0; t < 3; t++) { std::vector<int> K = v; if (t != 1) std::reverse(K.begin(), K.end()); if (t >= 1) for (auto& k : K) k = 28 - k; while (K.size() < tot) K.insert(K.end(), K.begin(), K.begin() + std::min(K.size(), tot - K.size())); std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, (long)K.size() - 600, bb, bo); report(n + (t == 0 ? " reversed" : t == 1 ? " atbash" : " reversed atbash"), 0, WS, K, bb, bo, nmP); } } }
        if (set == "img") { for (int im = 0; im < 75; im++) { char fn[128]; std::snprintf(fn, sizeof fn, "/home/justin/code/3301/data/lp-images/%02d.jpg", im); std::string b = read_file(fn); if (b.size() < 20000) continue;
                size_t sos = b.find("\xFF\xDA"); if (sos == std::string::npos) sos = 0; else sos += 2 + ((unsigned char)b[sos + 2] << 8 | (unsigned char)b[sos + 3]);
                for (int src = 0; src < 3; src++) { std::string s = src == 0 ? b.substr(0, 20000) : src == 1 ? b.substr(sos, 20000) : std::string(b.rbegin(), b.rbegin() + 20000);
                    for (int map = 0; map < 2; map++) { std::vector<int> K; for (unsigned char c : s) { if (map && c >= 232) continue; K.push_back(c % 29); } std::vector<double> bb; std::vector<long> bo; static const char* SN[3] = {"start", "scan data", "end reversed"};
                        scan(S, WP, K, 5000, bb, bo); report(std::string("image ") + std::to_string(im) + " " + SN[src] + (map ? " reject" : " mod29"), 0, WP, K, bb, bo, nmP); } } } }
        if (set == "sent") { auto WT = windows(C, 2); std::printf("sentence-start windows: %zu, offsets 0..%ld\n", WT.size(), O); needPrimes(O + 400000); needSpf(PR[O + 300000] + 10); auto F = numFamilies(); auto L = lpFamilies(); F.insert(F.end(), L.begin(), L.end());
            for (auto& f : F) { auto raw = f.gen(O + 1500); if (raw.size() < 1000) continue; for (int sh : {0, 1, 28}) { auto K = mod29(raw, sh); std::vector<double> bb; std::vector<long> bo; scan(S, WT, K, O, bb, bo); report(f.name + " [sent]", sh, WT, K, bb, bo, nmP); } } }
        if (set == "text" || set == "all") { std::printf("text keys (segment windows, every offset of the book):\n");
            for (auto& [n, f] : textKeys()) { for (int m = 0; m < 4; m++) { auto K = textRunes(f, m); if (K.size() < 5000) { std::printf("  %s: missing\n", n.c_str()); break; } long OO = K.size() - 1000; std::vector<double> bb; std::vector<long> bo; scan(S, WS, K, OO, bb, bo);
                    static const char* MN[4] = {"runes", "GP mod 29", "running sum", "running GP sum"}; report(n + " / " + MN[m], 0, WS, K, bb, bo, nm); } } }
        std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.sc > b.sc; }); std::printf("\ntop 10 by score:\n"); for (size_t i = 0; i < std::min<size_t>(10, hits.size()); i++) std::printf("  %+8.1f  %s shift %d conv %d off %ld\n", hits[i].sc, hits[i].fam.c_str(), hits[i].shift, hits[i].conv, hits[i].off);
        return 0; } }
