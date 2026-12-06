// Seeded PRNG keystreams under the E56w+n decoder (attempts PRNG1). RK1/RK2: the key is flat, and a seeded generator is the simplest
// flat key a puzzle author would use. Dukotah's ledger ran 2^32 MT seeds through a filler-blind decoder (power ~0.02 at the fitted filler
// rate). Streams, key restarting at each unsolved segment start: (0) std::mt19937(seed), x mod 29; (1) the same, floor(x*29/2^32);
// (2) Python random.seed(seed) (init_by_array) then randrange(29) (getrandbits(5), rejecting >= 29); (3) glibc srand(seed)/rand() mod 29.
// Seeds 0 .. 2^B - 1. Stage 1 (drift/filler DP, unigram, 120 runes) over 8 segment starts x 6 conventions; the best 40 per stream go to
// stage 2 (4-gram beam with fillers, skips and echoes, 200 runes). Plant per stream: English under the full rule keyed by a random seed,
// searched over a +-100,000 seed window, must come out on top.
// Usage: prngdec [B=22] [pages|segs] [generators, e.g. 45]   (pages: key restarts at every unsolved page start; attempts PRNG2)
// Generators 4 (java.util.Random(seed).nextInt(29)) and 5 (MSVC srand(seed), rand() % 29) added for PRNG3; 6 (Python 2 random.seed(n),
// int(random()*29) as in randrange/choice) and 7 (numpy legacy RandomState(n).randint(29): init_genrand, low 5 bits, reject > 28) for PRNG4.
#include <atomic>
#include <cstdio>
#include <random>
#include <thread>
#include "e56core.hpp"
#include "sha512.hpp"
using namespace e56;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const int KL = NR2 + 70;
// Generator 8 (PRNG5): Python 3 random.seed(<string>) (version 2: a = bytes + sha512(bytes), int.from_bytes(a, "big"), init_by_array with
// 32-bit words least significant first), then randrange(29). The seed index points into WORDS (PRNG_WORDS file, one seed string per line).
static std::vector<std::string> WORDS;
// PRNG_INTS (PRNG6): file of integer seeds, one per line; generators 0-7 then read seed index q as INTS[q].
static std::vector<uint32_t> INTS;
static std::vector<uint32_t> pyStrKey(const std::string& w) { std::vector<uint8_t> a(w.begin(), w.end()); auto h = sha::sha512(a); a.insert(a.end(), h.begin(), h.end()); std::vector<uint32_t> k; for (int e = (int)a.size(); e > 0; e -= 4) { uint32_t v = 0; for (int b = std::max(0, e - 4); b < e; b++) v = (v << 8) | a[b]; k.push_back(v); } while (k.size() > 1 && k.back() == 0) k.pop_back(); return k; }
struct PyMT { uint32_t mt[624]; int i; void init(uint32_t s) { mt[0] = s; for (i = 1; i < 624; i++) mt[i] = 1812433253u * (mt[i - 1] ^ (mt[i - 1] >> 30)) + i; }
    void initArr(const std::vector<uint32_t>& key) { init(19650218u); int a = 1, b = 0, n = 624, k = n > (int)key.size() ? n : key.size();
        for (; k; k--) { mt[a] = (mt[a] ^ ((mt[a - 1] ^ (mt[a - 1] >> 30)) * 1664525u)) + key[b] + b; a++; b++; if (a >= n) { mt[0] = mt[n - 1]; a = 1; } if (b >= (int)key.size()) b = 0; }
        for (k = n - 1; k; k--) { mt[a] = (mt[a] ^ ((mt[a - 1] ^ (mt[a - 1] >> 30)) * 1566083941u)) - a; a++; if (a >= n) { mt[0] = mt[n - 1]; a = 1; } } mt[0] = 0x80000000u; i = 624; }
    uint32_t next() { if (i >= 624) { for (int k = 0; k < 624; k++) { uint32_t y = (mt[k] & 0x80000000u) | (mt[(k + 1) % 624] & 0x7fffffffu); mt[k] = mt[(k + 397) % 624] ^ (y >> 1) ^ (y & 1 ? 0x9908b0dfu : 0); } i = 0; }
        uint32_t y = mt[i++]; y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680u; y ^= (y << 15) & 0xefc60000u; y ^= y >> 18; return y; } };
static void gen(int g, uint32_t seed, int* out) { if (g < 8 && !INTS.empty()) seed = INTS[seed % INTS.size()];
    if (g <= 1) { std::mt19937 m(seed); for (int i = 0; i < KL; i++) { uint32_t x = m(); out[i] = g == 0 ? x % 29 : (int)((uint64_t)x * 29 >> 32); } return; }
    if (g == 9) { int32_t hc = 0; for (unsigned char ch : WORDS[seed % WORDS.size()]) hc = (int32_t)((uint32_t)hc * 31u + ch); uint64_t s = ((uint64_t)(int64_t)hc ^ 0x5DEECE66DULL) & ((1ULL << 48) - 1); auto nx = [&]() { s = (s * 0x5DEECE66DULL + 0xB) & ((1ULL << 48) - 1); return (int32_t)(s >> 17); };
        for (int i = 0; i < KL; i++) { int32_t bits, val; do { bits = nx(); val = bits % 29; } while (bits - val + 28 < 0); out[i] = val; } return; }  // new java.util.Random(word.hashCode()).nextInt(29)
    if (g == 8 && getenv("PRNG_PY2STR")) { const std::string& w = WORDS[seed % WORDS.size()]; int64_t x = w.empty() ? 0 : (int64_t)((uint64_t)(unsigned char)w[0] << 7); for (unsigned char ch : w) x = (int64_t)(((uint64_t)x * 1000003ull) ^ ch); x ^= (int64_t)w.size(); if (x == -1) x = -2; if (w.empty()) x = 0;
        uint64_t a = x < 0 ? (uint64_t)(-(x + 1)) + 1 : (uint64_t)x; std::vector<uint32_t> k = {(uint32_t)a}; if (a >> 32) k.push_back((uint32_t)(a >> 32)); PyMT m; m.initArr(k); for (int i = 0; i < KL; i++) { uint32_t p = m.next() >> 5, q = m.next() >> 6; double r = (p * 67108864.0 + q) * (1.0 / 9007199254740992.0); out[i] = (int)(r * 29); } return; }  // Python 2: random.seed(hash(str)), int(random()*29)
    if (g == 8 && getenv("PRNG_BIGINT")) { const std::string& h = WORDS[seed % WORDS.size()]; std::vector<uint32_t> k; for (int e = (int)h.size(); e > 0; e -= 8) { uint32_t v = 0; for (int b = std::max(0, e - 8); b < e; b++) { char ch = h[b]; v = v * 16 + (ch <= '9' ? ch - '0' : (ch | 32) - 'a' + 10); } k.push_back(v); } while (k.size() > 1 && k.back() == 0) k.pop_back(); PyMT m; m.initArr(k);
        if (getenv("PRNG_FLOATOUT")) { for (int i = 0; i < KL; i++) { uint32_t p = m.next() >> 5, q = m.next() >> 6; double r = (p * 67108864.0 + q) * (1.0 / 9007199254740992.0); out[i] = (int)(r * 29); } } else for (int i = 0; i < KL; i++) { uint32_t r; do r = m.next() >> 27; while (r >= 29); out[i] = r; } return; }  // Python random.seed(<big int, hex>)
    if (g == 8 && getenv("PRNG_PY3FLOAT")) { PyMT m; m.initArr(pyStrKey(WORDS[seed % WORDS.size()])); for (int i = 0; i < KL; i++) { uint32_t p = m.next() >> 5, q = m.next() >> 6; double r = (p * 67108864.0 + q) * (1.0 / 9007199254740992.0); out[i] = (int)(r * 29); } return; }  // Python 3 seed(str), int(random()*29)
    if (g == 8) { PyMT m; m.initArr(pyStrKey(WORDS[seed % WORDS.size()])); for (int i = 0; i < KL; i++) { uint32_t r; do r = m.next() >> 27; while (r >= 29); out[i] = r; } return; }
    if (g == 2) { PyMT m; m.initArr({seed}); for (int i = 0; i < KL; i++) { uint32_t r; do r = m.next() >> 27; while (r >= 29); out[i] = r; } return; }
    if (g == 4) { uint64_t s = ((uint64_t)seed ^ 0x5DEECE66DULL) & ((1ULL << 48) - 1); auto nx = [&]() { s = (s * 0x5DEECE66DULL + 0xB) & ((1ULL << 48) - 1); return (int32_t)(s >> 17); };
        for (int i = 0; i < KL; i++) { int32_t bits, val; do { bits = nx(); val = bits % 29; } while (bits - val + 28 < 0); out[i] = val; } return; }  // java.util.Random(seed).nextInt(29)
    if (g == 6) { PyMT m; m.initArr({seed}); for (int i = 0; i < KL; i++) { uint32_t a = m.next() >> 5, b = m.next() >> 6; double r = (a * 67108864.0 + b) * (1.0 / 9007199254740992.0); out[i] = (int)(r * 29); } return; }  // Python 2 randrange(29) / choice
    if (g == 7) { std::mt19937 m(seed); for (int i = 0; i < KL; i++) { uint32_t v; do v = m() & 31; while (v > 28); out[i] = v; } return; }  // numpy legacy RandomState(seed).randint(29)
    if (g == 5) { uint32_t s = seed; for (int i = 0; i < KL; i++) { s = s * 214013u + 2531011u; out[i] = ((s >> 16) & 0x7fff) % 29; } return; }  // MSVC srand(seed); rand() % 29
    int32_t r[344 + KL]; r[0] = seed ? seed : 1; for (int i = 1; i < 31; i++) { int64_t hi = r[i - 1] / 127773, lo = r[i - 1] % 127773; int64_t w = 16807 * lo - 2836 * hi; if (w < 0) w += 2147483647; r[i] = w; }
    for (int i = 31; i < 34; i++) r[i] = r[i - 31]; for (int i = 34; i < 344 + KL; i++) r[i] = (uint32_t)r[i - 31] + (uint32_t)r[i - 3]; for (int i = 0; i < KL; i++) out[i] = ((uint32_t)r[i + 344] >> 1) % 29; }
static const char* GN[10] = {"mt19937 mod 29", "mt19937 scaled", "Python random.randrange(29)", "glibc rand() mod 29", "Java Random.nextInt(29)", "MSVC rand() % 29", "Python 2 randrange(29)", "numpy RandomState.randint(29)", "Python 3 seed(string)", "Java Random(word.hashCode())"};
int main(int argc, char** argv) { int B = argc > 1 ? std::stoi(argv[1]) : 22; uint32_t NS = 1u << B;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    { uint32_t s = 0; std::mt19937 chk(5489); (void)s; PyMT p; p.initArr({0}); std::printf("check: Python random.seed(0) first getrandbits(32) = %u (CPython gives 3626764237)\n", p.next()); }
    std::vector<Win> wins; std::vector<int> wseg; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); wins.push_back(mkwin(std::vector<int>(C.runes.begin() + a, C.runes.begin() + a + NR2), std::vector<int>(C.word.begin() + a, C.word.begin() + a + NR2))); wseg.push_back(s); }
    bool PAGES = argc > 2 && std::string(argv[2]) == "pages"; if (PAGES) { wins.clear(); wseg.clear(); int prevp = -1; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i + NR2 <= b; i++) if (C.page[i] != prevp) { prevp = C.page[i]; wins.push_back(mkwin(std::vector<int>(C.runes.begin() + i, C.runes.begin() + i + NR2), std::vector<int>(C.word.begin() + i, C.word.begin() + i + NR2))); wseg.push_back(C.page[i]); } } std::printf("pages mode: key restarts at each of %zu page starts (attempts PRNG2; the seg column below is the page number)\n", wins.size()); }
    auto sweep = [&](int g, const std::vector<Win>& W, uint32_t s0, uint32_t s1, std::string* desc, std::string* txt) { const int T = 16, K = 40; std::vector<std::vector<std::pair<double, uint64_t>>> top(T); std::atomic<uint32_t> nx{s0};
        std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back([&, t] { int ks[KL]; auto& tp = top[t]; for (uint32_t s; (s = nx.fetch_add(256)) < s1;) for (uint32_t q = s; q < std::min(s1, s + 256); q++) { gen(g, q, ks);
                for (size_t w = 0; w < W.size(); w++) for (int cv = 0; cv < 6; cv++) { double v = stage1(W[w], ks, cv / 2, cv % 2); if ((int)tp.size() < K || v > tp.back().first) { tp.push_back({v, ((uint64_t)q << 16) | (w << 4) | cv}); std::sort(tp.rbegin(), tp.rend()); if ((int)tp.size() > K) tp.pop_back(); } } } });
        for (auto& x : th) x.join(); std::vector<std::pair<double, uint64_t>> all; for (auto& tp : top) all.insert(all.end(), tp.begin(), tp.end()); std::sort(all.rbegin(), all.rend()); all.resize(std::min<size_t>(K, all.size()));
        double best = -1e9; for (auto& [v, code] : all) { uint32_t q = code >> 16; int w = (code >> 4) & 0xfff, cv = code & 15; int ks[KL]; gen(g, q, ks); std::string t; int nf; double s2 = stage2(W[w], ks, cv / 2, cv % 2, &t, &nf);
            if (s2 > best) { best = s2; char d[200]; std::snprintf(d, sizeof d, "seed %u, window %d, conv %d, stage1 %.3f", q, w, cv, v); *desc = d; *txt = t; } } return best; };
    auto EW = english_words(EN); std::mt19937 rng(424242); std::uniform_real_distribution<double> u(0, 1);
    std::vector<int> G = {0, 1, 2, 3}; if (PAGES) G = {0, 2}; if (argc > 3) { G.clear(); for (char ch : std::string(argv[3])) if (ch >= '0' && ch <= '9') G.push_back(ch - '0'); }
    { uint64_t s = 0x5DEECE66DULL; s = (s * 0x5DEECE66DULL + 0xB) & ((1ULL << 48) - 1); uint32_t m = 1; m = m * 214013u + 2531011u;
        { PyMT p; p.initArr({0}); uint32_t a = p.next() >> 5, b = p.next() >> 6; std::mt19937 q(0); std::printf("check: Python random.seed(0); random() = %.16f (gives 0.8444218515250481); numpy seed 0 randint(10, size=5) =", (a * 67108864.0 + b) / 9007199254740992.0); for (int i = 0; i < 5; i++) { uint32_t v; do v = q() & 15; while (v > 9); std::printf(" %u", v); } std::printf(" (gives 5 0 3 3 7)\n"); }
        std::printf("check: Java new Random(0).nextInt() = %d (JDK gives -1155484576); MSVC srand(1) rand() = %u (gives 41)\n", (int32_t)(s >> 16), (m >> 16) & 0x7fff); }
    if (getenv("PRNG_WORDS")) { std::FILE* f = std::fopen(getenv("PRNG_WORDS"), "r"); char buf[512]; while (f && std::fgets(buf, sizeof buf, f)) { std::string s(buf); while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back(); if (!s.empty()) WORDS.push_back(s); } if (f) std::fclose(f); std::printf("%zu seed strings; key words for \"hello\": %zu; Java \"hello\".hashCode() = %d (JDK gives 99162322)\n", WORDS.size(), pyStrKey("hello").size(), [] { int32_t h = 0; for (unsigned char c : std::string("hello")) h = (int32_t)((uint32_t)h * 31u + c); return h; }()); }
    if (getenv("PRNG_INTS")) { std::FILE* f = std::fopen(getenv("PRNG_INTS"), "r"); unsigned long v; while (f && std::fscanf(f, "%lu", &v) == 1) INTS.push_back((uint32_t)v); if (f) std::fclose(f); std::printf("%zu integer seeds from %s\n", INTS.size(), getenv("PRNG_INTS")); }
    for (int g : G) { uint32_t seed = (g >= 8 || !INTS.empty()) ? rng() % (g >= 8 ? WORDS.size() : INTS.size()) : 100000 + rng() % (NS - 200000); int ks[KL]; gen(g, seed, ks); int cv = rng() % 6; long j = 0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % 100000;
        for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); wid.push_back(wi); prev = x; } if (i == L) break;
            int x = Ec(pw[i], ks[j], cv / 2, cv % 2); if (x == prev && u(rng) < 0.81) { j++; x = Ec(pw[i], ks[j], cv / 2, cv % 2); } j++; c.push_back(x); wid.push_back(wi); prev = x; } }
        c.resize(NR2); wid.resize(NR2); std::string d, t; double s = (g >= 8 || !INTS.empty()) ? sweep(g, {mkwin(c, wid)}, 0, g >= 8 ? WORDS.size() : INTS.size(), &d, &t) : sweep(g, {mkwin(c, wid)}, seed - 100000, seed + 100000, &d, &t); std::printf("plant %-28s seed %u conv %d -> %.3f [%s] %s\n   %.80s\n", GN[g], seed, cv, s, d.c_str(), d.find("seed " + std::to_string(seed) + ",") == 0 ? "OK" : "MISSED", t.c_str()); std::fflush(stdout); }
    std::printf("\nseeds 0..2^%d, 8 segment starts, 6 conventions (English ~ -2.2; plants above; noise ~ -3.3)\n", B);
    uint32_t S0 = getenv("PRNG_S0") ? std::stoul(getenv("PRNG_S0")) : 0, S1 = getenv("PRNG_S1") ? std::stoul(getenv("PRNG_S1")) : NS; if (getenv("PRNG_S0")) std::printf("real sweep over seeds %u..%u (PRNG_S0/S1)\n", S0, S1);
    for (int g : G) { std::string d, t; double s = g >= 8 ? sweep(g, wins, 0, WORDS.size(), &d, &t) : !INTS.empty() ? sweep(g, wins, 0, INTS.size(), &d, &t) : sweep(g, wins, S0, S1, &d, &t); if (g < 8 && !INTS.empty()) { uint32_t q = std::stoul(d.substr(5)); d += " = " + std::to_string(INTS[q]); } if (g >= 8) { uint32_t q = std::stoul(d.substr(5)); d += " = \"" + WORDS[q] + "\""; } std::printf("%-28s best %.3f [%s, seg %d]\n   %.90s\n", GN[g], s, d.c_str(), wseg[std::stoi(d.substr(d.find("window ") + 7))], t.c_str()); std::fflush(stdout); } }
