// Attack the fully red paragraph on page 68 (segment 15) on its own: shifts/Atbash, short Vigenere keys,
// and key streams at every offset. Scored with the 4-gram English model (mean log-prob per rune;
// English ~ -2.1, random ~ -3.4).
//
//   redpara [offmax]
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};

static double lmscore(const NGram& lm, const std::vector<int>& p) {
    double s = 0; int a = 0, b = 0, c = 0, m = 0;
    for (int x : p) { s += lm.lp(m, a, b, c, x); a = b; b = c; c = x; if (m < 3) m++; }
    return s / p.size();
}
static inline int md(int x) { return ((x % N) + N) % N; }
// conv 0: p = c - k ; 1: p = c + k ; 2: p = k - c ; atb: final p -> 28 - p
static inline int dec(int c, int k, int cv, bool atb) { int p = cv == 0 ? md(c - k) : cv == 1 ? md(c + k) : md(k - c); return atb ? 28 - p : p; }

int main(int argc, char** argv) {
    int offmax = argc > 1 ? std::stoi(argv[1]) : 100000;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    // red paragraph: page 68, rune-bearing lines 6..8 plus the last rune of line 5 (from `ocr red`)
    std::vector<int> lines; for (size_t i = 0; i < C.runes.size(); i++) if (C.page[i] == 68 && (lines.empty() || lines.back() != C.line[i])) lines.push_back(C.line[i]);
    int a = -1, b = -1;
    for (size_t i = 0; i < C.runes.size(); i++) { if (C.line[i] == lines[5]) a = i; if (C.line[i] == lines[8]) b = i + 1; }  // a ends as last rune of line 5
    std::vector<int> ct(C.runes.begin() + a, C.runes.begin() + b);
    int dbl = 0; std::vector<int> cnt(N); for (size_t i = 0; i < ct.size(); i++) { cnt[ct[i]]++; if (i && ct[i] == ct[i - 1]) dbl++; }
    double ioc = 0; for (int x : cnt) ioc += x * (x - 1.0); ioc = ioc / (ct.size() * (ct.size() - 1.0)) * N;
    std::printf("red paragraph: corpus %d..%d, %zu runes, doublets %d (random expects %.1f), IoC %.2f\n  %s\n", a, b, ct.size(), dbl, (ct.size() - 1) / 29.0, ioc, to_lat(ct).c_str());
    std::printf("  words:"); for (int i = a; i < b; i++) std::printf("%s%s", (i > a && C.word[i] != C.word[i - 1]) ? " " : "", LAT[C.runes[i]]); std::printf("\n");
    // noise level: random rune strings of this length
    std::mt19937 rng(1); std::vector<double> noise;
    for (int t = 0; t < 20000; t++) { std::vector<int> r(ct.size()); for (auto& x : r) x = rng() % N; noise.push_back(lmscore(lm, r)); }
    std::sort(noise.begin(), noise.end()); std::printf("noise: random strings median %.2f, max of 20000 %.2f\n", noise[noise.size() / 2], noise.back());
    struct Res { double s; std::string what, text; }; std::vector<Res> top;
    auto add = [&](double s, std::string w, const std::vector<int>& p) { top.push_back({s, w, to_lat(p)}); if (top.size() > 4000) { std::sort(top.begin(), top.end(), [](auto& x, auto& y) { return x.s > y.s; }); top.resize(50); } };
    std::vector<int> p(ct.size());
    // A: shifts and Atbash
    for (int k = 0; k < N; k++) for (int cv = 0; cv < 3; cv++) for (int at = 0; at < 2; at++) { for (size_t i = 0; i < ct.size(); i++) p[i] = dec(ct[i], k, cv, at); add(lmscore(lm, p), "shift " + std::to_string(k) + " conv " + std::to_string(cv) + (at ? " atb" : ""), p); }
    // B: Vigenere period 2..4 exhaustive (conv 0/2, atbash both)
    for (int per = 2; per <= 4; per++) { int tot = 1; for (int q = 0; q < per; q++) tot *= N;
        for (int key = 0; key < tot; key++) { int kk[4], t = key; for (int q = 0; q < per; q++) { kk[q] = t % N; t /= N; }
            for (int cv = 0; cv < 3; cv += 2) for (int at = 0; at < 2; at++) { for (size_t i = 0; i < ct.size(); i++) p[i] = dec(ct[i], kk[i % per], cv, at); double s = lmscore(lm, p); if (s > -2.9) { std::string w = "vig"; for (int q = 0; q < per; q++) w += " " + std::to_string(kk[q]); add(s, w + " conv " + std::to_string(cv) + (at ? " atb" : ""), p); } } } }
    // C: streams at every offset (plain sequential key, no collision rule)
    std::vector<std::string> names = {"primes", "totients", "e29", "pi29", "inv1033", "inv3301", "phi_n", "sigma_n", "prime_cumsum", "totient_cumsum", "prime_indexed_primes", "primes_stride2", "primes_stride3", "n_times_prime", "sum_phi_n", "fibonacci", "naturals", "lp_text", "lp_plain", "lp_text_gp", "lp_sha_hash_chain", "lp_sha_hash_ctr", "lp_sha_hex_chain", "lp_sha_b60_chain", "gfib_blocks", "gfib_pstep_cyc"};
    for (auto& nm : names) { std::vector<int> ks; try { ks = stream(nm, offmax + ct.size() + 2); } catch (...) { std::printf("(skip %s)\n", nm.c_str()); continue; }
        for (int o = 0; o < offmax; o++) for (int cv = 0; cv < 3; cv++) for (int at = 0; at < 2; at++) {
            if (nm == "lp_text" && o + (int)ct.size() > a && o < b) continue;  // the paragraph itself
            for (size_t i = 0; i < ct.size(); i++) p[i] = dec(ct[i], ks[o + i], cv, at); double s = lmscore(lm, p); if (s > -2.9) add(s, nm + " @" + std::to_string(o) + " conv " + std::to_string(cv) + (at ? " atb" : ""), p); } }
    std::sort(top.begin(), top.end(), [](auto& x, auto& y) { return x.s > y.s; });
    std::printf("TOP 15:\n"); for (int i = 0; i < 15 && i < (int)top.size(); i++) std::printf("  %.3f  %-40s %s\n", top[i].s, top[i].what.c_str(), top[i].text.c_str());
}
