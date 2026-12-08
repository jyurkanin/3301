// Text-driven key stepping (attempts STEP1). The key index moves by an amount set by the plaintext (or cipher) rune just processed, a
// text-dependent key in Cicada's prime / Gematria style. Rules, with ptr the index into a key stream S (key = S[ptr] mod 29):
//   P1 ptr += 1 + p          P2 ptr += GP(p)          P3 ptr += 1 + GP(p) mod 29        P4 ptr += 2 if p is the previous plain rune else 1
//   C1 ptr += 1 + c          C2 ptr += GP(c)          C3 ptr += 1 + (c mod 2)
// Fillers (≤ 1 per word ≥ 2 runes) do not move the pointer; beam of 24 pointers per word boundary; WOS word score; staged aborts as WOS.
// Streams: core number streams + LP / hash streams; start pointer 0..O-1; 8 segment windows of 12 words; 6 conventions.
// Plant: shuffled held-out English under rule P2 with primes, must score > +10 at the true start and conv.
#include <atomic>
#include <functional>
#include <cstdio>
#include <map>
#include <mutex>
#include <random>
#include <thread>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static const int NR = 7; static const char* RN[NR] = {"P1 +1+p", "P2 +GP(p)", "P3 +1+GP(p)%29", "P4 +2 on repeat", "C1 +1+c", "C2 +GP(c)", "C3 +1+(c%2)"};
static inline long step(int rule, int p, int pprev, int c) { switch (rule) { case 0: return 1 + p; case 1: return GP[p]; case 2: return 1 + GP[p] % 29; case 3: return p == pprev ? 2 : 1; case 4: return 1 + c; case 5: return GP[c]; default: return 1 + (c & 1); } }
struct St { double sc; long ptr; int pprev; std::string txt; };
template <bool TR_>
static double run(const Model& M, const Win& w, const std::vector<int>& K, long start, int rule, int conv, int nw, bool abort, std::string* out = nullptr) {
    std::vector<St> beam = {{0, start, -1, ""}}; int mode = conv / 2; bool atb = conv % 2; int buf[64];
    for (int wi = 0; wi < nw && wi < (int)w.ws.size(); wi++) { std::vector<St> nx; int s0 = w.ws[wi], L = w.wl[wi];
        for (auto& b : beam) for (int f = -1; f < (L >= 2 ? L : 0); f++) { long ptr = b.ptr; int pp = b.pprev, len = 0; bool ok = true; std::string t;
                for (int j = 0; j < L; j++) { if (j == f) { if (TR_) t += "_"; continue; } if (ptr >= (long)K.size()) { ok = false; break; } int c = w.c[s0 + j]; int p = Dc(c, K[ptr], mode, atb); buf[len++] = p; if (TR_) t += LAT[p]; ptr += step(rule, p, pp, c); pp = p; }
                if (!ok || len == 0) continue; double s = b.sc + M.wllr(buf, len) + (f < 0 ? (L >= 2 ? std::log(0.6) : 0) : std::log(0.4 / L)); nx.push_back({s, ptr, pp, TR_ ? b.txt + (wi ? "." : "") + t : ""}); }
        if (nx.empty()) return -1e9; std::sort(nx.begin(), nx.end(), [](const St& a, const St& b) { return a.sc > b.sc; });
        std::vector<St> nb; for (auto& s : nx) { bool dup = false; for (auto& q : nb) if (q.ptr == s.ptr && q.pprev == s.pprev) { dup = true; break; } if (!dup) nb.push_back(s); if (nb.size() >= 24) break; } beam = nb;
        if (abort && wi < 8 && beam[0].sc < ABT[wi + 1]) return beam[0].sc - 1e6; }
    if (out) *out = beam[0].txt; return beam[0].sc; }
int main(int argc, char** argv) { long O = argc > 1 ? atol(argv[1]) : 20000; ABT[1] = -6; ABT[2] = -3; ABT[4] = 2; Corpus C(TR); Model M = load(); std::mt19937 rng(29);
    std::vector<Win> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); Win w; w.seg = s; int st = a; for (int i = a; i <= b && (int)w.ws.size() < 12; i++) if (i == b || (i > a && C.word[i] != C.word[i - 1])) { w.ws.push_back(st - a); w.wl.push_back(i - st); st = i; } for (int i = a; i < st; i++) w.c.push_back(C.runes[i]); W.push_back(w); }
    // streams
    std::vector<int64_t> P; { std::vector<char> c(30000000, 0); for (long i = 2; i < 30000000 && P.size() < 1900000; i++) { if (c[i]) continue; P.push_back(i); for (long j = i * i; j < 30000000; j += i) c[j] = 1; } }
    long NK = O + 12000; std::map<std::string, std::vector<int>> S;
    auto put = [&](const std::string& n, std::function<int64_t(long)> f) { std::vector<int> v(NK); for (long i = 0; i < NK; i++) v[i] = ((f(i) % 29) + 29) % 29; S[n] = v; };
    put("primes", [&](long i) { return i < (long)P.size() ? P[i] : 0; }); put("primes-1", [&](long i) { return i < (long)P.size() ? P[i] - 1 : 0; }); put("naturals", [](long i) { return i + 1; });
    { std::vector<int> v(NK); int a = 1, b = 1; for (long i = 0; i < NK; i++) { v[i] = a; int c = (a + b) % 29; a = b; b = c; } S["fibonacci"] = v; }
    { std::vector<int> spf(NK + 2, 0); for (long i = 2; i <= NK; i++) if (!spf[i]) for (long j = i; j <= NK; j += i) if (!spf[j]) spf[j] = i; std::vector<int> v(NK); for (long i = 0; i < NK; i++) { long x = i + 1, r = x; while (x > 1) { int p = spf[x]; r -= r / p; while (x % p == 0) x /= p; } v[i] = r % 29; } S["phi(n)"] = v; }
    put("GP cycle", [](long i) { return GP[i % 29]; }); for (auto n : {"pi29", "e29", "lp_plain_gp", "lp_text", "lp_sha_hash_chain", "inv3301"}) { try { S[n] = stream(n, NK); } catch (...) { auto v = corpus_stream(n, NK); if (!v.empty()) S[n] = v; } }
    { std::vector<int> v(NK); for (auto& x : v) x = rng() % 29; S["RANDOM control"] = v; }
    // plant
    { auto& K = S["primes"]; auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); Win w; long ptr = 777; std::uniform_real_distribution<double> u(0, 1); int pp = -1;
        for (int k = 0; k < 12; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty()) { k--; continue; } w.ws.push_back(w.c.size()); int fs = (p.size() >= 2 && u(rng) < 0.4) ? rng() % (p.size() + 1) : -1;
            for (size_t i = 0; i <= p.size(); i++) { if ((int)i == fs) w.c.push_back(rng() % 29); if (i == p.size()) break; int c = Ec(p[i], K[ptr], 0, true); w.c.push_back(c); ptr += step(1, p[i], pp, c); pp = p[i]; } w.wl.push_back(w.c.size() - w.ws.back()); }
        std::string t; double s = run<true>(M, w, K, 777, 1, 1, 12, false, &t); std::printf("plant (P2, primes, start 777, conv 1): %+.1f  %s\n", s, t.c_str()); std::fflush(stdout); }
    std::printf("%zu streams x %d rules x 6 conventions x starts 0..%ld x 8 windows\n", S.size(), NR, O);
    struct Hit { double s; std::string n; int r, cv, w; long st; }; std::vector<Hit> all;
    for (auto& [n, K] : S) for (int r = 0; r < NR; r++) { std::atomic<long> nx{0}; std::mutex mu; Hit best{-1e30, n, r, 0, 0, 0}; int passed = 0;
            auto work = [&]() { Hit lb{-1e30, n, r, 0, 0, 0}; int lp = 0; for (;;) { long a = nx.fetch_add(64); if (a >= O) break; for (long st = a; st < std::min(O, a + 64); st++) for (size_t wi = 0; wi < W.size(); wi++) for (int cv = 0; cv < 6; cv++) { double s = run<false>(M, W[wi], K, st, r, cv, 12, true); if (s > -1e5) lp++; if (s > lb.s) lb = {s, n, r, cv, (int)wi, st}; } }
                std::lock_guard<std::mutex> g(mu); passed += lp; if (lb.s > best.s) best = lb; };
            std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back(work); for (auto& t : th) t.join();
            std::string txt; run<true>(M, W[best.w], K, best.st, r, best.cv, 12, false, &txt);
            std::printf("  %-20s %-16s best %+7.1f %s passed %6d  seg %2d conv %d start %ld  %.60s\n", n.c_str(), RN[r], best.s > -1e5 ? best.s : -999.0, best.s > 10 ? "HIT" : "   ", passed, W[best.w].seg, best.cv, best.st, txt.c_str()); std::fflush(stdout); } }
