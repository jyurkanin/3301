// Unit-value-indexed keys (attempts WV2). WV1 put each WORD's key at a stream position set by a word value. Here the unit is a sentence, a
// line or a page: the key runs continuously through the unit from S[o_u], o_u set by a cipher-side unit value (sum of the 20 WV1 word-value
// functions over the unit's words). Drivers: U1 b + V(previous unit), U2 b + sum of V over earlier units of the segment, U3 b + V(own
// unit). Also T1 (word level, stride): k_j = S[b + (j+1) V(c_{w-1})]. Base b 0..B-1, 6 conventions, 9 streams (8 + RANDOM control),
// windows = first 12 words of each unsolved segment. Scored by the WOS drift DP (fillers etc.), restarting the key at each unit start.
#include <atomic>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static const int TB = 400000; static std::vector<int> PHI, SIG, PI; static std::vector<int64_t> PR;
static void tables() { PHI.resize(TB); SIG.assign(TB, 0); PI.assign(TB, 0); for (int i = 0; i < TB; i++) PHI[i] = i; std::vector<char> comp(TB, 0);
    for (int i = 2; i < TB; i++) { if (!comp[i]) { for (int j = i; j < TB; j += i) { comp[j] = j != i; PHI[j] -= PHI[j] / i; } } PI[i] = PI[i - 1] + !comp[i]; }
    for (int i = 1; i < TB; i++) for (int j = i; j < TB; j += i) SIG[j] += i; PR = primes(40000); }
static const int NV = 20; static const char* VN[NV] = {"GP sum", "index sum", "(index+1) sum", "GP prod mod 3301", "GP prod mod 1033", "pi(GP sum)", "phi(GP sum)", "sigma(GP sum)", "prime(GP sum)", "digit sum", "digit reversal", "pos-weighted", "|alt sum|", "Atbash GP sum", "sum GP^2", "XOR GP", "base-29 number", "A1Z26 letters", "len x GP sum", "GP x rev-index"};
static int64_t val(int f, const int* x, int L) { int64_t s = 0; for (int j = 0; j < L; j++) s += GP[x[j]]; auto cl = [](int64_t v) { return (int)std::min<int64_t>(v, TB - 1); };
    switch (f) { case 0: return s; case 1: { int64_t t = 0; for (int j = 0; j < L; j++) t += x[j]; return t; } case 2: { int64_t t = 0; for (int j = 0; j < L; j++) t += x[j] + 1; return t; }
        case 3: case 4: { int64_t m = f == 3 ? 3301 : 1033, t = 1; for (int j = 0; j < L; j++) t = t * GP[x[j]] % m; return t; }
        case 5: return PI[cl(s)]; case 6: return PHI[cl(s)]; case 7: return SIG[cl(s)]; case 8: return PR[std::min<int64_t>(s, PR.size() - 1)];
        case 9: { int64_t t = 0, v = s; while (v) { t += v % 10; v /= 10; } return t; } case 10: { int64_t t = 0, v = s; while (v) { t = t * 10 + v % 10; v /= 10; } return t; }
        case 11: { int64_t t = 0; for (int j = 0; j < L; j++) t += (j + 1) * GP[x[j]]; return t; } case 12: { int64_t t = 0; for (int j = 0; j < L; j++) t += (j & 1 ? -1 : 1) * GP[x[j]]; return t < 0 ? -t : t; }
        case 13: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[28 - x[j]]; return t; } case 14: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[x[j]] * GP[x[j]]; return t; }
        case 15: { int64_t t = 0; for (int j = 0; j < L; j++) t ^= GP[x[j]]; return t; } case 16: { uint64_t t = 0; for (int j = 0; j < L; j++) t = (t * 29 + x[j]) % 1000000007ULL; return t; }
        case 17: { int64_t t = 0; for (int j = 0; j < L; j++) for (const char* q = LAT[x[j]]; *q; q++) t += *q - 'a' + 1; return t; } case 18: return s * L;
        default: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[x[j]] * (28 - x[j] + 1); return t; } } }
// text: words, segment of each word, unit index of each word for 3 unit types (0 sentence, 1 line, 2 page)
struct Text { std::vector<std::vector<int>> w; std::vector<int> seg; std::vector<int> unit[3]; std::vector<int> segStart; };
static const char* UN[3] = {"sentence", "line", "page"};
struct Pre { std::vector<int64_t> wv[NV]; std::vector<int64_t> uv[3][NV]; std::vector<int> ustart[3]; std::vector<int> useg[3]; };
static Pre prep(const Text& T) { Pre P; for (int f = 0; f < NV; f++) { P.wv[f].resize(T.w.size()); for (size_t i = 0; i < T.w.size(); i++) P.wv[f][i] = val(f, T.w[i].data(), T.w[i].size()); }
    for (int u = 0; u < 3; u++) { int nu = 0; for (int x : T.unit[u]) nu = std::max(nu, x + 1); P.ustart[u].assign(nu, -1); P.useg[u].assign(nu, 0); for (size_t i = 0; i < T.w.size(); i++) { int x = T.unit[u][i]; if (P.ustart[u][x] < 0) { P.ustart[u][x] = i; P.useg[u][x] = T.seg[i]; } }
        for (int f = 0; f < NV; f++) { P.uv[u][f].assign(nu, 0); for (size_t i = 0; i < T.w.size(); i++) P.uv[u][f][T.unit[u][i]] += P.wv[f][i]; } }
    return P; }
// window of nw words from word w0: runes, word starts, restart at unit starts, per-word key offsets (relative to base b)
static Win mkwin(const Text& T, const Pre& P, int w0, int nw, int u, int d, int f) { Win W; int pos = 0; int64_t cum = 0; std::vector<int64_t> cumU; // cumulative V of earlier units in the segment
    auto unitOff = [&](int x) -> int64_t { const auto& V = P.uv[u][f]; if (d == 0) return x > 0 ? V[x - 1] : 0; if (d == 2) return V[x]; int64_t c = 0; for (int y = x - 1; y >= 0 && P.useg[u][y] == P.useg[u][x]; y--) c += V[y]; return c; };
    for (int k = 0; k < nw && w0 + k < (int)T.w.size(); k++) { int w = w0 + k; int x = T.unit[u][w]; bool start = P.ustart[u][x] == w;
        int64_t ro; if (k == 0) { int into = 0; for (int q = P.ustart[u][x]; q < w; q++) into += T.w[q].size(); ro = unitOff(x) + into; } else ro = unitOff(x);
        W.ws.push_back(pos); W.wl.push_back(T.w[w].size()); W.rst.push_back(k > 0 && start); W.roff.push_back(ro); for (int r : T.w[w]) W.c.push_back(r); pos += T.w[w].size(); }
    (void)cum; (void)cumU; return W; }
int main(int argc, char** argv) { int B = argc > 1 ? atoi(argv[1]) : 3000; ABT[1] = -6; ABT[2] = -3; ABT[4] = 2; tables(); Corpus C(TR); Model M = load(); Scorer S(&M); std::mt19937 rng(1033);
    Text T; { int uid[3] = {-1, -1, -1}; int last[3] = {-1, -1, -1};
        for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); T.segStart.push_back(T.w.size()); std::vector<int> cur; int first = a;
            for (int i = a; i < b; i++) { cur.push_back(C.runes[i]); if (i + 1 == b || C.word[i + 1] != C.word[i]) { int id[3] = {C.clause[first], C.line[first] * 100 + C.page[first] * 100000, C.page[first]};
                    for (int u = 0; u < 3; u++) { int key = id[u] * 16 + s; if (key != last[u]) { uid[u]++; last[u] = key; } T.unit[u].push_back(uid[u]); } T.w.push_back(cur); T.seg.push_back(s); cur.clear(); first = i + 1; } } } }
    Pre P = prep(T); for (int u = 0; u < 3; u++) std::printf("%s units: %zu\n", UN[u], P.ustart[u].size());
    const size_t NS = 1000000; std::vector<std::pair<std::string, std::vector<int>>> SS;
    for (auto n : {"primes", "totient", "phi_n", "sigma_n", "emirp", "prime_cumsum"}) SS.push_back({n, stream(n, NS)}); for (auto n : {"pi29", "e29"}) SS.push_back({n, stream(n, 60000)});
    { std::vector<int> r(NS); for (auto& x : r) x = rng() % 29; SS.push_back({"RANDOM control", r}); }
    std::vector<int> WS = T.segStart; WS[0] += 0;
    // ---- plant: held-out English sentences (3-10 words, 2-line wraps every 9 words, pages every 40), U1 sentence-level, primes, GP sum, b 777, conv 1, fillers 0.4
    { auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); std::uniform_real_distribution<double> uu(0, 1); Text Pt; std::vector<std::vector<int>> pw; int sid = 0, left = 0;
        for (int k = 0; k < 60; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty() || p.size() > 14) { k--; continue; } if (left == 0) { sid++; left = 3 + rng() % 8; } left--; pw.push_back(p); Pt.unit[0].push_back(sid); Pt.unit[1].push_back(k / 9); Pt.unit[2].push_back(k / 40); Pt.seg.push_back(7); }
        Pt.segStart = {0}; for (auto& x : Pt.unit[0]) x -= 1; const auto& K = SS[0].second; Pt.w.assign(60, {});
        // encrypt sentence by sentence: o = 777 + V(previous cipher sentence) (GP sum), key continuous inside the sentence, fillers consume key
        int64_t prevV = 0, curV = 0; int cu = 0; long t = 0; for (int k = 0; k < 60; k++) { if (Pt.unit[0][k] != cu) { cu = Pt.unit[0][k]; prevV = curV; curV = 0; t = 0; } else if (k == 0) t = 0;
            auto& p = pw[k]; std::vector<int> c; int fs = (p.size() >= 2 && uu(rng) < 0.4) ? rng() % p.size() : -1;
            for (size_t j = 0; j < p.size(); j++) { if ((int)j == fs) { c.push_back(rng() % 29); t++; } c.push_back(Ec(p[j], K[(777 + prevV + t) % K.size()], 0, true)); t++; }
            Pt.w[k] = c; curV += val(0, c.data(), c.size()); }
        Pre PP = prep(Pt); double best = -1e30; int bb = 0; for (int b = 0; b < B; b++) { Win w = mkwin(Pt, PP, 12, 12, 0, 0, 0); double s = S.run<false>(w, K.data(), K.size(), b, 0, true, 12, 0, 0); if (s > best) { best = s; bb = b; } }
        std::string t2; Win w = mkwin(Pt, PP, 12, 12, 0, 0, 0); S.run<true>(w, K.data(), K.size(), bb, 0, true, 12, 0, 0, &t2); std::printf("plant U1 sentence, true b 777: best %+.1f at b %d  %.110s\n", best, bb, t2.c_str()); std::fflush(stdout); }
    if (getenv("WV_PLANTONLY")) return 0;
    std::printf("%zu streams x (3 units x 3 drivers + T1 stride) x %d value functions x b 0..%d x 6 conventions x %zu windows of 12 words\n", SS.size(), NV, B - 1, WS.size()); std::fflush(stdout);
    for (auto& [sn, K] : SS) for (int u = 0; u < 4; u++) for (int d = 0; d < (u < 3 ? 3 : 1); d++) {
        // prebuild windows per (window, f)
        std::vector<Win> WW; if (u < 3) for (int f = 0; f < NV; f++) for (int w0 : WS) WW.push_back(mkwin(T, P, w0, 12, u, d, f));
        std::atomic<int> nx{0}; std::mutex mu; double gb = -1e30; std::string gd; long passed = 0;
        auto work = [&]() { double lb = -1e30; std::string ld; long lp = 0; Win tw;
            for (;;) { int a = nx.fetch_add(8); if (a >= B) break; for (int b = a; b < std::min(B, a + 8); b++) for (int cv = 0; cv < 6; cv++) for (int f = 0; f < NV; f++) for (size_t wi = 0; wi < WS.size(); wi++) { double s;
                    if (u < 3) s = S.run<false>(WW[f * WS.size() + wi], K.data(), K.size(), b, cv / 2, cv % 2, 12, 2, -3, nullptr);
                    else { // T1 stride: per word, key k_j = S[b + (j+1) V(c_{w-1})]: built as a unit-restart window whose key is pre-gathered
                        int w0 = WS[wi] + (wi == 0 ? 1 : 0); tw = Win(); std::vector<int> kk; int pos = 0; for (int k = 0; k < 12; k++) { int w = w0 + k; int64_t v = P.wv[f][w - 1]; tw.ws.push_back(pos); tw.wl.push_back(T.w[w].size()); tw.rst.push_back(k > 0); tw.roff.push_back(kk.size());
                            for (int r : T.w[w]) tw.c.push_back(r); pos += T.w[w].size(); for (size_t j = 0; j < T.w[w].size() + 6; j++) kk.push_back(K[(b + (j + 1) * v) % K.size()]); }
                        s = S.run<false>(tw, kk.data(), kk.size(), 0, cv / 2, cv % 2, 12, 2, -3, nullptr); }
                    // staged abort is inside run only with abortAt; emulate: run returns full 12-word score
                    if (s > -1e5) lp++; if (s > lb) { lb = s; ld = std::string(VN[f]) + " seg " + std::to_string(T.seg[WS[wi]]) + " conv " + std::to_string(cv) + " b " + std::to_string(b); } } }
            std::lock_guard<std::mutex> g(mu); passed += lp; if (lb > gb) { gb = lb; gd = ld; } };
        std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back(work); for (auto& t : th) t.join();
        std::printf("  %-15s %-9s %-14s best %+7.1f %s  %s\n", sn.c_str(), u < 3 ? UN[u] : "word", u < 3 ? (d == 0 ? "U1 V(prev)" : d == 1 ? "U2 cum V" : "U3 V(own)") : "T1 stride", gb, gb > 10 ? "HIT" : "   ", gd.c_str()); std::fflush(stdout); }
    std::printf("done\n"); }
