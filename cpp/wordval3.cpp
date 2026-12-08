// Stream key + per-word value shift (attempts WV3). WS1 excludes one constant shift per word and WKB1 any algebraic per-word key, but a flat
// running stream with a per-word shift added on top, k_i = S[o + i] ± s_w, is a flat key, so neither test covers it. s_w = V mod 29 for one of the 20
// WV1 value functions, driven by: X1 V(c_{w-1}), X2 V(c_{w-1}) + V(c_{w-2}), X3 sum of V(c) over earlier words of the segment, X4 V(c_w), X5 V(p_{w-1}),
// X6 V(p_{w-1}) + V(p_{w-2}), X7 sum of V(p) over earlier words, X8 word index in the segment. Plaintext drivers: word 0's shift is free (29
// seeds), beam 16. The key pointer runs continuously from offset o (0..O-1) at the segment start; fillers consume key or not. 8 streams +
// RANDOM control, 6 conventions, first 12 words of each segment. 12 threads, niced.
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
static const Model* MM;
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
struct Words { std::vector<std::vector<int>> w; std::vector<int> seg, segStart; std::vector<std::vector<int>> V29; };  // V29[f][w] = V mod 29
static void addvals(Words& W) { W.V29.assign(NV, std::vector<int>(W.w.size())); for (int f = 0; f < NV; f++) for (size_t i = 0; i < W.w.size(); i++) W.V29[f][i] = val(f, W.w[i].data(), W.w[i].size()) % 29; }
struct Opt { float s; int len, used; int p[24]; };
static float LGN, LGF;
// options for one cipher word at key pointer ptr with shift sh: none; filler at f consuming key; filler at f not consuming
static int opts(const int* c, int L, const std::vector<int>& S, long ptr, int sh, int mode, bool atb, Opt* out) { if (L < 1 || L > 23) return 0; int n = 0; size_t N_ = S.size();
    auto K = [&](int j) { return (S[(ptr + j) % N_] + sh) % 29; };
    { Opt& z = out[n++]; z.len = L; z.used = L; for (int j = 0; j < L; j++) z.p[j] = Dc(c[j], K(j), mode, atb); z.s = MM->wllr(z.p, L) + (L >= 2 ? LGN : 0); }
    if (L >= 2) for (int f = 0; f < L; f++) for (int cons = 0; cons < 2; cons++) { Opt& z = out[n++]; z.len = 0; z.used = cons ? L : L - 1; for (int j = 0; j < L; j++) if (j != f) z.p[z.len++] = Dc(c[j], K(cons ? j : (j < f ? j : j - 1)), mode, atb); z.s = MM->wllr(z.p, z.len) + LGF - std::log((float)L); }
    return n; }
struct St { float s; long ptr; int v1, v2, cum; std::string t; };
static const int NDR = 8; static const char* DN[NDR] = {"X1 V(c-1)", "X2 V(c-1)+V(c-2)", "X3 cum V(c)", "X4 V(c own)", "X5 V(p-1)", "X6 V(p-1)+V(p-2)", "X7 cum V(p)", "X8 word index"};
static double run(const Words& W, int w0, int dr, int f, int sg, long o, const std::vector<int>& S, int mode, bool atb, std::string* out, int nw = 12) {
    const auto& V = W.V29[f]; int s0 = 0; for (int q : W.segStart) if (q <= w0) s0 = q; int cumc = 0; for (int q = s0; q < w0; q++) cumc = (cumc + V[q]) % 29;
    std::vector<St> beam, nx; Opt buf[64]; bool plain = dr >= 4 && dr <= 6;
    if (plain) for (int s = 0; s < 29; s++) beam.push_back({0, o, s, 0, s, ""}); else beam.push_back({0, o, 0, 0, 0, ""});
    for (int k = 0; k < nw && w0 + k < (int)W.w.size(); k++) { int w = w0 + k; const auto& cw = W.w[w]; nx.clear();
        for (auto& st : beam) { int sh; switch (dr) { case 0: sh = V[w - 1]; break; case 1: sh = V[w - 1] + V[w - 2]; break; case 2: sh = cumc; break; case 3: sh = V[w]; break;
                case 4: sh = st.v1; break; case 5: sh = st.v1 + st.v2; break; case 6: sh = st.cum; break; default: sh = w - s0; }
            sh = ((sg ? -sh : sh) % 29 + 29) % 29; int n = opts(cw.data(), cw.size(), S, st.ptr, sh, mode, atb, buf);
            for (int i = 0; i < n; i++) { if (buf[i].len == 0) continue; int v = plain ? (int)(val(f, buf[i].p, buf[i].len) % 29) : 0;
                nx.push_back({st.s + buf[i].s, st.ptr + buf[i].used, plain ? v : 0, plain ? st.v1 : 0, plain ? (st.cum + v) % 29 : 0, out ? st.t + (k ? "." : "") + [&] { std::string q; for (int j = 0; j < buf[i].len; j++) q += LAT[buf[i].p[j]]; return q; }() : std::string()}); } }
        cumc = (cumc + V[w]) % 29; if (nx.empty()) return -1e9;
        std::sort(nx.begin(), nx.end(), [](const St& a, const St& b) { return a.s > b.s; }); beam.clear();
        for (auto& s : nx) { bool dup = false; for (auto& q : beam) if (q.ptr == s.ptr && q.v1 == s.v1 && q.v2 == s.v2 && q.cum == s.cum) { dup = true; break; } if (!dup) beam.push_back(s); if (beam.size() >= 16) break; }
        if (!out && k < 7 && beam[0].s < ABT[k + 1]) return beam[0].s - 1e6; }
    if (out) *out = beam[0].t; return beam[0].s; }
int main(int argc, char** argv) { int O = argc > 1 ? atoi(argv[1]) : 3000; int NT = 12; ABT[1] = -6; ABT[2] = -3; ABT[4] = 2; LGN = std::log(0.6f); LGF = std::log(0.2f);
    tables(); Corpus C(TR); Model M = load(); MM = &M; std::mt19937 rng(331);
    Words W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); W.segStart.push_back(W.w.size()); std::vector<int> cur; for (int i = a; i < b; i++) { cur.push_back(C.runes[i]); if (i + 1 == b || C.word[i + 1] != C.word[i]) { W.w.push_back(cur); W.seg.push_back(s); cur.clear(); } } }
    addvals(W); std::vector<int> WS; for (size_t k = 0; k < W.segStart.size(); k++) WS.push_back(W.segStart[k] + (k == 0 ? 2 : 0));
    const size_t NS = 200000; std::vector<std::pair<std::string, std::vector<int>>> SS;
    for (auto n : {"primes", "totient", "phi_n", "sigma_n", "emirp", "prime_cumsum"}) SS.push_back({n, stream(n, NS)}); for (auto n : {"pi29", "e29"}) SS.push_back({n, stream(n, 60000)});
    { std::vector<int> r(NS); for (auto& x : r) x = rng() % 29; SS.push_back({"RANDOM control", r}); }
    // plants: held-out English + 0.4 fillers, primes, GP sum, conv 1 (mode 0, Atbash), sign +, o = 777, drivers X1, X3, X5, X7
    { auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); const auto& K = SS[0].second; std::uniform_real_distribution<double> u(0, 1);
        for (int dr : {0, 2, 4, 6}) { Words P; std::vector<std::vector<int>> pw; for (int k = 0; k < 30; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty() || p.size() > 14) { k--; continue; } pw.push_back(p); }
            long ptr = 777; int cumc = 0, cump = 0, pv1 = 0; std::vector<int> vc;
            for (int k = 0; k < 30; k++) { int sh = dr == 0 ? (k ? vc[k - 1] : 0) : dr == 2 ? cumc : dr == 4 ? pv1 : cump; auto& p = pw[k]; std::vector<int> c; int fs = (p.size() >= 2 && u(rng) < 0.4) ? rng() % p.size() : -1;
                for (size_t j = 0; j < p.size(); j++) { if ((int)j == fs) { c.push_back(rng() % 29); ptr++; } c.push_back(Ec(p[j], (K[ptr % K.size()] + sh) % 29, 0, true)); ptr++; }
                P.w.push_back(c); P.seg.push_back(7); int v = val(0, c.data(), c.size()) % 29; vc.push_back(v); cumc = (cumc + v) % 29; int vp = val(0, p.data(), p.size()) % 29; pv1 = vp; cump = (cump + vp) % 29; }
            P.segStart = {0}; addvals(P); int w0 = dr < 4 ? 2 : 0; double best = -1e30; long bo = 0;
            // pointer at word w0 = 777 + runes of words before w0
            for (long o = 0; o < O; o++) { double s = run(P, w0, dr, 0, 0, o, K, 0, true, nullptr); if (s > best) { best = s; bo = o; } }
            std::string t; run(P, w0, dr, 0, 0, bo, K, 0, true, &t); long tru = 777; for (int q = 0; q < w0; q++) tru += P.w[q].size();
            std::printf("plant %-18s true o %ld: best %+6.1f at o %ld  %.100s\n", DN[dr], tru, best, bo, t.c_str()); std::fflush(stdout); } }
    if (getenv("WV_PLANTONLY")) return 0;
    std::printf("%zu streams x %d drivers x %d value functions x 2 signs x offsets 0..%d x 6 conventions x %zu windows\n", SS.size(), NDR, NV, O - 1, WS.size()); std::fflush(stdout);
    for (auto& [sn, S] : SS) for (int dr = 0; dr < NDR; dr++) { std::atomic<int> nx{0}; std::mutex mu; double gb = -1e30; std::string gd; int nf = dr == 7 ? 1 : NV;
        auto work = [&]() { double lb = -1e30; std::string ld;
            for (;;) { int a = nx.fetch_add(16); if (a >= O) break; for (int o = a; o < std::min(O, a + 16); o++) for (int cv = 0; cv < 6; cv++) for (size_t wi = 0; wi < WS.size(); wi++) for (int f = 0; f < nf; f++) for (int sg = 0; sg < 2; sg++) {
                    double s = run(W, WS[wi], dr, f, sg, o, S, cv / 2, cv % 2, nullptr); if (s > lb) { lb = s; ld = std::string(dr == 7 ? "-" : VN[f]) + (sg ? " minus" : " plus") + " seg " + std::to_string(W.seg[WS[wi]]) + " conv " + std::to_string(cv) + " o " + std::to_string(o); } } }
            std::lock_guard<std::mutex> g(mu); if (lb > gb) { gb = lb; gd = ld; } };
        std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(work); for (auto& t : th) t.join();
        std::printf("  %-15s %-18s best %+7.1f %s  %s\n", sn.c_str(), DN[dr], gb > -1e5 ? gb : -999.0, gb > 10 ? "HIT" : "   ", gd.c_str()); std::fflush(stdout); }
    std::printf("done\n"); }
