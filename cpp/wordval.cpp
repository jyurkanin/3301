// Word-value-indexed keys (attempts WV1). The per-word key battery (WKB1) leaves one kind of word-value key standing: each word's key is a
// flat stream read from a position set by a word "value", k_j = S[o_w + j]. This searches that family exhaustively.
//   value functions V (20): GP sum, index sum, (index+1) sum, GP product mod 3301 / 1033, pi(GP sum), phi(GP sum), sigma(GP sum), prime(GP sum),
//     digit sum, digit reversal, position-weighted sum, |alternating sum|, Atbash GP sum, sum of GP squares, XOR of GP, base-29 number,
//     A1Z26 letter sum of the transliteration, rune count x GP sum, GP sum of the reversed prime index (GP[28-x] weighted)
//   drivers (o_w = word w's start position in the stream):
//     cipher side (deterministic, base b in [0,B)): C1 b+V(c_{w-1}); C2 b+V(c_{w-1})+V(c_{w-2}); C3 b+sum_{segment words before w} V(c);
//       C4 b+V(c_w) (the word's own cipher value)
//     plaintext side (beam over filler choices): P1 o_0 free, then V(p_{w-1}); P1b b+V(p_{w-1}) with nothing before word 0; P2 o_0 free,
//       word 1 at V(p_0)+u (u free), then V(p_{w-1})+V(p_{w-2}); P2b b+V(p_{w-1})+V(p_{w-2}); P3 b+sum_{w'<w} V(p_{w'})
//   streams: primes, primes-1, phi(n), sigma(n), pi base 29, e base 29, emirps, prime cumsum, + RANDOM control
// Windows: the first 12 words of each unsolved segment (cipher drivers that look back use the previous segment's last words; segment 7
// starts at its 3rd word). Word score: WOS word LLR with one optional filler (key-consuming or not); staged aborts. 6 conventions.
// Plants: held-out English + 0.4 fillers encrypted under C1, C3, P1b, P2, P3 (primes, GP sum, conv 1) must be found by the same code.
#include <atomic>
#include <cstdio>
#include <functional>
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
// ---------------- arithmetic tables
static const int TB = 400000; static std::vector<int> PHI, SIG, PI; static std::vector<int64_t> PR;
static void tables() { PHI.resize(TB); SIG.assign(TB, 0); PI.assign(TB, 0); for (int i = 0; i < TB; i++) PHI[i] = i; std::vector<char> comp(TB, 0);
    for (int i = 2; i < TB; i++) { if (!comp[i]) { for (int j = i; j < TB; j += i) { comp[j] = j != i; PHI[j] -= PHI[j] / i; } } PI[i] = PI[i - 1] + !comp[i]; }
    for (int i = 1; i < TB; i++) for (int j = i; j < TB; j += i) SIG[j] += i; PR = primes(40000); }
static const int NV = 20; static const char* VN[NV] = {"GP sum", "index sum", "(index+1) sum", "GP prod mod 3301", "GP prod mod 1033", "pi(GP sum)", "phi(GP sum)", "sigma(GP sum)", "prime(GP sum)", "digit sum", "digit reversal", "pos-weighted", "|alt sum|", "Atbash GP sum", "sum GP^2", "XOR GP", "base-29 number", "A1Z26 letters", "len x GP sum", "GP x rev-index"};
static int64_t val(int f, const int* x, int L) { int64_t s = 0; for (int j = 0; j < L; j++) s += GP[x[j]];
    auto cl = [](int64_t v) { return (int)std::min<int64_t>(v, TB - 1); };
    switch (f) { case 0: return s; case 1: { int64_t t = 0; for (int j = 0; j < L; j++) t += x[j]; return t; } case 2: { int64_t t = 0; for (int j = 0; j < L; j++) t += x[j] + 1; return t; }
        case 3: case 4: { int64_t m = f == 3 ? 3301 : 1033, t = 1; for (int j = 0; j < L; j++) t = t * GP[x[j]] % m; return t; }
        case 5: return PI[cl(s)]; case 6: return PHI[cl(s)]; case 7: return SIG[cl(s)]; case 8: return PR[std::min<int64_t>(s, PR.size() - 1)];
        case 9: { int64_t t = 0, v = s; while (v) { t += v % 10; v /= 10; } return t; } case 10: { int64_t t = 0, v = s; while (v) { t = t * 10 + v % 10; v /= 10; } return t; }
        case 11: { int64_t t = 0; for (int j = 0; j < L; j++) t += (j + 1) * GP[x[j]]; return t; } case 12: { int64_t t = 0; for (int j = 0; j < L; j++) t += (j & 1 ? -1 : 1) * GP[x[j]]; return t < 0 ? -t : t; }
        case 13: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[28 - x[j]]; return t; } case 14: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[x[j]] * GP[x[j]]; return t; }
        case 15: { int64_t t = 0; for (int j = 0; j < L; j++) t ^= GP[x[j]]; return t; } case 16: { uint64_t t = 0; for (int j = 0; j < L; j++) t = (t * 29 + x[j]) % 1000000007ULL; return t; }
        case 17: { int64_t t = 0; for (int j = 0; j < L; j++) for (const char* q = LAT[x[j]]; *q; q++) t += *q - 'a' + 1; return t; } case 18: return s * L;
        default: { int64_t t = 0; for (int j = 0; j < L; j++) t += GP[x[j]] * (28 - x[j] + 1); return t; } } }
// ---------------- word options
struct Opt { float s; int len; int p[24]; };
static inline float LGN, LGF;
// all decryptions of one cipher word with key k_j = S[(o + j) mod n]: none, filler at f consuming key j, filler at f not consuming
static int opts(const int* c, int L, const std::vector<int>& S, int64_t o, int mode, bool atb, Opt* out) { if (L > 23 || L < 1) { out[0].len = 0; out[0].s = -30; return 1; } int n = 0; size_t N_ = S.size(); int64_t ob = ((o % (int64_t)N_) + N_) % N_;
    auto K = [&](int j) { size_t q = ob + j; if (q >= N_) q -= N_; return S[q]; };
    { Opt& z = out[n++]; z.len = L; for (int j = 0; j < L; j++) z.p[j] = Dc(c[j], K(j), mode, atb); z.s = MM->wllr(z.p, L) + (L >= 2 ? LGN : 0); }
    if (L >= 2) for (int f = 0; f < L; f++) for (int cons = 0; cons < 2; cons++) { Opt& z = out[n++]; z.len = 0; for (int j = 0; j < L; j++) if (j != f) z.p[z.len++] = Dc(c[j], K(cons ? j : (j < f ? j : j - 1)), mode, atb); z.s = MM->wllr(z.p, z.len) + LGF - std::log((float)L); }
    return n; }
static float best1(const int* c, int L, const std::vector<int>& S, int64_t o, int mode, bool atb, Opt* buf, int* bi = nullptr) { int n = opts(c, L, S, o, mode, atb, buf); int b = 0; for (int i = 1; i < n; i++) if (buf[i].s > buf[b].s) b = i; if (bi) *bi = b; return buf[b].s; }
static std::string txt(const Opt& z) { std::string s; for (int j = 0; j < z.len; j++) s += LAT[z.p[j]]; return s; }
// ---------------- text
struct Words { std::vector<std::vector<int>> w; std::vector<int> seg; std::vector<int> segStart; std::vector<std::vector<int64_t>> V; };
static void addvals(Words& W) { W.V.assign(NV, std::vector<int64_t>(W.w.size())); for (int f = 0; f < NV; f++) for (size_t i = 0; i < W.w.size(); i++) W.V[f][i] = val(f, W.w[i].data(), W.w[i].size()); }
static const int NW = 12;
struct Res { double s = -1e30; std::string d; long passed = 0; };
static void upd(Res& r, double s, const std::string& d) { if (s > r.s) { r.s = s; r.d = d; } }
static const int ND = 9; static const char* DN[ND] = {"C1 b+V(c-1)", "C2 b+V(c-1)+V(c-2)", "C3 b+cum V(c)", "C4 b+V(c own)", "P1 seed,V(p-1)", "P1b b+V(p-1)", "P2 seed,u,V(p-1)+V(p-2)", "P2b b+V(p-1)+V(p-2)", "P3 b+cum V(p)"};
// cipher drivers: deterministic offsets
static double cipherWin(const Words& W, int w0, int d, int f, int64_t b, const std::vector<int>& S, int mode, bool atb, Opt* buf, std::string* out) { double t = 0; int64_t cum = 0; if (d == 2) { int s0 = 0; for (int q : W.segStart) if (q <= w0) s0 = q; for (int q = s0; q < w0; q++) cum += W.V[f][q]; }
    for (int k = 0; k < NW; k++) { int w = w0 + k; int64_t o; const auto& V = W.V[f];
        if (d == 0) o = b + V[w - 1]; else if (d == 1) o = b + V[w - 1] + V[w - 2]; else if (d == 2) o = b + cum; else o = b + V[w];
        int bi; t += best1(W.w[w].data(), W.w[w].size(), S, o, mode, atb, buf, &bi); if (out) *out += (k ? "." : "") + txt(buf[bi]); cum += V[w];
        if (!out && k < 7 && t < ABT[k + 1]) return t - 1e6; }
    return t; }
// plaintext drivers: beam. state: v1 = V(p_{w-1}), v2 = V(p_{w-2}), cum
struct Bs { float s; int64_t v1, v2, cum; std::string t; };
static double plainWin(const Words& W, int w0, int d, int f, int64_t seed, const std::vector<int>& S, int mode, bool atb, Opt* buf, std::string* out, int U = 1000, int nw = NW) {
    std::vector<Bs> beam; std::vector<Bs> nx; bool TRk = out != nullptr;
    for (int k = 0; k < nw; k++) { int w = w0 + k; nx.clear(); const auto& cw = W.w[w];
        auto expand = [&](const Bs& st, int64_t o) { int n = opts(cw.data(), cw.size(), S, o, mode, atb, buf); for (int i = 0; i < n; i++) { if (buf[i].len == 0) continue; int64_t v = val(f, buf[i].p, buf[i].len); nx.push_back({st.s + buf[i].s, v, st.v1, st.cum + v, TRk ? st.t + (k ? "." : "") + txt(buf[i]) : std::string()}); } };
        if (k == 0) { Bs z{0, 0, 0, 0, ""}; int64_t o = (d == 4 || d == 6) ? seed : seed; z.cum = seed; expand(z, o); }
        else for (auto& st : beam) { if (d == 4) expand(st, st.v1); else if (d == 5) expand(st, seed + st.v1); else if (d == 6) { if (k == 1) { if (&st - &beam[0] >= 8) break; for (int u = 0; u < U; u++) { int n = opts(cw.data(), cw.size(), S, st.v1 + u, mode, atb, buf); for (int i = 0; i < n; i++) { if (buf[i].len == 0 || (!TRk && st.s + buf[i].s < ABT[2])) continue; int64_t v = val(f, buf[i].p, buf[i].len); nx.push_back({st.s + buf[i].s, v, st.v1, st.cum + v, TRk ? st.t + "." + txt(buf[i]) : std::string()}); } } } else expand(st, st.v1 + st.v2); }
            else if (d == 7) expand(st, seed + st.v1 + st.v2); else expand(st, st.cum); }
        if (nx.empty()) return -1e9; std::sort(nx.begin(), nx.end(), [](const Bs& a, const Bs& b) { return a.s > b.s; });
        beam.clear(); for (auto& s : nx) { bool dup = false; for (auto& q : beam) if (q.v1 == s.v1 && q.v2 == s.v2 && q.cum == s.cum) { dup = true; break; } if (!dup) beam.push_back(s); if (beam.size() >= 16) break; }
        if (!out && k < 7 && beam[0].s < ABT[k + 1]) return beam[0].s - 1e6; }
    if (out) *out = beam[0].t; return beam[0].s; }
// ---------------- plants
static Words plantWords(int d, const std::vector<int>& S, std::mt19937& rng, int f = 0, int64_t b = 777, int mode = 0, bool atb = true) {
    static auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); std::uniform_real_distribution<double> u(0, 1); Words P; std::vector<std::vector<int>> pw; std::vector<int64_t> vp;
    for (int k = 0; k < 30; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty() || p.size() > 14) { k--; continue; } pw.push_back(p); vp.push_back(val(f, p.data(), p.size())); }
    int64_t cumc = 0, cump = b; std::vector<int64_t> vc;
    for (int k = 0; k < 30; k++) { int64_t o; if (d == 0) o = k >= 1 ? b + vc[k - 1] : b; else if (d == 2) o = b + cumc; else if (d == 5) o = b + (k >= 1 ? vp[k - 1] : 0); else if (d == 6) o = k == 0 ? b : k == 1 ? vp[0] + 123 : vp[k - 1] + vp[k - 2]; else o = cump;
        auto& p = pw[k]; std::vector<int> c; int fs = (p.size() >= 2 && u(rng) < 0.4) ? rng() % p.size() : -1;
        for (size_t j = 0, kj = 0; j < p.size(); j++) { if ((int)j == fs) { c.push_back(rng() % 29); kj++; } c.push_back(Ec(p[j], S[(o + kj) % S.size()], mode, atb)); kj++; }
        P.w.push_back(c); P.seg.push_back(0); int64_t vcw = val(f, c.data(), c.size()); vc.push_back(vcw); cumc += vcw; cump += vp[k]; }
    P.segStart = {0}; addvals(P); return P; }
int main(int argc, char** argv) { int B = argc > 1 ? atoi(argv[1]) : 3000; int NT = 16; ABT[1] = -6; ABT[2] = -3; ABT[4] = 2; LGN = std::log(0.6f); LGF = std::log(0.2f);
    tables(); Corpus C(TR); Model M = load(); MM = &M; std::mt19937 rng(3301);
    Words W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); W.segStart.push_back(W.w.size()); std::vector<int> cur; for (int i = a; i < b; i++) { cur.push_back(C.runes[i]); if (i + 1 == b || C.word[i + 1] != C.word[i]) { W.w.push_back(cur); W.seg.push_back(s); cur.clear(); } } }
    addvals(W); std::printf("%zu unsolved words in 8 segments\n", W.w.size());
    // streams
    const size_t NS = 1000000; std::vector<std::pair<std::string, std::vector<int>>> SS;
    for (auto n : {"primes", "totient", "phi_n", "sigma_n", "emirp", "prime_cumsum"}) SS.push_back({n, stream(n, NS)});
    for (auto n : {"pi29", "e29"}) SS.push_back({n, stream(n, 60000)});
    { std::vector<int> r(NS); for (auto& x : r) x = rng() % 29; SS.push_back({"RANDOM control", r}); }
    std::printf("streams ready\n"); std::fflush(stdout);
    // windows: segment starts; cipher drivers need 2 previous words
    std::vector<int> WS; for (size_t k = 0; k < W.segStart.size(); k++) WS.push_back(W.segStart[k] + (k == 0 ? 2 : 0));
    // ---- plants
    { const auto& P = SS[0].second; Opt buf[64];
        for (int d : {0, 2, 5, 6, 8}) { Words Pw = plantWords(d, P, rng); double best = -1e30; int64_t bb = 0; std::string t;
            if (d < 4) { for (int64_t b = 0; b < B; b++) { double s = cipherWin(Pw, 2, d, 0, b, P, 0, true, buf, nullptr); if (s > best) { best = s; bb = b; } } cipherWin(Pw, 2, d, 0, bb, P, 0, true, buf, &t); }
            else { // plaintext drivers decode from word 0; d 6 (P2): seed 777; P3: seed = b = 777 (cum starts at b)
                for (int64_t b = 0; b < B; b++) { double s = plainWin(Pw, 0, d, 0, b, P, 0, true, buf, nullptr); if (s > best) { best = s; bb = b; } } plainWin(Pw, 0, d, 0, bb, P, 0, true, buf, &t); }
            std::printf("plant %-26s true base 777: best %+6.1f at base %lld  %.100s\n", DN[d], best, (long long)bb, t.c_str()); std::fflush(stdout); } }
    if (getenv("WV_PLANTONLY")) return 0;
    // ---- search
    std::printf("%zu streams x %d drivers x %d value functions x bases/seeds 0..%d x 6 conventions x %zu windows of %d words\n", SS.size(), ND, NV, B - 1, WS.size(), NW); std::fflush(stdout);
    for (auto& [sn, S] : SS) for (int d = 0; d < ND; d++) {
        std::atomic<int64_t> nxt{0}; std::mutex mu; Res R;
        auto work = [&]() { Opt buf[64 * 1]; static thread_local std::vector<Opt> big(4000); Res L; long passed = 0;
            for (;;) { int64_t a = nxt.fetch_add(16); if (a >= B) break;
                for (int64_t b = a; b < std::min<int64_t>(B, a + 16); b++) for (int cv = 0; cv < 6; cv++) for (size_t wi = 0; wi < WS.size(); wi++) {
                    if (d < 4) { for (int f = 0; f < NV; f++) { double s = cipherWin(W, WS[wi], d, f, b, S, cv / 2, cv % 2, buf, nullptr); if (s > -1e5) passed++;
                            if (s > L.s) upd(L, s, std::string(VN[f]) + " seg " + std::to_string(W.seg[WS[wi]]) + " conv " + std::to_string(cv) + " b " + std::to_string(b)); } }
                    else { int w0 = W.segStart[wi];
                        // word 0 at offset = seed (P1, P2, P3) or b (P1b, P2b: V(p_-1) = 0): identical for all value functions -> prefilter
                        float w0b = best1(W.w[w0].data(), W.w[w0].size(), S, b, cv / 2, cv % 2, big.data()); if (w0b < ABT[1]) continue;
                        for (int f = 0; f < NV; f++) { double s = plainWin(W, w0, d, f, b, S, cv / 2, cv % 2, big.data(), nullptr); if (s > -1e5) passed++;
                            if (s > L.s) upd(L, s, std::string(VN[f]) + " seg " + std::to_string(W.seg[w0]) + " conv " + std::to_string(cv) + " seed " + std::to_string(b)); } } } }
            std::lock_guard<std::mutex> g(mu); R.passed += passed; if (L.s > R.s) { R.s = L.s; R.d = L.d; } };
        std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(work); for (auto& t : th) t.join();
        std::printf("  %-15s %-24s best %+7.1f %s passed %8ld  %s\n", sn.c_str(), DN[d], R.s > -1e5 ? R.s : -999.0, R.s > 10 ? "HIT" : "   ", R.passed, R.d.c_str()); std::fflush(stdout); }
    std::printf("done\n"); }
