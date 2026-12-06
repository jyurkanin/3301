// E56w+n decoder over running keys at every offset (attempts E56D1). The community record decoded this rule with the book's own keys and
// prime streams (s70) and decoded fillers over 16 external texts, the long ones at sentence starts only (s55). Here every offset of every text
// we hold, the 256-byte block, both squares and 11 number streams, on the first 120 runes of each unsolved segment (a page start).
// Stage 1: exact DP over (key drift d, filler used in this word): a rune is keyed (key index advances), a spend-repair skip (only where the
// skipped key would have written the previous cipher rune), or an unkeyed filler (one per word, key does not advance). Unigram English score.
// Stage 2: the best 20 offsets per (source, window) are re-read by a beam decoder with a 4-gram model and the two echoes (lag 5 copy, lag 6
// 24-2c), 200 runes. Same search on a shuffled copy of each key source is the null. Plants: English enciphered by e56sim's rule under a text key.
// Usage: e56dec <rep: stream of the 256-byte block> [rev]   (rev: every key source read backwards, attempts E56D2)
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <thread>
#include <set>
#include "lp.hpp"
#include "sha512.hpp"
#include <openssl/evp.h>
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static double U[29];
static const NGram* LM;
static inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
static inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
static const int DMIN = -24, DMAX = 8, ND = DMAX - DMIN + 1, NR1 = 120, NR2 = 200, MARG = 64;
static const double FILL = std::log(0.40 / 4.4) + std::log(1.0 / 28), LQ = std::log(0.81), L1Q = std::log(0.19);
struct Win { std::vector<int> c; std::vector<char> ws; std::vector<int> wl; }; // ws: word start flag, wl: word length
// stage 1: ks points at key index of cipher position 0
static double stage1(const Win& w, const int* ks, int mode, bool atb) { double cur[ND][2], nx[ND][2]; for (int d = 0; d < ND; d++) cur[d][0] = cur[d][1] = -1e18; cur[-DMIN][0] = 0;
    int n = std::min<int>(NR1, w.c.size());
    for (int i = 0; i < n; i++) { int x = w.c[i], prev = i ? w.c[i - 1] : -1; if (w.ws[i]) for (int d = 0; d < ND; d++) { cur[d][0] = std::max(cur[d][0], cur[d][1]); cur[d][1] = -1e18; }
        for (int d = 0; d < ND; d++) nx[d][0] = nx[d][1] = -1e18;
        for (int d = 0; d < ND; d++) for (int f = 0; f < 2; f++) { double s = cur[d][f]; if (s < -1e17) continue; int ki = i + d + DMIN; if (ki < 0) continue; int k = ks[ki];
            int p = Dc(x, k, mode, atb); double v = s + U[p] + (x == prev ? L1Q : 0); if (v > nx[d][f]) nx[d][f] = v;
            if (i && d + 1 < ND) { int p2 = Dc(x, ks[ki + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) { v = s + U[p2] + LQ; if (v > nx[d + 1][f]) nx[d + 1][f] = v; } }
            if (!f && w.wl[i] >= 2 && d > 0 && x != prev) { v = s + FILL; if (v > nx[d - 1][1]) nx[d - 1][1] = v; } }
        std::memcpy(cur, nx, sizeof cur); }
    double b = -1e18; for (int d = 0; d < ND; d++) b = std::max({b, cur[d][0], cur[d][1]}); return b / n; }
// stage 2: beam with 4-gram and echoes
struct Hyp { double sc; int d; int8_t f, e, m; int8_t a, b, c; int8_t h[24]; int bp; int8_t p; };
static double stage2(const Win& w, const int* ks, int mode, bool atb, std::string* txt = nullptr, int* nfill = nullptr) {
    const int B = 48; int n = std::min<int>(NR2, w.c.size()); std::vector<std::vector<Hyp>> st(n + 1); Hyp h0{}; h0.d = -DMIN; h0.bp = -1; h0.p = -1; st[0].push_back(h0);
    for (int i = 0; i < n; i++) { int x = w.c[i], prev = i ? w.c[i - 1] : -1; std::vector<Hyp> nx; nx.reserve(st[i].size() * 5);
        for (size_t hi = 0; hi < st[i].size(); hi++) { Hyp H = st[i][hi]; if (w.ws[i]) { H.f = 0; H.e = 0; } int ki = i + H.d + DMIN; if (ki < 0) continue; int k = ks[ki];
            auto push = [&](int p, double add, int dd, int ff) { Hyp N = H; N.sc += add; N.d = dd; N.f = ff; N.bp = hi; N.p = p; if (N.e < 24) N.h[(int)N.e] = p; N.e++;
                if (p >= 0) { N.sc += LM->lp(N.m, N.a, N.b, N.c, p); N.a = N.b; N.b = N.c; N.c = p; if (N.m < 3) N.m++; } nx.push_back(N); };
            int p = Dc(x, k, mode, atb); push(p, x == prev ? L1Q : 0, H.d, H.f);
            if (i && H.d + 1 < ND) { int p2 = Dc(x, ks[ki + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) push(p2, LQ, H.d + 1, H.f); }
            if (!H.f && w.wl[i] >= 2 && H.d > 0 && x != prev) push(-1, FILL, H.d - 1, 1);
            int e = H.e; if (e >= 5 && e < 24 && i >= 5 && x == w.c[i - 5] && H.h[e - 5] >= 0) push(H.h[e - 5], std::log(0.5), H.d, H.f);
            if (e >= 6 && e < 24 && i >= 6 && x == ((24 - 2 * w.c[i - 6]) % 29 + 29) % 29 && H.h[e - 6] >= 0) push(H.h[e - 6], std::log(0.5), H.d, H.f); }
        std::sort(nx.begin(), nx.end(), [](const Hyp& a, const Hyp& b) { return a.sc > b.sc; });
        std::vector<Hyp>& o = st[i + 1]; for (auto& h : nx) { bool dup = false; for (auto& g : o) if (g.d == h.d && g.f == h.f && g.c == h.c && g.b == h.b && g.e == h.e) { dup = true; break; } if (!dup) o.push_back(h); if ((int)o.size() >= B) break; } }
    if (st[n].empty()) return -1e9; const Hyp& best = st[n][0];
    if (txt) { std::vector<int> ps; int nf = 0; int idx = 0; for (int i = n; i > 0; i--) { const Hyp& h = st[i][idx]; ps.push_back(h.p); idx = h.bp; } std::reverse(ps.begin(), ps.end()); txt->clear();
        for (int i = 0; i < n; i++) { if (w.ws[i] && i) *txt += "."; if (ps[i] < 0) { *txt += "_"; nf++; } else *txt += LAT[ps[i]]; } if (nfill) *nfill = nf; }
    return best.sc / n; }
int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "need the rep: stream\n"); return 1; }
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    auto mkwin = [&](const std::vector<int>& c, const std::vector<int>& wid) { Win w; w.c = c; int n = c.size(); w.ws.resize(n); w.wl.resize(n); int st = 0;
        for (int i = 0; i <= n; i++) if (i == n || (i && wid[i] != wid[i - 1])) { for (int j = st; j < i; j++) { w.ws[j] = j == st; w.wl[j] = i - st; } st = i; } return w; };
    std::vector<Win> wins; std::vector<int> wseg;
    // E56_TF (attempts E56D4): none | wordrev (runes reversed inside each word) | linerev (inside each line) | segrev (segment read from its end)
    std::string TF = std::getenv("E56_TF") ? std::getenv("E56_TF") : "none";
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> c, wid;
        if (TF == "segrev") { for (int i = b - 1; i >= b - NR2; i--) { c.push_back(C.runes[i]); wid.push_back(C.word[i]); } }
        else { for (int i = a; i < a + NR2; i++) { c.push_back(C.runes[i]); wid.push_back(C.word[i]); }
            if (TF == "wordrev" || TF == "linerev") { const auto& key = TF == "wordrev" ? C.word : C.line; int st = 0; for (int i = 1; i <= NR2; i++) if (i == NR2 || key[a + i] != key[a + i - 1]) { std::reverse(c.begin() + st, c.begin() + i); st = i; } } }
        wins.push_back(mkwin(c, wid)); wseg.push_back(s); }
    if (TF != "none") std::printf("ciphertext transform: %s\n", TF.c_str());
    // key sources (as FQ3)
    std::vector<std::pair<std::string, std::vector<int>>> src;
    for (std::string n : {"lp_text", "lp_plain", "lp_text_gp", "lp_plain_gp"}) { auto w = stream(n, 200000); size_t L = 0; for (size_t p = 1000; p < 100000; p++) { bool ok = true; for (size_t i = 0; i < 2000 && ok; i++) ok = w[i] == w[i + p]; if (ok) { L = p; break; } } src.push_back({n, std::vector<int>(w.begin(), w.begin() + (L ? L : 100000))}); }
    src.push_back({"256-byte block", stream(argv[1], 256)});
    src.push_back({"3301 square rows", stream("rep:434:1311:312:278:966:204:812:934:280:1071:626:620:809:620:626:1071:280:934:812:204:966:278:312:1311:434", 25)});
    src.push_back({"1033 square rows", stream("rep:272:138:341:131:151:366:199:130:320:18:226:245:91:245:226:18:320:130:199:366:151:131:341:138:272", 25)});
    for (auto& p : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) { std::string f = std::string("/home/justin/code/3301/data/ext/") + p + ".body"; auto r = english({f}, 20000000);
        src.push_back({std::string(p) + " runes", r}); std::vector<int> g; for (int x : r) g.push_back(GP[x] % 29); src.push_back({std::string(p) + " GP", g}); }
    for (std::string n : {"totient", "primes", "phi_n", "sigma_n", "prime_cumsum", "totient_cumsum", "prime_indexed_primes"}) src.push_back({n, stream(n, 100000)});
    if (argc > 2 && std::string(argv[2]) == "rev") { for (auto& [n, v] : src) { std::reverse(v.begin(), v.end()); n += " (rev)"; } std::printf("every key source read backwards (Mobius / mirror variant, attempts E56D2)\n"); }
    if (argc > 2 && std::string(argv[2]) == "cum") { for (auto& [n, v] : src) { int s = 0; for (auto& x : v) { s = (s + x) % 29; x = s; } n += " (cumsum)"; } std::printf("every key source replaced by its running sum mod 29 (cumulative gematria; attempts E56D6)\n"); }
    auto padded = [&](const std::vector<int>& b) { std::vector<int> k = b; for (int i = 0; i < NR2 + MARG; i++) k.push_back(b[i % b.size()]); return k; };
    // search one (window, key source): stage 1 at every offset and the 6 conventions, keep best 20, stage 2 on them
    struct Res { double s1, s2; long off; int conv; std::string txt; int nf; };
    auto search = [&](const Win& w, const std::vector<int>& ks, long noff) { const int T = 16, K = 20; std::vector<std::vector<std::pair<double, long>>> top(T); std::atomic<long> nxo{0};
        std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back([&, t] { auto& tp = top[t]; for (long o; (o = nxo++) < noff;) for (int cv = 0; cv < 6; cv++) { double s = stage1(w, ks.data() + o, cv / 2, cv % 2);
            if ((int)tp.size() < K || s > tp.back().first) { tp.push_back({s, o * 6 + cv}); std::sort(tp.rbegin(), tp.rend()); if ((int)tp.size() > K) tp.pop_back(); } } });
        for (auto& x : th) x.join(); std::vector<std::pair<double, long>> all; for (auto& tp : top) all.insert(all.end(), tp.begin(), tp.end()); std::sort(all.rbegin(), all.rend()); all.resize(std::min<size_t>(K, all.size()));
        Res r{-1e9, -1e9, 0, 0, "", 0}; for (auto& [s1, oc] : all) { std::string t; int nf; double s2 = stage2(w, ks.data() + oc / 6, (oc % 6) / 2, oc % 2, &t, &nf); if (s2 > r.s2) r = {s1, s2, oc / 6, (int)(oc % 6), t, nf}; } return r; };
    // plants: English words through the E56w+n rule (e56sim) under a text key at a random offset, conventions varied
    std::mt19937 rng(5657); std::uniform_real_distribution<double> u(0, 1); auto EW = english_words(EN);
    struct PlantSpec { int srcIdx; int mode; bool atb; };
    std::vector<PlantSpec> ps = {{9, 0, false}, {12, 1, false}, {1, 2, false}, {25, 0, true}, {4, 0, false}, {33, 0, false}};
    for (auto& pl : ps) { auto& base = src[pl.srcIdx].second; auto ks = padded(base); long o0 = rng() % base.size(); long j = o0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % (EW.size() - 21000);
        for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); bool gate = u(rng) < 0.5; int fslot = (L >= 2 && u(rng) < 0.40) ? (int)(rng() % (L + 1)) : -1; std::vector<int> cw, pp;
            for (int i = 0; i <= L; i++) { if (i == fslot) { int x; do x = rng() % 29; while (x == prev); cw.push_back(x); pp.push_back(-1); prev = x; } if (i == L) break;
                int p = pw[i], nn = cw.size(), out = -1;
                if (gate && nn >= 5 && pp[nn - 5] == p && cw[nn - 5] != prev) out = cw[nn - 5]; else if (gate && nn >= 6 && pp[nn - 6] == p) { int e = ((24 - 2 * cw[nn - 6]) % 29 + 29) % 29; if (e != prev) out = e; }
                if (out < 0) { out = Ec(p, ks[j], pl.mode, pl.atb); if (out == prev && u(rng) < 0.81) { j++; out = Ec(p, ks[j], pl.mode, pl.atb); } }
                j++; cw.push_back(out); pp.push_back(p); prev = out; }
            for (int x : cw) { c.push_back(x); wid.push_back(wi); } }
        c.resize(NR2); wid.resize(NR2); Win w = mkwin(c, wid); Res r = search(w, ks, base.size()); int cvTrue = pl.mode * 2 + pl.atb;
        std::printf("plant %-16s off %7ld conv %d -> found %7ld conv %d  s1 %.3f s2 %.3f fillers read %d  %s\n   %.90s\n", src[pl.srcIdx].first.c_str(), o0, cvTrue, r.off, r.conv, r.s1, r.s2, r.nf, std::labs(r.off - o0) <= 3 && r.conv == cvTrue ? "OK" : "MISSED", r.txt.c_str()); std::fflush(stdout); }
    std::printf("\nsource                 length   best stage-2 (4-gram/rune; English ~ -2.2, plants above) over 8 windows | shuffled-key null\n");
    // "extra" mode (attempts E56D3): small key sources built from the number clues instead of the default list (plants still use the default list)
    std::vector<std::pair<std::string, std::vector<int>>> runList = src;
    if (argc > 2 && std::string(argv[2]) == "extra") { runList.clear(); auto blk = stream(argv[1], 256); auto add = [&](std::string n, std::vector<int> v) { for (auto& x : v) x = ((x % 29) + 29) % 29; runList.push_back({n, v}); std::vector<int> r(v.rbegin(), v.rend()); runList.push_back({n + " (rev)", r}); };
        { std::vector<int> a, b, c, d, e; for (int x : blk) { a.push_back(x / 60); a.push_back(x % 60); b.push_back(x % 60); c.push_back(x * 29 / 256); d.push_back(((x >> 4) | (x << 4)) & 255); e.push_back(x / 60 * 29 + x % 60); }
          add("block base-60 digits", a); add("block low base-60 digit", b); add("block bytes quantised b*29/256", c); add("block nibble-swapped", d); add("block bytes as 2-digit base-60 value", e); }
        { const char* h = "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"; std::vector<int> by, nib, q; for (int i = 0; i < 128; i++) { int v = h[i] <= '9' ? h[i] - '0' : h[i] - 'a' + 10; nib.push_back(v); if (i % 2) { int b = nib[i - 1] * 16 + v; by.push_back(b); q.push_back(b * 29 / 256); } }
          add("An End hash bytes", by); add("An End hash hex digits", nib); add("An End hash quantised", q); std::vector<int> x; for (int i = 0; i < 256; i++) x.push_back(blk[i] ^ by[i % 64]); add("block xor An End hash", x); }
        { long g[16] = {3258, 3222, 3152, 3038, 3278, 3299, 3298, 2838, 3288, 3294, 3296, 2472, 4516, 1206, 708, 1820}; std::vector<int> v(g, g + 16); add("page-30 grid rows", v);
          auto pr = primes(1000); std::vector<int> fk, fp, fm; long f0 = 0, f1 = 1; for (int i = 0; i < 16; i++) { fk.push_back(f0 + 1); fp.push_back(pr[f0]); long t = f0 + f1; f0 = f1; f1 = t; } add("grid prime indices", fk); add("grid primes", fp);
          std::vector<int> fib, luc; long a = 0, b = 1, c = 2, d = 1; for (int i = 0; i < 2000; i++) { fib.push_back(a % 29); luc.push_back(c % 29); long t = (a + b) % 29; a = b; b = t; t = (c + d) % 29; c = d; d = t; } add("Fibonacci mod 29", fib); add("Lucas mod 29", luc);
          std::vector<int> pf; for (int i = 0; i < 40 && i < 2000; i++) {} long x0 = 0, x1 = 1; for (int i = 0; i < 25; i++) { if (x0 < (long)pr.size()) pf.push_back(pr[x0]); long t = x0 + x1; x0 = x1; x1 = t; } add("primes at Fibonacci indices", pf); }
        { long S1[25] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809, 620, 626, 1071, 280, 934, 812, 204, 966, 278, 312, 1311, 434}, S2[25] = {272, 138, 341, 131, 151, 366, 199, 130, 320, 18, 226, 245, 91, 245, 226, 18, 320, 130, 199, 366, 151, 131, 341, 138, 272};
          for (int sq = 0; sq < 2; sq++) { long* M = sq ? S2 : S1; std::string nm = sq ? "1033 square" : "3301 square"; std::vector<int> col, dig, gpi, bou; for (int j = 0; j < 5; j++) for (int i = 0; i < 5; i++) col.push_back(M[i * 5 + j]);
            for (int i = 0; i < 25; i++) for (char ch : std::to_string(M[i])) dig.push_back(ch - '0'); for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) bou.push_back(M[i * 5 + (i % 2 ? 4 - j : j)]);
            for (int i = 0; i < 25; i++) { int best = 0; for (int r = 0; r < 29; r++) if (std::labs(GP[r] - M[i] % 110) < std::labs(GP[best] - M[i] % 110)) best = r; gpi.push_back(best); }
            add(nm + " columns", col); add(nm + " decimal digits", dig); add(nm + " boustrophedon", bou); } }
        { std::vector<int> cu = {17, 13, 55, 1}; add("cuneiform 17 13 55 1", cu); std::vector<int> nn = {3, 3, 0, 1, 1, 0, 3, 3}; add("digits 3301 1033", nn); }
        std::printf("extra mode: %zu small sources from the number clues (attempts E56D3)\n", runList.size()); }
    // "hash" mode (attempts E56D5): keystreams from SHA-512 of every solved word / 1-3-word phrase (+ Cicada vocabulary), key starting at the
    // segment start (offset 0 only). Streams: chain h, h(h), ... and counter h(s||i); bytes mod 29, bytes with values >= 232 dropped then
    // mod 29 (unbiased), and the 512-bit blocks read as base-29 digits. Null: the same for random passphrases. Plant: a hash-keyed page.
    if (argc > 2 && std::string(argv[2]) == "hash") {
        std::vector<std::string> words; { auto PL = stream("lp_plain", 3000); size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { words.push_back(cur); cur.clear(); } cur += LAT[PL[k++]]; } words.push_back(cur); } }
        std::set<std::string> phr; auto up = [](std::string s) { for (auto& c : s) c = std::toupper(c); return s; };
        for (size_t i = 0; i < words.size(); i++) for (int L = 1; L <= 3 && i + L <= words.size(); L++) { std::string a, b; for (int j = 0; j < L; j++) { a += (j ? " " : "") + words[i + j]; b += words[i + j]; } for (auto& x : {a, b}) { phr.insert(x); phr.insert(up(x)); } }
        for (std::string x : {"3301", "1033", "cicada", "cicada3301", "liber primus", "liberprimus", "instar", "emergence", "parable", "circumference", "divinity", "an end", "some wisdom", "an instruction", "a warning", "welcome", "mobius", "obscura", "deep web", "pilgrim", "firfumferenfe", "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"}) { phr.insert(x); phr.insert(up(x)); }
        // E56_HASH = sha512 (default) / sha256 / sha1 / md5 / sha3-512 (attempts E56D7): same constructions through OpenSSL; enough blocks for >= 512 bytes.
        const char* HN = std::getenv("E56_HASH") ? std::getenv("E56_HASH") : "sha512"; const EVP_MD* MD = EVP_get_digestbyname(HN); if (!MD) { std::printf("unknown hash %s\n", HN); return 1; } const int DL = EVP_MD_size(MD), NIT = (512 + DL - 1) / DL;
        auto H = [&](const std::vector<uint8_t>& in) { std::vector<uint8_t> out(DL); unsigned int ol = 0; EVP_Digest(in.data(), in.size(), out.data(), &ol, MD, nullptr); return out; };
        { std::vector<uint8_t> abc = {'a', 'b', 'c'}; auto z = H(abc); std::printf("%s(\"abc\") = ", HN); for (int i = 0; i < 6; i++) std::printf("%02x", z[i]); std::printf("...\n"); }
        auto streams = [&](const std::string& s) { std::vector<std::pair<std::string, std::vector<int>>> o; std::vector<uint8_t> m(s.begin(), s.end()); std::vector<uint8_t> ch, ct; auto h = H(m);
            for (int t = 0; t < NIT; t++) { ch.insert(ch.end(), h.begin(), h.end()); h = H(h); }
            for (int t = 0; t < NIT; t++) { auto mm = m; for (char d : std::to_string(t)) mm.push_back(d); auto g = H(mm); ct.insert(ct.end(), g.begin(), g.end()); }
            for (int src2 = 0; src2 < 2; src2++) { auto& by = src2 ? ct : ch; std::string sn = src2 ? "counter" : "chain"; std::vector<int> a, b, c; for (uint8_t x : by) { a.push_back(x % 29); if (x < 232) b.push_back(x % 29); }
                const int ND29 = (int)(DL * 8 / std::log2(29.0)); for (size_t blk = 0; blk + DL <= by.size(); blk += DL) { std::vector<uint8_t> num(by.begin() + blk, by.begin() + blk + DL); for (int d = 0; d < ND29; d++) { int r = 0; for (auto& x : num) { int cur = r * 256 + x; x = cur / 29; r = cur % 29; } c.push_back(r); } }
                o.push_back({sn + " bytes mod 29", a}); o.push_back({sn + " bytes<232 mod 29", b}); o.push_back({sn + " base-29 digits", c}); } return o; };
        auto best = [&](const std::vector<std::string>& ps, std::string& bd, std::string& bt) { double B = -1e9; for (auto& s : ps) for (auto& [sn, v] : streams(s)) { if (v.size() < (size_t)(NR2 + MARG)) continue;
                for (size_t wi = 0; wi < wins.size(); wi++) for (int cv = 0; cv < 6; cv++) { std::string t; int nf; double sc = stage2(wins[wi], v.data(), cv / 2, cv % 2, &t, &nf); if (sc > B) { B = sc; bd = s + " | " + sn + " | seg " + std::to_string(wseg[wi]) + " conv " + std::to_string(cv); bt = t; } } } return B; };
        std::vector<std::string> P(phr.begin(), phr.end()); std::printf("hash mode: %zu passphrases x 6 streams x 8 segment starts x 6 conventions, stage 2 directly (offset 0)\n", P.size()); std::fflush(stdout);
        std::string d, t; double R = best(P, d, t); std::printf("real: best %.3f [%s]\n   %.90s\n", R, d.c_str(), t.c_str()); std::fflush(stdout);
        std::vector<std::string> Q; std::mt19937 rq(99); for (size_t i = 0; i < P.size(); i++) { std::string s; int L = 3 + rq() % 14; for (int j = 0; j < L; j++) s += (char)('a' + rq() % 26); Q.push_back(s); }
        double NB = best(Q, d, t); std::printf("null (%zu random passphrases): best %.3f\n", Q.size(), NB);
        { auto ks = streams(P[P.size() / 3])[1].second; long j = 0; int prev = -1; std::vector<int> c, wid; std::mt19937 rp(4); std::uniform_real_distribution<double> uu(0, 1); size_t st = 30000;
          for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); int fs = (L >= 2 && uu(rp) < 0.4) ? (int)(rp() % (L + 1)) : -1; for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rp() % 29; while (x == prev); c.push_back(x); wid.push_back(wi); prev = x; } if (i == L) break; int x = Ec(pw[i], ks[j], 0, false); if (x == prev && uu(rp) < 0.81) { j++; x = Ec(pw[i], ks[j], 0, false); } j++; c.push_back(x); wid.push_back(wi); prev = x; } }
          c.resize(NR2); wid.resize(NR2); auto savedW = wins; auto savedS = wseg; wins = {mkwin(c, wid)}; wseg = {0}; double ps = best({P[P.size() / 3]}, d, t); wins = savedW; wseg = savedS; std::printf("plant (chain bytes<232, \"%s\"): %.3f\n   %.90s\n", P[P.size() / 3].c_str(), ps, t.c_str()); }
        return 0; }
    for (auto& [nm, base] : runList) { auto ks = padded(base); std::vector<int> sh = base; std::shuffle(sh.begin(), sh.end(), rng); auto kn = padded(sh);
        Res B{-1e9, -1e9, 0, 0, "", 0}; int Bs = 0; double NB = -1e9;
        for (size_t wi = 0; wi < wins.size(); wi++) { Res r = search(wins[wi], ks, base.size()); if (r.s2 > B.s2) { B = r; Bs = wseg[wi]; } NB = std::max(NB, search(wins[wi], kn, base.size()).s2); }
        std::printf("%-20s %8zu   %.3f (seg %d, off %ld, conv %d, s1 %.3f, fillers %d) | %.3f\n   %.90s\n", nm.c_str(), base.size(), B.s2, Bs, B.off, B.conv, B.s1, B.nf, NB, B.txt.c_str()); std::fflush(stdout); }
}
