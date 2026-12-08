// First words and plaintext-word chaining (attempts FW1, PWA1). Idea: if each word's key comes from the previous plaintext word, the first
// word of a segment must be encrypted simply, so (1) try simple ciphers on the first words, and (2) seed a chain from every simple decryption
// of word 1 and run it through the segment.
// (1) Simple ciphers on one word: constant key k (29) x 6 conventions; position keys k_j = f(j + s) for f = primes, primes - 1, naturals,
//     Fibonacci, GP cycle (s = 0..28 shift added to the key); affine c = a p + b; Vigenere with Cicada keywords. Score = wos word score with
//     an optional filler deleted. Null: same hypotheses on random runes of the same length (2,000 words): P(best >= observed).
// (2) Chains. Word 1 from each simple decryption above (top 40 per segment); word n keyed by plaintext word n-1:
//     V1 cyclic from the start, V2 reversed, V3 aligned at the end, V4 GP primes of it mod 29, V5 its index sum as one shift, V6 its GP sum
//     as one shift, V7 cyclic + previous key (running). 6 conventions. Beam 64 over candidate plaintexts (filler deletions), 30 words.
//     Null: the same on each segment's runes re-dealt into its word lengths. Plant: English chained by V1 must score far above.
#include <algorithm>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) { std::fprintf(stderr, "run wosearch cal first\n"); exit(1); } M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static const Model* MM;
// best word score over filler options: returns score and the plaintext (filler removed)
static double wscore(const std::vector<int>& p, std::vector<int>* best = nullptr) { double b = MM->wllr(p.data(), p.size()) + (p.size() >= 2 ? std::log(0.6) : 0); if (best) *best = p;
    if (p.size() >= 2) for (size_t f = 0; f < p.size(); f++) { std::vector<int> q; for (size_t i = 0; i < p.size(); i++) if (i != f) q.push_back(p[i]); double s = MM->wllr(q.data(), q.size()) + std::log(0.4 / p.size()); if (s > b) { b = s; if (best) *best = q; } } return b; }
static std::string str(const std::vector<int>& p) { std::string s; for (int x : p) s += LAT[x]; return s; }
struct Hyp { std::string name; std::function<int(int j)> key; int conv; };
static std::vector<Hyp> simple() { std::vector<Hyp> H; static std::vector<int> P; if (P.empty()) for (int x = 2; P.size() < 64; x++) { bool ok = true; for (int d = 2; d * d <= x; d++) if (x % d == 0) ok = false; if (ok) P.push_back(x); }
    for (int cv = 0; cv < 6; cv++) { for (int k = 0; k < 29; k++) H.push_back({"const " + std::to_string(k), [k](int) { return k; }, cv});
        for (int s = 0; s < 29; s++) { H.push_back({"primes+" + std::to_string(s), [s](int j) { return (P[j] + s) % 29; }, cv}); H.push_back({"naturals+" + std::to_string(s), [s](int j) { return (j + s) % 29; }, cv});
            H.push_back({"fib+" + std::to_string(s), [s](int j) { int a = 1, b = 1; for (int i = 0; i < j; i++) { int c = (a + b) % 29; a = b; b = c; } return (a + s) % 29; }, cv}); H.push_back({"GPcycle+" + std::to_string(s), [s](int j) { return (GP[j % 29] + s) % 29; }, cv}); }
        for (std::string kw : {"divinity", "firfumferenfe", "circumference", "cicada", "instar", "parable", "primus", "liber", "koan", "welcome", "pilgrim", "emergence", "wisdom", "sacred", "totient", "primes", "consumption", "preservation", "adherence", "selfreliance", "mobius", "obscura", "aethereal", "interconnectedness", "deepweb", "anend", "warning", "truth", "within", "emerge", "shed", "surface", "tunneling", "enlightened", "master", "student", "voice", "deception"}) {
            auto k = translit(kw, 0); H.push_back({"vig " + kw, [k](int j) { return k[j % k.size()]; }, cv}); } }
    return H; }
int main() { Corpus C(TR); Model M = load(); MM = &M; std::mt19937 rng(1033); auto H = simple(); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::printf("%zu simple hypotheses per word\n", H.size());
    // affine maps too (a p + b), as extra hypotheses scored separately
    auto bestSimple = [&](const std::vector<int>& c, std::vector<std::pair<double, std::string>>* top) { double b = -1e9; for (auto& h : H) { std::vector<int> p(c.size()); for (size_t j = 0; j < c.size(); j++) p[j] = Dc(c[j], h.key(j), h.conv / 2, h.conv % 2); std::vector<int> bp; double s = wscore(p, &bp); if (s > b) b = s; if (top) top->push_back({s, h.name + " conv" + std::to_string(h.conv) + " -> " + str(bp)}); }
        for (int a = 2; a < 29; a++) { int ai = 1; while (ai * a % 29 != 1) ai++; for (int bb = 0; bb < 29; bb++) { std::vector<int> p(c.size()); for (size_t j = 0; j < c.size(); j++) p[j] = ((c[j] - bb + 29) % 29) * ai % 29; std::vector<int> bp; double s = wscore(p, &bp); if (s > b) b = s; if (top) top->push_back({s, "affine a" + std::to_string(a) + " b" + std::to_string(bb) + " -> " + str(bp)}); } }
        return b; };
    // null by length
    std::map<int, std::vector<double>> nul; for (int L = 1; L <= 14; L++) for (int r = 0; r < 300; r++) { std::vector<int> c(L); for (auto& x : c) x = rng() % 29; nul[L].push_back(bestSimple(c, nullptr)); }
    auto pval = [&](int L, double s) { auto& v = nul[std::min(L, 14)]; double k = 0; for (double x : v) k += x >= s; return (k + 1) / (v.size() + 1); };
    std::printf("\n== (1) first three words of each unsolved segment: best simple decryptions (p = chance a random word of that length does as well)\n");
    std::vector<std::vector<std::vector<int>>> SEGW; for (int s : U) { auto [a, b] = C.seg_range(s); std::vector<std::vector<int>> W; for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); } SEGW.push_back(W); }
    for (size_t si = 0; si < U.size(); si++) for (int wi = 0; wi < 3; wi++) { auto& c = SEGW[si][wi]; std::vector<std::pair<double, std::string>> top; double b = bestSimple(c, &top); std::sort(top.rbegin(), top.rend());
        std::printf("  seg %2d word %d %-14s (%2zu runes) best %+6.1f p %.3f :", U[si], wi + 1, str(c).c_str(), c.size(), b, pval(c.size(), b)); for (int k = 0; k < 3; k++) std::printf("  [%+.1f %s]", top[k].first, top[k].second.c_str()); std::printf("\n"); }
    { int L = 0; double lp = 0; std::vector<double> ps; for (size_t si = 0; si < U.size(); si++) { auto& c = SEGW[si][0]; double p = pval(c.size(), bestSimple(c, nullptr)); ps.push_back(p); lp += std::log(p); L++; } std::sort(ps.begin(), ps.end()); std::printf("  first words: smallest p %.3f (of 8), Fisher sum -2 ln p = %.1f (chi2 16 df; > 26.3 is p < 0.05)\n", ps[0], -2 * lp); }
    // (2) chains
    auto chain = [&](const std::vector<std::vector<int>>& W, int variant, int conv, const std::vector<int>& seedPlain, double seedScore, std::string* out) {
        struct B { double sc; std::vector<int> prev; int pk; std::string txt; }; std::vector<B> beam = {{seedScore, seedPlain, 0, str(seedPlain)}}; int nw = std::min<int>(30, W.size());
        for (int wi = 1; wi < nw; wi++) { std::vector<B> nx; auto& c = W[wi];
            for (auto& b : beam) { const auto& q = b.prev; if (q.empty()) continue; int L = c.size(); int isum = 0, gsum = 0; for (int x : q) { isum += x; gsum += GP[x]; }
                std::vector<int> key(L); for (int j = 0; j < L; j++) { int n = q.size(); switch (variant) { case 0: key[j] = q[j % n]; break; case 1: key[j] = q[n - 1 - (j % n)]; break; case 2: key[j] = q[((n - L + j) % n + n) % n]; break; case 3: key[j] = GP[q[j % n]] % 29; break; case 4: key[j] = isum % 29; break; case 5: key[j] = gsum % 29; break; case 6: key[j] = (q[j % n] + b.pk) % 29; break; } }
                std::vector<int> p(L); for (int j = 0; j < L; j++) p[j] = Dc(c[j], key[j], conv / 2, conv % 2);
                // candidates: no filler, or filler at f (key not consumed by it)
                for (int f = -1; f < (L >= 2 ? L : 0); f++) { std::vector<int> pp; int kj = 0; for (int j = 0; j < L; j++) { if (j == f) continue; pp.push_back(Dc(c[j], key[kj++], conv / 2, conv % 2)); }
                    double s = MM->wllr(pp.data(), pp.size()) + (f < 0 ? (L >= 2 ? std::log(0.6) : 0) : std::log(0.4 / L)); nx.push_back({b.sc + s, pp, (b.pk + key[0]) % 29, out ? b.txt + "." + str(pp) : ""}); } }
            std::sort(nx.begin(), nx.end(), [](const B& a, const B& b) { return a.sc > b.sc; }); if (nx.size() > 64) nx.resize(64); beam = nx; }
        if (out) *out = beam[0].txt; return beam[0].sc / nw; };
    auto runChains = [&](const std::vector<std::vector<int>>& W, int ntop, std::string* bestTxt, std::string* bestName) { std::vector<std::pair<double, std::pair<std::string, std::vector<int>>>> seeds;
        for (auto& h : H) { auto& c = W[0]; std::vector<int> p(c.size()); for (size_t j = 0; j < c.size(); j++) p[j] = Dc(c[j], h.key(j), h.conv / 2, h.conv % 2); std::vector<int> bp; double s = wscore(p, &bp); seeds.push_back({s, {h.name, bp}}); }
        std::sort(seeds.begin(), seeds.end(), [](auto& a, auto& b) { return a.first > b.first; }); seeds.resize(ntop); double best = -1e9;
        for (auto& sd : seeds) for (int v = 0; v < 7; v++) for (int cv = 0; cv < 6; cv++) { double s = chain(W, v, cv, sd.second.second, sd.first, nullptr); if (s > best) { best = s; if (bestTxt) { chain(W, v, cv, sd.second.second, sd.first, bestTxt); *bestName = sd.second.first + " V" + std::to_string(v + 1) + " conv" + std::to_string(cv); } } }
        return best; };
    // plant: held-out English chained with V1 conv 0, seed word with const 7
    { auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); std::vector<std::vector<int>> W; std::vector<int> prev; size_t st = 30000;
        for (int k = 0; k < 30; k++) { auto p = translit(hw[st + k], 0); if (p.empty()) continue; std::vector<int> c(p.size()); for (size_t j = 0; j < p.size(); j++) c[j] = Ec(p[j], prev.empty() ? 7 : prev[j % prev.size()], 0, false); W.push_back(c); prev = p; }
        std::string t, n; double s = runChains(W, 40, &t, &n); std::printf("\n== (2) chains. PLANT (V1, conv 0, seed const 7, no fillers): best %.2f per word  %s  %.100s\n", s, n.c_str(), t.c_str()); }
    for (size_t si = 0; si < U.size(); si++) { std::string t, n; double s = runChains(SEGW[si], 40, &t, &n);
        double m = 0, q = 0; const int NR = 6; for (int r = 0; r < NR; r++) { auto W = SEGW[si]; std::vector<int> all; for (auto& w : W) for (int x : w) all.push_back(x); std::shuffle(all.begin(), all.end(), rng); size_t k = 0; for (auto& w : W) for (auto& x : w) x = all[k++]; double v = runChains(W, 40, nullptr, nullptr); m += v / NR; q += v * v / NR; }
        std::printf("  seg %2d: best %+.2f per word (null %+.2f +- %.2f, z %+.1f)  %s  %.100s\n", U[si], s, m, std::sqrt(std::max(1e-6, q - m * m)), (s - m) / std::sqrt(std::max(1e-6, q - m * m)), n.c_str(), t.c_str()); std::fflush(stdout); } }
