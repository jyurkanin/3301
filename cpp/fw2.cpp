// Simple first words, with power analysis (attempts FW2). If each word's key depends on earlier plaintext / cipher word values, the chain must
// start somewhere, so the first word (or two) of each section would be simply enciphered. FW1 tried word 1 alone; here (a) word 1 alone and
// (b) words 1 + 2 under ONE simple key continuing across both (key position j runs on), 1,098 simple hypotheses + 754 affine maps, best WOS word
// score with an optional filler. p = chance random runes of the same length(s) do as well; Fisher over the 8 unsolved sections.
// Power: 8 plausible section openings (Cicada's own openings and common English starts) encrypted with a random simple hypothesis, with and
// without fillers (rate 0.4, as in the cipher), 200 trials: how often Fisher passes p < 0.05, and how often each opening alone has p < 0.01.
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
struct Any { int kind; int h; int a, b; };  // kind 0: H[h]; kind 1: affine a, b (decrypt (c - b) * a^-1)
int main() { Corpus C(TR); Model M = load(); MM = &M; std::mt19937 rng(3301); auto H = simple(); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    std::vector<Any> A; for (size_t h = 0; h < H.size(); h++) A.push_back({0, (int)h, 0, 0}); for (int a = 2; a < 29; a++) for (int b = 0; b < 29; b++) A.push_back({1, 0, a, b});
    auto inv = [](int a) { int x = 1; while (x * a % 29 != 1) x++; return x; };
    auto dec = [&](const Any& h, const std::vector<int>& c, int j0) { std::vector<int> p(c.size()); for (size_t j = 0; j < c.size(); j++) p[j] = h.kind ? ((c[j] - h.b + 29) % 29) * inv(h.a) % 29 : Dc(c[j], H[h.h].key(j0 + j), H[h.h].conv / 2, H[h.h].conv % 2); return p; };
    auto enc = [&](const Any& h, const std::vector<int>& p, int j0) { std::vector<int> c(p.size()); for (size_t j = 0; j < p.size(); j++) c[j] = h.kind ? (p[j] * h.a + h.b) % 29 : Ec(p[j], H[h.h].key(j0 + j), H[h.h].conv / 2, H[h.h].conv % 2); return c; };
    // best over hypotheses: one word, or two words with the key continuing
    auto best1 = [&](const std::vector<int>& c, std::string* d = nullptr) { double b = -1e9; for (auto& h : A) { std::vector<int> bp; double s = wscore(dec(h, c, 0), &bp); if (s > b) { b = s; if (d) *d = str(bp); } } return b; };
    auto best2 = [&](const std::vector<int>& c1, const std::vector<int>& c2, std::string* d = nullptr) { double b = -1e9; for (auto& h : A) { std::vector<int> b1, b2; double s = wscore(dec(h, c1, 0), &b1) + wscore(dec(h, c2, c1.size()), &b2); if (s > b) { b = s; if (d) *d = str(b1) + " " + str(b2) + "  [" + (h.kind ? "affine" : H[h.h].name + " conv" + std::to_string(H[h.h].conv)) + "]"; } } return b; };
    std::map<int, std::vector<double>> n1; std::map<std::pair<int, int>, std::vector<double>> n2; const int NR = 300;
    auto p1 = [&](int L, double s) { L = std::min(L, 14); auto& v = n1[L]; if (v.empty()) for (int r = 0; r < NR; r++) { std::vector<int> c(L); for (auto& x : c) x = rng() % 29; v.push_back(best1(c)); } double k = 0; for (double x : v) k += x >= s; return (k + 1) / (v.size() + 1); };
    auto p2 = [&](int L1, int L2, double s) { auto key = std::make_pair(std::min(L1, 12), std::min(L2, 12)); auto& v = n2[key]; if (v.empty()) for (int r = 0; r < NR; r++) { std::vector<int> c1(key.first), c2(key.second); for (auto& x : c1) x = rng() % 29; for (auto& x : c2) x = rng() % 29; v.push_back(best2(c1, c2)); } double k = 0; for (double x : v) k += x >= s; return (k + 1) / (v.size() + 1); };
    // ---- real sections
    std::printf("%zu hypotheses (simple %zu + affine 754)\n\n", A.size(), H.size());
    double F1 = 0, F2 = 0; for (int s : U) { auto [a, b] = C.seg_range(s); std::vector<std::vector<int>> W; for (int i = a; i < b && W.size() <= 2; i++) { if (i == a || C.word[i] != C.word[i - 1]) W.push_back({}); W.back().push_back(C.runes[i]); }
        std::string d1, d2; double s1 = best1(W[0], &d1), s2 = best2(W[0], W[1], &d2); double q1 = p1(W[0].size(), s1), q2 = p2(W[0].size(), W[1].size(), s2); F1 += -2 * std::log(q1); F2 += -2 * std::log(q2);
        std::printf("  seg %2d  %-12s %-12s  word 1: %+6.1f p %.3f (%s)   words 1+2: %+6.1f p %.3f (%s)\n", s, str(W[0]).c_str(), str(W[1]).c_str(), s1, q1, d1.c_str(), s2, q2, d2.c_str()); std::fflush(stdout); }
    std::printf("  Fisher over 8 sections: word 1 %.1f, words 1+2 %.1f   (chi2 16 df: > 26.3 is p < 0.05)\n\n", F1, F2);
    // ---- power
    std::vector<std::string> OP = {"a warning", "welcome pilgrim", "some wisdom", "a koan", "the loss of", "an instruction", "an end", "within the", "parable like", "the primes", "we are", "you are", "it is", "there is", "this is", "the truth", "know this", "in the", "a man", "the instar", "consume", "question all", "do not", "listen"};
    std::uniform_real_distribution<double> uu(0, 1);
    for (double fr : {0.0, 0.4}) { int T = 200, pass1 = 0, pass2 = 0; double one1 = 0, one2 = 0, n = 0;
        for (int t = 0; t < T; t++) { double f1 = 0, f2 = 0; for (int k = 0; k < 8; k++) { std::string o = OP[rng() % OP.size()]; std::vector<std::string> tw; { std::string cur; for (char ch : o + " ") { if (ch == ' ') { if (!cur.empty()) tw.push_back(cur); cur.clear(); } else cur += ch; } }
                if (tw.size() < 2) tw.push_back("the"); auto q1 = translit(tw[0], 0), q2 = translit(tw[1], 0); const Any& h = A[rng() % A.size()];
                auto addf = [&](std::vector<int>& c) { if (c.size() >= 2 && uu(rng) < fr) c.insert(c.begin() + rng() % (c.size() + 1), rng() % 29); };
                auto c1 = enc(h, q1, 0); auto c2 = enc(h, q2, q1.size()); addf(c1); addf(c2);  // filler does not consume key here
                double a1 = p1(c1.size(), best1(c1)), a2 = p2(c1.size(), c2.size(), best2(c1, c2)); f1 += -2 * std::log(a1); f2 += -2 * std::log(a2); one1 += a1 < 0.01; one2 += a2 < 0.01; n++; }
            pass1 += f1 > 26.3; pass2 += f2 > 26.3; }
        std::printf("power, filler rate %.1f: Fisher p < 0.05 in %d/%d (word 1) and %d/%d (words 1+2); single opening p < 0.01 in %.0f%% / %.0f%%\n", fr, pass1, T, pass2, T, 100 * one1 / n, 100 * one2 / n); std::fflush(stdout); } }
