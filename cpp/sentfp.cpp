// Sentence word-count fingerprint search (attempts SFP1). Fillers add runes, not words, and a shuffle inside sentences keeps each
// sentence's word count, so if the marks are real sentence ends and the plaintext is an existing text, the sequence of words per sentence
// survives encryption. For every window of W = 20 consecutive unsolved sentences (inside a segment, start step 2) and every sentence
// offset of each text (14 books + Walden + Meditations; sentence ends . ! ?, or . ! ? ; :), score = number of sentences whose word count
// matches exactly (and within +-1). Best score per text vs the same search on unsolved sequences shuffled within segments (8x).
// Plant: a 20-sentence run copied from Walden must score 20/20.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static std::vector<int> sents(const std::string& path, bool semi) { std::string t = read_file(path); size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0;
    std::vector<int> o; int cur = 0; bool inw = false; for (size_t i = st; i < en; i++) { char c = std::tolower((unsigned char)t[i]); if (c >= 'a' && c <= 'z') { if (!inw) { cur++; inw = true; } continue; } inw = false; if ((c == '.' || c == '!' || c == '?' || (semi && (c == ';' || c == ':'))) && cur > 0) { o.push_back(cur); cur = 0; } } return o; }
struct R { int ex, tol; size_t off; int win; };
static R search(const std::vector<std::vector<int>>& U, const std::vector<int>& T, int W) { R best{0, 0, 0, 0}; int wi = 0;
    for (auto& s : U) for (size_t a = 0; a + W <= s.size(); a += 2, wi++) for (size_t o = 0; o + W <= T.size(); o++) { int ex = 0, tol = 0; for (int k = 0; k < W; k++) { int d = s[a + k] - T[o + k]; ex += d == 0; tol += d >= -1 && d <= 1; } if (ex > best.ex || (ex == best.ex && tol > best.tol)) best = {ex, tol, o, wi}; } return best; }
int main() { Corpus C(TR); std::vector<std::vector<int>> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<int> v; int cur = 0; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur++; if (i == b || C.clause[i] != C.clause[i - 1]) { v.push_back(cur); cur = 0; } } U.push_back(v); }
    int ns = 0; for (auto& v : U) ns += v.size(); std::printf("unsolved: %d sentences; window 20, exact (and +-1) matches; null = sequences shuffled within segments (8x)\n", ns);
    std::vector<std::string> P = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}; for (const char* f : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) P.push_back(std::string("/home/justin/code/3301/data/ext/") + f + ".body");
    const int W = 20; std::mt19937 rng(4);
    { auto T = sents(P[0], false); std::vector<std::vector<int>> Pl = {std::vector<int>(T.begin() + 3000, T.begin() + 3040)}; auto r = search(Pl, T, W); std::printf("plant (Walden run): %d/20 exact at offset %zu\n", r.ex, r.off); }
    for (int semi = 0; semi < 2; semi++) for (auto& p : P) { auto T = sents(p, semi); auto r = search(U, T, W); std::vector<int> nb; std::vector<std::thread> th; std::vector<R> nr(8);
            for (int k = 0; k < 8; k++) { auto X = U; for (auto& v : X) std::shuffle(v.begin(), v.end(), rng); th.emplace_back([&, X, k] { nr[k] = search(X, T, W); }); } for (auto& t : th) t.join();
            double m = 0; int mx = 0; for (auto& x : nr) { m += x.ex / 8.0; mx = std::max(mx, x.ex); } std::string nm = p.substr(p.rfind('/') + 1);
            std::printf("  %-18s %s sentences %6zu | best %2d exact (%2d within 1) | shuffled null mean %.1f max %d%s\n", nm.c_str(), semi ? ".!?;:" : ".!?  ", T.size(), r.ex, r.tol, m, mx, r.ex > mx + 1 ? "  <<" : ""); std::fflush(stdout); } }
