// Sentence fingerprint with word lengths (attempts SFP2). A source sentence (word lengths s_k in runes) is compatible with a cipher
// sentence (lengths c_k) if the counts match and the sorted lengths can be paired with c = s or c = s + 1 (s >= 2; variant: s >= 1),
// i.e. the word order inside the sentence and the fillers are free. Per sentence offset in each text and each window of 20 unsolved
// sentences (start step 1): number of compatible sentences. Best per text vs unsolved sequences shuffled within segments (8x). Chance
// compatibility per sentence pair is printed (mean over random pairs). Plant: Walden sentences, words shuffled, 0.4 fillers.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using S = std::vector<int>;  // sorted word lengths of a sentence
static std::vector<S> sents(const std::string& path) { std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w;
    for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; }
    std::vector<S> o; S cur; size_t n = std::min(EW.size(), endS.size()); for (size_t k = 0; k < n; k++) { cur.push_back(EW[k].size()); if (endS[k]) { std::sort(cur.begin(), cur.end()); o.push_back(cur); cur.clear(); } } return o; }
static int MINF = 2;
static bool compat(const S& c, const S& s) { if (c.size() != s.size()) return false; // greedy: both sorted ascending; each s accepts [s, s+1]
    size_t j = 0; std::vector<char> used(c.size(), 0); for (size_t k = 0; k < s.size(); k++) { int lo = s[k], hi = s[k] >= MINF ? s[k] + 1 : s[k]; bool ok = false; for (size_t i = 0; i < c.size(); i++) if (!used[i] && c[i] >= lo && c[i] <= hi) { used[i] = 1; ok = true; break; } if (!ok) return false; } (void)j; return true; }
static std::pair<int, size_t> fpsearch(const std::vector<std::vector<S>>& U, const std::vector<S>& T, int W) { int best = 0; size_t bo = 0;
    for (auto& u : U) for (size_t a = 0; a + W <= u.size(); a++) for (size_t o = 0; o + W <= T.size(); o++) { int sc = 0; for (int k = 0; k < W; k++) sc += compat(u[a + k], T[o + k]); if (sc > best) { best = sc; bo = o; } } return {best, bo}; }
int main() { Corpus C(TR); std::vector<std::vector<S>> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<S> v; S cur; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur.push_back(i - st); st = i; if (i == b || C.clause[i] != C.clause[i - 1]) { std::sort(cur.begin(), cur.end()); v.push_back(cur); cur.clear(); } } U.push_back(v); }
    std::vector<std::string> P = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"}; for (const char* f : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) P.push_back(std::string("/home/justin/code/3301/data/ext/") + f + ".body");
    std::mt19937 rng(8); std::uniform_real_distribution<double> u(0, 1); const int W = 20;
    for (MINF = 2; MINF >= 1; MINF--) { std::printf("fillers allowed on words of >= %d runes\n", MINF);
        { auto T = sents(P[0]); double c = 0; int n = 0; std::vector<S> all; for (auto& v : U) all.insert(all.end(), v.begin(), v.end()); for (int t = 0; t < 200000; t++) { c += compat(all[rng() % all.size()], T[rng() % T.size()]); n++; } std::printf("  chance compatibility of a random (unsolved, Walden) sentence pair: %.5f\n", c / n);
          std::vector<S> pl; for (size_t k = 2000; k < 2040; k++) { S x = T[k]; for (auto& L : x) if (L >= 2 && u(rng) < 0.4) L++; std::sort(x.begin(), x.end()); pl.push_back(x); } std::vector<std::vector<S>> PL{pl}; auto r = fpsearch(PL, T, W); std::printf("  plant (Walden sentences + fillers): %d/20 at offset %zu (true 2000)\n", r.first, r.second); }
        for (auto& p : P) { auto T = sents(p); auto r = fpsearch(U, T, W); int mx = 0; double m = 0; for (int k = 0; k < 8; k++) { auto X = U; for (auto& v : X) std::shuffle(v.begin(), v.end(), rng); int b = fpsearch(X, T, W).first; m += b / 8.0; mx = std::max(mx, b); }
            std::string nm = p.substr(p.rfind('/') + 1); std::printf("  %-16s sentences %6zu | best %d of 20 compatible | null mean %.1f max %d%s\n", nm.c_str(), T.size(), r.first, m, mx, r.first > mx ? "  <<" : ""); std::fflush(stdout); } } }
