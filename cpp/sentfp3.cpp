// Single-sentence fingerprints (attempts SFP3): partial reuse or quotation. For each unsolved sentence of >= MINW words, is there any
// compatible sentence (SFP2 rule: same count, sorted lengths pair as c = s or s + 1 on >= 2-rune words) in a source? Sources: the 14
// texts held, and Cicada's solved pages (their word lengths are the plaintext's, the solved ciphers keep lengths). Count of unsolved
// sentences with a compatible partner vs the same with each unsolved sentence's lengths replaced by a random English sentence of the same
// word count + 0.4 fillers (what chance gives for sentences of these sizes), 20x.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using S = std::vector<int>;
static std::vector<S> sents(const std::string& path) { std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w;
    for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; }
    std::vector<S> o; S cur; size_t n = std::min(EW.size(), endS.size()); for (size_t k = 0; k < n; k++) { cur.push_back(EW[k].size()); if (endS[k]) { std::sort(cur.begin(), cur.end()); o.push_back(cur); cur.clear(); } } return o; }
static bool compat(const S& c, const S& s) { if (c.size() != s.size()) return false; std::vector<char> used(c.size(), 0); for (size_t k = 0; k < s.size(); k++) { int lo = s[k], hi = s[k] >= 2 ? s[k] + 1 : s[k]; bool ok = false; for (size_t i = 0; i < c.size(); i++) if (!used[i] && c[i] >= lo && c[i] <= hi) { used[i] = 1; ok = true; break; } if (!ok) return false; } return true; }
static int hits(const std::vector<S>& Q, const std::vector<S>& T) { std::map<size_t, std::vector<const S*>> by; for (auto& s : T) by[s.size()].push_back(&s); int h = 0; for (auto& q : Q) { auto it = by.find(q.size()); if (it == by.end()) continue; for (auto* s : it->second) if (compat(q, *s)) { h++; break; } } return h; }
int main() { Corpus C(TR); auto segS = [&](std::initializer_list<int> segs) { std::vector<S> v; for (int s : segs) { auto [a, b] = C.seg_range(s); S cur; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur.push_back(i - st); st = i; if (i == b || C.clause[i] != C.clause[i - 1]) { std::sort(cur.begin(), cur.end()); v.push_back(cur); cur.clear(); } } } return v; };
    auto Uall = segS({7, 8, 9, 11, 12, 13, 14, 15}); auto SOL = segS({0, 1, 2, 3, 4, 5, 6, 16, 17});
    std::vector<std::pair<std::string, std::vector<S>>> src = {{"Cicada solved pages", SOL}}; for (const char* f : {"walden.txt", "meditations.txt"}) src.push_back({f, sents(std::string("/home/justin/code/3301/data/english/") + f)}); for (const char* f : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) src.push_back({f, sents(std::string("/home/justin/code/3301/data/ext/") + f + ".body")});
    auto ref = sents("/home/justin/code/3301/data/ext/pg2944.body"); std::map<size_t, std::vector<const S*>> refBy; for (auto& s : ref) refBy[s.size()].push_back(&s); std::mt19937 rng(12); std::uniform_real_distribution<double> u(0, 1);
    std::printf("solved-page sentences: %zu\n", SOL.size());
    for (int MINW : {6, 8, 12}) { std::vector<S> Q; for (auto& s : Uall) if ((int)s.size() >= MINW) Q.push_back(s); std::printf("\nunsolved sentences with >= %d words: %zu\n", MINW, Q.size());
        for (auto& [nm, T] : src) { int o = hits(Q, T); double m = 0; int mx = 0; for (int r = 0; r < 20; r++) { std::vector<S> R; for (auto& q : Q) { auto it = refBy.find(q.size()); if (it == refBy.end()) { R.push_back(q); continue; } S x = *it->second[rng() % it->second.size()]; for (auto& L : x) if (L >= 2 && u(rng) < 0.4) L++; std::sort(x.begin(), x.end()); R.push_back(x); } int h = hits(R, T); m += h / 20.0; mx = std::max(mx, h); }
            std::printf("  %-22s sentences %6zu | unsolved with a compatible partner %3d | chance mean %.1f max %d%s\n", nm.c_str(), T.size(), o, m, mx, o > mx ? "  <<" : ""); std::fflush(stdout); } } }
