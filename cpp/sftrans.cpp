// Transliteration sensitivity of the sentence screen (attempts SFP6). The screen (sfscreen) counts runes per word with a simple digraph
// rule; Cicada's own rune spelling may differ. Plants: 40 Walden sentences whose cipher-side lengths come from three other spellings:
//   lp     lp::english_words (the project's Gematria transliteration)
//   none   one rune per letter (no digraphs at all)
//   max    greedy digraphs + "ing" -> I NG, doubled letters written once
// + 0.4 fillers, words shuffled in sentences. Scored against Walden as sfscreen tokenises it, with the exact rule (c = s or s+1) and with a
// widened rule (c in [s-1, s+1]); true offset vs best wrong offset.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
using S = std::vector<int>;
static std::string body(const std::string& path) { std::string t = read_file(path); size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; return t.substr(st, en - st); }
// split into sentences of words (letters only, lowercase)
static std::vector<std::vector<std::string>> words(const std::string& t) { std::vector<std::vector<std::string>> o; std::vector<std::string> cur; std::string w;
    for (size_t i = 0; i <= t.size(); i++) { char c = i < t.size() ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { cur.push_back(w); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !cur.empty()) { o.push_back(cur); cur.clear(); } } return o; }
static int lenScreen(const std::string& w) { int n = 0; for (size_t i = 0; i < w.size(); i++) { if (i + 1 < w.size()) { std::string d = w.substr(i, 2); if (d == "th" || d == "ng" || d == "ea" || d == "eo" || d == "oe" || d == "ae" || d == "io" || d == "ia") i++; } n++; } return n; }
static int lenNone(const std::string& w) { return w.size(); }
static int lenMax(const std::string& w) { std::string x; for (char c : w) if (x.empty() || x.back() != c) x += c; return lenScreen(x); }
static bool compat(const S& c, const S& s, int lo0) { if (c.size() != s.size()) return false; std::vector<char> used(c.size(), 0); for (size_t k = 0; k < s.size(); k++) { int lo = s[k] + lo0, hi = s[k] >= 2 ? s[k] + 1 : s[k]; bool ok = false; for (size_t i = 0; i < c.size(); i++) if (!used[i] && c[i] >= lo && c[i] <= hi) { used[i] = 1; ok = true; break; } if (!ok) return false; } return true; }
int main() { std::string path = "/home/justin/code/3301/data/english/walden.txt"; auto SW = words(body(path)); std::vector<S> T; for (auto& s : SW) { S x; for (auto& w : s) x.push_back(lenScreen(w)); std::sort(x.begin(), x.end()); T.push_back(x); }
    // lp transliteration lengths: english_words gives the words in order; map by walking the same sentence split
    auto EW = english_words({path}); std::mt19937 rng(5); std::uniform_real_distribution<double> u(0, 1);
    size_t totalW = 0; for (auto& s : SW) totalW += s.size(); std::printf("words: screen tokeniser %zu, english_words %zu\n", totalW, EW.size());
    const char* NM[3] = {"lp (english_words)", "none (1 rune/letter)", "max (dedup + digraphs)"};
    for (int sp = 0; sp < 3; sp++) { double tA = 0, wA = 0, tW = 0, wW = 0; for (int r = 0; r < 5; r++) { size_t o0 = 300 + rng() % (SW.size() - 400); std::vector<S> P;
            size_t wi = 0; for (size_t k = 0; k < o0; k++) wi += SW[k].size();
            for (size_t k = o0; k < o0 + 40; k++) { S x; for (auto& w : SW[k]) { int L = sp == 0 ? (wi < EW.size() ? (int)EW[wi].size() : lenScreen(w)) : sp == 1 ? lenNone(w) : lenMax(w); wi++; if (L >= 2 && u(rng) < 0.4) L++; x.push_back(L); } std::sort(x.begin(), x.end()); P.push_back(x); }
            for (int lo0 : {0, -1}) { int bt = 0, bw = 0; for (size_t o = 0; o + 20 < T.size(); o++) { int sc = 0; for (int k = 0; k < 20; k++) sc += compat(P[k], T[o + k], lo0); if (o == o0) bt = sc; else bw = std::max(bw, sc); } if (lo0 == 0) { tA += bt / 5.0; wA += bw / 5.0; } else { tW += bt / 5.0; wW += bw / 5.0; } } }
        std::printf("  %-24s exact rule: true %.1f / best wrong %.1f   widened [s-1, s+1]: true %.1f / best wrong %.1f\n", NM[sp], tA, wA, tW, wW); std::fflush(stdout); } }
