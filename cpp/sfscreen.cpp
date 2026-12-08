// Sentence-fingerprint screen of a text library (attempts SFP5). For every file in a directory: sentences (. ! ?) of the Gutenberg body,
// each as sorted word lengths in runes; every 20-sentence window of the unsolved text (inside segments) against every offset:
//   A  exact: same index, count equal and lengths pair as c = s or s + 1 (s >= 2)                     (wrong-offset ceiling ~1, SFP4)
//   B  tolerant: one unmatched word allowed, partner within 3 sentences of the expected index           (ceiling ~4-7)
// Output per file: id, sentences, best A, best B (and where). Usage: sfscreen <dir> [threads] [shuffle-seed: run on a shuffled unsolved
// sequence instead, the null]. Plant check with argv "plant": Walden sentences + fillers inserted into a random library file's list.
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using S = std::vector<int>;
static bool SEMI = false;
static std::vector<S> sents(const std::string& path) { std::string t = read_file(path); size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0;
    std::vector<S> o; S cur; std::string w; auto flushw = [&]() { if (w.empty()) return; int n = 0; for (size_t i = 0; i < w.size(); i++) { // letters -> runes: digraphs th ng ea eo oe ae io ia count as one rune (as lp::english)
                if (i + 1 < w.size()) { std::string d = w.substr(i, 2); if (d == "th" || d == "ng" || d == "ea" || d == "eo" || d == "oe" || d == "ae" || d == "io" || d == "ia") { i++; } } n++; } cur.push_back(n); w.clear(); };
    for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } flushw(); if ((c == '.' || c == '!' || c == '?' || (SEMI && (c == ';' || c == ':'))) && !cur.empty()) { std::sort(cur.begin(), cur.end()); o.push_back(cur); cur.clear(); } } return o; }
static bool compat(const S& c, const S& s) { if (c.size() != s.size()) return false; std::vector<char> used(c.size(), 0); for (size_t k = 0; k < s.size(); k++) { int lo = s[k], hi = s[k] >= 2 ? s[k] + 1 : s[k]; bool ok = false; for (size_t i = 0; i < c.size(); i++) if (!used[i] && c[i] >= lo && c[i] <= hi) { used[i] = 1; ok = true; break; } if (!ok) return false; } return true; }
static bool tol(const S& c, const S& s) { long d = (long)c.size() - (long)s.size(); if (d == 0) return compat(c, s); if (d == 1) { for (size_t i = 0; i < c.size(); i++) { S x = c; x.erase(x.begin() + i); if (compat(x, s)) return true; } } else if (d == -1) { for (size_t i = 0; i < s.size(); i++) { S x = s; x.erase(x.begin() + i); if (compat(c, x)) return true; } } return false; }
int main(int argc, char** argv) { std::string dir = argv[1]; int NT = argc > 2 ? atoi(argv[2]) : 16; long seed = argc > 3 ? atol(argv[3]) : -1; SEMI = argc > 4 && std::string(argv[4]) == "semi";
    Corpus C(TR); std::vector<std::vector<S>> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<S> v; S cur; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur.push_back(i - st); st = i; if (i == b || C.clause[i] != C.clause[i - 1]) { std::sort(cur.begin(), cur.end()); v.push_back(cur); cur.clear(); } } U.push_back(v); }
    if (seed >= 0) { std::mt19937 rng(seed); for (auto& v : U) std::shuffle(v.begin(), v.end(), rng); }
    std::vector<std::string> files; if (DIR* d = opendir(dir.c_str())) { while (auto* e = readdir(d)) { std::string n = e->d_name; if (n.size() > 4 && n.substr(n.size() - 4) == ".txt") files.push_back(n); } closedir(d); } std::sort(files.begin(), files.end());
    std::atomic<size_t> next{0}; std::mutex mu; auto work = [&]() { for (;;) { size_t fi = next++; if (fi >= files.size()) return; auto T = sents(dir + "/" + files[fi]); int bA = 0, bB = 0; size_t oA = 0, oB = 0;
            if (T.size() >= 25) for (auto& u : U) for (size_t a = 0; a + 20 <= u.size(); a++) for (size_t o = 0; o + 20 <= T.size(); o++) { int sa = 0; for (int k = 0; k < 20; k++) sa += compat(u[a + k], T[o + k]); if (sa > bA) { bA = sa; oA = o; }
                        int sb = 0; for (int k = 0; k < 20 && sb + (20 - k) > bB; k++) { bool h = false; for (int d = -3; d <= 3 && !h; d++) { long j = (long)o + k + d; if (j >= 0 && j < (long)T.size()) h = tol(u[a + k], T[j]); } sb += h; } if (sb > bB) { bB = sb; oB = o; } }
            std::lock_guard<std::mutex> g(mu); std::printf("%s\t%zu\t%d\t%zu\t%d\t%zu\n", files[fi].c_str(), T.size(), bA, oA, bB, oB); std::fflush(stdout); } };
    std::vector<std::thread> th; for (int k = 0; k < NT; k++) th.emplace_back(work); for (auto& t : th) t.join(); }
