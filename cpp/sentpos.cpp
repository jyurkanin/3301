// Fixed word permutation per sentence length? (attempts SPOS1). If every n-word sentence's words are reordered by one permutation sigma_n,
// English position effects (short first words, long last words) survive in fixed slots; a random shuffle per sentence erases them.
// Statistic: for each sentence length n with >= 2 sentences, sum over slots of (slot mean - sentence-length mean)^2 * count, summed over n,
// i.e. between-slot sum of squares of word length; z vs words shuffled inside each sentence (2,000x). Plants: Emerson sentences with the
// unsolved sentence-length list (drawn from the book by length), + 0.4 fillers, reordered by (a) the identity, (b) a fixed random sigma_n
// per n, (c) a fresh random shuffle per sentence.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using Sent = std::vector<double>;
static std::mt19937 rng(17);
static double stat(const std::vector<Sent>& X) { std::map<size_t, std::vector<const Sent*>> by; for (auto& s : X) if (s.size() >= 2) by[s.size()].push_back(&s); double t = 0;
    for (auto& [n, v] : by) { if (v.size() < 2) continue; double gm = 0; for (auto* s : v) for (double x : *s) gm += x; gm /= n * v.size(); for (size_t j = 0; j < n; j++) { double m = 0; for (auto* s : v) m += (*s)[j]; m /= v.size(); t += v.size() * (m - gm) * (m - gm); } } return t; }
static double z(const std::vector<Sent>& X) { double o = stat(X), m = 0, q = 0; const int NR = 2000; for (int r = 0; r < NR; r++) { auto Y = X; for (auto& s : Y) std::shuffle(s.begin(), s.end(), rng); double x = stat(Y); m += x / NR; q += x * x / NR; } return (o - m) / std::sqrt(q - m * m); }
int main() { Corpus C(TR); std::vector<Sent> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); Sent cur; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur.push_back(i - st); st = i; if (i == b || C.clause[i] != C.clause[i - 1]) { U.push_back(cur); cur.clear(); } } }
    std::map<size_t, int> cnt; for (auto& s : U) cnt[s.size()]++; int used = 0; for (auto& [n, c] : cnt) if (c >= 2 && n >= 2) used += c; std::printf("unsolved: %zu sentences, %d in lengths with >= 2 sentences\n  UNSOLVED  z %+.2f\n", U.size(), used, z(U));
    // English sentences by length
    std::string path = "/home/justin/code/3301/data/ext/pg2944.body"; std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; { size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w; for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; } }
    std::map<size_t, std::vector<Sent>> pool; { Sent cur; for (size_t k = 0; k < std::min(EW.size(), endS.size()); k++) { cur.push_back(EW[k].size()); if (endS[k]) { pool[cur.size()].push_back(cur); cur.clear(); } } }
    std::uniform_real_distribution<double> u(0, 1); const char* NM[3] = {"plant: identity (English order)", "plant: fixed sigma_n per length", "plant: random shuffle per sentence"};
    for (int mode = 0; mode < 3; mode++) { double zs = 0; const int NP = 10; for (int r = 0; r < NP; r++) { std::map<size_t, std::vector<int>> sig; std::vector<Sent> P;
            for (auto& s : U) { size_t n = s.size(); auto& pl = pool[n]; if (pl.empty()) { P.push_back(s); continue; } Sent x = pl[rng() % pl.size()]; for (auto& L : x) if (L >= 2 && u(rng) < 0.4) L++;
                if (mode == 1) { if (!sig.count(n)) { std::vector<int> p(n); for (size_t j = 0; j < n; j++) p[j] = j; std::shuffle(p.begin(), p.end(), rng); sig[n] = p; } Sent y(n); for (size_t j = 0; j < n; j++) y[sig[n][j]] = x[j]; x = y; } else if (mode == 2) std::shuffle(x.begin(), x.end(), rng); P.push_back(x); }
            zs += z(P) / NP; } std::printf("  %-40s mean z %+.2f\n", NM[mode], zs); std::fflush(stdout); } }
