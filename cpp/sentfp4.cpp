// Robustness of the sentence fingerprint (attempts SFP4). Plants: 40 Walden sentences + 0.4 fillers, words shuffled in sentences, then
// perturbed: adjacent sentences merged with prob pm, a sentence split at a random word with prob ps, one word dropped or added per
// sentence with prob pw. Scorers over a 20-sentence window: (A) SFP2 exact (same index, exact compatibility); (B) tolerant: compatible
// allowing one unmatched word, and the partner may sit up to 3 sentences from the expected index (alignment drift). Reports plant score at
// the true offset vs the best wrong-offset score in Walden and the best score of the real unsolved text against Walden.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using S = std::vector<int>;
static std::vector<S> sents(const std::string& path) { std::string t = read_file(path); auto EW = english_words({path}); std::vector<char> endS; size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0; std::string w;
    for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') { w += c; continue; } if (!w.empty()) { endS.push_back(0); w.clear(); } if ((c == '.' || c == '!' || c == '?') && !endS.empty()) endS.back() = 1; }
    std::vector<S> o; S cur; size_t n = std::min(EW.size(), endS.size()); for (size_t k = 0; k < n; k++) { cur.push_back(EW[k].size()); if (endS[k]) { std::sort(cur.begin(), cur.end()); o.push_back(cur); cur.clear(); } } return o; }
static bool compat(const S& c, const S& s) { if (c.size() != s.size()) return false; std::vector<char> used(c.size(), 0); for (size_t k = 0; k < s.size(); k++) { int lo = s[k], hi = s[k] >= 2 ? s[k] + 1 : s[k]; bool ok = false; for (size_t i = 0; i < c.size(); i++) if (!used[i] && c[i] >= lo && c[i] <= hi) { used[i] = 1; ok = true; break; } if (!ok) return false; } return true; }
static bool tol(const S& c, const S& s) { if (compat(c, s)) return true; if (c.size() == s.size() + 1) { for (size_t i = 0; i < c.size(); i++) { S x = c; x.erase(x.begin() + i); if (compat(x, s)) return true; } } else if (s.size() == c.size() + 1) { for (size_t i = 0; i < s.size(); i++) { S x = s; x.erase(x.begin() + i); if (compat(c, x)) return true; } } return false; }
static int scoreA(const std::vector<S>& Q, size_t a, const std::vector<S>& T, size_t o) { int sc = 0; for (int k = 0; k < 20; k++) sc += compat(Q[a + k], T[o + k]); return sc; }
static int scoreB(const std::vector<S>& Q, size_t a, const std::vector<S>& T, size_t o) { int sc = 0; for (int k = 0; k < 20; k++) { bool h = false; for (int d = -3; d <= 3 && !h; d++) { long j = (long)o + k + d; if (j >= 0 && j < (long)T.size()) h = tol(Q[a + k], T[j]); } sc += h; } return sc; }
int main() { auto T = sents("/home/justin/code/3301/data/english/walden.txt"); std::mt19937 rng(21); std::uniform_real_distribution<double> u(0, 1);
    struct Cfg { double pm, ps, pw; }; std::vector<Cfg> cf = {{0, 0, 0}, {0.1, 0, 0}, {0, 0.1, 0}, {0, 0, 0.1}, {0.1, 0.1, 0.1}, {0.2, 0.2, 0.2}};
    std::printf("plant score at the true offset / best wrong offset (window 20, 5 plants each)\n  %-24s %-14s %-14s\n", "perturbation", "A exact", "B tolerant");
    for (auto& c : cf) { double aT = 0, aW = 0, bT = 0, bW = 0; for (int r = 0; r < 5; r++) { size_t o0 = 300 + rng() % (T.size() - 400); std::vector<S> raw(T.begin() + o0, T.begin() + o0 + 40), P;
            for (size_t k = 0; k < raw.size(); k++) { S s = raw[k]; if (k + 1 < raw.size() && u(rng) < c.pm) { s.insert(s.end(), raw[k + 1].begin(), raw[k + 1].end()); k++; } if (u(rng) < c.pw) { if (u(rng) < 0.5 && s.size() > 1) s.erase(s.begin() + rng() % s.size()); else s.push_back(1 + rng() % 7); }
                for (auto& L : s) if (L >= 2 && u(rng) < 0.4) L++; if (s.size() >= 4 && u(rng) < c.ps) { std::shuffle(s.begin(), s.end(), rng); size_t cut = 1 + rng() % (s.size() - 1); S x(s.begin(), s.begin() + cut), y(s.begin() + cut, s.end()); std::sort(x.begin(), x.end()); std::sort(y.begin(), y.end()); P.push_back(x); P.push_back(y); } else { std::sort(s.begin(), s.end()); P.push_back(s); } }
            int bestA = 0, bestB = 0, wa = 0, wb = 0; for (size_t o = 0; o + 25 < T.size(); o++) { int sa = scoreA(P, 0, T, o), sb = scoreB(P, 0, T, o); bool near = o + 5 >= o0 && o <= o0 + 5; if (near) { bestA = std::max(bestA, sa); bestB = std::max(bestB, sb); } else { wa = std::max(wa, sa); wb = std::max(wb, sb); } }
            aT += bestA / 5.0; aW += wa / 5.0; bT += bestB / 5.0; bW += wb / 5.0; }
        char nm[64]; std::snprintf(nm, 64, "merge %.1f split %.1f word %.1f", c.pm, c.ps, c.pw); std::printf("  %-24s %5.1f / %4.1f   %5.1f / %4.1f\n", nm, aT, aW, bT, bW); std::fflush(stdout); }
    Corpus C(TR); std::vector<std::vector<S>> U; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); std::vector<S> v; S cur; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { cur.push_back(i - st); st = i; if (i == b || C.clause[i] != C.clause[i - 1]) { std::sort(cur.begin(), cur.end()); v.push_back(cur); cur.clear(); } } U.push_back(v); }
    int ub = 0; for (auto& v : U) for (size_t a = 0; a + 20 <= v.size(); a++) for (size_t o = 0; o + 25 < T.size(); o++) ub = std::max(ub, scoreB(v, a, T, o)); std::printf("unsolved vs Walden, tolerant scorer: best %d of 20\n", ub); }
