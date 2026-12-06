// Phrase cribs: Cicada solved-plaintext word n-grams (n=2..8) and titles, placed where the unsolved word-length pattern matches.
// (1) excess of matches vs shuffled word order, compared with Walden phrases; (2) crib each match: key fragment linear
// complexity (BM over GF(29)) and library search.
#include <cstdio>
#include <map>
#include <random>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int inv(int a) { int r = 1; for (int e = N - 2; e; e >>= 1, a = a * a % N) if (e & 1) r = r * a % N; return r; }
static int bm(const std::vector<int>& s) { std::vector<int> C{1}, B{1}; int L = 0, m = 1, b = 1;
    for (size_t n = 0; n < s.size(); n++) { int d = s[n]; for (int i = 1; i <= L; i++) d = (d + C[i] * s[n - i]) % N; if (d == 0) { m++; continue; }
        std::vector<int> T = C; int coef = d * inv(b) % N; if (C.size() < B.size() + m) C.resize(B.size() + m, 0);
        for (size_t i = 0; i < B.size(); i++) C[i + m] = ((C[i + m] - coef * B[i]) % N + N) % N; if (2 * L <= (int)n) { L = n + 1 - L; B = T; b = d; m = 1; } else m++; } return L; }
static std::vector<int> runes_of(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const std::vector<std::pair<std::string, int>> R = {{"ing",21},{"th",2},{"eo",12},{"ng",21},{"oe",22},{"ae",25},{"ia",27},{"io",27},{"ea",28},{"f",0},{"u",1},{"v",1},{"o",3},{"r",4},{"c",5},{"k",5},{"q",5},{"g",6},{"w",7},{"h",8},{"n",9},{"i",10},{"j",11},{"p",13},{"x",14},{"s",15},{"z",15},{"t",16},{"b",17},{"e",18},{"m",19},{"l",20},{"d",23},{"a",24},{"y",26}};
    std::vector<int> w; size_t k = 0; while (k < x.size()) { for (auto& [s, i] : R) if (x.compare(k, s.size(), s) == 0) { w.push_back(i); k += s.size(); break; } } return w; }
using Phrase = std::vector<std::vector<int>>;
int main() {
    Corpus C(TR); std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15};
    // solved plaintext words
    std::vector<std::vector<int>> sw; { int tot = 0; std::vector<int> wl; for (int s : {0,1,2,3,4,5,6,16,17}) { auto [a, b] = C.seg_range(s); tot += b - a; int cur = -1; for (int i = a; i < b; i++) { if (C.word[i] != cur) { wl.push_back(0); cur = C.word[i]; } wl.back()++; } }
        auto lp = corpus_stream("lp_plain", tot); size_t q = 0; for (int L : wl) { sw.push_back(std::vector<int>(lp.begin() + q, lp.begin() + q + L)); q += L; } }
    // unsolved words (start pos, len), contiguous within segment
    std::vector<std::pair<int, int>> uw; std::vector<int> useg; { int cur = -1, st = 0; for (size_t i = 0; i <= C.runes.size(); i++) if (i == C.runes.size() || C.word[i] != cur) {
        if (cur >= 0 && std::find(US.begin(), US.end(), C.seg[st]) != US.end()) { uw.push_back({st, (int)i - st}); useg.push_back(C.seg[st]); } if (i < C.runes.size()) { cur = C.word[i]; st = i; } } }
    std::vector<int> ul; for (auto& [s, l] : uw) ul.push_back(l);
    // phrases
    std::set<Phrase> cic; for (int n = 2; n <= 8; n++) for (size_t i = 0; i + n <= sw.size(); i++) { Phrase p(sw.begin() + i, sw.begin() + i + n); int r = 0; for (auto& w : p) r += w.size(); if (r >= 10) cic.insert(p); }
    std::vector<std::string> titles = {"a koan","an instruction","some wisdom","the loss of divinity","an end","parable","a warning","welcome","welcome pilgrim","the instar","a parable","an instruction question all things","the primes are sacred","the totient function is sacred","within the deep web","believe nothing from this book"};
    std::set<Phrase> tit; for (auto& t : titles) { Phrase p; std::string w; for (char c : t + " ") { if (c == ' ') { p.push_back(runes_of(w)); w.clear(); } else w += c; } tit.insert(p); }
    auto lens = [](const Phrase& p) { std::vector<int> v; for (auto& w : p) v.push_back(w.size()); return v; };
    auto count = [&](const std::set<Phrase>& S, const std::vector<int>& L) { long c = 0; std::map<std::vector<int>, int> pat; for (auto& p : S) pat[lens(p)]++;
        for (auto& [pt, mult] : pat) for (size_t i = 0; i + pt.size() <= L.size(); i++) { bool ok = true; for (size_t j = 0; j < pt.size(); j++) if (L[i + j] != pt[j]) { ok = false; break; } if (ok) c += mult; } return c; };
    // Walden control phrases: same number and n-distribution as cic, from Walden words
    std::set<Phrase> wal; { std::string t = read_file("/home/justin/code/3301/data/english/walden.txt"); std::vector<std::vector<int>> ww; std::string cur; size_t a = t.find("*** START"); for (size_t i = a + 200; i < t.size() && ww.size() < 30000; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { ww.push_back(runes_of(cur)); cur.clear(); } }
        std::mt19937 r(3); std::map<int, int> nd; for (auto& p : cic) nd[p.size()]++; for (auto [n, k] : nd) for (int t2 = 0; t2 < k; t2++) { size_t i = r() % (ww.size() - n); wal.insert(Phrase(ww.begin() + i, ww.begin() + i + n)); } }
    std::mt19937 rng(9); auto shuf = [&](const std::set<Phrase>& S) { double m = 0; for (int t = 0; t < 50; t++) { auto L = ul; std::shuffle(L.begin(), L.end(), rng); m += count(S, L); } return m / 50; };
    long oc = count(cic, ul), ow = count(wal, ul); double ec = shuf(cic), ew = shuf(wal);
    std::printf("Cicada phrases %zu: matches %ld vs shuffled %.1f (ratio %.2f) | Walden phrases %zu: %ld vs %.1f (ratio %.2f)\n", cic.size(), oc, ec, oc / ec, wal.size(), ow, ew, ow / ew);
    // crib every match with >= 16 runes (cicada) and every title match
    int flagged = 0, tested = 0; std::map<int, int> lchist;
    auto crib = [&](const Phrase& p, size_t wi, const char* tag) {
        std::vector<int> P; for (auto& w : p) P.insert(P.end(), w.begin(), w.end());
        for (size_t j = 1; j < p.size(); j++) if (useg[wi + j] != useg[wi]) return;
        std::vector<int> ct; for (size_t j = 0; j < p.size(); j++) for (int i = 0; i < uw[wi + j].second; i++) ct.push_back(C.runes[uw[wi + j].first + i]);
        for (int cv = 0; cv < 6; cv++) { std::vector<int> k; for (size_t i = 0; i < P.size(); i++) { int c = ct[i], pp = cv >= 3 ? 28 - P[i] : P[i]; int m = cv % 3; k.push_back((((m == 0 ? c - pp : m == 1 ? pp - c : c + pp)) % N + N) % N); }
            int lc = bm(k); tested++; int exp = (k.size() + 1) / 2; lchist[lc - exp]++;
            if (lc <= exp - 3 || std::string(tag) == "title") { if (lc <= exp - 3) flagged++; std::printf("%s pos %d seg %d conv %d runes %zu LC %d (random ~%d):", tag, uw[wi].first, useg[wi], cv, P.size(), lc, exp);
                for (auto& w : p) { std::printf(" "); for (int x : w) std::printf("%s", LAT[x]); } std::printf(" | key"); for (int x : k) std::printf(" %d", x); std::printf("\n"); } } };
    for (auto& p : tit) { auto pt = lens(p); for (size_t i = 0; i + pt.size() <= ul.size(); i++) { bool ok = true; for (size_t j = 0; j < pt.size(); j++) if (ul[i + j] != pt[j]) { ok = false; break; } if (ok && (p.size() >= 2 || i == 0 || useg[i - 1] != useg[i])) crib(p, i, "title"); } }
    for (auto& p : cic) { auto pt = lens(p); int r = 0; for (int x : pt) r += x; if (r < 16) continue; for (size_t i = 0; i + pt.size() <= ul.size(); i++) { bool ok = true; for (size_t j = 0; j < pt.size(); j++) if (ul[i + j] != pt[j]) { ok = false; break; } if (ok) crib(p, i, "phrase"); } }
    std::printf("cribs tested %d (x conv), flagged LC <= random-3: %d. LC-minus-expected histogram:", tested, flagged); for (auto [d, c] : lchist) std::printf(" %+d:%d", d, c); std::printf("\n");
}
