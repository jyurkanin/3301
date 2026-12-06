// Crib x Berlekamp-Massey: every 12-14 rune vocabulary word (Walden, Meditations, solved LP) as a crib on every unsolved
// word of the same length, 6 conventions. Linear complexity of the key fragment over GF(29); also with one collision
// skip (one position removed, fragment shorter by one). Flags LC <= 4 (full) / LC <= 3 (one skip).
#include <cstdio>
#include <map>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static int inv(int a) { int r = 1; for (int e = N - 2; e; e >>= 1, a = a * a % N) if (e & 1) r = r * a % N; return r; }
static int bm(const std::vector<int>& s) {
    std::vector<int> C{1}, B{1}; int L = 0, m = 1, b = 1;
    for (size_t n = 0; n < s.size(); n++) { int d = s[n]; for (int i = 1; i <= L; i++) d = (d + C[i] * s[n - i]) % N;
        if (d == 0) { m++; continue; } std::vector<int> T = C; int coef = d * inv(b) % N; if (C.size() < B.size() + m) C.resize(B.size() + m, 0);
        for (size_t i = 0; i < B.size(); i++) C[i + m] = ((C[i + m] - coef * B[i]) % N + N) % N;
        if (2 * L <= (int)n) { L = n + 1 - L; B = T; b = d; m = 1; } else m++; }
    return L; }
static std::vector<int> runes_of(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const std::vector<std::pair<std::string, int>> R = {{"ing",21},{"th",2},{"eo",12},{"ng",21},{"oe",22},{"ae",25},{"ia",27},{"io",27},{"ea",28},{"f",0},{"u",1},{"v",1},{"o",3},{"r",4},{"c",5},{"k",5},{"q",5},{"g",6},{"w",7},{"h",8},{"n",9},{"i",10},{"j",11},{"p",13},{"x",14},{"s",15},{"z",15},{"t",16},{"b",17},{"e",18},{"m",19},{"l",20},{"d",23},{"a",24},{"y",26}};
    std::vector<int> w; size_t k = 0; while (k < x.size()) { for (auto& [s, i] : R) if (x.compare(k, s.size(), s) == 0) { w.push_back(i); k += s.size(); break; } } return w; }
int main() {
    Corpus C(TR); std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15};
    std::set<std::vector<int>> vocab;
    for (auto& p : EN) { std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1; std::string cur;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else { if (cur.size() >= 9) { auto r = runes_of(cur); if (r.size() >= 12 && r.size() <= 14) vocab.insert(r); } cur.clear(); } } }
    { auto lp = corpus_stream("lp_plain", 3000); Corpus& K = C; std::vector<int> wl; for (int s : {0,1,2,3,4,5,6,16,17}) { auto [a, b] = K.seg_range(s); int cur = -1; for (int i = a; i < b; i++) { if (K.word[i] != cur) { wl.push_back(0); cur = K.word[i]; } wl.back()++; } }
      size_t q = 0; for (int L : wl) { if (L >= 12 && L <= 14 && q + L <= lp.size()) vocab.insert(std::vector<int>(lp.begin() + q, lp.begin() + q + L)); q += L; } }
    std::vector<std::pair<int, int>> targets; { int cur = -1, st = 0; for (size_t i = 0; i <= C.runes.size(); i++) if (i == C.runes.size() || C.word[i] != cur) { if (cur >= 0 && std::find(US.begin(), US.end(), C.seg[st]) != US.end() && (int)i - st >= 12) targets.push_back({st, (int)i - st}); if (i < C.runes.size()) { cur = C.word[i]; st = i; } } }
    std::printf("vocab %zu words (12-14 runes), targets %zu unsolved words\n", vocab.size(), targets.size());
    long tests = 0; std::map<int, long> hist; int flagged = 0;
    for (auto [w, len] : targets) for (auto& P : vocab) { if ((int)P.size() != len) continue;
        for (int cv = 0; cv < 6; cv++) { std::vector<int> k; for (int i = 0; i < len; i++) { int c = C.runes[w + i], p = cv >= 3 ? 28 - P[i] : P[i]; int m = cv % 3; k.push_back((((m == 0 ? c - p : m == 1 ? p - c : c + p)) % N + N) % N); }
            int lc = bm(k); hist[lc]++; tests++;
            int best1 = 99, drop = -1; for (int r = 1; r < len; r++) { auto kk = k; kk.erase(kk.begin() + r); int l = bm(kk); if (l < best1) { best1 = l; drop = r; } }
            if (lc <= 4 || best1 <= 3) { flagged++; std::printf("FLAG pos %d conv %d LC %d (1-skip LC %d drop %d) crib:", w, cv, lc, best1, drop); for (int x : P) std::printf("%s", LAT[x]); std::printf(" key:"); for (int x : k) std::printf(" %d", x); std::printf("\n"); } } }
    std::printf("tests %ld, flagged %d. LC histogram:", tests, flagged); for (auto [l, c] : hist) std::printf(" %d:%ld", l, c); std::printf("\n");
}
