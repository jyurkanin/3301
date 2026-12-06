// Idea 3: segment 10 (9 runes: 4+5) as a caption for the grid. Candidate plaintexts: consecutive 4+5-rune word pairs from
// Walden, Meditations, solved LP; plus all 4x5 pairs of solved-LP vocabulary. Variants: F literal (first rune plain F,
// key covers the other 8) or not. 6 conventions. Implied key fragment checked against:
//   GRID: grid-derived 16-cycles (gridkeys names) + Fibonacci mod 29 + GP-rune indices, any phase, <=1 collision skip
//   NUM : 26 streams, offsets < 1e5, exact
//   BM  : linear complexity <= 2
#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <unordered_map>
#include <cmath>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static int inv(int a) { int r = 1; for (int e = N - 2; e; e >>= 1, a = a * a % N) if (e & 1) r = r * a % N; return r; }
static int bm(const std::vector<int>& s) { std::vector<int> C{1}, B{1}; int L = 0, m = 1, b = 1;
    for (size_t n = 0; n < s.size(); n++) { int d = s[n]; for (int i = 1; i <= L; i++) d = (d + C[i] * s[n - i]) % N; if (d == 0) { m++; continue; }
        std::vector<int> T = C; int coef = d * inv(b) % N; if (C.size() < B.size() + m) C.resize(B.size() + m, 0);
        for (size_t i = 0; i < B.size(); i++) C[i + m] = ((C[i + m] - coef * B[i]) % N + N) % N; if (2 * L <= (int)n) { L = n + 1 - L; B = T; b = d; m = 1; } else m++; } return L; }
static std::vector<int> runes_of(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const std::vector<std::pair<std::string, int>> R = {{"ing",21},{"th",2},{"eo",12},{"ng",21},{"oe",22},{"ae",25},{"ia",27},{"io",27},{"ea",28},{"f",0},{"u",1},{"v",1},{"o",3},{"r",4},{"c",5},{"k",5},{"q",5},{"g",6},{"w",7},{"h",8},{"n",9},{"i",10},{"j",11},{"p",13},{"x",14},{"s",15},{"z",15},{"t",16},{"b",17},{"e",18},{"m",19},{"l",20},{"d",23},{"a",24},{"y",26}};
    std::vector<int> w; size_t k = 0; while (k < x.size()) { for (auto& [s, i] : R) if (x.compare(k, s.size(), s) == 0) { w.push_back(i); k += s.size(); break; } } return w; }
static uint64_t pack(const std::vector<int>& v, size_t a, size_t n) { uint64_t h = 0; for (size_t i = 0; i < n; i++) h = h * 32 + v[a + i]; return h; }
int main(int argc, char** argv) {
    Corpus C(TR); auto [sa, sb] = C.seg_range(10); std::vector<int> ct(C.runes.begin() + sa, C.runes.begin() + sb);
    // candidate phrases
    std::map<std::vector<int>, std::string> cand;  // rune vector (9) -> text
    auto add = [&](const std::string& a, const std::string& b) { auto x = runes_of(a), y = runes_of(b); if (x.size() == 4 && y.size() == 5) { x.insert(x.end(), y.begin(), y.end()); cand.emplace(x, a + " " + b); } };
    std::map<std::string, int> wcount;
    for (auto& p : EN) { std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1; std::string cur, prev;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { add(prev, cur); wcount[cur]++; prev = cur; cur.clear(); } } }
    // solved LP words (latin transliteration of rune vectors)
    std::vector<std::vector<int>> sw; { int tot = 0; std::vector<int> wl; for (int s : {0,1,2,3,4,5,6,16,17}) { auto [a, b] = C.seg_range(s); tot += b - a; int cur = -1; for (int i = a; i < b; i++) { if (C.word[i] != cur) { wl.push_back(0); cur = C.word[i]; } wl.back()++; } }
        auto lp = corpus_stream("lp_plain", tot); size_t q = 0; for (int L : wl) { sw.push_back(std::vector<int>(lp.begin() + q, lp.begin() + q + L)); q += L; } }
    auto txt = [](const std::vector<int>& v) { std::string s; for (int x : v) s += LAT[x]; return s; };
    std::set<std::vector<int>> v4, v5; for (size_t i = 0; i < sw.size(); i++) { if (sw[i].size() == 4) v4.insert(sw[i]); if (sw[i].size() == 5) v5.insert(sw[i]);
        if (i + 1 < sw.size() && sw[i].size() == 4 && sw[i + 1].size() == 5) { auto x = sw[i]; x.insert(x.end(), sw[i + 1].begin(), sw[i + 1].end()); cand.emplace(x, "LP:" + txt(sw[i]) + " " + txt(sw[i + 1])); } }
    // common English 4/5 words too (top by frequency) x each other
    std::vector<std::pair<int, std::string>> f4, f5; for (auto& [w, c] : wcount) { auto r = runes_of(w); if (r.size() == 4) f4.push_back({c, w}); if (r.size() == 5) f5.push_back({c, w}); }
    std::sort(f4.rbegin(), f4.rend()); std::sort(f5.rbegin(), f5.rend());
    for (int i = 0; i < 400 && i < (int)f4.size(); i++) for (int j = 0; j < 400 && j < (int)f5.size(); j++) add(f4[i].second, f5[j].second);
    for (auto& a : v4) for (auto& b : v5) { auto x = a; x.insert(x.end(), b.begin(), b.end()); cand.emplace(x, "LPv:" + txt(a) + " " + txt(b)); }
    std::printf("candidate captions: %zu\n", cand.size());
    // GRID library: 16-cycles from gridkeys names, plus fib mod 29 (Pisano 14), plus Fibonacci rune indices
    std::vector<std::vector<int>> grid; std::vector<std::string> gname;
    { FILE* f = popen("./gridkeys names 2>/dev/null", "r"); std::string s; char buf[4096]; while (fgets(buf, sizeof buf, f)) s += buf; pclose(f);
      std::string cur; for (char c : s + ",") { if (c == ',' || c == '\n') { if (cur.rfind("rep:", 0) == 0) { std::vector<int> v; size_t p = 4; while (p < cur.size()) { size_t q = cur.find(':', p); if (q == std::string::npos) q = cur.size(); v.push_back(((std::stol(cur.substr(p, q - p)) % N) + N) % N); p = q + 1; } grid.push_back(v); gname.push_back(cur.substr(0, 40)); } cur.clear(); } else cur += c; } }
    { std::vector<int> fb{0, 1}; while (fb.size() < 28) fb.push_back((fb[fb.size() - 1] + fb[fb.size() - 2]) % N); grid.push_back(fb); gname.push_back("fib mod 29 (Pisano)"); }
    { std::vector<int> fr = {0, 1, 2, 3, 5, 8, 13, 21}; grid.push_back(fr); gname.push_back("fib rune indices 0..21"); }
    size_t ng = grid.size(); for (size_t g = 0; g < ng; g++) { auto r = grid[g]; std::reverse(r.begin(), r.end()); grid.push_back(r); gname.push_back(gname[g] + " (rev)"); }
    std::unordered_multimap<uint64_t, std::string> lib;
    auto addlib = [&](const std::vector<int>& cyc, const std::string& nm, size_t n) {  // all phases, also one skip
        for (size_t ph = 0; ph < cyc.size(); ph++) { std::vector<int> s; for (size_t i = 0; i < n + 1; i++) s.push_back(cyc[(ph + i) % cyc.size()]);
            lib.emplace(pack(s, 0, n) * 64 + n, nm + " phase " + std::to_string(ph));
            for (size_t sk = 1; sk < n; sk++) { std::vector<int> t = s; t.erase(t.begin() + sk); lib.emplace(pack(t, 0, n) * 64 + n, nm + " phase " + std::to_string(ph) + " skip@" + std::to_string(sk)); } } };
    for (size_t g = 0; g < grid.size(); g++) { addlib(grid[g], gname[g], 9); addlib(grid[g], gname[g], 8); }
    size_t gridn = lib.size();
    std::vector<std::string> names = {"primes","totient","naturals","fib","phi_n","sigma_n","sum_phi_n","prime_cumsum","totient_cumsum","n_times_prime","prime_indexed_primes","primes_stride2","primes_stride3","sophie_germain","twin_lower","emirp","pi29","e29","inv3301","inv1033","lp_text","lp_text_gp","lp_sha_hash_chain","lp_sha_hash_ctr","lp_sha_hex_chain","lp_sha_b60_chain"};
    const size_t OFF = 100000;
    for (auto& nm : names) { auto s = stream(nm, (nm == "pi29" || nm == "e29") ? 20010 : OFF + 10); for (size_t o = 0; o + 9 < s.size(); o++) { lib.emplace(pack(s, o, 9) * 64 + 9, nm + "@" + std::to_string(o)); lib.emplace(pack(s, o, 8) * 64 + 8, nm + "@" + std::to_string(o)); } }
    std::printf("library: grid entries %zu, total %zu\n", gridn, lib.size());
    long tests = 0, hits = 0, bmflag = 0; double expect = 0;
    for (auto& [P, text] : cand) for (int lit = 0; lit < 2; lit++) {
        if (lit && P[0] != 0) continue;  // literal F only if plaintext starts with F
        for (int cv = 0; cv < 6; cv++) { std::vector<int> k; for (int i = lit; i < 9; i++) { int c = ct[i], p = cv >= 3 ? 28 - P[i] : P[i]; int m = cv % 3; k.push_back((((m == 0 ? c - p : m == 1 ? p - c : c + p)) % N + N) % N); }
            size_t n = k.size(); tests++; expect += (double)lib.size() / 2 / std::pow(29.0, n);
            auto rg = lib.equal_range(pack(k, 0, n) * 64 + n);
            for (auto it = rg.first; it != rg.second; ++it) { hits++; std::printf("HIT %-28s lit %d conv %d key", text.c_str(), lit, cv); for (int x : k) std::printf(" %d", x); std::printf("  -> %s\n", it->second.c_str()); }
            int lc = bm(k); if (lc <= 2) { bmflag++; std::printf("BM  %-28s lit %d conv %d LC %d key", text.c_str(), lit, cv, lc); for (int x : k) std::printf(" %d", x); std::printf("\n"); } } }
    std::printf("tests %ld, library hits %ld (chance expectation %.2f), BM LC<=2 flags %ld\n", tests, hits, expect, bmflag);
}
