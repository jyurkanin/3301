// The 256-byte block as a book cipher (attempts BB1). Bytes are 0-255 and an unsolved page holds about 235-275 runes, so each byte can
// name a position. Sources: every page of the book (cipher runes), every segment, the solved plaintext (runes), the whole LP from its start,
// each unsolved page's words. Index modes: byte = rune position; byte mod source length; running sum of bytes mod length; byte = word index
// (take the word's first rune, or its last rune); byte +/- 1 (1-based). Block forward and reversed. Read the 256 chosen runes; score by
// 4-gram mean (English ~ -2.2, random ~ -3.6). Null: 400 random byte arrays through the same search, best of all sources and modes.
#include <algorithm>
#include <cstdio>
#include <map>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
int main(int argc, char** argv) {
    std::string s = argv[1]; std::vector<int> blk; { size_t p = s.find(':') + 1; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); blk.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    auto ng = [&](const std::vector<int>& p) { double t = 0; int A = 0, B = 0, D = 0, m = 0; for (int x : p) { t += lm.lp(m, A, B, D, x); A = B; B = D; D = x; if (m < 3) m++; } return t / p.size(); };
    struct Src { std::string n; std::vector<int> r; std::vector<std::vector<int>> w; };
    std::vector<Src> S; auto mk = [&](std::string n, int a, int b) { Src x{n, {}, {}}; for (int i = a; i < b; i++) { x.r.push_back(C.runes[i]); if (i == a || C.word[i] != C.word[i - 1]) x.w.push_back({}); x.w.back().push_back(C.runes[i]); } S.push_back(x); };
    { std::map<int, std::pair<int, int>> pg; for (int i = 0; i < (int)C.runes.size(); i++) { auto& q = pg[C.page[i]]; if (!q.second) q.first = i; q.second = i + 1; } for (auto& [p, ab] : pg) mk("page " + std::to_string(p), ab.first, ab.second); }
    for (int sg = 0; sg < C.nseg; sg++) { auto [a, b] = C.seg_range(sg); if (b > a) mk("segment " + std::to_string(sg), a, b); }
    mk("whole book", 0, C.runes.size());
    { auto pl = stream("lp_plain", 2977); Src x{"solved plaintext", pl, {}}; S.push_back(x); }
    auto run = [&](const std::vector<int>& b, std::string* desc) { double best = -1e9; std::vector<int> bestp;
        for (int rv = 0; rv < 2; rv++) { std::vector<int> v = b; if (rv) std::reverse(v.begin(), v.end());
            for (auto& src : S) { int L = src.r.size(), W = src.w.size(); if (L < 50) continue;
                for (int mode = 0; mode < 7; mode++) { std::vector<int> p; long cum = 0; bool ok = true;
                    for (int x : v) { long idx;
                        switch (mode) { case 0: idx = x; if (idx >= L) { ok = false; } break; case 1: idx = x - 1; if (idx < 0 || idx >= L) ok = false; break; case 2: idx = x % L; break;
                            case 3: cum += x; idx = cum % L; break; case 4: idx = x; if (idx >= W) ok = false; break; case 5: idx = x; if (idx >= W) ok = false; break; default: idx = x - 1; if (idx < 0 || idx >= W) ok = false; }
                        if (!ok) break; p.push_back(mode == 4 || mode == 6 ? src.w[idx].front() : mode == 5 ? src.w[idx].back() : src.r[idx]); }
                    if (!ok || p.size() < 200) continue; double sc = ng(p); if (sc > best) { best = sc; bestp = p; if (desc) { static const char* MN[7] = {"rune at byte", "rune at byte-1", "rune at byte mod L", "rune at running sum", "first rune of word byte", "last rune of word byte", "first rune of word byte-1"};
                        *desc = src.n + ", " + MN[mode] + (rv ? ", block reversed" : ""); std::string t; for (int i = 0; i < 80 && i < (int)p.size(); i++) t += LAT[p[i]]; *desc += "\n   " + t; } } } } }
        return best; };
    std::string d; double real = run(blk, &d); std::printf("block: best %.3f [%s]\n", real, d.c_str());
    std::mt19937 rng(256); std::vector<double> nv; for (int k = 0; k < 400; k++) { std::vector<int> b(256); for (auto& x : b) x = rng() % 256; nv.push_back(run(b, nullptr)); }
    std::sort(nv.begin(), nv.end()); int ge = 0; for (double x : nv) ge += x >= real; std::printf("null (400 random blocks): median %.3f, 99th %.3f, max %.3f; p %.3f\n", nv[200], nv[395], nv.back(), (ge + 1.0) / 401);
    // control: a plant, English runes hidden as positions in page 0's runes
    { auto& src = S[20]; std::vector<int> b; std::vector<int> pt(eng.begin() + 5000, eng.begin() + 5256); for (int x : pt) { std::vector<int> pos; for (int i = 0; i < 256 && i < (int)src.r.size(); i++) if (src.r[i] == x) pos.push_back(i); b.push_back(pos.empty() ? 0 : pos[rng() % pos.size()]); }
        std::string pd; double ps = run(b, &pd); std::printf("plant (English as positions in %s): best %.3f [%s]\n", src.n.c_str(), ps, pd.c_str()); }
}
