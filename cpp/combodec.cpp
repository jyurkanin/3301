// Two-layer key: number stream + repeating keyword (attempts KW1). The solved pages use both kinds of key separately (An End: the totient
// stream; earlier pages: Vigenere keywords DIVINITY, FIRFUMFERENFE). Their sum is flat (passes RK1), is not one of the streams tried, and the
// stream hides the keyword's period from period tests. Key k_i = s[o + i] + sg * K[i mod P], sg = +-1. Streams: 8 number / constant streams;
// keywords: every distinct solved-text word (runes) plus the known Cicada keywords; offsets o < 1000; 8 segment starts; 6 conventions. Stage 1
// (drift/filler DP) top 40 overall to stage 2 (4-gram beam with fillers and echoes). Plant: totient + DIVINITY. Null: the same search with
// each stream shuffled.
#include <atomic>
#include <cstdio>
#include <random>
#include <set>
#include <thread>
#include "e56core.hpp"
using namespace e56;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const int OFF = 1000, KL = NR2 + MARG + 40;
static std::vector<int> runesOf(std::string lat) { std::string m; for (char ch : lat) { if (ch == 'v') m += 'u'; else if (ch == 'k') m += 'c'; else if (ch == 'q') m += "cw"; else if (ch == 'z') m += 's'; else m += ch; } lat = m; std::vector<int> o; size_t i = 0; while (i < lat.size()) { int best = -1, bl = 0; for (int r = 0; r < 29; r++) { int l = std::strlen(LAT[r]); if (l > bl && lat.compare(i, l, LAT[r]) == 0) { best = r; bl = l; } } if (best < 0) { i++; continue; } o.push_back(best); i += bl; } return o; }
int main() { Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    std::vector<Win> wins; std::vector<int> wseg; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); wins.push_back(mkwin(std::vector<int>(C.runes.begin() + a, C.runes.begin() + a + NR2), std::vector<int>(C.word.begin() + a, C.word.begin() + a + NR2))); wseg.push_back(s); }
    std::set<std::vector<int>> kws; { auto PL = stream("lp_plain", 3000); size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::vector<int> cur; for (int i = a; i < b && k < PL.size(); i++) { if (i > a && C.word[i] != C.word[i - 1]) { if (cur.size() >= 2) kws.insert(cur); cur.clear(); } cur.push_back(PL[k++]); } if (cur.size() >= 2) kws.insert(cur); } }
    for (std::string w : {"divinity", "firfumferenfe", "circumference", "cicada", "instar", "emergence", "primes", "sacred", "parable", "wisdom", "koan", "liberprimus", "welcome", "pilgrim", "instruction", "warning"}) kws.insert(runesOf(w));
    std::vector<std::vector<int>> K(kws.begin(), kws.end()); std::vector<std::string> SN = {"totient", "primes", "phi_n", "sigma_n", "prime_cumsum", "fib", "naturals", "pi29"};
    std::vector<std::vector<int>> S; for (auto& n : SN) S.push_back(stream(n, OFF + KL + 10)); std::printf("%zu keywords x 2 signs x %zu streams x %d offsets x %zu windows x 6 conventions\n", K.size(), S.size(), OFF, wins.size()); std::fflush(stdout);
    auto sweep = [&](const std::vector<std::vector<int>>& SS, const std::vector<Win>& W, const std::vector<int>& WS, std::string* desc, std::string* txt) { const int T = 16, TOPK = 40; std::vector<std::vector<std::pair<double, uint64_t>>> top(T); std::atomic<long> nx{0}; long NJ = (long)K.size() * 2 * SS.size();
        std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back([&, t] { auto& tp = top[t]; int ks[KL]; for (long jb; (jb = nx++) < NJ;) { int ki = jb / (2 * SS.size()), sg = (jb / SS.size()) % 2 ? -1 : 1, si = jb % SS.size(); auto& kw = K[ki]; int P = kw.size();
                for (int o = 0; o < OFF; o++) { for (int i = 0; i < KL; i++) ks[i] = ((SS[si][o + i] + sg * kw[i % P]) % 29 + 29) % 29;
                    for (size_t w = 0; w < W.size(); w++) for (int cv = 0; cv < 6; cv++) { double v = stage1(W[w], ks, cv / 2, cv % 2); if ((int)tp.size() < TOPK || v > tp.back().first) { tp.push_back({v, ((uint64_t)jb << 24) | ((uint64_t)o << 8) | (w << 3) | cv}); std::sort(tp.rbegin(), tp.rend()); if ((int)tp.size() > TOPK) tp.pop_back(); } } } } });
        for (auto& x : th) x.join(); std::vector<std::pair<double, uint64_t>> all; for (auto& tp : top) all.insert(all.end(), tp.begin(), tp.end()); std::sort(all.rbegin(), all.rend()); all.resize(std::min<size_t>(TOPK, all.size()));
        double best = -1e9; for (auto& [v, code] : all) { long jb = code >> 24; int o = (code >> 8) & 0xffff, w = (code >> 3) & 31, cv = code & 7; int ki = jb / (2 * SS.size()), sg = (jb / SS.size()) % 2 ? -1 : 1, si = jb % SS.size(); auto& kw = K[ki]; int ks[KL]; for (int i = 0; i < KL; i++) ks[i] = ((SS[si][o + i] + sg * kw[i % kw.size()]) % 29 + 29) % 29;
            std::string t; int nf; double s2 = stage2(W[w], ks, cv / 2, cv % 2, &t, &nf); if (s2 > best) { best = s2; char d[256]; std::snprintf(d, sizeof d, "%s %c %s, offset %d, seg %d, conv %d, stage1 %.3f", SN[si].c_str(), sg > 0 ? '+' : '-', to_lat(kw).c_str(), o, WS[w], cv, v); *desc = d; *txt = t; } } return best; };
    { auto EW = english_words(EN); std::mt19937 rng(5); std::uniform_real_distribution<double> u(0, 1); auto kw = runesOf("divinity"); int o0 = 377, cv = 2; std::vector<int> ks(KL + 100); for (size_t i = 0; i < ks.size(); i++) ks[i] = (S[0][o0 + i] + kw[i % kw.size()]) % 29;
        long j = 0; int prev = -1; std::vector<int> c, wid; for (size_t wi = 31000; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1; for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); wid.push_back(wi); prev = x; } if (i == L) break;
            int x = Ec(pw[i], ks[j], cv / 2, cv % 2); if (x == prev && u(rng) < 0.81) { j++; x = Ec(pw[i], ks[j], cv / 2, cv % 2); } j++; c.push_back(x); wid.push_back(wi); prev = x; } }
        c.resize(NR2); wid.resize(NR2); std::string d, t; double s = sweep(S, {mkwin(c, wid)}, {0}, &d, &t); std::printf("plant (totient + divinity, offset %d, conv %d): %.3f [%s]\n   %.90s\n", o0, cv, s, d.c_str(), t.c_str()); std::fflush(stdout); }
    std::string d, t; double R = sweep(S, wins, wseg, &d, &t); std::printf("real: best %.3f [%s]\n   %.90s\n", R, d.c_str(), t.c_str()); std::fflush(stdout);
    auto SH = S; std::mt19937 rs(8); for (auto& v : SH) std::shuffle(v.begin(), v.end(), rs); double NB = sweep(SH, wins, wseg, &d, &t); std::printf("null (streams shuffled): best %.3f [%s]\n", NB, d.c_str()); }
