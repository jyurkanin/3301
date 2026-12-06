// Hypothesis from the within-word lag-5 excess (attempts WL5): inside each word the key repeats with period 5,
// and each word takes fresh key letters from a stream. Rune at position j of word w uses s[base_w + (j mod 5)].
//   rule A: base_w = 5 * (word index since segment start)          (every word consumes 5 key values)
//   rule B: base_w = sum over earlier words of min(len, 5)          (words consume what they use, at most 5)
//   rule C: base_w = sum over earlier words of len, key index j mod 5 only (stream position at word start, then cycle)
// Decrypt with c = p + k, p - k, k - p (and Atbash on p), score with the 4-gram model (first 400 runes of each segment),
// over all offsets <= offmax. A planted test is run first.
//
//   wordkey5 <streams,comma> <offmax> [threads]
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static inline int md(int x) { return ((x % N) + N) % N; }
static inline int dec(int c, int k, int cv) { int p = cv % 3 == 0 ? md(c - k) : cv % 3 == 1 ? md(c + k) : md(k - c); return cv >= 3 ? 28 - p : p; }

// key index for each rune of a word sequence, given rule
static std::vector<int> keyidx(const std::vector<int>& wordlen, int rule) {
    std::vector<int> ki; long base = 0;
    for (int L : wordlen) { for (int j = 0; j < L; j++) ki.push_back(base + j % 5); base += rule == 0 ? 5 : rule == 1 ? std::min(L, 5) : L; }
    return ki;
}
static double score(const NGram& lm, const int* c, const std::vector<int>& ki, const int* ks, int cv, int n, std::string* out = nullptr) {
    double s = 0; int a = 0, b = 0, d = 0, m = 0;
    for (int i = 0; i < n; i++) { int p = dec(c[i], ks[ki[i]], cv); s += lm.lp(m, a, b, d, p); a = b; b = d; d = p; if (m < 3) m++; if (out) *out += LAT[p]; }
    return s / n;
}
static std::vector<std::string> split(const std::string& s) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == ',') { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }
int main(int argc, char** argv) {
    auto names = split(argv[1]); int offmax = std::stoi(argv[2]); int nth = argc > 3 ? std::stoi(argv[3]) : 16; const int L = 400;
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    // planted check: English words, rule A, stream phi_n at offset 4321, conv 0
    { auto EW = english_words(EN, 3000); std::vector<int> wl, p; for (size_t w = 1000; w < EW.size() && p.size() < (size_t)L; w++) { wl.push_back(EW[w].size()); p.insert(p.end(), EW[w].begin(), EW[w].end()); }
      auto ki = keyidx(wl, 0); auto ks = stream("phi_n", 20000 + 5000); std::vector<int> c(L); for (int i = 0; i < L; i++) c[i] = md(p[i] + ks[4321 + ki[i]]);
      double best = -9; int bo = -1; for (int o = 0; o < 20000; o++) { double s = score(lm, c.data(), ki, ks.data() + o, 0, L); if (s > best) { best = s; bo = o; } }
      std::printf("planted: found offset %d (planted 4321) score %.3f\n", bo, best); }
    struct Job { int ni, seg, rule; }; std::vector<Job> jobs; std::vector<int> segs = {7, 8, 9, 11, 12, 13, 14, 15};
    for (int ni = 0; ni < (int)names.size(); ni++) for (int s : segs) for (int r = 0; r < 3; r++) jobs.push_back({ni, s, r});
    std::vector<std::vector<int>> KS; for (auto& nm : names) KS.push_back(stream(nm, offmax + 6 * L));
    std::mutex mu; std::atomic<size_t> nx{0}; std::vector<std::pair<double, std::string>> res;
    auto worker = [&] { for (size_t k; (k = nx++) < jobs.size();) { auto jb = jobs[k]; auto [a, b] = C.seg_range(jb.seg); int n = std::min(L, b - a);
        std::vector<int> wl; for (int i = a; i < a + n; i++) { if (i == a || C.word[i] != C.word[i - 1]) wl.push_back(0); wl.back()++; }
        auto ki = keyidx(wl, jb.rule); double best = -9; int bo = 0, bc = 0;
        for (int o = 0; o < offmax; o++) for (int cv = 0; cv < 6; cv++) { double s = score(lm, C.runes.data() + a, ki, KS[jb.ni].data() + o, cv, n); if (s > best) { best = s; bo = o; bc = cv; } }
        std::string txt; score(lm, C.runes.data() + a, ki, KS[jb.ni].data() + bo, bc, std::min(n, 80), &txt);
        char buf[400]; std::snprintf(buf, sizeof buf, "%.3f %s seg %d rule %c conv %d off %d  %s", best, names[jb.ni].c_str(), jb.seg, 'A' + jb.rule, bc, bo, txt.c_str());
        std::lock_guard<std::mutex> g(mu); res.push_back({best, buf}); } };
    std::vector<std::thread> th; for (int t = 0; t < nth; t++) th.emplace_back(worker); for (auto& t : th) t.join();
    std::sort(res.rbegin(), res.rend()); std::printf("TOP 10 of %zu (English ~ -2.1, hit if > -2.55)\n", res.size()); for (int i = 0; i < 10 && i < (int)res.size(); i++) std::printf("  %s\n", res[i].second.c_str());
}
