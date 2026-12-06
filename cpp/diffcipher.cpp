// Difference cipher: c_i = c_{i-1} + 1 + E(p_i, k_i) mod 28 -> step never 0, uniform over 1..28 (the doublet signature).
// Decrypt: x_i = (c_i - c_{i-1} - 1) mod 29 in 0..27; p = D(x, k) mod 28, p==0 ambiguous with 28 (F/EA) -> best of both.
// Doublets (step 0) are treated as literal/no-op: skipped without consuming key.
// Search: streams x 6 conventions x offsets, each unsolved segment, prefilter 60 runes, rescore top on 300.
//   validate <stream>   |   search <out> <streams> <offmax> [threads]
#include <atomic>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> US = {7, 8, 9, 11, 12, 13, 14, 15};
static inline int m28(int x) { return ((x % 28) + 28) % 28; }
// conv: 0 x=p+k, 1 x=p-k, 2 x=k-p ; atbash on p for conv>=3
static inline int Dec(int x, int k, int cv) { int m = cv % 3; int p = m == 0 ? m28(x - k) : m == 1 ? m28(x + k) : m28(k - x); return p; }
static inline int Enc(int p, int k, int cv) { int m = cv % 3; return m == 0 ? m28(p + k) : m == 1 ? m28(p - k) : m28(k - p); }
static double score(const int* c, int prev, int n, const int* ks, int cv, const NGram& lm, std::string* out = nullptr) {
    double s = 0; int cnt = 0, j = 0, m = 0, a = 0, b = 0, d = 0;
    for (int i = 0; i < n; i++) { int step = ((c[i] - prev) % N + N) % N; prev = c[i]; if (step == 0) { if (out) *out += "_"; continue; }
        int x = step - 1, p0 = Dec(x, ks[j], cv); j++;
        int best = -1; double bv = -1e9; for (int p : {p0, p0 == 0 ? 28 : -1}) { if (p < 0) continue; int pp = cv >= 3 ? 28 - p : p; double v = lm.lp(m, a, b, d, pp); if (v > bv) { bv = v; best = pp; } }
        s += bv; cnt++; a = b; b = d; d = best; if (m < 3) m++; if (out) *out += LAT[best]; }
    return s / std::max(1, cnt); }
static std::vector<std::string> split(const std::string& s) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == ',') { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }
int main(int argc, char** argv) {
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); std::string mode = argv[1];
    if (mode == "validate") { auto ks = stream(argv[2], 30000); std::mt19937 rng(4);
        for (int cv : {0, 4}) { int off = rng() % 20000; size_t st = rng() % 500000; std::vector<int> c; int prev = 7, j = off;
            for (int i = 0; i < 300; i++) { int p = eng[st + i]; int pp = cv >= 3 ? 28 - p : p; int x = Enc(pp % 28, ks[j++], cv); prev = (prev + 1 + x) % N; c.push_back(prev); }
            double best = -1e9, sec = -1e9; int bo = 0; for (int o = 0; o < 20000; o++) { double s = score(c.data(), 7, 60, ks.data() + o, cv, lm); if (s > best) { sec = best; best = s; bo = o; } else if (s > sec) sec = s; }
            std::string t; double full = score(c.data(), 7, 300, ks.data() + bo, cv, lm, &t);
            std::printf("conv %d planted %d found %d pre %.2f (2nd %.2f) full %.2f %s\n", cv, off, bo, best, sec, full, t.substr(0, 60).c_str()); }
        return 0; }
    std::string out = argv[2]; auto names = split(argv[3]); int offmax = std::stoi(argv[4]); int nth = argc > 5 ? std::stoi(argv[5]) : 14;
    std::vector<std::vector<int>> S; for (auto& nm : names) S.push_back(stream(nm, (nm == "pi29" || nm == "e29") ? 20000 + 400 : offmax + 400));
    struct Job { int ni, si, cv; }; std::vector<Job> jobs; for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < 8; si++) for (int cv = 0; cv < 6; cv++) jobs.push_back({ni, si, cv});
    std::mutex mu; std::atomic<size_t> nx{0}; std::vector<std::pair<double, std::string>> res; FILE* fo = std::fopen(out.c_str(), "w");
    auto worker = [&] { for (size_t q; (q = nx++) < jobs.size();) { auto& jb = jobs[q]; auto [a, b] = C.seg_range(US[jb.si]); const int* c = C.runes.data() + a + 1; int prev = C.runes[a];
        int lim = std::min<int>(offmax, S[jb.ni].size() - 400); std::vector<std::pair<double, int>> top;
        for (int o = 0; o < lim; o++) { double s = score(c, prev, 60, S[jb.ni].data() + o, jb.cv, lm); if (top.size() < 20 || s > top.back().first) { top.push_back({s, o}); std::sort(top.rbegin(), top.rend()); if (top.size() > 20) top.pop_back(); } }
        double bf = -1e9; int bo = 0; std::string bt; for (auto [s, o] : top) { std::string t; double f = score(c, prev, std::min(300, b - a - 1), S[jb.ni].data() + o, jb.cv, lm, &t); if (f > bf) { bf = f; bo = o; bt = t; } }
        char buf[500]; std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"seg\":%d,\"conv\":%d,\"offset\":%d,\"pre\":%.3f,\"full\":%.3f,\"text\":\"%s\"}", names[jb.ni].c_str(), US[jb.si], jb.cv, bo, top[0].first, bf, bt.substr(0, 70).c_str());
        std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); res.push_back({bf, buf}); } };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join(); std::fclose(fo);
    std::sort(res.rbegin(), res.rend()); std::printf("jobs %zu; HITs (full > -2.55): %ld\n", res.size(), std::count_if(res.begin(), res.end(), [](auto& r) { return r.first > -2.55; }));
    for (int i = 0; i < 5; i++) std::printf("%s\n", res[i].second.c_str());
}
