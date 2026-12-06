// Difference cipher, mod 29 with collision rule: step_i = c_i - c_{i-1} = E(p_i, k_j); if the step would be 0, advance
// key (leaky). Decrypt greedily with the skip branch (as in resetsearch). Same search harness as diffcipher.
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
struct Conv { int mode; bool atb;
    int E(int p, int k) const { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % N) + N) % N; }
    int D(int c, int k) const { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % N) + N) % N; return atb ? 28 - p : p; } };
static double score(const int* c, int prev, int n, const int* ks, const Conv& cv, const NGram& lm, std::string* out = nullptr) {
    double s = 0; int j = 0, m = 0, a = 0, b = 0, d = 0;
    for (int i = 0; i < n; i++) { int x = ((c[i] - prev) % N + N) % N; prev = c[i];
        int p = cv.D(x, ks[j]); double v = lm.lp(m, a, b, d, p); int adv = 1;
        if (x != 0) { int p2 = cv.D(x, ks[j + 1]); if (cv.E(p2, ks[j]) == 0) { double v2 = lm.lp(m, a, b, d, p2); if (v2 > v) { v = v2; p = p2; adv = 2; } } }
        s += v; j += adv; a = b; b = d; d = p; if (m < 3) m++; if (out) *out += LAT[p]; }
    return s / n; }
static std::vector<std::string> split(const std::string& s) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == ',') { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }
int main(int argc, char** argv) {
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng); std::string mode = argv[1];
    std::vector<Conv> cvs; for (int m = 0; m < 3; m++) for (bool a : {false, true}) cvs.push_back({m, a});
    if (mode == "validate") { auto ks = stream(argv[2], 30000); std::mt19937 rng(4); std::uniform_real_distribution<double> U(0, 1);
        for (int ci : {0, 5}) { auto& cv = cvs[ci]; int off = rng() % 20000; size_t st = rng() % 500000; std::vector<int> c; int prev = 7, j = off;
            for (int i = 0; i < 300; i++) { int p = eng[st + i]; int x = cv.E(p, ks[j]); if (x == 0 && U(rng) < 0.8) { j++; x = cv.E(p, ks[j]); } j++; prev = (prev + x) % N; c.push_back(prev); }
            double best = -1e9, sec = -1e9; int bo = 0; for (int o = 0; o < 20000; o++) { double s = score(c.data(), 7, 60, ks.data() + o, cv, lm); if (s > best) { sec = best; best = s; bo = o; } else if (s > sec) sec = s; }
            std::string t; double f = score(c.data(), 7, 300, ks.data() + bo, cv, lm, &t); std::printf("conv %d planted %d found %d pre %.2f (2nd %.2f) full %.2f %s\n", ci, off, bo, best, sec, f, t.substr(0, 60).c_str()); }
        return 0; }
    std::string out = argv[2]; auto names = split(argv[3]); int offmax = std::stoi(argv[4]); int nth = argc > 5 ? std::stoi(argv[5]) : 14;
    std::vector<std::vector<int>> S; for (auto& nm : names) S.push_back(stream(nm, (nm == "pi29" || nm == "e29") ? 20400 : offmax + 400));
    struct Job { int ni, si, cv; }; std::vector<Job> jobs; for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < 8; si++) for (int cv = 0; cv < 6; cv++) jobs.push_back({ni, si, cv});
    std::mutex mu; std::atomic<size_t> nx{0}; std::vector<std::pair<double, std::string>> res; FILE* fo = std::fopen(out.c_str(), "w");
    auto worker = [&] { for (size_t q; (q = nx++) < jobs.size();) { auto& jb = jobs[q]; auto [a, b] = C.seg_range(US[jb.si]); const int* c = C.runes.data() + a + 1; int prev = C.runes[a];
        int lim = std::min<int>(offmax, S[jb.ni].size() - 400); std::vector<std::pair<double, int>> top;
        for (int o = 0; o < lim; o++) { double s = score(c, prev, 60, S[jb.ni].data() + o, cvs[jb.cv], lm); if (top.size() < 20 || s > top.back().first) { top.push_back({s, o}); std::sort(top.rbegin(), top.rend()); if (top.size() > 20) top.pop_back(); } }
        double bf = -1e9; int bo = 0; std::string bt; for (auto [s, o] : top) { std::string t; double f = score(c, prev, std::min(300, b - a - 1), S[jb.ni].data() + o, cvs[jb.cv], lm, &t); if (f > bf) { bf = f; bo = o; bt = t; } }
        char buf[500]; std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"seg\":%d,\"conv\":%d,\"offset\":%d,\"pre\":%.3f,\"full\":%.3f,\"text\":\"%s\"}", names[jb.ni].c_str(), US[jb.si], jb.cv, bo, top[0].first, bf, bt.substr(0, 70).c_str());
        std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); res.push_back({bf, buf}); } };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join(); std::fclose(fo);
    std::sort(res.rbegin(), res.rend()); std::printf("jobs %zu; HITs (full > -2.55): %ld\n", res.size(), std::count_if(res.begin(), res.end(), [](auto& r) { return r.first > -2.55; }));
    for (int i = 0; i < 3; i++) std::printf("%s\n", res[i].second.c_str());
}
