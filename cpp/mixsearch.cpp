// Secret alphabet BEFORE the key: c = sigma(p) (+|-) k, or c = k - sigma(p), sigma an unknown permutation.
// With the right stream/offset, y = c -/+ k = sigma(p) is a monoalphabetic image of English: uneven unigram counts.
// Collision skips are checkable without sigma: skip consistent iff (y' + k_j) == prev, with y' = c - k_{j+1} (add case).
// Score: beam over skip ambiguities, sequential Dirichlet predictive log-lik of y (alpha 0.5) minus uniform, per rune.
//
//   validate <stream> <offmax>
//   search <out.jsonl> <streams> <offmax> [threads]
#include <atomic>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> UNSOLVED = {7, 8, 9, 11, 12, 13, 14, 15};

// conv 0: c = y + k ; 1: c = y - k ; 2: c = k - y   (y = sigma(p))
static inline int Y(int conv, int c, int k) { int y = conv == 0 ? c - k : conv == 1 ? c + k : k - c; return ((y % N) + N) % N; }
static inline int Cf(int conv, int y, int k) { int c = conv == 0 ? y + k : conv == 1 ? y - k : k - y; return ((c % N) + N) % N; }

static float LG[4096];  // log(x + 0.5) table
struct Beam { float sc; int j; uint16_t cnt[N]; int n; };
// MIX_FB=W: filler-aware beam of width W (attempts M1F): a cipher rune may be a filler (prior 0.0909, uniform, != previous rune) that neither
// updates the counts nor consumes key; non-filler steps pay log(1 - 0.0909).
static const int FBW = getenv("MIX_FB") ? atoi(getenv("MIX_FB")) : 0;

static double score(const int* ct, int n, const int* ks, int conv, int W = 4) { if (FBW) W = FBW; const float LPF = std::log(0.0909f), LPN = FBW ? std::log(1 - 0.0909f) : 0.f;
    std::vector<Beam> beams(1), nb; beams[0].sc = 0; beams[0].j = 0; beams[0].n = 0; std::fill(beams[0].cnt, beams[0].cnt + N, 0);
    const float LU = std::log(1.0f / N);
    for (int i = 0; i < n; i++) {
        nb.clear(); int prev = i ? ct[i - 1] : -1;
        for (auto& b : beams) {
            auto push = [&](int y, int adv) {
                Beam z = b; float lp = LG[z.cnt[y]] - std::log(z.n + 0.5f * N);
                z.sc += lp - LU + LPN; z.cnt[y]++; z.n++; z.j += adv; nb.push_back(z);
            };
            push(Y(conv, ct[i], ks[b.j]), 1);
            if (prev >= 0) { int y2 = Y(conv, ct[i], ks[b.j + 1]); if (Cf(conv, y2, ks[b.j]) == prev) push(y2, 2); }
            if (FBW && i && ct[i] != prev) { Beam z = b; z.sc += LPF + std::log(1.0f / (N - 1)) - LU; nb.push_back(z); }
        }
        if ((int)nb.size() > W) { std::partial_sort(nb.begin(), nb.begin() + W, nb.end(), [](const Beam& a, const Beam& b) { return a.sc > b.sc; }); nb.resize(W); }
        beams.swap(nb);
    }
    float best = -1e9; for (auto& b : beams) best = std::max(best, b.sc);
    return best / n;
}

static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == c) { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }

int main(int argc, char** argv) {
    for (int i = 0; i < 4096; i++) LG[i] = std::log(i + 0.5f);
    std::string mode = argv[1]; Corpus C(TR);
    const int L = getenv("MIX_L") ? atoi(getenv("MIX_L")) : 400;
    if (mode == "check") {  // check <stream> <seg> <conv> <offset> <streamlen>: gain at this offset with window L vs 3000 random offsets
        int seg = std::stoi(argv[3]), conv = std::stoi(argv[4]), off = std::stoi(argv[5]), slen = std::stoi(argv[6]);
        auto ks = stream(argv[2], slen); auto [a, b] = C.seg_range(seg); int n = std::min(L, b - a);
        double s0 = score(C.runes.data() + a, n, ks.data() + off, conv);
        std::mt19937 rng(1); std::vector<double> v; for (int t = 0; t < 3000; t++) v.push_back(score(C.runes.data() + a, n, ks.data() + rng() % (slen - 2 * n - 10), conv));
        double m = 0, sd = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) sd += (x - m) * (x - m); sd = std::sqrt(sd / v.size()); int ge = 0; for (double x : v) ge += x >= s0;
        std::printf("L %d (%d runes): gain %.4f vs random offsets mean %.4f sd %.4f -> z %.2f, %d of 3000 random offsets score higher\n", L, n, s0, m, sd, (s0 - m) / sd, ge); return 0;
    }
    if (mode == "validate") {
        auto eng = english(EN, 800000); std::mt19937 rng(9);
        int offmax = std::stoi(argv[3]); auto ks = stream(argv[2], offmax + 2000);
        for (int t = 0; t < 4; t++) {
            int conv = t % 3; std::vector<int> sig(N); for (int i = 0; i < N; i++) sig[i] = i; std::shuffle(sig.begin(), sig.end(), rng);
            int off = rng() % offmax, st = rng() % (eng.size() - L);
            std::vector<int> ct; int j = off, prev = -1;
            // MIX_FILL=1: E56-rate fillers (~1 rune in 11, random, not consuming key); MIX_FILL=2: the same but consuming a key value (attempts M1P)
            const int FILLM = getenv("MIX_FILL") ? atoi(getenv("MIX_FILL")) : 0; std::uniform_real_distribution<double> uf(0, 1);
            for (int i = 0; (int)ct.size() < L; i++) { if (FILLM && uf(rng) < 0.0909) { int x; do x = rng() % N; while (x == prev); ct.push_back(x); prev = x; if (FILLM == 2) j++; if ((int)ct.size() >= L) break; }
                int y = sig[eng[st + i]]; int c = Cf(conv, y, ks[j]); while (c == prev) { j++; c = Cf(conv, y, ks[j]); } ct.push_back(c); prev = c; j++; }
            std::vector<std::pair<double, int>> sc; for (int o = 0; o < offmax; o++) sc.push_back({score(ct.data(), L, ks.data() + o, conv), o});
            std::sort(sc.begin(), sc.end(), std::greater<>());
            std::printf("conv %d planted %5d found %5d gain %.3f (2nd %.3f, median %.3f)\n", conv, off, sc[0].second, sc[0].first, sc[1].first, sc[sc.size() / 2].first);
        }
        return 0;
    }
    std::string out = argv[2]; auto names = split(argv[3], ','); int offmax = std::stoi(argv[4]); int nth = argc > 5 ? std::stoi(argv[5]) : 14;
    std::vector<std::vector<int>> streams; for (auto& nm : names) streams.push_back(stream(nm, offmax + 2000));
    struct Job { int ni, si, conv; }; std::vector<Job> jobs;
    for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < 8; si++) for (int c = 0; c < 3; c++) jobs.push_back({ni, si, c});
    FILE* fo = std::fopen(out.c_str(), "w"); std::mutex mu; std::atomic<size_t> nx{0}; std::vector<std::pair<double, std::string>> all;
    auto worker = [&] { for (size_t k; (k = nx++) < jobs.size();) {
        auto& jb = jobs[k]; auto [a, b] = C.seg_range(UNSOLVED[jb.si]); int n = std::min(L, b - a);
        double best = -1e9, second = -1e9; int bo = 0; double sum = 0, sum2 = 0;
        bool selfkey = names[jb.ni].rfind("lp_text", 0) == 0;
        for (int o = 0; o < offmax; o++) { if (selfkey) { int om = o % (int)C.runes.size(); if (om > a - 2 * L && om < b) continue; } double s = score(C.runes.data() + a, n, streams[jb.ni].data() + o, jb.conv); sum += s; sum2 += s * s;
            if (s > best) { second = best; best = s; bo = o; } else if (s > second) second = s; }
        double m = sum / offmax, sd = std::sqrt(sum2 / offmax - m * m);
        char buf[400]; std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"seg\":%d,\"conv\":%d,\"offset\":%d,\"gain\":%.4f,\"second\":%.4f,\"mean\":%.4f,\"sd\":%.4f,\"z\":%.2f}",
            names[jb.ni].c_str(), UNSOLVED[jb.si], jb.conv, bo, best, second, m, sd, (best - m) / sd);
        std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); all.push_back({(best - m) / sd, buf}); } };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join(); std::fclose(fo);
    std::sort(all.begin(), all.end(), [](auto& x, auto& y) { return x.first > y.first; });
    std::printf("TOP 8 by z of best offset vs all offsets (%zu jobs)\n", all.size()); for (int i = 0; i < 8 && i < (int)all.size(); i++) std::printf("%s\n", all[i].second.c_str());
}
