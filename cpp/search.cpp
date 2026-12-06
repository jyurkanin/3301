// Collision-rule-aware key-stream search over the unsolved Liber Primus sections.
//
// Model per rune: c = E(p, k_j), E in {add: p+k, sub: p-k, beau: k-p}, optional atbash on p first.
// Collision rule: if E(p, k_j) == previous cipher rune the encryptor (sometimes) uses k_{j+1}.
// Interrupter: plaintext F may be written literally without advancing the key.
//
// Modes:
//   search   <out.jsonl> <streams,comma> <seg_offmax> <page_offmax> [threads]
//   validate <streams,comma> <offmax>      plant English and check the planted offset is recovered
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"

using namespace lp;

static const std::string TRANSCRIPTION = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> ENGLISH = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> UNSOLVED = {7, 8, 9, 11, 12, 13, 14, 15};
constexpr double HIT = -2.55;

struct Conv {
    int mode; bool atb;  // mode 0 add, 1 sub, 2 beau
    inline int E(int p, int k) const {
        if (atb) p = 28 - p;
        int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p;
        return ((c % N) + N) % N;
    }
    inline int D(int c, int k) const {
        int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c;
        p = ((p % N) + N) % N;
        return atb ? 28 - p : p;
    }
    std::string name() const { return std::string(mode == 0 ? "add" : mode == 1 ? "sub" : "beau") + (atb ? "+atbash" : ""); }
};

// greedy decode of the first n runes; returns mean log-prob
static double greedy(const int* ct, int n, const int* ks, const Conv& cv, const NGram& lm, bool literal = true) {
    int j = 0, prev = -1, a = 0, b = 0, c = 0, m = 0; double s = 0;
    for (int i = 0; i < n; i++) {
        int x = ct[i];
        int p = cv.D(x, ks[j]); double v = lm.lp(m, a, b, c, p); int adv = 1;
        if (prev >= 0) {
            int p2 = cv.D(x, ks[j + 1]);
            if (cv.E(p2, ks[j]) == prev) { double v2 = lm.lp(m, a, b, c, p2); if (v2 > v) { v = v2; p = p2; adv = 2; } }
        }
        if (literal && x == F) { double v3 = lm.lp(m, a, b, c, F) - 0.7; if (v3 > v) { v = v3; p = F; adv = 0; } }
        s += v; j += adv; prev = x; a = b; b = c; c = p; if (m < 3) m++;
    }
    return s / n;
}

struct Beam { double sc; int j; std::vector<int> pt; std::string br; };

static Beam beam(const int* ct, int n, const int* ks, const Conv& cv, const NGram& lm, int width = 16, bool literal = true) {
    std::vector<Beam> beams{{0.0, 0, {}, ""}}, nb;
    int prev = -1;
    for (int i = 0; i < n; i++) {
        int x = ct[i]; nb.clear();
        for (auto& bm : beams) {
            int m = std::min<int>(3, bm.pt.size()); int L = bm.pt.size();
            int a = L >= 3 ? bm.pt[L - 3] : 0, b = L >= 2 ? bm.pt[L - 2] : 0, c = L >= 1 ? bm.pt[L - 1] : 0;
            auto push = [&](int p, int adv, double pen, char tag) {
                Beam z{bm.sc + lm.lp(m, a, b, c, p) - pen, bm.j + adv, bm.pt, bm.br};
                z.pt.push_back(p); z.br.push_back(tag); nb.push_back(std::move(z));
            };
            push(cv.D(x, ks[bm.j]), 1, 0, '.');
            if (prev >= 0) { int p2 = cv.D(x, ks[bm.j + 1]); if (cv.E(p2, ks[bm.j]) == prev) push(p2, 2, 0, 's'); }
            if (literal && x == F) push(F, 0, 0.7, 'L');
        }
        std::sort(nb.begin(), nb.end(), [](const Beam& u, const Beam& v) { return u.sc > v.sc; });
        beams.clear();
        std::vector<std::pair<int, int>> seen;
        for (auto& z : nb) {
            int L = z.pt.size(); int key3 = (L >= 3 ? z.pt[L - 3] : 0) * N * N + (L >= 2 ? z.pt[L - 2] : 0) * N + z.pt[L - 1];
            std::pair<int, int> k{z.j, key3};
            if (std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
            seen.push_back(k); beams.push_back(std::move(z));
            if ((int)beams.size() >= width) break;
        }
        prev = x;
    }
    beams[0].sc /= n; return beams[0];
}

struct Result { double pre, beam; int off; Beam b; };

// prefilter all offsets, beam top K
static Result search_one(const int* ct, int n, const std::vector<int>& ks, int offmax, const Conv& cv, const NGram& lm, int K = 10) {
    int pn = std::min(n, 40), bn = std::min(n, 300);
    std::vector<std::pair<double, int>> top;
    for (int o = 0; o < offmax; o++) {
        double s = greedy(ct, pn, ks.data() + o, cv, lm);
        if ((int)top.size() < K) { top.push_back({s, o}); std::sort(top.begin(), top.end(), std::greater<>()); }
        else if (s > top.back().first) { top.back() = {s, o}; std::sort(top.begin(), top.end(), std::greater<>()); }
    }
    Result best{top[0].first, -1e9, top[0].second, {}};
    for (auto& [s, o] : top) {
        Beam b = beam(ct, bn, ks.data() + o, cv, lm);
        if (b.sc > best.beam) best = {s, b.sc, o, b};
    }
    return best;
}

static std::vector<std::string> split(const std::string& s, char d) {
    std::vector<std::string> o; std::string cur;
    for (char c : s) { if (c == d) { o.push_back(cur); cur.clear(); } else cur += c; }
    o.push_back(cur); return o;
}

struct Start { std::string kind; int label, a, b, offmax; };

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: see header\n"; return 1; }
    std::string mode = argv[1];
    Corpus C(TRANSCRIPTION);
    if (std::getenv("LP_REVERSE")) { for (int s = 0; s <= 17; s++) { auto [a, b] = C.seg_range(s); std::reverse(C.runes.begin() + a, C.runes.begin() + b); } std::fprintf(stderr, "segments reversed\n"); }
    auto eng = english(ENGLISH, 800000);
    std::vector<int> train(eng.begin(), eng.begin() + 600000), test(eng.begin() + 600000, eng.end());
    NGram lm(mode == "validate" ? train : eng);
    std::fprintf(stderr, "corpus %zu runes, %d segments; english %zu runes\n", C.runes.size(), C.nseg, eng.size());
    std::vector<Conv> convs;
    for (int m = 0; m < 3; m++) for (bool a : {false, true}) convs.push_back({m, a});

    if (mode == "validate") {
        auto names = split(argv[2], ','); int offmax = std::stoi(argv[3]);
        std::mt19937 rng(42);
        for (auto& nm : names) {
            auto ks = stream(nm, offmax + 2000);
            for (auto& cv : convs) {
                int off = rng() % offmax, st = rng() % (test.size() - 400);
                std::vector<int> ct; int j = off, prev = -1;
                for (int i = 0; i < 400; i++) {
                    int p = test[st + i];
                    if (p == F && rng() % 10 < 3) { ct.push_back(F); prev = F; continue; }
                    int c = cv.E(p, ks[j]);
                    if (prev >= 0 && c == prev && rng() % 10 < 8) { j++; c = cv.E(p, ks[j]); }
                    ct.push_back(c); prev = c; j++;
                }
                auto t0 = std::chrono::steady_clock::now();
                Result r = search_one(ct.data(), ct.size(), ks, offmax, cv, lm);
                double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                int acc = 0; for (int i = 0; i < 300; i++) acc += r.b.pt[i] == test[st + i];
                std::printf("%-16s %-12s planted %6d found %6d  beam %.2f  acc %.3f  %.2fs  %s\n", nm.c_str(), cv.name().c_str(), off, r.off,
                            r.beam, acc / 300.0, dt, to_lat(r.b.pt, 50).c_str());
            }
        }
        return 0;
    }

    // search
    std::string out = argv[2]; auto names = split(argv[3], ',');
    int seg_off = std::stoi(argv[4]), page_off = std::stoi(argv[5]);
    int nthreads = argc > 6 ? std::stoi(argv[6]) : std::max(1u, std::thread::hardware_concurrency() - 1);
    std::vector<Start> starts;
    for (int s : UNSOLVED) { auto [a, b] = C.seg_range(s); starts.push_back({"seg", s, a, b, seg_off}); }
    if (page_off > 0) {
        std::map<int, std::pair<int, int>> pages;
        for (int s : UNSOLVED) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { auto it = pages.find(C.page[i]); if (it == pages.end()) pages[C.page[i]] = {i, i}; else it->second.second = i; } }
        for (auto& [pg, ab] : pages) {
            bool segstart = false; for (auto& s : starts) if (s.a == ab.first) segstart = true;
            if (segstart || ab.second - ab.first < 60) continue;
            starts.push_back({"page", pg, ab.first, C.seg_range(C.seg[ab.first]).second, page_off});
        }
    }
    struct Job { int si, ci, ni; };
    std::vector<Job> jobs;
    std::vector<std::vector<int>> streams;
    int maxoff = std::max(seg_off, page_off);
    for (auto& nm : names) { streams.push_back(stream(nm, maxoff + 3 * 3400 + 100)); std::fprintf(stderr, "stream %s ready\n", nm.c_str()); }
    for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < (int)starts.size(); si++) for (int ci = 0; ci < (int)convs.size(); ci++) jobs.push_back({si, ci, ni});
    std::fprintf(stderr, "%zu jobs, %zu starts, %d threads\n", jobs.size(), starts.size(), nthreads);
    FILE* fo = std::fopen(out.c_str(), "w");
    std::mutex mu; std::atomic<size_t> next{0}, done{0};
    std::vector<std::pair<double, std::string>> best;
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&] {
        for (size_t k; (k = next++) < jobs.size();) {
            auto& jb = jobs[k]; auto& st = starts[jb.si]; auto& cv = convs[jb.ci];
            Result r = search_one(C.runes.data() + st.a, st.b - st.a, streams[jb.ni], st.offmax, cv, lm);
            char buf[1024];
            std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"kind\":\"%s\",\"label\":%d,\"start\":%d,\"conv\":\"%s\",\"offset\":%d,\"prefilter\":%.3f,\"beam\":%.3f,\"hit\":%s,\"skips\":%d,\"lits\":%d,\"text\":\"%s\"}",
                          names[jb.ni].c_str(), st.kind.c_str(), st.label, st.a, cv.name().c_str(), r.off, r.pre, r.beam, r.beam > HIT ? "true" : "false",
                          (int)std::count(r.b.br.begin(), r.b.br.end(), 's'), (int)std::count(r.b.br.begin(), r.b.br.end(), 'L'), to_lat(r.b.pt, 80).c_str());
            std::lock_guard<std::mutex> g(mu);
            std::fprintf(fo, "%s\n", buf); std::fflush(fo);
            best.push_back({r.beam, buf});
            if (r.beam > HIT) std::printf("HIT %s\n", buf);
            size_t d = ++done;
            if (d % 200 == 0) std::fprintf(stderr, "%zu/%zu %.0fs\n", d, jobs.size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
    };
    std::vector<std::thread> th; for (int i = 0; i < nthreads; i++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    std::fclose(fo);
    std::sort(best.begin(), best.end(), [](auto& a, auto& b) { return a.first > b.first; });
    std::printf("TOP 10 (of %zu)\n", best.size());
    for (size_t i = 0; i < 10 && i < best.size(); i++) std::printf("%s\n", best[i].second.c_str());
    return 0;
}
