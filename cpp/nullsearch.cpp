// Null-aware, collision-rule-aware key-stream search.
//
// Hypothesis (from nullsim/nullfit): plaintext -> stream cipher with a deterministic collision rule (never two equal
// cipher runes in a row) -> about one random null rune inserted in ~38% of words, at a random position, after encryption.
// Nulls do not consume key (nullkey=0) or consume one key value (nullkey=1).
//
// Beam branches per cipher rune c (prev = last REAL cipher rune):
//   normal  p = D(c,k_j)                         j+1
//   skip    p = D(c,k_{j+1}) if E(p,k_j)==prev   j+2
//   literal c==F, p=F                            j
//   null    no plaintext, at most one per word   j (+1 if nullkey)
//
// Modes:
//   validate <streams> <offmax> <nullkey>
//   search <out.jsonl> <streams> <seg_offmax> <page_offmax> <nullkey> [threads]
#include <atomic>
#include <chrono>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;

static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> UNSOLVED = {7, 8, 9, 11, 12, 13, 14, 15};

struct Conv {
    int mode; bool atb;
    int E(int p, int k) const { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % N) + N) % N; }
    int D(int c, int k) const { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % N) + N) % N; return atb ? 28 - p : p; }
    std::string name() const { return std::string(mode == 0 ? "add" : mode == 1 ? "sub" : "beau") + (atb ? "+atbash" : ""); }
};

struct St {
    float sc; int j; int prev; int nreal; uint16_t ctx;  // ctx: last 2 plaintext runes packed (a*N+b); 3rd kept separately
    int8_t c3, c2, c1; int8_t m; bool nullused; int word;
    int parent; int8_t p; char br;
};

constexpr float LOG_REAL = -0.094f;  // log(0.91)
constexpr float LOG_NULL = -2.41f;   // log(0.09)
constexpr float LIT_PEN = 0.7f;

struct Decoded { float score; int nreal, nnull; std::vector<int> pt; std::string br; };

// beam decode of ct[0..n) with word ids wid; width W. If keep_trace, reconstruct plaintext.
static Decoded decode(const int* ct, const int* wid, int n, const int* ks, const Conv& cv, const NGram& lm, int nullkey, int W, bool trace,
                      std::vector<St>& pool) {
    pool.clear();
    std::vector<int> beams, nb;
    pool.push_back({0.f, 0, -1, 0, 0, 0, 0, 0, 0, false, -1, -1, -1, ' '});
    beams.push_back(0);
    for (int i = 0; i < n; i++) {
        int x = ct[i]; nb.clear();
        for (int bi : beams) {
            St s = pool[bi];
            bool newword = s.word != wid[i];
            bool nu = newword ? false : s.nullused;
            auto add = [&](int p, int dj, float pen, char tag, bool isnull) {
                St z = s; z.parent = bi; z.br = tag; z.word = wid[i]; z.nullused = nu;
                if (isnull) { z.sc += LOG_NULL; z.j += nullkey; z.nullused = true; z.p = -1; }
                else {
                    z.sc += LOG_REAL + lm.lp(s.m, s.c3, s.c2, s.c1, p) - pen;
                    z.j += dj; z.prev = x; z.nreal++; z.c3 = s.c2; z.c2 = s.c1; z.c1 = p; if (z.m < 3) z.m++; z.p = p;
                }
                pool.push_back(z); nb.push_back(pool.size() - 1);
            };
            add(cv.D(x, ks[s.j]), 1, 0, '.', false);
            if (s.prev >= 0) { int p2 = cv.D(x, ks[s.j + 1]); if (cv.E(p2, ks[s.j]) == s.prev) add(p2, 2, 0, 's', false); }
            if (x == F) add(F, 0, LIT_PEN, 'L', false);
            if (!nu) add(-1, 0, 0, 'n', true);
        }
        std::sort(nb.begin(), nb.end(), [&](int a, int b) { return pool[a].sc > pool[b].sc; });
        beams.clear();
        for (int id : nb) {
            const St& z = pool[id]; bool dup = false;
            for (int o : beams) { const St& y = pool[o]; if (y.j == z.j && y.c1 == z.c1 && y.c2 == z.c2 && y.prev == z.prev && y.nullused == z.nullused) { dup = true; break; } }
            if (dup) continue;
            beams.push_back(id); if ((int)beams.size() >= W) break;
        }
    }
    const St& best = pool[beams[0]];
    Decoded d{best.sc / n, best.nreal, n - best.nreal, {}, ""};
    if (trace) {
        for (int id = beams[0]; id > 0; id = pool[id].parent) { d.br.push_back(pool[id].br); if (pool[id].p >= 0) d.pt.push_back(pool[id].p); }
        std::reverse(d.pt.begin(), d.pt.end()); std::reverse(d.br.begin(), d.br.end());
    }
    return d;
}

struct Res { float pre, full; int off; Decoded d; };

static Res search_one(const int* ct, const int* wid, int n, const std::vector<int>& ks, int offmax, const Conv& cv, const NGram& lm, int nullkey) {
    std::vector<St> pool; pool.reserve(1 << 16);
    int pn = std::min(n, 48), fn = std::min(n, 300);
    const int K = 12; std::vector<std::pair<float, int>> top;
    for (int o = 0; o < offmax; o++) {
        float s = decode(ct, wid, pn, ks.data() + o, cv, lm, nullkey, 6, false, pool).score;
        if ((int)top.size() < K) { top.push_back({s, o}); std::sort(top.begin(), top.end(), std::greater<>()); }
        else if (s > top.back().first) { top.back() = {s, o}; std::sort(top.begin(), top.end(), std::greater<>()); }
    }
    Res best{top[0].first, -1e9f, top[0].second, {}};
    for (auto& [s, o] : top) {
        Decoded d = decode(ct, wid, fn, ks.data() + o, cv, lm, nullkey, 48, true, pool);
        if (d.score > best.full) best = {s, d.score, o, d};
    }
    return best;
}

static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == c) { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }

int main(int argc, char** argv) {
    std::string mode = argv[1];
    Corpus C(TR);
    auto eng = english(EN, 800000);
    std::vector<int> train(eng.begin(), eng.begin() + 600000);
    NGram lm(mode == "validate" ? train : eng);
    std::vector<Conv> convs; for (int m = 0; m < 3; m++) for (bool a : {false, true}) convs.push_back({m, a});

    if (mode == "validate" || mode == "noise") {
        auto names = split(argv[2], ','); int offmax = std::stoi(argv[3]); int nullkey = std::stoi(argv[4]);
        // English words for planting (test region)
        std::vector<int> test(eng.begin() + 600000, eng.end());
        // crude word segmentation for planted text: random word lengths drawn from 1..8 is wrong; use real words via english() per word is heavy.
        // Instead, re-split test runes into words using lengths sampled from the solved-page distribution.
        std::mt19937 rng(7); std::uniform_real_distribution<double> U(0, 1);
        const double WL[] = {0, .04, .248, .234, .164, .101, .077, .051, .034, .026, .014, .007, .004};
        for (auto& nm : names) {
            auto ks = stream(nm, offmax + 4000);
            for (int ci : {0, 3, 4}) {
                const Conv& cv = convs[ci];
                int off = rng() % offmax, st = rng() % (test.size() - 600);
                std::vector<int> ct, wid, plain; int j = off, prev = -1, w = 0, pos = st;
                while (ct.size() < 420) {
                    double r = U(rng); int L = 1; double acc = 0; for (int l = 1; l <= 12; l++) { acc += WL[l]; if (r < acc) { L = l; break; } }
                    std::vector<int> cw;
                    for (int q = 0; q < L; q++) {
                        int p = test[pos++]; plain.push_back(p);
                        if (p == F && U(rng) < 0.3) { cw.push_back(F); prev = F; continue; }
                        int c = cv.E(p, ks[j]); while (c == prev) { j++; c = cv.E(p, ks[j]); }
                        cw.push_back(c); prev = c; j++;
                    }
                    if (U(rng) < 0.38) { cw.insert(cw.begin() + rng() % (cw.size() + 1), rng() % N); j += nullkey; }
                    for (int c : cw) { ct.push_back(c); wid.push_back(w); }
                    w++;
                }
                if (mode == "noise") for (auto& c : ct) c = rng() % N;  // same word structure, random runes: null score
                auto t0 = std::chrono::steady_clock::now();
                Res r = search_one(ct.data(), wid.data(), ct.size(), ks, offmax, cv, lm, nullkey);
                double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                int acc = 0, n = std::min<int>(250, r.d.pt.size()); for (int i = 0; i < n; i++) acc += r.d.pt[i] == plain[i];
                std::printf("%-14s %-12s planted %6d found %6d  pre %.2f full %.2f  acc %.2f  nulls %d  %.1fs  %s\n", nm.c_str(), cv.name().c_str(), off, r.off,
                            r.pre, r.full, n ? (double)acc / n : 0, r.d.nnull, dt, to_lat(r.d.pt, 60).c_str());
                std::fflush(stdout);
            }
        }
        return 0;
    }

    std::string out = argv[2]; auto names = split(argv[3], ',');
    int seg_off = std::stoi(argv[4]), page_off = std::stoi(argv[5]), nullkey = std::stoi(argv[6]);
    int nth = argc > 7 ? std::stoi(argv[7]) : 14;
    struct Start { std::string kind; int label, a, b, off; };
    std::vector<Start> starts;
    for (int s : UNSOLVED) { auto [a, b] = C.seg_range(s); starts.push_back({"seg", s, a, b, seg_off}); }
    if (page_off > 0) {
        std::map<int, std::pair<int, int>> pages;
        for (int s : UNSOLVED) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { auto it = pages.find(C.page[i]); if (it == pages.end()) pages[C.page[i]] = {i, i}; else it->second.second = i; } }
        for (auto& [pg, ab] : pages) { bool ss = false; for (auto& s : starts) if (s.a == ab.first) ss = true;
            if (ss || ab.second - ab.first < 60) continue; starts.push_back({"page", pg, ab.first, C.seg_range(C.seg[ab.first]).second, page_off}); }
    }
    std::vector<std::vector<int>> streams; int mo = std::max(seg_off, page_off);
    for (auto& nm : names) streams.push_back(stream(nm, mo + 4000));
    struct Job { int si, ci, ni; }; std::vector<Job> jobs;
    for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < (int)starts.size(); si++) for (int ci = 0; ci < 6; ci++) jobs.push_back({si, ci, ni});
    std::fprintf(stderr, "%zu jobs\n", jobs.size());
    FILE* fo = std::fopen(out.c_str(), "w"); std::mutex mu; std::atomic<size_t> nx{0}, dn{0};
    std::vector<std::pair<float, std::string>> all;
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&] {
        for (size_t k; (k = nx++) < jobs.size();) {
            auto& jb = jobs[k]; auto& st = starts[jb.si];
            Res r = search_one(C.runes.data() + st.a, C.word.data() + st.a, st.b - st.a, streams[jb.ni], st.off, convs[jb.ci], lm, nullkey);
            char buf[1024];
            std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"kind\":\"%s\",\"label\":%d,\"start\":%d,\"conv\":\"%s\",\"nullkey\":%d,\"offset\":%d,\"pre\":%.3f,\"full\":%.3f,\"nulls\":%d,\"text\":\"%s\"}",
                          names[jb.ni].c_str(), st.kind.c_str(), st.label, st.a, convs[jb.ci].name().c_str(), nullkey, r.off, r.pre, r.full, r.d.nnull, to_lat(r.d.pt, 80).c_str());
            std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); std::fflush(fo); all.push_back({r.full, buf});
            size_t d = ++dn; if (d % 100 == 0) std::fprintf(stderr, "%zu/%zu %.0fs\n", d, jobs.size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
    };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join();
    std::fclose(fo);
    std::sort(all.begin(), all.end(), [](auto& a, auto& b) { return a.first > b.first; });
    std::printf("TOP 15\n"); for (size_t i = 0; i < 15 && i < all.size(); i++) std::printf("%s\n", all[i].second.c_str());
}
