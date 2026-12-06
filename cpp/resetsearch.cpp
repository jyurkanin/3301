// Key-reset search: the key stream restarts at the same offset at the start of every unit
// (unit = word, line, clause/sentence, or paragraph). Encryption within a unit: c = E(p, k_j) with the collision rule
// (if c equals the previous cipher rune, use the next key value) and literal F.
// For each offset, decode the first L runes of the first U units of a segment (greedy branch choice), sum log-probs.
// Evidence accumulates over units, so even short units give a strong signal.
//
//   validate <stream> <unit> <offmax>
//   search <out.jsonl> <streams> <units> <offmax> [threads]
#include <atomic>
#include <cstdio>
#include <mutex>
#include <random>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static const std::vector<int> UNSOLVED = {7, 8, 9, 11, 12, 13, 14, 15};

struct Conv { int mode; bool atb;
    int E(int p, int k) const { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % N) + N) % N; }
    int D(int c, int k) const { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % N) + N) % N; return atb ? 28 - p : p; }
    std::string name() const { return std::string(mode == 0 ? "add" : mode == 1 ? "sub" : "beau") + (atb ? "+atbash" : ""); } };

struct Unit { int a, len, prev; };  // start index into ct, length, previous cipher rune (-1 none)

// greedy decode of one unit; context of LM restarts at each unit only if it is a new word (we keep context across units)
static double decode_units(const std::vector<int>& ct, const std::vector<Unit>& U, int L, const int* ks, const Conv& cv, const NGram& lm,
                           std::vector<int>* out = nullptr) {
    double s = 0; int n = 0;
    for (auto& u : U) {
        int j = 0, prev = u.prev, m = 0, a = 0, b = 0, c = 0;
        int len = std::min(u.len, L);
        for (int i = 0; i < len; i++) {
            int x = ct[u.a + i];
            int p = cv.D(x, ks[j]); double v = lm.lp(m, a, b, c, p); int adv = 1;
            if (prev >= 0) { int p2 = cv.D(x, ks[j + 1]); if (cv.E(p2, ks[j]) == prev) { double v2 = lm.lp(m, a, b, c, p2); if (v2 > v) { v = v2; p = p2; adv = 2; } } }
            if (x == F) { double v3 = lm.lp(m, a, b, c, F) - 0.7; if (v3 > v) { v = v3; p = F; adv = 0; } }
            s += v; n++; j += adv; prev = x; a = b; b = c; c = p; if (m < 3) m++;
            if (out) out->push_back(p);
        }
        if (out) out->push_back(-1);
    }
    return s / std::max(1, n);
}

static std::vector<Unit> units_of(const Corpus& C, int seg, const std::string& unit, int maxunits, int minlen) {
    auto [a, b] = C.seg_range(seg);
    const std::vector<int>& id = unit == "word" ? C.word : unit == "line" ? C.line : unit == "clause" ? C.clause : C.para;
    std::vector<Unit> U;
    for (int i = a; i < b && (int)U.size() < maxunits;) {
        int k = i; while (k < b && id[k] == id[i]) k++;
        if (k - i >= minlen) U.push_back({i - a, k - i, i > a ? C.runes[i - 1] : -1});
        i = k;
    }
    return U;
}

static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == c) { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }

struct Params { int maxunits, minlen, L; };
static Params params(const std::string& unit) {
    if (unit == "word") return {60, 3, 8};
    if (unit == "line") return {14, 8, 20};
    if (unit == "clause") return {12, 8, 24};
    return {6, 8, 40};
}

int main(int argc, char** argv) {
    std::string mode = argv[1];
    Corpus C(TR); auto eng = english(EN, 800000);
    std::vector<int> train(eng.begin(), eng.begin() + 600000), test(eng.begin() + 600000, eng.end());
    NGram lm(mode == "validate" ? train : eng);
    std::vector<Conv> convs; for (int m = 0; m < 3; m++) for (bool a : {false, true}) convs.push_back({m, a});

    if (mode == "validate") {
        std::string sname = argv[2], unit = argv[3]; int offmax = std::stoi(argv[4]);
        auto ks = stream(sname, offmax + 4000); std::mt19937 rng(5);
        for (int seg : {11, 13}) for (int ci : {0, 5}) {
            const Conv& cv = convs[ci]; auto P = params(unit);
            // planted: same unit layout as the real segment, plaintext from English test text
            auto U = units_of(C, seg, unit, 100000, 1);
            int off = rng() % offmax, pos = rng() % (test.size() - 20000);
            auto [a, b] = C.seg_range(seg); std::vector<int> ct(b - a);
            int prev = -1;
            for (auto& u : U) { int j = off; for (int i = 0; i < u.len; i++) { int p = test[pos++]; int c = cv.E(p, ks[j]); while (c == prev) { j++; c = cv.E(p, ks[j]); } ct[u.a + i] = c; prev = c; j++; } }
            // rebuild units with planted prev runes
            auto UU = units_of(C, seg, unit, P.maxunits, P.minlen); for (auto& u : UU) u.prev = u.a ? ct[u.a - 1] : -1;
            std::vector<std::pair<double, int>> top;
            for (int o = 0; o < offmax; o++) top.push_back({decode_units(ct, UU, P.L, ks.data() + o, cv, lm), o});
            std::sort(top.begin(), top.end(), std::greater<>());
            std::vector<int> pt; decode_units(ct, UU, P.L, ks.data() + top[0].second, cv, lm, &pt);
            std::string txt; for (int x : pt) { if (txt.size() > 90) break; txt += x < 0 ? "|" : LAT[x]; }
            std::printf("seg %d %-6s %-12s planted %5d found %5d score %.2f (2nd %.2f) units %zu  %s\n", seg, unit.c_str(), cv.name().c_str(), off, top[0].second, top[0].first, top[1].first, UU.size(), txt.c_str());
        }
        return 0;
    }
    std::string out = argv[2]; auto names = split(argv[3], ','); auto unitsl = split(argv[4], ','); int offmax = std::stoi(argv[5]); int nth = argc > 6 ? std::stoi(argv[6]) : 14;
    std::vector<std::vector<int>> streams; for (auto& nm : names) streams.push_back(stream(nm, offmax + 4000));
    struct Job { int ni, si, ci, ui; }; std::vector<Job> jobs;
    for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < (int)UNSOLVED.size(); si++) for (int ci = 0; ci < 6; ci++) for (int ui = 0; ui < (int)unitsl.size(); ui++) jobs.push_back({ni, si, ci, ui});
    std::fprintf(stderr, "%zu jobs\n", jobs.size());
    FILE* fo = std::fopen(out.c_str(), "w"); std::mutex mu; std::atomic<size_t> nx{0};
    std::vector<std::pair<double, std::string>> all;
    auto worker = [&] { for (size_t k; (k = nx++) < jobs.size();) {
        auto& jb = jobs[k]; int seg = UNSOLVED[jb.si]; auto& unit = unitsl[jb.ui]; auto P = params(unit);
        auto [a, b] = C.seg_range(seg); std::vector<int> ct(C.runes.begin() + a, C.runes.begin() + b);
        auto U = units_of(C, seg, unit, P.maxunits, P.minlen);
        double best = -1e9, second = -1e9; int bo = 0;
        for (int o = 0; o < offmax; o++) { double s = decode_units(ct, U, P.L, streams[jb.ni].data() + o, convs[jb.ci], lm); if (s > best) { second = best; best = s; bo = o; } else if (s > second) second = s; }
        std::vector<int> pt; decode_units(ct, U, P.L, streams[jb.ni].data() + bo, convs[jb.ci], lm, &pt);
        std::string txt; for (int x : pt) { if (txt.size() > 80) break; txt += x < 0 ? "|" : LAT[x]; }
        char buf[600]; std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"seg\":%d,\"unit\":\"%s\",\"conv\":\"%s\",\"offset\":%d,\"score\":%.3f,\"second\":%.3f,\"text\":\"%s\"}",
            names[jb.ni].substr(0, 40).c_str(), seg, unit.c_str(), convs[jb.ci].name().c_str(), bo, best, second, txt.c_str());
        std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); all.push_back({best - second, buf}); } };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join(); std::fclose(fo);
    std::sort(all.begin(), all.end(), [](auto& x, auto& y) { return x.first > y.first; });
    std::printf("TOP 10 by margin over 2nd-best offset, of %zu\n", all.size()); for (int i = 0; i < 10 && i < (int)all.size(); i++) std::printf("margin %.3f %s\n", all[i].first, all[i].second.c_str());
}
