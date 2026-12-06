// Transposition-before-encryption search.
// Hypothesis: plaintext is cut into blocks of B = s*s runes, each block written into an s x s grid in row order and
// read out along a spiral (or the reverse), then encrypted with a key stream under the collision rule.
// Decoding: for each offset, decode the first NB blocks with the stream (enumerating collision-skip ambiguities, capped),
// undo the block permutation, score with the 4-gram model. Top candidates are decoded for longer and reported.
//
//   validate <stream> <offmax>
//   search <out.jsonl> <streams> <offmax> [threads]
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

// spiral of an s x s grid: clockwise, starting at the centre (as on page 30) -> sequence of cell indices (row*s+col)
static std::vector<int> spiral_centre(int s) {
    std::vector<int> out; int r = (s - 1) / 2, c = (s - 1) / 2; out.push_back(r * s + c);
    int dr[4] = {0, 1, 0, -1}, dc[4] = {1, 0, -1, 0}; int d = 0, len = 1;
    while ((int)out.size() < s * s) {
        for (int rep = 0; rep < 2 && (int)out.size() < s * s; rep++) {
            for (int i = 0; i < len && (int)out.size() < s * s; i++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < s && c >= 0 && c < s) out.push_back(r * s + c); }
            d = (d + 1) % 4;
        }
        len++;
    }
    return out;
}
static std::vector<int> spiral_corner(int s) {  // clockwise from top-left, inward
    std::vector<int> out; int t = 0, b = s - 1, l = 0, r = s - 1;
    while (t <= b && l <= r) {
        for (int c = l; c <= r; c++) out.push_back(t * s + c); t++;
        for (int rr = t; rr <= b; rr++) out.push_back(rr * s + r); r--;
        if (t <= b) { for (int c = r; c >= l; c--) out.push_back(b * s + c); b--; }
        if (l <= r) { for (int rr = b; rr >= t; rr--) out.push_back(rr * s + l); l++; }
    }
    return out;
}

struct Perm { std::string name; std::vector<int> ord; };  // cipher-order position i holds plaintext block position ord[i]

static std::vector<Perm> perms() {
    std::vector<Perm> P;
    for (int s : {3, 4, 5}) {
        auto a = spiral_centre(s), b = spiral_corner(s);
        std::vector<int> col; for (int c = 0; c < s; c++) for (int r = 0; r < s; r++) col.push_back(r * s + c);
        auto inv = [](const std::vector<int>& v) { std::vector<int> o(v.size()); for (size_t i = 0; i < v.size(); i++) o[v[i]] = i; return o; };
        auto rev = [](std::vector<int> v) { std::reverse(v.begin(), v.end()); return v; };
        std::string S = std::to_string(s);
        P.push_back({"spiral_centre" + S, a}); P.push_back({"spiral_centre_inv" + S, inv(a)});
        P.push_back({"spiral_centre_rev" + S, rev(a)}); P.push_back({"spiral_corner" + S, b});
        P.push_back({"spiral_corner_inv" + S, inv(b)}); P.push_back({"columns" + S, col});
    }
    return P;
}

// decode n runes (n multiple of B) with stream from offset; enumerate up to CAP skip paths; return best unpermuted score
static double score_paths(const int* ct, int n, const int* ks, const Conv& cv, const Perm& pm, const NGram& lm, std::vector<int>* best_pt = nullptr) {
    const int CAP = 16; int B = pm.ord.size();
    struct Path { int j; std::vector<int> pt; };
    std::vector<Path> paths{{0, {}}};
    auto unperm_score = [&](const std::vector<int>& pt, int len, std::vector<int>* out) {
        std::vector<int> pl(len);
        for (int blk = 0; blk + B <= len; blk += B) for (int i = 0; i < B; i++) pl[blk + pm.ord[i]] = pt[blk + i];
        double s = 0; int m = 0, a = 0, b = 0, c = 0;
        for (int i = 0; i < len; i++) { s += lm.lp(m, a, b, c, pl[i]); a = b; b = c; c = pl[i]; if (m < 3) m++; }
        if (out) *out = pl;
        return s / len;
    };
    for (int i = 0; i < n; i++) {
        std::vector<Path> nx;
        for (auto& p : paths) {
            int prev = i ? ct[i - 1] : -1;
            Path a = p; a.pt.push_back(cv.D(ct[i], ks[p.j])); a.j++; nx.push_back(std::move(a));
            if (prev >= 0) { int p2 = cv.D(ct[i], ks[p.j + 1]); if (cv.E(p2, ks[p.j]) == prev) { Path b = p; b.pt.push_back(p2); b.j += 2; nx.push_back(std::move(b)); } }
        }
        paths.swap(nx);
        if ((i + 1) % B == 0 && (int)paths.size() > CAP) {  // prune at block boundaries on the unpermuted score
            std::vector<std::pair<double, int>> sc;
            for (int q = 0; q < (int)paths.size(); q++) sc.push_back({unperm_score(paths[q].pt, i + 1, nullptr), q});
            std::sort(sc.begin(), sc.end(), std::greater<>());
            std::vector<Path> keep; for (int q = 0; q < CAP; q++) keep.push_back(std::move(paths[sc[q].second]));
            paths.swap(keep);
        }
    }
    double best = -1e9;
    for (auto& p : paths) {
        std::vector<int> pl; double s = unperm_score(p.pt, n, &pl);
        if (s > best) { best = s; if (best_pt) *best_pt = pl; }
    }
    return best;
}

struct Res { double pre, full; int off; std::vector<int> pt; };
static Res search_one(const int* ct, int n, const std::vector<int>& ks, int offmax, const Conv& cv, const Perm& pm, const NGram& lm) {
    int B = pm.ord.size(); int pn = std::min(n / B, std::max(2, 48 / B)) * B; int fn = std::min(n / B, 240 / B) * B;
    std::vector<std::pair<double, int>> top;
    for (int o = 0; o < offmax; o++) {
        double s = score_paths(ct, pn, ks.data() + o, cv, pm, lm);
        if (top.size() < 8) { top.push_back({s, o}); std::sort(top.begin(), top.end(), std::greater<>()); }
        else if (s > top.back().first) { top.back() = {s, o}; std::sort(top.begin(), top.end(), std::greater<>()); }
    }
    Res best{top[0].first, -1e9, top[0].second, {}};
    for (auto& [s, o] : top) { std::vector<int> pt; double f = score_paths(ct, fn, ks.data() + o, cv, pm, lm, &pt); if (f > best.full) best = {s, f, o, pt}; }
    return best;
}

static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> o; std::string cur; for (char x : s) { if (x == c) { o.push_back(cur); cur.clear(); } else cur += x; } o.push_back(cur); return o; }

int main(int argc, char** argv) {
    std::string mode = argv[1];
    Corpus C(TR); auto eng = english(EN, 800000);
    std::vector<int> train(eng.begin(), eng.begin() + 600000), test(eng.begin() + 600000, eng.end());
    NGram lm(mode == "validate" ? train : eng);
    std::vector<Conv> convs; for (int m = 0; m < 3; m++) for (bool a : {false, true}) convs.push_back({m, a});
    auto P = perms();
    if (mode == "validate") {
        auto ks = stream(argv[2], std::stoi(argv[3]) + 2000); int offmax = std::stoi(argv[3]);
        std::mt19937 rng(11);
        for (int pi : {1, 7, 12}) {
            auto& pm = P[pi]; int B = pm.ord.size(); const Conv& cv = convs[rng() % 6];
            int off = rng() % offmax, st = rng() % (test.size() - 500);
            std::vector<int> pl(test.begin() + st, test.begin() + st + (300 / B) * B), perm(pl.size());
            for (size_t blk = 0; blk + B <= pl.size(); blk += B) for (int i = 0; i < B; i++) perm[blk + i] = pl[blk + pm.ord[i]];
            std::vector<int> ct; int j = off, prev = -1;
            for (int p : perm) { int c = cv.E(p, ks[j]); while (c == prev) { j++; c = cv.E(p, ks[j]); } ct.push_back(c); prev = c; j++; }
            Res r = search_one(ct.data(), ct.size(), ks, offmax, cv, pm, lm);
            std::printf("%-20s %-12s planted %5d found %5d pre %.2f full %.2f  %s\n", pm.name.c_str(), cv.name().c_str(), off, r.off, r.pre, r.full, to_lat(r.pt, 60).c_str());
        }
        return 0;
    }
    std::string out = argv[2]; auto names = split(argv[3], ','); int offmax = std::stoi(argv[4]); int nth = argc > 5 ? std::stoi(argv[5]) : 14;
    std::vector<std::pair<int, int>> starts; for (int s : UNSOLVED) starts.push_back(C.seg_range(s));
    std::vector<std::vector<int>> streams; for (auto& nm : names) streams.push_back(stream(nm, offmax + 4000));
    struct Job { int si, ci, ni, pi; }; std::vector<Job> jobs;
    for (int ni = 0; ni < (int)names.size(); ni++) for (int si = 0; si < (int)starts.size(); si++) for (int ci = 0; ci < 6; ci++) for (int pi = 0; pi < (int)P.size(); pi++) jobs.push_back({si, ci, ni, pi});
    std::fprintf(stderr, "%zu jobs\n", jobs.size());
    FILE* fo = std::fopen(out.c_str(), "w"); std::mutex mu; std::atomic<size_t> nx{0};
    std::vector<std::pair<double, std::string>> all;
    auto worker = [&] { for (size_t k; (k = nx++) < jobs.size();) {
        auto& jb = jobs[k]; auto [a, b] = starts[jb.si];
        Res r = search_one(C.runes.data() + a, b - a, streams[jb.ni], offmax, convs[jb.ci], P[jb.pi], lm);
        char buf[700]; std::snprintf(buf, sizeof buf, "{\"stream\":\"%s\",\"seg\":%d,\"conv\":\"%s\",\"perm\":\"%s\",\"offset\":%d,\"pre\":%.3f,\"full\":%.3f,\"text\":\"%s\"}",
            names[jb.ni].substr(0, 60).c_str(), UNSOLVED[jb.si], convs[jb.ci].name().c_str(), P[jb.pi].name.c_str(), r.off, r.pre, r.full, to_lat(r.pt, 70).c_str());
        std::lock_guard<std::mutex> g(mu); std::fprintf(fo, "%s\n", buf); all.push_back({r.full, buf}); } };
    std::vector<std::thread> th; for (int i = 0; i < nth; i++) th.emplace_back(worker); for (auto& t : th) t.join(); std::fclose(fo);
    std::sort(all.begin(), all.end(), [](auto& x, auto& y) { return x.first > y.first; });
    std::printf("TOP 10 of %zu\n", all.size()); for (int i = 0; i < 10 && i < (int)all.size(); i++) std::printf("%s\n", all[i].second.c_str());
}
