// Key restart at each red-titled section (drop cap / red title, see attempts RED1)?
// If every section starts the same key, sections aligned from their first rune are "in depth":
// P(c_a[i] == c_b[i]) = sum_p P(p)^2 ~ 0.066 instead of 1/29 = 0.0345. Key-blind test.
// The collision rule shifts the key now and then, so we also allow a small relative drift
// (best of shifts -2..2 per 10-rune block, compared with the same statistic on random section starts).
//
//   sectest [W]
#include <algorithm>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";

int main(int argc, char** argv) {
    int W = argc > 1 ? std::stoi(argv[1]) : 30;
    Corpus C(TR);
    // (page, line-within-page) of each red section start; -1 line = explicit corpus index
    std::vector<std::pair<int, int>> PL = {{15, 0}, {18, 0}, {18, 6}, {21, 4}, {22, 9}, {23, 0}, {30, 0}, {30, 1}, {38, 0}, {42, 0}, {48, 0}, {48, 5}, {54, 7}, {55, 0}, {69, 0}};
    std::vector<int> starts;
    for (auto [pg, ln] : PL) { std::vector<int> lines; for (size_t i = 0; i < C.runes.size(); i++) if (C.page[i] == pg && (lines.empty() || lines.back() != C.line[i])) lines.push_back(C.line[i]);
        for (size_t i = 0; i < C.runes.size(); i++) if (C.line[i] == lines[ln]) { starts.push_back(i); break; } }
    starts.push_back(15394);  // red paragraph on p68
    std::sort(starts.begin(), starts.end());
    std::printf("section starts:"); for (int s : starts) std::printf(" %d", s); std::printf("\n");
    auto stat = [&](const std::vector<int>& st, bool drift) {
        long co = 0, n = 0;
        for (size_t x = 0; x < st.size(); x++) for (size_t y = x + 1; y < st.size(); y++) {
            int a = st[x], b = st[y]; int len = std::min({W, b - a, (int)C.runes.size() - b});
            if (!drift) { for (int i = 0; i < len; i++) { co += C.runes[a + i] == C.runes[b + i]; n++; } continue; }
            // blocks of 10 with best relative shift in -2..2, drift accumulates
            int sh = 0; for (int blk = 0; blk < len; blk += 10) { int best = -1, bs = 0;
                for (int d = -2; d <= 2; d++) { int c = 0; for (int i = blk; i < std::min(len, blk + 10); i++) { int j = b + i + sh + d; if (j < 0 || j >= (int)C.runes.size()) continue; c += C.runes[a + i] == C.runes[j]; } if (c > best) { best = c; bs = d; } }
                co += best; n += std::min(len, blk + 10) - blk; sh += bs; }
        }
        return std::make_pair(co, n);
    };
    std::mt19937 rng(7); auto [u0, u1] = C.seg_range(7); int uend = C.seg_range(15).second;
    for (int drift = 0; drift < 2; drift++) {
        auto [co, n] = stat(starts, drift);
        std::vector<double> null; for (int t = 0; t < 2000; t++) { std::vector<int> st; for (size_t k = 0; k < starts.size(); k++) st.push_back(u0 + rng() % (uend - u0 - W)); std::sort(st.begin(), st.end()); auto [c2, n2] = stat(st, drift); null.push_back((double)c2 / n2); }
        std::sort(null.begin(), null.end()); double obs = (double)co / n; int above = 0; for (double v : null) above += v >= obs;
        double m = 0, s = 0; for (double v : null) m += v; m /= null.size(); for (double v : null) s += (v - m) * (v - m); s = std::sqrt(s / null.size());
        std::printf("%s W=%d: coincidences %ld / %ld = %.4f; random starts mean %.4f sd %.4f (z %.2f, p %.3f); same-key expectation ~0.066%s\n",
            drift ? "with drift" : "lag 0     ", W, co, n, obs, m, s, (obs - m) / s, (above + 1.0) / (null.size() + 1), drift ? " (inflated equally for both)" : "");
    }
    // per-pair lag-0 table for the strongest pairs
    std::vector<std::tuple<double, int, int, int>> pr;
    for (size_t x = 0; x < starts.size(); x++) for (size_t y = x + 1; y < starts.size(); y++) { int a = starts[x], b = starts[y], len = std::min({W, b - a, (int)C.runes.size() - b}); int c = 0; for (int i = 0; i < len; i++) c += C.runes[a + i] == C.runes[b + i]; pr.push_back({(double)c / len, a, b, c}); }
    std::sort(pr.rbegin(), pr.rend()); std::printf("top pairs (lag 0):"); for (int i = 0; i < 6; i++) std::printf(" %d/%d:%d", std::get<1>(pr[i]), std::get<2>(pr[i]), std::get<3>(pr[i])); std::printf("\n");
}
