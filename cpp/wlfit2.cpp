// Word-length models vs the unsolved text: flexible nulls, dropped function words, combinations.
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int B = 15; using Hist = std::vector<double>;
static int rl(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const char* M[] = {"ing", "th", "eo", "ng", "oe", "ae", "ia", "io", "ea"}; int n = 0; size_t k = 0;
    while (k < x.size()) { bool h = false; for (auto d : M) { std::string s(d); if (x.compare(k, s.size(), s) == 0) { k += s.size(); h = true; break; } } if (!h) k++; n++; }
    return n;
}
static double chi2(const Hist& o, const Hist& m) { double no = 0, nm = 0; for (int i = 1; i <= B; i++) { no += o[i]; nm += m[i]; }
    double c = 0; for (int i = 1; i <= B; i++) { double e = m[i] / nm * no; if (e > 0) c += (o[i] - e) * (o[i] - e) / e; } return c; }
static Hist shift(const Hist& h, const std::vector<double>& g) {  // add j nulls w.p. g[j]
    Hist o(B + 1, 0); for (int L = 1; L <= B; L++) for (size_t j = 0; j < g.size(); j++) o[std::min(B, L + (int)j)] += h[L] * g[j]; return o; }
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    Hist obs(B + 1, 0); { int cur = -1, len = 0; for (size_t i = 0; i < C.runes.size(); i++) { if (std::find(U.begin(), U.end(), C.seg[i]) == U.end()) continue;
        if (C.word[i] != cur) { if (len) obs[std::min(len, B)]++; cur = C.word[i]; len = 0; } len++; } if (len) obs[std::min(len, B)]++; }
    std::vector<std::string> W;
    for (auto& p : EN) { std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1; std::string cur;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { W.push_back(cur); cur.clear(); } } }
    std::map<std::string, int> freq; for (auto& w : W) freq[w]++;
    auto hist_drop = [&](const std::set<std::string>& drop, double d) { Hist h(B + 1, 0); for (auto& [w, c] : freq) { double k = drop.count(w) ? c * (1 - d) : c; h[std::min(rl(w), B)] += k; } return h; };
    Hist base = hist_drop({}, 0);
    std::printf("baseline chi2 %.1f\n", chi2(obs, base));
    // A: nulls 0/1/2 per word
    double best = 1e9; double b1 = 0, b2 = 0;
    for (double g1 = 0; g1 <= 0.8; g1 += 0.01) for (double g2 = 0; g1 + g2 <= 0.8; g2 += 0.01) { double c = chi2(obs, shift(base, {1 - g1 - g2, g1, g2})); if (c < best) { best = c; b1 = g1; b2 = g2; } }
    std::printf("A nulls 0/1/2 per word: g1 %.2f g2 %.2f chi2 %.1f\n", b1, b2, best);
    // B/C: drop words
    std::set<std::string> fn = {"the", "of", "to", "and", "a", "in", "is", "it", "that", "be", "as", "for", "he", "his", "not", "with", "by", "or", "this", "but"};
    std::set<std::string> the = {"the"}, fn2; for (auto& w : fn) if (rl(w) <= 2) fn2.insert(w);
    for (auto& [nm, S] : std::vector<std::pair<const char*, std::set<std::string>>>{{"drop 'the'", the}, {"drop <=2-rune function words", fn2}, {"drop top-20 function words", fn}}) {
        double bc = 1e9, bd = 0; for (double d = 0; d <= 1.0001; d += 0.02) { double c = chi2(obs, hist_drop(S, d)); if (c < bc) { bc = c; bd = d; } }
        double bc2 = 1e9, bd2 = 0, bg = 0; for (double d = 0; d <= 1.0001; d += 0.05) for (double g = 0; g <= 0.6; g += 0.02) { double c = chi2(obs, shift(hist_drop(S, d), {1 - g, g})); if (c < bc2) { bc2 = c; bd2 = d; bg = g; } }
        std::printf("%-32s alone: d %.2f chi2 %.1f | + nulls: d %.2f g %.2f chi2 %.1f\n", nm, bd, bc, bd2, bg, bc2);
    }
    // print best combined histogram vs observed
    Hist h = shift(hist_drop(the, 0), {1 - 0.38, 0.38}); double nh = 0, no = 0; for (int i = 1; i <= B; i++) { nh += h[i]; no += obs[i]; }
    std::printf("\nobserved %%: "); for (int i = 1; i <= 12; i++) std::printf("%5.1f", 100 * obs[i] / no);
    std::printf("\nnull 0.38: "); for (int i = 1; i <= 12; i++) std::printf("%5.1f", 100 * h[i] / nh); std::printf("\n");
    std::printf("residual (obs-model)/sqrt(model) per length: "); for (int i = 1; i <= 12; i++) { double e = h[i] / nh * no; std::printf("%+5.1f", (obs[i] - e) / std::sqrt(e)); } std::printf("\n");
}
