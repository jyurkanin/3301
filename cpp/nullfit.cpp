// Fit word-length models to the unsolved sections.
// Baseline: English word lengths in runes (Walden + Meditations), which match the solved LP pages (mean 4.007 both).
// Models (simulated on the English word stream):
//   null_rune(f)   : after each plaintext rune, insert a null w.p. f (nulls stay inside the word)
//   null_any(f)    : before each rune insert a null w.p. f (can land at a word start)
//   null_word(g)   : each word gets one extra rune w.p. g at a uniform position
//   merge(m)       : each word separator is dropped w.p. m (words join)
//   split(s)       : (control) each word is split in two w.p. s
// Score: chi2 of the length histogram (1..14, 15+) vs observed, over a parameter grid.
// Also reports the doublet ratio each null model predicts (nulls uniform, unchecked; real runes doublet-free).
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;

static const std::string TRANSCRIPTION = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> ENGLISH = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int B = 15;

static int runes_in(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const char* two[] = {"th", "eo", "ng", "oe", "ae", "ia", "io", "ea"};
    int n = 0; size_t k = 0;
    while (k < x.size()) {
        if (x.compare(k, 3, "ing") == 0) { k += 3; n++; continue; }
        bool hit = false; for (auto d : two) if (x.compare(k, 2, d) == 0) { k += 2; n++; hit = true; break; }
        if (!hit) k++, n++;
    }
    return n;
}

static std::vector<int> english_lengths() {
    std::vector<int> out;
    for (auto& p : ENGLISH) {
        std::string t = read_file(p);
        size_t a = t.find("*** START"), b = t.find("*** END"); size_t st = t.find('\n', a) + 1;
        std::string cur;
        for (size_t i = st; i < b; i++) {
            char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32;
            if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { out.push_back(runes_in(cur)); cur.clear(); }
        }
    }
    return out;
}

using Hist = std::vector<double>;
static Hist hist(const std::vector<int>& L) { Hist h(B + 1, 0); for (int l : L) h[std::min(l, B)]++; return h; }

static double chi2(const Hist& obs, Hist model) {
    double no = 0, nm = 0; for (int i = 1; i <= B; i++) { no += obs[i]; nm += model[i]; }
    double c = 0; for (int i = 1; i <= B; i++) { double e = model[i] / nm * no; if (e > 0) c += (obs[i] - e) * (obs[i] - e) / e; }
    return c;
}

int main() {
    Corpus C(TRANSCRIPTION);
    std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15}, obsL;
    { int cur = -1, len = 0;
      for (size_t i = 0; i < C.runes.size(); i++) {
          if (std::find(U.begin(), U.end(), C.seg[i]) == U.end()) continue;
          if (C.word[i] != cur) { if (len) obsL.push_back(len); cur = C.word[i]; len = 0; }
          len++;
      }
      if (len) obsL.push_back(len); }
    Hist obs = hist(obsL);
    auto eng = english_lengths();
    std::mt19937 rng(3301); std::uniform_real_distribution<double> U01(0, 1);
    std::printf("observed unsolved words %zu; English words %zu\n", obsL.size(), eng.size());
    std::printf("baseline (no change): chi2 %.1f (14 df)\n\n", chi2(obs, hist(eng)));

    auto run = [&](const char* name, auto f, std::vector<double> grid, bool nulls) {
        double best = 1e18, bp = 0; Hist bh; double bfrac = 0;
        for (double p : grid) {
            std::vector<int> L; long tot = 0, nn = 0;
            f(p, L, tot, nn);
            double c = chi2(obs, hist(L));
            if (c < best) { best = c; bp = p; bh = hist(L); bfrac = tot ? (double)nn / tot : 0; }
        }
        double mean = 0, n = 0; for (int i = 1; i <= B; i++) { mean += i * bh[i]; n += bh[i]; }
        std::printf("%-12s best param %.3f  chi2 %6.1f  mean len %.3f", name, bp, best, mean / n);
        if (nulls) {
            // predicted doublet ratio: pairs touching >=1 null are random (1/29); others doublet-free
            double q = bfrac; std::printf("  null fraction %.3f -> predicted doublet ratio ~%.2f", q, 1 - (1 - q) * (1 - q));
        }
        std::printf("\n   lengths%%:");
        for (int i = 1; i <= 10; i++) std::printf(" %4.1f", 100 * bh[i] / n);
        std::printf("\n");
    };
    std::vector<double> grid; for (double p = 0; p <= 0.6001; p += 0.005) grid.push_back(p);

    run("null_rune", [&](double f, std::vector<int>& L, long& tot, long& nn) {
        for (int l : eng) { int x = l; for (int i = 0; i < l; i++) if (U01(rng) < f) { x++; nn++; } L.push_back(x); tot += x; }
    }, grid, true);
    run("null_inner", [&](double f, std::vector<int>& L, long& tot, long& nn) {  // only between runes of a word
        for (int l : eng) { int x = l; for (int i = 0; i + 1 < l; i++) if (U01(rng) < f) { x++; nn++; } L.push_back(x); tot += x; }
    }, grid, true);
    run("null_word", [&](double g, std::vector<int>& L, long& tot, long& nn) {
        for (int l : eng) { int x = l + (U01(rng) < g); nn += x - l; L.push_back(x); tot += x; }
    }, grid, true);
    run("merge", [&](double m, std::vector<int>& L, long& tot, long& nn) {
        int acc = 0;
        for (int l : eng) { acc += l; if (U01(rng) >= m) { L.push_back(acc); tot += acc; acc = 0; } }
        (void)nn;
    }, grid, false);
    std::printf("\nobserved   lengths%%:");
    double n = 0; for (int i = 1; i <= B; i++) n += obs[i];
    for (int i = 1; i <= 10; i++) std::printf(" %4.1f", 100 * obs[i] / n);
    std::printf("\nEnglish    lengths%%:");
    Hist e = hist(eng); double ne = 0; for (int i = 1; i <= B; i++) ne += e[i];
    for (int i = 1; i <= 10; i++) std::printf(" %4.1f", 100 * e[i] / ne);
    std::printf("\n");
    return 0;
}
