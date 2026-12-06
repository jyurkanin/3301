// Discriminate "nulls" vs "probabilistic collision rule" by within-word doublets as a function of cipher word length.
// nulls: doublet-free cipher (q=1) + one uniform-random null in a word w.p. g (uniform position).
// prob : collision rule fires w.p. q (no nulls). Both simulated on English words; likelihood of observed per-length counts.
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int LM = 10;
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    // observed: per cipher word length, #words and #internal doublet pairs
    std::vector<double> ow(LM + 1, 0), od(LM + 1, 0);
    { int cur = -1; std::vector<int> w; auto flush = [&] { if (w.empty()) return; int L = std::min<int>(w.size(), LM); ow[L]++; for (size_t i = 1; i < w.size(); i++) od[L] += w[i] == w[i - 1]; w.clear(); };
      for (size_t i = 0; i < C.runes.size(); i++) { if (std::find(U.begin(), U.end(), C.seg[i]) == U.end()) continue; if (C.word[i] != cur) { flush(); cur = C.word[i]; } w.push_back(C.runes[i]); } flush(); }
    // English words as rune vectors
    auto eng = english(EN, 2000000);  // contiguous runes; re-split into words using word lengths from the text itself
    std::vector<std::vector<int>> words;
    { // re-read words with lengths
      for (auto& p : EN) { std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1; std::string cur;
        auto emit = [&] { if (cur.empty()) return; std::string tmp = cur; cur.clear();
            // convert via english() on a single word is heavy; reuse simple greedy converter
            std::string x; for (size_t i = 0; i < tmp.size(); i++) { if (tmp[i] == 'q' && i + 1 < tmp.size() && tmp[i + 1] == 'u') { x += "cw"; i++; } else x += tmp[i]; }
            static const std::vector<std::pair<std::string, int>> R = {{"ing",21},{"th",2},{"eo",12},{"ng",21},{"oe",22},{"ae",25},{"ia",27},{"io",27},{"ea",28},{"f",0},{"u",1},{"v",1},{"o",3},{"r",4},{"c",5},{"k",5},{"q",5},{"g",6},{"w",7},{"h",8},{"n",9},{"i",10},{"j",11},{"p",13},{"x",14},{"s",15},{"z",15},{"t",16},{"b",17},{"e",18},{"m",19},{"l",20},{"d",23},{"a",24},{"y",26}};
            std::vector<int> w; size_t k = 0; while (k < x.size()) { for (auto& [s, i] : R) if (x.compare(k, s.size(), s) == 0) { w.push_back(i); k += s.size(); break; } } words.push_back(w); };
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else emit(); } emit(); }
    }
    (void)eng;
    auto ks = stream("phi_n", 2600000); std::mt19937 rng(3);
    auto sim = [&](bool nulls, double par, std::vector<double>& sw, std::vector<double>& sd) {
        sw.assign(LM + 1, 0); sd.assign(LM + 1, 0); int j = 0, prev = -1;
        for (auto& w : words) {
            std::vector<int> cw;
            for (int p : w) { int c = (p + ks[j]) % N;
                if (c == prev && (nulls || std::uniform_real_distribution<>(0, 1)(rng) < par)) { j++; c = (p + ks[j]) % N; while (nulls && c == prev) { j++; c = (p + ks[j]) % N; } }
                cw.push_back(c); prev = c; j++; if (j > 2500000) j = 0; }
            if (nulls && std::uniform_real_distribution<>(0, 1)(rng) < par) cw.insert(cw.begin() + rng() % (cw.size() + 1), rng() % N);
            int L = std::min<int>(cw.size(), LM); sw[L]++; for (size_t i = 1; i < cw.size(); i++) sd[L] += cw[i] == cw[i - 1];
        }
    };
    std::printf("cipher word length: observed words, internal doublets, rate per word\n");
    for (int L = 1; L <= LM; L++) std::printf("  L=%2d%s: %5.0f words %3.0f doublets  %.4f/word\n", L, L == LM ? "+" : " ", ow[L], od[L], ow[L] ? od[L] / ow[L] : 0);
    for (auto [nm, nul, par] : std::vector<std::tuple<const char*, bool, double>>{{"nulls g=0.38", true, 0.38}, {"nulls g=0.30", true, 0.30}, {"prob q=0.80", false, 0.80}, {"prob q=0.78", false, 0.78}}) {
        std::vector<double> sw, sd; sim(nul, par, sw, sd);
        double ll = 0, exp_tot = 0; std::printf("%-14s rate/word by L:", nm);
        for (int L = 2; L <= LM; L++) { double r = sw[L] ? sd[L] / sw[L] : 0; double e = r * ow[L]; exp_tot += e; ll += od[L] * std::log(std::max(e, 1e-9)) - e; std::printf(" %.4f", r); }
        double ot = 0; for (int L = 2; L <= LM; L++) ot += od[L]; double ls = 0; for (int L = 2; L <= LM; L++) { double e = (sw[L] ? sd[L] / sw[L] : 0) * ow[L] * ot / exp_tot; ls += od[L] * std::log(std::max(e, 1e-9)) - e; }
        std::printf("  | expected total %.1f (obs %.0f)  logL %.2f  shape-only logL %.2f\n", exp_tot, ot, ll, ls);
    }
}
