// Simulate: English -> doublet-free stream cipher (deterministic collision rule, q=1) -> insert nulls (uniform random runes,
// unchecked) with one of several placement models. Measure doublet ratio within words / across separators, and word length.
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static int runes_word(const std::string& w0, std::vector<int>& out) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const std::vector<std::pair<std::string, int>> R = {{"ing",21},{"th",2},{"eo",12},{"ng",21},{"oe",22},{"ae",25},{"ia",27},{"io",27},{"ea",28},
        {"f",0},{"u",1},{"v",1},{"o",3},{"r",4},{"c",5},{"k",5},{"q",5},{"g",6},{"w",7},{"h",8},{"n",9},{"i",10},{"j",11},{"p",13},{"x",14},{"s",15},{"z",15},
        {"t",16},{"b",17},{"e",18},{"m",19},{"l",20},{"d",23},{"a",24},{"y",26}};
    size_t k = 0; int n = 0;
    while (k < x.size()) { for (auto& [s, i] : R) if (x.compare(k, s.size(), s) == 0) { out.push_back(i); k += s.size(); n++; break; } }
    return n;
}
int main() {
    std::vector<std::vector<int>> words;
    for (auto& p : EN) { std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1; std::string cur;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32;
            if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { std::vector<int> w; runes_word(cur, w); words.push_back(w); cur.clear(); } } }
    auto ks = stream("phi_n", 3000000);
    std::mt19937 rng(1); std::uniform_real_distribution<double> U(0, 1);
    struct M { const char* name; int place; double g; };  // place: 0 uniform-in-word, 1 word end, 2 word start, 3 per-rune f
    std::vector<M> models = {{"no nulls (q=1)", 0, 0}, {"1 null/word p=.38 uniform pos", 0, .38}, {"1 null/word p=.38 at end", 1, .38},
                             {"1 null/word p=.38 at start", 2, .38}, {"per-rune nulls f=.10", 3, .10}};
    std::printf("%-32s %8s %8s %8s %6s\n", "model", "within", "across", "all", "meanL");
    for (auto& m : models) {
        // take 3000 words starting at random point
        long win = 0, wind = 0, acr = 0, acrd = 0; double totL = 0; long nw = 0;
        for (int rep = 0; rep < 20; rep++) {
            size_t s = rng() % (words.size() - 3000);
            std::vector<int> ct, wid; int j = rng() % 1000000, prev = -1;
            for (int w = 0; w < 3000; w++) {
                std::vector<int> cw;
                for (int p : words[s + w]) { int c = (p + ks[j]) % N; while (c == prev) { j++; c = (p + ks[j]) % N; } cw.push_back(c); prev = c; j++; }
                if (m.place == 3) { std::vector<int> o; for (int c : cw) { o.push_back(c); if (U(rng) < m.g) o.push_back(rng() % N); } cw = o; }
                else if (U(rng) < m.g) {
                    size_t pos = m.place == 0 ? rng() % (cw.size() + 1) : m.place == 1 ? cw.size() : 0;
                    cw.insert(cw.begin() + pos, rng() % N);
                }
                for (int c : cw) { ct.push_back(c); wid.push_back(w); }
                totL += cw.size(); nw++;
            }
            for (size_t i = 1; i < ct.size(); i++) {
                bool d = ct[i] == ct[i - 1];
                if (wid[i] == wid[i - 1]) { win++; wind += d; } else { acr++; acrd += d; }
            }
        }
        std::printf("%-32s %8.3f %8.3f %8.3f %6.3f\n", m.name, wind * 29.0 / win, acrd * 29.0 / acr, (wind + acrd) * 29.0 / (win + acr), totL / nw);
    }
    std::printf("%-32s %8.3f %8.3f %8.3f %6.3f\n", "OBSERVED", 0.18, 0.23, 0.193, 4.425);
}
