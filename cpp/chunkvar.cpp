// Natural variation of word-length statistics across contiguous 2926-word chunks of English (style/genre control).
#include <cstdio>
#include <cmath>
#include "lp.hpp"
using namespace lp;
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static int runes_in(const std::string& w0) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    static const char* M[] = {"ing", "th", "eo", "ng", "oe", "ae", "ia", "io", "ea"};
    int n = 0; size_t k = 0;
    while (k < x.size()) { bool hit = false; for (auto d : M) { std::string s(d); if (x.compare(k, s.size(), s) == 0) { k += s.size(); hit = true; break; } } if (!hit) k++; n++; }
    return n;
}
int main() {
    for (auto& p : EN) {
        std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1;
        std::vector<int> L; std::string cur;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32;
            if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { L.push_back(runes_in(cur)); cur.clear(); } }
        const int W = 2926; std::vector<double> means, two;
        for (size_t s = 0; s + W <= L.size(); s += W) {
            double m = 0, t2 = 0; for (int i = 0; i < W; i++) { m += L[s + i]; t2 += L[s + i] == 2; }
            means.push_back(m / W); two.push_back(100 * t2 / W);
        }
        auto stat = [](std::vector<double>& v) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); return std::make_pair(m, std::sqrt(s / v.size())); };
        auto [mm, ms] = stat(means); auto [tm, ts] = stat(two);
        double mn = *std::min_element(means.begin(), means.end()), mx = *std::max_element(means.begin(), means.end());
        double tmin = *std::min_element(two.begin(), two.end());
        std::printf("%s: %zu chunks; mean len %.3f sd %.3f (range %.3f-%.3f); 2-rune %% %.1f sd %.1f (min %.1f)\n",
                    p.substr(p.rfind('/') + 1).c_str(), means.size(), mm, ms, mn, mx, tm, ts, tmin);
    }
    std::printf("observed unsolved: mean len 4.425, 2-rune 15.9%%\n");
}
