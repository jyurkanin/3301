// Word-length test of transliteration ("spelling") hypotheses for the unsolved plaintext.
// Each model converts English words to runes with a different set of digraph runes enabled.
// If the unsolved plaintext was written without some digraph runes (e.g. TH as T+H), words get longer.
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
constexpr int B = 15;
using Hist = std::vector<double>;

static std::vector<std::string> english_words() {
    std::vector<std::string> out;
    for (auto& p : EN) {
        std::string t = read_file(p); size_t a = t.find("*** START"), b = t.find("*** END"), st = t.find('\n', a) + 1;
        std::string cur;
        for (size_t i = st; i < b; i++) { char c = t[i]; if (c >= 'A' && c <= 'Z') c += 32;
            if (c >= 'a' && c <= 'z') cur += c; else if (!cur.empty()) { out.push_back(cur); cur.clear(); } }
    }
    return out;
}
static int count(const std::string& w0, const std::vector<std::string>& multi) {
    std::string x; for (size_t i = 0; i < w0.size(); i++) { if (w0[i] == 'q' && i + 1 < w0.size() && w0[i + 1] == 'u') { x += "cw"; i++; } else x += w0[i]; }
    int n = 0; size_t k = 0;
    while (k < x.size()) { bool hit = false;
        for (auto& d : multi) if (x.compare(k, d.size(), d) == 0) { k += d.size(); hit = true; break; }
        if (!hit) k++; n++; }
    return n;
}
static double chi2(const Hist& o, const Hist& m) {
    double no = 0, nm = 0; for (int i = 1; i <= B; i++) { no += o[i]; nm += m[i]; }
    double c = 0; for (int i = 1; i <= B; i++) { double e = m[i] / nm * no; if (e > 0) c += (o[i] - e) * (o[i] - e) / e; } return c;
}
int main() {
    Corpus C(TR); std::vector<int> U = {7, 8, 9, 11, 12, 13, 14, 15};
    Hist obs(B + 1, 0); { int cur = -1, len = 0;
        for (size_t i = 0; i < C.runes.size(); i++) { if (std::find(U.begin(), U.end(), C.seg[i]) == U.end()) continue;
            if (C.word[i] != cur) { if (len) obs[std::min(len, B)]++; cur = C.word[i]; len = 0; } len++; }
        if (len) obs[std::min(len, B)]++; }
    auto W = english_words();
    std::vector<std::string> ALL = {"ing", "th", "eo", "ng", "oe", "ae", "ia", "io", "ea"};
    auto eval = [&](const char* name, std::vector<std::string> multi) {
        std::stable_sort(multi.begin(), multi.end(), [](auto& a, auto& b) { return a.size() > b.size(); });
        Hist h(B + 1, 0); for (auto& w : W) h[std::min(count(w, multi), B)]++;
        double n = 0, m = 0; for (int i = 1; i <= B; i++) { n += h[i]; m += i * h[i]; }
        std::printf("%-34s mean %.3f chi2 %7.1f |", name, m / n, chi2(obs, h));
        for (int i = 1; i <= 9; i++) std::printf(" %4.1f", 100 * h[i] / n); std::printf("\n");
    };
    double n = 0, m = 0; for (int i = 1; i <= B; i++) { n += obs[i]; m += i * obs[i]; }
    std::printf("%-34s mean %.3f %12s |", "OBSERVED unsolved", m / n, ""); for (int i = 1; i <= 9; i++) std::printf(" %4.1f", 100 * obs[i] / n); std::printf("\n");
    eval("standard GP (all digraphs)", ALL);
    eval("no digraph runes (letters)", {});
    eval("only TH", {"th"});
    eval("all except TH", {"ing", "eo", "ng", "oe", "ae", "ia", "io", "ea"});
    eval("TH + NG/ING only", {"th", "ing", "ng"});
    eval("no vowel digraphs (TH,NG,ING)", {"th", "ing", "ng"});
    for (auto& d : ALL) { std::vector<std::string> v; for (auto& e : ALL) if (e != d) v.push_back(e); std::string nm = "all except " + d; eval(nm.c_str(), v); }
}
