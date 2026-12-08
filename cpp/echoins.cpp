// Inserted repair echoes (attempts EINS1). If a would-be doublet is repaired by inserting the echo rune and re-enciphering the same
// letter with the same key, the rune after an echo hit equals the rune before it: c[j+1] = c[j-1]. More generally, if the re-encipherment
// uses a key shifted by a fixed step, d = c[j+1] - c[j-1] is constant. For in-word echo hits j (lag 5 copy, lag 6 law) with j+1 inside
// the word: distribution of d vs the same at all in-word positions j >= 5 that are not hits; count of d = 0; chi2 (28 df) with a
// permutation p (hit labels shuffled among eligible positions, 20,000x). Also the step into the echo, c[j] - c[j-1].
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); std::vector<std::vector<int>> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { W.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); st = i; } }
    auto md = [](int x) { return ((x % 29) + 29) % 29; }; std::vector<int> D, E, hit; int nh = 0;
    for (auto& w : W) for (size_t j = 5; j + 1 < w.size(); j++) { bool h = w[j] == w[j - 5] || (j >= 6 && w[j] == md(24 - 2 * w[j - 6])); D.push_back(md(w[j + 1] - w[j - 1])); E.push_back(md(w[j] - w[j - 1])); hit.push_back(h); nh += h; }
    std::mt19937 rng(1); auto test = [&](const std::vector<int>& V, const char* nm) { auto chi = [&](const std::vector<int>& lab) { double a[29] = {0}, b[29] = {0}, na = 0, nb = 0; for (size_t k = 0; k < V.size(); k++) { if (lab[k]) { a[V[k]]++; na++; } else { b[V[k]]++; nb++; } } double c = 0; for (int x = 0; x < 29; x++) { double t = a[x] + b[x]; if (!t) continue; double ea = t * na / (na + nb), eb = t * nb / (na + nb); c += (a[x] - ea) * (a[x] - ea) / ea + (b[x] - eb) * (b[x] - eb) / eb; } return c; };
        double o = chi(hit); int ge = 0; auto L = hit; for (int t = 0; t < 20000; t++) { std::shuffle(L.begin(), L.end(), rng); ge += chi(L) >= o; }
        double h0 = 0, o0 = 0, no = 0; int mode = 0, mc = 0; std::vector<int> hc(29, 0); for (size_t k = 0; k < V.size(); k++) { if (hit[k]) { h0 += V[k] == 0; hc[V[k]]++; } else { o0 += V[k] == 0; no++; } } for (int x = 0; x < 29; x++) if (hc[x] > mc) { mc = hc[x]; mode = x; }
        std::printf("%-34s hits %d: d = 0 in %.0f (%.1f expected from non-hits); commonest d %d (%d); chi2 %.1f, p %.3f\n", nm, nh, h0, nh * o0 / no, mode, mc, o, (ge + 1.0) / 20001); };
    test(D, "c[j+1] - c[j-1] around echo hits"); test(E, "c[j] - c[j-1] into echo hits"); }
