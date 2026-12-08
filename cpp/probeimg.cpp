// Probe one image-key candidate (attempts IMGK1 follow-up): image 8, bytes read backwards from the end, reject >= 232, page-64 window, offset
// 254, conv 1; score 12 / 24 / 40 words from that page start and words 13-40 alone with the key position re-optimised.
#include <cstdio>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
int main() { Corpus C(TR); Model M = load(); Scorer S(&M); std::string b = read_file("/home/justin/code/3301/data/lp-images/08.jpg"); std::string r(b.rbegin(), b.rbegin() + 20000);
    std::vector<int> K; for (unsigned char c : r) if (c < 232) K.push_back(c % 29);
    int a = -1; for (size_t i = 1; i < C.runes.size(); i++) if (C.page[i] == 64 && C.page[i - 1] != 64) { a = i; break; } while (a > 0 && C.word[a] == C.word[a - 1]) a++;
    Win w; w.prev = C.runes[a - 1]; int st = a; for (int i = a + 1; (int)w.ws.size() < 60; i++) if (C.word[i] != C.word[i - 1]) { w.ws.push_back(st - a); w.wl.push_back(i - st); st = i; } for (int i = a; i < st; i++) w.c.push_back(C.runes[i]);
    for (int nw : {12, 24, 40}) { std::string t; double s = S.run<true>(w, K.data(), K.size(), 254, 0, true, nw, 0, 0, &t); std::printf("first %2d words: %+7.1f (%+.2f per word)  %.150s\n", nw, s, s / nw, t.c_str()); }
    Win w2; int s12 = w.ws[12]; for (size_t k = 12; k < 40; k++) { w2.ws.push_back(w.ws[k] - s12); w2.wl.push_back(w.wl[k]); } for (int i = s12; i < w.ws[40]; i++) w2.c.push_back(w.c[i]); w2.prev = w.c[s12 - 1];
    double best = -1e9; long bo = 0; for (long o = 254 + s12 - 150; o < 254 + s12 + 150; o++) { double s = S.run<false>(w2, K.data(), K.size(), o, 0, true, 28, 0, 0); if (s > best) { best = s; bo = o; } }
    std::printf("words 13-40 alone, best continuation offset %ld: %+.1f (%+.2f per word)\n", bo, best, best / 28); }
