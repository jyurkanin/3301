// Probe one candidate (attempts DIFF1 follow-up): semiprimes key, difference cipher d_i = c_i - c_{i-1}, segment 14 start, offset 3509,
// conv 5; score the first 12, 24, 40, 60 words, and words 13-40 alone (a real key keeps scoring ~ +9 per word; a fluke falls to noise).
#include <cstdio>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
int main(int argc, char** argv) { long off = argc > 1 ? atol(argv[1]) : 3509; int conv = argc > 2 ? atoi(argv[2]) : 5; int seg = argc > 3 ? atoi(argv[3]) : 14;
    Corpus C(TR); Model M = load(); Scorer S(&M);
    std::vector<int64_t> semi; for (long x = 4; semi.size() < 200000; x++) { long y = x, k = 0; for (long d = 2; d * d <= y; d++) while (y % d == 0) { y /= d; k++; } if (y > 1) k++; if (k == 2) semi.push_back(x); }
    std::vector<int> K; for (auto v : semi) K.push_back(v % 29);
    auto [a, b] = C.seg_range(seg); Win w; int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { w.ws.push_back(st - a); w.wl.push_back(i - st); st = i; }
    for (int i = a; i < b; i++) { int prev = i > a ? C.runes[i - 1] : 0; w.c.push_back((C.runes[i] - prev + 29) % 29); } w.prev = -1;
    for (int nw : {12, 24, 40, 60}) { std::string t; double s = S.run<true>(w, K.data(), K.size(), off, conv / 2, conv % 2, nw, 0, 0, &t); std::printf("first %2d words: %+7.1f (%+.2f per word)  %.160s\n", nw, s, s / nw, t.c_str()); }
    // words 13-40 alone: window starting at word 12, best offset near the continuation (scan +-150 around the implied key position)
    Win w2; int s12 = w.ws[12]; for (size_t k = 12; k < 40; k++) { w2.ws.push_back(w.ws[k] - s12); w2.wl.push_back(w.wl[k]); } for (int i = s12; i < w.ws[40]; i++) w2.c.push_back(w.c[i]); w2.prev = w.c[s12 - 1];
    double best = -1e9; long bo = 0; for (long o = off + s12 - 150; o < off + s12 + 150; o++) { double s = S.run<false>(w2, K.data(), K.size(), o, conv / 2, conv % 2, 28, 0, 0); if (s > best) { best = s; bo = o; } }
    std::string t; S.run<true>(w2, K.data(), K.size(), bo, conv / 2, conv % 2, 28, 0, 0, &t); std::printf("words 13-40 alone, best continuation offset %ld: %+.1f (%+.2f per word)  %.160s\n", bo, best, best / 28, t.c_str()); }
