// Running sums of every Gutenberg book as keys (attempts LIB1). E1 excludes English-text keys (they make the cipher's unigrams uneven), but
// running sums of a text are flat and were only tried on 28 curated books (WOS4). Here: all 5,383 books in data/gutenberg/raw; key = running
// sum of rune indices, or of GP primes, mod 29; every offset; windows = first 12 words of segments 7 and 15; 6 conventions; WOS scorer with
// staged aborts. Any candidate above +5 is re-scored on 30 words of its segment (a true key keeps ~ +9 per word; flukes collapse).
#include <atomic>
#include <cstdio>
#include <dirent.h>
#include <mutex>
#include <thread>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static Win mk(const Corpus& C, int s, int nw) { auto [a, b] = C.seg_range(s); Win w; w.seg = s; int st = a; for (int i = a + 1; i <= b && (int)w.ws.size() < nw; i++) if (i == b || C.word[i] != C.word[i - 1]) { w.ws.push_back(st - a); w.wl.push_back(i - st); st = i; } for (int i = a; i < st; i++) w.c.push_back(C.runes[i]); return w; }
int main(int argc, char** argv) { ABT[1] = -6; ABT[2] = -3; ABT[4] = 2; Corpus C(TR); Model M = load(); Scorer S(&M); int NT = argc > 1 ? atoi(argv[1]) : 16;
    std::vector<Win> W = {mk(C, 7, 12), mk(C, 15, 12)}, W30 = {mk(C, 7, 30), mk(C, 15, 30)};
    std::vector<std::string> F; std::string GD = "/home/justin/code/3301/data/gutenberg/raw/"; if (DIR* d = opendir(GD.c_str())) { while (auto* e = readdir(d)) { std::string n = e->d_name; if (n.size() > 4) F.push_back(n); } closedir(d); } std::sort(F.begin(), F.end());
    std::printf("%zu books x 2 key forms x every offset x 2 windows x 6 conventions\n", F.size()); std::fflush(stdout);
    std::atomic<size_t> nx{0}, done{0}; std::atomic<long long> evals{0}; std::mutex mu; double gbest = -1e9; std::string gdesc;
    auto work = [&]() { for (;;) { size_t bi = nx++; if (bi >= F.size()) return; auto T = tokens(read_file(GD + F[bi])); std::vector<int> r; for (auto& t : T) for (int x : translit(t, 0)) r.push_back(x);
            for (int m = 0; m < 2; m++) { std::vector<int> K(r.size()); int s = 0; for (size_t i = 0; i < r.size(); i++) { s = (s + (m ? GP[r[i]] : r[i])) % 29; K[i] = s; } if (K.size() < 2000) continue; long O = K.size() - 600;
                for (long o = 0; o < O; o++) for (int wi = 0; wi < 2; wi++) for (int cv = 0; cv < 6; cv++) { double sc = S.run<false>(W[wi], K.data(), K.size(), o, cv / 2, cv % 2, 12, 2, -3);
                        if (sc > 5) { std::string t; double s30 = S.run<true>(W30[wi], K.data(), K.size(), o, cv / 2, cv % 2, 30, 0, 0, &t); std::lock_guard<std::mutex> g(mu);
                            std::printf("  CAND %s %s seg %d conv %d off %ld: 12w %+.1f, 30w %+.1f (%+.2f/word) %s  %.90s\n", F[bi].c_str(), m ? "GPsum" : "idxsum", W[wi].seg, cv, o, sc, s30, s30 / 30, s30 > 150 ? "HIT" : "", t.c_str()); std::fflush(stdout); }
                        if (sc > gbest) { std::lock_guard<std::mutex> g(mu); if (sc > gbest) { gbest = sc; gdesc = F[bi] + (m ? " GPsum" : " idxsum") + " seg " + std::to_string(W[wi].seg) + " conv " + std::to_string(cv) + " off " + std::to_string(o); } } }
                evals += O * 12; }
            size_t k = ++done; if (k % 250 == 0) { std::lock_guard<std::mutex> g(mu); std::printf("  [%zu books, %.2e evals, best so far %+.1f: %s]\n", k, (double)evals, gbest, gdesc.c_str()); std::fflush(stdout); } } };
    std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(work); for (auto& t : th) t.join();
    std::printf("done: %zu books, %.2e evaluations, best 12-word score %+.1f (%s)\n", F.size(), (double)evals, gbest, gdesc.c_str()); }
