// Hidden magic squares in the word numbers? (attempts MAG1). Every run of n*n consecutive unsolved words
// (n = 3..12, every start), laid row by row or as a clockwise spiral from the centre / from the corner; word number =
// GP sum. Count blocks whose rows (and columns, diagonals) all sum to the same value; also the most "magic" block by
// spread of line sums, vs the same search on shuffled word numbers. Sanity: the 1033 square's 25 values are planted.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
typedef std::vector<long> VL;
static std::vector<int> layout(int n, int kind) { std::vector<int> pos(n * n); // pos[k] = cell index (r*n+c) of the k-th word
    if (kind == 0) { for (int k = 0; k < n * n; k++) pos[k] = k; return pos; }
    std::vector<int> seen(n * n, 0); int dr[4] = {0, 1, 0, -1}, dc[4] = {1, 0, -1, 0}; int r, c, d = 0;
    if (kind == 1) { r = 0; c = 0; for (int k = 0; k < n * n; k++) { pos[k] = r * n + c; seen[r * n + c] = 1; int nr = r + dr[d], nc = c + dc[d]; if (nr < 0 || nr >= n || nc < 0 || nc >= n || seen[nr * n + nc]) { d = (d + 1) % 4; nr = r + dr[d]; nc = c + dc[d]; } r = nr; c = nc; } return pos; }
    auto in = layout(n, 1); for (int k = 0; k < n * n; k++) pos[k] = in[n * n - 1 - k]; return pos; } // centre-out = corner-in reversed
struct Res { int exactRows = 0, exactMagic = 0; double bestSpread = 1e18; long at = -1; int n = 0, kind = 0; };
static Res scan(const VL& S, int n) { Res R; R.n = n; for (int kind = 0; kind < 3; kind++) { auto pos = layout(n, kind); std::vector<long> cell(n * n);
        for (size_t st = 0; st + n * n <= S.size(); st++) { for (int k = 0; k < n * n; k++) cell[pos[k]] = S[st + k];
            std::vector<long> rs(n, 0), cs(n, 0); long d1 = 0, d2 = 0; for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) { rs[r] += cell[r * n + c]; cs[c] += cell[r * n + c]; } for (int i = 0; i < n; i++) { d1 += cell[i * n + i]; d2 += cell[i * n + n - 1 - i]; }
            bool rowsEq = std::all_of(rs.begin(), rs.end(), [&](long x) { return x == rs[0]; }); bool colsEq = std::all_of(cs.begin(), cs.end(), [&](long x) { return x == rs[0]; });
            R.exactRows += rowsEq && kind == 0; R.exactMagic += rowsEq && colsEq && d1 == rs[0] && d2 == rs[0];
            double m = 0, v = 0; std::vector<long> all = rs; all.insert(all.end(), cs.begin(), cs.end()); for (long x : all) m += x; m /= all.size(); for (long x : all) v += (x - m) * (x - m); double spread = std::sqrt(v / all.size()) / m;
            if (spread < R.bestSpread) { R.bestSpread = spread; R.at = st; R.kind = kind; } } } return R; }
int main() {
    Corpus C(TR); VL S; for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) S.push_back(0); S.back() += GP[C.runes[i]]; } }
    { VL P = S; long q[25] = {272, 138, 341, 131, 151, 366, 199, 130, 320, 18, 226, 245, 91, 245, 226, 18, 320, 130, 199, 366, 151, 131, 341, 138, 272}; for (int k = 0; k < 25; k++) P[1000 + k] = q[k]; auto R = scan(P, 5); std::printf("sanity (1033 square planted at word 1000): exact magic blocks found %d, best spread %.4f at %ld\n\n", R.exactMagic, R.bestSpread, R.at); }
    std::mt19937 rng(8); const char* KN[3] = {"rows", "spiral from corner", "spiral from centre"};
    std::printf(" n  blocks/layout  equal-row blocks  exact magic  best line-sum spread (rel.)  shuffled best spread (median of 20)\n");
    for (int n = 3; n <= 12; n++) { auto R = scan(S, n); std::vector<double> nb; for (int t = 0; t < 20; t++) { VL X = S; std::shuffle(X.begin(), X.end(), rng); nb.push_back(scan(X, n).bestSpread); } std::sort(nb.begin(), nb.end());
        std::printf("%2d  %13zu  %16d  %11d  %.4f (%s, word %ld)  %.4f\n", n, S.size() - n * n + 1, R.exactRows, R.exactMagic, R.bestSpread, KN[R.kind], R.at, nb[10]); }
}
