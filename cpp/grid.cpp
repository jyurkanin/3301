// Analyse the number grids in the Liber Primus: the 4x4 grid after segment 10 (page 30) and the 5x5 square in segment 6.
#include <cstdio>
#include <vector>
#include <cstdint>
static bool isprime(int64_t n) { if (n < 2) return false; for (int64_t d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
static int pindex(int64_t p) { int k = 0; for (int64_t x = 2; x <= p; x++) if (isprime(x)) k++; return k; }
int main() {
    int g[4][4] = {{3258, 3222, 3152, 3038}, {3278, 3299, 3298, 2838}, {3288, 3294, 3296, 2472}, {4516, 1206, 708, 1820}};
    // clockwise spiral outward from (1,1): right, down, left, left, up, up, right x3, down x3, left x3
    int path[16][2] = {{1,1},{1,2},{2,2},{2,1},{2,0},{1,0},{0,0},{0,1},{0,2},{0,3},{1,3},{2,3},{3,3},{3,2},{3,1},{3,0}};
    std::printf("4x4 grid (seg 10 / page 30), spiral order from the centre:\n  #  value  3301-v  prime?  index k  dk   |  3301+v prime? index\n");
    int prevk = 0;
    for (int i = 0; i < 16; i++) {
        int v = g[path[i][0]][path[i][1]]; int64_t a = 3301 - (int64_t)v, b = 3301 + (int64_t)v;
        int64_t m = a < 0 ? -a : a;
        int k = isprime(m) ? pindex(m) : -1;
        std::printf(" %2d %6d %7lld  %6s  %7d %4d   | %6lld %6s %5d\n", i, v, (long long)a, isprime(m) ? "yes" : "no", k, k > 0 ? k - prevk : 0,
                    (long long)b, isprime(b) ? "yes" : "no", isprime(b) ? pindex(b) : -1);
        if (k > 0) prevk = k;
    }
    // what Fibonacci-stepped continuation predicts
    std::printf("\nFibonacci-stepped prediction: k = 1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988\n");
    int ks[16] = {1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988};
    std::vector<int64_t> P; for (int64_t x = 2; P.size() < 1000; x++) if (isprime(x)) P.push_back(x);
    for (int i = 0; i < 16; i++) { int64_t p = P[ks[i] - 1]; std::printf("  k=%4d p=%5lld  3301-p=%6lld\n", ks[i], (long long)p, (long long)(3301 - p)); }
    int s5[5][5] = {{434,1311,312,278,966},{204,812,934,280,1071},{626,620,809,620,626},{1071,280,934,812,204},{966,278,312,1311,434}};
    std::printf("\n5x5 square (seg 6 / page 14): row sums");
    for (auto& r : s5) { int s = 0; for (int x : r) s += x; std::printf(" %d", s); }
    std::printf("; col sums"); for (int c = 0; c < 5; c++) { int s = 0; for (int r = 0; r < 5; r++) s += s5[r][c]; std::printf(" %d", s); }
    int d1 = 0, d2 = 0; for (int i = 0; i < 5; i++) { d1 += s5[i][i]; d2 += s5[i][4 - i]; }
    std::printf("; diagonals %d %d\n  primes in square:", d1, d2);
    for (auto& r : s5) for (int x : r) if (isprime(x)) std::printf(" %d", x);
    std::printf("\n");
}
