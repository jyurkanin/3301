// "Either the words or their numbers": every word replaced by its Gematria Primus sum (attempts WSUM1).
// Unsolved cipher words vs the same runes re-dealt into the same word lengths (1,000x); controls: solved cipher words,
// solved plaintext words. Tests: share of prime sums, share of emirp sums, sums mod 29 (chi-square), and the sums mod 29
// read as a rune stream (IoC, 4-gram score). Also the two squares' cells mod 29 as runes.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static bool isp(long n) { if (n < 2) return false; for (long d = 2; d * d <= n; d++) if (n % d == 0) return false; return true; }
static long rev(long n) { long r = 0; while (n) { r = r * 10 + n % 10; n /= 10; } return r; }
int main() {
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    struct T { const char* name; std::vector<int> R, L; };
    std::vector<T> texts(3); texts[0].name = "unsolved cipher"; texts[1].name = "solved cipher"; texts[2].name = "solved plaintext";
    for (int s : {7, 8, 9, 10, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) texts[0].L.push_back(0); texts[0].L.back()++; texts[0].R.push_back(C.runes[i]); } }
    for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) texts[1].L.push_back(0); texts[1].L.back()++; texts[1].R.push_back(C.runes[i]); } }
    texts[2].L = texts[1].L; texts[2].R = stream("lp_plain", texts[1].R.size());
    auto sums = [](const std::vector<int>& R, const std::vector<int>& L) { std::vector<long> s; size_t k = 0; for (int len : L) { long t = 0; for (int j = 0; j < len; j++) t += GP[R[k + j]]; s.push_back(t); k += len; } return s; };
    auto stats = [&](const std::vector<long>& S) { double pr = 0, em = 0; std::vector<double> h(29, 0); for (long x : S) { pr += isp(x); em += isp(x) && isp(rev(x)) && rev(x) != x; h[x % 29]++; } double n = S.size(), chi = 0; for (double c : h) chi += (c - n / 29) * (c - n / 29) / (n / 29);
        double ic = 0; for (double c : h) ic += c * (c - 1); ic = ic / (n * (n - 1)) * 29; double sc = 0; int A = 0, B = 0, D = 0, m = 0; for (long x : S) { int r = x % 29; sc += lm.lp(m, A, B, D, r); A = B; B = D; D = r; if (m < 3) m++; }
        return std::array<double, 5>{pr / n, em / n, chi, ic, sc / n}; };
    const char* sn[] = {"share of prime sums", "share of emirp sums", "sums mod 29: chi-square (28 df)", "sums mod 29: IoC (x29)", "sums mod 29 as runes: 4-gram"};
    std::mt19937 rng(41);
    for (auto& t : texts) { auto S = sums(t.R, t.L); auto o = stats(S); std::vector<std::array<double, 5>> nul;
        for (int k = 0; k < 1000; k++) { auto R = t.R; std::shuffle(R.begin(), R.end(), rng); nul.push_back(stats(sums(R, t.L))); }
        std::printf("\n%s (%zu words). Null: same runes re-dealt into the same word lengths.\n", t.name, S.size());
        for (int j = 0; j < 5; j++) { double m = 0, s = 0; for (auto& q : nul) m += q[j]; m /= nul.size(); for (auto& q : nul) s += (q[j] - m) * (q[j] - m); s = std::sqrt(s / nul.size()); int ge = 0, le = 0; for (auto& q : nul) { ge += q[j] >= o[j]; le += q[j] <= o[j]; }
            std::printf("  %-34s %8.4f   null %8.4f ± %.4f   z %+6.2f   p(two-sided) %.3f\n", sn[j], o[j], m, s, (o[j] - m) / s, std::min(1.0, 2.0 * (std::min(ge, le) + 1.0) / 1001)); }
        std::printf("  first 30 sums: "); for (int i = 0; i < 30; i++) std::printf("%ld ", S[i]); std::printf("\n  as runes (sum mod 29): "); for (int i = 0; i < 40; i++) std::printf("%s", LAT[S[i] % 29]); std::printf("\n"); }
    std::printf("\nSQUARES, cells mod 29 as runes (row order):\n");
    long q1[25] = {272, 138, 341, 131, 151, 366, 199, 130, 320, 18, 226, 245, 91, 245, 226, 18, 320, 130, 199, 366, 151, 131, 341, 138, 272};
    long q2[25] = {434, 1311, 312, 278, 966, 204, 812, 934, 280, 1071, 626, 620, 809, 620, 626, 1071, 280, 934, 812, 204, 966, 278, 312, 1311, 434};
    for (auto [nm, q] : {std::make_pair("1033 square", q1), std::make_pair("3301 square", q2)}) { std::printf("  %s: ", nm); for (int i = 0; i < 25; i++) std::printf("%s%s", LAT[q[i] % 29], i % 5 == 4 ? " | " : "."); std::printf("\n"); }
}
