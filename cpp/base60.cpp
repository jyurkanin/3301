// Decode the 256-token base-60 block in segment 15 (pages 64-66) and characterise the bytes.
#include <cstdio>
#include <cmath>
#include <set>
#include <map>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int digit(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'A' && c <= 'Z') return c - 'A' + 10;
    if (c >= 'a' && c <= 'z') return c - 'a' + 36;
    return -1;
}
int main(int argc, char** argv) {
    std::string t = read_file(TR);
    std::vector<int> v; std::set<char> second;
    for (size_t i = 0; i + 1 < t.size(); i++) {
        char a = t[i], b = t[i + 1];
        bool lb = i == 0 || t[i - 1] == '-' || t[i - 1] == '\n';
        bool rb = i + 2 >= t.size() || t[i + 2] == '-' || t[i + 2] == '/';
        if (lb && rb && a >= '0' && a <= '4' && digit(b) >= 0) { v.push_back(digit(a) * 60 + digit(b)); second.insert(b); i++; }
    }
    // keep only the long block (other 2-char numerals like "18" in the magic square would also match: take the largest run)
    std::printf("tokens matched: %zu; second-digit alphabet size %zu; max second digit %d\n", v.size(), second.size(), digit(*second.rbegin()));
    if (argc > 1) return 0;
    // restrict to the 256 block: find it by position of "3N-3p"
    size_t s = t.find("3N-3p-2l"); std::vector<int> B;
    for (size_t i = s; B.size() < 256 && i + 1 < t.size(); ) {
        char a = t[i], b = t[i + 1];
        if (a >= '0' && a <= '4' && digit(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { B.push_back(digit(a) * 60 + digit(b)); i += 3; }
        else i++;
    }
    std::printf("block: %zu values, min %d max %d\n", B.size(), *std::min_element(B.begin(), B.end()), *std::max_element(B.begin(), B.end()));
    std::map<int, int> h; for (int x : B) h[x]++;
    int distinct = h.size(), maxrep = 0; for (auto& [k, c] : h) maxrep = std::max(maxrep, c);
    double H = 0; for (auto& [k, c] : h) { double p = (double)c / B.size(); H -= p * std::log2(p); }
    std::printf("distinct values %d of 256 (random bytes would give ~162); max repeats %d; entropy %.2f bits (random 256 bytes ~7.2)\n", distinct, maxrep, H);
    int pr = 0; for (int x : B) { bool p = x > 1; for (int d = 2; d * d <= x; d++) if (x % d == 0) p = false; pr += p; }
    std::printf("primes among values: %d (random ~%.0f)\n", pr, 256 * 54.0 / 256);
    std::printf("hex: "); for (int x : B) std::printf("%02x", x); std::printf("\n");
    std::printf("ascii printable fraction: %.2f\n", std::count_if(B.begin(), B.end(), [](int x) { return x >= 32 && x < 127; }) / 256.0);
    std::printf("values mod 29 as runes: %s\n", to_lat([&] { std::vector<int> r; for (int x : B) r.push_back(x % 29); return r; }(), 120).c_str());
    // bit balance
    int ones = 0; for (int x : B) ones += __builtin_popcount(x);
    std::printf("bit ones fraction %.3f\n", ones / 2048.0);
}
