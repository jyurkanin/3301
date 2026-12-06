// The 256-byte block as a byte lookup table T[0..255] (attempts AM1): do ASCII letters map to letters, printable to
// printable, space and period to letters? Null: the same 256 values shuffled (100,000x), so value frequencies are kept.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include <string>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int digit(char c) { if (c >= '0' && c <= '9') return c - '0'; if (c >= 'A' && c <= 'Z') return c - 'A' + 10; if (c >= 'a' && c <= 'z') return c - 'a' + 36; return -1; }
static bool let(int x) { return std::isalpha(x) && x < 128; }
static bool prn(int x) { return x >= 32 && x < 127; }
static std::string show(int x) { char b[16]; if (prn(x)) std::snprintf(b, sizeof b, "'%c'", x); else std::snprintf(b, sizeof b, "0x%02x", x); return b; }
int main() {
    std::string t = read_file(TR); size_t s0 = t.find("3N-3p-2l"); std::vector<int> T;
    for (size_t i = s0; T.size() < 256 && i + 1 < t.size();) { char a = t[i], b = t[i + 1]; if (a >= '0' && a <= '4' && digit(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { T.push_back(digit(a) * 60 + digit(b)); i += 2; } else i++; }
    auto stats = [](const std::vector<int>& T) { int ll = 0, uu = 0, low = 0, pp = 0, dd = 0; for (int x = 0; x < 256; x++) { if (let(x)) { ll += let(T[x]); uu += std::isupper(x) && std::isupper(T[x]) && T[x] < 128; low += std::islower(x) && std::islower(T[x]) && T[x] < 128; } if (prn(x)) pp += prn(T[x]); if (std::isdigit(x)) dd += std::isdigit(T[x]); } return std::array<int, 5>{ll, uu, low, pp, dd}; };
    auto o = stats(T);
    std::printf("Letters A-Z a-z (52 inputs):\n");
    for (int x = 'A'; x <= 'z'; x++) { if (!let(x)) continue; std::printf("  %c->%-6s%s", x, show(T[x]).c_str(), (x - 'A') % 13 == 12 || x == 'z' ? "\n" : ""); }
    std::printf("\n  space (32) -> %s   period (46) -> %s   comma (44) -> %s   newline (10) -> %s   0 -> %s\n", show(T[32]).c_str(), show(T[46]).c_str(), show(T[44]).c_str(), show(T[10]).c_str(), show(T[0]).c_str());
    std::mt19937 rng(5); const int NS = 100000; std::array<int, 5> ge{}; std::array<double, 5> mu{};
    for (int k = 0; k < NS; k++) { auto X = T; std::shuffle(X.begin(), X.end(), rng); auto q = stats(X); for (int j = 0; j < 5; j++) { ge[j] += q[j] >= o[j]; mu[j] += q[j] / (double)NS; } }
    const char* nm[] = {"letters -> letters (of 52)", "upper -> upper (of 26)", "lower -> lower (of 26)", "printable -> printable (of 95)", "digits -> digits (of 10)"};
    std::printf("\n");
    for (int j = 0; j < 5; j++) std::printf("  %-32s observed %3d   shuffled table mean %5.1f   p(as many) %.4f\n", nm[j], o[j], mu[j], (ge[j] + 1.0) / (NS + 1));
    int sl = let(T[32]) + let(T[46]); double pl = 0; for (int x : T) pl += let(x); pl /= 256;
    std::printf("  space and period both to letters: %s; chance per character %.2f, both %.3f\n", sl == 2 ? "yes" : sl == 1 ? "one of them" : "no", pl, pl * pl);
    // also: does the table map ASCII to ASCII in either direction more than chance
    std::string msg = "within the deep web there exists a page that hashes to"; std::string m2; for (char c : msg) m2 += prn(T[(unsigned char)c]) ? (char)T[(unsigned char)c] : '.';
    std::printf("\n  sample: \"%s\" -> \"%s\"\n", msg.c_str(), m2.c_str());
}
