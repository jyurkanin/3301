// Emit the base-60 block as a rep: key name, and XOR it with the 'An End' hash (repeated) to look for structure.
#include <cstdio>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int digit(char c) { if (c >= '0' && c <= '9') return c - '0'; if (c >= 'A' && c <= 'Z') return c - 'A' + 10; if (c >= 'a' && c <= 'z') return c - 'a' + 36; return -1; }
int main(int argc, char** argv) {
    std::string t = read_file(TR);
    size_t s = t.find("3N-3p-2l"); std::vector<int> B;
    for (size_t i = s; B.size() < 256;) { char a = t[i], b = t[i + 1];
        if (a >= '0' && a <= '4' && digit(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { B.push_back(digit(a) * 60 + digit(b)); i += 3; } else i++; }
    std::string mode = argc > 1 ? argv[1] : "xor";
    if (mode == "names") {  // forward, reversed
        std::string f = "rep", r = "rep"; for (int x : B) f += ":" + std::to_string(x); for (int i = 255; i >= 0; i--) r += ":" + std::to_string(B[i]);
        std::printf("%s,%s\n", f.c_str(), r.c_str()); return 0;
    }
    // hash from segment 16 (lines ending in '/', hex)
    size_t h = t.find("36367763ab"); std::string hex;
    for (size_t i = h; hex.size() < 128 && i < t.size(); i++) { char c = t[i]; if (isxdigit((unsigned char)c)) hex += c; }
    std::vector<int> H; for (int i = 0; i < 64; i++) H.push_back(std::stoi(hex.substr(2 * i, 2), nullptr, 16));
    std::printf("hash (%zu hex chars): %s\n", hex.size(), hex.c_str());
    for (int rev = 0; rev < 2; rev++) {
        std::vector<int> X; int pr = 0;
        for (int i = 0; i < 256; i++) { int x = B[rev ? 255 - i : i] ^ H[i % 64]; X.push_back(x); pr += x >= 32 && x < 127; }
        std::printf("XOR with hash x4 (%s): printable %.2f  ", rev ? "block reversed" : "forward", pr / 256.0);
        for (int i = 0; i < 64; i++) std::printf("%c", X[i] >= 32 && X[i] < 127 ? X[i] : '.'); std::printf("\n");
    }
    // XOR of the four 64-byte quarters with each other (if the block = M xor (K repeated), quarters' XOR cancels K)
    for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++) {
        int pr = 0, zero = 0; for (int i = 0; i < 64; i++) { int x = B[a * 64 + i] ^ B[b * 64 + i]; pr += x >= 32 && x < 127; zero += x == 0; }
        std::printf("quarter %d xor %d: printable %.2f zeros %d\n", a, b, pr / 64.0, zero);
    }
}
