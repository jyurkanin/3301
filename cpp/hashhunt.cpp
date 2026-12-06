// Does any artefact we hold hash to the "An End" SHA-512 value (attempts HH1)? Candidates: the 256-byte block (raw, reversed, nibble-
// swapped, complemented, as decimal / hex / base-60 token text), the hidden text in image 05 (as stored, decoded, reversed, with and without
// newlines), every page scan file whole and its JPEG part, image 05's appended blob, and the four JPEGs inside image 10.
// Each candidate is also tried with a trailing newline. Prints the best leading-byte agreement (random: ~0 bytes).
// Usage: hashhunt <rep: stream> <dir holding 05.tail and 05.txt>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>
#include "sha512.hpp"
using sha::sha512;
typedef std::vector<uint8_t> B;
static B rd(const std::string& p) { std::ifstream in(p, std::ios::binary); return B((std::istreambuf_iterator<char>(in)), {}); }
static B str(const std::string& s) { return B(s.begin(), s.end()); }
int main(int argc, char** argv) {
    const std::string H = "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4";
    B target; for (size_t i = 0; i < H.size(); i += 2) target.push_back(std::stoi(H.substr(i, 2), nullptr, 16));
    std::string s = argv[1], dir = argv[2]; B blk; { size_t p = s.find(':') + 1; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); blk.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    std::vector<std::pair<std::string, B>> C; auto add = [&](std::string n, B b) { C.push_back({n, b}); B r(b.rbegin(), b.rend()); C.push_back({n + " reversed", r}); B nl = b; nl.push_back('\n'); C.push_back({n + " + newline", nl}); };
    add("block raw", blk); { B b = blk; for (auto& c : b) c = (c >> 4) | (c << 4); add("block nibble-swapped", b); } { B b = blk; for (auto& c : b) c = ~c; add("block complemented", b); }
    { std::string d, h, h2, b60; const char* D = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwx"; for (size_t i = 0; i < blk.size(); i++) { char t[8]; d += (i ? " " : "") + std::to_string(blk[i]); std::snprintf(t, sizeof t, "%02x", blk[i]); h += t; std::snprintf(t, sizeof t, "%02X", blk[i]); h2 += t; b60 += D[blk[i] / 60]; b60 += D[blk[i] % 60]; }
        add("block decimal text", str(d)); add("block hex lower", str(h)); add("block hex upper", str(h2)); add("block base-60 tokens", str(b60)); }
    B tail = rd(dir + "/05.tail"); add("image 05 appended blob", tail); B txt = rd(dir + "/05.txt"); add("image 05 square text (as decoded)", txt);
    { B t(txt.rbegin(), txt.rend()); std::string u(t.begin(), t.end()); while (!u.empty() && u.back() == '\n') u.pop_back(); add("image 05 square text (upright, trimmed)", str(u)); add("image 05 square text (upright) + 2 newlines", str(u + "\n\n")); }
    for (int f = 0; f < 75; f++) { char p[200]; std::snprintf(p, sizeof p, "/home/justin/code/3301/data/lp-images/%02d.jpg", f); B b = rd(p); C.push_back({"scan " + std::to_string(f), b}); }
    B s05 = rd("/home/justin/code/3301/data/lp-images/05.jpg"); C.push_back({"scan 05 JPEG part", B(s05.begin(), s05.begin() + 336353)});
    for (int k = 0; k < 4; k++) C.push_back({"image 10 piece " + std::to_string(k), rd(dir + "/p10_" + std::to_string(k) + ".jpg")});
    int best = -1; std::string bn; for (auto& [n, b] : C) { auto h = sha512(b); int m = 0; while (m < 64 && h[m] == target[m]) m++; if (m > best) { best = m; bn = n; } if (m == 64) std::printf("MATCH: %s\n", n.c_str()); }
    std::printf("%zu candidates hashed; best leading-byte agreement %d (%s); a match needs 64\n", C.size(), best, bn.c_str());
}
