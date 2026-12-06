// Split a file into its concatenated JPEG streams (SOI..EOI, walking the marker structure so that FFD9 inside data is not mistaken)
// and report, for each piece, its size and whether it is byte-identical to the start of any page scan (attempts IMG2).
// Usage: jpegsplit <file> [out-prefix]
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>
typedef std::vector<unsigned char> B;
static B rd(const std::string& p) { std::ifstream in(p, std::ios::binary); return B((std::istreambuf_iterator<char>(in)), {}); }
static size_t jpegEnd(const B& d, size_t s) { // returns index after EOI, or 0
    if (s + 4 > d.size() || d[s] != 0xFF || d[s + 1] != 0xD8) return 0; size_t i = s + 2;
    while (i + 2 <= d.size()) { if (d[i] != 0xFF) return 0; unsigned m = d[i + 1]; if (m == 0xFF) { i++; continue; } if (m == 0xD9) return i + 2; if (i + 4 > d.size()) return 0;
        size_t len = (d[i + 2] << 8) | d[i + 3]; if (m == 0xDA) { size_t j = i + 2 + len; while (j + 1 < d.size() && !(d[j] == 0xFF && d[j + 1] != 0 && !(d[j + 1] >= 0xD0 && d[j + 1] <= 0xD7))) j++; i = j; continue; } i += 2 + len; }
    return 0; }
int main(int argc, char** argv) { B d = rd(argv[1]); std::vector<B> pages(75); for (int f = 0; f < 75; f++) { char p[200]; std::snprintf(p, sizeof p, "/home/justin/code/3301/data/lp-images/%02d.jpg", f); pages[f] = rd(p); }
    size_t s = 0; int n = 0;
    while (s < d.size()) { size_t e = jpegEnd(d, s); if (!e) { std::printf("piece at %zu: not a JPEG; %zu bytes remain, first:", s, d.size() - s); for (size_t k = s; k < s + 16 && k < d.size(); k++) std::printf(" %02x", d[k]); std::printf("\n"); break; }
        std::string match = "no scan"; for (int f = 0; f < 75; f++) { size_t L = e - s; size_t pl = jpegEnd(pages[f], 0); if (pl == L && !std::memcmp(&pages[f][0], &d[s], L)) { match = "identical to the JPEG part of scan " + std::to_string(f); break; } }
        std::printf("piece %d: bytes %zu..%zu (%zu) %s\n", n, s, e, e - s, match.c_str());
        if (argc > 2) { std::ofstream o(std::string(argv[2]) + "_" + std::to_string(n) + ".jpg", std::ios::binary); o.write((const char*)&d[s], e - s); }
        n++; s = e; } }
