// Decode the bytes after the end-of-image marker in a page scan (attempts IMG2). Prints the leading text segment (hex digits whose two
// nibbles are swapped per byte) decoded, then a profile of what follows: byte histogram entropy, any file signatures, and the same
// nibble-swap / byte-reversal readings of the binary part so a reversed or nibble-swapped file can be recognised.
// Usage: jpegtail <file> [out-prefix]
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>
static int hx(int c) { return c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'f' ? c - 'a' + 10 : c >= 'A' && c <= 'F' ? c - 'A' + 10 : -1; }
static double entropy(const std::vector<unsigned char>& v) { double h[256] = {0}; for (auto c : v) h[c]++; double e = 0; for (double x : h) if (x) e -= x / v.size() * std::log2(x / v.size()); return e; }
static void sigs(const char* nm, const std::vector<unsigned char>& v) { struct S { const char* n; const char* m; int l; } T[] = {{"JPEG", "\xFF\xD8\xFF", 3}, {"PNG", "\x89PNG", 4}, {"GIF", "GIF8", 4}, {"ZIP", "PK\x03\x04", 4}, {"GZIP", "\x1F\x8B", 2}, {"PDF", "%PDF", 4}, {"PGP", "-----BEGIN", 10}, {"7z", "7z\xBC\xAF", 4}, {"BZ2", "BZh", 3}, {"RAR", "Rar!", 4}, {"ELF", "\x7F" "ELF", 4}, {"OGG", "OggS", 4}, {"RIFF", "RIFF", 4}, {"MP3-ID3", "ID3", 3}};
    for (auto& s : T) for (size_t i = 0; i + s.l <= v.size(); i++) if (!std::memcmp(&v[i], s.m, s.l)) { std::printf("  %s: %s signature at %zu\n", nm, s.n, i); break; } }
int main(int argc, char** argv) {
    std::ifstream in(argv[1], std::ios::binary); std::vector<unsigned char> d((std::istreambuf_iterator<char>(in)), {}); std::string pre = argc > 2 ? argv[2] : "";
    size_t i = 0; while (i < d.size() && (d[i] == '\n' || d[i] == '\r')) i++; size_t hs = i; while (i < d.size() && hx(d[i]) >= 0) i++; size_t he = i;
    std::printf("blob %zu bytes; leading newlines %zu; hex run %zu..%zu (%zu digits)\n", d.size(), hs, hs, he, he - hs);
    std::string txt; for (size_t k = hs; k + 1 < he; k += 2) txt += (char)(hx(d[k + 1]) * 16 + hx(d[k])); // nibble-swapped
    std::printf("hex run decoded (nibbles swapped):\n----\n%s\n----\n", txt.c_str());
    std::vector<unsigned char> rest(d.begin() + he, d.end()); std::printf("after the hex run: %zu bytes, first 32:", rest.size()); for (size_t k = 0; k < 32 && k < rest.size(); k++) std::printf(" %02x", rest[k]); std::printf("\n  entropy %.3f bits/byte\n", entropy(rest));
    std::vector<unsigned char> sw(rest), rv(rest.rbegin(), rest.rend()), rvsw; for (auto& c : sw) c = (c >> 4) | (c << 4); rvsw = rv; for (auto& c : rvsw) c = (c >> 4) | (c << 4);
    sigs("as is", rest); sigs("nibble-swapped", sw); sigs("byte-reversed", rv); sigs("reversed + nibble-swapped", rvsw);
    std::printf("  last 32 as is:"); for (size_t k = rest.size() > 32 ? rest.size() - 32 : 0; k < rest.size(); k++) std::printf(" %02x", rest[k]); std::printf("\n");
    if (!pre.empty()) { auto wr = [&](const std::string& n, const std::vector<unsigned char>& v) { std::ofstream o(pre + n, std::ios::binary); o.write((const char*)v.data(), v.size()); };
        wr(".rest", rest); wr(".rest.swap", sw); wr(".rest.rev", rv); wr(".rest.revswap", rvsw); std::ofstream t(pre + ".txt"); t << txt; }
}
