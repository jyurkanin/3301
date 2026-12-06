// Is the 256-byte block a known binary format once undone the way image 05 hides its data (attempts BF1)? Image 05 stores the 1033
// square as a byte-reversed file with nibble-swapped hex, so the creators use these transforms. Variants of the block: as is, bytes
// reversed, nibbles swapped, both, bits reversed in each byte, complemented, and each 64-byte quarter reversed. For each, structure checks
// that random bytes almost never pass: an OpenPGP packet chain that consumes exactly 256 bytes, a DER TLV tree that consumes exactly 256,
// zlib / raw deflate / gzip decompression via zlib, and a list of file signatures. Also printable share and the longest printable run.
// Usage: blockfmt <rep: stream>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <vector>
#include <zlib.h>
typedef std::vector<unsigned char> B;
// OpenPGP: returns bytes consumed by a chain of well-formed packets from 0 (stops at the first malformed header)
static size_t pgpChain(const B& b, std::string& tags) { size_t i = 0;
    while (i < b.size()) { unsigned h = b[i]; if (!(h & 0x80)) break; size_t len, hl; int tag;
        if (h & 0x40) { tag = h & 0x3F; if (i + 1 >= b.size()) break; unsigned l0 = b[i + 1]; if (l0 < 192) { len = l0; hl = 2; } else if (l0 < 224) { if (i + 2 >= b.size()) break; len = ((l0 - 192) << 8) + b[i + 2] + 192; hl = 3; } else if (l0 == 255) { if (i + 5 >= b.size()) break; len = (size_t)b[i + 2] << 24 | b[i + 3] << 16 | b[i + 4] << 8 | b[i + 5]; hl = 6; } else break; }
        else { tag = (h >> 2) & 0xF; int lt = h & 3; if (lt == 3) { len = b.size() - i - 1; hl = 1; } else { int n = 1 << lt; if (i + n >= b.size()) break; len = 0; for (int k = 0; k < n; k++) len = len << 8 | b[i + 1 + k]; hl = 1 + n; } }
        if (tag == 0 || i + hl + len > b.size()) break; tags += std::to_string(tag) + "(" + std::to_string(len) + ") "; i += hl + len; }
    return i; }
// DER: parse one TLV at i, recursing into constructed types; returns end or 0 on error
static size_t der(const B& b, size_t i, int depth) { if (i + 2 > b.size() || depth > 20) return 0; unsigned t = b[i]; if ((t & 0x1F) == 0x1F) return 0; size_t l = b[i + 1], p = i + 2;
    if (l & 0x80) { int n = l & 0x7F; if (n == 0 || n > 2 || p + n > b.size()) return 0; l = 0; for (int k = 0; k < n; k++) l = l << 8 | b[p++]; if (l < 128) return 0; }
    size_t e = p + l; if (e > b.size()) return 0; if (t & 0x20) { size_t q = p; while (q < e) { size_t r = der(b, q, depth + 1); if (!r) return 0; q = r; } if (q != e) return 0; } return e; }
static int inflateTry(const B& b, int wbits, size_t& out) { z_stream z{}; if (inflateInit2(&z, wbits) != Z_OK) return -99; unsigned char buf[1 << 16]; z.next_in = (Bytef*)b.data(); z.avail_in = b.size(); z.next_out = buf; z.avail_out = sizeof buf;
    int r = inflate(&z, Z_FINISH); out = z.total_out; inflateEnd(&z); return r; }
int main(int argc, char** argv) { std::string s = argv[1]; B blk; { size_t p = s.find(':') + 1; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); blk.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    std::printf("block: %zu bytes\n\n", blk.size());
    auto nib = [](unsigned char c) { return (unsigned char)((c >> 4) | (c << 4)); }; auto brev = [](unsigned char c) { unsigned char r = 0; for (int k = 0; k < 8; k++) if (c >> k & 1) r |= 1 << (7 - k); return r; };
    std::vector<std::pair<std::string, B>> V; auto add = [&](std::string n, B b) { V.push_back({n, b}); B r(b.rbegin(), b.rend()); V.push_back({n + " + bytes reversed", r}); };
    add("as is", blk); { B b = blk; for (auto& c : b) c = nib(c); add("nibble-swapped", b); } { B b = blk; for (auto& c : b) c = brev(c); add("bit-reversed", b); } { B b = blk; for (auto& c : b) c = ~c; add("complemented", b); }
    { B b; for (int q = 0; q < 4; q++) for (int i = 63; i >= 0; i--) b.push_back(blk[q * 64 + i]); add("quarters reversed", b); }
    { B b = blk; for (size_t i = 0; i + 1 < b.size(); i += 2) std::swap(b[i], b[i + 1]); add("byte pairs swapped", b); }
    const struct { const char* n; const char* m; int l; } SIG[] = {{"JPEG", "\xFF\xD8\xFF", 3}, {"PNG", "\x89PNG", 4}, {"GIF", "GIF8", 4}, {"ZIP", "PK\x03\x04", 4}, {"GZIP", "\x1F\x8B", 2}, {"BZ2", "BZh", 3}, {"7z", "7z\xBC\xAF", 4}, {"XZ", "\xFD" "7zXZ", 5}, {"PDF", "%PDF", 4}, {"ELF", "\x7F" "ELF", 4}, {"OGG", "OggS", 4}, {"ARMOR", "-----", 5}, {"Salted__ (openssl enc)", "Salted__", 8}};
    std::printf("%-36s %6s %7s %-28s %-10s %-14s %s\n", "variant", "print", "maxrun", "OpenPGP chain (bytes: tags)", "DER", "zlib/raw/gzip", "signature");
    for (auto& [n, b] : V) { int pr = 0, run = 0, mr = 0; for (auto c : b) { bool p = c >= 32 && c < 127; pr += p; run = p ? run + 1 : 0; mr = std::max(mr, run); }
        std::string tags; size_t pg = pgpChain(b, tags); size_t de = der(b, 0, 0); size_t o1, o2, o3; int z1 = inflateTry(b, 15, o1), z2 = inflateTry(b, -15, o2), z3 = inflateTry(b, 31, o3);
        std::string sig = "-"; for (auto& g : SIG) if (!std::memcmp(b.data(), g.m, g.l)) sig = g.n;
        char zb[60]; std::snprintf(zb, sizeof zb, "%d/%d(%zu)/%d", z1, z2, o2, z3);
        std::printf("%-36s %6.2f %7d %3zu: %-23.23s %-10s %-14s %s\n", n.c_str(), pr / 256.0, mr, pg, tags.c_str(), de == b.size() ? "FULL" : de ? ("part " + std::to_string(de)).c_str() : "no", zb, sig.c_str()); }
    std::printf("\nzlib codes: 1 = stream end (valid), -3 = data error, -5 = needs more input (valid so far). raw deflate output bytes in ().\n");
    std::printf("OpenPGP: a random first byte starts a well-formed packet about half the time, so only a chain to exactly 256 bytes means anything.\n");
}
