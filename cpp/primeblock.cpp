// The segment-15 base-60 block (256 tokens = 256 bytes) as one big number in several readings: is any prime?
// Also per-row (8 tokens) and per-page pieces, and the unsolved word count (with/without page breaks splitting words).
#include <algorithm>
#include <cstdio>
#include <gmp.h>
#include <set>
#include <string>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int digit(char c) { if (c >= '0' && c <= '9') return c - '0'; if (c >= 'A' && c <= 'Z') return c - 'A' + 10; if (c >= 'a' && c <= 'z') return c - 'a' + 36; return -1; }
static void report(const char* name, mpz_t n) { int pr = mpz_probab_prime_p(n, 40); mpz_t m; mpz_init_set(m, n); std::string f;
    for (unsigned long p : {2UL, 3UL, 5UL, 7UL, 11UL, 13UL}) while (mpz_divisible_ui_p(m, p)) { mpz_divexact_ui(m, m, p); f += " " + std::to_string(p); }
    std::printf("  %-52s %5zu bits  %s%s\n", name, mpz_sizeinbase(n, 2), pr ? (pr == 2 ? "PRIME" : "PROBABLY PRIME") : "not prime", pr ? "" : (" (small factors:" + (f.empty() ? std::string(" none <= 13") : f) + ")").c_str()); mpz_clear(m); }
int main() {
    std::string t = read_file(TR); size_t s = t.find("3N-3p-2l"); std::vector<int> B, D1, D2, row, page; int r = 0, pg = 0;
    for (size_t i = s; B.size() < 256 && i + 1 < t.size();) { char a = t[i], b = t[i + 1];
        if (t[i] == '/') { r++; i++; continue; } if (t[i] == '%') { pg++; i++; continue; }
        if (a >= '0' && a <= '4' && digit(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { B.push_back(digit(a) * 60 + digit(b)); D1.push_back(digit(a)); D2.push_back(digit(b)); row.push_back(r); page.push_back(pg); i += 2; } else i++; }
    { int p0 = -1 + std::count(t.begin(), t.begin() + s, '%'); std::printf("block starts on transcription page %d (unsolved page %d), (the file header contains one extra %% sign, subtracted)\n", p0, p0 - 15); }
    std::printf("block: %zu tokens, %d text rows, %d page breaks inside\n\nWHOLE BLOCK as one number:\n", B.size(), row.back() + 1, page.back());
    mpz_t n; mpz_init(n);
    auto bytes = [&](std::vector<int> v, int base) { mpz_set_ui(n, 0); for (int x : v) { mpz_mul_ui(n, n, base); mpz_add_ui(n, n, x); } };
    auto rev = [](std::vector<int> v) { std::reverse(v.begin(), v.end()); return v; };
    auto dec = [&](const std::vector<int>& v, bool pad) { std::string d; for (int x : v) { char b[8]; std::snprintf(b, sizeof b, pad ? "%03d" : "%d", x); d += b; } mpz_set_str(n, d.c_str(), 10); };
    std::vector<int> comp; for (int x : B) comp.push_back(255 - x);
    std::vector<int> digs; for (size_t i = 0; i < B.size(); i++) { digs.push_back(D1[i]); digs.push_back(D2[i]); }
    bytes(B, 256); report("bytes, base 256, first byte most significant", n);
    bytes(rev(B), 256); report("bytes, base 256, last byte most significant", n);
    bytes(digs, 60); report("512 base-60 digits as one base-60 number", n);
    bytes(rev(digs), 60); report("same, digits reversed", n);
    bytes(B, 3600); report("tokens as base-3600 digits (= base-60 pairs)", n);
    dec(B, false); report("byte values written in decimal, concatenated", n);
    dec(rev(B), false); report("same, reversed order", n);
    dec(B, true); report("byte values as 3-digit decimal, concatenated", n);
    bytes(comp, 256); report("complemented bytes (255 - b), base 256", n);
    { mpz_t m; mpz_init(m); bytes(B, 256); for (int b = 0; b < 2048; b++) if (mpz_tstbit(n, b)) mpz_setbit(m, 2047 - b); report("all 2048 bits reversed", m); mpz_clear(m); }
    { bytes(B, 256); mpz_sub_ui(n, n, 1); report("bytes base 256, minus 1", n); bytes(B, 256); mpz_add_ui(n, n, 1); report("bytes base 256, plus 1", n); }
    { bytes(B, 256); mpz_t q; mpz_init(q); mpz_nextprime(q, n); mpz_sub(q, q, n); gmp_printf("  distance to the next prime above (base 256): %Zd (typical gap ~ ln N = %.0f)\n", q, 2048 * 0.6931); mpz_clear(q); }
    std::printf("\nPIECES:\n");
    int rp = 0, rows = row.back() + 1; for (int k = 0; k < rows; k++) { std::vector<int> v; for (size_t i = 0; i < B.size(); i++) if (row[i] == row.front() + k) v.push_back(B[i]); if (v.empty()) continue; bytes(v, 256); rp += mpz_probab_prime_p(n, 30) > 0; }
    std::printf("  %d of %d text rows (8 bytes = 64-bit numbers) are prime; random odd/even 64-bit numbers: ~%.1f expected\n", rp, rows, rows / (64 * 0.6931));
    for (int p = 0; p <= page.back(); p++) { std::vector<int> v; for (size_t i = 0; i < B.size(); i++) if (page[i] == p) v.push_back(B[i]); bytes(v, 256); char l[64]; std::snprintf(l, sizeof l, "page part %d (%zu bytes), base 256", p + 1, v.size()); report(l, n); }
    for (int q = 0; q < 4; q++) { std::vector<int> v(B.begin() + 64 * q, B.begin() + 64 * q + 64); bytes(v, 256); char l[64]; std::snprintf(l, sizeof l, "quarter %d (64 bytes = 512 bits), base 256", q + 1); report(l, n); }
    for (int q = 0; q < 2; q++) { std::vector<int> v(B.begin() + 128 * q, B.begin() + 128 * q + 128); bytes(v, 256); char l[64]; std::snprintf(l, sizeof l, "half %d (128 bytes = 1024 bits), base 256", q + 1); report(l, n); }
    // word counts
    Corpus C(TR); long words = 0, runes = 0; std::printf("\nWORDS in the unsolved text (word = run of runes between separators):\n");
    for (int sg = 7; sg <= 15; sg++) { auto [a, b] = C.seg_range(sg); std::set<int> w; for (int i = a; i < b; i++) w.insert(C.word[i]); std::printf("  segment %2d: %4zu words, %5d runes\n", sg, w.size(), b - a); words += w.size(); runes += b - a; }
    // words split by a page break with no separator on either side
    long split = 0; { auto cps = utf8_decode(t.substr(t.find("\n\n") + 2)); int sg = 0; int lastKind = 0; bool pending = false; for (uint32_t ch : cps) { int ri = rune_index(ch);
        if (ri >= 0) { if (pending && lastKind == 1 && sg >= 7 && sg <= 15) split++; pending = false; lastKind = 1; }
        else if (ch == '%') { pending = true; } else if (ch == '/' || ch == '\n' || ch == '\r') {} else { if (ch == '$') sg++; lastKind = 2; pending = false; } } }
    std::printf("  TOTAL: %ld words, %ld runes (mean %.2f)\n  page breaks that fall inside a word (rune on both sides, no separator): %ld -> %ld words if those are joined\n", words, runes, (double)runes / words, split, words - split);
}
