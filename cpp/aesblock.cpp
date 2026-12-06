// The 256-byte block as block-cipher ciphertext under a passphrase from the solved text (attempts AES1). Passphrases: every solved word and
// 1-3-word phrase (Latin transliteration; upper and lower; with and without spaces) plus Cicada vocabulary and numbers (as XB1). Key
// derivations: MD5 -> AES-128; SHA-256 -> AES-256; SHA-512 first 16 / 32 bytes; the raw passphrase zero-padded to 16 / 32; OpenSSL
// EVP_BytesToKey(MD5, no salt) -> AES-256 key + IV (the legacy `openssl enc` default); the An End hash itself (key = first 32 bytes,
// IV = next 16). Ciphers AES-128/256 (ECB, CBC, CFB, OFB, CTR), Camellia, 3DES, ChaCha20, and via the legacy provider Blowfish, CAST5 (GPG's old default), IDEA; IV = zero, = derived, or = the block's first 16 bytes (then 240 bytes
// decrypted). Block as is, bytes reversed, and nibble-swapped (the image-05 transforms).
// Score: printable ASCII share; also UTF-8 rune share (plaintext could be runes) and valid PKCS#7 padding on the last block.
// Null: the same derivations and modes from random passphrases.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include <set>
#include <openssl/evp.h>
#include <openssl/sha.h>
#include <openssl/md5.h>
#include <openssl/provider.h>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
typedef std::vector<unsigned char> VB;
struct Sc { double pr = 0; double rune = 0; int pad = 0; std::string desc, txt; };
static VB dec(const EVP_CIPHER* c, const VB& key, const VB& iv, const VB& ct) { VB out(ct.size() + 32); int l1 = 0, l2 = 0; EVP_CIPHER_CTX* x = EVP_CIPHER_CTX_new();
    EVP_DecryptInit_ex(x, c, nullptr, key.data(), iv.empty() ? nullptr : iv.data()); EVP_CIPHER_CTX_set_padding(x, 0); EVP_DecryptUpdate(x, out.data(), &l1, ct.data(), ct.size()); EVP_DecryptFinal_ex(x, out.data() + l1, &l2); EVP_CIPHER_CTX_free(x); out.resize(l1 + l2); return out; }
static void score(const VB& p, Sc& s) { int pr = 0, ru = 0; for (size_t i = 0; i < p.size(); i++) { unsigned char c = p[i]; pr += (c >= 32 && c < 127) || c == 10 || c == 13 || c == 9; if (c == 0xE1 && i + 2 < p.size() && (p[i + 1] == 0x9A || p[i + 1] == 0x9B)) ru++; }
    s.pr = (double)pr / p.size(); s.rune = 3.0 * ru / p.size(); int n = p.empty() ? 0 : p.back(); s.pad = 0; if (n >= 1 && n <= 16 && (int)p.size() >= n) { bool ok = true; for (int k = 0; k < n; k++) ok &= p[p.size() - 1 - k] == n; s.pad = ok ? n : 0; } }
int main(int argc, char** argv) { OSSL_PROVIDER_load(nullptr, "legacy"); OSSL_PROVIDER_load(nullptr, "default"); VB B; { std::string s = argv[1]; size_t p = s.find(':') + 1; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); B.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    Corpus C(TR); auto PL = stream("lp_plain", 3000);
    std::vector<std::string> words; { size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { words.push_back(cur); cur.clear(); } cur += LAT[PL[k++]]; } words.push_back(cur); } }
    std::set<std::string> phr; auto up = [](std::string s) { for (auto& c : s) c = std::toupper(c); return s; };
    for (size_t i = 0; i < words.size(); i++) for (int L = 1; L <= 3 && i + L <= words.size(); L++) { std::string a, b; for (int j = 0; j < L; j++) { a += (j ? " " : "") + words[i + j]; b += words[i + j]; } for (auto& x : {a, b}) { phr.insert(x); phr.insert(up(x)); } }
    for (std::string x : {"3301", "1033", "cicada", "cicada3301", "liber primus", "liberprimus", "instar", "emergence", "parable", "circumference", "circumferences", "divinity", "koan", "a koan", "an end", "some wisdom", "an instruction", "a warning", "welcome", "the primes are sacred", "the totient function is sacred", "all things should be encrypted", "know this", "self reliance", "interconnectedness", "deep web", "pilgrim", "onion", "tor", "gematria primus", "mobius", "obscura", "aethereal", "shadows", "cabal", "buffers", "mournful", "void", "carnal", "analog", "form", "firfumferenfe", "welcome pilgrim", "question all things", "3301 1033", "1033 3301", "cicada 3301"}) { phr.insert(x); phr.insert(up(x)); }
    std::vector<std::string> P(phr.begin(), phr.end()); std::printf("%zu passphrases\n", P.size());
    std::vector<std::pair<std::string, VB>> blocks; { blocks.push_back({"as is", B}); VB r(B.rbegin(), B.rend()); blocks.push_back({"reversed", r}); VB n = B; for (auto& c : n) c = (c >> 4) | (c << 4); blocks.push_back({"nibble-swapped", n}); }
    struct M { const char* n; const EVP_CIPHER* (*f)(); int kl; } MODES[] = {{"aes-128-ecb", EVP_aes_128_ecb, 16}, {"aes-128-cbc", EVP_aes_128_cbc, 16}, {"aes-128-cfb", EVP_aes_128_cfb128, 16}, {"aes-128-ofb", EVP_aes_128_ofb, 16}, {"aes-128-ctr", EVP_aes_128_ctr, 16},
        {"aes-256-ecb", EVP_aes_256_ecb, 32}, {"aes-256-cbc", EVP_aes_256_cbc, 32}, {"aes-256-cfb", EVP_aes_256_cfb128, 32}, {"aes-256-ofb", EVP_aes_256_ofb, 32}, {"aes-256-ctr", EVP_aes_256_ctr, 32},
        {"camellia-128-cbc", EVP_camellia_128_cbc, 16}, {"camellia-256-cbc", EVP_camellia_256_cbc, 32}, {"camellia-128-ecb", EVP_camellia_128_ecb, 16}, {"des-ede3-cbc", EVP_des_ede3_cbc, 24}, {"des-ede3-ecb", EVP_des_ede3_ecb, 24},
        {"chacha20", EVP_chacha20, 32}, {"bf-cbc", EVP_bf_cbc, 16}, {"bf-ecb", EVP_bf_ecb, 16}, {"bf-cfb", EVP_bf_cfb64, 16}, {"cast5-cbc", EVP_cast5_cbc, 16}, {"cast5-ecb", EVP_cast5_ecb, 16}, {"cast5-cfb", EVP_cast5_cfb64, 16}, {"idea-cbc", EVP_idea_cbc, 16}, {"idea-cfb", EVP_idea_cfb64, 16}};
    // derived (key, iv) candidates for a passphrase
    auto derive = [&](const std::string& s, std::vector<std::tuple<std::string, VB, VB>>& out) { out.clear(); const unsigned char* m = (const unsigned char*)s.data(); unsigned char h[64];
        MD5(m, s.size(), h); out.push_back({"md5", VB(h, h + 16), VB()}); SHA256(m, s.size(), h); out.push_back({"sha256", VB(h, h + 32), VB()}); SHA512(m, s.size(), h); out.push_back({"sha512[:32]", VB(h, h + 32), VB(h + 32, h + 48)});
        VB raw(s.begin(), s.end()); raw.resize(32, 0); out.push_back({"raw", raw, VB()});
        unsigned char k[32], iv[16]; EVP_BytesToKey(EVP_aes_256_cbc(), EVP_md5(), nullptr, m, s.size(), 1, k, iv); out.push_back({"BytesToKey-md5", VB(k, k + 32), VB(iv, iv + 16)});
        EVP_BytesToKey(EVP_aes_256_cbc(), EVP_sha256(), nullptr, m, s.size(), 1, k, iv); out.push_back({"BytesToKey-sha256", VB(k, k + 32), VB(iv, iv + 16)}); };
    auto runOne = [&](const std::string& pname, const std::vector<std::tuple<std::string, VB, VB>>& ks, Sc& best, Sc& bestRune, int& padHits) {
        for (auto& [bn, blk] : blocks) for (auto& [dn, key, div] : ks) for (auto& md : MODES) { VB k = key; k.resize(md.kl, 0); bool ecb = std::string(md.n).find("ecb") != std::string::npos;
            for (int ivm = 0; ivm < (ecb ? 1 : 3); ivm++) { if (ivm == 1 && div.empty()) continue; VB iv(16, 0), ct = blk; if (ivm == 1) iv = div; if (ivm == 2) { iv.assign(blk.begin(), blk.begin() + 16); ct.assign(blk.begin() + 16, blk.end()); }
                VB p = dec(md.f(), k, ecb ? VB() : iv, ct); Sc s; score(p, s); bool cbcish = ecb || std::string(md.n).find("cbc") != std::string::npos; if (cbcish && s.pad >= 2) padHits++;
                if (s.pr > best.pr || s.rune > bestRune.rune) { char d[300]; std::snprintf(d, sizeof d, "%s | %s | %s | %s | iv %s", pname.c_str(), bn.c_str(), dn.c_str(), md.n, ivm == 0 ? "zero" : ivm == 1 ? "derived" : "first block");
                    std::string t; for (size_t i = 0; i < 60 && i < p.size(); i++) t += (p[i] >= 32 && p[i] < 127) ? (char)p[i] : '.'; s.desc = d; s.txt = t; if (s.pr > best.pr) best = s; if (s.rune > bestRune.rune) bestRune = s; } } } };
    Sc best, bestRune; int padHits = 0; std::vector<std::tuple<std::string, VB, VB>> ks;
    for (auto& s : P) { derive(s, ks); runOne(s, ks, best, bestRune, padHits); }
    { const char* h = "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"; VB hb; for (int i = 0; i < 128; i += 2) { char t[3] = {h[i], h[i + 1], 0}; hb.push_back(strtol(t, nullptr, 16)); }
        ks = {{"An End hash [0:32]/[32:48]", VB(hb.begin(), hb.begin() + 32), VB(hb.begin() + 32, hb.begin() + 48)}, {"An End hash [32:64]/[0:16]", VB(hb.begin() + 32, hb.end()), VB(hb.begin(), hb.begin() + 16)}}; runOne("An End hash", ks, best, bestRune, padHits); }
    std::printf("real: best printable %.3f [%s]\n   %s\n      best rune-UTF8 share %.3f [%s]\n      PKCS#7 padding >= 2 in ECB/CBC decrypts: %d\n", best.pr, best.desc.c_str(), best.txt.c_str(), bestRune.rune, bestRune.desc.c_str(), padHits);
    std::mt19937 rng(77); Sc nb, nr; int np = 0; for (size_t i = 0; i < P.size(); i++) { std::string s; int L = 4 + rng() % 16; for (int j = 0; j < L; j++) s += (char)('a' + rng() % 26); derive(s, ks); runOne(s, ks, nb, nr, np); }
    std::printf("null (%zu random passphrases): best printable %.3f, best rune share %.3f, padding hits %d\n(English text decrypts to ~1.00 printable)\n", P.size(), nb.pr, nr.rune, np);
    // control: encrypt English under one passphrase / mode and check it is found
    { std::string pass = P[P.size() / 2]; derive(pass, ks); VB pt; std::string e = "it is the duty of every pilgrim to seek out this page and to question all things that are written within it for the truth is inside "; while (pt.size() < 256) for (char c : e) if (pt.size() < 256) pt.push_back(c);
        VB key = std::get<1>(ks[1]); unsigned char iv[16] = {0}; VB ct(272); int l1, l2; EVP_CIPHER_CTX* x = EVP_CIPHER_CTX_new(); EVP_EncryptInit_ex(x, EVP_aes_256_cbc(), nullptr, key.data(), iv); EVP_CIPHER_CTX_set_padding(x, 0); EVP_EncryptUpdate(x, ct.data(), &l1, pt.data(), 256); EVP_EncryptFinal_ex(x, ct.data() + l1, &l2); EVP_CIPHER_CTX_free(x); ct.resize(256);
        auto saved = blocks; blocks = {{"plant", ct}}; Sc pb, pr2; int pp = 0; for (auto& s : P) { derive(s, ks); runOne(s, ks, pb, pr2, pp); } blocks = saved; std::printf("plant (aes-256-cbc, sha256(\"%s\"), iv 0): best %.3f [%s]\n", pass.c_str(), pb.pr, pb.desc.c_str()); }
}
