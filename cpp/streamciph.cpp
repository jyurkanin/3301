// Standard stream-cipher keystreams as the rune key (attempts SCK1). AES1 used passphrase-keyed ciphers only to decrypt the 256-byte block,
// SHA2 tried SHA-512 chains; keystreams of real stream ciphers were never run on the runes. Passphrases as AES1 (every solved word and
// 1-3-word phrase, upper/lower, with/without spaces, + Cicada vocabulary). Keystreams (encrypting zeros): RC4 with the raw passphrase,
// MD5 or SHA-256 of it; AES-128-CTR (MD5 key), AES-256-CTR (SHA-256 key), ChaCha20 (SHA-256 key), IV / nonce zero. Bytes -> runes: b mod 29,
// or reject b >= 232 then mod 29. Key restarts at each of the 8 unsolved segment starts. Score: E56 stage 1 (fillers, spend-repair, drift)
// on the first 120 runes of each segment, mean over segments, best of 6 conventions; top 20 re-read by stage 2 (4-gram + echoes).
// Null: random passphrases (same count). Plant: English under one configuration through the E56 rule, must rank first.
#include <atomic>
#include <cstdlib>
#include <cstdio>
#include <mutex>
#include <random>
#include <set>
#include <thread>
#include <openssl/evp.h>
#include <openssl/provider.h>
#include "e56core.hpp"
using namespace e56;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
typedef std::vector<unsigned char> VB;
static VB digest(const EVP_MD* md, const std::string& s) { VB o(EVP_MAX_MD_SIZE); unsigned n = 0; EVP_Digest(s.data(), s.size(), o.data(), &n, md, nullptr); o.resize(n); return o; }
static VB keystream(int ci, const std::string& pass, size_t nbytes) { VB key; const EVP_CIPHER* c = nullptr; VB iv(16, 0);
    switch (ci) { case 0: c = EVP_rc4(); key.assign(pass.begin(), pass.end()); break; case 1: c = EVP_rc4(); key = digest(EVP_md5(), pass); break; case 2: c = EVP_rc4(); key = digest(EVP_sha256(), pass); break;
        case 3: c = EVP_aes_128_ctr(); key = digest(EVP_md5(), pass); break; case 4: c = EVP_aes_256_ctr(); key = digest(EVP_sha256(), pass); break; case 5: c = EVP_chacha20(); key = digest(EVP_sha256(), pass); break; }
    if (key.empty()) key.push_back(0); VB in(nbytes, 0), out(nbytes + 32); int l = 0; EVP_CIPHER_CTX* x = EVP_CIPHER_CTX_new(); EVP_EncryptInit_ex(x, c, nullptr, nullptr, nullptr); if (ci <= 2) EVP_CIPHER_CTX_set_key_length(x, key.size());
    EVP_EncryptInit_ex(x, nullptr, nullptr, key.data(), ci <= 2 ? nullptr : iv.data()); EVP_EncryptUpdate(x, out.data(), &l, in.data(), nbytes); EVP_CIPHER_CTX_free(x); out.resize(l); return out; }
static std::vector<int> runes(const VB& b, int map) { std::vector<int> o; for (unsigned char x : b) { if (map == 1 && x >= 232) continue; o.push_back(x % 29); } return o; }
static const char* CN[6] = {"RC4 raw", "RC4 md5", "RC4 sha256", "AES128-CTR md5", "AES256-CTR sha256", "ChaCha20 sha256"};
struct Res { double s1; std::string pass; int ci, map, conv; };
int main(int argc, char** argv) { OSSL_PROVIDER_load(nullptr, "legacy"); OSSL_PROVIDER_load(nullptr, "default");
    auto eng = english(EN, 900000); NGram lm(eng); LM = &lm; { double h[29] = {0}; for (int r : eng) h[r]++; for (int r = 0; r < 29; r++) U[r] = std::log((h[r] + 1) / (eng.size() + 29.0)); }
    Corpus C(TR); auto PL = stream("lp_plain", 3000); std::vector<std::string> words; { size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { words.push_back(cur); cur.clear(); } cur += LAT[PL[k++]]; } words.push_back(cur); } }
    std::set<std::string> phr; auto up = [](std::string s) { for (auto& c : s) c = std::toupper(c); return s; }; auto lo = [](std::string s) { for (auto& c : s) c = std::tolower(c); return s; };
    for (size_t i = 0; i < words.size(); i++) for (int L = 1; L <= 3 && i + L <= words.size(); L++) { std::string a, b; for (int j = 0; j < L; j++) { a += (j ? " " : "") + words[i + j]; b += words[i + j]; } for (auto& x : {a, b}) { phr.insert(lo(x)); phr.insert(up(x)); } }
    for (std::string x : {"3301", "1033", "cicada", "cicada3301", "liber primus", "liberprimus", "instar", "emergence", "parable", "circumference", "circumferences", "divinity", "koan", "a koan", "an end", "some wisdom", "an instruction", "a warning", "welcome", "the primes are sacred", "the totient function is sacred", "all things should be encrypted", "know this", "self reliance", "interconnectedness", "deep web", "pilgrim", "onion", "gematria primus", "mobius", "obscura", "firfumferenfe", "instar emergence", "liber primus is the way", "3301 1033", "primus", "liber"}) { phr.insert(x); phr.insert(up(x)); }
    std::vector<std::string> P(phr.begin(), phr.end()); if (const char* f = getenv("SCK_WORDS")) { P.clear(); std::string t = read_file(f); std::string cur; for (char c : t) { if (c == 10) { if (!cur.empty()) { P.push_back(cur); P.push_back(up(cur)); } cur.clear(); } else if (c != 13) cur += c; } } std::printf("%zu passphrases x 6 ciphers x 2 byte maps\n", P.size());
    std::vector<Win> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); W.push_back(mkwin(std::vector<int>(C.runes.begin() + a, C.runes.begin() + a + NR2), std::vector<int>(C.word.begin() + a, C.word.begin() + a + NR2))); }
    if (const char* m = getenv("SCK_MODE")) { std::string M = m; if (M == "cont") W.resize(1); if (M == "pages") { W.clear(); int prevp = -1; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); for (int i = a; i + NR2 <= b; i++) if (C.page[i] != prevp) { prevp = C.page[i]; W.push_back(mkwin(std::vector<int>(C.runes.begin() + i, C.runes.begin() + i + NR2), std::vector<int>(C.word.begin() + i, C.word.begin() + i + NR2))); } } } std::printf("mode %s: %zu windows\n", m, W.size()); }
    auto run = [&](const std::vector<std::string>& PP, const std::vector<Win>& WW, std::vector<Res>& top) { std::atomic<size_t> nx{0}; std::mutex mu; auto work = [&]() { for (;;) { size_t pi = nx++; if (pi >= PP.size()) return;
                for (int ci = 0; ci < 6; ci++) { VB ks = keystream(ci, PP[pi], 600); for (int map = 0; map < 2; map++) { auto K = runes(ks, map); if (K.size() < 300) continue; for (int conv = 0; conv < 6; conv++) { double m = 0; for (auto& w : WW) m += stage1(w, K.data(), conv / 2, conv % 2) / WW.size();
                            std::lock_guard<std::mutex> g(mu); top.push_back({m, PP[pi], ci, map, conv}); if (top.size() > 400) { std::sort(top.begin(), top.end(), [](const Res& a, const Res& b) { return a.s1 > b.s1; }); top.resize(40); } } } } } };
        std::vector<std::thread> th; for (int k = 0; k < 16; k++) th.emplace_back(work); for (auto& t : th) t.join(); std::sort(top.begin(), top.end(), [](const Res& a, const Res& b) { return a.s1 > b.s1; }); if (top.size() > 20) top.resize(20); };
    // plant: English through the E56 rule under ChaCha20(sha256(pass)) reject-map, each segment restarting the key
    { std::string pass = P[P.size() / 3]; auto K = runes(keystream(5, pass, 600), 1); auto EW = english_words(EN); std::mt19937 rng(3); std::uniform_real_distribution<double> u(0, 1); std::vector<Win> PW;
        for (int s = 0; s < 8; s++) { long j = 0; int prev = -1; std::vector<int> c, wid; size_t st = 20000 + rng() % (EW.size() - 21000); for (size_t wi = st; c.size() < (size_t)NR2; wi++) { auto& pw = EW[wi]; int L = pw.size(); int fs = (L >= 2 && u(rng) < 0.4) ? (int)(rng() % (L + 1)) : -1;
                for (int i = 0; i <= L; i++) { if (i == fs) { int x; do x = rng() % 29; while (x == prev); c.push_back(x); wid.push_back(wi); prev = x; } if (i == L) break; int out = Ec(pw[i], K[j], 0, false); if (out == prev && u(rng) < 0.81) { j++; out = Ec(pw[i], K[j], 0, false); } j++; c.push_back(out); wid.push_back(wi); prev = out; } }
            c.resize(NR2); wid.resize(NR2); PW.push_back(mkwin(c, wid)); }
        std::vector<Res> top; run(P, PW, top); std::printf("plant (ChaCha20 sha256(\"%s\"), reject map, conv 0): top = \"%s\" %s map %d conv %d s1 %.3f (2nd %.3f) %s\n", pass.c_str(), top[0].pass.c_str(), CN[top[0].ci], top[0].map, top[0].conv, top[0].s1, top[1].s1, top[0].pass == pass && top[0].ci == 5 ? "FOUND" : "MISSED"); std::fflush(stdout); }
    std::vector<Res> real, nul; run(P, W, real); std::vector<std::string> R; std::mt19937 rng(77); for (size_t k = 0; k < P.size(); k++) { std::string s; int L = 4 + rng() % 12; for (int i = 0; i < L; i++) s += char('a' + rng() % 26); R.push_back(s); } run(R, W, nul);
    std::printf("\nnull (random passphrases) best stage-1 %.3f; real top 10 by stage 1, re-read by stage 2 (English ~ -2.3, salad ~ -3.4):\n", nul[0].s1);
    for (int k = 0; k < 10; k++) { auto& r = real[k]; auto K = runes(keystream(r.ci, r.pass, 600), r.map); double s2 = 0; std::string txt; for (auto& w : W) s2 += stage2(w, K.data(), r.conv / 2, r.conv % 2) / W.size(); stage2(W[0], K.data(), r.conv / 2, r.conv % 2, &txt);
        std::printf("  s1 %.3f s2 %.3f  %-18s map %d conv %d  \"%s\"  %.60s\n", r.s1, s2, CN[r.ci], r.map, r.conv, r.pass.c_str(), txt.c_str()); } }
