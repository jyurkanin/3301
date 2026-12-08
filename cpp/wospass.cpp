// Passphrase-keyed stream ciphers and hash chains under the word-order-invariant scorer (attempts WOS3). SCK1 ran these through the
// E56 unigram stage only; here every keystream is scored by wos (fillers, repair skips, literal F, both spellings) on the first 12 words of
// each unsolved segment, key restarting at the segment start (offset 0) and also at offsets 1-3 (a few runes of the key skipped).
// Keystreams: RC4 (raw, MD5, SHA-256 key), AES-128-CTR (MD5), AES-256-CTR (SHA-256), ChaCha20 (SHA-256), SHA-512 chain from SHA-512(pass),
// SHA-256 counter SHA-256(pass || i); bytes -> runes by b mod 29 or rejecting b >= 232. Passphrases: Cicada phrases (solved words and
// 1-3-word phrases, vocabulary), results/seedwords.txt, dateseeds.txt, bigseeds.txt; lower and upper case. Plant must be found.
#include <atomic>
#include <cstdio>
#include <mutex>
#include <random>
#include <set>
#include <thread>
#include <openssl/evp.h>
#include <openssl/provider.h>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
typedef std::vector<unsigned char> VB;
static Model load() { Model M; FILE* f = fopen("/home/justin/code/3301/cpp/results/wos_model.bin", "rb"); if (!f) exit(1); M.T.resize(810000); size_t n = 0;
    if (fread(M.T.data(), 4, M.T.size(), f) != M.T.size() || fread(M.plen, 4, 64, f) != 64 || fread(&M.llam, 4, 1, f) != 1 || fread(&M.l1lam, 4, 1, f) != 1 || fread(&n, 8, 1, f) != 1) exit(1);
    for (size_t i = 0; i < n; i++) { uint64_t h; float v; if (fread(&h, 8, 1, f) != 1 || fread(&v, 4, 1, f) != 1) exit(1); M.D[h] = v; } fclose(f); return M; }
static VB digest(const EVP_MD* md, const VB& s) { VB o(EVP_MAX_MD_SIZE); unsigned n = 0; EVP_Digest(s.data(), s.size(), o.data(), &n, md, nullptr); o.resize(n); return o; }
static VB ks(int ci, const std::string& pass, size_t nb) { VB P(pass.begin(), pass.end()); if (P.empty()) P.push_back(0);
    if (ci == 6) { VB o, h = digest(EVP_sha512(), P); while (o.size() < nb) { o.insert(o.end(), h.begin(), h.end()); h = digest(EVP_sha512(), h); } o.resize(nb); return o; }
    if (ci == 7) { VB o; for (uint32_t i = 0; o.size() < nb; i++) { VB x = P; std::string s = std::to_string(i); x.insert(x.end(), s.begin(), s.end()); VB h = digest(EVP_sha256(), x); o.insert(o.end(), h.begin(), h.end()); } o.resize(nb); return o; }
    VB key; const EVP_CIPHER* c = nullptr; VB iv(16, 0);
    switch (ci) { case 0: c = EVP_rc4(); key = P; break; case 1: c = EVP_rc4(); key = digest(EVP_md5(), P); break; case 2: c = EVP_rc4(); key = digest(EVP_sha256(), P); break;
        case 3: c = EVP_aes_128_ctr(); key = digest(EVP_md5(), P); break; case 4: c = EVP_aes_256_ctr(); key = digest(EVP_sha256(), P); break; default: c = EVP_chacha20(); key = digest(EVP_sha256(), P); break; }
    VB in(nb, 0), out(nb + 32); int l = 0; EVP_CIPHER_CTX* x = EVP_CIPHER_CTX_new(); EVP_EncryptInit_ex(x, c, nullptr, nullptr, nullptr); if (ci <= 2) EVP_CIPHER_CTX_set_key_length(x, key.size());
    EVP_EncryptInit_ex(x, nullptr, nullptr, key.data(), ci <= 2 ? nullptr : iv.data()); EVP_EncryptUpdate(x, out.data(), &l, in.data(), nb); EVP_CIPHER_CTX_free(x); out.resize(l); return out; }
static std::vector<int> runes(const VB& b, int map) { std::vector<int> o; for (unsigned char x : b) { if (map == 1 && x >= 232) continue; o.push_back(x % 29); } return o; }
static const char* CN[8] = {"RC4 raw", "RC4 md5", "RC4 sha256", "AES128-CTR md5", "AES256-CTR sha256", "ChaCha20 sha256", "SHA512 chain", "SHA256 counter"};
int main() { OSSL_PROVIDER_load(nullptr, "legacy"); OSSL_PROVIDER_load(nullptr, "default"); Corpus C(TR); Model M = load(); Scorer S(&M); ABT[1] = -6; ABT[2] = -3; ABT[4] = 2;
    // windows: first 12 words of each unsolved segment
    std::vector<Win> W; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); Win w; w.seg = s; int st = a; for (int i = a; i <= b && (int)w.ws.size() < 12; i++) if (i == b || (i > a && C.word[i] != C.word[i - 1])) { w.ws.push_back(st - a); w.wl.push_back(i - st); st = i; } for (int i = a; i < st; i++) w.c.push_back(C.runes[i]); W.push_back(w); }
    // passphrases
    std::set<std::string> ph; { auto up = [](std::string s) { for (auto& c : s) c = std::toupper(c); return s; };
        size_t tot = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); tot += b - a; } auto PL = corpus_stream("lp_plain", tot); std::vector<std::string> words; size_t k = 0;
        for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { words.push_back(cur); cur.clear(); } cur += LAT[PL[k++]]; } words.push_back(cur); }
        for (size_t i = 0; i < words.size(); i++) for (int L = 1; L <= 3 && i + L <= words.size(); L++) { std::string a, b; for (int j = 0; j < L; j++) { a += (j ? " " : "") + words[i + j]; b += words[i + j]; } for (auto& x : {a, b}) { ph.insert(x); ph.insert(up(x)); } }
        for (std::string x : {"3301", "1033", "cicada", "cicada3301", "liber primus", "liberprimus", "instar", "emergence", "parable", "circumference", "divinity", "koan", "welcome", "pilgrim", "the primes are sacred", "the totient function is sacred", "all things should be encrypted", "self reliance", "interconnectedness", "deep web", "onion", "gematria primus", "mobius", "obscura", "firfumferenfe", "instar emergence", "an end", "within the deep web", "like the instar tunneling to the surface", "we must shed our own circumferences", "find the divinity within and emerge", "question all things", "discover truth inside yourself", "follow your truth", "impose nothing on others", "know this", "program your mind", "program reality", "a warning", "some wisdom", "an instruction", "the loss of divinity", "consumption", "preservation", "adherence", "good luck", "hello", "3301 1033", "the end", "an instruction command your own self"}) { ph.insert(x); ph.insert(up(x)); }
        for (auto f : {"seedwords.txt", "dateseeds.txt", "bigseeds.txt"}) { std::string t = read_file(std::string("/home/justin/code/3301/cpp/results/") + f), cur; for (char c : t) { if (c == '\n') { if (!cur.empty()) { ph.insert(cur); ph.insert(up(cur)); } cur.clear(); } else if (c != '\r') cur += c; } } }
    std::vector<std::string> P(ph.begin(), ph.end()); std::printf("%zu passphrases x 8 keystreams x 2 byte maps x 6 conventions x offsets 0-3 x 8 segments\n", P.size()); std::fflush(stdout);
    // plant: segment-7-sized window of shuffled English under ChaCha20(sha256("question all things")), reject map, conv 4, offset 0
    { std::string pass = "question all things"; auto K = runes(ks(5, pass, 800), 1); auto hw = tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt")); std::mt19937 rng(9); Win w; int prev = -1; long j = 0; std::uniform_real_distribution<double> u(0, 1);
        for (int k = 0; k < 12; k++) { auto p = translit(hw[rng() % hw.size()], 0); if (p.empty()) { k--; continue; } w.ws.push_back(w.c.size()); int fs = (p.size() >= 2 && u(rng) < 0.4) ? rng() % (p.size() + 1) : -1;
            for (size_t i = 0; i <= p.size(); i++) { if ((int)i == fs) { int x; do x = rng() % 29; while (x == prev); w.c.push_back(x); prev = x; } if (i == p.size()) break; int o = Ec(p[i], K[j], 2, false); if (o == prev && u(rng) < 0.81) { j++; o = Ec(p[i], K[j], 2, false); } j++; w.c.push_back(o); prev = o; } w.wl.push_back(w.c.size() - w.ws.back()); }
        W.insert(W.begin(), w); }
    std::mutex mu; std::atomic<size_t> nx{0}; struct R { double s; std::string p; int ci, map, cv, off, win; }; std::vector<R> top; std::vector<int> passed(W.size(), 0);
    auto work = [&]() { for (;;) { size_t pi = nx++; if (pi >= P.size()) return; for (int ci = 0; ci < 8; ci++) { VB b = ks(ci, P[pi], 900); for (int map = 0; map < 2; map++) { auto K = runes(b, map); if (K.size() < 300) continue;
                    for (size_t wi = 0; wi < W.size(); wi++) for (int cv = 0; cv < 6; cv++) for (int off = 0; off < 4; off++) { double s = S.run<false>(W[wi], K.data(), K.size(), off, cv / 2, cv % 2, 12, 2, -3); if (s > -1e5) { std::lock_guard<std::mutex> g(mu); passed[wi]++; top.push_back({s, P[pi], ci, map, cv, off, (int)wi}); if (top.size() > 2000) { std::sort(top.begin(), top.end(), [](const R& a, const R& b) { return a.s > b.s; }); top.resize(200); } } } } } } };
    std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back(work); for (auto& t : th) t.join(); std::sort(top.begin(), top.end(), [](const R& a, const R& b) { return a.s > b.s; });
    std::printf("candidates passing the early checks per window (window 0 = plant):"); for (int x : passed) std::printf(" %d", x); std::printf("\n");
    bool plantFound = false; for (auto& r : top) if (r.win == 0 && r.p == "question all things" && r.ci == 5 && r.s > 10) plantFound = true; std::printf("plant: %s\n", plantFound ? "FOUND" : "MISSED");
    std::printf("top 15 real (window > 0):\n"); int n = 0; for (auto& r : top) { if (r.win == 0) continue; auto K = runes(ks(r.ci, r.p, 900), r.map); std::string t; S.run<true>(W[r.win], K.data(), K.size(), r.off, r.cv / 2, r.cv % 2, 12, 0, 0, &t);
        std::printf("  %+7.1f %s  seg %2d  %-18s map %d conv %d off %d  \"%s\"  %.70s\n", r.s, r.s > 10 ? "HIT" : "   ", W[r.win].seg, CN[r.ci], r.map, r.cv, r.off, r.p.c_str(), t.c_str()); if (++n >= 15) break; } }
