// The 256-byte block as ciphertext under published key material (attempts XB1). Keys (repeated / chained to 256 bytes):
// the An End SHA-512 value; SHA-512 of every solved word and 2-3-word phrase (Latin transliteration, upper and lower,
// with and without spaces) plus Cicada vocabulary, single hash repeated and hash chain h, h(h), ...; the block's halves.
// Ops: x ^ k, x - k, x + k (mod 256). Score: fraction printable ASCII (32-126, \n); also letters+space fraction.
// Null: the same number of random keys, best score.
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <random>
#include <set>
#include "lp.hpp"
#include "sha512.hpp"
using namespace lp; using sha::sha512;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
typedef std::vector<uint8_t> VB;
int main(int argc, char** argv) { VB B; { std::string s = argv[1]; size_t p = 0; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); B.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    Corpus C(TR); auto PL = stream("lp_plain", 1); { auto w = stream("lp_plain", 3000); PL = w; }
    std::vector<std::string> words; { size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); std::string cur; for (int i = a; i < b; i++) { if (i > a && C.word[i] != C.word[i - 1]) { words.push_back(cur); cur.clear(); } cur += LAT[PL[k++]]; } words.push_back(cur); } }
    std::set<std::string> phr; auto up = [](std::string s) { for (auto& c : s) c = std::toupper(c); return s; };
    for (size_t i = 0; i < words.size(); i++) for (int L = 1; L <= 3 && i + L <= words.size(); L++) { std::string a, b; for (int j = 0; j < L; j++) { a += (j ? " " : "") + words[i + j]; b += words[i + j]; } for (auto& x : {a, b}) { phr.insert(x); phr.insert(up(x)); } }
    for (std::string x : {"3301", "1033", "cicada", "cicada3301", "liber primus", "liberprimus", "instar", "emergence", "parable", "circumference", "circumferences", "divinity", "koan", "a koan", "an end", "some wisdom", "an instruction", "a warning", "welcome", "the primes are sacred", "the totient function is sacred", "all things should be encrypted", "know this", "self reliance", "interconnectedness", "deep web", "pilgrim", "onion", "tor", "gematria primus", "mobius", "obscura", "aethereal", "shadows", "cabal", "buffers", "mournful", "void", "carnal", "analog", "form"}) { phr.insert(x); phr.insert(up(x)); }
    std::vector<std::pair<std::string, VB>> keys; { std::string h = "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"; VB k; for (size_t i = 0; i < h.size(); i += 2) k.push_back(std::stoi(h.substr(i, 2), nullptr, 16)); VB r(k.rbegin(), k.rend()); keys.push_back({"An End hash", k}); keys.push_back({"An End hash reversed", r});
        VB ch = k; VB cc; for (int t = 0; t < 4; t++) { cc.insert(cc.end(), ch.begin(), ch.end()); ch = sha512(ch); } keys.push_back({"An End hash chain", cc}); }
    keys.push_back({"block second half", VB(B.begin() + 128, B.end())}); keys.push_back({"block reversed", VB(B.rbegin(), B.rend())});
    for (auto& s : phr) { VB m(s.begin(), s.end()); VB h = sha512(m); keys.push_back({"sha512(" + s + ")", h}); VB ch = h, cc; for (int t = 0; t < 4; t++) { cc.insert(cc.end(), ch.begin(), ch.end()); ch = sha512(ch); } keys.push_back({"chain sha512(" + s + ")", cc}); }
    std::printf("%zu keys x 3 ops\n", keys.size());
    auto sc = [&](const VB& k, int op, double& let, std::string* out) { int pr = 0, lt = 0; for (size_t i = 0; i < B.size(); i++) { uint8_t c = k.empty() ? B[i] : op == 0 ? B[i] ^ k[i % k.size()] : op == 1 ? B[i] - k[i % k.size()] : B[i] + k[i % k.size()]; pr += (c >= 32 && c < 127) || c == 10; lt += std::isalpha(c) || c == ' '; if (out) *out += (c >= 32 && c < 127) ? (char)c : '.'; } let = (double)lt / B.size(); return (double)pr / B.size(); };
    double bl; double base = sc({}, 0, bl, nullptr); std::printf("no key: printable %.3f letters %.3f (random bytes: 0.375 / 0.215)\n", base, bl);
    const char* ON[3] = {"xor", "sub", "add"}; double best = 0, bestL = 0; std::string bn, bln;
    for (auto& [n, k] : keys) for (int op = 0; op < 3; op++) { double l; double p = sc(k, op, l, nullptr); if (p > best) { best = p; bn = n + " " + ON[op]; } if (l > bestL) { bestL = l; bln = n + " " + ON[op]; } }
    std::mt19937 rng(256); std::vector<double> nb, nl; for (int t = 0; t < 30; t++) { double b = 0, L = 0; for (size_t i = 0; i < keys.size(); i++) { VB k(keys[i].second.size()); for (auto& x : k) x = rng(); for (int op = 0; op < 3; op++) { double l; b = std::max(b, sc(k, op, l, nullptr)); L = std::max(L, l); } } nb.push_back(b); nl.push_back(L); }
    std::sort(nb.begin(), nb.end()); std::sort(nl.begin(), nl.end());
    std::printf("best printable %.3f [%s] | random keys: median %.3f max %.3f\nbest letters %.3f [%s] | random keys: median %.3f max %.3f\n(plain English text would be ~1.00 printable, ~0.95 letters)\n", best, bn.c_str(), nb[15], nb.back(), bestL, bln.c_str(), nl[15], nl.back());
}
