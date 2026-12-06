// Core Liber Primus helpers: Gematria Primus, transcription parser, English->runes, n-gram model, key streams.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "sha512.hpp"
#include <gmp.h>

namespace lp {

constexpr int N = 29;
constexpr int F = 0;
inline const char* RUNE_STR = "ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ";
inline const int GP[N] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109};
inline const char* LAT[N] = {"f", "u", "th", "o", "r", "c", "g", "w", "h", "n", "i", "j", "eo", "p", "x",
                             "s", "t", "b", "e", "m", "l", "ng", "oe", "d", "a", "ae", "y", "ia", "ea"};

inline std::vector<uint32_t> utf8_decode(const std::string& s) {
    std::vector<uint32_t> out;
    for (size_t i = 0; i < s.size();) {
        unsigned char c = s[i];
        uint32_t cp; int len;
        if (c < 0x80) { cp = c; len = 1; }
        else if ((c >> 5) == 6) { cp = c & 0x1f; len = 2; }
        else if ((c >> 4) == 14) { cp = c & 0x0f; len = 3; }
        else { cp = c & 0x07; len = 4; }
        for (int k = 1; k < len && i + k < s.size(); k++) cp = (cp << 6) | (s[i + k] & 0x3f);
        out.push_back(cp); i += len;
    }
    return out;
}

inline int rune_index(uint32_t cp) {
    static std::map<uint32_t, int> m = [] {
        std::map<uint32_t, int> r; auto v = utf8_decode(RUNE_STR);
        for (int i = 0; i < (int)v.size(); i++) r[v[i]] = i;
        return r;
    }();
    auto it = m.find(cp); return it == m.end() ? -1 : it->second;
}

inline std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::stringstream ss; ss << f.rdbuf(); return ss.str();
}

inline std::string to_lat(const std::vector<int>& xs, size_t n = SIZE_MAX) {
    std::string s; for (size_t i = 0; i < xs.size() && i < n; i++) s += LAT[xs[i]]; return s;
}

struct Corpus {
    std::vector<int> runes, seg, page, line, word, wpos, clause, para;
    int nseg = 0;
    explicit Corpus(const std::string& path) {
        std::string text = read_file(path);
        if (text.rfind("Delimiters", 0) == 0) text = text.substr(text.find("\n\n") + 2);
        auto cps = utf8_decode(text);
        int s = 0, p = 0, l = 0, w = 0, wp = 0, cl = 0, pa = 0; bool started = false;
        for (uint32_t ch : cps) {
            int r = rune_index(ch);
            if (r >= 0) {
                runes.push_back(r); seg.push_back(s); page.push_back(p); line.push_back(l); word.push_back(w); wpos.push_back(wp); clause.push_back(cl); para.push_back(pa);
                wp++; started = true;
            } else if (ch == '-' || ch == '.' || ch == '&' || ch == '$' || ch == 0xA7) {
                if (wp) w++;
                wp = 0;
                if (ch == '$' && started) s++;
                if (ch != '-' && started) cl++;
                if ((ch == '&' || ch == '$') && started) pa++;
            } else if (ch == '/') {
                l++;
            } else if (ch == '%') {
                if (started) p++;
                if (wp) w++;
                wp = 0; l++;
            }
        }
        nseg = seg.empty() ? 0 : seg.back() + 1;
        // Mirror layouts (the mirrored 5-dot figures, attempts DOT1): LP_FLIP=h reverses runes inside each line,
        // LP_FLIP=v reverses the line order inside each segment (each line still left to right).
        if (const char* fl = std::getenv("LP_FLIP")) {
            std::string f = fl;
            for (int s2 = 0; s2 < nseg; s2++) {
                int a = -1, b = -1; for (int i = 0; i < (int)runes.size(); i++) if (seg[i] == s2) { if (a < 0) a = i; b = i + 1; }
                if (a < 0) continue;
                std::vector<std::pair<int, int>> ls; for (int i = a; i < b;) { int j = i; while (j < b && line[j] == line[i]) j++; ls.push_back({i, j}); i = j; }
                if (f == "h") for (auto [x, y] : ls) std::reverse(runes.begin() + x, runes.begin() + y);
                else if (f == "v") { std::vector<int> nr; for (int k = (int)ls.size() - 1; k >= 0; k--) nr.insert(nr.end(), runes.begin() + ls[k].first, runes.begin() + ls[k].second); std::copy(nr.begin(), nr.end(), runes.begin() + a); }
            }
        }
    }
    std::pair<int, int> seg_range(int s) const {
        int a = -1, b = -1;
        for (int i = 0; i < (int)runes.size(); i++) if (seg[i] == s) { if (a < 0) a = i; b = i + 1; }
        return {a, b};
    }
};

// Same transliteration as english(), but keeps word boundaries: one rune vector per word.
inline std::vector<std::vector<int>> english_words(const std::vector<std::string>& paths, size_t max_words = SIZE_MAX) {
    std::vector<std::vector<int>> out;
    for (auto& p : paths) {
        std::string t = read_file(p);
        size_t a = t.find("*** START"), b = t.find("*** END");
        size_t st = a == std::string::npos ? 0 : t.find('\n', a) + 1, en = b == std::string::npos ? t.size() : b;
        std::string word;
        for (size_t i = st; i <= en && out.size() < max_words; i++) {
            char c = i < en ? t[i] : ' '; if (c >= 'A' && c <= 'Z') c = c - 'A' + 'a';
            if (c >= 'a' && c <= 'z') { word += c; continue; }
            if (word.empty()) continue;
            // reuse english() on a one-word temp string via a tiny file-free path: transliterate inline
            static const std::vector<std::pair<std::string, int>> READ = [] { std::vector<std::pair<std::string, int>> r; for (int i = 0; i < N; i++) r.push_back({LAT[i], i});
                r.push_back({"v", 1}); r.push_back({"k", 5}); r.push_back({"z", 15}); r.push_back({"q", 5}); r.push_back({"io", 27}); r.push_back({"ing", 21});
                std::stable_sort(r.begin(), r.end(), [](auto& x, auto& y) { return x.first.size() > y.first.size(); }); return r; }();
            std::string w; for (size_t k = 0; k < word.size(); k++) { if (word[k] == 'q' && k + 1 < word.size() && word[k + 1] == 'u') { w += "cw"; k++; } else w += word[k]; }
            std::vector<int> r; size_t k = 0; while (k < w.size()) { bool ok = false; for (auto& [s, ix] : READ) if (w.compare(k, s.size(), s) == 0) { r.push_back(ix); k += s.size(); ok = true; break; } if (!ok) k++; }
            if (!r.empty()) out.push_back(r); word.clear();
        }
    }
    return out;
}
// English text -> rune indices (Gutenberg header/footer stripped), same rules as sim/lp.py
inline std::vector<int> english(const std::vector<std::string>& paths, size_t max_runes = SIZE_MAX) {
    static const std::vector<std::pair<std::string, int>> READ = [] {
        std::vector<std::pair<std::string, int>> r;
        for (int i = 0; i < N; i++) r.push_back({LAT[i], i});
        r.push_back({"v", 1}); r.push_back({"k", 5}); r.push_back({"z", 15}); r.push_back({"q", 5});
        r.push_back({"io", 27}); r.push_back({"ing", 21});
        std::stable_sort(r.begin(), r.end(), [](auto& a, auto& b) { return a.first.size() > b.first.size(); });
        return r;
    }();
    std::vector<int> out;
    for (auto& p : paths) {
        std::string t = read_file(p);
        size_t a = t.find("*** START"), b = t.find("*** END");
        size_t st = a == std::string::npos ? 0 : t.find('\n', a) + 1;
        size_t en = b == std::string::npos ? t.size() : b;
        std::string word;
        auto flush = [&] {
            if (word.empty()) return;
            std::string w; for (size_t i = 0; i < word.size(); i++) {
                if (word[i] == 'q' && i + 1 < word.size() && word[i + 1] == 'u') { w += "cw"; i++; } else w += word[i];
            }
            size_t k = 0;
            while (k < w.size()) {
                bool ok = false;
                for (auto& [r, i] : READ) if (w.compare(k, r.size(), r) == 0) { out.push_back(i); k += r.size(); ok = true; break; }
                if (!ok) k++;
            }
            word.clear();
        };
        for (size_t i = st; i < en; i++) {
            char c = t[i];
            if (c >= 'A' && c <= 'Z') c = c - 'A' + 'a';
            if (c >= 'a' && c <= 'z') word += c; else flush();
            if (out.size() >= max_runes) return out;
        }
        flush();
    }
    return out;
}

// 4-gram rune model, add-k smoothing; lp(ctx, x) with up to 3 runes of context (same as sim/lp.py NGram)
struct NGram {
    std::vector<float> L1, L2, L3, L4;
    explicit NGram(const std::vector<int>& r, double k = 0.5) {
        std::vector<double> c1(N), c2(N * N), c3(N * N * N), c4(N * N * N * N);
        size_t n = r.size();
        for (size_t i = 0; i < n; i++) {
            c1[r[i]]++;
            if (i + 1 < n) c2[r[i] * N + r[i + 1]]++;
            if (i + 2 < n) c3[(r[i] * N + r[i + 1]) * N + r[i + 2]]++;
            if (i + 3 < n) c4[((r[i] * N + r[i + 1]) * N + r[i + 2]) * N + r[i + 3]]++;
        }
        L1.resize(N); L2.resize(N * N); L3.resize(N * N * N); L4.resize(N * N * N * N);
        for (int x = 0; x < N; x++) L1[x] = std::log((c1[x] + k) / (n + k * N));
        for (int a = 0; a < N * N; a++) L2[a] = std::log((c2[a] + k) / (c1[a / N] + k * N));
        for (int a = 0; a < N * N * N; a++) L3[a] = std::log((c3[a] + k) / (c2[a / N] + k * N));
        for (int a = 0; a < N * N * N * N; a++) L4[a] = std::log((c4[a] + k) / (c3[a / N] + k * N));
    }
    // ctx packed: last up to 3 runes, with count m
    inline float lp(int m, int a, int b, int c, int x) const {
        switch (m) {
            case 0: return L1[x];
            case 1: return L2[c * N + x];
            case 2: return L3[(b * N + c) * N + x];
            default: return L4[((a * N + b) * N + c) * N + x];
        }
    }
};

// ---------------- streams ----------------
inline std::vector<int64_t> primes(size_t n) {
    if (n == 0) return {};
    double ln = std::log((double)n + 2);
    size_t lim = std::max<size_t>(100, (size_t)(n * (ln + std::log(ln + 1) + 3)));
    std::vector<bool> comp(lim + 1);
    std::vector<int64_t> out; out.reserve(n);
    for (size_t i = 2; i <= lim && out.size() < n; i++) {
        if (comp[i]) continue;
        out.push_back(i);
        for (size_t j = i * i; j <= lim; j += i) comp[j] = true;
    }
    return out;
}

inline std::vector<int> mod29(const std::vector<int64_t>& v) {
    std::vector<int> o(v.size()); for (size_t i = 0; i < v.size(); i++) o[i] = (int)(((v[i] % N) + N) % N); return o;
}

std::vector<int> corpus_stream(const std::string& name, size_t n);
std::vector<int> hash_stream(const std::string& name, size_t n);
std::vector<int> grid_stream(const std::string& name, size_t n);
std::vector<int> n33_stream(const std::string& name, size_t n);
inline std::vector<int> stream(const std::string& name, size_t n) {
    std::vector<int64_t> v(n);
    if (name.rfind("rep:", 0) == 0) {  // rep:a:b:c...  repeating key of the given integers (mod 29)
        std::vector<int64_t> k; size_t p = 4;
        while (p < name.size()) { size_t q = name.find(':', p); if (q == std::string::npos) q = name.size(); k.push_back(std::stoll(name.substr(p, q - p))); p = q + 1; }
        for (size_t i = 0; i < n; i++) v[i] = k[i % k.size()];
        return mod29(v);
    }
    if (name.rfind("nt_", 0) == 0) {  // more number-theoretic streams (mod 29)
        std::string f = name.substr(3); auto P = primes(n + 2); std::vector<int64_t> w(n);
        auto phi = [](int64_t x) { int64_t r = x; for (int64_t d = 2; d * d <= x; d++) if (x % d == 0) { while (x % d == 0) x /= d; r -= r / d; } if (x > 1) r -= r / x; return r; };
        auto carm = [&](int64_t x) { auto lcm = [](int64_t a, int64_t b) { return a / std::gcd(a, b) * b; }; int64_t r = 1, y = x; for (int64_t d = 2; d * d <= y; d++) if (y % d == 0) { int64_t pk = 1; int e = 0; while (y % d == 0) { y /= d; pk *= d; e++; } int64_t l = pk / d * (d - 1); if (d == 2 && e >= 3) l /= 2; r = lcm(r, l); } if (y > 1) r = lcm(r, y - 1); return r; };
        for (size_t i = 0; i < n; i++) {
            int64_t p = P[i], q = P[i + 1], k = i + 1;
            if (f == "pp1") w[i] = (p % 29) * ((p - 1) % 29);          // p(p-1)
            else if (f == "pq") w[i] = (p % 29) * (q % 29);             // p_n p_{n+1}
            else if (f == "psq") w[i] = (p % 29) * (p % 29);
            else if (f == "phi_pq") w[i] = (p - 1) % 29 * ((q - 1) % 29); // phi(p q)
            else if (f == "carm") w[i] = carm(k + 1);                   // Carmichael lambda(n), n>=2
            else if (f == "phi_2n1") w[i] = phi(2 * k + 1);
            else if (f == "phi_p1") w[i] = phi(p + 1);                  // totient of p+1
            else if (f == "phi_pm1") w[i] = phi(p - 1 > 0 ? p - 1 : 1);  // phi(phi(p))
            else if (f == "pmodk") w[i] = p % (k + 1);                  // p_n mod (n+1)
            else if (f == "gap_cum2") w[i] = (q - p) * k;               // gap * index
            else if (f == "p_xor_k") w[i] = p ^ k;
            else if (f == "p_rev") { int64_t r = 0, x = p; while (x) { r = r * 10 + x % 10; x /= 10; } w[i] = r; }  // decimal reversal
            else if (f == "p_digsum") { int64_t s = 0, x = p; while (x) { s += x % 10; x /= 10; } w[i] = s; }
            else if (f == "p_b29rev") { int64_t r = 0, x = p; while (x) { r = r * 29 + x % 29; x /= 29; } w[i] = r; }
            else if (f == "p_div29") w[i] = p / 29;                     // the "high digit" of p in base 29
            else if (f == "p3") w[i] = (p % 29) * (p % 29) % 29 * (p % 29);
            else if (f == "pinv") { int64_t a = p % 29; w[i] = 0; for (int x = 1; x < 29; x++) if (a * x % 29 == 1) w[i] = x; }  // p^-1 mod 29
            else throw std::runtime_error("unknown nt stream " + name);
        }
        return mod29(w);
    }
    if (name.rfind("c29_", 0) == 0) {  // base-29 digits of the fractional part of quadratic irrationals (GMP)
        // c29_sqrtN (N integer), c29_phi = (1+sqrt5)/2
        std::string w = name.substr(4); mpz_t X, P; mpz_init(X); mpz_init(P);
        mpz_ui_pow_ui(P, 29, n + 4);                       // scale 29^(n+4)
        unsigned long rad = w == "phi" ? 5 : std::stoul(w.substr(4));
        mpz_mul(X, P, P); mpz_mul_ui(X, X, rad); mpz_sqrt(X, X);  // floor(sqrt(rad) * 29^(n+4))
        if (w == "phi") { mpz_add(X, X, P); mpz_fdiv_q_2exp(X, X, 1); }
        mpz_mod(X, X, P);                                  // fractional part
        std::vector<int> o(n + 4, 0);
        for (size_t i = n + 4; i-- > 0;) o[i] = (int)mpz_fdiv_q_ui(X, X, 29);  // least significant first
        mpz_clear(X); mpz_clear(P); o.resize(n); return o;
    }
    if (name.rfind("ext_", 0) == 0) {  // external text as key: ext_<mode>:<path>; modes plain, gp, cum (running sum of rune values), cumgp (running sum of GP primes)
        size_t c = name.find(':'); std::string mode = name.substr(4, c - 4), path = name.substr(c + 1);
        auto t = english({path}, n + 16); if (t.size() < n) throw std::runtime_error("text too short for " + name);
        std::vector<int> o(n); int64_t s = 0;
        for (size_t i = 0; i < n; i++) { int r = t[i];
            if (mode == "plain") o[i] = r; else if (mode == "gp") o[i] = GP[r] % N;
            else if (mode == "cum") { s = (s + r) % N; o[i] = s; } else if (mode == "cumgp") { s = (s + GP[r]) % N; o[i] = s; }
            else throw std::runtime_error("unknown stream " + name); }
        return o;
    }
    if (name.rfind("cat29_", 0) == 0) {  // base-29 digits of a sequence concatenated (Copeland-Erdos / Champernowne style)
        std::string w = name.substr(6); std::vector<int> o; size_t m = n + 64;
        std::vector<int64_t> src;
        if (w == "primes" || w == "pm1") { src = primes(m); if (w == "pm1") for (auto& x : src) x -= 1; }
        else if (w == "naturals") for (size_t i = 1; i <= m; i++) src.push_back(i);
        else throw std::runtime_error("unknown stream " + name);
        for (int64_t x : src) { std::vector<int> d; while (x > 0) { d.push_back(x % 29); x /= 29; } if (d.empty()) d.push_back(0); for (size_t i = d.size(); i-- > 0;) o.push_back(d[i]); if (o.size() >= n) break; }
        o.resize(n); return o;
    }
    if (name == "pi29" || name == "e29") {  // base-29 digits of the fractional part, via fixed-point bignum
        size_t limbs = (size_t)(n * std::log2(29.0) / 32) + 8;
        std::vector<uint32_t> x(limbs + 1, 0);  // x[0] integer part, x[1..] fraction (big-endian limbs)
        auto divsmall = [&](std::vector<uint32_t>& a, uint64_t d) { uint64_t r = 0; for (auto& w : a) { uint64_t cur = (r << 32) | w; w = (uint32_t)(cur / d); r = cur % d; } };
        auto add = [&](std::vector<uint32_t>& a, const std::vector<uint32_t>& b) { uint64_t c = 0; for (size_t i = a.size(); i-- > 0;) { uint64_t s = (uint64_t)a[i] + b[i] + c; a[i] = (uint32_t)s; c = s >> 32; } };
        auto sub = [&](std::vector<uint32_t>& a, const std::vector<uint32_t>& b) { int64_t br = 0; for (size_t i = a.size(); i-- > 0;) { int64_t s = (int64_t)a[i] - b[i] - br; br = s < 0; a[i] = (uint32_t)(s + (br ? (1LL << 32) : 0)); } };
        auto iszero = [&](const std::vector<uint32_t>& a) { for (auto w : a) if (w) return false; return true; };
        if (name == "e29") {
            std::vector<uint32_t> t(limbs + 1, 0); t[0] = 1; x = t;  // sum 1/k!
            for (uint64_t k = 1; !iszero(t); k++) { divsmall(t, k); add(x, t); }
        } else {
            auto arctan_inv = [&](uint64_t m, uint64_t mult) {  // mult * arctan(1/m)
                std::vector<uint32_t> s(limbs + 1, 0), t(limbs + 1, 0), u; t[0] = (uint32_t)mult; divsmall(t, m);
                for (uint64_t k = 0; !iszero(t); k++) { u = t; divsmall(u, 2 * k + 1); if (k % 2 == 0) add(s, u); else sub(s, u); divsmall(t, m * m); }
                return s;
            };
            x = arctan_inv(5, 16); auto y = arctan_inv(239, 4); sub(x, y);
        }
        std::vector<int> o(n); x[0] = 0;
        for (size_t i = 0; i < n; i++) { uint64_t c = 0; for (size_t q = x.size(); q-- > 1;) { uint64_t s = (uint64_t)x[q] * 29 + c; x[q] = (uint32_t)s; c = s >> 32; } o[i] = (int)c; }
        return o;
    }
    if (name == "inv3301" || name == "inv1033") {
        int64_t d = name == "inv3301" ? 3301 : 1033, r = 1; std::vector<int> o(n);
        for (size_t i = 0; i < n; i++) { r *= 29; o[i] = (int)(r / d); r %= d; }
        return o;
    }
    if (name == "sophie_germain" || name == "twin_lower" || name == "emirp") {
        auto P = primes(n * 40 + 1000); std::vector<bool> isP(P.back() * 2 + 3, false); for (auto p : P) isP[p] = true;
        auto isprime = [&](int64_t x) { if (x < (int64_t)isP.size()) return (bool)isP[x]; for (int64_t d = 2; d * d <= x; d++) if (x % d == 0) return false; return x > 1; };
        std::vector<int64_t> out;
        for (auto p : P) {
            if ((int64_t)out.size() >= (int64_t)n) break;
            bool ok = false;
            if (name == "sophie_germain") ok = isprime(2 * p + 1);
            else if (name == "twin_lower") ok = isprime(p + 2);
            else { std::string s = std::to_string(p), r(s.rbegin(), s.rend()); int64_t q = std::stoll(r); ok = q != p && isprime(q); }
            if (ok) out.push_back(p);
        }
        out.resize(n, 0); return mod29(out);
    }
    if (name == "primes") return mod29(primes(n));
    if (name == "totient") { auto p = primes(n); for (auto& x : p) x -= 1; return mod29(p); }
    if (name == "naturals") { for (size_t i = 0; i < n; i++) v[i] = i; return mod29(v); }
    if (name == "fib") { int a = 0, b = 1; std::vector<int> o(n); for (size_t i = 0; i < n; i++) { o[i] = a; int t = (a + b) % N; a = b; b = t; } return o; }
    if (name == "phi_n" || name == "sigma_n") {
        size_t lim = n + 2; std::vector<int64_t> phi(lim), sig(lim, 0);
        for (size_t i = 0; i < lim; i++) phi[i] = i;
        for (size_t i = 2; i < lim; i++) if (phi[i] == (int64_t)i) for (size_t j = i; j < lim; j += i) phi[j] -= phi[j] / i;
        if (name == "sigma_n") for (size_t i = 1; i < lim; i++) for (size_t j = i; j < lim; j += i) sig[j] += i;
        auto& arr = name == "phi_n" ? phi : sig;
        for (size_t i = 0; i < n; i++) v[i] = arr[i + 1];
        return mod29(v);
    }
    if (name == "prime_cumsum") { auto p = primes(n); int64_t s = 0; for (size_t i = 0; i < n; i++) { s += p[i]; v[i] = s; } return mod29(v); }
    if (name == "totient_cumsum") { auto p = primes(n); int64_t s = 0; for (size_t i = 0; i < n; i++) { s += p[i] - 1; v[i] = s; } return mod29(v); }
    if (name == "n_times_prime") { auto p = primes(n); for (size_t i = 0; i < n; i++) v[i] = (int64_t)((i + 1) % N) * (p[i] % N); return mod29(v); }
    if (name == "prime_indexed_primes") {
        auto p = primes(n); auto big = primes((size_t)p[n - 1]);
        for (size_t i = 0; i < n; i++) { v[i] = big[p[i] - 1]; }
        return mod29(v);
    }
    if (name.rfind("primes_stride", 0) == 0) {
        size_t s = std::stoul(name.substr(13)); auto p = primes(n * s);
        for (size_t i = 0; i < n; i++) { v[i] = p[i * s]; }
        return mod29(v);
    }
    if (name.rfind("totient_stride", 0) == 0) {
        size_t s = std::stoul(name.substr(14)); auto p = primes(n * s);
        for (size_t i = 0; i < n; i++) { v[i] = p[i * s] - 1; }
        return mod29(v);
    }
    if (name == "gp_sum_cycle") { int64_t s = 0; for (size_t i = 0; i < n; i++) { s += GP[i % N]; v[i] = s; } return mod29(v); }
    if (name == "sum_phi_n") {  // cumulative totient of naturals
        auto ph = stream("phi_n", n); int s = 0; std::vector<int> o(n);
        for (size_t i = 0; i < n; i++) { s = (s + ph[i]) % N; o[i] = s; } return o;
    }
    { auto cs = corpus_stream(name, n); if (!cs.empty()) return cs; }
    if (name.rfind("gfib_", 0) == 0) return grid_stream(name, n);
    if (name.rfind("n33_", 0) == 0) return n33_stream(name, n);
    if (name.rfind("mul", 0) == 0 && name.find(':') != std::string::npos) { int a = std::stoi(name.substr(3, name.find(':') - 3)); auto s = stream(name.substr(name.find(':') + 1), n); for (auto& x : s) x = x * a % N; return s; }
    throw std::runtime_error("unknown stream " + name);
}

}  // namespace lp

namespace lp {
// Key streams taken from the Liber Primus itself (the transcription pinned by open-liber-primus).
//   lp_text        all runes of the book, in order (the master transcription as a running key)
//   lp_plain       the solved plaintext (segments 0-6, 16, 17), in order
//   lp_text_gp / lp_plain_gp            Gematria Primus prime value of each rune, mod 29
//   lp_text_gpsum / lp_plain_gpsum      running sum of those prime values, mod 29
// Streams longer than the source wrap around.
inline std::vector<int> corpus_stream(const std::string& name, size_t n) {
    if (name.rfind("lp_", 0) != 0) return {};
    if (name.rfind("lp_hash", 0) == 0 || name.rfind("lp_sha", 0) == 0) return hash_stream(name, n);
    static const std::string TRP = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
    static Corpus C(TRP);
    std::vector<int> src;
    if (name.rfind("lp_text", 0) == 0) src = C.runes;
    else {
        auto seg = [&](int s) { auto [a, b] = C.seg_range(s); return std::make_pair(a, b); };
        auto vig = [&](int s, std::vector<int> key, std::vector<int> lit) {
            auto [a, b] = seg(s); int j = 0;
            for (int i = a; i < b; i++) { if (std::find(lit.begin(), lit.end(), i) != lit.end()) { src.push_back(C.runes[i]); continue; } src.push_back(((C.runes[i] - key[j % key.size()]) % N + N) % N); j++; }
        };
        { auto [a, b] = seg(0); for (int i = a; i < b; i++) src.push_back(28 - C.runes[i]); }
        vig(1, {23, 10, 1, 10, 9, 10, 16, 26}, {232, 258, 268, 316, 343, 344, 434, 605, 627, 649, 698});
        { auto [a, b] = seg(2); for (int i = a; i < b; i++) src.push_back(C.runes[i]); }
        { auto [a, b] = seg(3); for (int i = a; i < b; i++) src.push_back((28 - C.runes[i] + 3) % N); }
        { auto [a, b] = seg(4); for (int i = a; i < b; i++) src.push_back(C.runes[i]); }
        vig(5, {0, 10, 4, 0, 1, 19, 0, 18, 4, 18, 9, 0, 18}, {2438, 2447});
        { auto [a, b] = seg(6); for (int i = a; i < b; i++) src.push_back(C.runes[i]); }
        { auto [a, b] = seg(16); auto P = primes(200); int j = 0; for (int i = a; i < b; i++) { if (i == 15809) { src.push_back(C.runes[i]); continue; } src.push_back(((C.runes[i] - (P[j] - 1)) % N + N) % N); j++; } }
        { auto [a, b] = seg(17); for (int i = a; i < b; i++) src.push_back(C.runes[i]); }
    }
    bool gp = name.find("_gp") != std::string::npos, sum = name.find("gpsum") != std::string::npos;
    std::vector<int> o(n); int s = 0;
    for (size_t i = 0; i < n; i++) { int r = src[i % src.size()]; int v = gp ? GP[r] % N : r; if (sum) { s = (s + GP[r]) % N; v = s; } o[i] = v; }
    return o;
}
}  // namespace lp

namespace lp {
// Keys derived from the "An End" 512-bit hash and the 256-byte base-60 block.
inline std::vector<uint8_t> an_end_hash() {
    static const std::string h = "36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4";
    std::vector<uint8_t> v; for (size_t i = 0; i < h.size(); i += 2) v.push_back((uint8_t)std::stoi(h.substr(i, 2), nullptr, 16)); return v;
}
inline std::vector<uint8_t> base60_block() {
    static const std::string TRP = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
    std::string t = read_file(TRP); size_t s = t.find("3N-3p-2l"); std::vector<uint8_t> B;
    auto dg = [](char c) { if (c >= '0' && c <= '9') return c - '0'; if (c >= 'A' && c <= 'Z') return c - 'A' + 10; if (c >= 'a' && c <= 'z') return c - 'a' + 36; return -1; };
    for (size_t i = s; B.size() < 256;) { char a = t[i], b = t[i + 1]; if (a >= '0' && a <= '4' && dg(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { B.push_back(dg(a) * 60 + dg(b)); i += 3; } else i++; }
    return B;
}
// names: lp_hash_b29 (hash as integer, base-29 digits MSB first, repeating), lp_hash_b29r (LSB first),
//        lp_hash_bytes (bytes mod 29, repeating),
//        lp_sha_<seed>_<mode>[_rej]: seed in {hash, hex, b60}; mode chain (H_{i+1}=SHA512(H_i)) or ctr (SHA512(seed||i));
//        bytes mod 29, or with _rej rejection of bytes >= 232 (unbiased)
inline std::vector<int> hash_stream(const std::string& name, size_t n) {
    auto H = an_end_hash(); std::vector<int> o;
    if (name == "lp_hash_b29" || name == "lp_hash_b29r") {
        std::vector<uint8_t> x = H; std::vector<int> d;
        auto zero = [&] { for (auto b : x) if (b) return false; return true; };
        while (!zero()) { int r = 0; for (auto& b : x) { int cur = r * 256 + b; b = cur / 29; r = cur % 29; } d.push_back(r); }  // LSB first
        if (name == "lp_hash_b29") std::reverse(d.begin(), d.end());
        for (size_t i = 0; i < n; i++) { o.push_back(d[i % d.size()]); } return o;
    }
    if (name == "lp_hash_bytes") { for (size_t i = 0; i < n; i++) o.push_back(H[i % H.size()] % 29); return o; }
    // lp_sha_<seed>_<mode>[_rej]; seed = hash | hex | b60 | s:TEXT (ASCII, + for space)
    std::string rest = name.substr(7); bool rej = rest.size() > 4 && rest.substr(rest.size() - 4) == "_rej"; if (rej) rest = rest.substr(0, rest.size() - 4);
    std::string seedname = rest.substr(0, rest.find('_')), mode = rest.substr(rest.find('_') + 1);
    std::vector<uint8_t> seed;
    if (seedname == "hash") seed = H;
    else if (seedname == "hex") { std::string h = sha::hex(H); seed.assign(h.begin(), h.end()); }
    else if (seedname == "b60") seed = base60_block();
    else if (seedname.rfind("s:", 0) == 0) { std::string s = seedname.substr(2); for (auto& ch : s) if (ch == '+') ch = ' '; seed.assign(s.begin(), s.end()); }  // ASCII text seed, '+' = space
    else throw std::runtime_error("bad seed " + seedname);
    std::vector<uint8_t> cur = seed; uint32_t ctr = 0;
    while (o.size() < n) {
        std::vector<uint8_t> blk;
        if (mode == "chain") { cur = sha::sha512(cur); blk = cur; }
        else { std::vector<uint8_t> m = seed; for (int i = 3; i >= 0; i--) m.push_back((uint8_t)(ctr >> (8 * i))); ctr++; blk = sha::sha512(m); }
        for (auto b : blk) { if (rej && b >= 232) continue; o.push_back(b % 29); if (o.size() >= n) break; }
    }
    return o;
}
}  // namespace lp

namespace lp {
// Keys following the page-30 grid "recipe" (3301 - p_k, prime index k stepping by Fibonacci numbers).
//   gfib_pstep_cyc     p_j, j += 1,1,1,2,3,5,...,377 (the grid's 15 index steps), cycling
//   gfib_pstep_mod29   p_j, j += F_i mod 29 (step 0 = stay)
//   gfib_pstep_mod29nz p_j, j += F_i mod 29 with 0 -> 29
//   gfib_blocks        p_j, j = k[i mod 16] + 988*floor(i/16) (grid indices, repeated in blocks)
//   gfib_blocks_cells  3301 - p_j, same j
//   gfib_p_plus_F      p_n + F_n ; gfib_p_times_F p_n * F_n ; gfib_p_plus_L p_n + L_n (Lucas)
//   gfib_p_at_F        p_{(F_n mod 3301) + 1}
inline std::vector<int> grid_stream(const std::string& name, size_t n) {
    static const int DK[15] = {1,1,1,2,3,5,8,13,21,34,55,89,144,233,377};
    static const int K16[16] = {1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988};
    std::vector<int> F(n + 2), Lu(n + 2); F[0] = 0; F[1] = 1; Lu[0] = 2; Lu[1] = 1;
    for (size_t i = 2; i < n + 2; i++) { F[i] = (F[i - 1] + F[i - 2]) % N; Lu[i] = (Lu[i - 1] + Lu[i - 2]) % N; }
    std::vector<size_t> J(n); size_t j = 1;
    for (size_t i = 0; i < n; i++) {
        if (name == "gfib_pstep_cyc") { J[i] = j; j += DK[i % 15]; }
        else if (name == "gfib_pstep_mod29") { J[i] = j; j += F[i]; }
        else if (name == "gfib_pstep_mod29nz") { J[i] = j; j += F[i] ? F[i] : 29; }
        else if (name == "gfib_blocks" || name == "gfib_blocks_cells") J[i] = K16[i % 16] + 988 * (i / 16);
        else if (name == "gfib_p_at_F") { /* needs true F_n mod 3301 */ static std::vector<int> F3; if (F3.size() < n) { F3.assign(n, 0); int a = 0, b = 1; for (size_t t = 0; t < n; t++) { F3[t] = a; int c = (a + b) % 3301; a = b; b = c; } } J[i] = F3[i] + 1; }
        else J[i] = i + 1;
    }
    size_t mx = *std::max_element(J.begin(), J.end()); auto P = primes(mx + 1);
    std::vector<int> o(n);
    for (size_t i = 0; i < n; i++) { int64_t p = P[J[i] - 1]; int v;
        if (name == "gfib_blocks_cells") v = (int)(((3301 - p) % N + N) % N);
        else if (name == "gfib_p_plus_F") v = (int)((p + F[i + 1]) % N);
        else if (name == "gfib_p_times_F") v = (int)((p % N) * F[i + 1] % N);
        else if (name == "gfib_p_plus_L") v = (int)((p + Lu[i]) % N);
        else v = (int)(p % N);
        o[i] = v; }
    return o;
}
}  // namespace lp

namespace lp {
// Keys generated from the segment-14 header numbers 1033 and 3301 (Babylonian 17,13 / 55,1). All values taken mod 29.
//   n33_pow_<b>_<m>        b^n mod m                       (n = 0,1,2,...)
//   n33_idxpow_<e>_<m>     n^e mod m                       (n = 1,2,...)
//   n33_lcg_<a>_<c>_<m>    x <- (a x + c) mod m, x0 = 1
//   n33_sq_<s>_<m>         x <- x^2 mod m, x0 = s          (Blum-Blum-Shub-like)
//   n33_digits_<b>_<m>     digits in base b of 1/m (long division), e.g. base 60 of 1/3301
inline std::vector<int> n33_stream(const std::string& name, size_t n) {
    std::vector<std::string> f; { std::string cur; for (char c : name.substr(4) + "_") { if (c == '_') { f.push_back(cur); cur.clear(); } else cur += c; } }
    auto P = [](uint64_t b, uint64_t e, uint64_t m) { uint64_t r = 1 % m; b %= m; while (e) { if (e & 1) r = (unsigned __int128)r * b % m; b = (unsigned __int128)b * b % m; e >>= 1; } return r; };
    std::vector<int> o(n);
    if (f[0] == "pow") { uint64_t b = std::stoull(f[1]), m = std::stoull(f[2]), x = 1; for (size_t i = 0; i < n; i++) { o[i] = x % N; x = (unsigned __int128)x * b % m; } }
    else if (f[0] == "idxpow") { uint64_t e = std::stoull(f[1]), m = std::stoull(f[2]); for (size_t i = 0; i < n; i++) o[i] = P(i + 1, e, m) % N; }
    else if (f[0] == "lcg") { uint64_t a = std::stoull(f[1]), c = std::stoull(f[2]), m = std::stoull(f[3]), x = 1; for (size_t i = 0; i < n; i++) { o[i] = x % N; x = ((unsigned __int128)a * x + c) % m; } }
    else if (f[0] == "sq") { uint64_t x = std::stoull(f[1]), m = std::stoull(f[2]); for (size_t i = 0; i < n; i++) { x = (unsigned __int128)x * x % m; o[i] = x % N; } }
    else if (f[0] == "digits") { uint64_t b = std::stoull(f[1]), m = std::stoull(f[2]), r = 1; for (size_t i = 0; i < n; i++) { r *= b; o[i] = (r / m) % N; r %= m; } }
    else throw std::runtime_error("bad n33 stream " + name);
    return o;
}
}  // namespace lp
