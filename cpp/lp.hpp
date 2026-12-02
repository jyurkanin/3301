// Core Liber Primus helpers: Gematria Primus, transcription parser, English->runes, n-gram model, key streams.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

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
    std::vector<int> runes, seg, page, line, word, wpos;
    int nseg = 0;
    explicit Corpus(const std::string& path) {
        std::string text = read_file(path);
        if (text.rfind("Delimiters", 0) == 0) text = text.substr(text.find("\n\n") + 2);
        auto cps = utf8_decode(text);
        int s = 0, p = 0, l = 0, w = 0, wp = 0; bool started = false;
        for (uint32_t ch : cps) {
            int r = rune_index(ch);
            if (r >= 0) {
                runes.push_back(r); seg.push_back(s); page.push_back(p); line.push_back(l); word.push_back(w); wpos.push_back(wp);
                wp++; started = true;
            } else if (ch == '-' || ch == '.' || ch == '&' || ch == '$' || ch == 0xA7) {
                if (wp) w++;
                wp = 0;
                if (ch == '$' && started) s++;
            } else if (ch == '/') {
                l++;
            } else if (ch == '%') {
                if (started) p++;
                if (wp) w++;
                wp = 0; l++;
            }
        }
        nseg = seg.empty() ? 0 : seg.back() + 1;
    }
    std::pair<int, int> seg_range(int s) const {
        int a = -1, b = -1;
        for (int i = 0; i < (int)runes.size(); i++) if (seg[i] == s) { if (a < 0) a = i; b = i + 1; }
        return {a, b};
    }
};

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

inline std::vector<int> stream(const std::string& name, size_t n) {
    std::vector<int64_t> v(n);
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
    throw std::runtime_error("unknown stream " + name);
}

}  // namespace lp
