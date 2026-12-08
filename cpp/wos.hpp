// WOS: word-order-invariant scorer (attempts WOS1). Each cipher word is decrypted on its own and scored as a whole English word, with no
// context across words, so any reordering of the plaintext words before encryption leaves the score unchanged.
//   word model   log( lam * P_dict(w) + (1 - lam) * P_char(w) ) - log P_null(w)
//                P_dict: word frequencies (two spellings: Gematria digraphs, and one rune per letter), Cicada's solved words boosted;
//                P_char: in-word 4-gram with word-boundary token (Witten-Bell interpolated); P_null: English length x uniform runes.
//   key model    key pointer = cipher index + drift d. Per rune: normal decryption (a doublet c == prev costs log(1-q));
//                doublet-repair skip (key advances one extra, allowed only when E(p, k_j) == prev; log q); literal F
//                (cipher F left unenciphered, key not used, as in An End); filler (one per word of >= 2 runes, rate r, either
//                consuming a key position or not); optional second filler in words of >= 5 runes.
//   window score = best over drift paths of the summed word scores. Early abort after A words below a threshold.
#pragma once
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
#include "lp.hpp"
namespace wos {
using namespace lp;
inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
// transliteration: sp 0 = Gematria (digraph runes, ing -> NG, k/q -> C, v -> U, z -> S, io -> IA), sp 1 = one rune per letter
inline std::vector<int> translit(const std::string& w, int sp) {
    static const std::vector<std::pair<std::string, int>> RD = [] { std::vector<std::pair<std::string, int>> r; for (int i = 0; i < 29; i++) r.push_back({LAT[i], i});
        r.push_back({"v", 1}); r.push_back({"k", 5}); r.push_back({"z", 15}); r.push_back({"q", 5}); r.push_back({"io", 27}); r.push_back({"ing", 21});
        std::stable_sort(r.begin(), r.end(), [](auto& x, auto& y) { return x.first.size() > y.first.size(); }); return r; }();
    static const int L1[26] = {24, 17, 5, 23, 18, 0, 6, 8, 10, 11, 5, 20, 19, 9, 3, 13, 5, 4, 15, 16, 1, 1, 7, 14, 26, 15};
    std::vector<int> o; if (sp == 1) { for (char c : w) o.push_back(L1[c - 'a']); return o; }
    for (size_t i = 0; i < w.size();) { bool ok = false; for (auto& [s, r] : RD) if (w.compare(i, s.size(), s) == 0) { o.push_back(r); i += s.size(); ok = true; break; } if (!ok) i++; } return o; }
inline std::vector<std::string> tokens(const std::string& t) { std::vector<std::string> o; std::string w; size_t a0 = t.find("*** START"), b0 = t.find("*** END"); size_t st = a0 == std::string::npos ? 0 : t.find('\n', a0) + 1, en = b0 == std::string::npos ? t.size() : b0;
    for (size_t i = st; i <= en; i++) { char c = i < en ? std::tolower((unsigned char)t[i]) : ' '; if (c >= 'a' && c <= 'z') w += c; else if (c == '\'') continue; else if (!w.empty()) { o.push_back(w); w.clear(); } } return o; }
inline uint64_t pack(const int* p, int L) { if (L > 12) return 0; uint64_t h = L; for (int i = 0; i < L; i++) h = h * 32 + p[i] + 1; return h; }
struct Model {
    std::vector<float> T;  // 30^4 log P(x | a b c), token 29 = boundary
    std::unordered_map<uint64_t, float> D; float plen[64]; float llam, l1lam, ldictmiss;
    static int ix(int a, int b, int c, int x) { return ((a * 30 + b) * 30 + c) * 30 + x; }
    std::vector<double> c4, c3, c2, c1, lh; std::unordered_map<uint64_t, double> dc; double tot = 0;
    void add(const std::vector<int>& w, double g) { if (c1.empty()) { c4.assign(30 * 30 * 30 * 30, 0); c3.assign(27000, 0); c2.assign(900, 0); c1.assign(30, 0); lh.assign(64, 0); } if (w.empty()) return;
        { int a = 29, b = 29, c = 29; for (size_t i = 0; i <= w.size(); i++) { int x = i < w.size() ? w[i] : 29; c4[ix(a, b, c, x)] += g; c3[(b * 30 + c) * 30 + x] += g; c2[c * 30 + x] += g; c1[x] += g; a = b; b = c; c = x; }
            uint64_t h = pack(w.data(), w.size()); if (h) dc[h] += g; tot += g; lh[std::min<size_t>(63, w.size())] += g; } }
    void finish(double lam) {
        // Witten-Bell interpolation
        auto wb = [](const double* cnt, int n, const std::vector<double>& lower, std::vector<double>& out) { double s = 0; int t = 0; for (int x = 0; x < n; x++) { s += cnt[x]; t += cnt[x] > 0; } for (int x = 0; x < n; x++) out[x] = s > 0 ? (cnt[x] + t * lower[x]) / (s + t) : lower[x]; };
        std::vector<double> p1(30), p2(30), p3(30), p4(30); double s1 = 0; for (int x = 0; x < 30; x++) s1 += c1[x] + 1; for (int x = 0; x < 30; x++) p1[x] = (c1[x] + 1) / s1;
        T.assign(30 * 30 * 30 * 30, 0);
        for (int c = 0; c < 30; c++) { wb(&c2[c * 30], 30, p1, p2); for (int b = 0; b < 30; b++) { wb(&c3[(b * 30 + c) * 30], 30, p2, p3); for (int a = 0; a < 30; a++) { wb(&c4[ix(a, b, c, 0)], 30, p3, p4); for (int x = 0; x < 30; x++) T[ix(a, b, c, x)] = std::log(p4[x]); } } }
        D.clear(); for (auto& [h, n] : dc) if (n >= 1.5) D[h] = std::log(n / tot); double lt = 0; for (int L = 1; L < 64; L++) lt += lh[L] + 0.5; for (int L = 0; L < 64; L++) plen[L] = std::log((lh[L] + 0.5) / lt);
        llam = std::log(lam); l1lam = std::log(1 - lam); c4.clear(); c4.shrink_to_fit(); dc.clear(); }
    float wllr(const int* p, int L) const { if (L <= 0) return -30; int a = 29, b = 29, c = 29; float lc = 0; for (int i = 0; i < L; i++) { lc += T[ix(a, b, c, p[i])]; a = b; b = c; c = p[i]; } lc += T[ix(a, b, c, 29)];
        float lp = l1lam + lc; uint64_t h = pack(p, L); if (h) { auto it = D.find(h); if (it != D.end()) { float ld = llam + it->second; lp = std::max(lp, ld) + std::log1p(std::exp(-std::fabs(lp - ld))); } }
        return lp - (plen[std::min(L, 63)] - L * 3.3672958f); }
};
struct Win { std::vector<int> c; std::vector<int> ws, wl; std::vector<char> rst; std::vector<long> roff; int prev = -1; int seg = 0, page = 0; int start = 0; };  // c: runes; ws/wl: word start (relative) and length
struct Params { double r = 0.40, q = 0.81, fcons = 0.5, lit = 0.5, r2 = 0.05; bool fill = true, fill2 = true, skip = true, litF = true; };
inline double ABT[8] = {-1e9, -1e9, -1e9, -1e9, -1e9, -1e9, -1e9, -1e9};  // staged abort thresholds after n words (only when abortAt > 0)
static const int DLO = -40, DHI = 24, NDS = DHI - DLO;
struct Scorer {
    const Model* M; Params P; double lr, l1r, lq, l1q, lfc, l1fc, llit, lr2;
    explicit Scorer(const Model* m, Params p = {}) : M(m), P(p) { lr = std::log(P.r); l1r = std::log(1 - P.r); lq = std::log(P.q); l1q = std::log(1 - P.q); lfc = std::log(P.fcons); l1fc = std::log(1 - P.fcons); llit = std::log(P.lit); lr2 = std::log(P.r2); }
    // K: key values (already mod 29, shift applied), off: key index of window position 0. Returns summed word score of the first nw words.
    template <bool TR> double run(const Win& w, const int* K, long klen, long off, int mode, bool atb, int nw, int abortAt, double abortThr, std::string* txt = nullptr) const {
        double best[NDS], nb[NDS]; std::string bs[NDS], ns[NDS]; for (int d = 0; d < NDS; d++) best[d] = -1e30; best[-DLO] = 0;
        int nwords = std::min<int>(nw, w.ws.size()); int buf[64]; int kbase = 0; long roc = w.roff.empty() ? 0 : w.roff[0];
        for (int wi = 0; wi < nwords; wi++) { if (!w.rst.empty() && w.rst[wi] && wi > 0) { int bd = 0; for (int d = 0; d < NDS; d++) if (best[d] > best[bd]) bd = d; double bv = best[bd]; std::string bstr = TR ? bs[bd] : std::string(); for (int d = 0; d < NDS; d++) best[d] = -1e30; best[-DLO] = bv; if (TR) bs[-DLO] = bstr + "|"; kbase = w.ws[wi]; if (!w.roff.empty()) roc = w.roff[wi]; } for (int d = 0; d < NDS; d++) nb[d] = -1e30; int s0 = w.ws[wi], L = w.wl[wi];
            for (int d0 = 0; d0 < NDS; d0++) { if (best[d0] < -1e29) continue; double base = best[d0];
                // depth-first over runes: (t, d, nf, len, prior)
                struct Fr { int t, d, nf, len; double pr; std::string s; };
                auto rec = [&](auto&& self, int t, int d, int nf, int len, double pr, std::string& s) -> void {
                    if (t == L) { if (len == 0) return; double fp = L >= 2 ? (nf == 0 ? l1r : 0) : 0; double v = base + pr + fp + M->wllr(buf, len); if (v > nb[d - DLO]) { nb[d - DLO] = v; if (TR) ns[d - DLO] = bs[d0] + (wi ? "." : "") + s; } return; }
                    int i = s0 + t; int x = w.c[i]; int prev = i ? w.c[i - 1] : w.prev; long ptr = off + roc + (i - kbase) + d; if (ptr < 0 || ptr + 1 >= klen) return; int k = K[ptr];
                    { int p = Dc(x, k, mode, atb); buf[len] = p; size_t sl = s.size(); if (TR) s += LAT[p]; self(self, t + 1, d, nf, len + 1, pr + (x == prev ? l1q : 0), s); if (TR) s.resize(sl); }
                    if (P.skip && prev >= 0 && d + 1 < DHI) { int p2 = Dc(x, K[ptr + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) { buf[len] = p2; size_t sl = s.size(); if (TR) s += LAT[p2]; self(self, t + 1, d + 1, nf, len + 1, pr + lq, s); if (TR) s.resize(sl); } }
                    if (P.litF && x == 0 && d - 1 >= DLO) { buf[len] = 0; size_t sl = s.size(); if (TR) s += "F"; self(self, t + 1, d - 1, nf, len + 1, pr + llit, s); if (TR) s.resize(sl); }
                    if (P.fill && L >= 2 && x != prev && (nf == 0 || (P.fill2 && nf == 1 && L >= 5))) { double fpr = nf == 0 ? lr - std::log((double)L) : lr2 - std::log((double)L); size_t sl = s.size(); if (TR) s += "_";
                        if (d - 1 >= DLO) self(self, t + 1, d - 1, nf + 1, len, pr + fpr + l1fc, s); self(self, t + 1, d, nf + 1, len, pr + fpr + lfc, s); if (TR) s.resize(sl); } };
                std::string s; rec(rec, 0, d0 + DLO, 0, 0, 0.0, s); }
            double mx = -1e30; for (int d = 0; d < NDS; d++) { best[d] = nb[d]; if (TR) bs[d] = ns[d]; mx = std::max(mx, nb[d]); }
            if (wi + 1 == abortAt && mx < abortThr) return mx - 1e6; if (abortAt > 0 && wi + 1 < 8 && mx < ABT[wi + 1]) return mx - 1e6; }
        double mx = -1e30; int bd = 0; for (int d = 0; d < NDS; d++) if (best[d] > mx) { mx = best[d]; bd = d; } if (TR && txt) *txt = bs[bd]; return mx; }
};
// build the model from text files (Gutenberg bodies etc.) + Cicada's solved words (weight boost)
inline Model build_model(const std::vector<std::string>& files, const std::vector<std::vector<int>>& cicada, double lam = 0.6, size_t maxw = 40000000) {
    Model M; size_t n = 0;
    for (auto& f : files) { auto T = tokens(read_file(f)); for (auto& t : T) { M.add(translit(t, 0), 0.8); M.add(translit(t, 1), 0.2); } n += T.size(); if (n > maxw) break; }
    for (int r = 0; r < 200; r++) for (auto& w : cicada) M.add(w, 1.0);
    M.finish(lam); return M; }
}  // namespace wos
