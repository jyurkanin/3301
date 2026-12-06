// The 256-byte base-60 block (segment 15) as a transposition and as a substitution table (attempts BP1).
// A  transposition of the ciphertext: permutations of 256 from the bytes (stable rank, ties forward/backward, + inverses)
//    and 16x16 columnar transpositions keyed by each 16-byte row (+ inverses); applied to runes in 256-blocks from the
//    text start, to runes restarting at each segment, and to words in 256-word blocks. Metrics: doublets, bigram IoC,
//    mean 4-gram score. Null: 300 random permutations applied the same way.
// B  substitution: 29-rune alphabets from the bytes (first-appearance order of b mod 29; stable rank of bytes 0-28,
//    of the last 29 bytes, and of b[GP value]) and inverses, applied to the ciphertext, then the "An End" method
//    (totient / prime stream, 6 conventions, start offsets 0..2000 at every segment and page start), best 4-gram score
//    on 80 runes. Null: 16 random alphabets through the same search.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
static int digit(char c) { if (c >= '0' && c <= '9') return c - '0'; if (c >= 'A' && c <= 'Z') return c - 'A' + 10; if (c >= 'a' && c <= 'z') return c - 'a' + 36; return -1; }
typedef std::vector<int> V;
static V rankperm(const V& b, bool tieRev) { V idx(b.size()); std::iota(idx.begin(), idx.end(), 0); std::stable_sort(idx.begin(), idx.end(), [&](int x, int y) { return b[x] != b[y] ? b[x] < b[y] : (tieRev ? x > y : x < y); }); return idx; } // idx[k] = position of k-th smallest
static V inv(const V& p) { V q(p.size()); for (size_t i = 0; i < p.size(); i++) q[p[i]] = i; return q; }
// apply gather permutation P (out[k] = in[P[k]]) to blocks of size |P| ; partial last block: keep indices < len in order
template <class T> static std::vector<T> applyBlocks(const std::vector<T>& in, const V& P) { std::vector<T> out; size_t n = P.size();
    for (size_t s = 0; s < in.size(); s += n) { size_t len = std::min(n, in.size() - s); for (size_t k = 0; k < n; k++) if ((size_t)P[k] < len) out.push_back(in[s + P[k]]); } return out; }
int main() {
    std::string t = read_file(TR); size_t s0 = t.find("3N-3p-2l"); V B;
    for (size_t i = s0; B.size() < 256 && i + 1 < t.size();) { char a = t[i], b = t[i + 1]; if (a >= '0' && a <= '4' && digit(b) >= 0 && (t[i + 2] == '-' || t[i + 2] == '/')) { B.push_back(digit(a) * 60 + digit(b)); i += 2; } else i++; }
    Corpus C(TR); auto eng = english(EN, 900000); NGram lm(eng);
    std::vector<V> segR, segW; for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); V r(C.runes.begin() + a, C.runes.begin() + b); segR.push_back(r); }
    std::vector<V> words; for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); for (int i = a; i < b; i++) { if (i == a || C.word[i] != C.word[i - 1]) words.push_back({}); words.back().push_back(C.runes[i]); } }
    V U; for (auto& r : segR) U.insert(U.end(), r.begin(), r.end());
    auto metrics = [&](const V& r) { double d = 0; std::vector<double> bg(29 * 29, 0); for (size_t i = 1; i < r.size(); i++) { d += r[i] == r[i - 1]; bg[r[i - 1] * 29 + r[i]]++; }
        double n = r.size() - 1, ic = 0; for (double c : bg) ic += c * (c - 1); ic = ic / (n * (n - 1)) * 841; double sc = 0; int A = 0, Bq = 0, D = 0, m = 0; for (int x : r) { sc += lm.lp(m, A, Bq, D, x); A = Bq; Bq = D; D = x; if (m < 3) m++; } return std::array<double, 3>{d, ic, sc / r.size()}; };
    auto m0 = metrics(U); std::printf("original ciphertext: doublets %.0f, bigram IoC %.4f, 4-gram %.3f (%zu runes)\n", m0[0], m0[1], m0[2], U.size());
    // ----- A -----
    std::vector<std::pair<std::string, V>> perms; { V r = rankperm(B, false), rr = rankperm(B, true); perms.push_back({"rank", r}); perms.push_back({"rank-inv", inv(r)}); perms.push_back({"rank(ties rev)", rr}); perms.push_back({"rank(ties rev)-inv", inv(rr)});
        for (int row = 0; row < 16; row++) { V key(B.begin() + 16 * row, B.begin() + 16 * row + 16); V order = rankperm(key, false); V P; for (int c : order) for (int r2 = 0; r2 < 16; r2++) P.push_back(r2 * 16 + c); perms.push_back({"columnar key row " + std::to_string(row), P}); perms.push_back({"columnar key row " + std::to_string(row) + " inv", inv(P)}); } }
    auto applyMode = [&](int mode, const V& P) { if (mode == 0) return applyBlocks(U, P); if (mode == 1) { V o; for (auto& r : segR) { auto x = applyBlocks(r, P); o.insert(o.end(), x.begin(), x.end()); } return o; }
        auto w = applyBlocks(words, P); V o; for (auto& x : w) o.insert(o.end(), x.begin(), x.end()); return o; };
    const char* mname[] = {"runes, 256-blocks from text start", "runes, 256-blocks restarting per segment", "words, 256-word blocks"};
    std::mt19937 rng(31); std::printf("\nA  TRANSPOSITION (z vs 300 random permutations applied the same way)\n");
    for (int mode = 0; mode < 3; mode++) { std::vector<std::array<double, 3>> nul; for (int k = 0; k < 300; k++) { V P(256); std::iota(P.begin(), P.end(), 0); std::shuffle(P.begin(), P.end(), rng); nul.push_back(metrics(applyMode(mode, P))); }
        double mu[3] = {0, 0, 0}, sd[3] = {0, 0, 0}; for (auto& q : nul) for (int j = 0; j < 3; j++) mu[j] += q[j] / nul.size(); for (auto& q : nul) for (int j = 0; j < 3; j++) sd[j] += (q[j] - mu[j]) * (q[j] - mu[j]) / nul.size(); for (int j = 0; j < 3; j++) sd[j] = std::sqrt(sd[j]);
        std::printf("  %s: random-perm null doublets %.1f ± %.1f, IoC %.4f ± %.4f, 4-gram %.3f ± %.3f\n", mname[mode], mu[0], sd[0], mu[1], sd[1], mu[2], sd[2]);
        double worst = 0; std::string wn; for (auto& [name, P] : perms) { auto q = metrics(applyMode(mode, P)); double z[3]; for (int j = 0; j < 3; j++) z[j] = (q[j] - mu[j]) / sd[j];
            for (int j = 0; j < 3; j++) if (std::fabs(z[j]) > std::fabs(worst)) { worst = z[j]; wn = name + (j == 0 ? " doublets" : j == 1 ? " IoC" : " 4-gram"); }
            if (name.rfind("rank", 0) == 0 || std::fabs(z[0]) > 3 || std::fabs(z[1]) > 3 || std::fabs(z[2]) > 3) std::printf("    %-26s doublets %4.0f (z %+5.2f)  IoC %.4f (z %+5.2f)  4-gram %.3f (z %+5.2f)\n", name.c_str(), q[0], z[0], q[1], z[1], q[2], z[2]); }
        std::printf("    largest |z| over %zu block permutations x 3 metrics: %.2f (%s)\n", perms.size(), std::fabs(worst), wn.c_str()); }
    // ----- B -----
    std::printf("\nB  SUBSTITUTION ALPHABETS from the bytes, then the An End method (stream from offsets 0..2000 at segment and page starts)\n");
    std::vector<std::pair<std::string, V>> alph; { V fa; std::set<int> seen; for (int x : B) if (seen.insert(x % 29).second) fa.push_back(x % 29); std::printf("  first-appearance order of b mod 29 covers %zu of 29 residues\n", fa.size());
        if (fa.size() == 29) { alph.push_back({"first-appearance(b mod 29)", fa}); alph.push_back({"first-appearance inv", inv(fa)}); }
        V b0(B.begin(), B.begin() + 29), b1(B.end() - 29, B.end()), bg; for (int r = 0; r < 29; r++) bg.push_back(B[GP[r]]);
        for (auto [nm, v] : {std::make_pair("rank bytes 0-28", b0), std::make_pair("rank last 29 bytes", b1), std::make_pair("rank b[GP(r)]", bg)}) { V rk = inv(rankperm(v, false)); alph.push_back({nm, rk}); alph.push_back({std::string(nm) + " inv", inv(rk)}); } }
    size_t nreal = alph.size(); for (int k = 0; k < 16; k++) { V a(29); std::iota(a.begin(), a.end(), 0); std::shuffle(a.begin(), a.end(), rng); alph.push_back({"random " + std::to_string(k), a}); }
    std::vector<int> starts; for (int s = 7; s <= 15; s++) { auto [a, b] = C.seg_range(s); if (b - a >= 80) starts.push_back(a); for (int i = a + 1; i < b; i++) if (C.page[i] != C.page[i - 1] && b - i >= 80) starts.push_back(i); }
    std::vector<V> KS = {stream("totient", 2100), stream("primes", 2100)}; const char* ksn[] = {"totient", "primes"};
    std::vector<std::string> res(alph.size()); std::vector<double> best(alph.size()); std::atomic<size_t> nx{0};
    auto worker = [&] { for (size_t ai; (ai = nx++) < alph.size();) { const V& sg = alph[ai].second; double b = -9; std::string desc;
        for (int st : starts) { int c[80]; for (int i = 0; i < 80; i++) c[i] = sg[C.runes[st + i]];
            for (int ks = 0; ks < 2; ks++) for (int o = 0; o <= 2000; o++) for (int cv = 0; cv < 6; cv++) { double sc = 0; int A = 0, Bq = 0, D = 0, m = 0;
                for (int i = 0; i < 80; i++) { int k = KS[ks][o + i]; int p = cv % 3 == 0 ? (c[i] - k + 29) % 29 : cv % 3 == 1 ? (c[i] + k) % 29 : (k - c[i] + 29) % 29; if (cv >= 3) p = 28 - p; sc += lm.lp(m, A, Bq, D, p); A = Bq; Bq = D; D = p; if (m < 3) m++; }
                sc /= 80; if (sc > b) { b = sc; std::string tx; int A2 = 0; (void)A2; for (int i = 0; i < 40; i++) { int k = KS[ks][o + i]; int p = cv % 3 == 0 ? (c[i] - k + 29) % 29 : cv % 3 == 1 ? (c[i] + k) % 29 : (k - c[i] + 29) % 29; if (cv >= 3) p = 28 - p; tx += LAT[p]; }
                    char buf[300]; std::snprintf(buf, sizeof buf, "seg %d page %d, %s off %d conv %d: %s", C.seg[st], C.page[st] - 15, ksn[ks], o, cv, tx.c_str()); desc = buf; } } }
        best[ai] = b; res[ai] = desc; } };
    std::vector<std::thread> th; for (int w = 0; w < 8; w++) th.emplace_back(worker); for (auto& x : th) x.join();
    std::vector<double> nb(best.begin() + nreal, best.end()); std::sort(nb.begin(), nb.end());
    for (size_t i = 0; i < nreal; i++) std::printf("  %-30s best %.3f  %s\n", alph[i].first.c_str(), best[i], res[i].c_str());
    std::printf("  random alphabets (16): best %.3f .. %.3f (median %.3f); hit threshold -2.55, English ~ -2.1\n", nb.front(), nb.back(), nb[8]);
    { V id(29); std::iota(id.begin(), id.end(), 0); (void)id; }
}
