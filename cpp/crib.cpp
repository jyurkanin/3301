// Crib "CIRCUMFERENCES" on the 14-rune unsolved words. Key fragments in each convention; search key-stream library
// for the fragment at any offset <= OFF allowing up to 2 collision skips; structural checks; calibrated vs random cribs.
#include <cstdio>
#include <random>
#include <functional>
#include <cmath>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static int rid(const std::string& l) { for (int i = 0; i < N; i++) if (LAT[i] == l) return i; return -1; }
// longest prefix-free match allowing skips: number of fragment positions matched in order with <= S extra skips
static bool match(const std::vector<int>& s, size_t o, const std::vector<int>& f, int S) {
    std::function<bool(size_t, size_t, int)> go = [&](size_t i, size_t j, int sk) -> bool { if (i == f.size()) return true; if (j >= s.size()) return false;
        if (s[j] == f[i] && go(i + 1, j + 1, sk)) return true; return sk < S && i > 0 && go(i, j + 1, sk + 1); };
    return go(0, o, 0); }
int main() {
    Corpus C(TR);
    std::vector<std::string> sp = {"c","i","r","c","u","m","f","e","r","e","n","c","e","s"}; std::vector<int> P; for (auto& x : sp) P.push_back(rid(x));
    std::vector<int> pos = {6202, 8832, 13250};
    const char* CN[] = {"c=p+k (k=c-p)", "c=p-k (k=p-c)", "c=k-p (k=c+p)", "atbash p, k=c-p'", "atbash p, k=p'-c", "atbash p, k=c+p'"};
    std::vector<std::string> names = {"primes","totient","naturals","fib","phi_n","sigma_n","sum_phi_n","prime_cumsum","totient_cumsum","n_times_prime","prime_indexed_primes","primes_stride2","primes_stride3","sophie_germain","twin_lower","emirp","pi29","e29","inv3301","inv1033","lp_text","lp_text_gp","lp_sha_hash_chain","lp_sha_hash_ctr","lp_sha_hex_chain","lp_sha_b60_chain"};
    const size_t OFF = 1000000; std::vector<std::vector<int>> S; for (auto& nm : names) S.push_back(stream(nm, (nm == "pi29" || nm == "e29") ? 20040 : OFF + 40));
    for (int w : pos) for (int cv = 0; cv < 6; cv++) {
        std::vector<int> k; for (int i = 0; i < 14; i++) { int c = C.runes[w + i], p = cv >= 3 ? 28 - P[i] : P[i]; int m = cv % 3; k.push_back((((m == 0 ? c - p : m == 1 ? p - c : c + p)) % N + N) % N); }
        std::printf("pos %5d %-18s key:", w, CN[cv]); for (int x : k) std::printf(" %2d", x);
        std::vector<int> d; for (int i = 1; i < 14; i++) d.push_back(((k[i] - k[i - 1]) % N + N) % N);
        std::printf(" | diffs:"); for (int x : d) std::printf(" %2d", x);
        // library search: exact match of all 14 with <=2 skips
        std::string hits; for (size_t si = 0; si < S.size(); si++) for (size_t o = 0; o + 40 < S[si].size(); o++) if (S[si][o] == k[0] && match(S[si], o, k, 2)) { hits += " " + names[si] + "@" + std::to_string(o); if (hits.size() > 200) break; }
        std::printf(" | library:%s\n", hits.empty() ? " none" : hits.c_str()); }
    // expected false hits: 26 streams * 1e6 offsets * (#paths ~ C(15,2)) / 29^14 ~ negligible
    std::printf("chance of a random 14-rune match anywhere in library (<=2 skips): ~%.1e\n", 26.0 * OFF * 106 / std::pow(29.0, 14));
    // do the three cipher words relate under CIRCUMFERENCES? (same key => identical cipher words; differences of words)
    for (int a = 0; a < 3; a++) for (int b = a + 1; b < 3; b++) { std::printf("cipher diff word%d-word%d:", a, b); for (int i = 0; i < 14; i++) std::printf(" %2d", ((C.runes[pos[a] + i] - C.runes[pos[b] + i]) % N + N) % N); std::printf("\n"); }
}
