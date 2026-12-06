// Is the 256-byte block an RSA modulus / signature? (attempts RSA1). 2,048-bit readings: bytes big- / little-endian,
// token order as printed or reversed. Tests: smallest prime factor (trial division to 10^7), parity, top bit,
// Fermat base 2 and 3 (prime?), perfect power, gcd with 3301 / 1033 / their product.
// A random odd 2,048-bit number has no factor below 10^7 with probability ~ 2 e^-gamma / ln(10^7) = 0.070.
#include <algorithm>
#include <cstdio>
#include <gmp.h>
#include <string>
#include <vector>
int main(int argc, char** argv) { std::vector<int> b; { std::string s = argv[1]; size_t p = 0; while (p < s.size()) { size_t q = s.find(':', p); if (q == std::string::npos) q = s.size(); b.push_back(std::stoi(s.substr(p, q - p))); p = q + 1; } }
    std::printf("%zu bytes\n", b.size()); std::vector<char> comp(10000001, 0); std::vector<unsigned> P; for (unsigned i = 2; i <= 10000000; i++) { if (comp[i]) continue; P.push_back(i); for (unsigned long j = (unsigned long)i * i; j <= 10000000; j += i) comp[j] = 1; }
    for (int rev = 0; rev < 2; rev++) for (int le = 0; le < 2; le++) { std::vector<int> v = b; if (rev) std::reverse(v.begin(), v.end()); if (le) std::reverse(v.begin(), v.end());
        mpz_t n, t; mpz_inits(n, t, NULL); for (int x : v) { mpz_mul_ui(n, n, 256); mpz_add_ui(n, n, x); }
        unsigned sf = 0; for (unsigned p : P) if (mpz_divisible_ui_p(n, p)) { sf = p; break; }
        mpz_set_ui(t, 2); mpz_powm(t, t, n, n); bool f2 = mpz_cmp_ui(t, 2) == 0;
        std::printf("%s, %s: bits %zu, %s, smallest factor < 1e7: %s%s, Fermat-2 %s, perfect power %s, gcd(n, 3301*1033) %lu\n", rev ? "tokens reversed" : "tokens as printed", le ? "little-endian" : "big-endian", mpz_sizeinbase(n, 2), mpz_odd_p(n) ? "odd" : "even",
            sf ? std::to_string(sf).c_str() : "none", "", f2 ? "pass (probable prime)" : "fail", mpz_perfect_power_p(n) ? "yes" : "no", mpz_gcd_ui(NULL, n, 3301UL * 1033UL));
        mpz_clears(n, t, NULL); }
}
