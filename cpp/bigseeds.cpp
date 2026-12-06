// Big-integer seed candidates for Python random.seed(<int>) (attempts PRNG7), printed in hex one per line: the LP "An End" SHA-512 hash as
// an integer; b^k for b in {3301, 1033, 29, 3, 3301*1033}, k = 1..60; primorials up to 173#; decimal concatenations of 3301 and 1033.
#include <cstdio>
#include <gmpxx.h>
int main() { std::puts("36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4");
    for (unsigned long b : {3301ul, 1033ul, 29ul, 3ul, 3301ul * 1033ul}) { mpz_class x = 1; for (int k = 1; k <= 60; k++) { x *= b; std::puts(x.get_str(16).c_str()); } }
    mpz_class p = 1; for (unsigned long q = 2; q <= 173; q++) { bool pr = true; for (unsigned long d = 2; d * d <= q; d++) if (q % d == 0) pr = false; if (pr) { p *= q; std::puts(p.get_str(16).c_str()); } }
    for (const char* s : {"33011033", "10333301", "33013301", "10331033", "3301103333011033", "33013301330133013301", "1033103310331033", "3301330133013301"}) { mpz_class x(s, 10); std::puts(x.get_str(16).c_str()); } }
