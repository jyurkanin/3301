// Key restarts at numbered items: segment 14 has "1".."5" item numbers; segment 9 has a lone "7".
// Hypothesis: the key stream restarts (same offset) right after each item number. Decode first L runes after each
// number with collision rule + literal F (greedy), sum LM log-prob over items. Validate on planted text first.
#include <cstdio>
#include <random>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::vector<std::string> EN = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
struct Conv { int mode; bool atb;
    int E(int p, int k) const { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % N) + N) % N; }
    int D(int c, int k) const { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % N) + N) % N; return atb ? 28 - p : p; } };
static double dec(const std::vector<int>& R, const std::vector<int>& starts, int L, const int* ks, const Conv& cv, const NGram& lm, std::string* txt = nullptr) {
    double s = 0; int n = 0;
    for (int a : starts) { int j = 0, prev = a ? R[a - 1] : -1, m = 0, x1 = 0, x2 = 0, x3 = 0;
        for (int i = 0; i < L && a + i < (int)R.size(); i++) { int x = R[a + i]; int p = cv.D(x, ks[j]); double v = lm.lp(m, x1, x2, x3, p); int adv = 1;
            if (prev >= 0) { int p2 = cv.D(x, ks[j + 1]); if (cv.E(p2, ks[j]) == prev) { double v2 = lm.lp(m, x1, x2, x3, p2); if (v2 > v) { v = v2; p = p2; adv = 2; } } }
            if (x == F) { double v3 = lm.lp(m, x1, x2, x3, F) - 0.7; if (v3 > v) { v = v3; p = F; adv = 0; } }
            s += v; n++; j += adv; prev = x; x1 = x2; x2 = x3; x3 = p; if (m < 3) m++; if (txt) *txt += LAT[p]; }
        if (txt) *txt += "|"; }
    return s / n;
}
int main(int argc, char** argv) {
    // locate rune indices right after digit tokens
    std::string t = read_file(TR); t = t.substr(t.find("\n\n") + 2); auto cps = utf8_decode(t);
    std::vector<std::pair<int, int>> after;  // (digit value, rune index)
    int ri = 0; int pending = -1; std::string num;
    for (uint32_t ch : cps) { if (rune_index(ch) >= 0) { if (pending >= 0) { after.push_back({pending, ri}); pending = -1; } ri++; num.clear(); }
        else if (ch >= '0' && ch <= '9') num += (char)ch; else { if (!num.empty() && num.size() == 1 && (ch == '-' || ch == '/')) pending = num[0] - '0'; num.clear(); } }
    Corpus C(TR);
    std::vector<int> items, seven;
    for (auto [d, i] : after) { if (C.seg[i] == 14) items.push_back(i); if (C.seg[i] == 9) seven.push_back(i); }
    std::printf("item starts in seg 14: "); for (int i : items) std::printf("%d ", i); std::printf("| after '7' in seg 9: "); for (int i : seven) std::printf("%d ", i); std::printf("\n");
    auto eng = english(EN, 800000); NGram lm(eng); std::vector<Conv> cv; for (int m = 0; m < 3; m++) for (bool a : {false, true}) cv.push_back({m, a});
    std::vector<std::string> names = {"primes","totient","naturals","fib","phi_n","sigma_n","sum_phi_n","prime_cumsum","totient_cumsum","n_times_prime","prime_indexed_primes","primes_stride2","primes_stride3","pi29","e29","inv3301","inv1033","lp_text","lp_sha_hash_chain","lp_sha_hash_ctr"};
    const int OFF = 200000, L = 30;
    // validation: plant English at the item positions with phi_n offset 777, conv add
    { auto ks = stream("phi_n", OFF + 500); std::vector<int> R = C.runes; std::mt19937 rng(1); int pos = rng() % 500000;
      for (int a : items) { int j = 777, prev = R[a - 1]; for (int i = 0; i < 60; i++) { int c = cv[0].E(eng[pos++], ks[j]); while (c == prev) { j++; c = cv[0].E(eng[pos - 1], ks[j]); } R[a + i] = c; prev = c; j++; } }
      double best = -1e9, second = -1e9; int bo = 0; for (int o = 0; o < 20000; o++) { double s = dec(R, items, L, ks.data() + o, cv[0], lm); if (s > best) { second = best; best = s; bo = o; } else if (s > second) second = s; }
      std::string tx; dec(R, items, L, ks.data() + bo, cv[0], lm, &tx); std::printf("validation: planted 777 found %d score %.2f (2nd %.2f) %s\n", bo, best, second, tx.substr(0, 80).c_str()); }
    for (auto& [label, starts] : std::vector<std::pair<std::string, std::vector<int>>>{{"seg14 items 1-5", items}, {"seg9 after 7", seven}}) {
        double gb = -1e9; std::string gdesc;
        for (auto& nm : names) { auto ks = stream(nm, OFF + 500);
            for (int c = 0; c < 6; c++) { double best = -1e9, second = -1e9; int bo = 0;
                for (int o = 0; o < OFF; o++) { double s = dec(C.runes, starts, L, ks.data() + o, cv[c], lm); if (s > best) { second = best; best = s; bo = o; } else if (s > second) second = s; }
                if (best > gb) { std::string tx; dec(C.runes, starts, L, ks.data() + bo, cv[c], lm, &tx); gb = best; char d[300]; std::snprintf(d, 300, "%s conv%d off %d score %.2f (2nd %.2f) %s", nm.c_str(), c, bo, best, second, tx.substr(0, 70).c_str()); gdesc = d; } } }
        std::printf("%s: best over %zu streams x 6 conv x %d offsets: %s\n", label.c_str(), names.size(), OFF, gdesc.c_str());
    }
}
