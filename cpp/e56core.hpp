// Core of the E56w+n decoder (copied from e56dec.cpp, attempts E56D1): stage-1 drift/filler DP and stage-2 4-gram beam with echoes.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>
#include "lp.hpp"
using namespace lp;
namespace e56 {
inline double U[29];
inline const NGram* LM = nullptr;
inline int Dc(int c, int k, int mode, bool atb) { int p = mode == 0 ? c - k : mode == 1 ? c + k : k - c; p = ((p % 29) + 29) % 29; return atb ? 28 - p : p; }
inline int Ec(int p, int k, int mode, bool atb) { if (atb) p = 28 - p; int c = mode == 0 ? p + k : mode == 1 ? p - k : k - p; return ((c % 29) + 29) % 29; }
static const int DMIN = -24, DMAX = 8, ND = DMAX - DMIN + 1, NR1 = 120, NR2 = 200, MARG = 64;
static const double FILL = std::log(0.40 / 4.4) + std::log(1.0 / 28), LQ = std::log(0.81), L1Q = std::log(0.19);
struct Win { std::vector<int> c; std::vector<char> ws; std::vector<int> wl; }; // ws: word start flag, wl: word length
// stage 1: ks points at key index of cipher position 0
inline double stage1(const Win& w, const int* ks, int mode, bool atb) { double cur[ND][2], nx[ND][2]; for (int d = 0; d < ND; d++) cur[d][0] = cur[d][1] = -1e18; cur[-DMIN][0] = 0;
    int n = std::min<int>(NR1, w.c.size());
    for (int i = 0; i < n; i++) { int x = w.c[i], prev = i ? w.c[i - 1] : -1; if (w.ws[i]) for (int d = 0; d < ND; d++) { cur[d][0] = std::max(cur[d][0], cur[d][1]); cur[d][1] = -1e18; }
        for (int d = 0; d < ND; d++) nx[d][0] = nx[d][1] = -1e18;
        for (int d = 0; d < ND; d++) for (int f = 0; f < 2; f++) { double s = cur[d][f]; if (s < -1e17) continue; int ki = i + d + DMIN; if (ki < 0) continue; int k = ks[ki];
            int p = Dc(x, k, mode, atb); double v = s + U[p] + (x == prev ? L1Q : 0); if (v > nx[d][f]) nx[d][f] = v;
            if (i && d + 1 < ND) { int p2 = Dc(x, ks[ki + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) { v = s + U[p2] + LQ; if (v > nx[d + 1][f]) nx[d + 1][f] = v; } }
            if (!f && w.wl[i] >= 2 && d > 0 && x != prev) { v = s + FILL; if (v > nx[d - 1][1]) nx[d - 1][1] = v; } }
        std::memcpy(cur, nx, sizeof cur); }
    double b = -1e18; for (int d = 0; d < ND; d++) b = std::max({b, cur[d][0], cur[d][1]}); return b / n; }
// stage 2: beam with 4-gram and echoes
struct Hyp { double sc; int d; int8_t f, e, m; int8_t a, b, c; int8_t h[24]; int bp; int8_t p; };
inline double stage2(const Win& w, const int* ks, int mode, bool atb, std::string* txt = nullptr, int* nfill = nullptr) {
    const int B = 48; int n = std::min<int>(NR2, w.c.size()); std::vector<std::vector<Hyp>> st(n + 1); Hyp h0{}; h0.d = -DMIN; h0.bp = -1; h0.p = -1; st[0].push_back(h0);
    for (int i = 0; i < n; i++) { int x = w.c[i], prev = i ? w.c[i - 1] : -1; std::vector<Hyp> nx; nx.reserve(st[i].size() * 5);
        for (size_t hi = 0; hi < st[i].size(); hi++) { Hyp H = st[i][hi]; if (w.ws[i]) { H.f = 0; H.e = 0; } int ki = i + H.d + DMIN; if (ki < 0) continue; int k = ks[ki];
            auto push = [&](int p, double add, int dd, int ff) { Hyp N = H; N.sc += add; N.d = dd; N.f = ff; N.bp = hi; N.p = p; if (N.e < 24) N.h[(int)N.e] = p; N.e++;
                if (p >= 0) { N.sc += LM->lp(N.m, N.a, N.b, N.c, p); N.a = N.b; N.b = N.c; N.c = p; if (N.m < 3) N.m++; } nx.push_back(N); };
            int p = Dc(x, k, mode, atb); push(p, x == prev ? L1Q : 0, H.d, H.f);
            if (i && H.d + 1 < ND) { int p2 = Dc(x, ks[ki + 1], mode, atb); if (Ec(p2, k, mode, atb) == prev) push(p2, LQ, H.d + 1, H.f); }
            if (!H.f && w.wl[i] >= 2 && H.d > 0 && x != prev) push(-1, FILL, H.d - 1, 1);
            int e = H.e; if (e >= 5 && e < 24 && i >= 5 && x == w.c[i - 5] && H.h[e - 5] >= 0) push(H.h[e - 5], std::log(0.5), H.d, H.f);
            if (e >= 6 && e < 24 && i >= 6 && x == ((24 - 2 * w.c[i - 6]) % 29 + 29) % 29 && H.h[e - 6] >= 0) push(H.h[e - 6], std::log(0.5), H.d, H.f); }
        std::sort(nx.begin(), nx.end(), [](const Hyp& a, const Hyp& b) { return a.sc > b.sc; });
        std::vector<Hyp>& o = st[i + 1]; for (auto& h : nx) { bool dup = false; for (auto& g : o) if (g.d == h.d && g.f == h.f && g.c == h.c && g.b == h.b && g.e == h.e) { dup = true; break; } if (!dup) o.push_back(h); if ((int)o.size() >= B) break; } }
    if (st[n].empty()) return -1e9; const Hyp& best = st[n][0];
    if (txt) { std::vector<int> ps; int nf = 0; int idx = 0; for (int i = n; i > 0; i--) { const Hyp& h = st[i][idx]; ps.push_back(h.p); idx = h.bp; } std::reverse(ps.begin(), ps.end()); txt->clear();
        for (int i = 0; i < n; i++) { if (w.ws[i] && i) *txt += "."; if (ps[i] < 0) { *txt += "_"; nf++; } else *txt += LAT[ps[i]]; } if (nfill) *nfill = nf; }
    return best.sc / n; }
inline Win mkwin(const std::vector<int>& c, const std::vector<int>& wid) { Win w; w.c = c; int n = c.size(); w.ws.resize(n); w.wl.resize(n); int st = 0;
    for (int i = 0; i <= n; i++) if (i == n || (i && wid[i] != wid[i - 1])) { for (int j = st; j < i; j++) { w.ws[j] = j == st; w.wl[j] = i - st; } st = i; } return w; }
}  // namespace e56
