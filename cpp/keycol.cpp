// Keyword-ordered columnar word transpositions (attempts PERM6). Hypothesis: plaintext words -> structured keystream -> words transposed
// by a keyed columnar (write words in rows of width w = keyword length, read columns in the keyword's alphabetical order), or the inverse.
// Keywords: results/seedwords.txt (227k English / names), the solved LP vocabulary, Cicada phrases; column order from rune indices (Gematria
// order) or from Latin letters. Units: segment, paragraph, page, whole unsolved text; both directions. Detectors on the un-permuted text:
//   PER  periodicity: max over p = 2..200 of the column-coincidence z (any periodic key with period <= 200 applied before the transposition)
//   NUM  IoC x 29 after subtracting / adding a number stream mod 29 restarted per segment (primes, totients p-1, Fibonacci, naturals)
//   LEN  key-blind English word-order signature (word before "." longer, first word shorter, negative neighbour-length correlation)
// Modes: real | null <seed> (doublet-rule random runes in the same layout, for the look-elsewhere maximum) | plant <kind>
#include <algorithm>
#include <array>
#include <cctype>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <mutex>
#include <numeric>
#include <random>
#include <set>
#include <thread>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
using Order = std::vector<int>;
struct WText { std::vector<std::vector<int>> runes; std::vector<int> seg, para, page; std::vector<char> fin; };
static Order columnar(int n, const std::vector<int>& rank) { int w = rank.size(); std::vector<int> col(w); for (int c = 0; c < w; c++) col[rank[c]] = c; Order o; for (int k = 0; k < w; k++) for (int r = col[k]; r < n; r += w) o.push_back(r); return o; }
static Order invert(const Order& o) { Order r(o.size()); for (size_t k = 0; k < o.size(); k++) r[o[k]] = k; return r; }
static Order byUnit(const std::vector<int>& unit, const std::vector<int>& rank, bool inv) { Order out; size_t i = 0, n = unit.size(); while (i < n) { size_t j = i; while (j < n && unit[j] == unit[i]) j++; Order lo = columnar(j - i, rank); if (inv) lo = invert(lo); for (int x : lo) out.push_back(i + x); i = j; } return out; }
// ---- detectors
static double perMax(const std::vector<int>& r, int& bestp) { size_t n = r.size(); double best = -1e9; static thread_local std::vector<int> h; for (int p = 2; p <= 200; p++) { h.assign(p * 29, 0); for (size_t i = 0; i < n; i++) h[(i % p) * 29 + r[i]]++; double C = 0, E = 0; for (int c = 0; c < p; c++) { double m = 0; for (int x = 0; x < 29; x++) { int v = h[c * 29 + x]; C += v * (v - 1) / 2.0; m += v; } E += m * (m - 1) / 2 / 29; } double z = (C - E) / std::sqrt(E * 28 / 29); if (z > best) { best = z; bestp = p; } } return best; }
static std::vector<std::vector<int>> STREAMS; static std::vector<std::string> SNAME;
static void mkStreams() { std::vector<int> pr; for (int x = 2; pr.size() < 20000; x++) { bool ok = true; for (int d : pr) { if (d * d > x) break; if (x % d == 0) { ok = false; break; } } if (ok) pr.push_back(x); }
    std::vector<int> P, T, F, Nn; long a = 0, b = 1; for (int i = 0; i < 20000; i++) { P.push_back(pr[i] % 29); T.push_back((pr[i] - 1) % 29); F.push_back(a % 29); long c = (a + b) % 29; a = b; b = c; Nn.push_back(i % 29); }
    for (auto& [nm, s] : std::vector<std::pair<std::string, std::vector<int>>>{{"primes", P}, {"totients p-1", T}, {"fibonacci", F}, {"naturals", Nn}}) { STREAMS.push_back(s); SNAME.push_back(nm); } }
static double numBest(const std::vector<int>& r, const std::vector<int>& segOf, int& which) { double best = -1e9; for (size_t s = 0; s < STREAMS.size(); s++) for (int sg = 0; sg < 2; sg++) { int h[29] = {0}; int k = 0; for (size_t i = 0; i < r.size(); i++) { if (i && segOf[i] != segOf[i - 1]) k = 0; int x = sg ? (r[i] + STREAMS[s][k]) % 29 : ((r[i] - STREAMS[s][k]) % 29 + 29) % 29; h[x]++; k++; } double t = 0; for (int c : h) t += (double)c * (c - 1); double ioc = t / ((double)r.size() * (r.size() - 1)) * 29; if (ioc > best) { best = ioc; which = s * 2 + sg; } } return best; }
struct LenMom { double m[3], s[3]; };
static void lenSig(const WText& T, const Order& o, double v[3]) { double sf = 0, nf = 0, si = 0, ni = 0, so = 0, no = 0; size_t n = o.size(); double mu = 0; for (auto& w : T.runes) mu += w.size(); mu /= n; double c = 0, var = 0, np = 0;
    for (size_t k = 0; k < n; k++) { double L = T.runes[o[k]].size(); bool ini = k == 0 || T.fin[k - 1], f = T.fin[k]; if (f) { sf += L; nf++; } if (ini) { si += L; ni++; } if (!f && !ini) { so += L; no++; } var += (L - mu) * (L - mu); if (k + 1 < n && T.seg[k] == T.seg[k + 1]) { c += (L - mu) * (T.runes[o[k + 1]].size() - mu); np++; } }
    v[0] = sf / nf - so / no; v[1] = si / ni - so / no; v[2] = c / np / (var / n); }
// ---- data
static WText load(const Corpus& C) { WText T; for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { T.runes.push_back(std::vector<int>(C.runes.begin() + st, C.runes.begin() + i)); T.seg.push_back(s); T.para.push_back(C.para[st]); T.page.push_back(C.page[st]); T.fin.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; } } return T; }
static std::mt19937 rng(3301);
static std::uniform_real_distribution<double> U01(0, 1);
static void doublet(WText& T) { int prev = -1; for (auto& w : T.runes) for (auto& x : w) { if (x == prev && U01(rng) < 0.81) { int y; do y = rng() % 29; while (y == prev); x = y; } prev = x; } }
// ---- keywords -> distinct (width, rank) orders
static std::vector<int> rankOf(const std::vector<int>& sym) { std::vector<int> idx(sym.size()); std::iota(idx.begin(), idx.end(), 0); std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return sym[a] < sym[b]; }); std::vector<int> rank(sym.size()); for (size_t k = 0; k < idx.size(); k++) rank[idx[k]] = k; return rank; }
struct Key { std::vector<int> rank; std::string word; };
static std::vector<Key> keywords(const Corpus& C) { std::vector<std::string> words; { std::ifstream f("/home/justin/code/3301/cpp/results/seedwords.txt"); std::string w; while (f >> w) { bool ok = !w.empty(); for (char& c : w) { if (!std::isalpha((unsigned char)c)) ok = false; c = std::tolower((unsigned char)c); } if (ok) words.push_back(w); } }
    for (const char* w : {"divinity", "firfumferenfe", "circumference", "circumferences", "instar", "parable", "liberprimus", "primus", "liber", "cicada", "cicadathreethreezeroone", "welcome", "welcomepilgrim", "pilgrim", "wisdom", "koan", "aninstruction", "instruction", "knowthis", "anend", "totient", "primes", "sacred", "deepweb", "emerge", "shed", "tunneling", "surface", "within", "divinitywithin", "consumption", "preservation", "adherence", "deception", "primality", "selfreliance", "theprimesaresacred", "thetotientfunctionissacred", "allthingsshouldbeencrypted", "awarning", "believenothing", "mobiussheet", "mobius", "gematria", "gematriaprimus", "runes", "rune", "odin", "thor", "self", "truth", "enlightenment", "pi", "phi", "loss", "lossofdivinity", "outside", "inward", "journey", "spirit", "mastery", "master", "student", "voice", "silence", "void", "nothing", "everything", "magic", "mystery"}) words.push_back(w);
    // transliterate one word at a time through english_words (a scratch file per batch)
    std::string tmp = "/tmp/claude-1000/-home-justin-code-3301/91e16f23-50f4-4b71-ae46-cc95c14fbf98/scratchpad/kw.txt"; { std::ofstream o(tmp); for (auto& w : words) o << w << "\n"; } auto RW = english_words({tmp});
    std::vector<Key> K; std::set<std::vector<int>> seen; auto add = [&](const std::vector<int>& sym, const std::string& w) { if (sym.size() < 2 || sym.size() > 24) return; auto r = rankOf(sym); if (seen.insert(r).second) K.push_back({r, w}); };
    if (RW.size() == words.size()) for (size_t i = 0; i < words.size(); i++) add(RW[i], words[i] + "/rune"); else std::fprintf(stderr, "warning: transliteration count %zu vs %zu, rune-order keys skipped\n", RW.size(), words.size());
    for (auto& w : words) { std::vector<int> s; for (char c : w) s.push_back(c); add(s, w + "/latin"); }
    // solved LP plaintext vocabulary (rune order)
    auto PL = stream("lp_plain", 2977); size_t k = 0; for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { std::vector<int> w(PL.begin() + k + (st - a), PL.begin() + k + (i - a)); std::string nm; for (int x : w) nm += LAT[x]; add(w, nm + "/lp"); st = i; } k += b - a; }
    return K; }
struct Hit { double v; std::string what; };
int main(int argc, char** argv) { std::string mode = argc > 1 ? argv[1] : "real"; int arg = argc > 2 ? std::atoi(argv[2]) : 0; Corpus C(TR); mkStreams(); WText T = load(C); auto K = keywords(C); size_t n = T.runes.size();
    std::vector<int> wholeU(n, 0);
    if (mode == "shuf") { rng.seed(2000 + arg); size_t i = 0; while (i < n) { size_t j = i; while (j < n && T.seg[j] == T.seg[i]) j++; std::shuffle(T.runes.begin() + i, T.runes.begin() + j, rng); i = j; } }
    if (mode == "null") { rng.seed(1000 + arg); for (auto& w : T.runes) for (auto& x : w) x = rng() % 29; doublet(T); }
    if (mode == "plant") { // English + fillers 0.4 in order (real word lengths replaced), structured key, then keyed columnar, then doublet rule
        auto EW = english_words({"/home/justin/code/3301/data/english/walden.txt"}); for (size_t k = 0; k < n; k++) { auto w = EW[20000 + k]; if (w.size() >= 2 && U01(rng) < 0.4) w.push_back(rng() % 29); T.runes[k] = w; }
        std::vector<int> s; for (auto& w : T.runes) s.insert(s.end(), w.begin(), w.end()); std::vector<int> segOf; for (size_t k = 0; k < n; k++) for (size_t j = 0; j < T.runes[k].size(); j++) segOf.push_back(T.seg[k]);
        if (arg == 0) { std::vector<int> key(37); for (auto& x : key) x = rng() % 29; for (size_t i = 0; i < s.size(); i++) s[i] = (s[i] + key[i % 37]) % 29; }   // period-37 key
        else { int k = 0; for (size_t i = 0; i < s.size(); i++) { if (i && segOf[i] != segOf[i - 1]) k = 0; s[i] = (s[i] + STREAMS[1][k++]) % 29; } }  // totient stream, restart per segment
        size_t q = 0; for (auto& w : T.runes) for (auto& x : w) x = s[q++];
        std::string kw = arg == 0 ? "circumference/rune" : "divinity/latin"; const Key* key = nullptr; for (auto& k : K) if (k.word == kw) key = &k; if (!key) { std::printf("plant keyword %s not distinct, using first key\n", kw.c_str()); key = &K[1000]; }
        Order o = byUnit(arg == 0 ? T.seg : T.para, key->rank, false); WText Q = T; for (size_t k = 0; k < n; k++) Q.runes[k] = T.runes[o[k]]; T.runes = Q.runes; doublet(T);
        std::printf("plant: English + 0.4 fillers, %s key, then columnar by '%s' (w %zu) in %s (cipher = plain[o]); expected hit: same key, unit, direction 'inverse'\n", arg == 0 ? "period-37" : "totient-stream", key->word.c_str(), key->rank.size(), arg == 0 ? "segment" : "paragraph"); }
    // LEN null moments from random within-segment shuffles
    LenMom LM{}; { std::vector<double> a[3]; Order o(n); std::iota(o.begin(), o.end(), 0); for (int t = 0; t < 1000; t++) { size_t i = 0; while (i < n) { size_t j = i; while (j < n && T.seg[j] == T.seg[i]) j++; std::shuffle(o.begin() + i, o.begin() + j, rng); i = j; } double v[3]; lenSig(T, o, v); for (int k = 0; k < 3; k++) a[k].push_back(v[k]); } for (int k = 0; k < 3; k++) { double m = 0, s = 0; for (double x : a[k]) m += x; m /= a[k].size(); for (double x : a[k]) s += (x - m) * (x - m); LM.m[k] = m; LM.s[k] = std::sqrt(s / a[k].size()); } }
    std::printf("mode %s %d: %zu distinct column orders (width 2-24) from keywords; x 4 units x 2 directions = %zu candidates\n", mode.c_str(), arg, K.size(), K.size() * 8); std::fflush(stdout);
    const char* UN[4] = {"segment", "paragraph", "page", "whole"}; std::vector<const std::vector<int>*> units = {&T.seg, &T.para, &T.page, &wholeU};
    std::mutex mu; std::vector<Hit> topPer, topNum, topLen; std::atomic<size_t> next(0); double ident[3] = {0};
    { Order o(n); std::iota(o.begin(), o.end(), 0); std::vector<int> r, so; for (int x : o) for (int y : T.runes[x]) { r.push_back(y); so.push_back(T.seg[x]); } int bp, w; ident[0] = perMax(r, bp); ident[1] = numBest(r, so, w); double v[3]; lenSig(T, o, v); ident[2] = ((v[0] - LM.m[0]) / LM.s[0] - (v[1] - LM.m[1]) / LM.s[1] - (v[2] - LM.m[2]) / LM.s[2]) / std::sqrt(3.0); }
    auto keep = [](std::vector<Hit>& v, Hit h) { v.push_back(h); if (v.size() > 400) { std::sort(v.begin(), v.end(), [](auto& a, auto& b) { return a.v > b.v; }); v.resize(200); } };
    auto work = [&] { std::vector<Hit> lp, ln, ll; for (;;) { size_t k = next++; if (k >= K.size()) break; for (int u = 0; u < 4; u++) for (int inv = 0; inv < 2; inv++) { Order o = byUnit(*units[u], K[k].rank, inv); std::vector<int> r, so; r.reserve(13000); for (int x : o) for (int y : T.runes[x]) { r.push_back(y); so.push_back(T.seg[x]); }
                    char d[200]; std::snprintf(d, sizeof d, "%s w%zu %s%s", K[k].word.c_str(), K[k].rank.size(), UN[u], inv ? " inverse" : " forward"); int bp = 0, wh = 0; double pz = perMax(r, bp); double nb = numBest(r, so, wh); double v[3]; lenSig(T, o, v); double ls = ((v[0] - LM.m[0]) / LM.s[0] - (v[1] - LM.m[1]) / LM.s[1] - (v[2] - LM.m[2]) / LM.s[2]) / std::sqrt(3.0);
                    char e[300]; std::snprintf(e, sizeof e, "%s  [p=%d]", d, bp); keep(lp, {pz, e}); std::snprintf(e, sizeof e, "%s  [%s %s]", d, SNAME[wh / 2].c_str(), wh % 2 ? "add" : "sub"); keep(ln, {nb, e}); std::snprintf(e, sizeof e, "%s  [final %+.2f initial %+.2f r1 %+.3f]", d, v[0], v[1], v[2]); keep(ll, {ls, e}); } }
        std::lock_guard<std::mutex> g(mu); topPer.insert(topPer.end(), lp.begin(), lp.end()); topNum.insert(topNum.end(), ln.begin(), ln.end()); topLen.insert(topLen.end(), ll.begin(), ll.end()); };
    std::vector<std::thread> th; for (int t = 0; t < 16; t++) th.emplace_back(work); for (auto& t : th) t.join();
    for (auto [nm, v, id] : std::vector<std::tuple<const char*, std::vector<Hit>*, double>>{{"PER periodicity max z (p 2-200)", &topPer, ident[0]}, {"NUM best IoCx29 after a number stream", &topNum, ident[1]}, {"LEN English word-order score", &topLen, ident[2]}}) { std::sort(v->begin(), v->end(), [](auto& a, auto& b) { return a.v > b.v; }); std::printf("\n%s: identity (cipher order) %.3f; top 8:\n", nm, id); for (int k = 0; k < 8 && k < (int)v->size(); k++) std::printf("  %8.3f  %s\n", (*v)[k].v, (*v)[k].what.c_str()); } }
