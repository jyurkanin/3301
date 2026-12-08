// Information in the punctuation layer (attempts INF3; analysis item 12). The clause mark (".") and paragraph marks are not encrypted. If
// real prose lies underneath, clause lengths in words should look like prose (unimodal, more regular than random: CV ~0.5-0.8) rather than
// like marks dropped at random (geometric: CV ~1, mode at 1). Statistics: number of clauses, mean, sd, CV, share of 1-2-word clauses,
// lag-1 autocorrelation of clause lengths, entropy of the length distribution; paragraphs in clauses. Texts: unsolved segments, solved
// segments (Cicada's own prose with the same marks), English (Walden; sentences ended by . ! ? and, as a variant, also by ; :), and a
// null with the unsolved clause marks re-placed at random word boundaries (1,000x).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include "lp.hpp"
using namespace lp;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
struct S { double n, mean, sd, cv, short12, ac1, H, med; };
static S st(const std::vector<int>& L) { S s{}; s.n = L.size(); double m = 0; for (int x : L) m += x; m /= s.n; double v = 0; for (int x : L) v += (x - m) * (x - m); v /= s.n; s.mean = m; s.sd = std::sqrt(v); s.cv = s.sd / m;
    double sh = 0; for (int x : L) sh += x <= 2; s.short12 = sh / s.n; double c = 0; for (size_t i = 0; i + 1 < L.size(); i++) c += (L[i] - m) * (L[i + 1] - m); s.ac1 = c / ((s.n - 1) * v);
    std::map<int, double> h; for (int x : L) h[std::min(x, 40)]++; s.H = 0; for (auto& [k, x] : h) s.H -= x / s.n * std::log2(x / s.n); auto t = L; std::sort(t.begin(), t.end()); s.med = t[t.size() / 2]; return s; }
static void pr(const char* name, const S& s) { std::printf("%-44s n %5.0f  mean %5.2f  sd %5.2f  CV %.2f  median %3.0f  <=2 words %4.1f%%  lag-1 r %+.2f  H %.2f bits\n", name, s.n, s.mean, s.sd, s.cv, s.med, 100 * s.short12, s.ac1, s.H); }
int main() { Corpus C(TR); auto clauseLens = [&](std::initializer_list<int> segs, std::vector<int>* paraLens) { std::vector<int> L; for (int s : segs) { auto [a, b] = C.seg_range(s); int words = 0, clauses = 0; for (int i = a; i < b; i++) { bool ws = i == a || C.word[i] != C.word[i - 1]; if (ws) words++; bool end = i + 1 == b || C.clause[i + 1] != C.clause[i]; if (end) { L.push_back(words); words = 0; clauses++; if (paraLens && (i + 1 == b || C.para[i + 1] != C.para[i])) { paraLens->push_back(clauses); clauses = 0; } } } } return L; };
    std::vector<int> pu, ps; auto Lu = clauseLens({7, 8, 9, 11, 12, 13, 14, 15}, &pu), Ls = clauseLens({0, 1, 2, 3, 4, 5, 6, 16, 17}, &ps);
    std::printf("clause lengths in words (a clause ends at '.', a paragraph or a segment end)\n"); pr("UNSOLVED", st(Lu)); pr("solved LP (Cicada's prose)", st(Ls));
    for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { auto L = clauseLens({s}, nullptr); char nm[64]; std::snprintf(nm, sizeof nm, "  unsolved segment %d", s); pr(nm, st(L)); }
    for (int s : {0, 1, 2, 3, 4, 5, 6, 16, 17}) { auto L = clauseLens({s}, nullptr); if (L.size() < 3) continue; char nm[64]; std::snprintf(nm, sizeof nm, "  solved segment %d", s); pr(nm, st(L)); }
    // English sentences
    for (int variant = 0; variant < 2; variant++) { std::ifstream f("/home/justin/code/3301/data/english/walden.txt"); std::stringstream ss; ss << f.rdbuf(); std::string t = ss.str(); std::vector<int> L; int w = 0; bool inw = false;
        for (char ch : t) { bool al = std::isalpha((unsigned char)ch); if (al && !inw) { w++; inw = true; } if (!al) inw = false; if (ch == '.' || ch == '!' || ch == '?' || (variant && (ch == ';' || ch == ':'))) { if (w > 0) L.push_back(w); w = 0; } }
        // take the first block with the unsolved word count, to compare like with like
        std::vector<int> B; int tot = 0; for (size_t i = 200; i < L.size() && tot < 2926; i++) { B.push_back(L[i]); tot += L[i]; } pr(variant ? "English Walden (ends . ! ? ; :)" : "English Walden (ends . ! ?)", st(B)); }
    // null: same number of clause marks at random word boundaries of the unsolved text
    std::mt19937 rng(5); int NW = 0; for (int x : Lu) NW += x; std::vector<double> cvs, shs, acs, Hs; for (int t = 0; t < 1000; t++) { std::vector<int> cut(NW - 1); for (int i = 0; i < NW - 1; i++) cut[i] = i + 1; std::shuffle(cut.begin(), cut.end(), rng); std::vector<int> c(cut.begin(), cut.begin() + Lu.size() - 1); std::sort(c.begin(), c.end()); std::vector<int> L; int p = 0; for (int x : c) { L.push_back(x - p); p = x; } L.push_back(NW - p); S s = st(L); cvs.push_back(s.cv); shs.push_back(s.short12); acs.push_back(s.ac1); Hs.push_back(s.H); }
    auto q = [](std::vector<double> v, double o) { std::sort(v.begin(), v.end()); int ge = 0; for (double x : v) ge += x >= o; return std::make_tuple(v[500], v[25], v[975], (ge + 1.0) / (v.size() + 1)); };
    S u = st(Lu); auto [m1, l1, h1, p1] = q(cvs, u.cv); auto [m2, l2, h2, p2] = q(shs, u.short12); auto [m3, l3, h3, p3] = q(acs, u.ac1);
    std::printf("null (unsolved marks re-placed at random word breaks): CV median %.2f [%.2f, %.2f] (pages %.2f, p(>=) %.3f); <=2 words %.1f%% [%.1f, %.1f] (pages %.1f%%, p(>=) %.3f); lag-1 r %+.2f [%+.2f, %+.2f] (pages %+.2f)\n", m1, l1, h1, u.cv, p1, 100 * m2, 100 * l2, 100 * h2, 100 * u.short12, p2, m3, l3, h3, u.ac1);
    std::printf("\nparagraph lengths in clauses: unsolved n %zu", pu.size()); { S a = st(pu); std::printf(" mean %.2f CV %.2f; solved n %zu", a.mean, a.cv, ps.size()); S b = st(ps); std::printf(" mean %.2f CV %.2f\n", b.mean, b.cv); }
    std::printf("unsolved clause lengths in order:"); for (int x : Lu) std::printf(" %d", x); std::printf("\n"); }
// (appended, INF3b) reference range: sentence lengths (ends . ! ?) in every local English text, first 2,926 words after a 2,000-word skip
struct INF3b { INF3b() { std::printf("\nINF3b: English reference texts (sentences ended by . ! ?; 2,926-word blocks)\n"); std::vector<std::string> files = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
    for (const char* id : {"pg1004", "pg10", "pg131", "pg1322", "pg1934", "pg1998", "pg216", "pg2383", "pg26", "pg2944", "pg45315", "pg58585"}) files.push_back(std::string("/home/justin/code/3301/data/ext/") + id + ".body");
    for (auto& fn : files) { std::ifstream f(fn); std::stringstream ss; ss << f.rdbuf(); std::string t = ss.str(); std::vector<int> L; int w = 0; bool inw = false; long tw = 0;
        for (char ch : t) { bool al = std::isalpha((unsigned char)ch); if (al && !inw) { w++; inw = true; tw++; } if (!al) inw = false; if (ch == '.' || ch == '!' || ch == '?') { if (w > 0) L.push_back(w); w = 0; } }
        std::vector<int> B; int tot = 0, skip = 0; for (size_t i = 0; i < L.size() && tot < 2926; i++) { if (skip < 2000) { skip += L[i]; continue; } B.push_back(L[i]); tot += L[i]; } if (B.size() < 20) continue; S s = st(B); std::string nm = fn.substr(fn.rfind('/') + 1); pr(nm.c_str(), s); } } } inf3b_run;
// (appended, INF3c) are the clause marks real sentence boundaries? Word lengths survive encryption (up to fillers). In English the first
// word of a sentence is shorter than average (The, It, In, I...) and the last is longer. Mean length of clause-initial / clause-final /
// other words; z of (initial - other) and (final - other) against 2,000 random re-placements of the same marks. Controls: solved LP (its
// cipher breaks = plaintext breaks) and English (Walden, sentence ends . ! ?).
struct INF3c { INF3c() { Corpus C(TR); std::printf("\nINF3c: word length by position in clause (mean runes); z vs marks re-placed at random\n");
    auto run = [&](const char* nm, const std::vector<int>& len, const std::vector<int>& endsClause) { // endsClause[i] = 1 if word i is clause-final
        auto means = [&](const std::vector<int>& e) { double si = 0, ni = 0, sf = 0, nf = 0, so = 0, no = 0; for (size_t i = 0; i < len.size(); i++) { bool ini = i == 0 || e[i - 1], fin = e[i]; if (ini) { si += len[i]; ni++; } if (fin) { sf += len[i]; nf++; } if (!ini && !fin) { so += len[i]; no++; } } return std::make_tuple(si / ni, sf / nf, so / no); };
        auto [mi, mf, mo] = means(endsClause); std::mt19937 rng(9); std::vector<double> di, df; int nm1 = 0; for (int x : endsClause) nm1 += x; for (int t = 0; t < 2000; t++) { std::vector<int> e(len.size(), 0); std::vector<int> idx(len.size() - 1); for (size_t i = 0; i + 1 < len.size(); i++) idx[i] = i; std::shuffle(idx.begin(), idx.end(), rng); for (int k = 0; k < nm1 - 1; k++) e[idx[k]] = 1; e.back() = 1; auto [a, b, c] = means(e); di.push_back(a - c); df.push_back(b - c); }
        auto z = [](const std::vector<double>& v, double o) { double m = 0, s = 0; for (double x : v) m += x; m /= v.size(); for (double x : v) s += (x - m) * (x - m); s = std::sqrt(s / v.size()); return (o - m) / s; };
        std::printf("  %-34s clauses %4d  initial %.2f  final %.2f  other %.2f   z(initial-other) %+.1f  z(final-other) %+.1f\n", nm, nm1, mi, mf, mo, z(di, mi - mo), z(df, mf - mo)); };
    for (int pass = 0; pass < 2; pass++) { std::vector<int> len, e; for (int s : pass ? std::vector<int>{0, 1, 2, 3, 4, 5, 6, 16, 17} : std::vector<int>{7, 8, 9, 11, 12, 13, 14, 15}) { auto [a, b] = C.seg_range(s); int st = a; for (int i = a + 1; i <= b; i++) if (i == b || C.word[i] != C.word[i - 1]) { len.push_back(i - st); e.push_back(i == b || C.clause[i] != C.clause[i - 1]); st = i; } } run(pass ? "solved LP (Cicada's prose)" : "UNSOLVED", len, e); }
    std::ifstream f("/home/justin/code/3301/data/english/walden.txt"); std::stringstream ss; ss << f.rdbuf(); std::string t = ss.str(); std::vector<int> len, e; int cur = 0; for (size_t i = 0; i < t.size() && len.size() < 2926 + 3000; i++) { char ch = t[i]; if (std::isalpha((unsigned char)ch)) cur++; else { if (cur) { len.push_back(cur); e.push_back(0); cur = 0; } if ((ch == '.' || ch == '!' || ch == '?') && !e.empty()) e.back() = 1; } }
    std::vector<int> L2(len.begin() + 3000, len.end()), E2(e.begin() + 3000, e.end()); E2.back() = 1; run("English Walden (letters; . ! ?)", L2, E2); } } inf3c_run;
