// Check the transcription against the page scans.
// Scans are rendered with a fixed rune font, so glyphs of one rune are near-identical bitmaps.
// Pipeline: binarize -> connected components -> text lines -> glyphs (tall) and separator dots (small)
// -> align each scan line with its transcription line -> per-rune templates -> flag glyphs that look like another rune.
//
//   ocr lines <scan>            dump segmentation of one scan with its transcription page
//   ocr check <first> <last>    align scans first..last (scan = page + 2), build templates, report mismatches
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <map>
#include <set>
#include <numeric>
#include "lp.hpp"
using namespace lp;

static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
static const std::string PGM = "/home/justin/code/3301/data/lp-pgm/";

struct Img { int w = 0, h = 0; std::vector<uint8_t> px; uint8_t at(int x, int y) const { return px[(size_t)y * w + x]; } };
static Img load_pgm(const std::string& path) {
    std::string s = read_file(path); Img im; size_t p = 2; int vals[3], k = 0;
    while (k < 3) { while (p < s.size() && std::isspace((unsigned char)s[p])) p++; if (s[p] == '#') { while (s[p] != '\n') p++; continue; }
        size_t q = p; while (std::isdigit((unsigned char)s[q])) q++; vals[k++] = std::stoi(s.substr(p, q - p)); p = q; }
    p++; im.w = vals[0]; im.h = vals[1]; im.px.assign(s.begin() + p, s.begin() + p + (size_t)im.w * im.h); return im;
}

struct Comp { int x0, y0, x1, y1, n; double cy() const { return (y0 + y1) / 2.0; } int H() const { return y1 - y0 + 1; } int W() const { return x1 - x0 + 1; } };

static std::vector<Comp> components(const Img& im, std::vector<int>& lab) {
    lab.assign((size_t)im.w * im.h, -1); std::vector<Comp> cs; std::vector<int> st;
    for (int y = 0; y < im.h; y++) for (int x = 0; x < im.w; x++) {
        size_t i = (size_t)y * im.w + x; if (im.px[i] >= 128 || lab[i] >= 0) continue;
        Comp c{x, y, x, y, 0}; int id = cs.size(); lab[i] = id; st.push_back(i);
        while (!st.empty()) { size_t j = st.back(); st.pop_back(); int jx = j % im.w, jy = j / im.w; c.n++;
            c.x0 = std::min(c.x0, jx); c.x1 = std::max(c.x1, jx); c.y0 = std::min(c.y0, jy); c.y1 = std::max(c.y1, jy);
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) { int nx = jx + dx, ny = jy + dy;
                if (nx < 0 || ny < 0 || nx >= im.w || ny >= im.h) continue;
                size_t k = (size_t)ny * im.w + nx;
                if (im.px[k] < 128 && lab[k] < 0) { lab[k] = id; st.push_back(k); } } }
        cs.push_back(c);
    }
    return cs;
}

// One scan line: glyphs in x order, with the separator text that precedes each glyph and the trailing separator.
struct Glyph { Comp c; std::vector<float> f; std::string sep_before; };
struct Line { std::vector<Glyph> g; std::string sep_after; double y; };

static const int FW = 12, FH = 20;
static std::vector<float> feature(const Img& im, const Comp& c) {
    std::vector<float> f(FW * FH + 1, 0);
    for (int y = c.y0; y <= c.y1; y++) for (int x = c.x0; x <= c.x1; x++) if (im.at(x, y) < 128) {
        int fx = (x - c.x0) * FW / c.W(), fy = (y - c.y0) * FH / c.H(); f[fy * FW + fx] += 1.0f; }
    for (int fy = 0; fy < FH; fy++) for (int fx = 0; fx < FW; fx++) { // normalise by cell area
        double cw = (double)c.W() / FW, ch = (double)c.H() / FH; f[fy * FW + fx] /= std::max(1.0, cw * ch); }
    f[FW * FH] = 3.0f * c.W() / c.H();  // aspect ratio, weighted
    return f;
}

// Separators: a dot cluster between glyphs. 1 dot = word ("-"), more dots = clause/paragraph mark; we record the dot count.
static std::vector<Line> segment(const Img& im, int& glyphH, int forceH = 0) {
    std::vector<int> lab; auto cs = components(im, lab);
    std::vector<int> hs; for (auto& c : cs) if (c.H() > 15) hs.push_back(c.H());
    if (hs.empty()) { glyphH = 0; return {}; }
    // glyph height = mode of heights > 15px
    std::map<int, int> hist; for (int h : hs) hist[h / 2 * 2]++;
    int mode = std::max_element(hist.begin(), hist.end(), [](auto& a, auto& b) { return a.second < b.second; })->first;
    if (const char* e = getenv("OCR_H")) mode = atoi(e);
    if (forceH) mode = forceH;
    glyphH = mode;
    std::vector<Comp> gl, dots;
    for (auto& c : cs) {
        if (c.H() >= 0.85 * mode && c.H() <= 1.2 * mode && c.W() <= 1.2 * mode) gl.push_back(c);
        else if (getenv("OCR_DEBUG") && c.H() > 0.3 * mode && c.H() < 2 * mode) std::fprintf(stderr, "reject comp x%d-%d y%d-%d W%d H%d n%d\n", c.x0, c.x1, c.y0, c.y1, c.W(), c.H(), c.n);
        else if (c.H() <= 0.25 * mode && c.W() <= 0.25 * mode && c.n >= 4) dots.push_back(c);
    }
    std::sort(gl.begin(), gl.end(), [](auto& a, auto& b) { return a.cy() < b.cy(); });
    std::vector<std::vector<Comp>> rows;
    for (auto& c : gl) { if (rows.empty() || c.cy() - rows.back().back().cy() > 0.5 * mode) rows.push_back({}); rows.back().push_back(c); }
    std::vector<Line> out;
    for (auto& r : rows) {
        if (r.size() < 3) continue;  // stray tall decoration pieces
        std::sort(r.begin(), r.end(), [](auto& a, auto& b) { return a.x0 < b.x0; });
        // merge horizontally overlapping pieces into one glyph
        std::vector<Comp> m;
        for (auto& c : r) { if (false) { auto& b = m.back(); b.x0 = std::min(b.x0, c.x0); b.x1 = std::max(b.x1, c.x1); b.y0 = std::min(b.y0, c.y0); b.y1 = std::max(b.y1, c.y1); b.n += c.n; } else m.push_back(c); }
        // drop far-away glyph-like decoration: keep the largest run of glyphs whose gaps are < 2.5 glyph heights
        Line L; double y0 = 1e9, y1 = -1e9; for (auto& c : m) { y0 = std::min(y0, (double)c.y0); y1 = std::max(y1, (double)c.y1); }
        L.y = (y0 + y1) / 2;
        int bs = 0, be = 0; for (int s = 0, e; s < (int)m.size(); s = e) { e = s + 1; while (e < (int)m.size() && m[e].x0 - m[e - 1].x1 < 2.5 * mode) e++; if (e - s > be - bs) { bs = s; be = e; } }
        m = std::vector<Comp>(m.begin() + bs, m.begin() + be);
        auto ndots = [&](int xa, int xb) { int k = 0; for (auto& d : dots) if (d.x0 >= xa && d.x1 <= xb && d.y0 >= y0 - 0.1 * mode && d.y1 <= y1 + 0.1 * mode) k++; return k; };
        for (int i = 0; i < (int)m.size(); i++) {
            Glyph g; g.c = m[i]; g.f = feature(im, m[i]);
            int xa = i ? m[i - 1].x1 : m[i].x0 - (int)(1.5 * mode); int k = ndots(xa, m[i].x0); g.sep_before = k ? std::to_string(k) : "";
            L.g.push_back(g);
        }
        int k = ndots(m.back().x1, m.back().x1 + (int)(1.5 * mode)); L.sep_after = k ? std::to_string(k) : "";
        out.push_back(L);
    }
    // text-block margins: drop glyph-like decoration outside them
    std::vector<int> ls, rs; for (auto& l : out) if (l.g.size() >= 10) { ls.push_back(l.g.front().c.x0); rs.push_back(l.g.back().c.x1); }
    if (!ls.empty()) { std::sort(ls.begin(), ls.end()); std::sort(rs.begin(), rs.end()); int L0 = ls[ls.size() / 10] - (int)(1.0 * mode), R0 = rs[rs.size() * 9 / 10] + (int)(1.0 * mode);
        for (auto& l : out) { std::vector<Glyph> k; for (auto& g : l.g) if (g.c.x0 >= L0 && g.c.x1 <= R0) k.push_back(g); l.g = k; }
        out.erase(std::remove_if(out.begin(), out.end(), [](auto& l) { return l.g.size() < 3; }), out.end()); }
    return out;
}

// Transcription: pages split on '%', lines on '/'. Each line -> runes with separator before each, and trailing separator.
struct TLine { std::vector<int> r, gi; std::vector<std::string> sep; std::string tail; };
static std::vector<std::vector<TLine>> trans_pages() {
    std::string t = read_file(TR); if (t.rfind("Delimiters", 0) == 0) t = t.substr(t.find("\n\n") + 2);
    std::vector<std::vector<TLine>> pages(1); pages[0].push_back({});
    std::string pend; int gcount = 0;
    for (uint32_t ch : utf8_decode(t)) {
        int r = rune_index(ch);
        if (r >= 0) { pages.back().back().r.push_back(r); pages.back().back().gi.push_back(gcount++); pages.back().back().sep.push_back(pend); pend.clear(); }
        else if (ch == '/') { pages.back().back().tail = pend; pend.clear(); pages.back().push_back({}); }
        else if (ch == '%') { pages.back().back().tail = pend; pend.clear(); pages.push_back({}); pages.back().push_back({}); }
        else if (ch == '-' || ch == '.' || ch == '&' || ch == '$' || ch == 0xA7) pend += (ch == 0xA7 ? '#' : (char)ch);
    }
    for (auto& p : pages) p.erase(std::remove_if(p.begin(), p.end(), [](auto& l) { return l.r.empty(); }), p.end());
    return pages;
}

static double dist(const std::vector<float>& a, const std::vector<float>& b) { double s = 0; for (size_t i = 0; i < a.size(); i++) { double d = a[i] - b[i]; s += d * d; } return std::sqrt(s); }

// tight bbox of ink inside columns [xa, xb] and rows [ya, yb]
static Comp tight(const Img& im, int xa, int xb, int ya, int yb) {
    Comp c{xb, yb, xa, ya, 0};
    for (int y = ya; y <= yb; y++) for (int x = xa; x <= xb; x++) if (im.at(x, y) < 128) { c.n++; c.x0 = std::min(c.x0, x); c.x1 = std::max(c.x1, x); c.y0 = std::min(c.y0, y); c.y1 = std::max(c.y1, y); }
    if (!c.n) c = {xa, ya, xb, yb, 0};
    return c;
}
using Tpl = std::vector<std::vector<float>>;
static std::pair<int, double> nearest(const std::vector<float>& f, const Tpl& tpl, const std::vector<int>& cnt) {
    int best = -1; double bd = 1e18; for (int r = 0; r < N; r++) if (cnt[r]) { double d = dist(f, tpl[r]); if (d < bd) { bd = d; best = r; } } return {best, bd};
}
// Split the widest glyph of a line into two at the cut that best matches templates. Returns false if nothing to split.
static bool split_one(const Img& im, Line& L, const Tpl& tpl, const std::vector<int>& cnt, double maxW) {
    // candidate = the glyph that fits its nearest template worst (touching pairs fit nothing)
    int wi = -1; double ww = maxW; for (int i = 0; i < (int)L.g.size(); i++) if (L.g[i].c.W() >= 20) { double d = nearest(L.g[i].f, tpl, cnt).second; if (d > ww) { ww = d; wi = i; } }
    if (wi < 0) return false;
    Comp c = L.g[wi].c; double bs = 1e18; Comp bl{}, br{};
    for (int cut = c.x0 + 8; cut < c.x1 - 8; cut++) {
        Comp l = tight(im, c.x0, cut, c.y0, c.y1), r = tight(im, cut + 1, c.x1, c.y0, c.y1);
        if (l.H() < 0.8 * c.H() || r.H() < 0.8 * c.H()) continue;
        double s = nearest(feature(im, l), tpl, cnt).second + nearest(feature(im, r), tpl, cnt).second;
        if (s < bs) { bs = s; bl = l; br = r; }
    }
    if (bs >= 1e18) return false;
    Glyph gl = L.g[wi], gr = L.g[wi]; gl.c = bl; gl.f = feature(im, bl); gr.c = br; gr.f = feature(im, br); gr.sep_before = "";
    L.g[wi] = gl; L.g.insert(L.g.begin() + wi + 1, gr); return true;
}

int main(int argc, char** argv) {
    std::string mode = argv[1]; auto TP = trans_pages();
    auto scanname = [](int s) { char b[16]; std::snprintf(b, sizeof b, "%02d.pgm", s); return PGM + b; };
    auto show = [](const Line& l, const TLine* t) {
        std::printf("y%5.0f n%3zu  ", l.y, l.g.size());
        for (auto& g : l.g) { if (getenv("OCR_DEBUG")) std::printf("%s(%d-%d)", g.sep_before.empty() ? "" : ("[" + g.sep_before + "]").c_str(), g.c.x0, g.c.x1); else std::printf("%sx", g.sep_before.empty() ? "" : ("[" + g.sep_before + "]").c_str()); }
        if (!l.sep_after.empty()) std::printf("[%s]", l.sep_after.c_str());
        if (t) { std::printf("\n          T%3zu  ", t->r.size()); for (size_t j = 0; j < t->r.size(); j++) std::printf("%s%s", t->sep[j].empty() ? "" : ("[" + t->sep[j] + "]").c_str(), LAT[t->r[j]]); if (!t->tail.empty()) std::printf("[%s]", t->tail.c_str()); }
        std::printf("\n");
    };
    if (mode == "lines") {
        int s = std::stoi(argv[2]); int page = s - 2; Img im = load_pgm(scanname(s)); int gh; auto L = segment(im, gh);
        std::printf("scan %d (page %d), glyph height %d, %zu scan lines, %zu transcription lines\n", s, page, gh, L.size(), page < (int)TP.size() ? TP[page].size() : 0);
        for (size_t i = 0; i < L.size(); i++) show(L[i], page < (int)TP.size() && i < TP[page].size() ? &TP[page][i] : nullptr);
        return 0;
    }
    if (mode == "red") {  // which glyphs are printed in red (titles, drop caps)
        Corpus CC(TR); int SE = CC.seg_range(6).second; auto PL = stream("lp_plain", SE);
        for (int s = std::stoi(argv[2]); s <= std::stoi(argv[3]); s++) {
            int page = s - 2; Img im = load_pgm(scanname(s)); char rb[128]; std::snprintf(rb, sizeof rb, "/home/justin/code/3301/data/lp-red/%02d.pgm", s); Img rm = load_pgm(rb);
            int gh; auto L = segment(im, gh); if (gh < 50) L = segment(im, gh, 56);
            auto& T = TP[page];
            // drop caps: large red components
            std::vector<int> lab; auto rc = components(rm, lab);
            for (auto& c : rc) if (c.H() > 70) std::printf("scan %d page %d: red drop cap at x%d y%d size %dx%d\n", s, page, c.x0, c.y0, c.W(), c.H());
            for (size_t li = 0; li < L.size(); li++) { std::string mark; int nred = 0;
                for (auto& g : L[li].g) { int ink = 0, red = 0; for (int y = g.c.y0; y <= g.c.y1; y++) for (int x = g.c.x0; x <= g.c.x1; x++) if (im.at(x, y) < 128) { ink++; if (rm.at(x, y) < 128) red++; }
                    bool r = ink && red * 2 > ink; nred += r; mark += r ? 'R' : '.'; }
                if (nred) { std::printf("scan %d page %d line %zu: %s", s, page, li, mark.c_str());
                    if (li < T.size() && (T[li].r.size() == L[li].g.size() || T[li].r.size() == L[li].g.size() + 1)) { int sh = T[li].r.size() - L[li].g.size(); std::printf("  red%s:", sh ? " (drop cap + )" : "");
                        auto pr = [&](size_t j) { int gi = T[li].gi[j]; std::printf("%s%s", (j && !T[li].sep[j].empty()) ? " " : "", getenv("OCR_LEN") ? "x" : (gi < SE ? LAT[PL[gi]] : LAT[T[li].r[j]])); };
                        if (sh) pr(0); for (size_t j = 0; j < L[li].g.size(); j++) if (mark[j] == 'R') pr(j + sh); }
                    else if (li < T.size()) std::printf("  (count %zu vs T %zu)", L[li].g.size(), T[li].r.size());
                    std::printf("\n"); } }
        }
        return 0;
    }
    if (mode == "bigdots") {  // large filled round dots (decorative dot groups), per scan
        for (int s = std::stoi(argv[2]); s <= std::stoi(argv[3]); s++) {
            Img im = load_pgm(scanname(s)); std::vector<int> lab; auto cs = components(im, lab);
            std::vector<Comp> d; for (auto& c : cs) { double fill = (double)c.n / (c.W() * c.H()); if (c.W() >= 12 && c.H() >= 12 && c.W() <= 40 && c.H() <= 40 && std::abs(c.W() - c.H()) <= 3 && fill > 0.7) d.push_back(c); }
            if (d.empty()) continue;
            std::printf("scan %d (page %d): %zu big dots:", s, s - 2, d.size()); for (auto& c : d) std::printf(" (%d,%d r%d)", (c.x0 + c.x1) / 2, (c.y0 + c.y1) / 2, c.W()); std::printf("\n");
        }
        return 0;
    }
    if (mode == "check") {
        int a = std::stoi(argv[2]), b = std::stoi(argv[3]);
        struct Page { int scan, page; Img im; std::vector<Line> L; int off = 0; };
        std::vector<Page> P;
        for (int s = a; s <= b; s++) {
            int page = s - 2; if (page < 0 || page >= (int)TP.size()) continue;
            Page pg; pg.scan = s; pg.page = page; pg.im = load_pgm(scanname(s)); int gh; pg.L = segment(pg.im, gh);
            auto& T = TP[page]; int bo = 0, bm = -1;
            for (int o = -3; o <= 3; o++) { int m = 0; for (int i = 0; i < (int)T.size(); i++) { int li = i + o; if (li >= 0 && li < (int)pg.L.size() && pg.L[li].g.size() == T[i].r.size()) m++; } if (m > bm) { bm = m; bo = o; } }
            if (bm * 2 < (int)T.size() && gh < 50) { pg.L = segment(pg.im, gh, 56); bm = -1; for (int o = -3; o <= 3; o++) { int m = 0; for (int i = 0; i < (int)T.size(); i++) { int li = i + o; if (li >= 0 && li < (int)pg.L.size() && pg.L[li].g.size() == T[i].r.size()) m++; } if (m > bm) { bm = m; bo = o; } } std::printf("scan %d: re-segmented at rune height 56\n", s); }
            pg.off = bo; P.push_back(std::move(pg));
        }
        // pass 1: templates from exactly matching lines
        Tpl tpl(N, std::vector<float>(FW * FH + 1, 0)); std::vector<int> cnt(N, 0); std::vector<double> wmax(N, 0);
        for (auto& pg : P) { auto& T = TP[pg.page]; for (int i = 0; i < (int)T.size(); i++) { int li = i + pg.off; if (li < 0 || li >= (int)pg.L.size() || pg.L[li].g.size() != T[i].r.size()) continue;
            for (size_t j = 0; j < T[i].r.size(); j++) { int r = T[i].r[j]; for (size_t k = 0; k < tpl[r].size(); k++) tpl[r][k] += pg.L[li].g[j].f[k]; cnt[r]++; } } }
        for (int r = 0; r < N; r++) if (cnt[r]) for (auto& v : tpl[r]) v /= cnt[r];
        // single-glyph width limit: 99th percentile of widths among matched glyphs that fit their own template
        std::vector<int> ws; std::vector<std::vector<int>> wr(N);
        for (auto& pg : P) { auto& T = TP[pg.page]; for (int i = 0; i < (int)T.size(); i++) { int li = i + pg.off; if (li < 0 || li >= (int)pg.L.size() || pg.L[li].g.size() != T[i].r.size()) continue;
            for (size_t j = 0; j < T[i].r.size(); j++) if (nearest(pg.L[li].g[j].f, tpl, cnt).first == T[i].r[j]) { ws.push_back(pg.L[li].g[j].c.W()); wr[T[i].r[j]].push_back(pg.L[li].g[j].c.W()); } } }
        double maxW = 0; std::printf("width p50/p95/max per rune:");
        for (int r = 0; r < N; r++) { auto& v = wr[r]; std::sort(v.begin(), v.end()); if (v.empty()) continue; std::printf(" %s:%d/%d/%d", LAT[r], v[v.size() / 2], v[v.size() * 95 / 100], v.back()); maxW = std::max(maxW, (double)v[v.size() * 95 / 100] + 3); }
        std::printf("\n");
        std::printf("template glyphs per rune:"); for (int r = 0; r < N; r++) std::printf(" %s:%d", LAT[r], cnt[r]); std::printf("\nsingle-glyph width limit %.0f px\n", maxW);
        // pass 2: split touching glyphs in deficit lines
        int fixed = 0, dropcaps = 0; std::vector<std::string> badlines;
        for (auto& pg : P) { auto& T = TP[pg.page]; for (int i = 0; i < (int)T.size(); i++) { int li = i + pg.off; if (li < 0 || li >= (int)pg.L.size()) { char buf[160]; std::snprintf(buf, sizeof buf, "scan %d page %d line %d: no scan line", pg.scan, pg.page, i); badlines.push_back(buf); continue; }
            auto& l = pg.L[li]; bool split = false;
            while (l.g.size() < T[i].r.size() && split_one(pg.im, l, tpl, cnt, 6.0)) split = true;
            if (l.g.size() + 1 == T[i].r.size() && (i == 0 || T[i].sep[0].find_first_of("&$#") != std::string::npos)) { auto& t = TP[pg.page][i]; t.r.erase(t.r.begin()); t.gi.erase(t.gi.begin()); t.sep.erase(t.sep.begin()); dropcaps++; }
            while (l.g.size() < T[i].r.size() && split_one(pg.im, l, tpl, cnt, 6.0)) split = true;
            if (l.g.size() == T[i].r.size()) { if (split) fixed++; }
            else { char buf[200]; std::snprintf(buf, sizeof buf, "scan %d page %d line %d: %zu glyphs vs %zu runes", pg.scan, pg.page, i, l.g.size(), T[i].r.size()); badlines.push_back(buf);
                // gapped alignment glyphs <-> runes (template distance as cost)
                int n = l.g.size(), m = T[i].r.size(); const double G = 12; std::vector<std::vector<double>> D(n + 1, std::vector<double>(m + 1, 1e18)); std::vector<std::vector<int>> B(n + 1, std::vector<int>(m + 1, 0)); D[0][0] = 0;
                for (int x = 0; x <= n; x++) for (int y = 0; y <= m; y++) { if (x && y) { double c = D[x - 1][y - 1] + dist(l.g[x - 1].f, tpl[T[i].r[y - 1]]); if (c < D[x][y]) { D[x][y] = c; B[x][y] = 0; } }
                    if (x && D[x - 1][y] + G < D[x][y]) { D[x][y] = D[x - 1][y] + G; B[x][y] = 1; } if (y && D[x][y - 1] + G < D[x][y]) { D[x][y] = D[x][y - 1] + G; B[x][y] = 2; } }
                std::string al; int x = n, y = m; std::vector<std::string> notes;
                while (x || y) { int b = B[x][y]; char nb[160];
                    if (b == 0) { auto [best, bd] = nearest(l.g[x - 1].f, tpl, cnt); if (best != T[i].r[y - 1] && T[i].r[y - 1] != 10) { std::snprintf(nb, sizeof nb, "rune %d transcribed %s looks like %s", y - 1, LAT[T[i].r[y - 1]], LAT[best]); notes.push_back(nb); } x--; y--; }
                    else if (b == 1) { auto [best, bd] = nearest(l.g[x - 1].f, tpl, cnt); std::snprintf(nb, sizeof nb, "extra image glyph at x=%d-%d (nearest %s, d %.1f)", l.g[x - 1].c.x0, l.g[x - 1].c.x1, LAT[best], bd); notes.push_back(nb); x--; }
                    else { std::snprintf(nb, sizeof nb, "rune %d (%s) has no glyph", y - 1, LAT[T[i].r[y - 1]]); notes.push_back(nb); y--; } }
                for (auto& s : notes) badlines.push_back("      " + s); } } }
        std::printf("drop-cap runes skipped: %d; deficit lines fixed by splitting: %d; lines still unmatched: %zu\n", dropcaps, fixed, badlines.size());
        for (auto& s : badlines) std::printf("  %s\n", s.c_str());
        // observations
        struct Obs { int scan, page, line, col, rune, gi, w; std::vector<float> f; std::string sepI, sepT; };
        std::vector<Obs> obs;
        for (auto& pg : P) { auto& T = TP[pg.page]; for (int i = 0; i < (int)T.size(); i++) { int li = i + pg.off; if (li < 0 || li >= (int)pg.L.size() || pg.L[li].g.size() != T[i].r.size()) continue;
            for (size_t j = 0; j < T[i].r.size(); j++) obs.push_back({pg.scan, pg.page, i, (int)j, T[i].r[j], T[i].gi[j], pg.L[li].g[j].c.W(), pg.L[li].g[j].f, pg.L[li].g[j].sep_before, T[i].sep[j]});
            obs.back().sepI += "|" + pg.L[li].sep_after; obs.back().sepT += "|" + T[i].tail; } }
        // re-estimate templates from all observations, trimmed (only those nearest their own rune)
        for (int pass = 0; pass < 2; pass++) {
            Tpl nt(N, std::vector<float>(FW * FH + 1, 0)); std::vector<int> nc(N, 0);
            for (auto& o : obs) if (nearest(o.f, tpl, cnt).first == o.rune) { for (size_t k = 0; k < o.f.size(); k++) nt[o.rune][k] += o.f[k]; nc[o.rune]++; }
            for (int r = 0; r < N; r++) if (nc[r]) { for (auto& v : nt[r]) v /= nc[r]; tpl[r] = nt[r]; }
        }
        int mism = 0; std::vector<double> own;
        for (auto& o : obs) own.push_back(dist(o.f, tpl[o.rune]));
        auto so = own; std::sort(so.begin(), so.end());
        std::printf("glyph observations %zu; distance to own template: median %.2f, 99%% %.2f, max %.2f\n", obs.size(), so[so.size() / 2], so[so.size() * 99 / 100], so.back());
        for (size_t k = 0; k < obs.size(); k++) { auto& o = obs[k]; auto [best, bd] = nearest(o.f, tpl, cnt);
            if (best != o.rune) { mism++; std::printf("  MISMATCH scan %d page %d line %d col %d: transcribed %s, image looks like %s (d %.2f vs own %.2f)\n", o.scan, o.page, o.line, o.col, LAT[o.rune], LAT[best], bd, own[k]); } }
        std::printf("glyph mismatches: %d\n", mism);
        { int iw = 0, ib = 0, nb = 0; for (auto& o : obs) { bool thin = o.w <= 8; if (o.rune == 10) { if (thin) iw++; else { ib++; std::printf("  I-not-thin scan %d page %d line %d col %d w %d\n", o.scan, o.page, o.line, o.col, o.w); } } else if (thin) { nb++; std::printf("  thin-not-I scan %d page %d line %d col %d (%s) w %d\n", o.scan, o.page, o.line, o.col, LAT[o.rune], o.w); } }
          std::printf("I-glyph width check: transcribed I and thin %d, transcribed I but wide %d, thin but not I %d\n", iw, ib, nb); }
        std::map<std::pair<std::string, std::string>, int> sc; for (auto& o : obs) sc[{o.sepT, o.sepI}]++;
        std::printf("separator table (transcription marks -> image dot counts; '|' = line end):\n");
        for (auto& [k, v] : sc) std::printf("  T'%s'  I'%s' : %d\n", k.first.c_str(), k.second.c_str(), v);
        { std::set<std::pair<std::string, std::string>> ok = {{"", ""}, {"-", "1"}, {".", "4"}, {"-|", "1|"}, {"|", "|"}, {"|-", "|1"}, {".|", "4|"}, {"|.", "|13"}, {"|.", "|4"}, {"-|-", "1|1"}};
          Corpus CC(TR); int SOLVED_END = CC.seg_range(6).second; auto PL = stream("lp_plain", SOLVED_END);
          std::printf("separator anomalies:\n");
          for (auto& o : obs) if (!ok.count({o.sepT, o.sepI})) {
            std::string ctx; if (o.gi < SOLVED_END) { for (int q = std::max(0, o.gi - 12); q < o.gi; q++) ctx += LAT[PL[q]]; ctx += " | "; for (int q = o.gi; q < std::min(SOLVED_END, o.gi + 12); q++) ctx += LAT[PL[q]]; }
            std::printf("  scan %d page %d line %d col %d: transcription '%s' image dots '%s'  %s\n", o.scan, o.page, o.line, o.col, o.sepT.c_str(), o.sepI.c_str(), ctx.c_str()); } }
        return 0;
    }
}
