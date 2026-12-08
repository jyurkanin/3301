// Word-length profile: unsolved sections vs solved sections (whose cipher word lengths are Cicada's plaintext word lengths) vs held-out English
// in Gematria spelling. One-rune words: count, share, and where they sit (first / last word of a line, sentence, page).
#include <cstdio>
#include "wos.hpp"
using namespace wos;
static const std::string TR = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";
int main() { Corpus C(TR); auto uns = [](int s) { return s == 7 || s == 8 || s == 9 || s == 11 || s == 12 || s == 13 || s == 14 || s == 15; };
    std::vector<long> hu(16, 0), hs(16, 0), he(16, 0); long nu = 0, ns = 0, ne = 0; long oneLineEnd = 0, oneLineStart = 0, oneSentEnd = 0, ones = 0; std::vector<std::string> list;
    for (int s = 0; s <= 17; s++) { std::pair<int, int> r; try { r = C.seg_range(s); } catch (...) { continue; } auto [a, b] = r; if (b <= a) continue; int st = a;
        for (int i = a; i < b; i++) if (i + 1 == b || C.word[i + 1] != C.word[i]) { int L = std::min(15, i + 1 - st); if (uns(s)) { hu[L]++; nu++;
                    if (L == 1) { ones++; bool ls = st == a || C.line[st - 1] != C.line[st]; bool le = i + 1 == b || C.line[i + 1] != C.line[i]; bool se = i + 1 == b || C.clause[i + 1] != C.clause[i]; oneLineStart += ls; oneLineEnd += le; oneSentEnd += se; list.push_back(std::string(LAT[C.runes[st]]) + "(s" + std::to_string(s) + "p" + std::to_string(C.page[st]) + (ls ? " linestart" : "") + (le ? " lineend" : "") + (se ? " sentend" : "") + ")"); } }
                else { hs[L]++; ns++; } st = i + 1; } }
    for (auto& t : tokens(read_file("/home/justin/code/3301/data/gutenberg/raw/14209.txt"))) { auto p = translit(t, 0); if (p.empty()) continue; he[std::min<size_t>(15, p.size())]++; ne++; }
    std::printf("len   unsolved        solved (Cicada plaintext lengths)   English (Gematria)\n");
    for (int L = 1; L <= 15; L++) std::printf("%3d%s %5ld %5.1f%%     %5ld %5.1f%%                     %6ld %5.1f%%\n", L, L == 15 ? "+" : " ", hu[L], 100.0 * hu[L] / nu, hs[L], 100.0 * hs[L] / ns, he[L], 100.0 * he[L] / ne);
    std::printf("total %ld / %ld / %ld words\n\none-rune unsolved words: %ld; at a line start %ld, line end %ld, sentence end %ld\n", nu, ns, ne, ones, oneLineStart, oneLineEnd, oneSentEnd);
    for (size_t k = 0; k < list.size(); k++) std::printf("%s%s", list[k].c_str(), k % 8 == 7 ? "\n" : "  "); std::printf("\n"); }
