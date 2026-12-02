// Statistics on the transcription.
//   wordlen : word-length distribution, unsolved vs solved vs English (tests for inserted nulls / deleted runes)
#include <cstdio>
#include <map>
#include "lp.hpp"
using namespace lp;

static const std::string TRANSCRIPTION = "/home/justin/code/3301/open-liber-primus/corpus/cache/e21743ccd9a07f3845d52a329c61b9fa69e9ca6a44ee3ba0db8f28a0d7065004";

static std::map<int, int> wordlens(const Corpus& C, const std::vector<int>& segs) {
    std::map<int, int> wl; int cur = -1, len = 0;
    for (size_t i = 0; i < C.runes.size(); i++) {
        if (std::find(segs.begin(), segs.end(), C.seg[i]) == segs.end()) continue;
        if (C.word[i] != cur) { if (len) wl[len]++; cur = C.word[i]; len = 0; }
        len++;
    }
    if (len) wl[len]++;
    return wl;
}

static void show(const char* name, const std::map<int, int>& wl) {
    double n = 0, s = 0; for (auto& [l, c] : wl) { n += c; s += (double)l * c; }
    std::printf("%-22s words %6.0f mean %.3f |", name, n, s / n);
    for (int l = 1; l <= 12; l++) std::printf(" %4.1f", 100.0 * (wl.count(l) ? wl.at(l) : 0) / n);
    std::printf("\n");
}

int main(int argc, char** argv) {
    std::string mode = argc > 1 ? argv[1] : "wordlen";
    Corpus C(TRANSCRIPTION);
    if (mode == "wordlen") {
        std::printf("%-22s %-25s | %% of words with length 1..12 runes\n", "", "");
        show("solved 0-6,16,17", wordlens(C, {0, 1, 2, 3, 4, 5, 6, 16, 17}));
        show("unsolved 7-15", wordlens(C, {7, 8, 9, 11, 12, 13, 14, 15}));
        for (int s : {7, 8, 9, 11, 12, 13, 14, 15}) { char nm[32]; std::snprintf(nm, 32, "  seg %d", s); show(nm, wordlens(C, {s})); }
        // English reference word lengths in runes
        std::map<int, int> wl;
        std::vector<std::string> P = {"/home/justin/code/3301/data/english/walden.txt", "/home/justin/code/3301/data/english/meditations.txt"};
        for (auto& p : P) {
            std::string t = read_file(p), w;
            auto flush = [&] { if (!w.empty()) { auto r = english({}, 0); (void)r; } };
            (void)flush;
            size_t a = t.find("*** START"), b = t.find("*** END");
            t = t.substr(t.find('\n', a) + 1, b - t.find('\n', a) - 1);
            // reuse english() on a temp file per word would be slow; count runes per word with the same rules
            std::string cur;
            auto emit = [&] {
                if (cur.empty()) return;
                std::string tmp = "/tmp/claude-1000/-home-justin-code-3301/91e16f23-50f4-4b71-ae46-cc95c14fbf98/scratchpad/w.txt";
                (void)tmp;
                // rune count: greedy longest readings
                static const char* two[] = {"th", "eo", "ng", "oe", "ae", "ia", "io", "ea"};
                int n = 0; size_t k = 0;
                std::string x; for (size_t i = 0; i < cur.size(); i++) { if (cur[i] == 'q' && i + 1 < cur.size() && cur[i + 1] == 'u') { x += "cw"; i++; } else x += cur[i]; }
                while (k < x.size()) {
                    if (x.compare(k, 3, "ing") == 0) { k += 3; n++; continue; }
                    bool hit = false; for (auto d : two) if (x.compare(k, 2, d) == 0) { k += 2; n++; hit = true; break; }
                    if (!hit) { k++; n++; }
                }
                wl[n]++; cur.clear();
            };
            for (char c : t) { if (c >= 'A' && c <= 'Z') c += 32; if (c >= 'a' && c <= 'z') cur += c; else emit(); }
            emit();
        }
        show("English (Walden+Med.)", wl);
    }
    return 0;
}
