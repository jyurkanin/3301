// JPEG structure audit of the 75 page scans (attempts IMG2). For each file: size, the marker sequence, APPn identifiers, COM text, frame
// type and sampling, a fingerprint of the quantization and Huffman tables, and any bytes after the end-of-image marker. Pages whose tables
// differ from the majority were saved by a different encoder or setting (OutGuess and similar tools re-encode the file they hide data in).
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <map>
#include <string>
#include <vector>
static uint64_t fnv(const uint8_t* p, size_t n, uint64_t h = 1469598103934665603ULL) { for (size_t i = 0; i < n; i++) { h ^= p[i]; h *= 1099511628211ULL; } return h; }
int main() {
    std::map<std::string, std::vector<int>> byQ, byH, bySOF, byMarkers;
    for (int f = 0; f < 75; f++) { char path[200]; std::snprintf(path, sizeof path, "/home/justin/code/3301/data/lp-images/%02d.jpg", f);
        std::ifstream in(path, std::ios::binary); std::vector<uint8_t> d((std::istreambuf_iterator<char>(in)), {}); if (d.size() < 4) { std::printf("%02d missing\n", f); continue; }
        size_t i = 2; uint64_t q = 0, h = 0; std::string markers, sof, extra; bool eoi = false; size_t after = 0;
        if (d[0] != 0xFF || d[1] != 0xD8) { std::printf("%02d not a JPEG\n", f); continue; }
        while (i + 2 <= d.size()) { if (d[i] != 0xFF) { extra += "?"; break; } uint8_t m = d[i + 1]; if (m == 0xFF) { i++; continue; }
            char mb[8]; std::snprintf(mb, sizeof mb, "%02X ", m); markers += mb;
            if (m == 0xD9) { eoi = true; after = d.size() - (i + 2); break; }
            size_t len = (d[i + 2] << 8) | d[i + 3]; const uint8_t* seg = &d[i + 4]; size_t sl = len - 2;
            if (m == 0xDB) q = fnv(seg, sl, q); if (m == 0xC4) h = fnv(seg, sl, h);
            if (m >= 0xE0 && m <= 0xEF) { std::string id; for (size_t k = 0; k < sl && k < 20 && seg[k]; k++) id += (char)seg[k]; extra += "APP" + std::to_string(m - 0xE0) + "(" + id + "," + std::to_string(sl) + ") "; }
            if (m == 0xFE) { std::string t(seg, seg + std::min<size_t>(sl, 200)); extra += "COM[" + t + "] "; }
            if (m == 0xC0 || m == 0xC1 || m == 0xC2) { char b[100]; int nc = seg[5]; std::snprintf(b, sizeof b, "SOF%d %dx%d nc%d", m - 0xC0, (seg[3] << 8) | seg[4], (seg[1] << 8) | seg[2], nc); sof = b;
                for (int c = 0; c < nc; c++) { char s2[20]; std::snprintf(s2, sizeof s2, " %d:%02X", seg[6 + 3 * c], seg[7 + 3 * c]); sof += s2; } }
            if (m == 0xDA) { // skip entropy-coded data to the next marker that is not RST or stuffing
                size_t j = i + 2 + len; while (j + 1 < d.size()) { if (d[j] == 0xFF && d[j + 1] != 0x00 && !(d[j + 1] >= 0xD0 && d[j + 1] <= 0xD7)) break; j++; } i = j; continue; }
            i += 2 + len; }
        char qs[40], hs[40]; std::snprintf(qs, sizeof qs, "%016llx", (unsigned long long)q); std::snprintf(hs, sizeof hs, "%016llx", (unsigned long long)h);
        byQ[qs].push_back(f); byH[hs].push_back(f); bySOF[sof.substr(0, sof.find(' ', 5))].push_back(f); byMarkers[markers].push_back(f);
        std::printf("%02d %8zu  %-40s q %.8s h %.8s  %s%s%s\n", f, d.size(), sof.c_str(), qs, hs, eoi ? "" : "NO-EOI ", after ? ("TRAILING " + std::to_string(after) + " bytes ").c_str() : "", extra.c_str()); }
    auto show = [](const char* nm, std::map<std::string, std::vector<int>>& m) { std::printf("\n%s groups: %zu\n", nm, m.size()); for (auto& [k, v] : m) { std::printf("  %.60s : %zu files:", k.c_str(), v.size()); for (int x : v) std::printf(" %02d", x); std::printf("\n"); } };
    show("quantization-table", byQ); show("Huffman-table", byH); show("frame", bySOF); show("marker-sequence", byMarkers);
}
