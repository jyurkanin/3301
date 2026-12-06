// Spiral readings of the 1033 square (attempts SQ1): 8 centre-out spirals (4 start directions x cw/ccw) and
// 8 corner-in spirals; print the word/number pattern, values, and words in reading order.
#include <cstdio>
#include <string>
#include <vector>
static const char* W[5][5] = {{"272", "138", "SHADOWS", "131", "151"}, {"AETHEREAL", "BUFFERS", "VOID", "CARNAL", "18"}, {"226", "OBSCURA", "FORM", "245", "MOBIUS"}, {"18", "ANALOG", "VOID", "MOURNFUL", "AETHEREAL"}, {"151", "131", "CABAL", "138", "272"}};
static const int V[5][5] = {{272, 138, 341, 131, 151}, {366, 199, 130, 320, 18}, {226, 245, 91, 245, 226}, {18, 320, 130, 199, 366}, {151, 131, 341, 138, 272}};
int main() {
    int dr[4] = {-1, 0, 1, 0}, dc[4] = {0, 1, 0, -1}; const char* dn[4] = {"up", "right", "down", "left"};
    auto out = [&](const std::string& name, const std::vector<std::pair<int, int>>& path) { std::string pat, words, vals; for (auto [r, c] : path) { bool w = W[r][c][0] > '9'; pat += w ? 'W' : 'N'; if (w) words += std::string(W[r][c]) + " "; vals += std::to_string(V[r][c]) + " "; }
        std::printf("%-28s %s\n   words: %s\n   values: %s\n", name.c_str(), pat.c_str(), words.c_str(), vals.c_str()); };
    for (int s = 0; s < 4; s++) for (int cw = 0; cw < 2; cw++) { std::vector<std::pair<int, int>> p; int r = 2, c = 2, d = s, step = 1; p.push_back({r, c});
        while (p.size() < 25) { for (int rep = 0; rep < 2 && p.size() < 25; rep++) { for (int k = 0; k < step && p.size() < 25; k++) { r += dr[d]; c += dc[d]; if (r >= 0 && r < 5 && c >= 0 && c < 5) p.push_back({r, c}); } d = (d + (cw ? 1 : 3)) % 4; } step++; }
        out(std::string("centre, first ") + dn[s] + (cw ? ", clockwise" : ", anticlockwise"), p); }
    for (int corner = 0; corner < 4; corner++) for (int cw = 0; cw < 2; cw++) { int sr[4] = {0, 0, 4, 4}, sc[4] = {0, 4, 4, 0}; int sd_cw[4] = {1, 2, 3, 0}, sd_ccw[4] = {2, 3, 0, 1};
        bool seen[5][5] = {}; std::vector<std::pair<int, int>> p; int r = sr[corner], c = sc[corner], d = cw ? sd_cw[corner] : sd_ccw[corner]; p.push_back({r, c}); seen[r][c] = true;
        while (p.size() < 25) { int nr = r + dr[d], nc = c + dc[d]; if (nr < 0 || nr > 4 || nc < 0 || nc > 4 || seen[nr][nc]) { d = (d + (cw ? 1 : 3)) % 4; continue; } r = nr; c = nc; seen[r][c] = true; p.push_back({r, c}); }
        const char* cn[4] = {"top-left", "top-right", "bottom-right", "bottom-left"}; out(std::string("corner ") + cn[corner] + (cw ? ", clockwise in" : ", anticlockwise in"), p); }
}
