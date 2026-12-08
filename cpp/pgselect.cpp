// Select English texts on philosophy, religion, the occult, myth and poetry from the Gutenberg catalogue (attempts SFP5).
// Usage: pgselect pg_catalog.csv > ids.txt   (prints: id <tab> title)
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
int main(int argc, char** argv) { std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf(); std::string s = ss.str(); std::vector<std::string> row; std::string cur; bool q = false; size_t n = 0, kept = 0;
    const char* KW[] = {"category: philosophy & ethics", "category: religion", "occult", "mystic", "alchemy", "hermetic", "gnostic", "cabala", "kabbal", "theosoph", "esoteric", "transcendentalism", "rosicrucian", "freemason", "magic -- ", "taoism", "buddhism", "upanishad", "vedanta", "sufism"};
    auto flush = [&]() { if (row.size() >= 9 && row[1] == "Text" && row[4] == "en") { std::string t = row[6] + " " + row[8]; std::transform(t.begin(), t.end(), t.begin(), ::tolower); bool hit = false; for (auto k : KW) if (t.find(k) != std::string::npos) { hit = true; break; } if (hit) { std::string ti = row[3]; std::replace(ti.begin(), ti.end(), '\n', ' '); std::printf("%s\t%s\n", row[0].c_str(), ti.c_str()); kept++; } } n++; row.clear(); };
    for (size_t i = 0; i < s.size(); i++) { char c = s[i]; if (q) { if (c == '"') { if (i + 1 < s.size() && s[i + 1] == '"') { cur += '"'; i++; } else q = false; } else cur += c; continue; } if (c == '"') q = true; else if (c == ',') { row.push_back(cur); cur.clear(); } else if (c == '\n') { row.push_back(cur); cur.clear(); flush(); } else if (c != '\r') cur += c; }
    std::fprintf(stderr, "%zu rows, %zu selected\n", n, kept); }
