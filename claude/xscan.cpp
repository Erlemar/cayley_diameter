// Accepted origins of given rings, from a dump of lapxdfa3.
// usage: xscan dumpfile < rings       (lines of h;g tokens, reading order)   prints "a b : i j k ..." per ring
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <string>
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); int hdr[4]; if (fread(hdr, sizeof(int), 4, f) != 4) return 1;
    int nd = hdr[0], NC = hdr[1], plain = hdr[2], q0 = hdr[3];
    std::vector<int> par(nd), tr((size_t)nd * 6);
    for (int x = 0; x < nd; x++) { int rec[9]; if (fread(rec, sizeof(int), 9, f) != 9) return 1; par[x] = rec[0]; for (int l = 0; l < 6; l++) tr[(size_t)x * 6 + l] = rec[3 + l]; }
    std::vector<std::vector<unsigned char> > acc(NC, std::vector<unsigned char>(nd));
    for (int c = 0; c < NC; c++) if (fread(acc[c].data(), 1, nd, f) != (size_t)nd) return 1;
    int ng; if (fread(&ng, sizeof(int), 1, f) != 1) return 1;
    std::map<std::vector<int>, std::vector<std::pair<int, int> > > gad;
    for (int i = 0; i < ng; i++) {
        int k0, pp[8], cnt; if (fread(&k0, sizeof(int), 1, f) != 1 || fread(pp, sizeof(int), 8, f) != 8 || fread(&cnt, sizeof(int), 1, f) != 1) return 1;
        std::vector<std::pair<int, int> > v(cnt);
        for (int j = 0; j < cnt; j++) { int rec[2]; if (fread(rec, sizeof(int), 2, f) != 2) return 1; v[j] = std::make_pair(rec[0], rec[1]); }
        gad[std::vector<int>(pp, pp + k0)] = v;
    }
    fclose(f);
    char line[1 << 16];
    while (fgets(line, sizeof line, stdin)) {
        std::vector<int> w; for (char *p = line; *p; p++) if (*p == ';' && p > line && p[1]) { int h = p[-1] - 48, g = p[1] - 48; if (h >= 1 && h <= 2 && g >= 0 && g <= 2) w.push_back((h - 1) * 3 + g); }
        int A = (int)w.size(); if (A < 3) continue;
        int sg = 0; for (int c : w) sg += c % 3;
        printf("%d %d :", A, sg);
        for (int r = 0; r < A; r++) {
            std::vector<int> rot(A); for (int i = 0; i < A; i++) rot[i] = w[(r + i) % A];
            bool ok = false;
            { int q = q0; for (int i = 0; i < A && q >= 0; i++) q = tr[(size_t)q * 6 + rot[i]]; if (q >= 0 && par[q] == 0 && acc[plain][q]) ok = true; }
            for (int k0 = 1; k0 <= 8 && k0 <= A && !ok; k0++) {
                auto it = gad.find(std::vector<int>(rot.begin(), rot.begin() + k0)); if (it == gad.end()) continue;
                for (auto &pr : it->second) { int q = pr.first; for (int i = k0; i < A && q >= 0; i++) q = tr[(size_t)q * 6 + rot[i]]; if (q >= 0 && par[q] == 0 && acc[pr.second][q]) { ok = true; break; } }
            }
            if (ok) printf(" %d", r);
        }
        printf("\n");
    }
    return 0;
}
