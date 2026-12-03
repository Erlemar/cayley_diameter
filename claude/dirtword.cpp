// dirtword: one word of the thin line, read leftwards with a bounded zone, where the states between moves may have
// up to S pairs of tokens of the same type out of order ("dirt").  S = 0 with gadgets is the clean-state engine;
// here every single monotone move is a step, so no gadget length is needed.  Monotone moves only (inversions -3, -1).
// A state is the arrangement of the zone: the rows from the newest letter to the last row that is not complete, and
// the left-movers they use.  Rows on the right that are complete (and everything right of them sorted) are dropped.
// usage: dirtword TW S word [T=4]       prints the least number of moves to the complete state after each letter
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <algorithm>
static int TT = 4, TW = 16, SMAX = 1;
struct Row { int c, g; };
// a state: rows of the zone (newest first = leftmost), arrangement as token ids: right-mover of row k = 100 + k,
// left-mover number j (from the left, 1-based) = j
typedef std::string Arr;
static void targets(const std::vector<Row> &rows, std::vector<int> &G, int &NL) {
    int cum = 0; G.resize(rows.size());
    for (size_t k = 0; k < rows.size(); k++) { G[k] = cum; cum += rows[k].g; }
    NL = 0; for (size_t k = 0; k < rows.size(); k++) if (G[k] + rows[k].c > NL) NL = G[k] + rows[k].c;
}
// rank of a token in the final order
static inline int rankof(int id, const std::vector<Row> &rows, const std::vector<int> &G) { if (id < 100) return 64 * id; int k = id - 100; return 64 * (G[k] + rows[k].c) + 1 + k; }
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: dirtword TW S word [T]%c", 10); return 1; }
    TW = atoi(argv[1]); SMAX = atoi(argv[2]); std::vector<int> word; for (const char *c = argv[3]; *c; c++) word.push_back(*c - 48); if (argc > 4) TT = atoi(argv[4]);
    std::map<std::pair<int, Arr>, int> cur; cur[std::make_pair(0, Arr())] = 0;
    printf("zone %d tokens, at most %d same-type pairs out of order; least moves after each letter:", TW, SMAX);
    size_t maxstates = 0;
    for (size_t s = 0; s < word.size(); s++) {
        // the rows of a zone with r rows are the last r letters read (newest first)
        auto rows_of = [&](int r) { std::vector<Row> rows(r); for (int k = 0; k < r; k++) { int l = word[s - k]; rows[k].c = TT - (l / 3 + 1); rows[k].g = l % 3; } return rows; };
        std::map<std::pair<int, Arr>, int> nxt;
        // 1. add the new row on the left
        for (auto &e : cur) {
            int r0 = e.first.first; const Arr &a0 = e.first.second; int r = r0 + 1; std::vector<Row> rows = rows_of(r); std::vector<int> G; int NL; targets(rows, G, NL);
            int gnew = rows[0].g; Arr a; a.push_back((char)100);
            for (int j = 1; j <= gnew; j++) a.push_back((char)j);
            int oldNL = 0;
            for (char ch : a0) { int id = (unsigned char)ch; if (id >= 100) a.push_back((char)(id + 1)); else { a.push_back((char)(id + gnew)); if (id > oldNL) oldNL = id; } }
            for (int j = oldNL + gnew + 1; j <= NL; j++) a.push_back((char)j);
            if ((int)a.size() > TW) continue;
            auto key = std::make_pair(r, a); auto it = nxt.find(key); if (it == nxt.end() || it->second > e.second) nxt[key] = e.second;
        }
        // 2. moves
        std::map<int, std::vector<std::pair<int, Arr> > > byc; for (auto &e : nxt) byc[e.second].push_back(e.first);
        std::map<std::pair<int, Arr>, int> done;
        while (!byc.empty()) {
            int c = byc.begin()->first; std::vector<std::pair<int, Arr> > lst; lst.swap(byc.begin()->second); byc.erase(byc.begin());
            for (auto &st : lst) {
                if (done.count(st)) continue; auto it0 = nxt.find(st); if (it0 == nxt.end() || it0->second != c) continue; done[st] = c;
                int r = st.first; const Arr &a = st.second; int m = (int)a.size(); std::vector<Row> rows = rows_of(r); std::vector<int> G; int NL; targets(rows, G, NL);
                int rk[64]; for (int i = 0; i < m; i++) rk[i] = rankof((unsigned char)a[i], rows, G);
                for (int q = 0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {
                    int dl = 0;
                    if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (rk[q + i] < rk[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (rk[q + i] > rk[q + 3]) ? -1 : 1; }
                    if (dl != -3 && dl != -1) continue;
                    Arr b = a;
                    if (dir == 0) { char x = b[q]; b[q] = b[q + 1]; b[q + 1] = b[q + 2]; b[q + 2] = b[q + 3]; b[q + 3] = x; } else { char x = b[q + 3]; b[q + 3] = b[q + 2]; b[q + 2] = b[q + 1]; b[q + 1] = b[q]; b[q] = x; }
                    // dirt of b: same-type pairs out of order; a left-mover that stands before a right-mover it should follow is not allowed
                    int dirt = 0; bool bad = false;
                    for (int i = 0; i < m && !bad; i++) { int idi = (unsigned char)b[i]; int ri = rankof(idi, rows, G);
                        for (int j = i + 1; j < m; j++) { int idj = (unsigned char)b[j]; int rj = rankof(idj, rows, G);
                            if (ri > rj) { if ((idi >= 100) == (idj >= 100)) dirt++; else if (idi < 100) { bad = true; break; } } } }
                    if (bad || dirt > SMAX) continue;
                    auto key = std::make_pair(r, b); auto it = nxt.find(key);
                    if (it == nxt.end() || it->second > c + 1) { nxt[key] = c + 1; byc[c + 1].push_back(key); }
                }
            }
        }
        // 3. drop complete rows on the right
        cur.clear(); int best = -1;
        for (auto &e : done) {
            int r = e.first.first; Arr a = e.first.second;
            while (r > 0) {
                std::vector<Row> rows = rows_of(r); std::vector<int> G; int NL; targets(rows, G, NL); int m = (int)a.size();
                int pos = -1; for (int i = 0; i < m; i++) if ((unsigned char)a[i] == 100 + r - 1) pos = i;
                int rr = rankof(100 + r - 1, rows, G);
                bool ok = true;
                for (int i = 0; i < m && ok; i++) { int ri = rankof((unsigned char)a[i], rows, G); if (i < pos && ri > rr) ok = false; if (i > pos && ri < rr) ok = false; }
                for (int i = pos; i + 1 < m && ok; i++) if (rankof((unsigned char)a[i], rows, G) > rankof((unsigned char)a[i + 1], rows, G)) ok = false;
                if (!ok) break;
                std::vector<Row> rows2(rows.begin(), rows.end() - 1); std::vector<int> G2; int NL2; targets(rows2, G2, NL2);
                Arr b; bool fine = true;
                { int lastdropped = -1; for (int i = 0; i < m; i++) { int id = (unsigned char)a[i]; bool kept = id >= 100 ? (id - 100 < r - 1) : (id <= NL2); if (kept) continue; int rki = rankof(id, rows, G); if (rki < lastdropped) fine = false; lastdropped = rki; } }      // the dropped tokens are in their final order
                for (int i = 0; i < m; i++) { int id = (unsigned char)a[i];
                    if (id >= 100) { if (id - 100 < r - 1) b.push_back(a[i]); }
                    else if (id <= NL2) b.push_back(a[i]);
                    else { for (int j = i + 1; j < m; j++) { int id2 = (unsigned char)a[j]; if ((id2 >= 100 && id2 - 100 < r - 1) || (id2 < 100 && id2 <= NL2)) fine = false; } } }
                if (!fine) break;
                a = b; r--;
            }
            auto key = std::make_pair(r, a); auto it = cur.find(key); if (it == cur.end() || it->second > e.second) cur[key] = e.second;
            if (r == 0 && getenv("DIRT_DEBUG")) { printf("%c  complete from (rows %d, cost %d):", 10, e.first.first, e.second); for (char ch : e.first.second) { int id = (unsigned char)ch; if (id >= 100) printf(" R%d", id - 100); else printf(" l%d", id); } }
            if (r == 0 && (best < 0 || e.second < best)) best = e.second;
        }
        if (cur.size() > maxstates) maxstates = cur.size();
        if (best < 0) printf(" -"); else printf(" %d", best);
        fflush(stdout);
        if (cur.empty()) { printf(" (no state left)"); break; }
    }
    printf("   (largest number of states %zu)%c", maxstates, 10);
    return 0;
}
