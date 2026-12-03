"""Builds wordwin.cpp from the primitives of thin12.cpp: least number of moves of ONE plain word read as a stream
with a bounded window (clean start with three finished left-movers, no closing letters).
usage of the binary: wordwin WMIN WMAX HP word   (HP = need of the right-mover before the first letter)
Prints for each window the least number of moves after every letter count (clean end), or none."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin12.cpp", encoding="utf-8").read()
a = s.index("int main(int argc, char **argv) {")
head = s[:a].replace("#include <omp.h>\n", "")
main = r'''
struct KeyHash2 { size_t operator()(const Key &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
struct KeyEq2 { bool operator()(const Key &x, const Key &y) const { return x.a == y.a && x.b == y.b; } };
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: wordwin WMIN WMAX HP word%c", 10); return 1; }
    int W0 = atoi(argv[1]), W1 = atoi(argv[2]), HP = atoi(argv[3]); std::vector<int> word; for (const char *p = argv[4]; *p; p++) word.push_back(*p - '0');
    int nlet = (int)word.size(); int maxm = 2 * nlet + 8;
    printf("letters %d, 4a/3 = %.2f%c", nlet, 4.0 * nlet / 3, 10);
    for (WMAX = W0; WMAX <= W1; WMAX++) {
        typedef std::unordered_map<Key, int, KeyHash2, KeyEq2> Map;
        Map cur;
        Cfg b0; memset(&b0, 0, sizeof b0); b0.n = 3; b0.hp = HP; b0.rl = 31; b0.ph = 0; for (int i = 0; i < 3; i++) { b0.rk[i] = (unsigned char)i; b0.ty[i] = 1; }
        cur[pack(b0)] = 0;
        bool dead = false; size_t maxstates = 0; int deadat = -1; std::vector<int> bestat;
        for (int step = 0; step <= nlet && !dead; step++) {
            std::vector<std::vector<Key> > layer(maxm + 2);
            for (auto &kv : cur) if (kv.second <= maxm) layer[kv.second].push_back(kv.first);
            Cfg sc[48];
            for (int m = 0; m <= maxm; m++) for (size_t t = 0; t < layer[m].size(); t++) { Key kk = layer[m][t]; auto it = cur.find(kk); if (it == cur.end() || it->second != m) continue;
                Cfg c; unpack(kk, c);
                auto push = [&](const Cfg &d, int mm) { if (mm > maxm) return; Key kd = pack(d); auto it2 = cur.find(kd); if (it2 == cur.end() || it2->second > mm) { cur[kd] = mm; layer[mm].push_back(kd); } };
                if (droppable(c)) { Cfg d; do_drop(c, d); push(d, m); continue; }
                int cnt = move_succ(c, sc); for (int j = 0; j < cnt; j++) push(sc[j], m + 1); }
            if (cur.size() > maxstates) maxstates = cur.size();
            int best = -1; for (auto &kv : cur) { Cfg c; unpack(kv.first, c); bool so = true; for (int x = 0; x + 1 < c.n; x++) if (c.rk[x] > c.rk[x + 1]) { so = false; break; } if (so && (best < 0 || kv.second < best)) best = kv.second; }
            bestat.push_back(best);
            if (step == nlet) break;
            Map nx;
            for (auto &kv : cur) { Cfg c; unpack(kv.first, c); if (droppable(c)) continue; Cfg d; int r = add_any(c, 0, word[step] / 3 + 1, word[step] % 3, 0, 0, WMAX, d);
                if (r != 0) continue; Key kd = pack(d); auto it2 = nx.find(kd); if (it2 == nx.end() || it2->second > kv.second) nx[kd] = kv.second; }
            cur.swap(nx); if (cur.empty()) { dead = true; deadat = step + 1; }
        }
        printf("window %d: ", WMAX);
        if (dead) printf("letter %d cannot be read; ", deadat);
        printf("least moves to a sorted state after each letter:"); for (size_t i = 1; i < bestat.size(); i++) printf(" %d", bestat[i]); printf(" (states at most %zu)%c", maxstates, 10);
        fflush(stdout);
    }
    return 0;
}
'''
open(W + "wordwin.cpp", "w", encoding="utf-8").write(head + main)
print("written wordwin.cpp")
