#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int K, JMAX, BLOCKFREE = 1, NOPACKET = 0;
typedef std::string Cfg;                 // tokens ..., last byte = flags (q | P << 2)
static inline unsigned char mk(int need, int jumps, int off) { return (unsigned char)(1 + need + 3 * jumps + 3 * (JMAX + 1) * off); }
static inline bool isL(unsigned char t) { return t == 0; }
static inline int need_of(unsigned char t) { return (t - 1) % 3; }
static inline int jumps_of(unsigned char t) { return ((t - 1) / 3) % (JMAX + 1); }
static inline int off_of(unsigned char t) { return (t - 1) / (3 * (JMAX + 1)); }
static bool normalize(Cfg &c) {
    int len = (int)c.size() - 1; unsigned char fl = (unsigned char)c[len];
    int q = fl & 3, P = (fl >> 2) & 1;
    int R = 3 * JMAX - 1;
    for (int p = 0; p < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) continue;
        if (off_of(t) >= K) c[p] = (char)mk(need_of(t), 0, K);
        else { int r = p + 3 * (JMAX - jumps_of(t)); if (r > R) R = r; }
    }
    while (len - 1 > R) {
        unsigned char t = (unsigned char)c[len - 1];
        if (isL(t)) { q++; if (q >= 3) { P = 1; q = 2; } }
        else { if (need_of(t) != 0) return false; q = 0; }
        len--;
    }
    c.resize(len); c.push_back((char)(q | (P << 2)));
    return true;
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; unsigned char fl = (unsigned char)c[len];
    int q = fl & 3, P = (fl >> 2) & 1;
    int run = 0; bool pk = P;
    for (int p = 0; p < len; p++) { unsigned char t = (unsigned char)c[p]; if (isL(t)) { run++; if (run >= 3) pk = true; } else { if (need_of(t) != 0) return false; run = 0; } }
    if (run + q >= 3) pk = true;
    return pk || NOPACKET;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1;
    for (int p = 0; p + 3 < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) continue;
        int off = off_of(t), jm = jumps_of(t), nd = need_of(t);
        if (off >= K || jm >= JMAX) continue;
        int larger = 0, which = -1;
        unsigned char w[4];
        for (int i = 1; i <= 3; i++) { w[i] = (unsigned char)c[p + i]; if (!isL(w[i]) && off_of(w[i]) > off) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char jumper;
        if (larger == 0) jumper = mk(nd, jm + 1, off);
        else {
            unsigned char u = w[which];
            if (nd == 0 || need_of(u) == 0) continue;
            w[which] = mk((need_of(u) + 1) % 3, jumps_of(u), off_of(u));
            jumper = mk((nd + 1) % 3, jm + 1, off);
        }
        Cfg d = c;
        d[p] = (char)w[1]; d[p + 1] = (char)w[2]; d[p + 2] = (char)w[3]; d[p + 3] = (char)jumper;
        if (normalize(d)) out.push_back(d);
    }
}
static bool add_car(const Cfg &c, int h, int g, Cfg &d) {
    int len = (int)c.size() - 1;
    d.clear();
    d.push_back((char)mk((3 - h) % 3, 0, 0));
    for (int i = 0; i < g; i++) d.push_back((char)0);
    for (int p = 0; p < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) d.push_back((char)0);
        else { int off = off_of(t) + 1; if (off > K) off = K; d.push_back((char)mk(need_of(t), off >= K ? 0 : jumps_of(t), off)); }
    }
    d.push_back(c[len]);
    return normalize(d);
}

// Subset simulation of the sliding-window automaton along given words (periodic continuation).
// stdin: one word per line, letters "h;g" separated by blanks, in reading order (right to left on the ring).
// For each word the word is repeated `reps` times; prints the number of live configurations after every letter
// until the set is empty, and whether a finishable configuration exists at the end of each period.
// usage: ringword K JMAX reps
#include <set>
#include <iostream>
#include <sstream>
int main(int argc, char **argv) {
    K = atoi(argv[1]); JMAX = atoi(argv[2]); int reps = atoi(argv[3]); int initL = argc > 4 ? atoi(argv[4]) : 0;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::vector<std::pair<int,int> > w; std::istringstream is(line); std::string tok;
        while (is >> tok) { int h = tok[0] - 48, g = tok[2] - 48; w.push_back(std::make_pair(h, g)); }
        if (w.empty()) continue;
        std::set<Cfg> cur; Cfg start; for (int i = 0; i < initL; i++) start.push_back((char)0); start.push_back((char)0); cur.insert(start);
        printf("%s :", line.c_str());
        bool dead = false; int deadat = -1; int total = 0;
        for (int rep = 0; rep < reps && !dead; rep++) {
            for (size_t i = 0; i < w.size() && !dead; i++) {
                // closure under moves
                std::set<Cfg> cl = cur; std::vector<Cfg> st(cur.begin(), cur.end());
                while (!st.empty()) { Cfg c = st.back(); st.pop_back(); std::vector<Cfg> out; moves(c, out); for (auto &d : out) if (cl.insert(d).second) st.push_back(d); }
                std::set<Cfg> nx;
                for (auto &c : cl) { Cfg d; if (add_car(c, w[i].first, w[i].second, d)) nx.insert(d); }
                cur.swap(nx); total++;
                if (cur.empty()) { dead = true; deadat = total; }
            }
            if (!dead) {
                std::set<Cfg> cl = cur; std::vector<Cfg> st(cur.begin(), cur.end()); bool fin = false;
                while (!st.empty()) { Cfg c = st.back(); st.pop_back(); if (accepting(c)) fin = true; std::vector<Cfg> out; moves(c, out); for (auto &d : out) if (cl.insert(d).second) st.push_back(d); }
                printf(" [%zu%s]", cur.size(), fin ? " fin" : "");
            }
        }
        if (dead) printf("  DEAD after %d letters", deadat);
        printf("\n"); fflush(stdout);
    }
    return 0;
}
