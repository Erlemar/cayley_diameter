// Size of the lap transducer in the moving frame: number of window configurations reachable for all inputs.
//
// A configuration is the token list of a lap window (see laps.cpp): left-movers and at most K right-movers,
// each right-mover with its need (0..2) and its age order inside the window.  Inputs: any right-mover with
// need 0..2, gap 0..GMAX, flag f.  Runs of six or more left-movers are shortened by three.
// usage: lapsize K GMAX [tightonly=0] [maxjumps=99]
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
static int KWIN, GMAX, TIGHT = 0, MAXJ = 99;
typedef std::vector<unsigned char> Lst;     // 0 = L; right-mover: 1 + nu + 3 * (age + 4 * jumps), age 0 = oldest in window
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int tage(unsigned char t) { return ((t - 1) / 3) % 4; }
static inline int tj(unsigned char t) { return ((t - 1) / 3) / 4; }
static inline unsigned char mk(int nu, int age, int j) { return (unsigned char)(1 + nu + 3 * (age + 4 * j)); }
static void capl(Lst &l) {
    Lst n; int run = 0;
    for (size_t i = 0; i <= l.size(); i++) {
        if (i < l.size() && l[i] == 0) { run++; continue; }
        while (run >= 6) run -= 3;
        for (int j = 0; j < run; j++) n.push_back(0);
        run = 0;
        if (i < l.size()) n.push_back(l[i]);
    }
    l.swap(n);
}
// renumber ages 0..k-1 keeping the order
static void renum(Lst &l) {
    std::vector<int> ages; for (unsigned char t : l) if (t) ages.push_back(tage(t));
    std::sort(ages.begin(), ages.end());
    for (unsigned char &t : l) if (t) { int r = (int)(std::find(ages.begin(), ages.end(), tage(t)) - ages.begin()); t = mk(tnu(t), r, tj(t)); }
}
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); GMAX = atoi(argv[2]); if (argc > 3) TIGHT = atoi(argv[3]); if (argc > 4) MAXJ = atoi(argv[4]);
    std::unordered_set<std::string> seen; std::vector<Lst> stack;
    Lst e; stack.push_back(e); seen.insert(std::string());
    size_t maxlen = 0;
    auto push = [&](Lst &t) { capl(t); renum(t); std::string k((const char *)t.data(), t.size()); if (seen.insert(k).second) { stack.push_back(t); if (t.size() > maxlen) maxlen = t.size(); } };
    while (!stack.empty()) {
        Lst s = stack.back(); stack.pop_back();
        std::vector<int> pos; for (size_t i = 0; i < s.size(); i++) if (s[i]) pos.push_back((int)i);
        int nact = (int)pos.size();
        // ADD: the new right-mover is the newest (age = nact), or older than the newest one (flag f of its right neighbour)
        if (nact < KWIN) {
            for (int nu = (TIGHT ? 1 : 0); nu <= 2; nu++) for (int g = 0; g <= (TIGHT ? 2 : GMAX); g++) for (int f = 0; f <= (TIGHT ? 0 : 1); f++) {
                Lst t; int age = nact;
                Lst body = s;
                if (f && nact > 0) {
                    // the newest right-mover present (age nact-1) becomes newer than the entering one
                    for (unsigned char &u : body) if (u && tage(u) == nact - 1) u = mk(tnu(u), nact, tj(u));
                    age = nact - 1;
                } else if (f) continue;
                t.push_back(mk(nu, age, 0));
                for (int j = 0; j < g; j++) t.push_back(0);
                t.insert(t.end(), body.begin(), body.end());
                push(t);
            }
        }
        if (nact > 0) {
            int last = pos[nact - 1];
            if (tage(s[last]) == 0) { Lst t(s.begin(), s.begin() + last); push(t); }
            if (nact >= 2) { int x = pos[nact - 2]; if (tage(s[x]) == 0 && tage(s[last]) == 1) { Lst t(s.begin(), s.begin() + x); push(t); } }
            for (size_t p = 0; p + 3 < s.size(); p++) {
                unsigned char x = s[p]; if (!x) continue;
                if (tj(x) >= MAXJ) continue;
                int larger = 0, which = -1;
                for (int i = 1; i <= 3; i++) { unsigned char u = s[p + i]; if (u && tage(u) < tage(x)) { larger++; which = i; } }
                if (larger >= 2) continue;
                unsigned char w1 = s[p + 1], w2 = s[p + 2], w3 = s[p + 3];
                int nx = tnu(x);
                if (larger == 1) {
                    unsigned char u = s[p + which];
                    if (tnu(x) == 0 || tnu(u) == 0) continue;
                    unsigned char u2 = mk(tnu(u) - 1, tage(u), tj(u)); nx--;
                    if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
                }
                Lst t = s; t[p] = w1; t[p + 1] = w2; t[p + 2] = w3; t[p + 3] = mk(nx, tage(x), MAXJ < 99 ? tj(x) + 1 : 0);
                push(t);
            }
        }
    }
    printf("K=%d GMAX=%d tight=%d maxjumps=%d: configurations %zu, longest list %zu\n", KWIN, GMAX, TIGHT, MAXJ, seen.size(), maxlen);
    return 0;
}
