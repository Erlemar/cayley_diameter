// One lap of right jumps with bumps, as a stream game (the middle of the ring; no closing yet).
//
// Thin remainder z_4 of a tight ring with b = 1 mod 3: the right-mover of a letter (h; g) has to pass its 4 - h
// nearest left-movers on the right (3 or 2).  The ring is read leftwards, one letter at a time: the new right-mover
// and its g gap left-movers are put at the left end of a window of real tokens.  Every token has a target rank; a
// move takes one token over the three next to it and must lower the number of inversions by 3 or by 1.  A token
// that stands at the right end with the largest rank is finished and may be dropped (a left-mover only while at
// least three other left-movers stay, because the next right-movers still have to pass up to three of them).
//
// Game: the adversary chooses the letters (tight: g <= h_prev <= g + h), the player the moves.  Every letter brings
// CR units of credit, every move costs 3, the credit is capped at CMAX.  val(config) = least credit with which the
// player can go on for ever (value iteration from below).  A finite value at the start means: every word of
// letters can be handled with at most CR/3 moves for each right-mover plus a constant.
//
// (thin4r: read rightwards; built by mk_thin4r.py)
// usage: thin4r CR CMAX WMAX [T=4] [verbose=0] [periodic word of letters (h-1)*3+g]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <deque>
static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, BLOCKFREE = 1;
static std::vector<int> WORD;      // if not empty: the adversary plays this periodic word (phase kept in hprev / 4)
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; unsigned char fu[16]; int hprev; int gprev; };   // fu = left-movers a right-mover still waits for     // rk = rank at each position, ty = type at each position (1 = left-mover)
static std::string keyof(const Cfg &c) { std::string s; s.push_back((char)c.n); s.push_back((char)c.hprev); s.push_back((char)c.gprev); for (int i = 0; i < c.n; i++) { s.push_back((char)(c.rk[i] | (c.ty[i] << 5))); s.push_back((char)c.fu[i]); } return s; }
static std::unordered_map<std::string, int> ids; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > mv_succ, dr_succ; static std::vector<int> let_succ;     // let_succ[id*6 + letter] : -1 illegal, -2 overflow, else id
static std::deque<int> todo;
static int getid(const Cfg &c) {
    std::string k = keyof(c); auto it = ids.find(k); if (it != ids.end()) return it->second;
    int id = (int)cfgs.size(); ids[k] = id; cfgs.push_back(c); mv_succ.emplace_back(); dr_succ.emplace_back(); for (int l = 0; l < 6; l++) let_succ.push_back(-1); todo.push_back(id); return id;
}
static void renorm(Cfg &c) {      // ranks 0..n-1 again after a token left
    int n = c.n; std::vector<int> ord(n); for (int i = 0; i < n; i++) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int x, int y) { return c.rk[x] < c.rk[y]; });
    for (int r = 0; r < n; r++) c.rk[ord[r]] = (unsigned char)r;
}
static bool add_letter(const Cfg &c, int h, int g, Cfg &d) {
    int code = TT - h; if (code < 0) return false;
    int hp = c.hprev & 3;
    int gp = c.gprev & 3;
    if (hp && !(gp <= h && h <= gp + hp)) return false;       // tight: g_prev <= h <= g_prev + h_prev
    if (BLOCKFREE && (c.gprev & 4) && gp == 0 && hp == h) return false;   // third right-mover in a row with the same h
    if (c.n + 1 + g > 16) return false;
    d = c;
    // the right-mover: largest key of all
    d.rk[d.n] = (unsigned char)d.n; d.ty[d.n] = 0; d.fu[d.n] = (unsigned char)code; d.n++;
    for (int i = 0; i < g; i++) {
        // a left-mover: below the right-movers that still wait, above everything else
        int below = 0; for (int x = 0; x < d.n; x++) if (!(d.ty[x] == 0 && d.fu[x] >= 1)) below++;
        for (int x = 0; x < d.n; x++) if (d.rk[x] >= below) d.rk[x]++;
        d.rk[d.n] = (unsigned char)below; d.ty[d.n] = 1; d.fu[d.n] = 0; d.n++;
        for (int x = 0; x < d.n; x++) if (d.ty[x] == 0 && d.fu[x] >= 1) d.fu[x]--;
    }
    d.hprev = h + 4 * (WORD.empty() ? 0 : ((c.hprev / 4 + 1) % (int)WORD.size())); d.gprev = g | ((hp && gp == 0 && hp == h) ? 4 : 0);   // bit 4: this right-mover stands next to the one before, same h
    return true;
}
static void expand(int id) {
    Cfg c = cfgs[id];
    // a finished token at the left end leaves at once
    if (c.n > 0 && c.rk[0] == 0 && (c.ty[0] == 1 || c.fu[0] == 0)) {
        Cfg d = c; for (int i = 0; i + 1 < c.n; i++) { d.rk[i] = c.rk[i + 1]; d.ty[i] = c.ty[i + 1]; d.fu[i] = c.fu[i + 1]; } d.n = c.n - 1; renorm(d);
        int nid = getid(d); dr_succ[id].push_back(nid);
        for (int l = 0; l < 6; l++) let_succ[(size_t)id * 6 + l] = -3;
        return;
    }
    // moves
    for (int p = 0; p + 3 < c.n; p++) {
        // right jump of the token at p
        { int dl = 0; for (int i = 1; i <= 3; i++) dl += (c.rk[p + i] < c.rk[p]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg d = c; unsigned char r0 = c.rk[p], t0 = c.ty[p], f0 = c.fu[p]; for (int i = 0; i < 3; i++) { d.rk[p + i] = c.rk[p + i + 1]; d.ty[p + i] = c.ty[p + i + 1]; d.fu[p + i] = c.fu[p + i + 1]; } d.rk[p + 3] = r0; d.ty[p + 3] = t0; d.fu[p + 3] = f0; { int nid = getid(d); mv_succ[id].push_back(nid); } } }
        // left jump of the token at p + 3
        { int dl = 0; for (int i = 0; i <= 2; i++) dl += (c.rk[p + i] > c.rk[p + 3]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg d = c; unsigned char r3 = c.rk[p + 3], t3 = c.ty[p + 3], f3 = c.fu[p + 3]; for (int i = 3; i >= 1; i--) { d.rk[p + i] = c.rk[p + i - 1]; d.ty[p + i] = c.ty[p + i - 1]; d.fu[p + i] = c.fu[p + i - 1]; } d.rk[p] = r3; d.ty[p] = t3; d.fu[p] = f3; { int nid = getid(d); mv_succ[id].push_back(nid); } } }
    }
    // letters
    for (int l = 0; l < 6; l++) {
        int h = l / 3 + 1, g = l % 3; Cfg d;
        if ((c.hprev & 3) && !((c.gprev & 3) <= h && h <= (c.gprev & 3) + (c.hprev & 3))) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (BLOCKFREE && (c.gprev & 4) && (c.gprev & 3) == 0 && (c.hprev & 3) == h) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (!WORD.empty() && WORD[c.hprev / 4] != l) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (c.n + 1 + g > WMAX) { let_succ[(size_t)id * 6 + l] = -2; continue; }
        if (!add_letter(c, h, g, d)) { let_succ[(size_t)id * 6 + l] = -2; continue; }
        int nid = getid(d); let_succ[(size_t)id * 6 + l] = nid;
    }
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: thin4 CR CMAX WMAX [T=4] [verbose=0]\n"); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) TT = atoi(argv[4]); int verbose = argc > 5 ? atoi(argv[5]) : 0;
    if (argc > 6) for (const char *q = argv[6]; *q; q++) WORD.push_back(*q - 48);
    Cfg c0; c0.n = 0; c0.hprev = 0; c0.gprev = 0; memset(c0.rk, 0, sizeof c0.rk); memset(c0.ty, 0, sizeof c0.ty); memset(c0.fu, 0, sizeof c0.fu);
    int start = getid(c0);
    while (!todo.empty()) { int id = todo.front(); todo.pop_front(); expand(id); if (cfgs.size() > 60000000) { printf("too many configurations\n"); return 2; } }
    size_t N = cfgs.size(); size_t nm = 0; for (auto &v : mv_succ) nm += v.size();
    printf("T=%d CR=%d CMAX=%d WMAX=%d: configurations %zu, move edges %zu\n", TT, CR, CMAX, WMAX, N, nm); fflush(stdout);
    const int INF = 255;
    std::vector<unsigned char> vA(N, 0), vP(N, 0);
    // order for the player phase: fewer tokens first, then fewer inversions (moves and drops lead to smaller ones)
    std::vector<int> order(N); for (size_t i = 0; i < N; i++) order[i] = (int)i;
    std::vector<int> wt(N);
    for (size_t i = 0; i < N; i++) { const Cfg &c = cfgs[i]; int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = c.n * 200 + inv; }
    std::sort(order.begin(), order.end(), [&](int x, int y) { return wt[x] < wt[y]; });
    for (int iter = 1; iter <= 100000; iter++) {
        bool ch = false;
        // adversary values from the player values
        for (size_t i = 0; i < N; i++) {
            int worst = 0;
            for (int l = 0; l < 6; l++) { int s = let_succ[i * 6 + l]; if (s == -1) continue; int need;
                if (s == -2 || s == -3) need = INF; else { int v = vP[s]; need = v > CMAX ? INF : std::max(0, v - CR); }
                if (need > worst) worst = need; }
            if (worst != vA[i]) { vA[i] = (unsigned char)worst; ch = true; }
        }
        for (int id : order) {
            int best = vA[id];
            for (int s : mv_succ[id]) { int v = vP[s]; int need = v >= INF - 3 ? INF : v + 3; if (need > CMAX) need = INF; if (need < best) best = need; }
            for (int s : dr_succ[id]) { int v = vP[s]; if (v < best) best = v; }
            if (best != vP[id]) { vP[id] = (unsigned char)best; ch = true; }
        }
        if (verbose) { size_t fin = 0; for (size_t i = 0; i < N; i++) if (vA[i] < INF) fin++; printf("  iteration %d: start value %d, configurations with a finite value %zu\n", iter, (int)vA[start], fin); fflush(stdout); }
        if (!ch) { printf("converged after %d iterations\n", iter); break; }
    }
    // values after one and two letters from the start (which openings lose?)
    for (int l1 = 0; l1 < 6; l1++) { int s1 = let_succ[(size_t)start * 6 + l1]; if (s1 < 0) continue;
        printf("  first letter %d;%d: value %d;  second letters:", l1 / 3 + 1, l1 % 3, (int)vP[s1]);
        // follow the forced drops to a place where letters are defined
        int x = s1; while (let_succ[(size_t)x * 6] == -3 && !dr_succ[x].empty()) x = dr_succ[x][0];
        for (int l2 = 0; l2 < 6; l2++) { int s2 = let_succ[(size_t)x * 6 + l2]; if (s2 < 0) continue; printf(" %d;%d->%d", l2 / 3 + 1, l2 % 3, (int)vP[s2]); }
        printf("%c", 10); }
    size_t fin = 0; for (size_t i = 0; i < N; i++) if (vA[i] < INF) fin++;
    if (vA[start] >= INF) printf("RESULT: no strategy from the start (value infinite); configurations with a finite value: %zu\n", fin);
    else printf("RESULT: the player can go on for ever from the start with credit %d (%d units for each letter, 3 for each move); safe configurations %zu\n", (int)vA[start], CR, fin);
    return 0;
}
