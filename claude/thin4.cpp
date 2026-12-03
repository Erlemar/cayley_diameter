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
// usage: thin4 CR CMAX WMAX [T=4] [verbose=0] [periodic word of letters (h-1)*3+g, or -] [LAM=0] [BLOCKFREE=1] [LOOK=0] [ADV=0]
// credit for a letter with gap g: CR + LAM * (1 - g)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <deque>
static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, LAM = 0, BLOCKFREE = 1;
static std::vector<int> WORD;      // if not empty: the adversary plays this periodic word (phase kept in hprev / 4)
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hprev; int rl; };   // rl = rank of the right-mover read last, 31 if it was dropped     // rk = rank at each position, ty = type at each position (1 = left-mover)
static std::string keyof(const Cfg &c) { std::string s; s.push_back((char)c.n); s.push_back((char)c.hprev); s.push_back((char)c.rl); for (int i = 0; i < c.n; i++) s.push_back((char)(c.rk[i] | (c.ty[i] << 5))); return s; }
static std::unordered_map<std::string, int> ids; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > mv_succ, dr_succ; static std::vector<int> let_succ;     // let_succ[id*6 + letter] : -1 illegal, -2 overflow, else id
static std::deque<int> todo;
static int getid(const Cfg &c) {
    std::string k = keyof(c); auto it = ids.find(k); if (it != ids.end()) return it->second;
    int id = (int)cfgs.size(); ids[k] = id; cfgs.push_back(c); mv_succ.emplace_back(); dr_succ.emplace_back(); for (int l = 0; l < 6; l++) let_succ.push_back(-1); todo.push_back(id); return id;
}
static void normalize(std::vector<int> &keys, Cfg &c) {
    int n = (int)keys.size(); std::vector<int> ord(n); for (int i = 0; i < n; i++) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int x, int y) { return keys[x] < keys[y]; });
    c.n = n; for (int r = 0; r < n; r++) c.rk[ord[r]] = (unsigned char)r;
}
static bool add_letter(const Cfg &c, int h, int g, Cfg &d) {
    int code = TT - h; if (code < 0) return false;
    int hp = c.hprev & 3;
    if (hp && !(g <= hp && hp <= g + h)) return false;
    if (BLOCKFREE && (c.hprev & 4) && g == 0 && hp == h) return false;
    std::vector<int> keys, ty;
    // new tokens: right-mover, then g left-movers; old keys = 16 * rank + 8
    std::vector<int> lk;                       // keys of the left-movers in increasing order
    for (int i = 0; i < g; i++) lk.push_back(-200 + 4 * i);
    { std::vector<int> oldl; for (int i = 0; i < c.n; i++) if (c.ty[i]) oldl.push_back(16 * c.rk[i] + 8); std::sort(oldl.begin(), oldl.end()); for (int x : oldl) lk.push_back(x); }
    if (code > (int)lk.size()) return false;
    int rkey = code == 0 ? -300 : lk[code - 1] + 1;
    keys.push_back(rkey); ty.push_back(0);
    for (int i = 0; i < g; i++) { keys.push_back(-200 + 4 * i); ty.push_back(1); }
    for (int i = 0; i < c.n; i++) { keys.push_back(16 * c.rk[i] + 8); ty.push_back(c.ty[i]); }
    if ((int)keys.size() > 16) return false;
    normalize(keys, d); for (size_t i = 0; i < ty.size(); i++) d.ty[i] = (unsigned char)ty[i]; d.rl = d.rk[0]; d.hprev = h + ((hp && g == 0 && hp == h) ? 4 : 0) + 8 * (WORD.empty() ? 0 : ((c.hprev / 8 + 1) % (int)WORD.size()));
    return true;
}
static void expand(int id) {
    Cfg c = cfgs[id];
    // a finished token at the right end is dropped at once (no move that involves it can be undone)
    if (c.n > 0 && c.rk[c.n - 1] == c.n - 1 && c.rl != 31 && c.rk[c.n - 1] >= c.rl) {
        Cfg d = c; d.n = c.n - 1; if (c.rk[c.n - 1] == c.rl) d.rl = 31; int nid = getid(d); dr_succ[id].push_back(nid);
        for (int l = 0; l < 6; l++) let_succ[(size_t)id * 6 + l] = -3;      // not a place to stop
        return;
    }
    // moves
    for (int p = 0; p + 3 < c.n; p++) {
        // right jump of the token at p
        { int dl = 0; for (int i = 1; i <= 3; i++) dl += (c.rk[p + i] < c.rk[p]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg d = c; unsigned char r0 = c.rk[p], t0 = c.ty[p]; for (int i = 0; i < 3; i++) { d.rk[p + i] = c.rk[p + i + 1]; d.ty[p + i] = c.ty[p + i + 1]; } d.rk[p + 3] = r0; d.ty[p + 3] = t0; { int nid = getid(d); mv_succ[id].push_back(nid); } } }
        // left jump of the token at p + 3
        { int dl = 0; for (int i = 0; i <= 2; i++) dl += (c.rk[p + i] > c.rk[p + 3]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg d = c; unsigned char r3 = c.rk[p + 3], t3 = c.ty[p + 3]; for (int i = 3; i >= 1; i--) { d.rk[p + i] = c.rk[p + i - 1]; d.ty[p + i] = c.ty[p + i - 1]; } d.rk[p] = r3; d.ty[p] = t3; { int nid = getid(d); mv_succ[id].push_back(nid); } } }
    }
    // drop
    if (c.n > 0 && c.rk[c.n - 1] == c.n - 1) {
        // the next right-movers only pass left-movers below the right-mover read last, so everything above it is finished for good
        if (c.rl != 31 && c.rk[c.n - 1] >= c.rl) { Cfg d = c; d.n = c.n - 1; if (c.rk[c.n - 1] == c.rl) d.rl = 31; { int nid = getid(d); dr_succ[id].push_back(nid); } }
    }
    // letters
    for (int l = 0; l < 6; l++) {
        int h = l / 3 + 1, g = l % 3; Cfg d;
        if ((c.hprev & 3) && !(g <= (c.hprev & 3) && (c.hprev & 3) <= g + h)) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (!WORD.empty() && WORD[c.hprev / 8] != l) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (BLOCKFREE && (c.hprev & 4) && g == 0 && (c.hprev & 3) == h) { let_succ[(size_t)id * 6 + l] = -1; continue; }
        if (c.n + 1 + g > WMAX) { let_succ[(size_t)id * 6 + l] = -2; continue; }
        if (!add_letter(c, h, g, d)) { let_succ[(size_t)id * 6 + l] = -2; continue; }
        int nid = getid(d); let_succ[(size_t)id * 6 + l] = nid;
    }
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: thin4 CR CMAX WMAX [T=4] [verbose=0]\n"); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) TT = atoi(argv[4]); int verbose = argc > 5 ? atoi(argv[5]) : 0;
    if (argc > 6 && strcmp(argv[6], "-") != 0) for (const char *q = argv[6]; *q; q++) WORD.push_back(*q - 48);
    if (argc > 7) LAM = atoi(argv[7]); if (argc > 8) BLOCKFREE = atoi(argv[8]);
    Cfg c0; c0.n = 3; c0.hprev = 0; c0.rl = 31; for (int i = 0; i < 3; i++) { c0.rk[i] = (unsigned char)i; c0.ty[i] = 1; }
    int start = getid(c0);
    while (!todo.empty()) { int id = todo.front(); todo.pop_front(); expand(id); if (cfgs.size() > 60000000) { printf("too many configurations\n"); return 2; } }
    size_t N = cfgs.size(); size_t nm = 0; for (auto &v : mv_succ) nm += v.size();
    printf("T=%d CR=%d CMAX=%d WMAX=%d: configurations %zu, move edges %zu\n", TT, CR, CMAX, WMAX, N, nm); fflush(stdout);
    int ADV = argc > 10 ? atoi(argv[10]) : 0;
    if (ADV) {
        const int INF2 = 255;
        // advice values and the backward transition delta(letter, alpha') -> alpha
        int NA = 1; std::vector<int> delta;       // delta[l * NA + alpha'] = alpha, -1 if impossible
        auto build = [&]() {
            if (ADV == 1) NA = 4; else if (ADV == 2) NA = 2; else if (ADV == 3) NA = 3; else if (ADV == 4) NA = 6; else if (ADV == 5) NA = 9; else if (ADV == 6) NA = 12; else if (ADV == 7) NA = 4;
            delta.assign(6 * NA, -1);
            for (int l = 0; l < 6; l++) for (int ap = 0; ap < NA; ap++) {
                int h = l / 3 + 1, g = l % 3; int al = -1;
                if (ADV == 1) al = (h == 2) ? 0 : std::min(ap + 1, 3);
                else if (ADV == 2) al = (h == 2) ? 0 : (ap + 1) % 2;
                else if (ADV == 3) al = (h == 2) ? 0 : (ap + 1) % 3;
                else if (ADV == 4 || ADV == 5 || ADV == 6) { int M = ADV == 4 ? 2 : (ADV == 5 ? 3 : 4); int k = ap / 3, sg = ap % 3;
                    if (h == 2) al = 0 * 3 + g % 3;              // the needy letter itself: k = 0, sum = its own gap (any alpha' may follow)
                    else { int k2 = ADV == 6 ? std::min(k + 1, 3) : (k + 1) % M; al = k2 * 3 + (sg + g) % 3; } }
                else if (ADV == 7) { al = (h - 1) * 2 + (ap / 2); }          // alpha = (h of next, h of the one after)
                delta[l * NA + ap] = al;
            }
        };
        build();
        std::vector<unsigned char> vA(N * NA, 0), vP(N * NA, 0);
        std::vector<int> order(N); for (size_t i = 0; i < N; i++) order[i] = (int)i;
        std::vector<int> wt(N);
        for (size_t i = 0; i < N; i++) { const Cfg &c = cfgs[i]; int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = c.n * 200 + inv; }
        std::sort(order.begin(), order.end(), [&](int x, int y) { return wt[x] < wt[y]; });
        for (int iter = 1; iter <= 100000; iter++) {
            bool ch = false;
            for (size_t i = 0; i < N; i++) for (int al = 0; al < NA; al++) {
                int worst = 0;
                for (int l = 0; l < 6; l++) { int sx = let_succ[i * 6 + l]; if (sx == -1) continue;
                    for (int ap = 0; ap < NA; ap++) { if (delta[l * NA + ap] != al) continue; int need;
                        if (sx == -2 || sx == -3) need = INF2; else { int v = vP[(size_t)sx * NA + ap]; int cr = CR + LAM * (1 - l % 3); need = v > CMAX ? INF2 : std::max(0, v - cr); }
                        if (need > worst) worst = need; } }
                if (worst != vA[i * NA + al]) { vA[i * NA + al] = (unsigned char)worst; ch = true; }
            }
            for (int id : order) for (int al = 0; al < NA; al++) {
                int best = vA[(size_t)id * NA + al];
                for (int sx : mv_succ[id]) { int v = vP[(size_t)sx * NA + al]; int need = v >= INF2 - 3 ? INF2 : v + 3; if (need > CMAX) need = INF2; if (need < best) best = need; }
                for (int sx : dr_succ[id]) { int v = vP[(size_t)sx * NA + al]; if (v < best) best = v; }
                if (best != vP[(size_t)id * NA + al]) { vP[(size_t)id * NA + al] = (unsigned char)best; ch = true; }
            }
            if (!ch) { printf("converged after %d iterations\n", iter); break; }
        }
        int okst = 0; printf("advice scheme %d (%d values): start values", ADV, NA);
        for (int al = 0; al < NA; al++) { printf(" %d", (int)vA[(size_t)start * NA + al]); if (vA[(size_t)start * NA + al] < INF2) okst++; }
        printf("%c", 10);
        printf("RESULT (advice %d): start safe for %d of %d advice values (%d units for each letter)%c", ADV, okst, NA, CR, 10);
        return 0;
    }
    const int INF = 255;
    int MCOST = getenv("THIN4_MC") ? atoi(getenv("THIN4_MC")) : 3;
    int LOOK = argc > 9 ? atoi(argv[9]) : 0;
    size_t QN = 1; for (int i = 0; i < LOOK; i++) QN *= 6;
    auto tightq = [&](int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; };
    // legal queues: consecutive letters tight (the block rule is not applied inside the queue: the adversary is a little stronger)
    std::vector<char> qok(QN, 1);
    for (size_t q = 0; q < QN; q++) { int d[8]; size_t t = q; for (int i = LOOK - 1; i >= 0; i--) { d[i] = (int)(t % 6); t /= 6; } for (int i = 0; i + 1 < LOOK; i++) if (!tightq(d[i], d[i + 1])) qok[q] = 0;
        if (BLOCKFREE) for (int i = 0; i + 2 < LOOK; i++) if (d[i + 1] % 3 == 0 && d[i + 2] % 3 == 0 && d[i] / 3 == d[i + 1] / 3 && d[i + 1] / 3 == d[i + 2] / 3) qok[q] = 0; }
    std::vector<unsigned char> vA(N * QN, 0), vP(N * QN, 0);
    std::vector<unsigned char> rkA, rkP; if (verbose >= 2 && LOOK == 0) { rkA.assign(N, 0); rkP.assign(N, 0); }
    std::vector<int> order(N); for (size_t i = 0; i < N; i++) order[i] = (int)i;
    std::vector<int> wt(N);
    for (size_t i = 0; i < N; i++) { const Cfg &c = cfgs[i]; int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = c.n * 200 + inv; }
    std::sort(order.begin(), order.end(), [&](int x, int y) { return wt[x] < wt[y]; });
    size_t Q1 = QN / 6;      // queue = first letter * Q1 + rest (LOOK >= 1)
    for (int iter = 1; iter <= 100000; iter++) {
        bool ch = false;
        for (size_t i = 0; i < N; i++) {
            if (LOOK == 0) {
                int worst = 0;
                for (int l = 0; l < 6; l++) { int sx = let_succ[i * 6 + l]; if (sx == -1) continue; int need;
                    if (sx == -2 || sx == -3) need = INF; else { int v = vP[sx]; int cr = CR + LAM * (1 - l % 3); need = v > CMAX ? INF : std::max(0, v - cr); }
                    if (need > worst) worst = need; }
                if (worst != vA[i]) { vA[i] = (unsigned char)worst; ch = true; if (!rkA.empty() && worst >= INF && !rkA[i]) rkA[i] = (unsigned char)std::min(iter, 250); }
            } else {
                for (size_t q = 0; q < QN; q++) {
                    if (!qok[q]) continue;
                    int l1 = (int)(q / Q1); size_t rest = q % Q1; int last = (int)(q % 6);
                    int sx = let_succ[i * 6 + l1]; int worst;
                    if (sx == -1) worst = 0;                    // this queue cannot follow this configuration
                    else if (sx == -2 || sx == -3) worst = INF;
                    else { worst = 0; int cr = CR + LAM * (1 - l1 % 3);
                        for (int l3 = 0; l3 < 6; l3++) { if (!tightq(last, l3)) continue;
                            if (BLOCKFREE && LOOK >= 2) { int pl = (int)((q / 6) % 6); if (last % 3 == 0 && l3 % 3 == 0 && pl / 3 == last / 3 && last / 3 == l3 / 3) continue; }
                            size_t q2 = rest * 6 + l3; int v = vP[(size_t)sx * QN + q2]; int need = v > CMAX ? INF : std::max(0, v - cr); if (need > worst) worst = need; } }
                    if (worst != vA[i * QN + q]) { vA[i * QN + q] = (unsigned char)worst; ch = true; }
                }
            }
        }
        for (int id : order) {
            for (size_t q = 0; q < QN; q++) {
                if (!qok[q]) continue;
                int best = vA[(size_t)id * QN + q];
                for (int sx : mv_succ[id]) { int v = vP[(size_t)sx * QN + q]; int need = v >= INF - MCOST ? INF : v + MCOST; if (need > CMAX) need = INF; if (need < best) best = need; }
                for (int sx : dr_succ[id]) { int v = vP[(size_t)sx * QN + q]; if (v < best) best = v; }
                if (best != vP[(size_t)id * QN + q]) { vP[(size_t)id * QN + q] = (unsigned char)best; ch = true; if (!rkP.empty() && best >= INF && !rkP[id]) rkP[id] = (unsigned char)std::min(iter, 250); }
            }
        }
        if (verbose) { size_t fin = 0; for (size_t i = 0; i < N * QN; i++) if (vA[i] < INF) fin++; printf("  iteration %d: states with a finite value %zu\n", iter, fin); fflush(stdout); }
        if (!ch) { printf("converged after %d iterations\n", iter); break; }
    }
    if (!rkA.empty() && vA[start] >= INF) {
        auto show = [&](int id) { const Cfg &c = cfgs[id]; for (int i = 0; i < c.n; i++) printf("%c%d ", c.ty[i] ? 108 : 82, (int)c.rk[i]); };
        printf("a line of play (R = right-mover, l = left-mover, number = target rank; credit shown after each step):%c", 10);
        int cur = start; int credit = 0;
        for (int step = 0; step < 40; step++) {
            // adversary: the letter after which the player loses soonest
            int bl = -1, br = 1000;
            for (int l = 0; l < 6; l++) { int sx = let_succ[(size_t)cur * 6 + l]; if (sx == -1) continue; if (sx == -2 || sx == -3) { bl = l; br = -1; break; }
                int need = vP[sx] > CMAX ? INF : std::max(0, (int)vP[sx] - (CR + LAM * (1 - l % 3)));
                if (need >= INF || need > credit) { int r = vP[sx] >= INF ? rkP[sx] : 0; if (r < br) { br = r; bl = l; } } }
            if (bl < 0) { printf("  the adversary has no winning letter here%c", 10); break; }
            int sx = let_succ[(size_t)cur * 6 + bl];
            if (sx < 0) { printf("  letter %d;%d: the window overflows%c", bl / 3 + 1, bl % 3, 10); break; }
            credit = std::min(credit + CR + LAM * (1 - bl % 3), CMAX);
            printf("  letter %d;%d  credit %2d   ", bl / 3 + 1, bl % 3, credit); show(sx); printf("%c", 10);
            // player: moves and drops as long as possible towards the state that loses latest
            int x = sx; bool passed = false;
            for (int guard = 0; guard < 60 && !passed; guard++) {
                int best = -1, bestr = -1, kind = 0;      // kind 1 move, 2 drop, 3 pass
                if (let_succ[(size_t)x * 6] != -3) { int r = vA[x] >= INF ? rkA[x] : 255; if (vA[x] < INF && vA[x] <= credit) r = 255; if (r > bestr) { bestr = r; best = x; kind = 3; } }
                for (int y : dr_succ[x]) { int r = vP[y] >= INF ? rkP[y] : (vP[y] <= credit ? 255 : 254); if (r > bestr) { bestr = r; best = y; kind = 2; } }
                if (credit >= 3) for (int y : mv_succ[x]) { int r = vP[y] >= INF ? rkP[y] : (vP[y] + 3 <= credit ? 255 : 254); if (r > bestr) { bestr = r; best = y; kind = 1; } }
                if (best < 0) { printf("     the player is stuck%c", 10); passed = true; cur = -1; break; }
                if (kind == 3) { passed = true; cur = x; }
                else { if (kind == 1) credit -= 3; x = best; printf("     %s  credit %2d   ", kind == 1 ? "move" : "drop", credit); show(x); printf("%c", 10); }
            }
            if (cur < 0) break;
        }
    }
    size_t fin = 0, live = 0;      // states (configuration, queue) whose first queued letter can really follow
    for (size_t i = 0; i < N; i++) for (size_t q = 0; q < QN; q++) { if (!qok[q]) continue; if (LOOK >= 1) { int sx = let_succ[i * 6 + (int)(q / Q1)]; if (sx == -1 || sx == -3) continue; } else { if (let_succ[i * 6] == -3) continue; }
        live++; if (vA[i * QN + q] < INF) fin++; }
    printf("states that can occur before a letter: %zu, with a finite value: %zu%c", live, fin, 10);
    if (LOOK >= 1) { printf("  start values by opening queue (letters as h;g):"); int cntf = 0, cnti = 0;
        for (size_t q = 0; q < QN; q++) { if (!qok[q]) continue; int v = vA[(size_t)start * QN + q]; if (v < INF) cntf++; else cnti++;
            if (QN <= 36) { int d[8]; size_t t = q; for (int i = LOOK - 1; i >= 0; i--) { d[i] = (int)(t % 6); t /= 6; } printf(" ["); for (int i = 0; i < LOOK; i++) printf("%d;%d ", d[i] / 3 + 1, d[i] % 3); printf("]=%d", v); } }
        printf("%c  openings with a finite value %d, without %d%c", 10, cntf, cnti, 10); }
    if (LOOK >= 1) {
        std::vector<unsigned char> seen(N * QN, 0); std::vector<size_t> st;
        for (size_t q = 0; q < QN; q++) if (qok[q]) { seen[(size_t)start * QN + q] = 1; st.push_back((size_t)start * QN + q); }
        size_t reach = 0, reachfin = 0, reachA = 0; size_t example = (size_t)-1;
        while (!st.empty()) {
            size_t x = st.back(); st.pop_back(); size_t i = x / QN, q = x % QN; reach++;
            // player: moves and drops keep the queue
            for (int sx : mv_succ[i]) { size_t y = (size_t)sx * QN + q; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }
            for (int sx : dr_succ[i]) { size_t y = (size_t)sx * QN + q; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }
            // the next letter enters (if this is a place to stop)
            int l1 = (int)(q / Q1); size_t rest = q % Q1; int last = (int)(q % 6); int sx = let_succ[i * 6 + l1];
            if (sx == -3) continue;
            reachA++; if (vA[x] < INF) { reachfin++; if (example == (size_t)-1) example = x; }
            if (sx < 0) continue;
            for (int l3 = 0; l3 < 6; l3++) { if (!tightq(last, l3)) continue;
                if (BLOCKFREE && LOOK >= 2) { int pl = (int)((q / 6) % 6); if (last % 3 == 0 && l3 % 3 == 0 && pl / 3 == last / 3 && last / 3 == l3 / 3) continue; }
                size_t y = (size_t)sx * QN + rest * 6 + l3; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }
        }
        printf("pairs that occur in some play from the start: %zu; of them before a letter: %zu, with a finite value: %zu\n", reach, reachA, reachfin);
        if (example != (size_t)-1) { const Cfg &c = cfgs[example / QN]; printf("  example of a safe pair: value %d, window", (int)vA[example]); for (int i = 0; i < c.n; i++) printf(" %c%d", c.ty[i] ? 108 : 82, (int)c.rk[i]); size_t q = example % QN; int d[8]; size_t t = q; for (int i = LOOK - 1; i >= 0; i--) { d[i] = (int)(t % 6); t /= 6; } printf("  queue"); for (int i = 0; i < LOOK; i++) printf(" %d;%d", d[i] / 3 + 1, d[i] % 3); printf("  last h %d\n", c.hprev & 3); }
    }
    if (LOOK == 0 && !WORD.empty() && verbose >= 3 && vA[start] < INF) {
        int nplay = getenv("THIN4_PLAY") ? atoi(getenv("THIN4_PLAY")) : 24; int x = start; int credit = vA[start]; int moves = 0, letters = 0;
        auto show = [&](int id, const char *what) { const Cfg &c = cfgs[id]; printf("%-9s credit %2d  ", what, credit); for (int i = 0; i < c.n; i++) printf(" %c%d", c.ty[i] ? 108 : 82, (int)c.rk[i]); printf("%c", 10); };
        printf("a play with the largest slack (R = right-mover, l = left-mover, number = target rank):%c", 10); show(x, "start");
        while (letters < nplay) {
            // options: stop (kind 0), move (1), drop (2)
            int bestslack = -1000, kind = -1, to = -1;
            for (int sx : dr_succ[x]) { int sl = credit - (int)vP[sx]; if (vP[sx] < INF && sl >= 0 && sl > bestslack) { bestslack = sl; kind = 2; to = sx; } }
            if (let_succ[(size_t)x * 6] != -3 && vA[x] < INF && credit - (int)vA[x] >= 0 && credit - (int)vA[x] > bestslack) { bestslack = credit - (int)vA[x]; kind = 0; }
            for (int sx : mv_succ[x]) { int sl = credit - MCOST - (int)vP[sx]; if (vP[sx] < INF && sl >= 0 && sl > bestslack) { bestslack = sl; kind = 1; to = sx; } }
            if (kind < 0) { printf("no safe option (should not happen)%c", 10); break; }
            if (kind == 2) { x = to; show(x, "drop"); }
            else if (kind == 1) { x = to; credit -= MCOST; moves++; show(x, "move"); }
            else { int l = WORD[cfgs[x].hprev / 8]; int sx = let_succ[(size_t)x * 6 + l]; if (sx < 0) { printf("letter does not fit%c", 10); break; } x = sx; credit = std::min(credit + CR + LAM * (1 - l % 3), CMAX); letters++; char buf[16]; snprintf(buf, sizeof buf, "read %d;%d", l / 3 + 1, l % 3); show(x, buf); }
        }
        printf("letters %d, moves %d%c", letters, moves, 10);
    }
    int worststart = 0; for (size_t q = 0; q < QN; q++) if (qok[q] && vA[(size_t)start * QN + q] > worststart) worststart = vA[(size_t)start * QN + q];
    if (worststart >= INF) printf("RESULT (lookahead %d): no strategy from the start for some opening; configurations with a finite value for some queue: %zu\n", LOOK, fin);
    else printf("RESULT (lookahead %d): the player can go on for ever from the start with credit %d (%d units for each letter, 3 for each move); configurations with a finite value %zu\n", LOOK, worststart, CR, fin);
    return 0;
}
