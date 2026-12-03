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
// (thin7: antichain subset construction with credit, built by mk_thin7.py)
// usage: thin7 CR CMAX WMAX [T=4] [verbose=0] [word or -] [LAM=0] [BLOCKFREE=1] [C0=CMAX] [maxF=2000000] [FLOOR=0]
// FLOOR: a function also counts as failed if its best credit is below FLOOR (after the first 6 letters)
// old usage line of thin4: CR CMAX WMAX [T=4] [verbose=0] [periodic word of letters (h-1)*3+g, or -] [LAM=0] [BLOCKFREE=1] [LOOK=0] [ADV=0]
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
    int C0 = argc > 9 ? atoi(argv[9]) : CMAX; size_t maxF = argc > 10 ? (size_t)atoll(argv[10]) : 2000000; int FLOOR = argc > 11 ? atoi(argv[11]) : 0;
    std::vector<int> wt(N); std::vector<char> stop(N);
    for (size_t i = 0; i < N; i++) { const Cfg &c = cfgs[i]; int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = c.n * 200 + inv; stop[i] = (let_succ[i * 6] != -3); }
    typedef std::vector<std::pair<int, signed char> > Fn;      // generators, sorted by configuration id
    std::vector<signed char> val(N, -1); std::vector<char> der(N, 0); std::vector<int> touched;
    std::vector<std::vector<int> > bucket(17 * 200 + 2);
    // closure of the images of the generators under a letter (l = -1: no letter, just the closure); leaves val[] filled
    // for the touched configurations; gens = generators of the result; returns the best credit at a stopping place
    // closure under moves (cost 3) and forced drops of the values in val[] of the touched configurations
    auto closure = [&](int maxw) {
        for (int w = maxw; w >= 0; w--) {
            std::vector<int> &bk = bucket[w]; if (bk.empty()) continue;
            for (size_t t2 = 0; t2 < bk.size(); t2++) { int c = bk[t2]; int v = val[c]; char from = (stop[c] || der[c]) ? 1 : 0;
                for (int sx : dr_succ[c]) { if (val[sx] < 0) { touched.push_back(sx); bucket[wt[sx]].push_back(sx); }
                    if (v > val[sx]) { val[sx] = (signed char)v; der[sx] = from; } else if (v == val[sx] && from) der[sx] = 1; }
                if (v >= 3) for (int sx : mv_succ[c]) { if (val[sx] < 0) { touched.push_back(sx); bucket[wt[sx]].push_back(sx); }
                    if (v - 3 > val[sx]) { val[sx] = (signed char)(v - 3); der[sx] = from; } else if (v - 3 == val[sx] && from) der[sx] = 1; } }
            bk.clear();
        }
    };
    std::vector<std::pair<int, signed char> > fullset;
    // step: the full function is rebuilt from its generators, the letter is applied to every stopping configuration,
    // and the result is closed again.  Leaves val[] filled; gens = generators of the result; returns the best credit.
    auto step = [&](const Fn &F, int l, Fn &gens) {
        gens.clear(); touched.clear(); int maxw = -1;
        for (auto &e : F) { int c1 = e.first; if (val[c1] < 0) { touched.push_back(c1); bucket[wt[c1]].push_back(c1); if (wt[c1] > maxw) maxw = wt[c1]; } if (e.second > val[c1]) val[c1] = e.second; }
        closure(maxw);
        fullset.clear(); for (int c : touched) { if (stop[c]) fullset.push_back(std::make_pair(c, val[c])); val[c] = -1; der[c] = 0; }
        touched.clear(); maxw = -1;
        int cr = CR + LAM * (1 - l % 3);
        for (auto &e : fullset) { int c1 = let_succ[(size_t)e.first * 6 + l]; if (c1 < 0) continue; int v = std::min((int)e.second + cr, CMAX);
            if (val[c1] < 0) { touched.push_back(c1); bucket[wt[c1]].push_back(c1); if (wt[c1] > maxw) maxw = wt[c1]; }
            if (v > val[c1]) val[c1] = (signed char)v; }
        closure(maxw);
        int best = -1;
        for (int c : touched) if (stop[c]) { if (val[c] > best) best = val[c]; if (!der[c]) gens.push_back(std::make_pair(c, val[c])); }
        std::sort(gens.begin(), gens.end());
        return best;
    };
    auto clear_val = [&]() { for (int c : touched) { val[c] = -1; der[c] = 0; } };
    std::vector<Fn> Fs; std::vector<int> parent, pletter, depth;
    std::unordered_multimap<long long, int> anchor;       // (anchor configuration) -> kept function; the anchor is the generator with the largest credit
    auto anchor_of = [&](const Fn &F) { int bi = 0; for (size_t i = 1; i < F.size(); i++) if (F[i].second > F[bi].second) bi = (int)i; return (long long)F[bi].first; };
    auto word_of = [&](int k) { std::string w; while (parent[k] >= 0) { char tmp[8]; snprintf(tmp, sizeof tmp, "%d;%d ", pletter[k] / 3 + 1, pletter[k] % 3); w = std::string(tmp) + w; k = parent[k]; } return w; };
    Fn F0; F0.push_back(std::make_pair(start, (signed char)C0)); Fs.push_back(F0); parent.push_back(-1); pletter.push_back(-1); depth.push_back(0); anchor.insert(std::make_pair(anchor_of(F0), 0));
    size_t emptyAt = (size_t)-1, lowAt = (size_t)-1; size_t maxgens = 1, maxfull = 1; unsigned long long totgens = 1; int mincredit = C0; size_t pruned = 0, tested = 0;
    for (size_t head = 0; head < Fs.size(); head++) {
        if (Fs.size() > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        Fn Fcur = Fs[head];
        int hp = cfgs[Fcur[0].first].hprev & 3; int flag = cfgs[Fcur[0].first].hprev & 4;
        for (int l = 0; l < 6; l++) {
            int h = l / 3 + 1, g = l % 3;
            if (hp && !(g <= hp && hp <= g + h)) continue;
            if (BLOCKFREE && flag && g == 0 && hp == h) continue;
            if (!WORD.empty() && WORD[cfgs[Fcur[0].first].hprev / 8] != l) continue;
            Fn G; int best = step(Fcur, l, G); tested++;
            if (touched.size() > maxfull) maxfull = touched.size();
            if (best < 0) { clear_val(); if (emptyAt == (size_t)-1) { emptyAt = head; printf("EMPTY after the word: %s%d;%d%c", word_of((int)head).c_str(), h, g, 10); fflush(stdout); } continue; }
            if (best < mincredit) mincredit = best;
            if (best < FLOOR && depth[head] + 1 >= 6 && lowAt == (size_t)-1) { lowAt = head; printf("best credit %d below the floor after the word: %s%d;%d%c", best, word_of((int)head).c_str(), h, g, 10); fflush(stdout); }
            // is some kept function below G?  candidates: kept functions whose anchor is a stopping configuration of G
            bool dom = false;
            for (int c : touched) { if (!stop[c] || dom) continue; auto rg = anchor.equal_range((long long)c);
                for (auto it = rg.first; it != rg.second && !dom; ++it) { const Fn &F = Fs[it->second]; bool ok = true;
                    for (auto &e : F) if (val[e.first] < e.second) { ok = false; break; }
                    if (ok) dom = true; } }
            clear_val();
            if (dom) { pruned++; continue; }
            if (G.size() > maxgens) maxgens = G.size(); totgens += G.size();
            anchor.insert(std::make_pair(anchor_of(G), (int)Fs.size())); Fs.push_back(G); parent.push_back((int)head); pletter.push_back(l); depth.push_back(depth[head] + 1);
        }
        if (verbose && head % 2000 == 0) { printf("  explored %zu, kept %zu, pruned %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, depth %d%c", head, Fs.size(), pruned, maxgens, (double)totgens / Fs.size(), maxfull, mincredit, depth[head], 10); fflush(stdout); }
    }
    printf("functions kept %zu, steps %zu, pruned %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, largest depth %d%c", Fs.size(), tested, pruned, maxgens, (double)totgens / Fs.size(), maxfull, mincredit, depth.empty() ? 0 : depth.back(), 10);
    if (emptyAt == (size_t)-1 && lowAt == (size_t)-1 && Fs.size() <= maxF) printf("RESULT: closed. Every word can be read with %d units for each letter (start credit %d, cap %d, window %d, floor %d)%c", CR, C0, CMAX, WMAX, FLOOR, 10);
    else if (emptyAt != (size_t)-1) printf("RESULT: some word cannot be read%c", 10);
    else if (lowAt != (size_t)-1) printf("RESULT: the credit falls below the floor for some word%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    return 0;
}
