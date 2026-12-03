// segauto: the line of the retyped lap route (Lemma 23, flat context), read in SEGMENTS between clean points.
//
// A clean point is a moment when everything read so far is sorted; then exactly the k = 4 - h left-movers passed by
// the right-mover read last are still of interest (h = its need).  A segment is a word u read from a clean point to
// the next clean point; its cost M(k, u) is the least number of monotone moves that sort the line "tokens of u, then
// k left-movers" (exact, by search, no bound on the window).  Energy: 4 for each letter, 3 for each move; the energy
// at a clean point may not be negative (inside a segment all moves can be postponed to its end, so nothing more is
// needed).  The player knows the whole word.  State after a prefix: for every clean point at distance j < K from
// the end, the largest energy there.  A new state is not explored when a kept state with the same last K letters
// lies below it.  The search is over all tight block-free words.
//
// Line of the flat context (thin12.cpp): start = block of three left-movers with energy 4, first letter (1;0),
// then any word, and at the end the closing letters late(1;1), std(0;1), lam(0;0), std(1;0); the last ordinary
// letter must be (1;1) and the ordinary letters after the first must carry 2 left-movers mod 3.  Closing test at a
// state: some clean point at distance j has energy E with E + 4 (j + 4) - 3 M(k, tail + closing) >= 0.
//
// usage: segauto K [CAP=30] [BLOCKFREE=1] [maxstates=20000000] [CLOSE=1] [verbose=1]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <map>
#include <omp.h>
typedef unsigned long long u64;
static int TT = 4, BLOCKFREE = 1, CAP = 30, K = 6;
struct Line { int m; int rk[48]; };
// letters: kind 0 std, 1 late, 2 lam; (h, g, ov)
struct Let { int kind, h, g, ov; };
static bool build_line(int k, const std::vector<Let> &word, Line &ln) {
    std::vector<double> key; std::vector<int> ty;
    for (int i = 0; i < k; i++) { key.push_back(1000.0 + i); ty.push_back(1); }
    double lo = 0.0;
    for (size_t j = 0; j < word.size(); j++) {
        int h = word[j].h, g = word[j].g, code = TT - h;
        std::vector<double> ex; for (size_t i = 0; i < key.size(); i++) if (ty[i]) ex.push_back(key[i]);
        std::sort(ex.begin(), ex.end()); lo -= 100.0;
        std::vector<double> own;
        if (word[j].kind == 1) { if (ex.empty()) return false; double base = ex[0]; double nx = base + 1.0; for (double x : key) if (x > base && x < nx) nx = x; for (int i = 0; i < g; i++) own.push_back(base + (nx - base) * (i + 1) / (g + 1.0)); }
        else for (int i = 0; i < g; i++) own.push_back(lo + i);
        std::vector<double> lk = own; for (double x : ex) lk.push_back(x); std::sort(lk.begin(), lk.end());
        if (code > (int)lk.size()) return false;
        double rkey;
        if (code == 0) rkey = lo - 1.0;
        else { double a = lk[code - 1]; double b = 1e18; for (double x : key) if (x > a && x < b) b = x; for (double x : own) if (x > a && x < b) b = x; rkey = (b > 1e17) ? a + 0.5 : (a + b) / 2.0; }
        if (word[j].kind == 2) { std::vector<double> rs; for (size_t i = 0; i < key.size(); i++) if (!ty[i] && key[i] > rkey) rs.push_back(key[i]); std::sort(rs.begin(), rs.end()); if ((int)rs.size() < word[j].ov) return false;
            double t = rs[word[j].ov - 1]; double b = 1e18; for (double x : key) if (x > t && x < b) b = x; for (double x : own) if (x > t && x < b) b = x; rkey = (b > 1e17) ? t + 0.5 : (t + b) / 2.0; }
        std::vector<double> nk; std::vector<int> nt; nk.push_back(rkey); nt.push_back(0);
        for (int i = 0; i < g; i++) { nk.push_back(own[i]); nt.push_back(1); }
        for (size_t i = 0; i < key.size(); i++) { nk.push_back(key[i]); nt.push_back(ty[i]); }
        key.swap(nk); ty.swap(nt);
    }
    ln.m = (int)key.size(); if (ln.m > 48) return false;
    for (int i = 0; i < ln.m; i++) { int r = 0; for (int j = 0; j < ln.m; j++) if (key[j] < key[i]) r++; ln.rk[i] = r; }
    return true;
}
struct Solver {
    int m; std::unordered_map<std::string, int> failed; long long nodes, maxnodes; bool limit;
    static int inversions(const int *a, int m) { int inv = 0; for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (a[i] > a[j]) inv++; return inv; }
    bool dfs(int *a, int inv, int rem) {
        if (inv == 0) return true;
        int need = (inv + 2) / 3; if ((need ^ inv) & 1) need++;
        if (need > rem) return false;
        if (++nodes > maxnodes) { limit = true; return false; }
        std::string key; key.resize(m); for (int i = 0; i < m; i++) key[i] = (char)a[i];
        auto it = failed.find(key); if (it != failed.end() && it->second >= rem) return false;
        for (int pass = 0; pass < 2; pass++) {
            int want = pass == 0 ? -3 : -1;
            if (pass == 1 && (inv - 1 + 2) / 3 > rem - 1) break;
            for (int p = 0; p + 3 < m; p++) {
                { int dl = 0; for (int i = 1; i <= 3; i++) dl += (a[p + i] < a[p]) ? -1 : 1;
                  if (dl == want) { int t = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = t;
                      if (dfs(a, inv + dl, rem - 1)) return true;
                      t = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = t; if (limit) return false; } }
                { int dl = 0; for (int i = 0; i <= 2; i++) dl += (a[p + i] > a[p + 3]) ? -1 : 1;
                  if (dl == want) { int t = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = t;
                      if (dfs(a, inv + dl, rem - 1)) return true;
                      t = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = t; if (limit) return false; } }
            }
        }
        failed[key] = rem;
        return false;
    }
    // least number of moves up to tmax; -1 none; -2 node limit
    int solve(const Line &ln, int tmax, long long mx) {
        m = ln.m; int a[48]; memcpy(a, ln.rk, sizeof(int) * m); int inv = inversions(a, m);
        if (inv == 0) return 0;
        int t0 = (inv + 2) / 3; if ((t0 ^ inv) & 1) t0++;
        failed.clear(); nodes = 0; maxnodes = mx; limit = false;
        for (int T = t0; T <= tmax; T += 2) { if (dfs(a, inv, T)) return T; if (limit) return -2; }
        return -1;
    }
};
static bool tight(int hp, int flag, int l) {
    int h = l / 3 + 1, g = l % 3;
    if (hp && !(g <= hp && hp <= g + h)) return false;
    if (BLOCKFREE && flag && g == 0 && hp == h) return false;
    return true;
}
// memo of segment costs: key = k, closing flag, letters
static std::unordered_map<std::string, int> memo; static long long oracle_calls = 0, oracle_limits = 0;
static int seg_cost(int k, const std::vector<int> &tail, bool closing, Solver &S) {
    std::string key; key.push_back((char)('0' + k)); key.push_back(closing ? 'c' : 'n'); for (int l : tail) key.push_back((char)('0' + l));
    int res; bool have = false;
    #pragma omp critical(memo)
    { auto it = memo.find(key); if (it != memo.end()) { res = it->second; have = true; } }
    if (have) return res;
    std::vector<Let> w; for (int l : tail) w.push_back({0, l / 3 + 1, l % 3, 0});
    if (closing) { w.push_back({1, 1, 1, 0}); w.push_back({0, 0, 1, 0}); w.push_back({2, 0, 0, 1}); w.push_back({0, 1, 0, 0}); }
    Line ln; int M;
    if (!build_line(k, w, ln)) M = -1;
    else { int tmax = (4 * (int)w.size() + CAP) / 3; M = S.solve(ln, tmax, 300000000LL); }
    #pragma omp critical(memo)
    { memo[key] = M; oracle_calls++; if (M == -2) oracle_limits++; }
    return M;
}
struct Entry { unsigned char j, k, hp, flag; signed char E; };
struct State { std::vector<Entry> ent; std::vector<unsigned char> last; unsigned char hp, flag, tag; signed char lastlet; int parent; signed char pl; int depth; };
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: segauto K [CAP=30] [BLOCKFREE=1] [maxstates=20000000] [CLOSE=1] [verbose=1]%c", 10); return 1; }
    K = atoi(argv[1]); if (argc > 2) CAP = atoi(argv[2]); if (argc > 3) BLOCKFREE = atoi(argv[3]); size_t maxstates = argc > 4 ? (size_t)atoll(argv[4]) : 20000000; int CLOSE = argc > 5 ? atoi(argv[5]) : 1; int verbose = argc > 6 ? atoi(argv[6]) : 1;
    int NT = omp_get_max_threads(); std::vector<Solver> solvers(NT);
    printf("segauto K=%d CAP=%d BLOCKFREE=%d CLOSE=%d threads %d%c", K, CAP, BLOCKFREE, CLOSE, NT, 10); fflush(stdout);
    std::vector<State> states; std::unordered_multimap<std::string, int> index;      // key: last letters + context + tag + last letter
    auto keyof = [&](const State &s) { std::string k; for (unsigned char c : s.last) k.push_back((char)('0' + c)); k.push_back('|'); k.push_back((char)('0' + s.hp)); k.push_back((char)('0' + s.flag)); k.push_back((char)('0' + s.tag)); return k; };
    auto wordof = [&](int id) { std::string w; while (states[id].parent >= 0) { char b[8]; snprintf(b, sizeof b, "%d;%d ", states[id].pl / 3 + 1, states[id].pl % 3); w = std::string(b) + w; id = states[id].parent; } return w; };
    // root: the block, energy 4; the first letter must be (1;0)
    { State r; r.ent.push_back({0, 3, 0, 0, 4}); r.hp = 0; r.flag = 0; r.tag = 0; r.lastlet = -1; r.parent = -1; r.pl = -1; r.depth = 0; states.push_back(r); index.insert(std::make_pair(keyof(r), 0)); }
    long long emptyAt = -1, closefailAt = -1; size_t pruned = 0, ctests = 0, cfails = 0; int maxdepth = 0, minbest = 1000;
    for (size_t head = 0; head < states.size(); ) {
        if (states.size() > maxstates) { printf("stopped: more than %zu states%c", maxstates, 10); break; }
        size_t hi = std::min(states.size(), head + 256);
        struct Out { std::vector<State> succ; int emptyl; int cres; };
        std::vector<Out> outs(hi - head);
        #pragma omp parallel for schedule(dynamic, 1)
        for (long long ii = (long long)head; ii < (long long)hi; ii++) {
            Solver &S = solvers[omp_get_thread_num()]; const State cur = states[ii]; Out &o = outs[ii - head]; o.emptyl = -1; o.cres = 0;
            // closing test: last ordinary letter (1;1), tag 2
            if (CLOSE && cur.lastlet == 1 && cur.tag == 2) {
                bool ok = false;
                for (const Entry &e : cur.ent) { std::vector<int> tail; for (int t = (int)e.j - 1; t >= 0; t--) tail.push_back(cur.last[cur.last.size() - 1 - t]);
                    int M = seg_cost(e.k, tail, true, S); if (M >= 0 && (int)e.E + 4 * ((int)e.j + 4) - 3 * M >= 0) { ok = true; break; } }
                o.cres = ok ? 1 : 2;
            }
            for (int l = 0; l < 6; l++) {
                if (cur.depth == 0) { if (l != 0) continue; }
                else if (!tight(cur.hp, cur.flag, l)) continue;
                int h = l / 3 + 1, g = l % 3;
                State nx; nx.hp = (unsigned char)h; nx.flag = (unsigned char)((cur.hp && g == 0 && cur.hp == h) ? 1 : 0); nx.tag = (unsigned char)(cur.depth == 0 ? 0 : (cur.tag + g) % 3); nx.lastlet = (signed char)l; nx.parent = (int)ii; nx.pl = (signed char)l; nx.depth = cur.depth + 1;
                nx.last = cur.last; nx.last.push_back((unsigned char)l); if ((int)nx.last.size() > K) nx.last.erase(nx.last.begin());
                int bestE = -1;
                for (const Entry &e : cur.ent) {
                    std::vector<int> tail; for (int t = (int)e.j - 1; t >= 0; t--) tail.push_back(cur.last[cur.last.size() - 1 - t]); tail.push_back(l);
                    int M = seg_cost(e.k, tail, false, S);
                    if (M >= 0) { int E2 = (int)e.E + 4 * (int)tail.size() - 3 * M; if (E2 > CAP) E2 = CAP; if (E2 >= 0 && E2 > bestE) bestE = E2; }
                    if ((int)e.j + 1 < K) nx.ent.push_back({(unsigned char)(e.j + 1), e.k, e.hp, e.flag, e.E});
                }
                if (bestE >= 0) nx.ent.push_back({0, (unsigned char)(TT - h), nx.hp, nx.flag, (signed char)bestE});
                if (nx.ent.empty()) { if (o.emptyl < 0) o.emptyl = l; continue; }
                std::sort(nx.ent.begin(), nx.ent.end(), [](const Entry &x, const Entry &y) { return x.j < y.j; });
                o.succ.push_back(nx);
            }
        }
        for (size_t ii = head; ii < hi; ii++) {
            Out &o = outs[ii - head];
            if (o.cres) { ctests++; if (o.cres == 2) { cfails++; if (closefailAt < 0) { closefailAt = (long long)ii; printf("CLOSING FAILS after the word: %s%c", wordof((int)ii).c_str(), 10); fflush(stdout); } } }
            if (o.emptyl >= 0 && emptyAt < 0) { emptyAt = (long long)ii; printf("EMPTY after the word: %s%d;%d%c", wordof((int)ii).c_str(), o.emptyl / 3 + 1, o.emptyl % 3, 10); fflush(stdout); }
            for (State &nx : o.succ) {
                std::string k = keyof(nx); bool dom = false; auto rg = index.equal_range(k);
                for (auto it = rg.first; it != rg.second && !dom; ++it) { const State &f = states[it->second]; if (f.lastlet != nx.lastlet) continue; bool ok = true;
                    for (const Entry &e : f.ent) { bool found = false; for (const Entry &e2 : nx.ent) if (e2.j == e.j && e2.k == e.k && e2.hp == e.hp && e2.flag == e.flag && e2.E >= e.E) { found = true; break; } if (!found) { ok = false; break; } }
                    if (ok) dom = true; }
                if (dom) { pruned++; continue; }
                int be = -1; for (const Entry &e : nx.ent) if (e.E > be) be = e.E; if (be < minbest) minbest = be;
                if (nx.depth > maxdepth) maxdepth = nx.depth;
                index.insert(std::make_pair(k, (int)states.size())); states.push_back(nx);
            }
        }
        head = hi;
        if (verbose && (head % 20480 == 0 || head == states.size())) { printf("  explored %zu, states %zu, pruned %zu, depth %d, least best energy %d, segment costs computed %lld (node limits %lld), closing tests %zu failed %zu%c", head, states.size(), pruned, maxdepth, minbest, oracle_calls, oracle_limits, ctests, cfails, 10); fflush(stdout); }
    }
    printf("states %zu, pruned %zu, largest depth %d, least best energy %d, segment costs computed %lld (node limits %lld)%c", states.size(), pruned, maxdepth, minbest, oracle_calls, oracle_limits, 10);
    printf("closing tests %zu, failed %zu%c", ctests, cfails, 10);
    if (emptyAt < 0 && cfails == 0 && oracle_limits == 0 && states.size() <= maxstates) printf("RESULT: closed. Every word can be read in segments of at most %d letters, and every closing test holds%c", K, 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read in segments of at most %d letters%c", K, 10);
    else if (cfails) printf("RESULT: some closing test fails%c", 10);
    else printf("RESULT: not conclusive%c", 10);
    return 0;
}
