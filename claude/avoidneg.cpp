// Tight block-free words that contain no universal seam: the avoiding graph and its cycle weights.
//
// Input: seam file (lines "<digits> <LS>", letters (h-1)*3+g in reading order).  Every line is a forbidden factor.
// Nodes: tight block-free words of length L-1 (L = longest factor) without a forbidden factor; edges: one more
// letter, no forbidden factor.  The graph is reduced to the nodes on bi-infinite paths, then split into strongly
// connected components.  Edge weight = gap of the new letter minus 1, so a closed walk of weight 0 is a ring word
// with as many left-movers as right-movers.  For every component the largest and the least cycle mean are
// computed exactly (Howard policy iteration with integer arithmetic).
//
// usage: avoid seamfile [show=0] [letters=012345]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <numeric>
typedef unsigned long long u64; typedef long long ll;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static int ALLOWBLK = 0;
static inline bool block3(int a, int b, int c) { return !ALLOWBLK && b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
static int L; static std::vector<std::unordered_set<u64> > fact;     // by length
static bool allowed[6] = {true, true, true, true, true, true};
static std::vector<std::vector<int> > nodes_w;                       // words of length L-1
static std::unordered_map<u64, int> node_id;
static u64 code_of(const std::vector<int> &w, int from, int len) { u64 c = 0; for (int i = 0; i < len; i++) c = c * 6 + w[from + i]; return c; }
static bool bad_suffix(const std::vector<int> &w) {
    int n = (int)w.size();
    for (int l = 1; l <= n && l <= L; l++) if (!fact[l].empty() && fact[l].count(code_of(w, n - l, l))) return true;
    return false;
}
static void enumerate(std::vector<int> &w) {
    if ((int)w.size() == L - 1) { node_id[code_of(w, 0, L - 1)] = (int)nodes_w.size(); nodes_w.push_back(w); return; }
    for (int c = 0; c < 6; c++) {
        int n = (int)w.size();
        if (!allowed[c]) continue;
        if (n >= 1 && !tightL(w[n - 1], c)) continue;
        if (n >= 2 && block3(w[n - 2], w[n - 1], c)) continue;
        w.push_back(c);
        if (!bad_suffix(w)) enumerate(w);
        w.pop_back();
    }
}
struct Frac { ll num, den; };
static ll gcdll(ll a, ll b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { ll t = a % b; a = b; b = t; } return a; }
static Frac mkf(ll n, ll d) { ll g = gcdll(n, d); if (g == 0) g = 1; Frac f; f.num = n / g; f.den = d / g; return f; }
static int cmpf(const Frac &a, const Frac &b) { ll l = a.num * b.den, r = b.num * a.den; return l < r ? -1 : (l > r ? 1 : 0); }
// Howard: largest cycle mean of a strongly connected graph given by adjacency lists (local indices) and weights
static Frac howard(int n, const std::vector<std::vector<std::pair<int, int> > > &adj, std::vector<int> &pi_out, std::vector<ll> &X_out) {
    std::vector<int> pi(n), piw(n);
    for (int v = 0; v < n; v++) { pi[v] = adj[v][0].first; piw[v] = adj[v][0].second; }
    std::vector<Frac> eta(n); std::vector<ll> X(n); std::vector<int> state(n), onpath;
    for (int iter = 0; iter < 100000; iter++) {
        std::fill(state.begin(), state.end(), 0);   // 0 new, 1 on path, 2 done
        for (int s = 0; s < n; s++) if (state[s] == 0) {
            onpath.clear(); int v = s;
            while (state[v] == 0) { state[v] = 1; onpath.push_back(v); v = pi[v]; }
            int idx = (int)onpath.size();
            if (state[v] == 1) {
                // a new cycle starting at v
                int pos = 0; while (onpath[pos] != v) pos++;
                ll Wc = 0; int Lc = (int)onpath.size() - pos;
                for (int i = pos; i < (int)onpath.size(); i++) Wc += piw[onpath[i]];
                Frac e = mkf(Wc, Lc);
                eta[v] = e; X[v] = 0; state[v] = 2;
                for (int i = (int)onpath.size() - 1; i > pos; i--) { int u = onpath[i]; eta[u] = e; X[u] = (ll)piw[u] * e.den - e.num + X[pi[u]]; state[u] = 2; }
                idx = pos;
            }
            for (int i = idx - 1; i >= 0; i--) { int u = onpath[i]; eta[u] = eta[pi[u]]; X[u] = (ll)piw[u] * eta[u].den - eta[u].num + X[pi[u]]; state[u] = 2; }
        }
        bool changed = false;
        for (int v = 0; v < n; v++) for (auto &e : adj[v]) if (cmpf(eta[e.first], eta[v]) > 0 && cmpf(eta[e.first], eta[pi[v]]) > 0) { pi[v] = e.first; piw[v] = e.second; changed = true; }
        if (!changed) {
            for (int v = 0; v < n; v++) {
                ll best = X[v]; int bu = -1, bw = 0;
                for (auto &e : adj[v]) if (cmpf(eta[e.first], eta[v]) == 0) { ll val = (ll)e.second * eta[v].den - eta[v].num + X[e.first]; if (val > best) { best = val; bu = e.first; bw = e.second; } }
                if (bu >= 0) { pi[v] = bu; piw[v] = bw; changed = true; }
            }
        }
        if (!changed) break;
    }
    Frac best = eta[0]; for (int v = 1; v < n; v++) if (cmpf(eta[v], best) > 0) best = eta[v];
    pi_out = pi; X_out = X;
    return best;
}
// Rings without a universal seam that have MORE right-movers than left-movers (total of gap - 1 equal to -K).
//
// With the potentials X of the largest cycle mean 0 every edge v -> u has reduced weight r = w + X[u] - X[v] <= 0,
// and a closed walk of weight -K has total reduced weight -K.  For K = 1 it is one edge e = (u -> v) with r = -1
// followed by a path from v to u through edges with r = 0.  The ring is read from the origin right after e
// (variants: SHIFT letters later) on the one-lap automaton of Theorem 20 (dump of lapxdfa3, plain lap and the
// leftover gadgets).  The program explores the product (node, runs of the automaton) and reports the rings
// (even sum of h, length = 1 mod 3, at least MINLEN letters) that are not accepted from that origin.
//
// usage: avoidneg seamfile dumpfile ALLOWBLK [mode=0 statistics, 1 check] [MINLEN=13] [maxshow=10] [SHIFT=0]
#include <map>
#include <deque>
struct Dfa { int nd, NC, plain, q0; std::vector<int> par, tr; std::vector<std::vector<unsigned char> > acc; std::map<std::vector<int>, std::vector<std::pair<int, int> > > gad; };
static bool load_dfa(const char *path, Dfa &D) {
    FILE *f = fopen(path, "rb"); if (!f) return false; int hdr[4]; if (fread(hdr, sizeof(int), 4, f) != 4) return false;
    D.nd = hdr[0]; D.NC = hdr[1]; D.plain = hdr[2]; D.q0 = hdr[3]; D.par.resize(D.nd); D.tr.resize((size_t)D.nd * 6);
    for (int x = 0; x < D.nd; x++) { int rec[9]; if (fread(rec, sizeof(int), 9, f) != 9) return false; D.par[x] = rec[0]; for (int l = 0; l < 6; l++) D.tr[(size_t)x * 6 + l] = rec[3 + l]; }
    D.acc.assign(D.NC, std::vector<unsigned char>(D.nd));
    for (int c = 0; c < D.NC; c++) if (fread(D.acc[c].data(), 1, D.nd, f) != (size_t)D.nd) return false;
    int ng; if (fread(&ng, sizeof(int), 1, f) != 1) return false;
    for (int i = 0; i < ng; i++) {
        int k0, pp[8], cnt; if (fread(&k0, sizeof(int), 1, f) != 1 || fread(pp, sizeof(int), 8, f) != 8 || fread(&cnt, sizeof(int), 1, f) != 1) return false;
        std::vector<std::pair<int, int> > v(cnt);
        for (int j = 0; j < cnt; j++) { int rec[2]; if (fread(rec, sizeof(int), 2, f) != 2) return false; v[j] = std::make_pair(rec[0], rec[1]); }
        D.gad[std::vector<int>(pp, pp + k0)] = v;
    }
    fclose(f); return true;
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: avoidneg seamfile dumpfile ALLOWBLK [mode] [MINLEN] [maxshow] [SHIFT]\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); ALLOWBLK = atoi(argv[3]); int mode = argc > 4 ? atoi(argv[4]) : 0; int MINLEN = argc > 5 ? atoi(argv[5]) : 13;
    int maxshow = argc > 6 ? atoi(argv[6]) : 10; int SHIFT = argc > 7 ? atoi(argv[7]) : 0;
    char buf[256]; int ls; L = 0; std::vector<std::string> fs;
    while (fscanf(f, "%255s %d", buf, &ls) == 2) { fs.push_back(buf); if ((int)strlen(buf) > L) L = (int)strlen(buf); }
    fclose(f);
    fact.assign(L + 1, std::unordered_set<u64>());
    for (auto &s : fs) { u64 c = 0; for (char ch : s) c = c * 6 + (ch - 48); fact[s.size()].insert(c); }
    { std::vector<int> w; enumerate(w); }
    int N = (int)nodes_w.size();
    std::vector<std::vector<std::pair<int, int> > > adj(N);       // (target, letter)
    for (int v = 0; v < N; v++) {
        std::vector<int> w = nodes_w[v];
        for (int c = 0; c < 6; c++) {
            if (!tightL(w[L - 2], c)) continue;
            if (L >= 3 && block3(w[L - 3], w[L - 2], c)) continue;
            std::vector<int> x = w; x.push_back(c);
            if (bad_suffix(x)) continue;
            auto it = node_id.find(code_of(x, 1, L - 1)); if (it == node_id.end()) continue;
            adj[v].push_back(std::make_pair(it->second, c));
        }
    }
    std::vector<char> alive(N, 1); bool ch = true;
    while (ch) {
        ch = false; std::vector<int> indeg(N, 0);
        for (int v = 0; v < N; v++) if (alive[v]) for (auto &e : adj[v]) if (alive[e.first]) indeg[e.first]++;
        for (int v = 0; v < N; v++) if (alive[v]) { bool out = false; for (auto &e : adj[v]) if (alive[e.first]) { out = true; break; } if (!out || indeg[v] == 0) { alive[v] = 0; ch = true; } }
    }
    // strongly connected components
    auto scc = [&](const std::vector<std::vector<int> > &g, const std::vector<char> &use, std::vector<int> &comp) {
        int n = (int)g.size(); std::vector<int> index(n, -1), low(n, 0), stk, cs; std::vector<char> onst(n, 0); std::vector<size_t> itp(n, 0); int idx = 0, nc = 0; comp.assign(n, -1);
        for (int s = 0; s < n; s++) if (use[s] && index[s] < 0) {
            cs.push_back(s); index[s] = low[s] = idx++; stk.push_back(s); onst[s] = 1;
            while (!cs.empty()) {
                int v = cs.back();
                if (itp[v] < g[v].size()) { int u = g[v][itp[v]++]; if (!use[u]) continue; if (index[u] < 0) { index[u] = low[u] = idx++; stk.push_back(u); onst[u] = 1; cs.push_back(u); } else if (onst[u]) low[v] = std::min(low[v], index[u]); }
                else { if (low[v] == index[v]) { while (true) { int u = stk.back(); stk.pop_back(); onst[u] = 0; comp[u] = nc; if (u == v) break; } nc++; } cs.pop_back(); if (!cs.empty()) low[cs.back()] = std::min(low[cs.back()], low[v]); }
            }
        }
        return nc;
    };
    std::vector<std::vector<int> > plainadj(N); for (int v = 0; v < N; v++) if (alive[v]) for (auto &e : adj[v]) if (alive[e.first]) plainadj[v].push_back(e.first);
    std::vector<int> comp; int nc = scc(plainadj, alive, comp);
    std::vector<int> csize(nc, 0); for (int v = 0; v < N; v++) if (alive[v]) csize[comp[v]]++;
    int cbig = 0; for (int c = 1; c < nc; c++) if (csize[c] > csize[cbig]) cbig = c;
    int ncyc = 0; for (int c = 0; c < nc; c++) if (csize[c] > 1) ncyc++;
    printf("words without a seam on bi-infinite paths: components with more than one node %d, largest %d nodes\n", ncyc, csize[cbig]);
    std::vector<int> members, g2l(N, -1); for (int v = 0; v < N; v++) if (alive[v] && comp[v] == cbig) { g2l[v] = (int)members.size(); members.push_back(v); }
    int n = (int)members.size();
    std::vector<std::vector<std::pair<int, int> > > la(n);        // (local target, weight) for Howard
    std::vector<std::vector<std::pair<int, int> > > ll2(n);       // (local target, letter)
    for (int i = 0; i < n; i++) for (auto &e : adj[members[i]]) if (g2l[e.first] >= 0) { la[i].push_back(std::make_pair(g2l[e.first], e.second % 3 - 1)); ll2[i].push_back(std::make_pair(g2l[e.first], e.second)); }
    std::vector<int> pi; std::vector<ll> X; Frac mx = howard(n, la, pi, X);
    printf("largest cycle mean %lld/%lld\n", mx.num, mx.den);
    if (mx.num != 0 || mx.den != 1) { printf("unexpected mean\n"); return 1; }
    long long cnt[4] = {0, 0, 0, 0};
    std::vector<std::vector<std::pair<int, int> > > zadj(n), zrev(n);  // edges of reduced weight 0: (target, letter)
    struct NE { int u, v, letter, r; }; std::vector<NE> neg;
    for (int i = 0; i < n; i++) for (auto &e : ll2[i]) { ll r = (e.second % 3 - 1) + X[e.first] - X[i]; if (r > 0) { printf("certificate violated\n"); return 1; }
        if (r == 0) { cnt[0]++; zadj[i].push_back(e); zrev[e.first].push_back(std::make_pair(i, e.second)); } else if (r == -1) { cnt[1]++; neg.push_back({i, e.first, e.second, -1}); } else if (r == -2) { cnt[2]++; neg.push_back({i, e.first, e.second, -2}); } else cnt[3]++; }
    printf("edges of reduced weight 0: %lld, -1: %lld, -2: %lld, below: %lld\n", cnt[0], cnt[1], cnt[2], cnt[3]);
    // edges e = (u -> v) of reduced weight -1 with a path v ~> u through edges of reduced weight 0
    std::vector<std::vector<int> > g1(n); for (int i = 0; i < n; i++) for (auto &e : zadj[i]) g1[i].push_back(e.first);
    for (auto &e : neg) if (e.r == -1) g1[e.u].push_back(e.v);
    std::vector<char> useall(n, 1); std::vector<int> c1; scc(g1, useall, c1);
    std::vector<NE> cand; for (auto &e : neg) if (e.r == -1 && c1[e.u] == c1[e.v]) cand.push_back(e);
    printf("edges of reduced weight -1 inside a component of (0 and -1 edges): %zu\n", cand.size());
    std::vector<int> stampf(n, 0), stampb(n, 0); int stamp = 0; std::vector<int> qu;
    Dfa D; if (mode == 1) { if (!load_dfa(argv[2], D)) { printf("cannot read the dump\n"); return 1; } printf("automaton: %d states, %d classes, %zu gadget prefixes\n", D.nd, D.NC, D.gad.size()); }
    long long nfam = 0, nfail_fam = 0, shown = 0, rings_checked = 0, rings_failed = 0; size_t maxprod = 0;
    for (auto &e : cand) {
        // F = forward(v) and backward(u) in the zero graph
        stamp++; qu.clear(); qu.push_back(e.v); stampf[e.v] = stamp;
        for (size_t h = 0; h < qu.size(); h++) for (auto &z : zadj[qu[h]]) if (stampf[z.first] != stamp) { stampf[z.first] = stamp; qu.push_back(z.first); }
        if (stampf[e.u] != stamp) continue;
        qu.clear(); qu.push_back(e.u); stampb[e.u] = stamp;
        for (size_t h = 0; h < qu.size(); h++) for (auto &z : zrev[qu[h]]) if (stampb[z.first] != stamp && stampf[z.first] == stamp) { stampb[z.first] = stamp; qu.push_back(z.first); }
        nfam++;
        if (mode == 0) { if (nfam <= maxshow) { printf("  family %lld: %zu nodes on the zero paths; closing letter %d;%d; node after it: ", nfam, qu.size(), e.letter / 3 + 1, e.letter % 3); for (int x : nodes_w[members[e.v]]) printf("%d;%d ", x / 3 + 1, x % 3); printf("\n"); } continue; }
        // ring word = (zero path from v to u) then the letter of e.  It is read from every origin s = 0 .. SHIFT
        // letters after e (the first s letters of the path are then read at the end); accepted if one origin accepts.
        // product state: node, length class, exact position while small, parity of sum h, first letters, runs per origin
        const int SM = SHIFT, PCAP = SHIFT + 9;
        struct PS { int node, len, pos, par; std::vector<int> pre; std::vector<std::vector<std::pair<int, int> > > runs; int parent, letter; };
        std::vector<PS> ps; std::map<std::vector<int>, int> seen; std::deque<int> dq;
        auto keyof = [&](const PS &s) { std::vector<int> k; k.push_back(s.node); k.push_back(s.len); k.push_back(s.pos); k.push_back(s.par); k.push_back(-7); for (int x : s.pre) k.push_back(x);
            for (auto &rs : s.runs) { k.push_back(-7); for (auto &r : rs) { k.push_back(r.first); k.push_back(r.second); } } return k; };
        auto advance = [&](std::vector<std::pair<int, int> > &runs, int c) {
            std::vector<std::pair<int, int> > nr;
            for (auto &r : runs) { int q = D.tr[(size_t)r.first * 6 + c]; if (q >= 0) nr.push_back(std::make_pair(q, r.second)); }
            runs.swap(nr);
        };
        auto feed = [&](PS &s, int c) {
            int pos = s.pos;                                  // exact while below PCAP
            if (pos < SM + 8) s.pre.push_back(c);
            for (int sh = 0; sh <= SM; sh++) {
                if (pos < sh) continue;
                advance(s.runs[sh], c);
                int k = pos - sh;
                if (pos < PCAP && k < 8) { std::vector<int> key(s.pre.begin() + sh, s.pre.end()); auto it = D.gad.find(key); if (it != D.gad.end()) for (auto &g : it->second) s.runs[sh].push_back(g); }
                std::sort(s.runs[sh].begin(), s.runs[sh].end()); s.runs[sh].erase(std::unique(s.runs[sh].begin(), s.runs[sh].end()), s.runs[sh].end());
            }
            if (pos + 1 == SM + 8) s.pre.resize(SM);
            s.par ^= ((c / 3 + 1) & 1);
            s.len = s.len < 13 ? s.len + 1 : 13 + ((s.len - 13 + 1) % 3);
            if (s.pos < PCAP) s.pos++;
        };
        PS s0; s0.node = e.v; s0.len = 0; s0.pos = 0; s0.par = 0; s0.runs.assign(SM + 1, std::vector<std::pair<int, int> >());
        for (int sh = 0; sh <= SM; sh++) s0.runs[sh].push_back(std::make_pair(D.q0, D.plain));
        s0.parent = -1; s0.letter = -1;
        ps.push_back(s0); seen[keyof(s0)] = 0; dq.push_back(0); bool famfail = false;
        while (!dq.empty()) {
            int id = dq.front(); dq.pop_front();
            if (ps[id].node == e.u && ps[id].len + 1 >= MINLEN && ps[id].pos + 1 >= PCAP) {
                PS t = ps[id]; feed(t, e.letter);
                if (t.len % 3 == 1 && t.par == 0) {
                    rings_checked++;
                    bool ok = false;
                    for (int sh = 0; sh <= SM && !ok; sh++) { std::vector<std::pair<int, int> > rr = t.runs[sh]; for (int i = 0; i < sh; i++) advance(rr, t.pre[i]);
                        for (auto &r : rr) if (D.par[r.first] == 0 && D.acc[r.second][r.first]) { ok = true; break; } }
                    if (!ok) { rings_failed++; famfail = true;
                        if (shown < maxshow) { shown++; std::vector<int> wd; wd.push_back(e.letter); int x = id; while (ps[x].parent >= 0) { wd.push_back(ps[x].letter); x = ps[x].parent; } std::reverse(wd.begin(), wd.end());
                            printf("  not accepted from these origins (%zu letters):", wd.size()); for (int c : wd) printf(" %d;%d", c / 3 + 1, c % 3); printf("\n"); } }
                }
            }
            for (auto &z : zadj[ps[id].node]) { if (stampb[z.first] != stamp) continue;
                PS t = ps[id]; feed(t, z.second); t.node = z.first; t.parent = id; t.letter = z.second;
                std::vector<int> k = keyof(t); if (seen.count(k)) continue; seen[k] = (int)ps.size(); ps.push_back(t); dq.push_back((int)ps.size() - 1);
                if (ps.size() > 3000000) { printf("product too large\n"); return 2; } }
        }
        if (ps.size() > maxprod) maxprod = ps.size();
        if (famfail) nfail_fam++;
    }
    if (mode == 0) printf("families (one edge of reduced weight -1, zero path back): %lld\n", nfam);
    else printf("families %lld, with a ring that is not accepted from any origin 0..%d letters after the closing edge: %lld; product states at most %zu; ring classes checked %lld, failed %lld\n", nfam, SHIFT, nfail_fam, maxprod, rings_checked, rings_failed);
    return 0;
}
