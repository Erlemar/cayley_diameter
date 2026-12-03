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
// Rings without a universal seam that have TWO more right-movers than left-movers (total of gap - 1 equal to -2).
//
// With the potentials X of the largest cycle mean 0 every edge has reduced weight r <= 0 and a closed walk of
// weight -2 has total reduced weight -2: either one edge with r = -2 and a path of zero edges back (type A), or
// two edges with r = -1 joined by two paths of zero edges (type B).  The ring is cut after a closing edge e1 and
// read from the origins 0 .. SHIFT letters after it on the one-lap automaton of Theorem 20 (plain lap and the
// leftover gadgets).  Every ring of type B appears twice, once for each of its two edges as the closing edge.
// The program explores the product (node, stage, runs of the automaton) and reports the ring classes (even sum
// of h, length = 2 mod 3, at least MINLEN letters) that are not accepted from these origins.
//
// K = 1 (one more right-mover): closing edge of reduced weight -1 and a zero path; lengths = 1 mod 3.
// Rings shorter than SHIFT + 9 letters are kept letter by letter (every such ring that fails is listed).
// usage: avoidneg2 seamfile dumpfile ALLOWBLK [MINLEN=14] [maxshow=10] [SHIFT=10] [failfile] [K=2]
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
    if (argc < 4) { fprintf(stderr, "usage: avoidneg2 seamfile dumpfile ALLOWBLK [MINLEN] [maxshow] [SHIFT] [failfile]\n"); return 1; }
    FILE *f = fopen(argv[1], "r"); ALLOWBLK = atoi(argv[3]); int MINLEN = argc > 4 ? atoi(argv[4]) : 14;
    int maxshow = argc > 5 ? atoi(argv[5]) : 10; int SHIFT = argc > 6 ? atoi(argv[6]) : 10; FILE *ff = (argc > 7 && strcmp(argv[7], "-") != 0) ? fopen(argv[7], "w") : nullptr; int K = argc > 8 ? atoi(argv[8]) : 2;
    char buf[256]; int ls; L = 0; std::vector<std::string> fs;
    while (fscanf(f, "%255s %d", buf, &ls) == 2) { fs.push_back(buf); if ((int)strlen(buf) > L) L = (int)strlen(buf); }
    fclose(f);
    fact.assign(L + 1, std::unordered_set<u64>());
    for (auto &s : fs) { u64 c = 0; for (char ch : s) c = c * 6 + (ch - 48); fact[s.size()].insert(c); }
    { std::vector<int> w; enumerate(w); }
    int N = (int)nodes_w.size();
    std::vector<std::vector<std::pair<int, int> > > adj(N);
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
    std::vector<int> members, g2l(N, -1); for (int v = 0; v < N; v++) if (alive[v] && comp[v] == cbig) { g2l[v] = (int)members.size(); members.push_back(v); }
    int n = (int)members.size();
    std::vector<std::vector<std::pair<int, int> > > la(n), ll2(n);
    for (int i = 0; i < n; i++) for (auto &e : adj[members[i]]) if (g2l[e.first] >= 0) { la[i].push_back(std::make_pair(g2l[e.first], e.second % 3 - 1)); ll2[i].push_back(std::make_pair(g2l[e.first], e.second)); }
    std::vector<int> pi; std::vector<ll> X; Frac mx = howard(n, la, pi, X);
    printf("words without a seam: %d nodes; largest cycle mean %lld/%lld\n", n, mx.num, mx.den);
    if (mx.num != 0 || mx.den != 1) { printf("unexpected mean\n"); return 1; }
    std::vector<std::vector<std::pair<int, int> > > zadj(n), zrev(n), n1adj(n);
    struct NE { int u, v, letter; }; std::vector<NE> neg1, neg2; long long nz = 0;
    for (int i = 0; i < n; i++) for (auto &e : ll2[i]) { ll r = (e.second % 3 - 1) + X[e.first] - X[i]; if (r > 0) { printf("certificate violated\n"); return 1; }
        if (r == 0) { nz++; zadj[i].push_back(e); zrev[e.first].push_back(std::make_pair(i, e.second)); } else if (r == -1) { neg1.push_back({i, e.first, e.second}); n1adj[i].push_back(e); } else if (r == -2) neg2.push_back({i, e.first, e.second}); }
    printf("edges of reduced weight 0: %lld, -1: %zu, -2: %zu\n", nz, neg1.size(), neg2.size());
    Dfa D; if (!load_dfa(argv[2], D)) { printf("cannot read the dump\n"); return 1; }
    printf("automaton: %d states, %d classes, %zu gadget prefixes\n", D.nd, D.NC, D.gad.size());
    const int SM = SHIFT, PCAP = SHIFT + 9;
    // marks: f0, f1 forward (stage 0, stage 1), b0, b1 backward
    std::vector<int> f0(n, 0), f1(n, 0), b0(n, 0), b1(n, 0); int stamp = 0; std::vector<int> qu, qu1;
    long long nfamA = 0, nfamB = 0, nfail_fam = 0, shown = 0, rings_checked = 0, rings_failed = 0; size_t maxprod = 0;
    struct PS { int node, stage, len, pos, par; std::vector<int> pre; std::vector<std::vector<std::pair<int, int> > > runs; int parent, letter; };
    auto run_family = [&](const NE &e, int type) {
        // type 0: zero path from e.v to e.u (marks b1).  type 1: stage 0 inside b0, one edge of reduced weight -1 into b1, stage 1 inside b1.
        std::vector<PS> ps; std::map<std::vector<int>, int> seen; std::deque<int> dq;
        auto keyof = [&](const PS &s) { std::vector<int> k; k.push_back(s.node); k.push_back(s.stage); k.push_back(s.len); k.push_back(s.pos); k.push_back(s.par); k.push_back(-7); for (int x : s.pre) k.push_back(x);
            for (auto &rs : s.runs) { k.push_back(-7); for (auto &r : rs) { k.push_back(r.first); k.push_back(r.second); } } return k; };
        auto advance = [&](std::vector<std::pair<int, int> > &runs, int c) {
            std::vector<std::pair<int, int> > nr;
            for (auto &r : runs) { int q = D.tr[(size_t)r.first * 6 + c]; if (q >= 0) nr.push_back(std::make_pair(q, r.second)); }
            runs.swap(nr);
        };
        auto feed = [&](PS &s, int c) {
            int pos = s.pos;
            if (pos < PCAP - 1) s.pre.push_back(c);
            for (int sh = 0; sh <= SM; sh++) {
                if (pos < sh) continue;
                advance(s.runs[sh], c);
                int k = pos - sh;
                if (pos < PCAP && k < 8) { std::vector<int> key(s.pre.begin() + sh, s.pre.end()); auto it = D.gad.find(key); if (it != D.gad.end()) for (auto &g : it->second) s.runs[sh].push_back(g); }
                std::sort(s.runs[sh].begin(), s.runs[sh].end()); s.runs[sh].erase(std::unique(s.runs[sh].begin(), s.runs[sh].end()), s.runs[sh].end());
            }
            if (pos + 1 == PCAP) s.pre.resize(SM);
            s.par ^= ((c / 3 + 1) & 1);
            s.len = s.len < 14 ? s.len + 1 : 14 + ((s.len - 14 + 1) % 3);
            if (s.pos < PCAP) s.pos++;
        };
        PS s0; s0.node = e.v; s0.stage = (type == 0 ? 1 : 0); s0.len = 0; s0.pos = 0; s0.par = 0; s0.runs.assign(SM + 1, std::vector<std::pair<int, int> >());
        for (int sh = 0; sh <= SM; sh++) s0.runs[sh].push_back(std::make_pair(D.q0, D.plain));
        s0.parent = -1; s0.letter = -1;
        ps.push_back(s0); seen[keyof(s0)] = 0; dq.push_back(0); bool famfail = false;
        while (!dq.empty()) {
            int id = dq.front(); dq.pop_front();
            if (ps[id].stage == 1 && ps[id].node == e.u && ps[id].len + 1 >= MINLEN) {
                PS t = ps[id]; feed(t, e.letter);
                if (t.len % 3 == K && t.par == 0) {       // 14 = 2 mod 3, so the class of the length is exact
                    rings_checked++;
                    bool ok = false;
                    bool shortring = t.pos < PCAP; int ell = t.pos;      // exact length when the ring is short (all letters are in pre)
                    for (int sh = 0; sh <= SM && !ok; sh++) {
                        if (shortring && sh >= ell) break;
                        std::vector<std::pair<int, int> > rr = t.runs[sh];
                        for (int i = 0; i < sh; i++) { advance(rr, t.pre[i]);
                            if (shortring) { int k = ell - sh + i; if (k < 8) { std::vector<int> key(t.pre.begin() + sh, t.pre.end()); key.insert(key.end(), t.pre.begin(), t.pre.begin() + i + 1);
                                auto it = D.gad.find(key); if (it != D.gad.end()) for (auto &g : it->second) rr.push_back(g); } } }
                        for (auto &r : rr) if (D.par[r.first] == 0 && D.acc[r.second][r.first]) { ok = true; break; } }
                    if (!ok) { rings_failed++; famfail = true;
                        std::vector<int> wd; wd.push_back(e.letter); int x = id; while (ps[x].parent >= 0) { wd.push_back(ps[x].letter); x = ps[x].parent; } std::reverse(wd.begin(), wd.end());
                        if (ff) { for (size_t i = 0; i < wd.size(); i++) fprintf(ff, "%s%d;%d", i ? " " : "", wd[i] / 3 + 1, wd[i] % 3); fprintf(ff, "\n"); }
                        if (shown < maxshow) { shown++; printf("  not accepted from these origins (%zu letters, type %c):", wd.size(), type ? 66 : 65); for (int c : wd) printf(" %d;%d", c / 3 + 1, c % 3); printf("\n"); } }
                }
            }
            auto push = [&](const PS &from, int target, int letter, int stage) {
                PS t = from; feed(t, letter); t.node = target; t.stage = stage; t.parent = id; t.letter = letter;
                std::vector<int> k = keyof(t); if (seen.count(k)) return; seen[k] = (int)ps.size(); ps.push_back(t); dq.push_back((int)ps.size() - 1);
            };
            if (ps[id].stage == 1) { for (auto &z : zadj[ps[id].node]) if (b1[z.first] == stamp) { PS from = ps[id]; push(from, z.first, z.second, 1); } }
            else {
                for (auto &z : zadj[ps[id].node]) if (b0[z.first] == stamp) { PS from = ps[id]; push(from, z.first, z.second, 0); }
                for (auto &z : n1adj[ps[id].node]) if (b1[z.first] == stamp) { PS from = ps[id]; push(from, z.first, z.second, 1); }
            }
            if (ps.size() > 4000000) { printf("product too large\n"); exit(2); }
        }
        if (ps.size() > maxprod) maxprod = ps.size();
        if (famfail) nfail_fam++;
    };
    // type A: one closing edge (reduced weight -2 for K = 2, -1 for K = 1) and a zero path
    for (auto &e : (K == 2 ? neg2 : neg1)) {
        stamp++; qu.clear(); qu.push_back(e.v); f1[e.v] = stamp;
        for (size_t h = 0; h < qu.size(); h++) for (auto &z : zadj[qu[h]]) if (f1[z.first] != stamp) { f1[z.first] = stamp; qu.push_back(z.first); }
        if (f1[e.u] != stamp) continue;
        qu.clear(); qu.push_back(e.u); b1[e.u] = stamp;
        for (size_t h = 0; h < qu.size(); h++) for (auto &z : zrev[qu[h]]) if (b1[z.first] != stamp && f1[z.first] == stamp) { b1[z.first] = stamp; qu.push_back(z.first); }
        nfamA++; run_family(e, 0);
    }
    printf("type A (one negative edge and a zero path): families %lld, failing %lld, ring classes checked %lld, failed %lld\n", nfamA, nfail_fam, rings_checked, rings_failed); fflush(stdout);
    long long failA = nfail_fam, chkA = rings_checked, rfA = rings_failed; long long done = 0;
    // type B: closing edge e1 of reduced weight -1, one more such edge on the way back
    for (auto &e : neg1) {
        if (K != 2) break;
        done++;
        stamp++; qu.clear(); qu.push_back(e.v); f0[e.v] = stamp;
        for (size_t h = 0; h < qu.size(); h++) for (auto &z : zadj[qu[h]]) if (f0[z.first] != stamp) { f0[z.first] = stamp; qu.push_back(z.first); }
        qu1.clear();
        for (int y : qu) for (auto &z : n1adj[y]) if (f1[z.first] != stamp) { f1[z.first] = stamp; qu1.push_back(z.first); }
        for (size_t h = 0; h < qu1.size(); h++) for (auto &z : zadj[qu1[h]]) if (f1[z.first] != stamp) { f1[z.first] = stamp; qu1.push_back(z.first); }
        if (f1[e.u] != stamp) continue;
        // backward: b1 = stage 1 nodes that reach u by zero edges; b0 = stage 0 nodes that reach an edge of weight -1 into b1
        std::vector<int> bq; bq.push_back(e.u); b1[e.u] = stamp;
        for (size_t h = 0; h < bq.size(); h++) for (auto &z : zrev[bq[h]]) if (b1[z.first] != stamp && f1[z.first] == stamp) { b1[z.first] = stamp; bq.push_back(z.first); }
        std::vector<int> bq0;
        for (int y : qu) { bool hit = false; for (auto &z : n1adj[y]) if (b1[z.first] == stamp) { hit = true; break; } if (hit && b0[y] != stamp) { b0[y] = stamp; bq0.push_back(y); } }
        for (size_t h = 0; h < bq0.size(); h++) for (auto &z : zrev[bq0[h]]) if (b0[z.first] != stamp && f0[z.first] == stamp) { b0[z.first] = stamp; bq0.push_back(z.first); }
        if (b0[e.v] != stamp) continue;
        nfamB++; run_family(e, 1);
        if (nfamB % 20000 == 0) { fprintf(stderr, "  type B: closing edges %lld of %zu, families %lld, failing %lld, classes %lld, failed %lld, largest product %zu\n", done, neg1.size(), nfamB, nfail_fam - failA, rings_checked - chkA, rings_failed - rfA, maxprod); }
    }
    printf("type B (two edges of reduced weight -1): families %lld, failing %lld, ring classes checked %lld, failed %lld\n", nfamB, nfail_fam - failA, rings_checked - chkA, rings_failed - rfA);
    printf("K = %d, origins 0..%d after the closing edge, rings of at least %d letters; largest product %zu\n", K, SHIFT, MINLEN, maxprod);
    if (ff) fclose(ff);
    return 0;
}
