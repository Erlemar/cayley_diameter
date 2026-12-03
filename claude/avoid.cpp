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
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); int show = argc > 2 ? atoi(argv[2]) : 0;
    if (argc > 3) { for (int c = 0; c < 6; c++) allowed[c] = false; for (const char *q = argv[3]; *q; q++) allowed[*q - 48] = true; }
    if (argc > 4) ALLOWBLK = atoi(argv[4]);
    char buf[256]; int ls; L = 0; std::vector<std::string> fs;
    while (fscanf(f, "%255s %d", buf, &ls) == 2) { fs.push_back(buf); if ((int)strlen(buf) > L) L = (int)strlen(buf); }
    fclose(f);
    fact.assign(L + 1, std::unordered_set<u64>());
    for (auto &s : fs) { u64 c = 0; for (char ch : s) c = c * 6 + (ch - 48); fact[s.size()].insert(c); }
    size_t nf = 0; for (int l = 1; l <= L; l++) nf += fact[l].size();
    printf("forbidden factors %zu, longest %d\n", nf, L);
    { std::vector<int> w; enumerate(w); }
    int N = (int)nodes_w.size();
    printf("words of length %d without a factor: %d\n", L - 1, N);
    std::vector<std::vector<std::pair<int, int> > > adj(N);
    for (int v = 0; v < N; v++) {
        std::vector<int> w = nodes_w[v];
        for (int c = 0; c < 6; c++) {
            if (!allowed[c]) continue;
            if (!tightL(w[L - 2], c)) continue;
            if (L >= 3 && block3(w[L - 3], w[L - 2], c)) continue;
            std::vector<int> x = w; x.push_back(c);
            if (bad_suffix(x)) continue;
            auto it = node_id.find(code_of(x, 1, L - 1)); if (it == node_id.end()) continue;
            adj[v].push_back(std::make_pair(it->second, c % 3 - 1));
        }
    }
    // essential part
    std::vector<char> alive(N, 1); bool ch = true;
    while (ch) {
        ch = false; std::vector<int> indeg(N, 0);
        for (int v = 0; v < N; v++) if (alive[v]) for (auto &e : adj[v]) if (alive[e.first]) indeg[e.first]++;
        for (int v = 0; v < N; v++) if (alive[v]) { bool out = false; for (auto &e : adj[v]) if (alive[e.first]) { out = true; break; } if (!out || indeg[v] == 0) { alive[v] = 0; ch = true; } }
    }
    int NA = 0; for (int v = 0; v < N; v++) NA += alive[v];
    printf("on bi-infinite paths: %d\n", NA);
    if (!NA) { printf("NO infinite avoiding word: every long enough ring word contains a universal seam\n"); return 0; }
    // growth rate
    { std::vector<double> x(N, 0.0), y(N); for (int v = 0; v < N; v++) if (alive[v]) x[v] = 1.0; double lam = 0;
      for (int it = 0; it < 400; it++) { std::fill(y.begin(), y.end(), 0.0); for (int v = 0; v < N; v++) if (alive[v] && x[v] > 0) for (auto &e : adj[v]) if (alive[e.first]) y[e.first] += x[v];
          double s = 0, s0 = 0; for (int v = 0; v < N; v++) { s += y[v]; s0 += x[v]; } if (s == 0) { lam = 0; break; } lam = s / s0; for (int v = 0; v < N; v++) x[v] = y[v] / s; }
      printf("growth rate of the words without a seam: %.4f   (all tight block-free words: 4.3755)\n", lam); }
    // strongly connected components (iterative Tarjan) on the alive part
    std::vector<int> index(N, -1), low(N, 0), comp(N, -1), stk, cs; std::vector<char> onst(N, 0); int idx = 0, nc = 0;
    std::vector<size_t> itp(N, 0);
    for (int s = 0; s < N; s++) if (alive[s] && index[s] < 0) {
        cs.push_back(s); index[s] = low[s] = idx++; stk.push_back(s); onst[s] = 1;
        while (!cs.empty()) {
            int v = cs.back();
            if (itp[v] < adj[v].size()) { int u = adj[v][itp[v]++].first; if (!alive[u]) continue; if (index[u] < 0) { index[u] = low[u] = idx++; stk.push_back(u); onst[u] = 1; cs.push_back(u); } else if (onst[u]) low[v] = std::min(low[v], index[u]); }
            else { if (low[v] == index[v]) { while (true) { int u = stk.back(); stk.pop_back(); onst[u] = 0; comp[u] = nc; if (u == v) break; } nc++; } cs.pop_back(); if (!cs.empty()) low[cs.back()] = std::min(low[cs.back()], low[v]); }
        }
    }
    std::vector<std::vector<int> > members(nc); for (int v = 0; v < N; v++) if (alive[v]) members[comp[v]].push_back(v);
    int ncyc = 0; bool anybal = false;
    for (int c = 0; c < nc; c++) {
        int n = (int)members[c].size();
        std::vector<int> loc(n); std::unordered_map<int, int> g2l; for (int i = 0; i < n; i++) g2l[members[c][i]] = i;
        std::vector<std::vector<std::pair<int, int> > > la(n), lneg(n); size_t ne = 0;
        for (int i = 0; i < n; i++) for (auto &e : adj[members[c][i]]) if (alive[e.first] && comp[e.first] == c) { la[i].push_back(std::make_pair(g2l[e.first], e.second)); lneg[i].push_back(std::make_pair(g2l[e.first], -e.second)); ne++; }
        if (ne == 0) continue;
        ncyc++;
        std::vector<int> pi; std::vector<ll> X;
        Frac mx = howard(n, la, pi, X);
        std::vector<int> pi2; std::vector<ll> X2;
        Frac mn = howard(n, lneg, pi2, X2); mn.num = -mn.num;
        // certificate for the largest mean: with the potentials X of the final policy, every edge v -> u satisfies
        // w * den - num + X[u] <= X[v]; summing round any cycle gives (weight of the cycle) * den <= num * (length)
        { long long viol = 0; for (int i = 0; i < n; i++) for (auto &e : la[i]) if ((ll)e.second * mx.den - mx.num + X[e.first] > X[i]) viol++;
          printf("    certificate for the largest cycle mean %lld/%lld: %lld violated edges of %zu%s\n", mx.num, mx.den, viol, ne, viol ? "  NOT VERIFIED" : "  (verified)"); }
        bool bal = (mx.num >= 0 && mn.num <= 0);
        if (bal) anybal = true;
        printf("component %d: %d nodes, %zu edges, cycle mean of (gap - 1) between %lld/%lld and %lld/%lld%s\n", ncyc, n, ne, mn.num, mn.den, mx.num, mx.den, bal ? "   <-- contains balanced closed walks" : "");
        if (bal && mx.num == 0 && mn.num < 0) {
            // critical graph: edges with w + X[u] - X[v] = 0 (largest mean 0); its cycles are the balanced ones
            std::vector<std::vector<int> > cadj(n); size_t nce = 0;
            for (int i = 0; i < n; i++) for (auto &e : la[i]) if ((ll)e.second * 1 + X[e.first] - X[i] == 0) { cadj[i].push_back(e.first); nce++; }
            // nodes of the critical graph on cycles: prune
            std::vector<char> al(n, 1); bool c2 = true;
            while (c2) { c2 = false; std::vector<int> ind(n, 0); for (int i = 0; i < n; i++) if (al[i]) for (int u : cadj[i]) if (al[u]) ind[u]++;
                for (int i = 0; i < n; i++) if (al[i]) { bool out = false; for (int u : cadj[i]) if (al[u]) { out = true; break; } if (!out || ind[i] == 0) { al[i] = 0; c2 = true; } } }
            int na = 0; size_t nea = 0; for (int i = 0; i < n; i++) if (al[i]) { na++; for (int u : cadj[i]) if (al[u]) nea++; }
            printf("    balanced part (largest mean 0): %d nodes, %zu edges%s\n", na, nea, (size_t)na == nea ? "   (disjoint simple cycles)" : "");
            if (na <= 5000) {
                // write the balanced part: one line per edge "word_of_the_node next_letter"
                FILE *fb = fopen("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/avoid_balanced.txt", "w");
                for (int i = 0; i < n; i++) if (al[i]) for (int u : cadj[i]) if (al[u]) {
                    const std::vector<int> &wd = nodes_w[members[c][i]]; const std::vector<int> &wu = nodes_w[members[c][u]];
                    for (int x : wd) fprintf(fb, "%d", x);
                    fprintf(fb, " %d\n", wu[L - 2]);
                }
                fclose(fb);
            }
            if (show && (size_t)na == nea) {
                std::vector<char> seen(n, 0); int shown = 0;
                for (int i = 0; i < n && shown < show; i++) if (al[i] && !seen[i]) {
                    std::string word; int v = i; int len = 0;
                    while (!seen[v]) { seen[v] = 1; int u = -1; for (int t : cadj[v]) if (al[t]) { u = t; break; } const std::vector<int> &wd = nodes_w[members[c][u]]; int cl = wd[L - 2]; char tmp[16]; snprintf(tmp, sizeof tmp, " %d;%d", cl / 3 + 1, cl % 3); word += tmp; v = u; len++; }
                    printf("      periodic word of period %d:%s\n", len, word.c_str()); shown++;
                }
            }
        }
    }
    printf("components with a cycle: %d;  balanced closed walks exist: %s\n", ncyc, anybal ? "YES" : "NO");
    return 0;
}
