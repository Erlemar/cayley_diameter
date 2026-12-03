// Ballot origin test for the lap with leftover (dump of lapxdfa).
//
// Language tested: tight block-free ring words read from an origin such that every prefix sum of (gap - 1) is
// >= 0 and the total is 0 (a balanced ring always has such an origin), with even sum of h.  The counter is capped
// at C: above C it is "high", and a step down from "high" may stay high or come to C, so a superset is tested.
// A word is accepted if the plain lap or one of the leftover gadgets on its first 1..3 letters accepts it; the
// product state carries the states of all these runs.
//
// usage: xballot dumpfile C [maxshow=10] [maxnodes=20000000] [mode=0]
//   mode 0: prefix sums >= 0 (origin at the start of a rich stretch);  mode 1: no counter at all (every word)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
static int nd, NC, plainc, q0;
static std::vector<int> par, lasth, rr, tr; static std::vector<std::vector<unsigned char> > acc;
struct GK { int k0, p0, p1, p2; bool operator<(const GK &o) const { if (k0 != o.k0) return k0 < o.k0; if (p0 != o.p0) return p0 < o.p0; if (p1 != o.p1) return p1 < o.p1; return p2 < o.p2; } };
static std::map<GK, std::vector<std::pair<int, int> > > gad;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
static std::unordered_map<std::string, int> set_id; static std::vector<std::vector<std::pair<int, int> > > sets;
static int intern(std::vector<std::pair<int, int> > &v) {
    std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end());
    std::string key((const char *)v.data(), v.size() * sizeof(std::pair<int, int>));
    auto it = set_id.find(key); if (it != set_id.end()) return it->second;
    int id = (int)sets.size(); set_id[key] = id; sets.push_back(v); return id;
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); int C = atoi(argv[2]); int maxshow = argc > 3 ? atoi(argv[3]) : 10;
    size_t maxnodes = argc > 4 ? (size_t)atoll(argv[4]) : 20000000; int mode = argc > 5 ? atoi(argv[5]) : 0;
    int hdr[4]; if (fread(hdr, sizeof(int), 4, f) != 4) return 1; nd = hdr[0]; NC = hdr[1]; plainc = hdr[2]; q0 = hdr[3];
    par.resize(nd); lasth.resize(nd); rr.resize(nd); tr.resize((size_t)nd * 6);
    for (int x = 0; x < nd; x++) { int rec[9]; if (fread(rec, sizeof(int), 9, f) != 9) return 1; par[x] = rec[0]; lasth[x] = rec[1]; rr[x] = rec[2]; for (int l = 0; l < 6; l++) tr[(size_t)x * 6 + l] = rec[3 + l]; }
    acc.assign(NC, std::vector<unsigned char>(nd));
    for (int c = 0; c < NC; c++) if (fread(acc[c].data(), 1, nd, f) != (size_t)nd) return 1;
    int ng; if (fread(&ng, sizeof(int), 1, f) != 1) return 1;
    for (int i = 0; i < ng; i++) {
        int k0, pp[3], cnt; if (fread(&k0, sizeof(int), 1, f) != 1 || fread(pp, sizeof(int), 3, f) != 3 || fread(&cnt, sizeof(int), 1, f) != 1) return 1;
        std::vector<std::pair<int, int> > v(cnt);
        for (int j = 0; j < cnt; j++) { int rec[2]; if (fread(rec, sizeof(int), 2, f) != 2) return 1; v[j] = std::make_pair(rec[0], rec[1]); }
        GK k; k.k0 = k0; k.p0 = pp[0]; k.p1 = k0 > 1 ? pp[1] : 0; k.p2 = k0 > 2 ? pp[2] : 0; gad[k] = v;
    }
    fclose(f);
    int NCNT = mode == 1 ? 1 : C + 2;
    struct Node { int set, c, f1, f2, parent; unsigned char let; int len; };
    std::vector<Node> nodes; std::unordered_map<unsigned long long, int> node_id;
    auto nkey = [&](int set, int c, int f1, int f2) { return (((unsigned long long)set * NCNT + c) * 6 + f1) * 6 + f2; };
    std::vector<std::vector<int> > fwd;
    auto get_node = [&](int set, int c, int f1, int f2, int parent, int let, int len) {
        unsigned long long k = nkey(set, c, f1, f2); auto it = node_id.find(k); if (it != node_id.end()) return it->second;
        int id = (int)nodes.size(); node_id[k] = id; nodes.push_back({set, c, f1, f2, parent, (unsigned char)let, len}); fwd.emplace_back(); return id;
    };
    auto cnt_step = [&](int c, int d, int *out) {       // returns number of successors
        if (mode == 1) { out[0] = 0; return 1; }
        if (c <= C) { int c2 = c + d; if (c2 < 0) return 0; out[0] = c2 > C ? C + 1 : c2; return 1; }
        if (d >= 0) { out[0] = C + 1; return 1; }
        out[0] = C + 1; out[1] = C; return 2;
    };
    // roots: three letters
    std::vector<int> rootword;       // per root node: the three letters packed
    for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) for (int c = 0; c < 6; c++) {
        if (!tightL(a, b) || !tightL(b, c) || block3(a, b, c)) continue;
        int s1 = a % 3 - 1, s2 = s1 + b % 3 - 1, s3 = s2 + c % 3 - 1;
        if (mode == 0 && (s1 < 0 || s2 < 0 || s3 < 0)) continue;
        std::vector<std::pair<int, int> > S;
        { int q = q0; int w[3] = {a, b, c}; for (int i = 0; i < 3 && q >= 0; i++) q = tr[(size_t)q * 6 + w[i]]; if (q >= 0) S.push_back(std::make_pair(q, plainc)); }
        { GK k; k.k0 = 1; k.p0 = a; k.p1 = 0; k.p2 = 0; auto it = gad.find(k); if (it != gad.end()) for (auto &pr : it->second) { int q = pr.first; q = tr[(size_t)q * 6 + b]; if (q >= 0) q = tr[(size_t)q * 6 + c]; if (q >= 0) S.push_back(std::make_pair(q, pr.second)); } }
        { GK k; k.k0 = 2; k.p0 = a; k.p1 = b; k.p2 = 0; auto it = gad.find(k); if (it != gad.end()) for (auto &pr : it->second) { int q = tr[(size_t)pr.first * 6 + c]; if (q >= 0) S.push_back(std::make_pair(q, pr.second)); } }
        { GK k; k.k0 = 3; k.p0 = a; k.p1 = b; k.p2 = c; auto it = gad.find(k); if (it != gad.end()) for (auto &pr : it->second) S.push_back(pr); }
        if (S.empty()) continue;
        int sid = intern(S);
        int cc = mode == 1 ? 0 : (s3 > C ? C + 1 : s3);
        size_t before = nodes.size();
        int id = get_node(sid, cc, a, b, -1, c, 3);
        if (nodes.size() > before) rootword.push_back(a * 36 + b * 6 + c); else (void)id;
    }
    size_t nroots = nodes.size();
    std::vector<int> rejected; long long finals = 0; bool capped = false;
    for (size_t head = 0; head < nodes.size(); head++) {
        Node x = nodes[head];
        const std::vector<std::pair<int, int> > S = sets[x.set];
        int qa = S[0].first;      // all components share lasth, r, par
        if ((mode == 1 || x.c == 0) && par[qa] == 0) {
            int f1 = x.f1, f2 = x.f2; int lh = lasth[qa];
            int h1 = f1 / 3 + 1, g1 = f1 % 3, h2 = f2 / 3 + 1, g2 = f2 % 3;
            bool okj = (g1 <= lh && lh <= g1 + h1);
            if (okj && rr[qa] == 2 && g1 == 0 && h1 == lh) okj = false;
            if (okj && g1 == 0 && g2 == 0 && lh == h1 && h1 == h2) okj = false;
            if (okj) {
                finals++;
                bool a2 = false; for (auto &pr : S) if (acc[pr.second][pr.first]) { a2 = true; break; }
                if (!a2) rejected.push_back((int)head);
            }
        }
        if (nodes.size() > maxnodes) { capped = true; continue; }
        for (int l = 0; l < 6; l++) {
            if (tr[(size_t)qa * 6 + l] < 0) continue;
            int cs[2]; int ncs = cnt_step(x.c, l % 3 - 1, cs); if (!ncs) continue;
            std::vector<std::pair<int, int> > S2; S2.reserve(S.size());
            for (auto &pr : S) { int q = tr[(size_t)pr.first * 6 + l]; if (q >= 0) S2.push_back(std::make_pair(q, pr.second)); }
            if (S2.empty()) continue;
            int sid = intern(S2);
            for (int i = 0; i < ncs; i++) { int id = get_node(sid, cs[i], x.f1, x.f2, (int)head, l, x.len + 1); fwd[head].push_back(id); }
        }
    }
    printf("cap %d mode %d: roots %zu, product states %zu%s, distinct state sets %zu, final states %lld, rejected final states %zu\n", C, mode, nroots, nodes.size(), capped ? " (CAPPED)" : "", sets.size(), finals, rejected.size());
    auto word_of = [&](int v) {
        std::vector<int> ls; int u = v; while (nodes[u].parent >= 0) { ls.push_back(nodes[u].let); u = nodes[u].parent; }
        int rw = -1; { Node &r0 = nodes[u]; rw = r0.f1 * 36 + r0.f2 * 6 + r0.let; }
        std::string s; char tmp[16];
        int w3[3] = {rw / 36, (rw / 6) % 6, rw % 6};
        for (int i = 0; i < 3; i++) { snprintf(tmp, sizeof tmp, " %d;%d", w3[i] / 3 + 1, w3[i] % 3); s += tmp; }
        for (int i = (int)ls.size() - 1; i >= 0; i--) { snprintf(tmp, sizeof tmp, " %d;%d", ls[i] / 3 + 1, ls[i] % 3); s += tmp; }
        return s;
    };
    // histogram of the shortest rejected words by length
    { std::map<int, int> hist; for (int v : rejected) hist[nodes[v].len]++; printf("  shortest word of each rejected final state, by length:"); for (auto &kv : hist) printf(" %d:%d", kv.first, kv.second); printf("\n"); }
    std::sort(rejected.begin(), rejected.end(), [&](int a, int b) { return nodes[a].len < nodes[b].len; });
    for (int i = 0; i < (int)rejected.size() && i < maxshow; i++) printf("  rejected (%d):%s\n", nodes[rejected[i]].len, word_of(rejected[i]).c_str());
    // are infinitely many words rejected?  ancestors of the rejected finals: is there a cycle among them?
    if (!rejected.empty()) {
        size_t n = nodes.size(); std::vector<std::vector<int> > rev(n);
        for (size_t v = 0; v < n; v++) for (int u : fwd[v]) rev[u].push_back((int)v);
        std::vector<char> anc(n, 0); std::vector<int> st;
        for (int v : rejected) if (!anc[v]) { anc[v] = 1; st.push_back(v); }
        while (!st.empty()) { int v = st.back(); st.pop_back(); for (int u : rev[v]) if (!anc[u]) { anc[u] = 1; st.push_back(u); } }
        size_t na = 0; for (size_t v = 0; v < n; v++) na += anc[v];
        std::vector<int> indeg(n, 0); for (size_t v = 0; v < n; v++) if (anc[v]) for (int u : fwd[v]) if (anc[u]) indeg[u]++;
        std::vector<int> order; for (size_t v = 0; v < n; v++) if (anc[v] && indeg[v] == 0) order.push_back((int)v);
        std::vector<int> dist(n, 0); size_t done = 0; int longest = 0;
        for (size_t i = 0; i < order.size(); i++) { int v = order[i]; done++; if (dist[v] > longest) longest = dist[v]; for (int u : fwd[v]) if (anc[u]) { if (dist[v] + 1 > dist[u]) dist[u] = dist[v] + 1; if (--indeg[u] == 0) order.push_back(u); } }
        if (done == na) printf("  the rejected words are FINITE in number: none is longer than %d letters\n", longest + 3);
        else {
            printf("  infinitely many rejected words: %zu of %zu ancestor states lie on or behind cycles\n", na - done, na);
            // show a few cycles: from a node with indeg > 0 left, walk forward inside the remaining set until a repeat
            int shown = 0; std::vector<char> used(n, 0);
            for (size_t s = 0; s < n && shown < maxshow; s++) if (anc[s] && indeg[s] > 0 && !used[s]) {
                std::vector<int> path; std::unordered_map<int, int> posn; int v = (int)s;
                while (!posn.count(v)) { posn[v] = (int)path.size(); path.push_back(v); used[v] = 1; int nx = -1; for (int u : fwd[v]) if (anc[u] && indeg[u] > 0) { nx = u; break; } if (nx < 0) break; v = nx; }
                if (!posn.count(v)) continue;
                int st0 = posn[v]; std::string cyc; char tmp[16];
                for (size_t i = st0; i < path.size(); i++) { int a = path[i], b = (i + 1 < path.size()) ? path[i + 1] : v; int let = -1;
                    // the letter of the edge a -> b: recompute
                    const std::vector<std::pair<int, int> > &S = sets[nodes[a].set];
                    for (int l = 0; l < 6 && let < 0; l++) { if (tr[(size_t)S[0].first * 6 + l] < 0) continue; std::vector<std::pair<int, int> > S2; for (auto &pr : S) { int q = tr[(size_t)pr.first * 6 + l]; if (q >= 0) S2.push_back(std::make_pair(q, pr.second)); } if (S2.empty()) continue; int sid = intern(S2); if (sid == nodes[b].set) let = l; }
                    snprintf(tmp, sizeof tmp, " %d;%d", let / 3 + 1, let % 3); cyc += tmp; }
                printf("    cycle of %zu letters:%s   (reached by%s)\n", path.size() - st0, cyc.c_str(), word_of((int)path[st0]).c_str());
                shown++;
            }
        }
    }
    return 0;
}
