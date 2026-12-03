// profauto: search over CLEAN states of the thin line (codes T - h), with gadgets found by exact search.
//
// A word of letters (h; g) is read leftwards (the first letter stands rightmost).  The ZONE is the newest r rows
// (right-movers with their left-movers), r <= MR; every row on the right of the zone is complete.  A PROFILE gives
// the progress p_k (number of left-movers passed) of every zone row; no two tokens of the same type are out of order,
// so the arrangement of the zone tokens is determined by the letters and the progress.
// A GADGET is a sequence of at most GMAX monotone moves (a token over the next three, the number of inversions drops
// by 3 or 1) from one clean arrangement of the zone to another, all arrangements in between unclean.  Only tokens of
// the zone move.  Complete rows at the right end of the zone are dropped at once.
// Credit: CR for each letter, MC for each move, capped at CMAX, start C0.
//
// mode "all":  profauto all MR GMAX CR CMAX C0 [maxF] [verbose]
//     after a prefix u the state is the function F_u(profile) = largest credit.  A new function is not explored when a
//     kept function with the same last MR letters lies below it.  Reports a word that cannot be read, or closure.
// mode "word": profauto word MR GMAX digits
//     least number of moves to a completely clean state after each letter (digits = (h-1)*3+g in reading order).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <algorithm>
typedef unsigned long long u64;
static int TT = 4, MR = 5, GMAX = 8, CR = 4, MC = 3, CMAX = 30, C0 = 30, BLOCKFREE = 1;
struct A2 { u64 a, b; bool operator==(const A2 &o) const { return a == o.a && b == o.b; } };
struct A2H { size_t operator()(const A2 &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
static inline A2 packarr(const int *a, int m) { A2 k; k.a = 0; k.b = 0; for (int i = 0; i < m; i++) { if (i < 12) k.a |= (u64)a[i] << (5 * i); else k.b |= (u64)a[i] << (5 * (i - 12)); } k.b |= (u64)m << 59; return k; }
// zone description: letters L[0..r-1] (L[0] newest = leftmost)
struct Zone { int r; int h[10], g[10], c[10], G[10]; int NL; };
static void make_zone(const int *letters, int r, Zone &z) {
    z.r = r; int cum = 0;
    for (int k = 0; k < r; k++) { z.h[k] = letters[k] / 3 + 1; z.g[k] = letters[k] % 3; z.c[k] = TT - z.h[k]; z.G[k] = cum; cum += z.g[k]; }
    z.NL = r ? z.G[r - 1] + z.c[r - 1] : 0;
}
// arrangement (target ranks) of the zone at progress p; returns the number of tokens, fills tyr (type by rank: 1 = left-mover)
static int build(const Zone &z, const int *p, int *a, int *tyr, int *rowofrank) {
    int r = z.r; int m = 0; int keyf[40], ty[40], row[40];
    for (int j = 0; j <= z.NL; j++) {
        if (j > 0) { keyf[m] = 64 * j; ty[m] = 1; row[m] = -1; m++; }
        for (int k = 0; k < r; k++) if (z.G[k] + p[k] == j) { keyf[m] = 64 * (z.G[k] + z.c[k]) + 1 + k; ty[m] = 0; row[m] = k; m++; }
    }
    for (int i = 0; i < m; i++) { int rk = 0; for (int j = 0; j < m; j++) if (keyf[j] < keyf[i]) rk++; a[i] = rk; tyr[rk] = ty[i]; rowofrank[rk] = row[i]; }
    return m;
}
// clean: no two tokens of the same type out of order, and no right-mover beyond a left-mover that it must not pass
static inline bool is_clean(const int *a, int m, const int *tyr) { int lr = -1, ll = -1; for (int i = 0; i < m; i++) { if (tyr[a[i]] == 0) { if (a[i] < lr || a[i] < ll) return false; lr = a[i]; } else { if (a[i] < ll) return false; ll = a[i]; } } return true; }
// profile key: r in the low 4 bits, then 2 bits for each row
static inline uint32_t pkey(int r, const int *p) { uint32_t k = (uint32_t)r; for (int i = 0; i < r; i++) k |= (uint32_t)p[i] << (4 + 2 * i); return k; }
static inline int unkey(uint32_t k, int *p) { int r = (int)(k & 15); for (int i = 0; i < r; i++) p[i] = (int)((k >> (4 + 2 * i)) & 3); return r; }
struct Edge { uint32_t to; int cost; };
static std::unordered_map<u64, std::vector<Edge> > GCACHE; static long long gnodes = 0, gcalls = 0;
// gadgets from the clean profile p of the zone with the given letters; targets are canonical (complete rows at the right dropped)
static const std::vector<Edge> &gadgets(const int *letters, int r, const int *p) {
    u64 code = 0; for (int k = 0; k < r; k++) code = code * 6 + (u64)letters[k];
    u64 key = (code << 24) | (u64)pkey(r, p);
    auto it = GCACHE.find(key); if (it != GCACHE.end()) return it->second;
    gcalls++;
    std::vector<Edge> &out = GCACHE[key];
    Zone z; make_zone(letters, r, z); int a0[40], tyr[40], rowofrank[40]; int m = build(z, p, a0, tyr, rowofrank);
    if (m > 24) return out;
    std::unordered_map<A2, int, A2H> seen; seen[packarr(a0, m)] = 0;
    std::vector<std::vector<int> > layer, next; layer.push_back(std::vector<int>(a0, a0 + m));
    std::map<uint32_t, int> found;
    for (int d = 1; d <= GMAX && !layer.empty(); d++) {
        next.clear();
        for (size_t t = 0; t < layer.size(); t++) { int a[40]; memcpy(a, layer[t].data(), sizeof(int) * m);
            for (int q = 0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {
                int dl = 0;
                if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[q + i] < a[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[q + i] > a[q + 3]) ? -1 : 1; }
                if (dl != -3 && dl != -1) continue;
                int bq[40]; memcpy(bq, a, sizeof(int) * m);
                if (dir == 0) { int x = bq[q]; bq[q] = bq[q + 1]; bq[q + 1] = bq[q + 2]; bq[q + 2] = bq[q + 3]; bq[q + 3] = x; }
                else { int x = bq[q + 3]; bq[q + 3] = bq[q + 2]; bq[q + 2] = bq[q + 1]; bq[q + 1] = bq[q]; bq[q] = x; }
                A2 kk = packarr(bq, m); if (seen.count(kk)) continue; seen[kk] = d; gnodes++;
                if (is_clean(bq, m, tyr)) {
                    int pp[10]; int cl = 0; for (int i = 0; i < m; i++) { if (tyr[bq[i]] == 1) cl++; else { int k = rowofrank[bq[i]]; pp[k] = cl - z.G[k]; } }
                    int rr = r; while (rr > 0 && pp[rr - 1] == z.c[rr - 1]) rr--;
                    uint32_t tk = pkey(rr, pp); if (!found.count(tk)) found[tk] = d;
                } else if (d < GMAX) next.push_back(std::vector<int>(bq, bq + m));
            } }
        layer.swap(next);
    }
    for (auto &e : found) out.push_back(Edge{ e.first, e.second });
    return out;
}
typedef std::map<uint32_t, int> Func;      // profile -> credit
// closure of a function under gadgets (credit decreases by MC for each move); ctx = letters, newest first
static void closure(Func &f, const int *ctx, int nctx) {
    std::vector<std::vector<uint32_t> > bucket(CMAX + 1);
    for (auto &e : f) bucket[e.second].push_back(e.first);
    for (int v = CMAX; v >= MC; v--) for (size_t t = 0; t < bucket[v].size(); t++) { uint32_t k = bucket[v][t]; auto it = f.find(k); if (it == f.end() || it->second != v) continue;
        int p[10]; int r = unkey(k, p); if (r == 0) continue; if (r > nctx) continue;
        const std::vector<Edge> &ed = gadgets(ctx, r, p);
        for (const Edge &e : ed) { int nv = v - MC * e.cost; if (nv < 0) continue; auto it2 = f.find(e.to); if (it2 == f.end() || it2->second < nv) { f[e.to] = nv; bucket[nv].push_back(e.to); } } }
}
static int ALPHA = 63;      // bit l set: letter l is in the alphabet (environment PROF_ALPHA)
static bool tight(const int *ctx, int nctx, int l) {
    int h = l / 3 + 1, g = l % 3; if (!((ALPHA >> l) & 1)) return false; if (nctx == 0) return true;
    int hp = ctx[0] / 3 + 1; if (!(g <= hp && hp <= g + h)) return false;
    if (BLOCKFREE && nctx >= 2) { int g0 = ctx[0] % 3, h0 = ctx[0] / 3 + 1, h1 = ctx[1] / 3 + 1; if (g0 == 0 && h0 == h1 && g == 0 && h == h0) return false; }
    return true;
}
static std::string wordstr(const std::vector<int> &w) { std::string s; for (int l : w) { char b[8]; snprintf(b, sizeof b, "%d;%d ", l / 3 + 1, l % 3); s += b; } return s; }
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: profauto all MR GMAX CR CMAX C0 [maxF] [verbose] | profauto word MR GMAX digits%c", 10); return 1; }
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));
    if (getenv("PROF_ALPHA")) ALPHA = atoi(getenv("PROF_ALPHA"));
    std::string mode = argv[1];
    if (mode == "word") {
        MR = atoi(argv[2]); GMAX = atoi(argv[3]); std::vector<int> word; for (const char *c = argv[4]; *c; c++) word.push_back(*c - 48);
        CR = 0; MC = 1; CMAX = 4 * (int)word.size() + 20; C0 = CMAX;
        Func f; f[0] = C0; std::vector<int> ctx; printf("word %s, at most %d rows in the zone, gadgets of at most %d moves; least moves to a clean state after each letter:", argv[4], MR, GMAX);
        for (size_t s = 0; s < word.size(); s++) {
            Func g; for (auto &e : f) { int p[10]; int r = unkey(e.first, p); if (r >= MR) continue; int q[10]; q[0] = 0; for (int i = 0; i < r; i++) q[i + 1] = p[i]; uint32_t k = pkey(r + 1, q); auto it = g.find(k); if (it == g.end() || it->second < e.second) g[k] = e.second; }
            ctx.insert(ctx.begin(), word[s]); if ((int)ctx.size() > MR) ctx.pop_back();
            closure(g, ctx.data(), (int)ctx.size()); f.swap(g);
            auto it = f.find(0); if (it == f.end()) printf(" -"); else printf(" %d", C0 - it->second);
            if (getenv("PROF_DEBUG")) { printf("%c   after letter %zu:", 10, s + 1); for (auto &e : f) { int p[10]; int r = unkey(e.first, p); printf(" ["); for (int i = 0; i < r; i++) printf("%d", p[i]); printf("]=%d", C0 - e.second); } printf("%c", 10); }
            if (f.empty()) { printf(" (no state left)"); break; }
        }
        printf("  (gadget searches %lld, arrangements %lld)%c", gcalls, gnodes, 10);
        return 0;
    }
    MR = atoi(argv[2]); GMAX = atoi(argv[3]); CR = atoi(argv[4]); CMAX = atoi(argv[5]); C0 = atoi(argv[6]);
    size_t maxF = argc > 7 ? (size_t)atoll(argv[7]) : 2000000; int verbose = argc > 8 ? atoi(argv[8]) : 1;
    printf("profauto all: T=%d rows %d gadget length %d, credit %d for a letter, %d for a move, cap %d, start %d%c", TT, MR, GMAX, CR, MC, CMAX, C0, 10); fflush(stdout);
    struct Node { Func f; std::vector<int> ctx; int parent; int letter; int depth; };
    std::vector<Node> nodes; std::unordered_map<u64, std::vector<int> > byctx;
    auto ctxcode = [&](const std::vector<int> &c) { u64 x = 1; for (int l : c) x = x * 7 + (u64)l; return x; };
    auto word_of = [&](int k) { std::vector<int> w; while (nodes[k].parent >= 0) { w.push_back(nodes[k].letter); k = nodes[k].parent; } std::reverse(w.begin(), w.end()); return w; };
    { Node n0; n0.f[0] = C0; n0.parent = -1; n0.letter = -1; n0.depth = 0; nodes.push_back(n0); byctx[ctxcode(n0.ctx)].push_back(0); }
    size_t pruned = 0, tested = 0; int minbest = CMAX; long long emptyAt = -1; size_t lastrep = 0;
    for (size_t head = 0; head < nodes.size(); head++) {
        if (nodes.size() > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        for (int l = 0; l < 6; l++) {
            const std::vector<int> ctx0 = nodes[head].ctx;
            if (!tight(ctx0.data(), (int)ctx0.size(), l)) continue;
            Func g; for (auto &e : nodes[head].f) { int p[10]; int r = unkey(e.first, p); if (r >= MR) continue; int q[10]; q[0] = 0; for (int i = 0; i < r; i++) q[i + 1] = p[i]; uint32_t k = pkey(r + 1, q); int v = std::min(e.second + CR, CMAX); auto it = g.find(k); if (it == g.end() || it->second < v) g[k] = v; }
            std::vector<int> ctx = ctx0; ctx.insert(ctx.begin(), l); if ((int)ctx.size() > MR) ctx.pop_back();
            closure(g, ctx.data(), (int)ctx.size()); tested++;
            if (g.empty()) { if (emptyAt < 0) { emptyAt = (long long)head; std::vector<int> w = word_of((int)head); w.push_back(l); printf("EMPTY after the word (%zu letters): %s%c", w.size(), wordstr(w).c_str(), 10); fflush(stdout); } continue; }
            int best = -1; for (auto &e : g) if (e.second > best) best = e.second; if (best < minbest) minbest = best;
            u64 cc = ctxcode(ctx); std::vector<int> &lst = byctx[cc]; bool dom = false;
            for (int id : lst) { const Func &f = nodes[id].f; bool ok = true; for (auto &e : f) { auto it = g.find(e.first); if (it == g.end() || it->second < e.second) { ok = false; break; } } if (ok) { dom = true; break; } }
            if (dom) { pruned++; continue; }
            Node nn; nn.f.swap(g); nn.ctx = ctx; nn.parent = (int)head; nn.letter = l; nn.depth = nodes[head].depth + 1; nodes.push_back(nn); lst.push_back((int)nodes.size() - 1);
        }
        if (emptyAt >= 0) break;
        if (verbose && head - lastrep >= 2000) { lastrep = head; printf("  explored %zu, kept %zu, pruned %zu, contexts %zu, least best credit %d, depth %d, gadget searches %lld (arrangements %lld)%c", head, nodes.size(), pruned, byctx.size(), minbest, nodes[head].depth, gcalls, gnodes, 10); fflush(stdout); }
    }
    printf("functions kept %zu, steps %zu, pruned %zu, contexts %zu, least best credit %d, largest depth %d, gadget searches %lld (arrangements %lld)%c", nodes.size(), tested, pruned, byctx.size(), minbest, nodes.back().depth, gcalls, gnodes, 10);
    if (emptyAt < 0 && nodes.size() <= maxF) printf("RESULT: closed. Every word can be read%c", 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    return 0;
}
