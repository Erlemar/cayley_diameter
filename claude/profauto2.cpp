// profauto2: the search of profauto.cpp (clean states of the thin line, gadgets found by exact search), with
// flat storage, an anchor index for the domination test, and parallel batches.
//
// A word of letters (h; g) is read leftwards.  The ZONE is the newest r rows, r <= MR; every row on the right of the
// zone is complete.  A PROFILE gives the progress of every zone row; a clean arrangement has no two tokens of the same
// type out of order and no right-mover beyond its place.  A GADGET is a sequence of at most GMAX monotone moves from
// one clean arrangement of the zone to another, all arrangements in between unclean; only zone tokens move.  Complete
// rows at the right end of the zone are dropped at once.  Credit: CR for each letter, MC = 3 for each move, capped at
// CMAX, start C0.  State after a prefix: the function profile -> largest credit.  A new function is not explored when
// a kept function with the same last MR letters lies below it.
//
// usage: profauto2 MR GMAX CR CMAX C0 [maxF=5000000] [verbose=1]      environment: PROF_ALPHA (bit mask of letters),
//        PROF_BATCH (functions per parallel batch, default 2048), SEG_T (width, default 4)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <omp.h>
typedef unsigned long long u64;
static int TT = 4, MR = 5, GMAX = 8, CR = 4, MC = 3, CMAX = 30, C0 = 30, BLOCKFREE = 1, ALPHA = 63;
static int KEEP = -1, PART = -1;      // PROF_KEEP: forget profiles more than KEEP below the best; PROF_PART: at most PART started rows
struct A2 { u64 a, b; bool operator==(const A2 &o) const { return a == o.a && b == o.b; } };
struct A2H { size_t operator()(const A2 &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
static inline A2 packarr(const int *a, int m) { A2 k; k.a = 0; k.b = 0; for (int i = 0; i < m; i++) { if (i < 12) k.a |= (u64)a[i] << (5 * i); else k.b |= (u64)a[i] << (5 * (i - 12)); } k.b |= (u64)m << 59; return k; }
struct Zone { int r; int h[10], g[10], c[10], G[10]; int NL; };
static void make_zone(const int *letters, int r, Zone &z) {
    z.r = r; int cum = 0;
    for (int k = 0; k < r; k++) { z.h[k] = letters[k] / 3 + 1; z.g[k] = letters[k] % 3; z.c[k] = TT - z.h[k]; z.G[k] = cum; cum += z.g[k]; }
    z.NL = r ? z.G[r - 1] + z.c[r - 1] : 0;
}
static int build(const Zone &z, const int *p, int *a, int *tyr, int *rowofrank) {
    int r = z.r; int m = 0; int keyf[40], ty[40], row[40];
    for (int j = 0; j <= z.NL; j++) {
        if (j > 0) { keyf[m] = 64 * j; ty[m] = 1; row[m] = -1; m++; }
        for (int k = 0; k < r; k++) if (z.G[k] + p[k] == j) { keyf[m] = 64 * (z.G[k] + z.c[k]) + 1 + k; ty[m] = 0; row[m] = k; m++; }
    }
    for (int i = 0; i < m; i++) { int rk = 0; for (int j = 0; j < m; j++) if (keyf[j] < keyf[i]) rk++; a[i] = rk; tyr[rk] = ty[i]; rowofrank[rk] = row[i]; }
    return m;
}
static inline bool is_clean(const int *a, int m, const int *tyr) { int lr = -1, ll = -1; for (int i = 0; i < m; i++) { if (tyr[a[i]] == 0) { if (a[i] < lr || a[i] < ll) return false; lr = a[i]; } else { if (a[i] < ll) return false; ll = a[i]; } } return true; }
static inline uint32_t pkey(int r, const int *p) { uint32_t k = (uint32_t)r; for (int i = 0; i < r; i++) k |= (uint32_t)p[i] << (4 + 2 * i); return k; }
static inline int unkey(uint32_t k, int *p) { int r = (int)(k & 15); for (int i = 0; i < r; i++) p[i] = (int)((k >> (4 + 2 * i)) & 3); return r; }
struct Edge { uint32_t to; int cost; };
// gadget cache in shards
static const int NSH = 4096;
static std::unordered_map<u64, std::vector<Edge> > GC[NSH]; static omp_lock_t GL[NSH];
static long long gnodes = 0, gcalls = 0;
static void compute_gadgets(const int *letters, int r, const int *p, std::vector<Edge> &out, long long &nodes) {
    Zone z; make_zone(letters, r, z); int a0[40], tyr[40], rowofrank[40]; int m = build(z, p, a0, tyr, rowofrank);
    if (m > 24) return;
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
                A2 kk = packarr(bq, m); if (seen.count(kk)) continue; seen[kk] = d; nodes++;
                if (is_clean(bq, m, tyr)) {
                    int pp[10]; int cl = 0; for (int i = 0; i < m; i++) { if (tyr[bq[i]] == 1) cl++; else { int k = rowofrank[bq[i]]; pp[k] = cl - z.G[k]; } }
                    int rr = r; while (rr > 0 && pp[rr - 1] == z.c[rr - 1]) rr--;
                    uint32_t tk = pkey(rr, pp); if (!found.count(tk)) found[tk] = d;
                } else if (d < GMAX) next.push_back(std::vector<int>(bq, bq + m));
            } }
        layer.swap(next);
    }
    for (auto &e : found) out.push_back(Edge{ e.first, e.second });
}
static const std::vector<Edge> *gadgets(const int *letters, int r, const int *p) {
    u64 code = 0; for (int k = 0; k < r; k++) code = code * 6 + (u64)letters[k];
    u64 key = (code << 24) | (u64)pkey(r, p);
    int sh = (int)((key * 0x9E3779B97F4A7C15ULL) >> 52) & (NSH - 1);
    const std::vector<Edge> *res = 0;
    omp_set_lock(&GL[sh]); { auto it = GC[sh].find(key); if (it != GC[sh].end()) res = &it->second; } omp_unset_lock(&GL[sh]);
    if (res) return res;
    std::vector<Edge> out; long long nodes = 0; compute_gadgets(letters, r, p, out, nodes);
    omp_set_lock(&GL[sh]); { auto it = GC[sh].find(key); if (it == GC[sh].end()) { std::vector<Edge> &v = GC[sh][key]; v.swap(out); res = &v; } else res = &it->second; } omp_unset_lock(&GL[sh]);
    #pragma omp atomic
    gnodes += nodes;
    #pragma omp atomic
    gcalls++;
    return res;
}
typedef std::unordered_map<uint32_t, int> Func;
static void closure(Func &f, const int *ctx, int nctx) {
    std::vector<std::vector<uint32_t> > bucket(CMAX + 1);
    for (auto &e : f) bucket[e.second].push_back(e.first);
    for (int v = CMAX; v >= MC; v--) for (size_t t = 0; t < bucket[v].size(); t++) { uint32_t k = bucket[v][t]; auto it = f.find(k); if (it == f.end() || it->second != v) continue;
        int p[10]; int r = unkey(k, p); if (r == 0) continue; if (r > nctx) continue;
        const std::vector<Edge> *ed = gadgets(ctx, r, p);
        for (const Edge &e : *ed) { int nv = v - MC * e.cost; if (nv < 0) continue; auto it2 = f.find(e.to); if (it2 == f.end() || it2->second < nv) { f[e.to] = nv; bucket[nv].push_back(e.to); } } }
}
static bool tight(const int *ctx, int nctx, int l) {
    int h = l / 3 + 1, g = l % 3; if (!((ALPHA >> l) & 1)) return false; if (nctx == 0) return true;
    int hp = ctx[0] / 3 + 1; if (!(g <= hp && hp <= g + h)) return false;
    if (BLOCKFREE && nctx >= 2) { int g0 = ctx[0] % 3, h0 = ctx[0] / 3 + 1, h1 = ctx[1] / 3 + 1; if (g0 == 0 && h0 == h1 && g == 0 && h == h0) return false; }
    return true;
}
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: profauto2 MR GMAX CR CMAX C0 [maxF] [verbose]%c", 10); return 1; }
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));
    if (getenv("PROF_ALPHA")) ALPHA = atoi(getenv("PROF_ALPHA"));
    if (getenv("PROF_KEEP")) KEEP = atoi(getenv("PROF_KEEP"));
    if (getenv("PROF_PART")) PART = atoi(getenv("PROF_PART"));
    size_t BATCH = getenv("PROF_BATCH") ? (size_t)atoll(getenv("PROF_BATCH")) : 2048;
    MR = atoi(argv[1]); GMAX = atoi(argv[2]); CR = atoi(argv[3]); CMAX = atoi(argv[4]); C0 = atoi(argv[5]);
    size_t maxF = argc > 6 ? (size_t)atoll(argv[6]) : 5000000; int verbose = argc > 7 ? atoi(argv[7]) : 1;
    for (int i = 0; i < NSH; i++) omp_init_lock(&GL[i]);
    printf("profauto2: T=%d rows %d gadget length %d, credit %d for a letter, %d for a move, cap %d, start %d, alphabet %d, threads %d, batch %zu%c", TT, MR, GMAX, CR, MC, CMAX, C0, ALPHA, omp_get_max_threads(), BATCH, 10); fflush(stdout);
    // functions in flat arrays (entries sorted by profile key)
    std::vector<uint32_t> fk; std::vector<signed char> fv; std::vector<size_t> foff; std::vector<u64> fctx; std::vector<int32_t> parent; std::vector<signed char> pletter; std::vector<int32_t> depth;
    std::unordered_map<u64, std::vector<int32_t> > anchor;      // (context code, profile with the largest credit) -> functions
    auto ctx_of = [&](u64 code, int *ctx) { int n = 0; int tmp[16]; while (code > 1) { tmp[n++] = (int)(code % 7); code /= 7; } for (int i = 0; i < n; i++) ctx[i] = tmp[n - 1 - i]; return n; };      // code = 1, then digits newest first
    auto code_of = [&](const int *ctx, int n) { u64 x = 1; for (int i = 0; i < n; i++) x = x * 7 + (u64)ctx[i]; return x; };
    auto word_of = [&](int k) { std::string w; while (parent[k] >= 0) { char tmp[8]; snprintf(tmp, sizeof tmp, "%d;%d ", pletter[k] / 3 + 1, pletter[k] % 3); w = std::string(tmp) + w; k = parent[k]; } return w; };
    foff.push_back(0); fk.push_back(0); fv.push_back((signed char)C0); foff.push_back(1); fctx.push_back(1); parent.push_back(-1); pletter.push_back(-1); depth.push_back(0);
    anchor[(1ULL << 24) | 0].push_back(0);
    size_t pruned = 0, tested = 0, dupes = 0; int minbest = CMAX; long long emptyAt = -1; size_t lastrep = 0; size_t maxsize = 1;
    struct Cand { int32_t par; signed char letter; u64 ctx; std::vector<std::pair<uint32_t, signed char> > ent; uint32_t anch; };
    for (size_t head = 0; head + 1 < foff.size(); ) {
        size_t nF = foff.size() - 1;
        if (nF > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        if (emptyAt >= 0) break;
        size_t hi = std::min(head + BATCH, nF);
        std::vector<std::vector<Cand> > out(hi - head); std::vector<int> empl(hi - head, -1);
        size_t s_pruned = 0, s_tested = 0; int s_min = 1000;
        #pragma omp parallel for schedule(dynamic, 4) reduction(+:s_pruned,s_tested) reduction(min:s_min)
        for (long long hh = (long long)head; hh < (long long)hi; hh++) {
            int ctx0[16]; int n0 = ctx_of(fctx[hh], ctx0);
            for (int l = 0; l < 6; l++) {
                if (!tight(ctx0, n0, l)) continue;
                Func g;
                for (size_t e = foff[hh]; e < foff[hh + 1]; e++) { int p[10]; int r = unkey(fk[e], p); if (r >= MR) continue; int q[10]; q[0] = 0; for (int i = 0; i < r; i++) q[i + 1] = p[i]; uint32_t k = pkey(r + 1, q); int v = std::min((int)fv[e] + CR, CMAX); auto it = g.find(k); if (it == g.end() || it->second < v) g[k] = v; }
                int ctx[16]; ctx[0] = l; int n = std::min(n0 + 1, MR); for (int i = 1; i < n; i++) ctx[i] = ctx0[i - 1];
                closure(g, ctx, n); s_tested++;
                if (g.empty()) { if (empl[hh - head] < 0) empl[hh - head] = l; continue; }
                int best = -1; uint32_t bk = 0; for (auto &e : g) if (e.second > best || (e.second == best && e.first < bk)) { best = e.second; bk = e.first; }
                if (KEEP >= 0) { for (auto it = g.begin(); it != g.end(); ) { if (it->second < best - KEEP) it = g.erase(it); else ++it; } }      // weaker player: forget poor profiles
                if (PART >= 0) { for (auto it = g.begin(); it != g.end(); ) { int p[10]; int r = unkey(it->first, p); int np = 0; for (int i = 0; i < r; i++) if (p[i] > 0) np++; if (np > PART) it = g.erase(it); else ++it; } if (g.empty()) { if (empl[hh - head] < 0) empl[hh - head] = l; continue; } best = -1; for (auto &e : g) if (e.second > best || (e.second == best && e.first < bk)) { best = e.second; bk = e.first; } }
                if (best < s_min) s_min = best;
                u64 cc = code_of(ctx, n); bool dom = false;
                for (auto &e : g) { auto it = anchor.find((cc << 24) | (u64)e.first); if (it == anchor.end()) continue;
                    for (int32_t id : it->second) { bool ok = true; for (size_t x = foff[id]; x < foff[id + 1]; x++) { auto it2 = g.find(fk[x]); if (it2 == g.end() || it2->second < fv[x]) { ok = false; break; } } if (ok) { dom = true; break; } }
                    if (dom) break; }
                if (dom) { s_pruned++; continue; }
                Cand cd; cd.par = (int32_t)hh; cd.letter = (signed char)l; cd.ctx = cc; cd.anch = bk; cd.ent.reserve(g.size()); for (auto &e : g) cd.ent.push_back(std::make_pair(e.first, (signed char)e.second)); std::sort(cd.ent.begin(), cd.ent.end());
                out[hh - head].push_back(cd);
            }
        }
        pruned += s_pruned; tested += s_tested; if (s_min < minbest) minbest = s_min;
        for (size_t i = 0; i < hi - head; i++) if (empl[i] >= 0 && emptyAt < 0) { emptyAt = (long long)(head + i); printf("EMPTY after the word (%d letters): %s%d;%d%c", depth[head + i] + 1, word_of((int)(head + i)).c_str(), empl[i] / 3 + 1, empl[i] % 3, 10); fflush(stdout); }
        std::unordered_multimap<u64, int> seen;
        for (size_t i = 0; i < hi - head; i++) for (Cand &cd : out[i]) {
            u64 hsh = cd.ctx * 0x9E3779B97F4A7C15ULL; for (auto &e : cd.ent) { hsh ^= (u64)e.first * 131 + (unsigned char)e.second; hsh *= 1099511628211ULL; hsh ^= hsh >> 29; }
            bool dup = false; auto rg = seen.equal_range(hsh);
            for (auto it = rg.first; it != rg.second && !dup; ++it) { int f = it->second; size_t len = foff[f + 1] - foff[f]; if (len != cd.ent.size() || fctx[f] != cd.ctx) continue; bool same = true;
                for (size_t e = 0; e < len; e++) if (fk[foff[f] + e] != cd.ent[e].first || fv[foff[f] + e] != cd.ent[e].second) { same = false; break; }
                if (same) dup = true; }
            if (dup) { dupes++; continue; }
            if (cd.ent.size() > maxsize) maxsize = cd.ent.size();
            for (auto &e : cd.ent) { fk.push_back(e.first); fv.push_back(e.second); }
            int fid = (int)foff.size() - 1; foff.push_back(fk.size()); fctx.push_back(cd.ctx); parent.push_back(cd.par); pletter.push_back(cd.letter); depth.push_back(depth[cd.par] + 1);
            anchor[(cd.ctx << 24) | (u64)cd.anch].push_back(fid); seen.insert(std::make_pair(hsh, fid));
        }
        head = hi;
        if (verbose && head - lastrep >= 20000) { lastrep = head; printf("  explored %zu, kept %zu, pruned %zu, duplicates %zu, profiles at most %zu (mean %.1f), least best credit %d, depth %d, gadget searches %lld (arrangements %lld)%c", head, foff.size() - 1, pruned, dupes, maxsize, (double)fk.size() / (foff.size() - 1), minbest, depth[head - 1], gcalls, gnodes, 10); fflush(stdout); }
    }
    size_t nF = foff.size() - 1;
    printf("functions kept %zu, steps %zu, pruned %zu, duplicates %zu, profiles at most %zu (mean %.1f), least best credit %d, largest depth %d, gadget searches %lld (arrangements %lld)%c", nF, tested, pruned, dupes, maxsize, (double)fk.size() / nF, minbest, depth.back(), gcalls, gnodes, 10);
    if (emptyAt < 0 && nF <= maxF) printf("RESULT: closed. Every word can be read with %d units for each letter and %d for each move (start %d, cap %d, rows %d, gadgets of at most %d moves)%c", CR, MC, C0, CMAX, MR, GMAX, 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    return 0;
}
