// A small set Y of configurations that is enough for the lap, learned from solved rings.
//
// Model: lapn_core.h (compressed exact codes), no loan: a ring is cut somewhere, read from the empty list, and
// accepted if at the end some configuration can be completed by internal moves.
// Y holds configurations at letter boundaries (just after an ADD).  "Within Y": after the first FREE letters
// every boundary configuration of the run must be in Y (the internal moves between two letters are free).
// Loop over random tight rings: if no cut is accepted within Y, take a cut that is accepted in the full model,
// extract one run (preferring configurations that are already in Y, then older ones) and add its boundary
// configurations to Y.  If Y stops growing, the lap needs only the runs inside Y, and the subset construction
// can be done on Y alone.
//
// usage: laplearn2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT amin amax rings seed outfile [FREE=4] [BGEA=1] [report=200] [Yin] [wordfile] [TRIES=30]
#include "lapn_core.h"
#include <cstdint>
#include <random>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc; static std::vector<char> jdone, accm, inY;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back(); jdone.push_back(0); accm.push_back(0); inY.push_back(0);
    return id;
}
static void ensure(int x) {
    if (jdone[x]) return; jdone[x] = 1;
    std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
    std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
    std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
    jsucc[x] = js;
}
static std::vector<int> markv; static int stampv = 0;
static void closure(const std::vector<int> &T, std::vector<int> &cl) {
    cl = T; stampv++;
    if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);
    for (int x : cl) markv[x] = stampv;
    for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; ensure(x); if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);
        for (int y : jsucc[x]) if (markv[y] != stampv) { markv[y] = stampv; cl.push_back(y); } }
}
static bool completable(int x) {
    if (accm[x]) return accm[x] == 1;
    std::vector<int> one(1, x), cl; closure(one, cl);
    bool ok = false; for (int y : cl) if (accepting(cfgs[y])) { ok = true; break; }
    accm[x] = ok ? 1 : 2; return ok;
}
static void step(const std::vector<int> &S, int letter, std::vector<int> &nx) {
    std::vector<int> cl; closure(S, cl); nx.clear();
    for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_letter(cx, letter / 3 + 1, letter % 3, j, dd)) nx.push_back(get_id(dd)); }
    std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
}
int main(int argc, char **argv) {
    if (argc < 15) { fprintf(stderr, "usage: laplearn2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT amin amax rings seed outfile [FREE] [BGEA] [report]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]);
    int amin = atoi(argv[10]), amax = atoi(argv[11]); long long NR = atoll(argv[12]); unsigned seed = (unsigned)atoi(argv[13]); const char *outfile = argv[14];
    int FREE = argc > 15 ? atoi(argv[15]) : 4; int BGEA = argc > 16 ? atoi(argv[16]) : 1; long long report = argc > 17 ? atoll(argv[17]) : 200;
    const char *yin = (argc > 18 && strcmp(argv[18], "-") != 0) ? argv[18] : nullptr;      // Y to start from
    const char *wordfile = (argc > 19 && strcmp(argv[19], "-") != 0) ? argv[19] : nullptr;  // forced mode: words (digits), one per line
    int TRIES = argc > 20 ? atoi(argv[20]) : 30;
    BUDG = 1; DUMPOK = 1;
    std::mt19937 rng(seed);
    int c0; { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); c0 = get_id(c); }
    long long ysize = 0, inside = 0, grown = 0, nolap = 0, added_batch = 0, inside_batch = 0, nolap_batch = 0, cuts_in = 0, cuts_tot = 0;
    std::vector<std::vector<int> > S;
    if (yin) { FILE *fy = fopen(yin, "r"); char line[256];
        while (fy && fgets(line, sizeof(line), fy)) { Cfg c; for (char *p = line; p[0] && p[1] && p[0] != 10; p += 2) { unsigned v; sscanf(p, "%2x", &v); c.push_back((char)v); }
            if (c.empty()) continue; int x = get_id(c); if (!inY[x]) { inY[x] = 1; ysize++; } }
        if (fy) fclose(fy); printf("Y read: %lld configurations\n", ysize); }
    if (wordfile) {
        FILE *fw = fopen(wordfile, "r"); char line[1024]; long long nw = 0, fixed = 0, already = 0, hopeless = 0, y0 = ysize;
        while (fw && fgets(line, sizeof(line), fw)) {
            std::vector<int> pre; for (char *p = line; *p >= 48 && *p <= 53; p++) pre.push_back(*p - 48);
            if (pre.empty()) continue; nw++;
            // is the word still without a run within Y?
            { std::vector<int> cur(1, c0), nx; bool alive = true;
              for (size_t t = 0; t < pre.size() && alive; t++) { step(cur, pre[t], nx); if ((int)t >= FREE) { std::vector<int> f; for (int x : nx) if (inY[x]) f.push_back(x); nx.swap(f); } cur.swap(nx); if (cur.empty()) alive = false; }
              if (alive) { already++; continue; } }
            bool ok = false;
            for (int tr = 0; tr < TRIES && !ok; tr++) {
                int extra = amin + (int)(rng() % (unsigned)(amax - amin + 1)); std::vector<int> w = pre;
                while ((int)w.size() < (int)pre.size() + extra) { int c = rng() % 6; if (tightL(w.back(), c)) w.push_back(c); }
                int sg = 0; for (int x : w) sg += x % 3; if (sg % 3 != BMOD || !tightL(w.back(), w[0])) continue;
                int a = (int)w.size(); S.assign(a + 1, std::vector<int>()); S[0].push_back(c0); bool alive = true;
                for (int t = 0; t < a && alive; t++) { step(S[t], w[t], S[t + 1]); if (S[t + 1].empty()) alive = false; }
                if (!alive) continue;
                int tgt = -1; for (int x : S[a]) if (completable(x)) { if (tgt < 0 || (inY[x] && !inY[tgt])) tgt = x; }
                if (tgt < 0) continue;
                ok = true;
                for (int t = a; t >= 1; t--) {
                    if (t > FREE && !inY[tgt]) { inY[tgt] = 1; ysize++; }
                    int best = -1; std::vector<int> one(1), nx;
                    for (int c : S[t - 1]) { if (best >= 0 && !inY[c]) continue; one[0] = c; step(one, w[t - 1], nx); if (std::binary_search(nx.begin(), nx.end(), tgt)) { best = c; if (inY[c]) break; } }
                    tgt = best; if (tgt < 0) break;
                }
            }
            if (ok) fixed++; else hopeless++;
        }
        if (fw) fclose(fw);
        printf("forced words %lld: already fine %lld, run added %lld, no lap found from that cut %lld; Y grew from %lld to %lld\n", nw, already, fixed, hopeless, y0, ysize);
    }
    for (long long it = 1; it <= NR; it++) {
        // a random tight ring
        int a = amin + (int)(rng() % (unsigned)(amax - amin + 1)); std::vector<int> w(a);
        while (true) { w[0] = rng() % 6; int k = 1; while (k < a) { int c = rng() % 6; if (!tightL(w[k - 1], c)) continue; w[k++] = c; }
            if (!tightL(w[a - 1], w[0])) continue; int sg = 0; for (int x : w) sg += x % 3; if (sg % 3 != BMOD) continue; if (BGEA && sg < a) continue; break; }
        // cuts within Y
        int okcut = 0;
        for (int k0 = 0; k0 < a; k0++) {
            std::vector<int> cur(1, c0), nx; bool alive = true;
            for (int t = 0; t < a && alive; t++) { step(cur, w[(k0 + t) % a], nx);
                if (t >= FREE) { std::vector<int> f; for (int x : nx) if (inY[x]) f.push_back(x); nx.swap(f); }
                cur.swap(nx); if (cur.empty()) alive = false; }
            if (alive) { bool acc = false; for (int x : cur) if (completable(x)) { acc = true; break; } if (acc) okcut++; }
        }
        cuts_in += okcut; cuts_tot += a;
        if (okcut) { inside++; inside_batch++; }
        else {
            // full model: first accepted cut (random start), extract a run
            int start = rng() % a; bool found = false;
            for (int d = 0; d < a && !found; d++) {
                int k0 = (start + d) % a; S.assign(a + 1, std::vector<int>()); S[0].push_back(c0); bool alive = true;
                for (int t = 0; t < a && alive; t++) { step(S[t], w[(k0 + t) % a], S[t + 1]); if (S[t + 1].empty()) alive = false; }
                if (!alive) continue;
                int tgt = -1; for (int x : S[a]) if (completable(x)) { if (tgt < 0 || (inY[x] && !inY[tgt])) tgt = x; }
                if (tgt < 0) continue;
                found = true;
                for (int t = a; t >= 1; t--) {
                    if (t > FREE && !inY[tgt]) { inY[tgt] = 1; ysize++; added_batch++; }
                    // a predecessor in S[t-1]
                    int best = -1; std::vector<int> one(1), nx;
                    for (int c : S[t - 1]) { if (best >= 0 && (inY[best] || !inY[c])) { if (inY[best]) break; continue; }
                        one[0] = c; step(one, w[(k0 + t - 1) % a], nx); if (std::binary_search(nx.begin(), nx.end(), tgt)) { best = c; if (inY[c]) break; } }
                    if (best < 0) {     // no Y predecessor found among the first ones: take any
                        for (int c : S[t - 1]) { one[0] = c; step(one, w[(k0 + t - 1) % a], nx); if (std::binary_search(nx.begin(), nx.end(), tgt)) { best = c; break; } } }
                    tgt = best; if (tgt < 0) break;
                }
            }
            if (found) grown++; else { nolap++; nolap_batch++; }
        }
        if (it % report == 0) {
            printf("rings %lld: with a cut inside Y %lld (last batch %lld of %lld, cuts %.1f percent), Y grew for %lld, no lap at all %lld; Y has %lld configurations (+%lld), configurations met %zu\n",
                   it, inside, inside_batch, report, cuts_tot ? 100.0 * cuts_in / cuts_tot : 0.0, grown, nolap, ysize, added_batch, cfgs.size()); fflush(stdout);
            added_batch = 0; inside_batch = 0; nolap_batch = 0; cuts_in = 0; cuts_tot = 0;
        }
    }
    FILE *fo = fopen(outfile, "w");
    for (size_t x = 0; x < cfgs.size(); x++) if (inY[x]) { for (unsigned char ch : cfgs[x]) fprintf(fo, "%02x", ch); fprintf(fo, "\n"); }
    fclose(fo);
    printf("Y written: %lld configurations\n", ysize);
    return 0;
}
