// The exact-code lap for rings, in compressed form (same interface as lapg_core.h).
//
// In a ring (lift without same-type crossings) the right-movers have large codes b - off.  All a move needs to
// know about them is
//   the code modulo 3                       (when may it leave the list)
//   the order of their targets              (two adjacent right-movers form an inversion or not)
// because a large code is larger than every small code, and two right-movers A (left) and C (right) form an
// inversion exactly when the target of A is the larger one (Lemma 1).  So a right-mover in the list is kept as
// (code mod 3, rank of its target among the right-movers of the list).  A right-mover that enters has the least
// target (right-movers of a ring never cross in the lift), so it gets rank 0.
// Compared with lapg_core.h nothing is lost and the caps OMIN, OMAX disappear.
//
// Tokens: 0 a code 0; 1..SMAX a small code; 16 + 8 * (code mod 3) + rank a right-mover.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
static int BMOD = 0, KMOV = 3, LEFT = 1, LMAX = 14, OMAX = 11, MCAP = 2, SMAX = 3, ALLOWBLK = 1, RSTR = 0, BUDG = 1, CMAX = 6;
static int OMIN = -2; static int DUMPOK = 1;
static int CLEAN = 1;    // 1: a right-mover leaves the list only if no right-mover of the list still has to pass it
                         //    (its target is the largest in the list); then the right-movers leave in the order they came
typedef std::string Cfg;                 // tokens ..., last byte = m | pk << 2 | tz << 3 | credit << 5
static inline bool isbig(unsigned char t) { return t >= 16; }
static inline int bcm(unsigned char t) { return (t - 16) >> 3; }
static inline int brank(unsigned char t) { return (t - 16) & 7; }
static inline unsigned char mkbig(int cm, int rank) { return (unsigned char)(16 + (((cm % 3) + 3) % 3) * 8 + rank); }
static inline bool div3(unsigned char t) { if (!isbig(t)) return t % 3 == 0; return bcm(t) == 0; }
static inline int mof(unsigned char b) { return b & 3; }
static inline int pkof(unsigned char b) { return (b >> 2) & 1; }
static inline int tzof(unsigned char b) { return (b >> 3) & 3; }
static inline int crof(unsigned char b) { return (b >> 5) & 7; }
static inline unsigned char mklast(int m, int pk, int tz, int cr) { return (unsigned char)(m | (pk << 2) | (tz << 3) | (cr << 5)); }
// is the token x larger than the token y (as codes of adjacent tokens x, y)?
static inline bool larger(unsigned char x, unsigned char y) {
    if (isbig(x)) { if (!isbig(y)) return true; return brank(x) > brank(y); }
    if (isbig(y)) return false;
    return x > y;
}
// code - 1 and code + 1; false if a small code leaves 0..SMAX
static inline bool dec1(unsigned char &t) { if (isbig(t)) { t = mkbig(bcm(t) + 2, brank(t)); return true; } if (t == 0) return false; t--; return true; }
static inline bool inc1(unsigned char &t) { if (isbig(t)) { t = mkbig(bcm(t) + 1, brank(t)); return true; } if (t >= SMAX) return false; t++; return true; }
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len];
    bool pk = mof(lb) >= 1 || pkof(lb); int run = 0;
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!div3(t)) return false; if (t == 0) { run++; if (run >= 3) pk = true; } else run = 0; }
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb), pk = pkof(lb), tz = tzof(lb), cr = crof(lb);
    // DROP
    if (len > 0) {
        unsigned char t = (unsigned char)c[len - 1];
        bool okdrop = div3(t);
        if (okdrop && CLEAN && isbig(t)) { int nb = 0; for (int i = 0; i < len; i++) if (isbig((unsigned char)c[i])) nb++; if (brank(t) != nb - 1) okdrop = false; }
        if (okdrop) {
            int ntz = (t == 0) ? tz + 1 : 0; int npk = pk; if (ntz >= 3) { npk = 1; ntz = 0; } if (npk) ntz = 0;
            Cfg d = c.substr(0, len - 1);
            if (isbig(t)) { int r = brank(t); for (auto &ch : d) { unsigned char x = (unsigned char)ch; if (isbig(x) && brank(x) > r) ch = (char)mkbig(bcm(x), brank(x) - 1); } }
            d.push_back((char)mklast(m, npk, ntz, cr)); out.push_back(d);
        }
    }
    for (int p = 0; p + 3 < len; p++) {
        unsigned char tk[4]; for (int i = 0; i < 4; i++) tk[i] = (unsigned char)c[p + i];
        // right jump of tk[0]
        if (RSTR ? isbig(tk[0]) : tk[0] != 0) {
            unsigned char u = tk[0], w[3] = {tk[1], tk[2], tk[3]}; int d = 0, asc = -1; bool legal = true;
            for (int i = 0; i < 3 && legal; i++) { if (larger(u, w[i])) { legal = dec1(u); d -= 1; } else { legal = inc1(w[i]); d += 1; asc = i; } }
            bool ok = false;
            if (legal) { if (d == -3) ok = true; else if (d == -1) { if (isbig(tk[0]) && isbig(tk[1 + asc]) && cr >= 2) ok = true; } }
            if (ok) {
                Cfg dd = c; dd[p] = (char)w[0]; dd[p + 1] = (char)w[1]; dd[p + 2] = (char)w[2]; dd[p + 3] = (char)u;
                if (d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                out.push_back(dd);
            }
        }
        // left jump of tk[3]
        if (LEFT && (!RSTR || tk[3] == 0) && (RSTR < 2 || (isbig(tk[0]) && isbig(tk[2])))) {
            unsigned char v = tk[3], w[3] = {tk[2], tk[1], tk[0]}; int d = 0; bool desc[3] = {false, false, false}; bool legal = true;
            for (int i = 0; i < 3 && legal; i++) { if (larger(w[i], v)) { legal = dec1(w[i]); d -= 1; desc[i] = true; } else { legal = inc1(v); d += 1; } }
            bool ok = false;
            if (legal) {
                if (d == -3) ok = (RSTR < 2 || tk[1] != 0);
                else if (d == -1) { ok = (RSTR < 2 || tk[1] == 0); if (cr < 2) ok = false; for (int i = 0; i < 3; i++) if (desc[i] && !isbig(tk[2 - i])) ok = false; }
            }
            if (ok) {
                Cfg dd = c; dd[p] = (char)v; dd[p + 1] = (char)w[2]; dd[p + 2] = (char)w[1]; dd[p + 3] = (char)w[0];
                if (d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                out.push_back(dd);
            }
        }
    }
    // DUMP and STORE: the first run of three zeros with only right-movers on its left
    for (int i = 0; i + 2 < len; i++) {
        if (c[i] == 0 && c[i + 1] == 0 && c[i + 2] == 0) {
            bool ok = true; for (int q = 0; q < i && ok; q++) if (!isbig((unsigned char)c[q])) ok = false;
            if (ok) {
                if (DUMPOK) { Cfg d = c; d.erase(i, 3); d[d.size() - 1] = (char)mklast(m, 1, 0, cr); out.push_back(d); }
                if (m < MCAP) { Cfg d = c; d.erase(i, 3); d[d.size() - 1] = (char)mklast(m + 1, pk, tz, cr); out.push_back(d); }
            }
            break;
        }
        if (!isbig((unsigned char)c[i])) { if (c[i] != 0) break; }
    }
}
// the right-mover of a letter enters: skip h, gap g, j stored triples released
static bool add_letter(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb);
    if (j > m) return false;
    int nbig = 0; for (int i = 0; i < len; i++) if (isbig((unsigned char)c[i])) nbig++;
    if (nbig >= KMOV) return false;
    if (1 + g + 3 * j + len > LMAX) return false;
    int cr2 = std::min(CMAX, crof(lb) + h);
    d.clear(); d.push_back((char)mkbig(BMOD - h, 0));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    for (int i = 0; i < len; i++) { unsigned char x = (unsigned char)c[i]; if (isbig(x)) x = mkbig(bcm(x), brank(x) + 1); d.push_back((char)x); }
    d.push_back((char)mklast(m - j, pkof(lb), tzof(lb), cr2));
    return true;
}
// second lap: a token of the part that is already done comes back into view.
// A zero joins the front of the list.  A right-mover that has left (code divisible by 3) enters like a letter with
// gap g (zeros between it and the list), hops over the m - j stored triples, and brings no credit.
static bool add_zero(const Cfg &c, Cfg &d) {
    int len = (int)c.size() - 1; if (1 + len > LMAX) return false;
    d.clear(); d.push_back((char)0); d.append(c);
    return true;
}
static bool add_done(const Cfg &c, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb);
    if (j > m) return false;
    int nbig = 0; for (int i = 0; i < len; i++) if (isbig((unsigned char)c[i])) nbig++;
    if (nbig >= KMOV) return false;
    if (1 + g + 3 * j + len > LMAX) return false;
    d.clear(); d.push_back((char)mkbig(0, 0));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    for (int i = 0; i < len; i++) { unsigned char x = (unsigned char)c[i]; if (isbig(x)) x = mkbig(bcm(x), brank(x) + 1); d.push_back((char)x); }
    d.push_back((char)mklast(m - j, pkof(lb), tzof(lb), crof(lb)));
    return true;
}
