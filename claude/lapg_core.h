#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
static int BMOD = 0, KMOV = 3, LEFT = 1, LMAX = 14, OMAX = 11, MCAP = 2, SMAX = 3, ALLOWBLK = 1, RSTR = 0, BUDG = 0, CMAX = 6;
// BUDG 1: instead of an allowance per right-mover, one credit counter: +h for every letter read (at most CMAX is
// kept), -2 for every move that lowers the length by 1.  The waste is then at most the sum of the skips read.
// RSTR 1: right jumps only by right-movers, left jumps only by tokens of code 0
// RSTR 2: also, a left jump passes (right-mover, anything, right-mover); the middle token is not 0 when the length
//         drops by 3 and is 0 when it drops by 1
static int OMIN = -2;
static int DUMPOK = 0;   // 1: three zeros with only right-movers on their left may also be given up for good (see moves)
typedef std::string Cfg;                 // tokens ..., last byte = m | pk << 2 | tz << 3
static inline bool isbig(unsigned char t) { return t >= 16; }
static inline int boff(unsigned char t) { return (t - 16) / 3 + OMIN; }
static inline int ballow(unsigned char t) { return (t - 16) % 3; }
static inline unsigned char mkbig(int off, int allow) { return (unsigned char)(16 + (off - OMIN) * 3 + allow); }
static inline int val(unsigned char t) { return isbig(t) ? 1000 - boff(t) : (int)t; }
// back from a value: false if out of range
static inline bool unval(int v, int allow, unsigned char &t) {
    if (v >= 500) { int off = 1000 - v; if (off < OMIN || off > OMAX) return false; t = mkbig(off, allow); return true; }
    if (v < 0 || v > SMAX) return false;
    t = (unsigned char)v; return true;
}
static inline bool div3(unsigned char t) { if (!isbig(t)) return t % 3 == 0; return (((BMOD - boff(t)) % 3) + 3) % 3 == 0; }
static inline int mof(unsigned char b) { return b & 3; }
static inline int pkof(unsigned char b) { return (b >> 2) & 1; }
static inline int tzof(unsigned char b) { return (b >> 3) & 3; }
static inline int crof(unsigned char b) { return (b >> 5) & 7; }
static inline unsigned char mklast(int m, int pk, int tz, int cr) { return (unsigned char)(m | (pk << 2) | (tz << 3) | (cr << 5)); }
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
        if (div3(t)) {
            int ntz = (t == 0) ? tz + 1 : 0; int npk = pk; if (ntz >= 3) { npk = 1; ntz = 0; } if (npk) ntz = 0;
            Cfg d = c.substr(0, len - 1); d.push_back((char)mklast(m, npk, ntz, cr)); out.push_back(d);
        }
    }
    for (int p = 0; p + 3 < len; p++) {
        unsigned char tk[4]; for (int i = 0; i < 4; i++) tk[i] = (unsigned char)c[p + i];
        // right jump of tk[0]
        if (RSTR ? isbig(tk[0]) : tk[0] != 0) {
            int u = val(tk[0]); int w[3] = {val(tk[1]), val(tk[2]), val(tk[3])}; int d = 0, asc = -1;
            for (int i = 0; i < 3; i++) { if (u > w[i]) { u -= 1; d -= 1; } else { w[i] += 1; d += 1; asc = i; } }
            bool ok = false; int al[4] = {isbig(tk[0]) ? ballow(tk[0]) : 0, isbig(tk[1]) ? ballow(tk[1]) : 0, isbig(tk[2]) ? ballow(tk[2]) : 0, isbig(tk[3]) ? ballow(tk[3]) : 0};
            if (d == -3) ok = true;
            else if (d == -1) {
                if (BUDG) { if (isbig(tk[0]) && isbig(tk[1 + asc]) && cr >= 2) ok = true; }
                else if (isbig(tk[0]) && isbig(tk[1 + asc]) && al[0] > 0 && al[1 + asc] > 0) { ok = true; al[0]--; al[1 + asc]--; }
            }
            if (ok) {
                unsigned char n0, n1, n2, n3;
                if (unval(w[0], al[1], n0) && unval(w[1], al[2], n1) && unval(w[2], al[3], n2) && unval(u, al[0], n3)) {
                    Cfg dd = c; dd[p] = (char)n0; dd[p + 1] = (char)n1; dd[p + 2] = (char)n2; dd[p + 3] = (char)n3;
                    if (BUDG && d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                    out.push_back(dd);
                }
            }
        }
        // left jump of tk[3]
        if (LEFT && (!RSTR || tk[3] == 0) && (RSTR < 2 || (isbig(tk[0]) && isbig(tk[2])))) {
            int v = val(tk[3]); int w[3] = {val(tk[2]), val(tk[1]), val(tk[0])}; int d = 0; bool desc[3] = {false, false, false};
            for (int i = 0; i < 3; i++) { if (w[i] > v) { w[i] -= 1; d -= 1; desc[i] = true; } else { v += 1; d += 1; } }
            int al[4] = {isbig(tk[0]) ? ballow(tk[0]) : 0, isbig(tk[1]) ? ballow(tk[1]) : 0, isbig(tk[2]) ? ballow(tk[2]) : 0, isbig(tk[3]) ? ballow(tk[3]) : 0};
            bool ok = false;
            if (d == -3) ok = (RSTR < 2 || tk[1] != 0);
            else if (d == -1) {
                ok = (RSTR < 2 || tk[1] == 0);
                if (BUDG) { if (cr < 2) ok = false; for (int i = 0; i < 3; i++) if (desc[i] && !isbig(tk[2 - i])) ok = false; }
                else for (int i = 0; i < 3; i++) if (desc[i]) { int idx = 2 - i; if (!isbig(tk[idx]) || al[idx] <= 0) ok = false; else al[idx]--; }
            }
            if (ok) {
                unsigned char n0, n1, n2, n3;
                // new order: jumper first, then the old tokens 0, 1, 2
                if (unval(v, al[3], n0) && unval(w[2], al[0], n1) && unval(w[1], al[1], n2) && unval(w[0], al[2], n3)) {
                    Cfg dd = c; dd[p] = (char)n0; dd[p + 1] = (char)n1; dd[p + 2] = (char)n2; dd[p + 3] = (char)n3;
                    if (BUDG && d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                    out.push_back(dd);
                }
            }
        }
    }
    // DUMP: the first run of three zeros with only right-movers on its left is given up: the right-movers on its left
    // hop over it, and so will every later right-mover when it enters.  Codes are then counted against b - 3, so
    // the offsets on its left stay and the offsets of the right-movers on its right go down by 3.
    if (DUMPOK) {
        for (int i = 0; i + 2 < len; i++) {
            if (c[i] == 0 && c[i + 1] == 0 && c[i + 2] == 0) {
                bool ok = true; Cfg d = c;
                for (int q = 0; q < i && ok; q++) if (!isbig((unsigned char)c[q])) ok = false;
                for (int q = i + 3; q < len && ok; q++) { unsigned char t = (unsigned char)c[q]; if (isbig(t)) { if (boff(t) - 3 < OMIN) ok = false; else d[q] = (char)mkbig(boff(t) - 3, ballow(t)); } }
                if (ok) { d.erase(i, 3); d[d.size() - 1] = (char)mklast(m, 1, 0, cr); out.push_back(d); }
                break;
            }
            if (!isbig((unsigned char)c[i])) { if (c[i] != 0) break; }
        }
    }
    // STORE: the first run of three zeros with only right-movers on its left
    if (m < MCAP) {
        for (int i = 0; i + 2 < len; i++) {
            if (c[i] == 0 && c[i + 1] == 0 && c[i + 2] == 0) {
                bool ok = true; Cfg d = c;
                for (int q = 0; q < i && ok; q++) { unsigned char t = (unsigned char)c[q]; if (!isbig(t) || boff(t) + 3 > OMAX) ok = false; else d[q] = (char)mkbig(boff(t) + 3, ballow(t)); }
                if (ok) { d.erase(i, 3); d[d.size() - 1] = (char)mklast(m + 1, pk, tz, cr); out.push_back(d); }
                break;
            }
            if (!isbig((unsigned char)c[i])) { if (c[i] != 0) break; }
        }
    }
}
// the right-mover of a letter enters: skip h, gap g, j stored triples released
static bool add_letter(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb);
    if (j > m) return false;
    int off = h + 3 * (m - j); if (off > OMAX) return false;
    int nbig = 0; for (int i = 0; i < len; i++) if (isbig((unsigned char)c[i])) nbig++;
    if (nbig >= KMOV) return false;
    if (1 + g + 3 * j + len > LMAX) return false;
    int cr2 = BUDG ? std::min(CMAX, crof(lb) + h) : 0;
    d.clear(); d.push_back((char)mkbig(off, BUDG ? 0 : h));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)mklast(m - j, pkof(lb), tzof(lb), cr2));
    return true;
}
