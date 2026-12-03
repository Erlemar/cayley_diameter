// Exact-gap right-jump game on a ring of particles (lift without same-type crossings, codes assumed large).
//
// particle i: need nu_i (code mod 3), gap g_i (sites directly after it).  Particles are named 0..a-1 in their
// natural cyclic order.  An owed pair (C, A): A has passed C in a move of type 2, C has to pass A back.
//
// moves
//   hop  P         gap(P) >= 3                                   gap(P) -= 3, gap(prev) += 3            free
//   T    P,Q,R     consecutive, gap(P) = gap(Q) = 0, gap(R) >= 1  needs -1; gap(R) -= 1, gap(prev) += 1  free
//   H    A over C  consecutive, no owed relation, s = gap(A) <= 2, gap(C) >= 2 - s
//                  needs +1; order C, A; gap(prev) += s, gap(C) = 2 - s, gap(A) = old gap(C) - (2 - s)   cost 2
//   R    C over A  (C, A) owed, consecutive, x = gap(C) <= 2, gap(A) >= 2 - x
//                  order A, C; gap(prev) += x, gap(A) = 2 - x, gap(C) = old gap(A) - (2 - x)             free
// goal: all needs 0 and some gap >= 3.
//
// usage: jgame a mode useT cap        reads rings from stdin, one per line: h_0 g_0 h_1 g_1 ... ; prints the value
//        mode 0: needs = (-h) mod 3;  the line may be followed by nothing else
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <deque>
#include <unordered_map>
static int A;
struct St {
    unsigned char ord[12], nu[12], gap[12];   // indexed by position in the cyclic order
    unsigned char owed[12][12];               // owed[c][a] by particle names
};
static std::string key(const St &s) {
    std::string k;
    k.reserve(3 * A + A * A);
    // normalise the rotation: start at particle 0
    int st = 0;
    for (int i = 0; i < A; i++) if (s.ord[i] == 0) st = i;
    for (int i = 0; i < A; i++) { int p = (st + i) % A; k.push_back((char)s.ord[p]); k.push_back((char)s.nu[p]); k.push_back((char)s.gap[p]); }
    for (int c = 0; c < A; c++) for (int a = 0; a < A; a++) if (s.owed[c][a]) { k.push_back((char)(64 + c)); k.push_back((char)(64 + a)); }
    return k;
}
static int solve(const int *h, const int *g, int useT, int cap, long long maxStates) {
    St s0; memset(&s0, 0, sizeof s0);
    for (int i = 0; i < A; i++) { s0.ord[i] = (unsigned char)i; s0.nu[i] = (unsigned char)(((-h[i]) % 3 + 3) % 3); s0.gap[i] = (unsigned char)g[i]; }
    std::unordered_map<std::string, int> dist;
    std::deque<std::pair<St, int> > dq;
    dist[key(s0)] = 0; dq.push_back(std::make_pair(s0, 0));
    while (!dq.empty()) {
        St s = dq.front().first; int d = dq.front().second; dq.pop_front();
        {
            auto it = dist.find(key(s));
            if (it != dist.end() && it->second < d) continue;
        }
        bool done = true, trip = false;
        for (int i = 0; i < A; i++) { if (s.nu[i]) done = false; if (s.gap[i] >= 3) trip = true; }
        if (done && trip) return d;
        if ((long long)dist.size() > maxStates) return -2;
        auto push = [&](const St &t, int cost) {
            int nd = d + cost; if (nd > cap) return;
            std::string k = key(t);
            auto it = dist.find(k);
            if (it == dist.end() || it->second > nd) {
                dist[k] = nd;
                if (cost == 0) dq.push_front(std::make_pair(t, nd)); else dq.push_back(std::make_pair(t, nd));
            }
        };
        for (int i = 0; i < A; i++) {
            int j = (i + 1) % A, k = (i + 2) % A, pr = (i + A - 1) % A;
            // hop
            if (s.gap[i] >= 3 && A >= 2) { St t = s; t.gap[i] -= 3; t.gap[pr] += 3; push(t, 0); }
            // T
            if (useT && A >= 4 && s.gap[i] == 0 && s.gap[j] == 0 && s.gap[k] >= 1) {
                St t = s; t.nu[i] = (t.nu[i] + 2) % 3; t.nu[j] = (t.nu[j] + 2) % 3; t.nu[k] = (t.nu[k] + 2) % 3;
                t.gap[k] -= 1; t.gap[pr] += 1; push(t, 0);
            }
            int a = s.ord[i], c = s.ord[j];
            if (A >= 3 && !s.owed[a][c] && !s.owed[c][a] && s.gap[i] <= 2) {
                int sgm = s.gap[i];
                if (s.gap[j] >= 2 - sgm) {
                    St t = s;
                    t.nu[i] = (s.nu[j] + 1) % 3; t.nu[j] = (s.nu[i] + 1) % 3;      // positions i, j now hold c, a
                    t.ord[i] = (unsigned char)c; t.ord[j] = (unsigned char)a;
                    t.gap[pr] = (unsigned char)(s.gap[pr] + sgm);
                    t.gap[i] = (unsigned char)(2 - sgm);
                    t.gap[j] = (unsigned char)(s.gap[j] - (2 - sgm));
                    t.owed[c][a] = 1;
                    push(t, 2);
                }
            }
            if (A >= 3 && s.owed[a][c] && s.gap[i] <= 2) {
                // a stands first and owes a return over c
                int x = s.gap[i];
                if (s.gap[j] >= 2 - x) {
                    St t = s;
                    t.nu[i] = s.nu[j]; t.nu[j] = s.nu[i];
                    t.ord[i] = (unsigned char)c; t.ord[j] = (unsigned char)a;
                    t.gap[pr] = (unsigned char)(s.gap[pr] + x);
                    t.gap[i] = (unsigned char)(2 - x);
                    t.gap[j] = (unsigned char)(s.gap[j] - (2 - x));
                    t.owed[a][c] = 0;
                    push(t, 0);
                }
            }
        }
    }
    return -1;
}
int main(int argc, char **argv) {
    A = atoi(argv[1]); int useT = atoi(argv[3]); int cap = atoi(argv[4]);
    long long maxStates = (argc > 5) ? atoll(argv[5]) : 20000000LL;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        int h[12], g[12]; char *q = line; bool ok = true;
        for (int i = 0; i < A; i++) { char *e; h[i] = (int)strtol(q, &e, 10); if (e == q) { ok = false; break; } q = e; g[i] = (int)strtol(q, &e, 10); q = e; }
        if (!ok) continue;
        int e = 0; for (int i = 0; i < A; i++) e += h[i];
        int c2 = cap < 0 ? e : cap;
        int v = solve(h, g, useT, c2, maxStates);
        for (int i = 0; i < A; i++) printf("%d%d ", h[i], g[i]);
        printf(" e=%d value=%d\n", e, v);
        fflush(stdout);
    }
    return 0;
}
