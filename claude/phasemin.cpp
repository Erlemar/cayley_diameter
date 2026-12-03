// Pure phase model of a ring of right-movers: phases must gain r_k; P on two consecutive: +2 each (cost 1);
// V on three consecutive with both bonds 0 mod 3: +1 each (free).  Least number of P by 0-1 BFS on 3^a states.
// usage: phasemin MODE h1g1,h2g2,...  [rep]     MODE 0 = right-movers as particles, 1 = left-movers as particles
// letters in reading order (leftwards) as in the lap tools.  Prints the least number of P, or -1.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <deque>
#include <string>
int main(int argc, char **argv) {
    if (argc < 3) return 1;
    int mode = atoi(argv[1]); std::string s = argv[2]; int rep = argc > 3 ? atoi(argv[3]) : 1;
    std::vector<int> hh, gg;
    for (size_t i = 0; i + 1 < s.size(); i += 3) { hh.push_back(s[i] - '0'); gg.push_back(s[i + 1] - '0'); }
    std::vector<int> H, G; for (int r = 0; r < rep; r++) for (size_t i = 0; i < hh.size(); i++) { H.push_back(hh[i]); G.push_back(gg[i]); }
    int a = (int)H.size(), b = 0; for (int g : G) b += g;
    // position order left to right: k = a-1 .. 0; right-mover i (position order) has skip hs[i]; gs[i] = left-movers right of it
    std::vector<int> hs(a), gs(a); for (int i = 0; i < a; i++) { hs[i] = H[a - 1 - i]; gs[i] = G[a - 1 - i]; }
    std::vector<int> need, bond; int m;
    if (mode == 0) { m = a; need.resize(a); bond.resize(a); for (int i = 0; i < a; i++) { need[i] = ((b - hs[i]) % 3 + 3) % 3; bond[i] = gs[i] % 3; } }
    else {
        // left-movers as particles moving left.  Build the token sequence and the skip counts of the left-movers.
        int n = a + b; std::vector<int> typ(n), idx(n); int p = 0; std::vector<int> rpos(a);
        for (int i = 0; i < a; i++) { typ[p] = 0; idx[p] = i; rpos[i] = p; p++; for (int j = 0; j < gs[i]; j++) { typ[p] = 1; p++; } }
        std::vector<int> skipped(n, 0);
        for (int i = 0; i < a; i++) { int cnt = 0, q = rpos[i]; while (cnt < hs[i]) { q = (q - 1 + n) % n; if (typ[q] == 1) { skipped[q]++; cnt++; } } }
        // left-movers in the order of their motion (right to left): particle j; bond = right-movers between it and the next one to its left
        std::vector<int> lp; for (int q = n - 1; q >= 0; q--) if (typ[q] == 1) lp.push_back(q);
        m = b; need.resize(b); bond.resize(b);
        for (int j = 0; j < b; j++) { need[j] = ((a - skipped[lp[j]]) % 3 + 3) % 3; int q = lp[j], nxt = lp[(j + 1) % b]; int cnt = 0; q = (q - 1 + n) % n; while (q != nxt) { if (typ[q] == 0) cnt++; q = (q - 1 + n) % n; } bond[j] = cnt % 3; }
    }
    if (m > 17) { printf("-2\n"); return 0; }
    size_t total = 1; std::vector<size_t> pw(m + 1); for (int i = 0; i <= m; i++) { pw[i] = total; if (i < m) total *= 3; }
    size_t target = 0; for (int i = 0; i < m; i++) target += pw[i] * need[i];
    std::vector<unsigned char> dist(total, 255); std::deque<size_t> dq; dist[0] = 0; dq.push_back(0);
    std::vector<int> dg(m);
    while (!dq.empty()) {
        size_t st = dq.front(); dq.pop_front(); int ds = dist[st];
        if (st == target) { printf("%d\n", ds); return 0; }
        { size_t t = st; for (int i = 0; i < m; i++) { dg[i] = t % 3; t /= 3; } }
        if (m >= 3) for (int i = 0; i < m; i++) {
            int i1 = (i + 1) % m, i2 = (i + 2) % m;
            if ((bond[i] + dg[i1] - dg[i] + 3) % 3 == 0 && (bond[i1] + dg[i2] - dg[i1] + 3) % 3 == 0) {
                size_t t = st; int js[3] = {i, i1, i2};
                for (int j : js) { if (dg[j] == 2) t -= 2 * pw[j]; else t += pw[j]; }
                if (dist[t] > ds) { dist[t] = (unsigned char)ds; dq.push_front(t); }
            }
        }
        for (int i = 0; i < m; i++) {
            int i1 = (i + 1) % m; size_t t = st; int js[2] = {i, i1};
            for (int j : js) { int nv = (dg[j] + 2) % 3; t = t - pw[j] * dg[j] + pw[j] * nv; }
            if (dist[t] == 255) { dist[t] = (unsigned char)(ds + 1); dq.push_back(t); }
        }
    }
    printf("-1\n"); return 0;
}
