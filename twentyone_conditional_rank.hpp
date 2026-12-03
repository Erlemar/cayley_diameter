// Included inside the authenticated signed Hall Search. Every completion must put
// an unassigned rank at one of its remaining sites. Different sites may use
// different physical charts to prove the 37-turn bound.
bool conditional_rank(int depth, int used) {
    int rank = -1, choices = 0, best = 10000;
    int pd = std::min(depth, 14), prefix_mask = (1 << pd) - 1;
    for (int i = 0; i < n; i++)
        if (pos[i] < 0) {
            int d = screen.domain[i] & ~used;
            for (int j = 0; j < n && d; j++) {
                if (masks[j] >= 0) {
                    int origin = g.origins[j], sites = left(masks[j], origin);
                    d &= (norm(i - origin) < 10 ? sites : (full ^ sites));
                }
                const auto &status = screen.choices[j][(1 << pd) + (code[j] & prefix_mask)];
                if (!(status.inside & bit(i)))
                    d &= full ^ g.arcs[j];
                if (!(status.outside & bit(i)))
                    d &= g.arcs[j];
            }
            if (!d)
                return false;
            int t = i < 10 ? std::min(i, 9 - i) : std::min(i - 10, 20 - i);
            int score = 4 * pc(d) + 2 * t + int(i == g.ranks[depth]);
            if (score < best) {
                best = score;
                rank = i;
                choices = d;
            }
        }
    if (rank < 0)
        return true;
    for (int sites = choices; sites;) {
        int site = next(sites);
        pos[rank] = site;
        bool pass = true;
        for (int j = 0; j < n && pass; j++)
            if (masks[j] >= 0)
                // Stage 12 enables every price test. Each reads only positions actually supplied.
                pass = test_mask(j, masks[j], 12);
        pos[rank] = -1;
        if (pass)
            return true;
    }
    return false;
}
