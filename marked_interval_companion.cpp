// Natural-quota bounds for a line containing zero through six fixed marks.
// The seven-layer dominance recurrence is adapted from the AGY-19 verifier.
// Reuse its literal chart checker, radius-five balls, and rectangle prices.
#define main agy19_original_main
#include "agy_branch/verify_marked_pair_triple_extension.cpp"
#undef main
#include <fstream>

namespace {
void companion_bounds(const string& MOV_AL, const map<string, map<int, int>>& ext_all,
                             const vector<uint8_t>& d9,
                             const unordered_map<uint64_t, uint8_t>& b9,
                             const unordered_map<uint64_t, uint8_t>& b10,
                             const unordered_map<uint64_t, uint8_t>& b11, ostream& table) {
    constexpr int Radius = 6, Range = 2 * Radius + 1, Win = 7, Inf = 200;
    using Hist = array<int16_t, Range * Win>;
    struct Rule { int L, qv, off, pr; };
    struct Arc { int prev, pr; };
    auto dom = [](const Hist& u, const Hist& l, const vector<int>& req) {
        for (int i : req) if (u[i] < l[i]) return false;
        return true;
    };

    string AL = MOV_AL + "M";
    map<vector<int>, int> pc;
    auto pad9 = [&](const vector<int>& o) {
        auto it = pc.find(o); if (it != pc.end()) return it->second;
        int w = static_cast<int>(o.size()), mx = 0;
        for (int j = 0; j <= kHost9 - w; ++j) {
            array<uint8_t, kHost9> p{};
            for (int i = 0; i < kHost9; ++i) p[i] = static_cast<uint8_t>(i);
            for (int i = 0; i < w; ++i) p[j + i] = static_cast<uint8_t>(j + o[i]);
            mx = max(mx, int(d9[enc9(p)]));
        }
        return pc[o] = mx;
    };

    map<string, vector<int>> V;
    map<string, vector<Rule>> gram;
    vector<string> byL[Win + 1]; byL[0].push_back("");
    for (int L = 1; L <= Win; ++L) {
        for (const auto& p : byL[L - 1]) {
            int mc = static_cast<int>(count(p.begin(), p.end(), 'M'));
            for (char c : AL) {
                if (mc + (c == 'M' ? 1 : 0) > 6) continue;
                byL[L].push_back(p + c);
            }
        }
    }

    for (int L = 1; L <= Win; ++L) {
        for (const auto& s : byL[L]) {
            int w = 0, qs = 0;
            for (char c : s) { w += letter_width(c); qs += letter_q(c); }
            vector<int> row(w + 1, 10000), al(w + 1, 10000);
            auto it = ext_all.find(s);
            if (it != ext_all.end()) for (auto [o, cs] : it->second) row[o] = min(row[o], cs);
            if (w <= 8) {
                auto [sig, _] = perm_word(s);
                vector<int> f(w); iota(f.begin(), f.end(), 0);
                do {
                    int fc = pad9(f);
                    vector<int> aft(w); for (int i = 0; i < w; ++i) aft[i] = sig[f[i]];
                    for (int e = 0; e <= w; ++e) {
                        vector<int> b; b.reserve(w);
                        for (int i = e; i < w; ++i) b.push_back(aft[i]);
                        for (int i = 0; i < e; ++i) b.push_back(aft[i]);
                        row[e] = min(row[e], 3 * (fc + pad9(b)) - e * (w - e));
                    }
                } while (next_permutation(f.begin(), f.end()));
            }
            for (int cut = 1; cut < L; ++cut) {
                const auto& r1 = V.at(s.substr(0, cut));
                const auto& r2 = V.at(s.substr(cut));
                int u = static_cast<int>(r1.size()) - 1, v = static_cast<int>(r2.size()) - 1;
                for (int j = 0; j <= u; ++j)
                    for (int k = 0; k <= v; ++k) {
                        int sm = r1[j] + r2[k];
                        row[j + k] = min(row[j + k], sm + toll_val(u - j, k) + toll_val(v - k, j));
                        if (j % 3 == 0 && k % 3 == 0) al[j + k] = min(al[j + k], sm);
                    }
            }
            int mc = static_cast<int>(count(s.begin(), s.end(), 'M'));
            if (mc > 0 && w >= 9 && w <= 11) {
                bool need = false;
                for (int e = 0; e <= w; e += 3) if (std::abs(e - qs) <= 4 && row[e] > 0) need = true;
                if (need) {
                    const auto& ball = (w == 9 ? b9 : (w == 10 ? b10 : b11));
                    auto [sig, _] = perm_word(s);
                    uint8_t f[16], aft[16], b[16];
                    for (const auto& [cf, df] : ball) {
                        if (df > 4) continue;
                        unpack_p16(cf, f, w);
                        for (int i = 0; i < w; ++i) aft[i] = static_cast<uint8_t>(sig[f[i]]);
                        for (int e = 3; e < w; e += 3) {
                            if (row[e] <= 0) continue;
                            int idx = 0;
                            for (int i = e; i < w; ++i) b[idx++] = aft[i];
                            for (int i = 0; i < e; ++i) b[idx++] = aft[i];
                            auto itb = ball.find(pack_p16(b, w));
                            if (itb != ball.end()) row[e] = min(row[e], 3 * (int(df) + int(itb->second)) - e * (w - e));
                        }
                    }
                }
            }
            for (int e = 0; e <= w; e += 3) {
                int cap = (mc == 0 ? 12 : 9);
                if (std::abs(e - qs) <= 6 && row[e] < al[e] && row[e] <= cap)
                    gram[s].push_back({L, qs, e, row[e]});
            }
            table << "L " << s;
            for (int charge : row) table << ' ' << charge;
            table << '\n';
            V.emplace(s, std::move(row));
        }
    }

    set<string> prefs{""};
    for (const auto& [s, _] : gram) for (size_t i = 1; i <= s.size(); ++i) prefs.insert(s.substr(0, i));
    vector<string> names(prefs.begin(), prefs.end());
    map<string, int> sid;
    int S = static_cast<int>(names.size());
    for (int i = 0; i < S; ++i) sid[names[i]] = i;

    int K = static_cast<int>(AL.size());
    vector<vector<int>> nst(S, vector<int>(K));
    vector<array<vector<Arc>, Range>> arcs(S);
    vector<array<vector<int>, 3>> needed(S);
    for (int i = 0; i < S; ++i) {
        for (int c = 0; c < K; ++c) {
            string s = names[i] + AL[c];
            while (!sid.count(s)) s.erase(0, 1);
            nst[i][c] = sid.at(s);
        }
        for (string s = names[i]; !s.empty(); s.erase(0, 1)) {
            auto it = gram.find(s); if (it == gram.end()) continue;
            for (const auto& r : it->second)
                for (int t = -Radius; t <= Radius; ++t) {
                    int pt = t + r.qv - r.off;
                    if (std::abs(pt) <= Radius) arcs[i][Radius + t].push_back({(Win - r.L) * Range + Radius + pt, r.pr});
                }
        }
        for (int res = 0; res < 3; ++res) {
            for (int k = 0; k < Win && k <= static_cast<int>(names[i].size()); ++k) {
                string s = names[i].substr(names[i].size() - k);
                bool ce = (k == 0);
                for (char ch : AL) ce |= (sid.count(s + ch) != 0);
                if (!ce) continue;
                int qs = 0; for (char ch : s) qs += letter_q(ch);
                int pq = mod_pos(res - qs, 3);
                for (int t = -Radius; t <= Radius; ++t)
                    if (mod_pos(t + pq, 3) == 0) needed[i][res].push_back((Win - 1 - k) * Range + Radius + t);
            }
        }
    }

    auto step_c = [&](const vector<vector<Hist>>& cur, int ci) {
        vector<vector<Hist>> nxt(S * 3);
        int qs = letter_q(AL[ci]);
        for (int ix = 0; ix < S * 3; ++ix) {
            if (cur[ix].empty()) continue;
            int st = ix / 3, res = ix % 3;
            int ts = nst[st][ci], nres = (res + qs) % 3;
            const auto& req = needed[ts][nres];
            auto& dest = nxt[ts * 3 + nres];
            for (const auto& h : cur[ix]) {
                Hist z{};
                copy(h.begin() + Range, h.end(), z.begin());
                int base = (Win - 1) * Range;
                fill(z.begin() + base, z.end(), Inf);
                for (int t = -Radius; t <= Radius; ++t) if (mod_pos(t + nres, 3) == 0) {
                    int val = Inf;
                    for (auto arc : arcs[ts][Radius + t]) if (h[arc.prev] != Inf) val = min(val, int(h[arc.prev]) + arc.pr);
                    z[base + Radius + t] = static_cast<int16_t>(val > 70 ? Inf : max(-12, val));
                }
                if (any_of(dest.begin(), dest.end(), [&](const Hist& o) { return dom(o, z, req); })) continue;
                dest.erase(remove_if(dest.begin(), dest.end(), [&](const Hist& o) { return dom(z, o, req); }), dest.end());
                dest.push_back(z);
            }
        }
        return nxt;
    };

    auto merge_into = [&](vector<vector<Hist>>& dst_all, const vector<vector<Hist>>& add) {
        for (int ix = 0; ix < S * 3; ++ix) {
            if (add[ix].empty()) continue;
            const auto& req = needed[ix / 3][ix % 3];
            auto& dest = dst_all[ix];
            for (const auto& z : add[ix]) {
                if (any_of(dest.begin(), dest.end(), [&](const Hist& o) { return dom(o, z, req); })) continue;
                dest.erase(remove_if(dest.begin(), dest.end(), [&](const Hist& o) { return dom(z, o, req); }), dest.end());
                dest.push_back(z);
            }
        }
    };

    array<vector<vector<Hist>>, 7> layer, snap68;
    for (int ml = 0; ml <= 6; ++ml) layer[ml].resize(S * 3);
    Hist init; init.fill(Inf); init[(Win - 1) * Range + Radius] = 0;
    layer[0][sid.at("") * 3 + 0].push_back(init);

    auto relax_M = [&]() {
        for (int ml = 0; ml < 6; ++ml) merge_into(layer[ml + 1], step_c(layer[ml], K - 1));
    };
    relax_M();

    for (int m = 1; m <= 74; ++m) {
        array<vector<vector<Hist>>, 7> nxt;
        for (int ml = 0; ml <= 6; ++ml) {
            nxt[ml].resize(S * 3);
            for (int c = 0; c < K - 1; ++c) merge_into(nxt[ml], step_c(layer[ml], c));
        }
        layer.swap(nxt);
        relax_M();
        // Record the worst attainable price at every eligible final coordinate.
        for (int ml = 0; ml <= 6; ++ml) {
            array<int, Range> maxima;
            maxima.fill(-999);
            for (int ix = 0; ix < S * 3; ++ix) {
                for (int t = -Radius; t <= Radius; ++t) if (mod_pos(t + ix % 3, 3) == 0) {
                    for (const auto& h : layer[ml][ix])
                        maxima[Radius+t] = max(maxima[Radius+t], int(h[(Win-1)*Range+Radius+t]));
                }
            }
            table << "H " << m << ' ' << ml;
            for (int price : maxima) table << ' ' << price;
            table << '\n';
        }
        if (m == 68) snap68 = layer;
    }

    for (int ml = 0; ml <= 6; ++ml)
        for (int ix = 0; ix < S * 3; ++ix)
            for (const auto& h : layer[ml][ix])
                REQUIRE(any_of(snap68[ml][ix].begin(), snap68[ml][ix].end(),
                               [&](const Hist& b) { return dom(b, h, needed[ix / 3][ix % 3]); }));
    cout << MOV_AL << " with up to six fixed marks: " << gram.size()
         << " dictionary words, " << S << " prefix states. All seven layers at 68 dominate 74." << endl;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const auto bank = load_and_verify_all();
    auto seeds = bank.ext_bcd;
    auto record = [&](const string& word, int e, int price) {
        auto& row = seeds[word];
        if (!row.count(e) || row[e] > price) row[e] = price;
    };
    for (const auto& [key, chart] : bank.chart_dict) record(key.first, key.second, verify_chart(chart));
    string word;
    int offset, price;
    while (cin >> word >> offset >> price) record(word, offset, price);
    const auto d9 = build_exact_ball9();
    const auto b9 = bfs_packed_dist(9, 5), b10 = bfs_packed_dist(10, 5), b11 = bfs_packed_dist(11, 5);
    for (const string alphabet : {"ABC", "BCD"}) {
        ofstream table(string(argv[1]) + "/" + alphabet + ".txt");
        REQUIRE(table.good());
        companion_bounds(alphabet, seeds, d9, b9, b10, b11, table);
        REQUIRE(table.good());
    }
}
