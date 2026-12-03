// dump_reduce: makes a dump of profauto (PROF_DUMP) smaller for the closing tests.
// A function g makes a function f redundant when the context of g is a beginning of the context of f (newest letter
// first), the tags agree (or tags are ignored), and f has every entry of g (state, front value) with at least its
// credit: a closing test that passes for g passes for f.  Identical lines are merged first.
// usage: dump_reduce in out [ignore tags = 0]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
struct Fn { int tag; std::string ctx; std::string depth; std::vector<std::pair<std::string, int> > ent; std::string line; bool dead = false; };
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: dump_reduce in out [ignore tags]%c", 10); return 1; }
    int notag = argc > 3 ? atoi(argv[3]) : 0;
    FILE *fi = fopen(argv[1], "r"); if (!fi) { fprintf(stderr, "cannot open the input%c", 10); return 1; }
    std::vector<Fn> fns; std::unordered_map<std::string, int> seen; size_t nlines = 0;
    std::string buf; std::vector<char> chunk(1 << 22);
    while (true) { buf.clear(); bool got = false;
        while (fgets(chunk.data(), (int)chunk.size(), fi)) { got = true; buf += chunk.data(); if (!buf.empty() && buf.back() == 10) break; }
        if (!got) break; while (!buf.empty() && (buf.back() == 10 || buf.back() == 13)) buf.pop_back(); if (buf.empty()) continue; nlines++;
        Fn f; size_t p = 0; std::vector<std::string> tok; while (p < buf.size()) { size_t q = buf.find(' ', p); if (q == std::string::npos) q = buf.size(); if (q > p) tok.push_back(buf.substr(p, q - p)); p = q + 1; }
        if (tok.size() < 3) continue; f.tag = notag ? 0 : atoi(tok[0].c_str()); f.ctx = tok[1] == "-" ? "" : tok[1]; f.depth = tok[2];
        for (size_t i = 3; i < tok.size(); i++) { size_t c = tok[i].rfind(':'); if (c == std::string::npos) continue; f.ent.push_back(std::make_pair(tok[i].substr(0, c), atoi(tok[i].c_str() + c + 1))); }
        std::sort(f.ent.begin(), f.ent.end());
        std::string key = std::to_string(f.tag) + " " + f.ctx; for (auto &e : f.ent) { key += ' '; key += e.first; key += ':'; key += std::to_string(e.second); }
        if (seen.count(key)) continue; seen[key] = 1; f.line = buf; fns.push_back(f); }
    fclose(fi); { std::unordered_map<std::string, int>().swap(seen); }
    // group by (tag, context)
    std::map<std::pair<int, std::string>, std::vector<int> > by; for (size_t i = 0; i < fns.size(); i++) by[std::make_pair(fns[i].tag, fns[i].ctx)].push_back((int)i);
    auto leq = [&](const Fn &g, const Fn &f) -> bool {      // every entry of g is in f with at least its credit
        size_t j = 0; for (auto &e : g.ent) { while (j < f.ent.size() && f.ent[j].first < e.first) j++; if (j == f.ent.size() || f.ent[j].first != e.first || f.ent[j].second < e.second) return false; } return true; };
    // order: shorter contexts first, then fewer entries; a function is dropped when an earlier kept one makes it redundant
    std::vector<int> order(fns.size()); for (size_t i = 0; i < fns.size(); i++) order[i] = (int)i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { if (fns[a].ctx.size() != fns[b].ctx.size()) return fns[a].ctx.size() < fns[b].ctx.size(); return fns[a].ent.size() < fns[b].ent.size(); });
    std::map<std::pair<int, std::string>, std::vector<int> > kept; size_t nk = 0;
    for (int id : order) { Fn &f = fns[id]; bool red = false;
        for (size_t d = 0; d <= f.ctx.size() && !red; d++) { auto it = kept.find(std::make_pair(f.tag, f.ctx.substr(0, d))); if (it == kept.end()) continue; for (int g : it->second) if (leq(fns[g], f)) { red = true; break; } }
        if (red) { f.dead = true; continue; }
        kept[std::make_pair(f.tag, f.ctx)].push_back(id); nk++; }
    FILE *fo = fopen(argv[2], "w"); for (auto &f : fns) if (!f.dead) { if (notag) { size_t sp = f.line.find(' '); fprintf(fo, "0%s%c", f.line.c_str() + sp, 10); } else fprintf(fo, "%s%c", f.line.c_str(), 10); } fclose(fo);
    printf("lines %zu, different functions %zu, kept after removing redundant ones %zu%c", nlines, fns.size(), nk, 10);
    return 0;
}
