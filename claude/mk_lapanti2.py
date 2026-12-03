"""Builds lapanti2.cpp from lapanti.cpp: sets are kept as their maximal elements under "can be reached by internal
moves", and a set T is dropped if the maximal elements of a kept set all lie in the closure of T."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapanti.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)
a = s.index("    auto offer = [&](std::vector<int> &set, int lh, int gr, int depth, int parent, int letter) {")
b = s.index("    // the seed\n")
new_offer = (
"    std::vector<int> memb; int stamp2 = 0;\n"
"    auto offer = [&](std::vector<int> &set, int lh, int gr, int depth, int parent, int letter) {\n"
"        made++;\n"
"        if (set.empty()) { dead++; if (firstdead < 0) { Node n; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter; nodes.push_back(n); firstdead = (int)nodes.size() - 1; } return; }\n"
"        // one traversal of the closure; a member that is reached from another member is not maximal\n"
"        stampv++; stamp2++;\n"
"        if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);\n"
"        if (memb.size() < markv.size()) memb.resize(markv.size(), 0);\n"
"        for (int x : set) memb[x] = stamp2;\n"
"        std::vector<int> stack, maxel; std::vector<char> nonmax;\n"
"        std::unordered_set<int> lost;\n"
"        for (int root : set) {\n"
"            if (markv[root] == stampv) { lost.insert(root); continue; }\n"
"            markv[root] = stampv; stack.push_back(root);\n"
"            while (!stack.empty()) { int x = stack.back(); stack.pop_back(); ensure(x);\n"
"                if (markv.size() < cfgs.size() + 16) { markv.resize(cfgs.size() * 2 + 1024, 0); memb.resize(markv.size(), 0); }\n"
"                for (int y : jsucc[x]) { if (memb[y] == stamp2 && y != root) lost.insert(y); if (markv[y] != stampv) { markv[y] = stampv; stack.push_back(y); } } }\n"
"        }\n"
"        for (int x : set) if (!lost.count(x)) maxel.push_back(x);\n"
"        std::sort(maxel.begin(), maxel.end());\n"
"        int ci = clsid(lh, gr, depth);\n"
"        for (int v : cls[ci]) { bool all = true; for (int x : nodes[v].set) if (markv[x] != stampv) { all = false; break; } if (all) { dropped++; return; } }\n"
"        Node n; n.set = maxel; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter;\n"
"        nodes.push_back(std::move(n)); int id = (int)nodes.size() - 1; cls[ci].push_back(id); q.push_back(id);\n"
"        if (maxel.size() > maxset) maxset = maxel.size();\n"
"        if (gr == BMOD && depth >= MINW) { bool ok = false; for (int x : nodes[id].set) if (completable(x)) { ok = true; break; } if (!ok) { bad++; if (firstbad < 0) firstbad = id; } }\n"
"    };\n")
s = s[:a] + new_offer + s[b:]
rep("usage: lapanti BMOD", "usage: lapanti2 BMOD", 2)
open(W + "lapanti2.cpp", "w", encoding="utf-8").write(s)
print("written lapanti2.cpp")
