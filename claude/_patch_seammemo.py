# memo of the closing lines of one seam: the least number of moves of a line depends only on the seam and on the rows
# of the state (their letters, steps and progress), not on the function.  Each line is searched only as far as the
# credit of the asking state allows; the memo keeps what is known (found with M moves, or no solution with at most
# lo moves, or the node limit was hit at undec moves).
# (executed by mk_seamtest7.py with rep() and s in scope)
rep("        int tested = 0, passed = 0, failed = 0, und = 0; std::string firstfail; Solver S;",
    "        int tested = 0, passed = 0, failed = 0, und = 0; std::string firstfail; Solver S;\n"
    "        struct MV { int M = -1, lo = -1, undec = 1000000, N = 0; int rk[64]; bool built = false, noline = false; };\n"
    "        std::unordered_map<std::string, MV> memo;\n"
    "        auto ask = [&](MV &v, int tmax) -> int {      // least moves if at most tmax, -1 if not, -2 undecided\n"
    "            if (v.noline) return -1; if (v.M >= 0) return v.M <= tmax ? v.M : -1; if (tmax <= v.lo) return -1; if (tmax >= v.undec) return -2;\n"
    "            int r = S.solve(v.rk, v.N, tmax, NODES); if (r >= 0) { v.M = r; return r; } if (r == -1) { v.lo = tmax; return -1; } v.undec = tmax; return -2; };")
rep("                int rk[64]; int N = build_line(s, rowc, rowg, rowp, r, rk); if (N < 0) continue;\n"
    "                int tmax = (pv.second + s.cred) / 3; int M = S.solve(rk, N, tmax, NODES);\n"
    "                if (M == -2) { undecided = true; continue; }\n"
    "                if (M >= 0) { res = pv.second + s.cred - 3 * M; break; } }",
    "                std::string mk(f.ctx.begin(), f.ctx.begin() + r); mk += (char)124; mk += pv.first; MV &v = memo[mk];\n"
    "                if (!v.built) { v.built = true; v.N = build_line(s, rowc, rowg, rowp, r, v.rk); if (v.N < 0) v.noline = true; }\n"
    "                int M = ask(v, (pv.second + s.cred) / 3);\n"
    "                if (M == -2) { undecided = true; continue; }\n"
    "                if (M >= 0) { res = pv.second + s.cred - 3 * M; break; } }")
rep("                    int rk[64]; int N = build_line(s, rowh, rowg, rowp, 0, rk, K - 2, a, K - 1, b); if (N < 0) continue;\n"
    "                    int cred = v[4] + s.cred; if (cred < 0) continue; int M = S.solve(rk, N, cred / 3, NODES); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }",
    "                    std::string mk; mk += (char)98; mk += (char)(48 + a); mk += (char)(48 + b); MV &mv = memo[mk];\n"
    "                    if (!mv.built) { mv.built = true; mv.N = build_line(s, rowh, rowg, rowp, 0, mv.rk, K - 2, a, K - 1, b); if (mv.N < 0) mv.noline = true; }\n"
    "                    int cred = v[4] + s.cred; if (cred < 0) continue; int M = ask(mv, cred / 3); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }")
rep("                    int rc[2] = { b, 0 }, rg[2] = { ly % 3, 0 }, rp[2] = { 0, 0 }; int rk[64]; int N = build_line(s, rc, rg, rp, 1, rk, K - 1, a); if (N < 0) continue;\n"
    "                    int cred = v[3] + s.cred; if (cred < 0) continue; int M = S.solve(rk, N, cred / 3, NODES); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }",
    "                    std::string mk; mk += (char)99; mk += (char)(48 + ly); mk += (char)(48 + a); mk += (char)(48 + b); MV &mv = memo[mk];\n"
    "                    if (!mv.built) { mv.built = true; int rc[2] = { b, 0 }, rg[2] = { ly % 3, 0 }, rp[2] = { 0, 0 }; mv.N = build_line(s, rc, rg, rp, 1, mv.rk, K - 1, a); if (mv.N < 0) mv.noline = true; }\n"
    "                    int cred = v[3] + s.cred; if (cred < 0) continue; int M = ask(mv, cred / 3); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }")
