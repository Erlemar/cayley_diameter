#!/bin/bash
# Pack the 22-site certificates in `cases 22` order, the unresolved masks with their status, and the verifier log.
O=/home/and-l/corr/sixmark22; P=/home/and-l/corr/sixpack; rm -rf $P; mkdir -p $P
bash /home/and-l/corr/sixmark_verify_all_u.sh
python3 -I - <<'EOF'
import json, os
O = "/home/and-l/corr/sixmark22"; P = "/home/and-l/corr/sixpack"
cases = [json.loads(l) for l in open(O + "/remaining22.jsonl", encoding="utf-8")]
out = open(P + "/CLAUDE_six_mark_22_certificates.jsonl", "w", encoding="utf-8")
un = open(P + "/CLAUDE_six_mark_22_unresolved.jsonl", "w", encoding="utf-8")
nc = nu = 0; cost = {}
for i, c in enumerate(cases):
    f = O + "/cert/%d.json" % i
    if os.path.exists(f):
        j = json.loads(open(f, encoding="utf-8").read().strip().splitlines()[-1])
        assert j["marks"] == c["marks"] and j["n"] == 22
        vf = O + "/ver/%d.txt" % i
        if not os.path.exists(vf):
            import subprocess
            r = subprocess.run(["python3", "-B", "-W", "error", "verify_claude_six_mark_cut.py", "verify", f], cwd="/home/and-l/codex/sixmark", capture_output=True, text=True)
            open(vf, "w", encoding="utf-8").write(r.stdout + r.stderr)
        v = open(vf, encoding="utf-8").read().strip()
        assert v.startswith("Verified universal cost"), (i, v)
        j["case_index"] = i; j["rank"] = c.get("rank"); j["h"] = c.get("h"); j["verified_cost"] = int(v.split()[-1])
        cost[j["verified_cost"]] = cost.get(j["verified_cost"], 0) + 1
        out.write(json.dumps(j) + "\n"); nc += 1
    else:
        st = {}
        for d, name in (("out", "pass1"), ("out2", "pass2"), ("out5", "pass3_cpython"), ("out6", "pass3"), ("out7", "pass4"), ("out8", "pass5")):
            g = O + "/%s/%d.out" % (d, i)
            if os.path.exists(g):
                t = open(g, encoding="utf-8", errors="replace").read()
                rows = [x for x in t.splitlines() if x.startswith("n 22")]
                st[name] = {"candidate_rows_in_counting_bound": int(rows[0].rsplit(":", 1)[1]) if rows else None,
                            "verdict": "no certificate found" if "NO certificate" in t else ("running or cut off" if "certificate:" not in t else "found")}
        un.write(json.dumps({"n": 22, "case_index": i, "rank": c.get("rank"), "h": c.get("h"), "marks": c["marks"], "status": st}) + "\n"); nu += 1
print("cases %d, certificates %d, unresolved %d, verified costs %s" % (len(cases), nc, nu, sorted(cost.items())))
EOF
cp /home/and-l/corr/sixmark5.py $P/sixmark.py; tail -12 $O/log.txt > $P/log_tail.txt
( cd $P && sha256sum CLAUDE_six_mark_22_certificates.jsonl CLAUDE_six_mark_22_unresolved.jsonl sixmark.py > SHA256SUMS && tar cJf /home/and-l/corr/CLAUDE_six_mark_22.tar.xz . )
ls -la /home/and-l/corr/CLAUDE_six_mark_22.tar.xz | cut -c25-60; cat $P/SHA256SUMS
