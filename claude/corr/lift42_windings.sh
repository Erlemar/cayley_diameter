#!/bin/bash
# All twenty sign assignments of the six marks (three at +21, three at -21), second child word, extras 39..47.
D=/home/and-l/corr/w42; mkdir -p $D
python3 -I - <<'EOF'
import json, itertools
J = json.load(open("/home/and-l/corr/c42.json", encoding="utf-8"))
for pos in itertools.combinations(range(6), 3):
    K = dict(J); K["mark_displacements"] = [21 if i in pos else -21 for i in range(6)]
    json.dump(K, open("/home/and-l/corr/w42/c42_%s.json" % "".join(map(str, pos)), "w", encoding="utf-8"))
EOF
ls $D/c42_*.json | xargs -P 20 -I {} sh -c 'b=$(basename {} .json); ulimit -v 9000000; python3 -I /home/and-l/corr/lift42.py {} wave_child_word 39 47 20000000 /home/and-l/corr/w42/word_$b.txt > /home/and-l/corr/w42/$b.out 2>&1'
echo ALLDONE > $D/done.txt
