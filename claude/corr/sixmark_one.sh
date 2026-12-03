#!/bin/bash
# usage: sixmark_one.sh index marks slack   (wider family of common rows; verify with Codex's checker)
O=/home/and-l/corr/sixmark_pilot; rm -f $O/cert_$1.json
SIXMARK_SUBSETS=1 timeout 520 python3 -I /home/and-l/corr/sixmark.py 22 $2 $3 $O/cert_$1.json 2>&1 | cut -c1-330
if [ -f $O/cert_$1.json ]; then ( cd /home/and-l/codex/sixmark && python3 -B -W error verify_claude_six_mark_cut.py verify $O/cert_$1.json 2>&1 | tail -1 ); fi
