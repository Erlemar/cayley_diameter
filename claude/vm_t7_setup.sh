#!/bin/bash
# CL-21-3-7: install Codex's package on w4dfc and run its checks
C=/home/and-l/codex
( cd $C && python3 -m zipfile -e t7.zip . && python3 -m zipfile -e t7r.zip . )
( cd $C/shift10
  cut -c1-500 TRIPLE7.md
  echo "--- check";   python3 -B triple7.py check   2>&1 | tail -3 | cut -c1-300
  echo "--- prepare"; python3 -B triple7.py prepare 2>&1 | tail -3 | cut -c1-300
  echo "--- control"; python3 -B triple7.py control 2>&1 | tail -3 | cut -c1-300
  echo "receipts $(ls triple7-receipts | wc -l), heavy jobs $(wc -w < triple7-heavy.txt)" )
echo "crossing pids: $(pgrep -x profauto10g | tr '\n' ' ')"
