#!/bin/bash
D="C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/r23v"
for i in $(seq 1 240); do if grep -q "^exit" "$D/read_r1.out"; then break; fi; sleep 10; done
tail -2 "$D/read_r1.out" | cut -c1-140
"C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/dump_reduce.exe" "$D/dump_r1.txt" "$D/dump_r1_red.txt" 1
SEAM_FACTORS="$D/alive_0.txt" SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=30 "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/seamtest8e.exe" "$D/dump_r1_red.txt" "$D/seam_r1.txt" 23 6 200 300000 1 > "$D/seam_r1.out" 2>&1
tail -1 "$D/seam_r1.out" | cut -c1-200
C:/Users/USER/cayley/.venv/Scripts/python.exe "$D/cover_check4.py" "$D/seam_r1.txt" 23 6 2 4 "$D/alive_0.txt" "$D/alive_1.txt" 2>&1 | grep -v "^    " | cut -c1-200 | head -6
wc -l "$D/alive_1.txt" | cut -c1-12
echo finished
