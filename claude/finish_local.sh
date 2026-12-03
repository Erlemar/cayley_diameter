#!/bin/bash
W="C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20"; PY=C:/Users/USER/cayley/.venv/Scripts/python.exe
# mask 30
SEAM_FAILLIST="$W/r30/fail_v.txt" SEAM_FACTORS="$W/r30/alive_0.txt" SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=14 "$W/seamtest8g.exe" "$W/r30/dump_v_red.txt" "$W/r30/seam_v_all.txt" 30 6 40 100000 0 > "$W/r30/seam_v_all.out" 2>&1
echo "mask 30: $(head -1 "$W/r30/seam_v_all.out")"
$PY "$W/cover_ctx.py" "$W/r30/fail_v.txt" "$W/r30/alive_0.txt" 30 4 12 "$W/r30/_v12.txt" 2>&1 | head -2
$PY "$W/max_mean_g.py" "$W/r30/_v12.txt" | tail -1
# mask 59
$PY "$W/cover_check4.py" "$W/r59/seam_v_r0.txt" 59 6 2 4 - "$W/r59/alive_v0.txt" 2>&1 | grep -v "^    " | head -4
wc -l "$W/r59/alive_v0.txt"
$PY "$W/max_mean_g.py" "$W/r59/alive_v0.txt" | tail -1
SEAM_FAILLIST="$W/r59/fail_v.txt" SEAM_FACTORS="$W/r59/alive_v0.txt" SEAM_ANYTAG=1 SEG_T=4 OMP_NUM_THREADS=14 "$W/seamtest8g.exe" "$W/r59/dump_v_red.txt" "$W/r59/seam_v_all.txt" 59 6 40 100000 0 > "$W/r59/seam_v_all.out" 2>&1
echo "mask 59: $(head -1 "$W/r59/seam_v_all.out")"
$PY "$W/cover_ctx.py" "$W/r59/fail_v.txt" "$W/r59/alive_v0.txt" 59 4 12 "$W/r59/_v12.txt" 2>&1 | head -2
$PY "$W/max_mean_g.py" "$W/r59/_v12.txt" | tail -1
echo finished
