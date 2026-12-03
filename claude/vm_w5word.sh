#!/bin/bash
# The 53-letter word on which the cheap width-five reading failed, under several settings (single-word credit game).
H=/home/and-l; X=$H/w5d; L=$X/word.log; : > $L
W=$(grep -a 'EMPTY after the word' $X/w5d63.out | tail -1 | sed 's/.*letters): //; s/  RESULT.*//' | tr ' ' '\n' | grep ';' | awk -F';' '{printf "%d", 3*($1-1)+$2}')
echo "word $W (${#W} letters)" >> $L
B0="SEG_T=5 PROF_BACKSUB=0 PROF_MINDEP=0 PROF_MACRO=$H/macro_table.txt PROF_VLOAN=30 PROF_ALPHA=63"
CHEAP="PROF_BONDONLY=1 PROF_DIRT=1 PROF_GMAX2=6"; STRONG="PROF_GCAP=0 PROF_GMAX2=4 PROF_DIRT=2"; COR="PROF_BLOCKS=1 PROF_FRONTSAFE=1"
t() { name=$1; c0=$2; shift 2; ( echo "$name start $c0: $(env $B0 PROF_WORD=$W "$@" timeout 3000 $H/profauto10b 16 10 5 30 $c0 2>&1 | tail -1 | rev | cut -c1-150 | rev)" >> $L ) & }
t cheap-corrected-gw 3 PROF_GW=1 $CHEAP $COR
t cheap-corrected-gw 4 PROF_GW=1 $CHEAP $COR
t cheap-blockfree-gw 3 PROF_GW=1 $CHEAP
t cheap-blocks-only-gw 3 PROF_GW=1 $CHEAP PROF_BLOCKS=1
t cheap-frontsafe-only-gw 3 PROF_GW=1 $CHEAP PROF_FRONTSAFE=1
t strong-corrected-gw 3 PROF_GW=1 $STRONG $COR
t strong-corrected-gw 4 PROF_GW=1 $STRONG $COR
t strong-blockfree-gw 3 PROF_GW=1 $STRONG
t strong-corrected-nogw 4 $STRONG $COR
t dirt2-bond-corrected-gw 3 PROF_GW=1 PROF_BONDONLY=1 PROF_DIRT=2 PROF_GMAX2=6 $COR
wait
echo "done $(date -u)" >> $L
