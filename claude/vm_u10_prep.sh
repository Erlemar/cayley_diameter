#!/bin/bash
# Extract Codex's unique +10 driver and show its commands.
C=/home/and-l/codex
sed -n 1,12p /home/and-l/vm_f4t_8910_u.sh | cut -c1-260
mkdir -p $C/u10
( cd $C/u10 && python3 -m zipfile -e ../u10.zip . )
U=$C/u10/odd_strict_and_even_triple_proofs
grep -n -i "unique" $U/README.md | cut -c1-500
ls $U | head -60 | tr "\n" " "; echo
free -g | sed -n 2p | cut -c1-40
ps -eo rss,cmd | grep "[p]hysical-search" | wc -l
