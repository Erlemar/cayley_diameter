#!/bin/bash
H=/home/and-l
sudo mkdir -p $H && sudo chown $(whoami) $H
cp /tmp/profauto9x.cpp /tmp/seamtest8.cpp /tmp/dump_reduce.cpp /tmp/macro_table.txt /tmp/vm_run_all.sh $H/
for f in cover_check4 seam_lib4 cover_ctx max_mean_g; do cp /tmp/_vm_$f.py $H/$f.py; done
sudo apt-get update -q > /tmp/apt.log 2>&1; sudo apt-get install -y -q g++ python3-numpy >> /tmp/apt.log 2>&1
g++ -O2 -fopenmp -o $H/profauto9p $H/profauto9x.cpp 2>&1 | grep -i error | head -3
g++ -O2 -fopenmp -o $H/seamtest8g $H/seamtest8.cpp 2>&1 | grep -i error | head -3
g++ -O2 -o $H/dump_reduce $H/dump_reduce.cpp 2>&1 | grep -i error | head -3
chmod +x $H/vm_run_all.sh; ls -la $H/profauto9p $H/seamtest8g $H/dump_reduce | cut -c20-80
python3 -c 'import numpy; print(numpy.__version__)'; whoami; nproc
( nohup $H/vm_run_all.sh > /dev/null 2>&1 < /dev/null & )
sudo shutdown -h +2880 2>&1 | tail -1
sleep 20; cat $H/p30/pipeline.log; ps -eo nlwp,args | grep profauto9p | grep -v grep | cut -c1-60
