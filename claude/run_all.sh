#!/bin/bash
# Driver for the exhaustive BFS runs on the GCP VM: n=14 then n=15, results to GCS, then power off.
cd /home/and-l/w4 || exit 1
B=gs://wrapped4-bfs-0977634337
(
  while true; do
    gcloud storage cp out/*.log $B/progress/ > /dev/null 2>&1
    gcloud storage cp out/*_hist_partial.txt $B/progress/ > /dev/null 2>&1
    sleep 240
  done
) &
UP=$!
echo "start n14 $(date -u +%FT%TZ)" >> out/driver.log
./bfs3 14 out/n14 > out/n14.log 2>&1
echo "done n14 rc=$? $(date -u +%FT%TZ)" >> out/driver.log
gcloud storage cp out/n14* $B/n14/ > /dev/null 2>&1
echo "start n15 $(date -u +%FT%TZ)" >> out/driver.log
./bfs3 15 out/n15 > out/n15.log 2>&1
echo "done n15 rc=$? $(date -u +%FT%TZ)" >> out/driver.log
gcloud storage cp out/n15* $B/n15/ > /dev/null 2>&1
kill $UP
gcloud storage cp out/*.log $B/progress/ > /dev/null 2>&1
echo "uploaded, powering off $(date -u +%FT%TZ)" >> out/driver.log
gcloud storage cp out/driver.log $B/progress/ > /dev/null 2>&1
sudo poweroff
