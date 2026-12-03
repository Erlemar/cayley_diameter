#!/bin/bash
# shuts the machine down when no search or test process is left (checked every 5 minutes, after a first wait of 20 minutes)
sleep 1200
while true; do
  n=$(ps -eo cmd | grep -E '^(\./thin1|/home/and-l/thin1|/home/and-l/profauto|/home/and-l/seamtest)' | wc -l)
  if [ "$n" -eq 0 ]; then
    echo "$(date -u) no search process left, shutting down" >> /home/and-l/watchdog3.log
    sudo shutdown -h now
    exit 0
  fi
  sleep 300
done
