#!/bin/bash
# shuts the machine down when no solver run is left (checked every minute, after a first wait of 3 minutes)
sleep 180
while ps -eo cmd | grep -q '^\./thin1'; do sleep 60; done
sleep 120
if ps -eo cmd | grep -q '^\./thin1'; then exec /home/and-l/vm_watchdog.sh; fi
sudo shutdown -h now
