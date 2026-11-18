#!/bin/sh
# every 60 s: time, min/max MHz over P-core CPUs 0..14 (even), package temperature (C)
while true; do
  f=$(for c in 0 2 4 6 8 10 12 14; do cat /sys/devices/system/cpu/cpu$c/cpufreq/scaling_cur_freq; done | sort -n | awk 'NR==1{mn=$1} {mx=$1} END{printf "%d %d", mn/1000, mx/1000}')
  t=$(for z in /sys/class/thermal/thermal_zone*; do [ "$(cat $z/type)" = x86_pkg_temp ] && cat $z/temp; done | head -1)
  echo "$(date +%H:%M:%S) $f $((t/1000))"
  sleep 60
done
