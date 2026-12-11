#!/bin/bash
# 峰值 RSS（KiB）与墙钟时间，仿 /usr/bin/time -v 的关键两项。
"$@" >/dev/null 2>&1 &
pid=$!
peak=0
while kill -0 $pid 2>/dev/null; do
  rss=$(awk '/VmHWM/{print $2}' /proc/$pid/status 2>/dev/null)
  [ -n "$rss" ] && [ "$rss" -gt "$peak" ] && peak=$rss
  sleep 0.01
done
wait $pid; rc=$?
echo "exit=$rc peak_RSS_MiB=$(awk "BEGIN{printf \"%.2f\", $peak/1024}")"
