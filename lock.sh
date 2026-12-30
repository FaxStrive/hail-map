#!/bin/bash
# lock.sh <folder> <command...>: one publisher at a time. A lock left by a dead process is taken over.
L="$1.lock"; shift
for _ in $(seq 60); do
  if mkdir "$L" 2>/dev/null; then echo $$ > "$L/pid"; trap 'rm -f "$L/pid"; rmdir "$L"' EXIT; "$@"; exit $?; fi
  P=$(cat "$L/pid" 2>/dev/null); if [ -n "$P" ] && ! kill -0 "$P" 2>/dev/null; then rm -f "$L/pid"; rmdir "$L" 2>/dev/null; continue; fi
  sleep 5
done
echo "lock.sh: $L still held after 5 minutes"; exit 75
