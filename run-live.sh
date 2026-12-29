#!/bin/bash
# Hail so far today: every 30 minutes on the mini. About a second of work, so it does not take build-lock.
# Shares work/publish with run-daily.sh, so the two take turns through work/publish.lock.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
export HAILMAP_ROOT="$ROOT" PATH="/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin"
mkdir -p "$ROOT/work/logs"; LOG="$ROOT/work/logs/live.txt"
[ -f "$LOG" ] && tail -n 400 "$LOG" > "$LOG.new" && mv "$LOG.new" "$LOG"
exec >>"$LOG" 2>&1
cd "$ROOT"; PUB="$ROOT/work/publish"
[ -d "$PUB/.git" ] || { echo "FAIL no publish folder yet, run-daily.sh makes it"; exit 1; }
"$ROOT/.venv/bin/python" live.py || { echo "FAIL live $(date)"; exit 1; }
"$ROOT/lock.sh" "$PUB" bash -c '
  cd "$0" && git pull -q --ff-only origin gh-pages; cp "$1/site/data/live.json" data/live.json && git add data/live.json
  git diff --cached --quiet && exit 0
  git commit -q -m "Hail so far today" && git push -q origin gh-pages' "$PUB" "$ROOT" || { echo "FAIL publish $(date)"; exit 1; }
echo "OK $(date)"
