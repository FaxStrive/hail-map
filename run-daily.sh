#!/bin/bash
# Daily hail map update on the mini: fetch yesterday's NOAA data, rebuild under build-lock, publish to GitHub Pages.
# Install: see README.md. Logs: work/logs/. Each log ends with OK or FAIL.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
export HAILMAP_ROOT="$ROOT" PATH="/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin"
REMOTE=https://github.com/FaxStrive/hail-map.git
mkdir -p "$ROOT/work/logs"
LOG="$ROOT/work/logs/$(date +%Y%m%d-%H%M).log"
exec >>"$LOG" 2>&1
echo "start $(date)"
cd "$ROOT"
git pull -q --ff-only origin main || echo "WARN: git pull failed, running the local code"
PY="$ROOT/.venv/bin/python"
"$PY" -I hailmap.py fetch || { echo "FAIL fetch"; exit 1; }
BUILD_LOCK_WAIT=14400 "$HOME/agent-stack/bin/build-lock" "$PY" -I "$ROOT/hailmap.py" build || { echo "FAIL build"; exit 1; }
"$PY" -I hailmap.py alerts || echo "WARN alerts failed"   # log-only: writes work/alerts/, sends nothing

# publish: a gh-pages clone kept in work/publish gets the new site and one commit per day
PUB="$ROOT/work/publish"
if [ ! -d "$PUB/.git" ]; then
  rm -rf "$PUB"
  git clone -q --single-branch -b gh-pages "$REMOTE" "$PUB" 2>/dev/null || { mkdir -p "$PUB" && git -C "$PUB" init -q -b gh-pages && git -C "$PUB" remote add origin "$REMOTE"; }
fi
cd "$PUB"
git pull -q --ff-only origin gh-pages 2>/dev/null || true
rsync -a --delete --exclude .git "$ROOT/site/" "$PUB/" && touch .nojekyll
git add index.html data .nojekyll
if git diff --cached --quiet; then echo "OK nothing new $(date)"; exit 0; fi
git commit -q -m "Hail data through $(python3 -c 'import json;print(json.load(open("data/index.json"))["days"][-1]["d"])')" || { echo "FAIL commit"; exit 1; }
git push -q origin gh-pages || { echo "FAIL push"; exit 1; }
ls -t "$ROOT"/work/logs/*.log | tail -n +31 | xargs rm -f   # keep 30 logs
echo "OK $(date)"
