#!/bin/bash
# Called by run-daily.sh under lock.sh: copy site/ into the gh-pages clone and push it. Exit 3 = nothing new.
cd "$PUB"
git pull -q --ff-only origin gh-pages 2>/dev/null || true
rsync -a --delete --exclude .git "$ROOT/site/" "$PUB/" && touch .nojekyll
git add index.html data .nojekyll
if git diff --cached --quiet; then exit 3; fi
git commit -q -m "Hail data through $(python3 -c 'import json;print(json.load(open("data/index.json"))["days"][-1]["d"])')" || { echo "FAIL commit"; exit 1; }
git push -q origin gh-pages || { echo "FAIL push"; exit 1; }
