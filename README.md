# Hail map

Where hail hit in the US since Jun 2 2026, from free NOAA data, updated every morning.
Live: https://faxstrive.github.io/hail-map/

- `hailmap.py fetch` downloads NOAA MRMS hail size (MESH, 1 km radar estimate) and SPC storm reports.
- `hailmap.py build` drops radar glitches and specks, marks swaths confirmed by a storm report within 40 km,
  draws smooth storm paths per day and per month, and scores every county. Output goes to `site/data`.
- ZIP codes: Census ZIP code areas (ZCTA 2020) on the same grid; each storm day lists every ZIP with 1 in or larger
  hail in `site/data/z/<day>.json`, shown on the map with copy buttons for ad targeting. Open a day: `?day=YYYYMMDD`.
- `hailmap.py alerts` checks the newest days against the areas in `work/alerts.json` (kept off this public repo):
  `[{"name": "...", "lat": 34.2, "lon": -77.9, "radius_mi": 50, "min_in": 1.0, "deliver": "log"}]`.
  Only `log` delivery is built: the message is written to `work/alerts/` and the run log; nothing is sent.
  Dry run for a past day: `hailmap.py alerts --day 20260821`.
- `run-daily.sh` runs all three on the mini (build under build-lock), then commits `site/` to the `gh-pages`
  branch, which GitHub Pages serves.

- Radar faults: `radar_fault` in `hailmap.py` drops shapes that cannot be hail (over 8 in, mostly 2 in or more with no
  storm report near, circle edges, and the Reno radar's streaks over Nevada). The numbers behind it are in the comment.
- Today: `live.py` reads NOAA's 30 minute files since 12Z and writes `site/data/live.json`. `run-live.sh` publishes it every
  30 minutes (`com.nbm.hailmap-live.plist`). `live.py --replay 20261205` rebuilds a past day; it matches the daily map.
- Two years: the map publishes a rolling two years, since roofers work recent storms. Days before the daily map come from
  `history.py keep <year>`, then `draw 90` until it stops exiting 4, `score` and `export`, each under its own build-lock. Output: more
  days in `site/data/d` and `z`, and `history.json` (the list). `run-daily.sh` runs `history.py recent` each morning: it drops
  days over two years old and refreshes `zip/<first 3 digits>.json` (hail days per ZIP code) and `year.webp` (the last 12 months).
- `lock.sh` keeps the daily and the half hour job from publishing at the same time.

## Mini install (once)

    git clone https://github.com/FaxStrive/hail-map.git ~/hailmap
    /opt/homebrew/bin/python3.12 -m venv ~/hailmap/.venv
    ~/hailmap/.venv/bin/pip install numpy scipy matplotlib pillow pyshp
    cp ~/hailmap/com.nbm.hailmap.plist ~/Library/LaunchAgents/
    launchctl load ~/Library/LaunchAgents/com.nbm.hailmap.plist

Runs 05:40 Pacific (the radar day is posted around 04:00 Pacific). Logs: `~/hailmap/work/logs/`.
The first run downloads every day since Jun 2 and draws everything (about an hour); later runs take minutes.
Stop it: `launchctl unload ~/Library/LaunchAgents/com.nbm.hailmap.plist`.
