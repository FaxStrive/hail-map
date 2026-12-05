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

## Mini install (once)

    git clone https://github.com/FaxStrive/hail-map.git ~/hailmap
    /opt/homebrew/bin/python3.12 -m venv ~/hailmap/.venv
    ~/hailmap/.venv/bin/pip install numpy scipy matplotlib pillow pyshp
    cp ~/hailmap/com.nbm.hailmap.plist ~/Library/LaunchAgents/
    launchctl load ~/Library/LaunchAgents/com.nbm.hailmap.plist

Runs 05:40 Pacific (the radar day is posted around 04:00 Pacific). Logs: `~/hailmap/work/logs/`.
The first run downloads every day since Jun 2 and draws everything (about an hour); later runs take minutes.
Stop it: `launchctl unload ~/Library/LaunchAgents/com.nbm.hailmap.plist`.
