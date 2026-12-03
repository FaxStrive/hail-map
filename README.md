# Hail map

Where hail hit in the US since Jun 2 2026, from free NOAA data, updated every morning.
Live: https://faxstrive.github.io/hail-map/

- `hailmap.py fetch` downloads NOAA MRMS hail size (MESH, 1 km radar estimate) and SPC storm reports.
- `hailmap.py build` drops radar glitches and specks, marks swaths confirmed by a storm report within 40 km,
  draws smooth storm paths per day and per month, and scores every county. Output goes to `site/data`.
- `run-daily.sh` runs both on the mini (build under build-lock), then commits `site/` to the `gh-pages`
  branch, which GitHub Pages serves.

## Mini install (once)

    git clone https://github.com/FaxStrive/hail-map.git ~/hailmap
    /opt/homebrew/bin/python3.12 -m venv ~/hailmap/.venv
    ~/hailmap/.venv/bin/pip install numpy scipy matplotlib pillow
    cp ~/hailmap/com.nbm.hailmap.plist ~/Library/LaunchAgents/
    launchctl load ~/Library/LaunchAgents/com.nbm.hailmap.plist

Runs 05:40 Pacific (the radar day is posted around 04:00 Pacific). Logs: `~/hailmap/work/logs/`.
The first run downloads every day since Jun 2 and draws everything (about an hour); later runs take minutes.
Stop it: `launchctl unload ~/Library/LaunchAgents/com.nbm.hailmap.plist`.
