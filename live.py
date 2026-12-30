#!/usr/bin/env python3
"""Hail so far today, from NOAA's 30 minute radar files (a new one is posted every 2 minutes).
The live day is the one after the last day in the daily index, so the two never overlap.
  live.py                     refresh site/data/live.json
  live.py --replay 20261205   rebuild a past day from the same files, to compare with the daily result"""
import csv, datetime as dt, glob, json, os, re, sys, urllib.request
import numpy as np
import hailmap as H, side

ROOT = H.ROOT; SHARED = os.environ.get('HAILMAP_SHARED', ROOT)
BUCKET = 'https://noaa-mrms-pds.s3.amazonaws.com'; PRE = 'CONUS/MESH_Max_30min_00.50'
UTC = dt.timezone.utc

def listing(day):
    """Every posted file of one UTC day as {time: key}."""
    out, token = {}, ''
    while True:
        u = f'{BUCKET}/?list-type=2&max-keys=1000&prefix={PRE}/{day:%Y%m%d}/' + (f'&continuation-token={urllib.request.quote(token, safe="")}' if token else '')
        with urllib.request.urlopen(u, timeout=60) as r: s = r.read().decode()
        for k, t in re.findall(r'<Key>([^<]*?_(\d{8}-\d{6})\.grib2\.gz)</Key>', s): out[dt.datetime.strptime(t, '%Y%m%d-%H%M%S').replace(tzinfo=UTC)] = k
        m = re.search(r'<NextContinuationToken>([^<]+)<', s)
        if not m: return out
        token = m.group(1)

def pick(files, start, end):
    """One file per half hour plus the newest. A gap falls back to the nearest earlier file, and says so if none is close."""
    want, gaps, t = set(), [], start + dt.timedelta(minutes=30)
    have = sorted(x for x in files if start + dt.timedelta(minutes=28) <= x <= end)
    if not have: return [], []
    while t <= have[-1]:
        near = [x for x in have if t - dt.timedelta(minutes=10) <= x <= t]
        if near: want.add(near[-1])
        else: gaps.append(f'{t:%H:%M}')
        t += dt.timedelta(minutes=30)
    want.add(have[-1])
    return sorted(want), gaps

def main():
    H.LIVE = True
    replay = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == '--replay' else None
    idx = json.load(open(f'{SHARED}/site/data/index.json')); last = idx['days'][-1]['d']
    now = dt.datetime.now(UTC)
    day = replay or (dt.datetime.strptime(last, '%Y%m%d') + dt.timedelta(days=1)).strftime('%Y%m%d')
    start = dt.datetime.strptime(day, '%Y%m%d').replace(hour=12, tzinfo=UTC); end = min(start + dt.timedelta(days=1), now)
    out = f'{ROOT}/work/replay-{day}.json' if replay else f'{ROOT}/site/data/live.json'
    if now < start: H.log('live: the next hail day has not started'); return
    # clutter: the same rule as the daily map, from the days it has kept
    count = np.zeros((H.NY, H.NX), np.int16)
    for f in glob.glob(f'{SHARED}/work/kept/*.npz'):
        z = np.load(f); count[z['ys'].astype(int), z['xs'].astype(int)] += 1
    clutter = count >= H.CLUTTER
    w = side.use('live', SHARED); H.mk(w + '/slot')
    files = {**listing(start), **(listing(start + dt.timedelta(days=1)) if end.date() > start.date() else {})}
    use, gaps = pick(files, start, end)
    if not use: H.log('live: no radar files yet'); return
    full = np.zeros((H.NY, H.NX), np.float32); keep = set()
    for t in use:
        sp = f'{w}/slot/{t:%Y%m%d-%H%M%S}.npz'; keep.add(sp)
        if not os.path.exists(sp):
            gz = f'{w}/mesh/slot.grib2.gz'
            if not H.download(f'{BUCKET}/{files[t]}', gz): raise RuntimeError(f'listed but not served: {files[t]}')
            d = H.read_grid(gz); os.remove(gz); ys, xs = np.nonzero(d >= H.TH)
            np.savez_compressed(sp, ys=ys.astype(np.int16), xs=xs.astype(np.int16), v=d[ys, xs].astype(np.float32))
        z = np.load(sp); ys, xs = z['ys'].astype(int), z['xs'].astype(int); full[ys, xs] = np.maximum(full[ys, xs], z['v'])
    if not replay:
        for f in glob.glob(w + '/slot/*.npz'):
            if f not in keep: os.remove(f)
    H.keep_grid(day, full, H.land_mask())
    sp = f'{w}/spc/{day}.csv'; got = H.download(H.SPC_URL.format(y=f'{start:%y%m%d}'), sp)
    if not got: open(sp, 'w').write(H.SPC_HEADER)
    reps = H.read_reports([day])
    H.draw_day(0, day, clutter, reps); info = json.loads(str(np.load(f'{w}/proc/{day}.npz')['info']))
    H.score_counties([day], [info], clutter); info['zips1'] = H.score_zips([day], clutter)[0]
    rd = lambda p, d: json.load(open(p)) if os.path.exists(p) else d
    H.dump({'day': info, 'through': f'{use[-1]:%Y-%m-%dT%H:%MZ}', 'updated': f'{now:%Y-%m-%dT%H:%MZ}', 'reports': len(reps),
            'zips': rd(f'{H.OUT}/z/{day}.json', []), 'shape': rd(f'{H.OUT}/d/{day}.json', {})}, out)
    H.log(f'live: {day} through {use[-1]:%H:%M}Z, {len(use)} files, {info["zips1"]} ZIPs at 1 in or more, {len(reps)} reports', f'gaps: {gaps}' if gaps else '')

if __name__ == '__main__': main()
