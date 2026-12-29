#!/usr/bin/env python3
"""Hail days before the daily map starts: 2020-10-14 (first NOAA file) to the day before hailmap.START.
  history.py keep 2023     download and keep one year (radar files are removed once read)
  history.py draw 90       paths for up to 90 days that have none yet; exit 4 means more to do, so run it again
  history.py score         ZIP codes and the index for every kept day
  history.py year 2023     the whole year in one file, for its picture
  history.py export        copy the days with 1 in or larger hail into site/data, with one list of them (history.json)
  history.py zips          one small file per 3 digit ZIP area with every hail day, history and daily map together"""
import collections, datetime as dt, glob, json, os, shutil, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import hailmap as H, side

FIRST = dt.date(2020, 10, 14); LAST = H.START - dt.timedelta(days=1)
SHARED = os.environ.get('HAILMAP_SHARED', H.ROOT); SITE = f'{H.ROOT}/site/data'
TIMES = ('120000', '123000', '113000')
_rdp = H.rdp

def all_days(year=None):
    d, out = FIRST, []
    while d <= LAST:
        if year is None or d.year == year: out.append(d.strftime('%Y%m%d'))
        d += dt.timedelta(days=1)
    return out

def keep(year):
    w = side.use('history', SHARED); land = H.land_mask(); t0 = time.time()
    todo = [d for d in all_days(year) if not os.path.exists(f'{w}/kept/{d}.npz')]
    def get(d):
        nxt = (dt.datetime.strptime(d, '%Y%m%d') + dt.timedelta(days=1)).strftime('%Y%m%d'); sp = f'{w}/spc/{d}.csv'
        if not os.path.exists(sp) and not H.download(H.SPC_URL.format(y=d[2:]), sp): open(sp, 'w').write(H.SPC_HEADER)
        return d, any(H.download(H.MESH_URL.format(n=nxt).replace('120000', t), f'{w}/mesh/{d}.grib2.gz') for t in TIMES)
    missing = []
    with ThreadPoolExecutor(4) as ex:
        for i in range(0, len(todo), 12):                       # a dozen at a time, so little sits on disk
            for d, ok in ex.map(get, todo[i:i + 12]):
                if ok: H.keep_day(d, land); os.remove(f'{w}/mesh/{d}.grib2.gz')
                else: missing.append(d)
    H.log(f'history {year}: {len(todo)} days in {time.time() - t0:.0f}s', f'missing: {missing}' if missing else '')

def windows(w):
    """Kept days with their number, grouped by half year: the glitch rule works on spans close to the daily map's."""
    days = [d for d in all_days() if os.path.exists(f'{w}/kept/{d}.npz')]; wins = collections.defaultdict(list)
    for k, d in enumerate(days): wins[d[:4] + ('a' if d[4:6] < '07' else 'b')].append((k, d))
    return days, wins

def clutter_of(w, win):
    count = np.zeros((H.NY, H.NX), np.int16)
    for _, d in win:
        z = np.load(f'{w}/kept/{d}.npz'); count[z['ys'].astype(int), z['xs'].astype(int)] += 1
    return count >= H.CLUTTER

def draw(limit):
    """Draws up to limit days that have no drawing yet. Exit 4: more to do."""
    w = side.use('history', SHARED); t0 = time.time(); H.rdp = lambda p, eps: _rdp(p, 0.003); done = 0   # lighter outlines
    days, wins = windows(w); by = collections.defaultdict(list)
    for r in H.read_reports(days): by[r[3]].append(r)
    for win in wins.values():
        todo = [x for x in win if not os.path.exists(f'{w}/proc/{x[1]}.npz')][:limit - done]
        if not todo: continue
        clutter = clutter_of(w, win)
        for k, d in todo: H.draw_day(k, d, clutter, by[k] + by[k + 1])
        done += len(todo)
        if done >= limit: break
    left = sum(not os.path.exists(f'{w}/proc/{d}.npz') for d in days)
    H.log(f'history: drew {done} days in {time.time() - t0:.0f}s, {left} left')
    if left: sys.exit(4)

def score():
    w = side.use('history', SHARED); t0 = time.time(); days, wins = windows(w); infos = []
    for win in wins.values():
        clutter = clutter_of(w, win); ds = [d for _, d in win]
        inf = [json.loads(str(np.load(f'{w}/proc/{d}.npz')['info'])) for d in ds]
        H.score_counties(ds, inf, clutter)
        for i, n in zip(inf, H.score_zips(ds, clutter)): i['zips1'] = n
        infos += inf
    H.dump({'days': infos}, H.OUT + '/index.json'); H.log(f'history scored: {len(infos)} days, {time.time() - t0:.0f}s')

def year(y):
    w = side.use('history', SHARED); H.rdp = lambda p, eps: _rdp(p, 0.003); H.draw_period(y, [d for d in windows(w)[0] if d[:4] == y])

def export():
    src = f'{H.ROOT}/work/history/out'; H.mk(SITE + '/d', SITE + '/z'); rows, ghosts = [], []
    for x in json.load(open(src + '/index.json'))['days']:
        if not x['zips1']: continue
        if not os.path.exists(f'{src}/d/{x["d"]}.json'):          # only crumbs left around a radar glitch: no storm to show
            if os.path.exists(f'{src}/z/{x["d"]}.json'): os.remove(f'{src}/z/{x["d"]}.json')
            ghosts.append(x['d']); continue
        for f in ('d', 'z'): shutil.copyfile(f'{src}/{f}/{x["d"]}.json', f'{SITE}/{f}/{x["d"]}.json')
        rows.append(x)
    H.dump({'days': rows}, SITE + '/history.json'); H.log(f'history export: {len(rows)} days with 1 in or larger hail', f'left out as glitch crumbs: {ghosts}' if ghosts else '')

def zips():
    """zip/<first 3 digits>.json = {zip: [[day, hundredths of an inch], ...newest first]}. Unchanged files are left alone."""
    area = collections.defaultdict(lambda: collections.defaultdict(dict)); n = 0
    for folder in (f'{H.ROOT}/work/history/out/z', f'{SHARED}/site/data/z'):
        for f in glob.glob(folder + '/*.json'):
            d = os.path.basename(f)[:8]
            for z, size, _ in json.load(open(f)): area[z[:3]][z][d] = size; n += 1
    for z in json.load(open(SHARED + '/work/zcta_meta.json'))['zip']:
        if z: area[z[:3]][z]                                    # an empty list says: covered, and no hail. A ZIP that is not there is not covered.
    H.mk(SITE + '/zip'); wrote = 0
    for a, zs in area.items():
        body = json.dumps({z: sorted(([int(d), s] for d, s in v.items()), reverse=True) for z, v in sorted(zs.items())}, separators=(',', ':'))
        p = f'{SITE}/zip/{a}.json'
        if not os.path.exists(p) or open(p).read() != body: open(p, 'w').write(body); wrote += 1
    H.log(f'zip history: {n} ZIP hits, {len(area)} areas, {wrote} files changed')

if __name__ == '__main__':
    c = sys.argv[1] if len(sys.argv) > 1 else ''
    if c == 'keep': keep(int(sys.argv[2]))
    elif c == 'draw': draw(int(sys.argv[2]))
    elif c == 'score': score()
    elif c == 'year': year(sys.argv[2])
    elif c == 'export': export()
    elif c == 'zips': zips()
    else: sys.exit(__doc__)
