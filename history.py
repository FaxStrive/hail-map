#!/usr/bin/env python3
"""Hail days before the daily map starts, and the two year window that is published.
  history.py keep 2025     download and keep one year (radar files are removed once read; NOAA has them from 2020-10-14)
  history.py draw 90       paths for up to 90 days that have none yet; exit 4 means more to do, so run it again
  history.py score         ZIP codes and the index for every kept day
  history.py export        copy the days with 1 in or larger hail from the last two years into site/data (list: history.json)
  history.py recent        every morning: drop days over two years old, one small file per 3 digit ZIP area with its
                           hail days, and year.webp, a picture of the last 12 months"""
import collections, datetime as dt, glob, json, os, shutil, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from PIL import Image
from scipy import ndimage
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

def since(years):
    """The window ends on the newest day of the daily map and starts the day after this one. YYYYMMDD less 10000 is a year earlier."""
    return str(int(json.load(open(SHARED + '/site/data/index.json'))['days'][-1]['d']) - 10000 * years)

def export():
    src = f'{H.ROOT}/work/history/out'; H.mk(SITE + '/d', SITE + '/z'); rows, ghosts, start = [], [], since(2)
    for x in json.load(open(src + '/index.json'))['days']:
        if not x['zips1'] or x['d'] <= start: continue
        if not os.path.exists(f'{src}/d/{x["d"]}.json'):          # only crumbs left around a radar glitch: no storm to show
            if os.path.exists(f'{src}/z/{x["d"]}.json'): os.remove(f'{src}/z/{x["d"]}.json')
            ghosts.append(x['d']); continue
        for f in ('d', 'z'): shutil.copyfile(f'{src}/{f}/{x["d"]}.json', f'{SITE}/{f}/{x["d"]}.json')
        rows.append(x)
    H.dump({'days': rows}, SITE + '/history.json'); H.log(f'history export: {len(rows)} days with 1 in or larger hail', f'left out as glitch crumbs: {ghosts}' if ghosts else '')

def recent():
    old = since(2); p = SITE + '/history.json'; gone = 0
    for f in glob.glob(SITE + '/[dz]/*.json'):
        if os.path.basename(f)[:8] <= old: os.remove(f); gone += 1
    rows = json.load(open(p))['days']; H.dump({'days': [x for x in rows if x['d'] > old]}, p)
    H.log(f'two year window after {old}: {gone} older files removed')
    zips(); picture()

def zips():
    """zip/<first 3 digits>.json = {zip: [[day, hundredths of an inch], ...newest first]}. Unchanged files are left alone."""
    area = collections.defaultdict(lambda: collections.defaultdict(dict)); n = 0; old = since(2)
    for folder in dict.fromkeys((f'{SHARED}/site/data/z', f'{SITE}/z')):
        for f in glob.glob(folder + '/*.json'):
            d = os.path.basename(f)[:8]
            if d <= old: continue
            for z, size, _ in json.load(open(f)): area[z[:3]][z][d] = size; n += 1
    for z in json.load(open(SHARED + '/work/zcta_meta.json'))['zip']:
        if z: area[z[:3]][z]                                    # an empty list says: covered, and no hail. A ZIP that is not there is not covered.
    H.mk(SITE + '/zip'); wrote = 0
    for a, zs in area.items():
        body = json.dumps({z: sorted(([int(d), s] for d, s in v.items()), reverse=True) for z, v in sorted(zs.items())}, separators=(',', ':'))
        p = f'{SITE}/zip/{a}.json'
        if not os.path.exists(p) or open(p).read() != body: open(p, 'w').write(body); wrote += 1
    H.log(f'zip history: {n} ZIP hits, {len(area)} areas, {wrote} files changed')

# The frame of the Roofus US map (hailwatcher-site src/lib/usmap.ts): d3 geoAlbers fitted to these points. Keep the two the same.
FRAME = (640, 404, 10); PX = 2.5; FINE = 2
LOWER_48 = [(-124.8, 48.4), (-124.4, 40.4), (-117.1, 32.5), (-106.5, 31.7), (-97.2, 25.8), (-81, 25), (-75.5, 35.2), (-69.9, 41.6), (-66.9, 44.8), (-69, 47.5), (-95.2, 49.4)]
COLOR = ['#ffd23f', '#ff8c1a', '#ff8c1a', '#e5383b', '#e5383b', '#9d4edd', '#9d4edd', '#9d4edd']

def albers(lon, lat):
    s0, s1 = np.sin(np.radians([29.5, 45.5])); n = (s0 + s1) / 2; c = 1 + s0 * (2 * n - s0)
    r = np.sqrt(c - 2 * n * np.sin(np.radians(lat))) / n; t = n * np.radians(np.asarray(lon) + 96)
    return r * np.sin(t), r * np.cos(t)                         # y grows to the south, like the screen

def picture():
    """year.webp: every hail path of the last 12 months, the largest size on top, see-through where there was none."""
    t0 = time.time(); start = since(1); top = np.zeros((H.NY, H.NX), np.float32); n = 0
    for f in {os.path.basename(f): f for r in (f'{H.ROOT}/work/history', f'{SHARED}/work') for f in glob.glob(r + '/proc/*.npz')}.values():
        if os.path.basename(f)[:8] <= start: continue
        z = np.load(f); ys, xs = z['ys'].astype(int), z['xs'].astype(int); top[ys, xs] = np.maximum(top[ys, xs], np.maximum(z['vc'], z['vr'])); n += 1
    w, h, pad = FRAME; fx, fy = albers(*np.array(LOWER_48).T); k = min((w - 2 * pad) / np.ptp(fx), (h - 2 * pad) / np.ptp(fy))
    ys, xs = np.nonzero(top >= H.TH); x, y = albers(H.LO1 + xs * H.D, H.LA1 - ys * H.D); m = PX * FINE
    px = np.floor((w / 2 + k * (x - (fx.min() + fx.max()) / 2)) * m).astype(int); py = np.floor((h / 2 + k * (y - (fy.min() + fy.max()) / 2)) * m).astype(int)
    g = np.zeros((int(h * m), int(w * m)), np.float32); ok = (px >= 0) & (py >= 0) & (px < g.shape[1]) & (py < g.shape[0])
    np.maximum.at(g, (py[ok], px[ok]), top[ys[ok], xs[ok]]); g = ndimage.maximum_filter(g, size=3)     # thin paths stay visible
    rgb = np.array([[int(c[i:i + 2], 16) for i in (1, 3, 5)] + [255] for c in COLOR], np.uint8)
    band = np.digitize(g, H.LEVELS) - 1; img = np.zeros(g.shape + (4,), np.uint8); img[band >= 0] = rgb[np.minimum(band[band >= 0], 7)]
    tmp = SITE + '/year.tmp'; Image.fromarray(img).resize((int(w * PX), int(h * PX)), Image.LANCZOS).save(tmp, 'WEBP', quality=68, alpha_quality=60, method=5)
    os.replace(tmp, SITE + '/year.webp'); H.log(f'picture of the last 12 months: {n} days after {start}, {os.path.getsize(SITE + "/year.webp") // 1000} KB, {time.time() - t0:.0f}s')

if __name__ == '__main__':
    c = sys.argv[1] if len(sys.argv) > 1 else ''
    if c == 'keep': keep(int(sys.argv[2]))
    elif c == 'draw': draw(int(sys.argv[2]))
    elif c == 'score': score()
    elif c == 'export': export()
    elif c == 'recent': recent()
    else: sys.exit(__doc__)
