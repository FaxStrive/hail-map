#!/usr/bin/env python3
"""Hail map pipeline.

  hailmap.py fetch   download NOAA MRMS hail size (MESH) and SPC hail reports up to the latest posted day
  hailmap.py build   clean the radar hail, draw the storm paths, score every county and ZIP code, write site/data
  hailmap.py alerts [--day YYYYMMDD]   write storm alerts for the areas in work/alerts.json (--day: dry run for one day)

Work files live in $HAILMAP_ROOT/work (default: next to this script); the page and its data in site/.
Runs are incremental: new days, the last few days (late storm reports) and the periods they touch are
redrawn; everything is redrawn when the glitch mask or BUILD_VERSION changes.
"""
import os, sys, json, csv, glob, time, hashlib, datetime as dt, urllib.request, urllib.error
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg')
from matplotlib.figure import Figure
from PIL import Image, ImageDraw
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grib_mesh

ROOT = os.environ.get('HAILMAP_ROOT', os.path.dirname(os.path.abspath(__file__)))
W = ROOT + '/work'; OUT = ROOT + '/site/data'
START = dt.date(2026, 6, 2)
BUILD_VERSION = 2            # bump to force a full redraw after changing the drawing code
NY, NX, LA1, LO1, D = 3500, 7000, 54.995, -129.995, 0.01
TH = 19.05                   # 0.75 in, in mm
MINPIX = 6                   # radar specks smaller than this are dropped
CLUTTER = 8                  # a pixel lit on this many days is a radar glitch, not hail
CONF_KM = 40                 # a storm report within this distance confirms a swath
RECHECK_DAYS = 4             # storm reports keep arriving for a few days
LEVELS = [19.05, 25.4, 31.75, 38.1, 44.45, 50.8, 63.5, 76.2, 1e4]
MESH_URL = 'https://noaa-mrms-pds.s3.amazonaws.com/CONUS/MESH_Max_1440min_00.50/{n}/MRMS_MESH_Max_1440min_00.50_{n}-120000.grib2.gz'
SPC_URL = 'https://www.spc.noaa.gov/climo/reports/{y}_rpts_hail.csv'
SPC_HEADER = 'Time,Size,Location,County,State,Lat,Lon,Comments\n'
ZCTA_URL = 'https://www2.census.gov/geo/tiger/GENZ2020/shp/cb_2020_us_zcta520_500k.zip'   # Census ZIP code areas
SITE_URL = 'https://faxstrive.github.io/hail-map/'
MONTHS = ['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']
ABBR = {'Alabama':'AL','Arizona':'AZ','Arkansas':'AR','California':'CA','Colorado':'CO','Connecticut':'CT','Delaware':'DE','District of Columbia':'DC','Florida':'FL','Georgia':'GA','Idaho':'ID','Illinois':'IL','Indiana':'IN','Iowa':'IA','Kansas':'KS','Kentucky':'KY','Louisiana':'LA','Maine':'ME','Maryland':'MD','Massachusetts':'MA','Michigan':'MI','Minnesota':'MN','Mississippi':'MS','Missouri':'MO','Montana':'MT','Nebraska':'NE','Nevada':'NV','New Hampshire':'NH','New Jersey':'NJ','New Mexico':'NM','New York':'NY','North Carolina':'NC','North Dakota':'ND','Ohio':'OH','Oklahoma':'OK','Oregon':'OR','Pennsylvania':'PA','Rhode Island':'RI','South Carolina':'SC','South Dakota':'SD','Tennessee':'TN','Texas':'TX','Utah':'UT','Vermont':'VT','Virginia':'VA','Washington':'WA','West Virginia':'WV','Wisconsin':'WI','Wyoming':'WY'}

def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
def mk(*ds):
    for d in ds: os.makedirs(d, exist_ok=True)
def dump(obj, path):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f: json.dump(obj, f, separators=(',', ':'))
    os.replace(tmp, path)

# ---------------------------------------------------------------- fetch
def download(url, path):
    """True when saved, False when the file is not posted (404/403)."""
    err = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'hail-map/1.0'})
            with urllib.request.urlopen(req, timeout=90) as r: data = r.read()
            with open(path + '.part', 'wb') as f: f.write(data)
            os.replace(path + '.part', path); return True
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return False
            err = e
        except Exception as e: err = e
        time.sleep(10 * (attempt + 1))
    raise RuntimeError(f'download failed {url}: {err}')

def fetch():
    mk(W + '/mesh', W + '/spc')
    now = dt.datetime.now(dt.timezone.utc)
    last = (now - dt.timedelta(hours=13)).date() - dt.timedelta(days=1)   # day D is posted at 12Z on D+1
    d, got, missing = START, 0, []
    while d <= last:
        n = d.strftime('%Y%m%d'); nxt = (d + dt.timedelta(days=1)).strftime('%Y%m%d')
        mp = f'{W}/mesh/{n}.grib2.gz'
        if not os.path.exists(mp):
            if download(MESH_URL.format(n=nxt), mp): got += 1
            else: missing.append(n)
        sp = f'{W}/spc/{n}.csv'
        if not os.path.exists(sp) or d >= last - dt.timedelta(days=RECHECK_DAYS):
            if not download(SPC_URL.format(y=d.strftime('%y%m%d')), sp) and not os.path.exists(sp):
                with open(sp, 'w') as f: f.write(SPC_HEADER)
        d += dt.timedelta(days=1)
    log(f'fetch: {got} new radar days through {last}', f'missing radar: {missing}' if missing else '')

# ---------------------------------------------------------------- shared geometry
def topo():
    return json.load(open(OUT + '/counties-10m.json'))

def arcs_fn(t):
    sc, tr = t['transform']['scale'], t['transform']['translate']
    def arc(i):
        a = np.cumsum(np.array(t['arcs'][i if i >= 0 else ~i], dtype=float), axis=0) * sc + tr
        return a if i >= 0 else a[::-1]
    return arc

def land_mask():
    p = W + '/land.npy'
    if os.path.exists(p): return np.load(p)
    t = topo(); arc = arcs_fn(t); land = np.zeros((NY, NX), bool)
    for g in t['objects']['nation']['geometries']:
        for poly in (g['arcs'] if g['type'] == 'MultiPolygon' else [g['arcs']]):
            for ring in poly:
                pts = np.vstack([arc(i) for i in ring])
                im = Image.new('1', (NX, NY), 0)
                ImageDraw.Draw(im).polygon(list(zip((pts[:, 0] - LO1) / D, (LA1 - pts[:, 1]) / D)), fill=1)
                land ^= np.array(im)
    np.save(p, land); return land

def county_raster():
    t = topo(); arc = arcs_fn(t)
    states = {g['id']: g['properties']['name'] for g in t['objects']['states']['geometries']}
    geoms = [g for g in t['objects']['counties']['geometries'] if g.get('arcs')]
    names = {}
    for n, g in enumerate(geoms, 1):
        st = states.get(g['id'][:2], '')
        names[n] = (g['id'], f"{g['properties']['name']} County, {ABBR.get(st, st)}")
    p = W + '/cid.npy'
    if os.path.exists(p): return np.load(p), names
    im = Image.new('I', (NX, NY), 0); dr = ImageDraw.Draw(im)
    for n, g in enumerate(geoms, 1):
        for poly in (g['arcs'] if g['type'] == 'MultiPolygon' else [g['arcs']]):
            pts = np.vstack([arc(i) for i in poly[0]])
            dr.polygon(list(zip((pts[:, 0] - LO1) / D, (LA1 - pts[:, 1]) / D)), fill=n)
    cid = np.array(im, dtype=np.int32); np.save(p, cid); return cid, names

# ---------------------------------------------------------------- drawing
cosl = lambda lat: np.cos(np.radians(lat))

def rdp(p, eps):
    if len(p) < 5: return p
    keep = np.zeros(len(p), bool); keep[0] = keep[-1] = True; st = [(0, len(p) - 1)]
    while st:
        a, b = st.pop()
        if b <= a + 1: continue
        A, B = p[a], p[b]; seg = B - A; L = np.hypot(*seg); q = p[a + 1:b] - A
        dd = np.abs(seg[0] * q[:, 1] - seg[1] * q[:, 0]) / L if L > 0 else np.hypot(q[:, 0], q[:, 1])
        i = int(np.argmax(dd))
        if dd[i] > eps: m = a + 1 + i; keep[m] = True; st += [(a, m), (m, b)]
    return p[keep]

def contours(grid, y0, x0):
    if grid.max() < TH: return {}
    f = 3 if grid.size < 1.5e6 else (2 if grid.size < 5e6 else 1)
    g = ndimage.gaussian_filter(ndimage.maximum_filter(grid, size=3), 0.8)  # keep thin swaths: spread the peak 1 px, then soften
    if f > 1: g = ndimage.zoom(g, f, order=1)
    g = np.pad(g, 2)
    ny, nx = g.shape
    lons = LO1 + (x0 + (np.arange(nx) - 2) / f) * D; lats = LA1 - (y0 + (np.arange(ny) - 2) / f) * D
    cs = Figure().add_subplot().contourf(lons, lats, g, levels=LEVELS)
    out = {}
    for b, path in enumerate(cs.get_paths()):
        rings = []
        for ring in path.to_polygons(closed_only=True):
            if len(ring) < 4: continue
            r = rdp(np.asarray(ring), 0.0012)
            if len(r) >= 4: rings.append(np.round(r, 4).tolist())
        if rings: out[str(b)] = rings
    return out

def crop(mask):
    ys, xs = np.nonzero(mask)
    return max(ys.min() - 3, 0), min(ys.max() + 4, NY), max(xs.min() - 3, 0), min(xs.max() + 4, NX)

# ---------------------------------------------------------------- build
def keep_day(day, land):
    """Step 1: land-only hail >= 0.75 in with specks removed, saved sparse."""
    keep_grid(day, read_grid(f'{W}/mesh/{day}.grib2.gz'), land)

def read_grid(path):
    g = grib_mesh.read(path); d = g['data']
    assert d.shape == (NY, NX) and abs(g['la1'] - LA1) < 1e-6, 'grid changed'
    return d

def keep_grid(day, d, land):
    m = (d >= TH) & land
    lab, n = ndimage.label(m, structure=np.ones((3, 3)))
    if n:
        sizes = ndimage.sum(m, lab, index=np.arange(1, n + 1)); keep = np.zeros(n + 1, bool); keep[1:] = sizes >= MINPIX; m = keep[lab]
    ys, xs = np.nonzero(m)
    np.savez_compressed(f'{W}/kept/{day}.npz', ys=ys.astype(np.int16), xs=xs.astype(np.int16), v=d[ys, xs].astype(np.float32))

def load_kept(day, clutter):
    z = np.load(f'{W}/kept/{day}.npz'); ys, xs, v = z['ys'].astype(int), z['xs'].astype(int), z['v']
    ok = ~clutter[ys, xs]; ys, xs, v = ys[ok], xs[ok], v[ok]
    bad = radar_fault(day, ys, xs, v); return ys[~bad], xs[~bad], v[~bad]

# ---- radar faults. Checked on 2020-10-14 to 2026-12-28, 45,406 shapes: storms with a report nearby have 1 percent of
# their area at 2 in or more (99.9 percent of them under 36 percent) and top out near 5 in. Faults look nothing like that.
MAX_REAL = 8.0 * 25.4        # the largest hailstone on record in the US is 8 in
BIG_SHARE = 0.30             # share of a shape at 2 in or more, with no report near it
RENO = (39.754, -119.461)    # KRGX: on some days its beams show up as long thin streaks, or a wide fan, across Nevada

# (south, north, west, east, day or None): the same false echo in the same place on many days, or one known bad day
SPOTS = [(26.4, 27.7, -97.78, -97.38, None), (42.62, 42.88, -74.05, -73.62, None), (39.5, 43.5, -125.0, -122.8, '20220319')]

LIVE = False                 # live.py sets this: reports of a storm still going on have not come in yet
QUIET_SIZE = 2.5 * 25.4      # from November to March, on a day without one hail report in the US, a shape this big is a fault.
                             # Not in the warm months: real storms over empty desert go unreported (2026-09-30, West Texas)

def near_reports(day):
    out = []
    for f in (day, (dt.datetime.strptime(day, '%Y%m%d') + dt.timedelta(days=1)).strftime('%Y%m%d')):
        if os.path.exists(f'{W}/spc/{f}.csv'):
            for r in csv.DictReader(open(f'{W}/spc/{f}.csv', errors='replace')):
                try: out.append((float(r['Lat']), float(r['Lon'])))
                except (ValueError, KeyError, TypeError): pass
    return out

def is_arc(x, y):
    """A thin piece of a circle 60 to 480 km across its radius: the edge of a radar's range, not a storm."""
    if len(x) < 40 or np.hypot(np.ptp(x), np.ptp(y)) < 60: return False
    cx, cy = x.mean(), y.mean(); u, w = x - cx, y - cy
    sol, *_ = np.linalg.lstsq(np.c_[u, w, np.ones(len(u))], u * u + w * w, rcond=None)
    a, b = sol[0] / 2, sol[1] / 2; rad = np.sqrt(max(sol[2] + a * a + b * b, 0)); r = np.hypot(u - a, w - b)
    th = np.arctan2(w - b, u - a); th = np.angle(np.exp(1j * (th - np.angle(np.exp(1j * th).mean())))); half = np.ptp(th) / 2
    return 60 <= rad <= 480 and r.std() <= 4 and rad * (1 - np.cos(half)) >= 8 + 3 * r.std()      # really bent, not a straight swath

def radar_fault(day, ys, xs, v, why=None):
    """True for every cell that belongs to a radar fault. A storm somebody reported is only dropped when it is impossible."""
    bad = np.zeros(len(ys), bool)
    if len(ys) < MINPIX: return bad
    la, lo = LA1 - ys * D, LO1 + xs * D
    y0, x0 = ys.min(), xs.min(); g = np.zeros((ys.max() - y0 + 1, xs.max() - x0 + 1), bool); g[ys - y0, xs - x0] = True
    lab, _ = ndimage.label(g, structure=np.ones((3, 3))); l = lab[ys - y0, xs - x0]
    o = np.argsort(l, kind='stable'); cuts = np.r_[0, np.nonzero(np.diff(l[o]))[0] + 1, len(l)]
    parts = [o[i:j] for i, j in zip(cuts[:-1], cuts[1:])]; reps = near_reports(day)
    def reported(i):
        c = np.cos(np.radians(la[i].mean()))
        return any(np.hypot((la[i] - a) * 111.3, (lo[i] - b) * 111.3 * c).min() <= CONF_KM for a, b in reps if abs(a - la[i].mean()) < 6 and abs(b - lo[i].mean()) < 8)
    if not reps and not LIVE and day[4:6] in ('11', '12', '01', '02', '03'):
        loud = [i for i in parts if v[i].max() >= QUIET_SIZE]
        for i in (parts if len(loud) >= 3 else loud):            # three or more: the whole day is bad
            bad[i] = True
            if why is not None: why.append(('quiet', len(i), round(float(la[i].mean()), 2), round(float(lo[i].mean()), 2), round(float(v[i].max() / 25.4), 1)))
        parts = [i for i in parts if not bad[i[0]]]
    beams, big = [], []
    RX = (lo - RENO[1]) * np.cos(np.radians((la + RENO[0]) / 2)) * 111.3; RY = (la - RENO[0]) * 111.3
    def drop(i, reason):
        bad[i] = True
        if len(i) >= 200 and reason != 'spot': big.append(i)
        if why is not None: why.append((reason, len(i), round(float(la[i].mean()), 2), round(float(lo[i].mean()), 2), round(float(v[i].max() / 25.4), 1)))
    for i in parts:
        share = float((v[i] >= 50.8).mean()); top = float(v[i].max())
        if share > .5 and len(i) >= 300: drop(i, 'solid'); continue
        x, y = RX[i], RY[i]; far = 150 < np.hypot(x.mean(), y.mean()) < 520
        spot = any(a < la[i].mean() < b and c < lo[i].mean() < e and q in (None, day) for a, b, c, e, q in SPOTS)
        if not (spot or top > MAX_REAL or share > BIG_SHARE or len(i) >= 25): continue
        c = np.cos(np.radians(la[i].mean()))
        arc = is_arc(lo[i] * c * 111.3, la[i] * 111.3); streak = False
        if far and len(i) >= 25:
            w, e = np.linalg.eigh(np.cov(np.vstack([x, y]))); long, wide = 4 * np.sqrt(w[1]), 4 * np.sqrt(max(w[0], .05))
            off = abs(np.degrees(np.arctan2(y.mean(), x.mean())) % 180 - np.degrees(np.arctan2(e[1, 1], e[0, 1])) % 180)
            streak = long >= 35 and long / wide >= 6 and min(off, 180 - off) <= 4 or (len(i) >= 800 and -118.5 < lo[i].mean() < -113.5 and 37 < la[i].mean() < 42)
        if not (spot or top > MAX_REAL or share > BIG_SHARE or arc or streak) or reported(i): continue
        if streak: beams.append(np.degrees(np.arctan2(y.mean(), x.mean())))
        drop(i, 'spot' if spot else 'arc' if arc else 'reno' if streak else 'size' if top > MAX_REAL else 'share')
    if beams or big:                                         # crumbs: small unreported pieces beside a fault
        tree = cKDTree(np.vstack([np.c_[la[i][::7] * 111.3, lo[i][::7] * 111.3 * .77] for i in big])) if big else None
        for i in parts:
            if bad[i[0]]: continue
            az = np.degrees(np.arctan2(RY[i].mean(), RX[i].mean())); R = np.hypot(RX[i].mean(), RY[i].mean())
            beside = 150 < R < 520 and any(abs(az - b) <= 4 for b in beams)
            if not beside and tree is not None: beside = tree.query([la[i].mean() * 111.3, lo[i].mean() * 111.3 * .77])[0] <= 60
            if beside and not reported(i): drop(i, 'crumb')
    return bad

def draw_day(k, day, clutter, reps):
    """Step 2: split confirmed and radar-only hail, draw the day's paths, cache sparse grids for the periods."""
    ys, xs, v = load_kept(day, clutter)
    info = {'d': day, 'conf1': 0, 'maxC': 0, 'maxR': 0, 'bbox': None}
    out = f'{OUT}/d/{day}.json'
    empty = dict(ys=np.zeros(0, np.int16), xs=np.zeros(0, np.int16), vc=np.zeros(0, np.float32), vr=np.zeros(0, np.float32))
    if len(ys) == 0:
        if os.path.exists(out): os.remove(out)
        np.savez_compressed(f'{W}/proc/{day}.npz', info=json.dumps(info), **empty); return
    full = np.zeros((NY, NX), np.float32); full[ys, xs] = v
    y0, y1, x0, x1 = crop(full > 0); g = full[y0:y1, x0:x1]
    lab, n = ndimage.label(g > 0, structure=np.ones((3, 3)))
    sizes = ndimage.sum(g > 0, lab, np.arange(1, n + 1)); small = np.zeros(n + 1, bool); small[1:] = sizes < MINPIX
    g[small[lab]] = 0; lab[small[lab]] = 0
    rm = np.zeros(g.shape, bool)
    for r in reps:
        if r[3] in (k, k + 1):
            ry, rx = int(round((LA1 - r[0]) / D)) - y0, int(round((r[1] - LO1) / D)) - x0
            if 0 <= ry < g.shape[0] and 0 <= rx < g.shape[1]: rm[ry, rx] = True
    if rm.any():
        latc = LA1 - (y0 + y1) / 2 * D
        dist = ndimage.distance_transform_edt(~rm, sampling=(1.113, 1.113 * cosl(latc)))
        conf_ids = np.unique(lab[(dist <= CONF_KM) & (lab > 0)])
    else: conf_ids = np.array([], int)
    cm = np.isin(lab, conf_ids) & (lab > 0)
    gC = np.where(cm, g, 0).astype(np.float32); gR = np.where(~cm & (lab > 0), g, 0).astype(np.float32)
    area = 0.4784 * cosl((LA1 - (y0 + np.arange(g.shape[0])) * D)[:, None])
    info['conf1'] = round(float(((gC >= 25.4) * area).sum()), 1)
    info['maxC'] = int(round(gC.max() / 25.4 * 100)); info['maxR'] = int(round(gR.max() / 25.4 * 100))
    if g.max() > 0:
        bm = gC > 0 if gC.max() > 0 else g > 0
        by0, by1, bx0, bx1 = crop(bm)
        info['bbox'] = [round(LA1 - (y0 + by1) * D, 3), round(LO1 + (x0 + bx0) * D, 3), round(LA1 - (y0 + by0) * D, 3), round(LO1 + (x0 + bx1) * D, 3)]
        dump({'conf': contours(gC, y0, x0), 'radar': contours(gR, y0, x0)}, out)
    elif os.path.exists(out): os.remove(out)
    py, px = np.nonzero(g > 0)
    np.savez_compressed(f'{W}/proc/{day}.npz', info=json.dumps(info), ys=(py + y0).astype(np.int16), xs=(px + x0).astype(np.int16),
                        vc=gC[py, px], vr=gR[py, px])

def draw_period(pid, pdays):
    cC = np.zeros((NY, NX), np.float32); cR = np.zeros((NY, NX), np.float32)
    for day in pdays:
        z = np.load(f'{W}/proc/{day}.npz'); ys, xs = z['ys'].astype(int), z['xs'].astype(int)
        cC[ys, xs] = np.maximum(cC[ys, xs], z['vc']); cR[ys, xs] = np.maximum(cR[ys, xs], z['vr'])  # no repeats within a day
    cR = np.where(cC > 0, 0, cR)
    res = {}
    for name, g in (('conf', cC), ('radar', cR)):
        if g.max() > 0:
            y0, y1, x0, x1 = crop(g > 0); res[name] = contours(g[y0:y1, x0:x1], y0, x0)
        else: res[name] = {}
    dump(res, f'{OUT}/p/{pid}.json')

def read_reports(days):
    reps = []
    for k, d in enumerate(days):
        for r in csv.DictReader(open(f'{W}/spc/{d}.csv', errors='replace')):
            try: reps.append([float(r['Lat']), float(r['Lon']), int(r['Size']), k, (r['Location'].strip().title() + ', ' + r['State']).replace('  ', ' ')])
            except (ValueError, KeyError, TypeError, AttributeError): pass
    return reps

def score_counties(days, infos, clutter):
    """Step 3: per county per day hail size (5th largest cell ignores single-pixel spikes), and each day's place name."""
    cid, names = county_raster(); county = {}
    for k, d in enumerate(days):
        ys, xs, v = load_kept(d, clutter); c = cid[ys, xs]; m = c > 0; c, v, ys = c[m], v[m], ys[m]
        info = infos[k]; info['all1'] = 0; info['place'] = ''
        if len(c) == 0: continue
        info['all1'] = round(float((0.4784 * np.cos(np.radians(LA1 - ys * D)))[v >= 25.4].sum()), 1)
        o = np.lexsort((-v, c)); c, v = c[o], v[o]
        starts = np.r_[0, np.nonzero(np.diff(c))[0] + 1]; ends = np.r_[starts[1:], len(c)]
        best = (0, None)
        for s, e in zip(starts, ends):
            size = float(v[s + min(4, e - s - 1)])
            fips, name = names[int(c[s])]; county.setdefault(fips, []).append([k, int(round(size / 25.4 * 100))])
            big = int((v[s:e] >= 25.4).sum())
            if big > best[0]: best = (big, name)
        info['place'] = best[1] or names[int(c[starts[np.argmax(ends - starts)]])][1]
    dump({'names': {f: n for f, n in names.values()}, 'hits': county}, OUT + '/counties.json')
    return len(county)

# ---------------------------------------------------------------- ZIP codes
def zip_raster():
    """Census ZIP code areas on the radar grid (cached). ZIPs too small to own 3 cells also use their centre cell."""
    rp, mp = W + '/zcta.npy', W + '/zcta_meta.json'
    if os.path.exists(rp) and os.path.exists(mp): return np.load(rp), json.load(open(mp))
    import shapefile, zipfile
    zp = W + '/zcta.zip'
    if not os.path.exists(zp) and not download(ZCTA_URL, zp): raise RuntimeError('ZIP code areas not found at ' + ZCTA_URL)
    zdir = W + '/zcta'; mk(zdir); zipfile.ZipFile(zp).extractall(zdir)
    r = shapefile.Reader(glob.glob(zdir + '/*.shp')[0])
    zi = [f[0] for f in r.fields[1:]].index('ZCTA5CE20')
    recs = []
    for sr in r.iterShapeRecords():
        sh = sr.shape
        if not sh.points: continue
        x0, y0, x1, y1 = sh.bbox
        if x1 < LO1 or x0 > LO1 + NX * D or y1 < LA1 - NY * D or y0 > LA1: continue     # Alaska, Hawaii, territories
        pts = np.array(sh.points); parts = list(sh.parts) + [len(pts)]
        rings = [pts[parts[i]:parts[i + 1]] for i in range(len(parts) - 1)]
        sa = lambda q: float(np.dot(q[:-1, 0], q[1:, 1]) - np.dot(q[1:, 0], q[:-1, 1]))
        outer = [q for q in rings if len(q) >= 3 and sa(q) < 0]                          # holes run the other way
        if not outer: continue
        big = max(outer, key=lambda q: -sa(q))
        recs.append((sr.record[zi], outer, (x1 - x0) * (y1 - y0), float(big[:, 1].mean()), float(big[:, 0].mean())))
    recs.sort(key=lambda x: -x[2])                       # big first, so a ZIP inside another is drawn on top
    im = Image.new('I', (NX, NY), 0); dr = ImageDraw.Draw(im)
    for n, (_, outer, _, _, _) in enumerate(recs, 1):
        for q in outer: dr.polygon(list(zip((q[:, 0] - LO1) / D, (LA1 - q[:, 1]) / D)), fill=n)
    zid = np.array(im, dtype=np.int32)
    cid, names = county_raster()
    m = (zid > 0) & (cid > 0)
    pair, cnt = np.unique(zid[m].astype(np.int64) * 100000 + cid[m], return_counts=True)
    zcounty = {}
    for pr, c in zip(pair, cnt):
        z, cc = int(pr // 100000), int(pr % 100000)
        if c > zcounty.get(z, (0, 0))[0]: zcounty[z] = (c, cc)
    npix = np.bincount(zid.ravel(), minlength=len(recs) + 1)
    meta = {'zip': [''], 'lat': [0], 'lon': [0], 'place': [''], 'extra': []}
    for n, (z, _, _, la, lo) in enumerate(recs, 1):
        y, x = int(round((LA1 - la) / D)), int(round((lo - LO1) / D))
        inside = 0 <= y < NY and 0 <= x < NX
        cc = zcounty.get(n, (0, cid[y, x] if inside else 0))[1]
        meta['zip'].append(z); meta['lat'].append(round(la, 4)); meta['lon'].append(round(lo, 4))
        meta['place'].append(names[cc][1] if cc else '')
        if npix[n] < 3 and inside: meta['extra'].append([n, y, x])
    np.save(rp, zid); dump(meta, mp)
    log(f'ZIP areas: {len(recs)} drawn, {len(meta["extra"])} small ones use their centre')
    return zid, meta

def score_zips(days, clutter):
    """Per day: every ZIP code with 1 in or larger hail (2nd largest cell, so one radar spike is not enough)."""
    zid, meta = zip_raster(); mk(OUT + '/z')
    zips, places = meta['zip'], meta['place']
    ex = np.array(meta['extra'], dtype=np.int64).reshape(-1, 3); exflat = ex[:, 1] * NX + ex[:, 2]
    counts = []
    for d in days:
        ys, xs, v = load_kept(d, clutter); best = {}
        if len(ys):
            z = zid[ys, xs]; m = z > 0; zz, vv = z[m], v[m]
            if len(zz):
                o = np.lexsort((-vv, zz)); zz, vv = zz[o], vv[o]
                starts = np.r_[0, np.nonzero(np.diff(zz))[0] + 1]; ends = np.r_[starts[1:], len(zz)]
                for s, e in zip(starts, ends): best[int(zz[s])] = float(vv[s + min(1, e - s - 1)])
            if len(ex):
                flat = ys.astype(np.int64) * NX + xs; o = np.argsort(flat); fs, vs = flat[o], v[o]
                i = np.minimum(np.searchsorted(fs, exflat), len(fs) - 1); ok = fs[i] == exflat
                for n, val in zip(ex[ok, 0], vs[i[ok]]): best[int(n)] = max(best.get(int(n), 0.0), float(val))
        rows = sorted(([zips[n], int(round(val / 25.4 * 100)), places[n]] for n, val in best.items() if val >= 25.4), key=lambda r: (r[2], r[0]))
        if not os.path.exists(f'{OUT}/d/{d}.json'): rows = []      # nothing drawn that day: only crumbs around a radar glitch
        out = f'{OUT}/z/{d}.json'; counts.append(len(rows))
        if rows: dump(rows, out)
        elif os.path.exists(out): os.remove(out)
    return counts

# ---------------------------------------------------------------- alerts
def fmt_day(d): return f"{MONTHS[int(d[4:6]) - 1]} {int(d[6:8])}"
def inch(h): return f"{h / 100:.2f}".rstrip('0').rstrip('.') + ' in'

def alert_text(c, d, hit):
    top = max(r[1] for r in hit)
    lines = [f"Hail alert for {c['name']}: hail up to {inch(top)} hit {len(hit)} ZIP code{'s' if len(hit) > 1 else ''} in your area on {fmt_day(d)}.", '']
    by = {}
    for z, size, place in hit: by.setdefault(place or 'Other', []).append(f'{z} ({inch(size)})')
    for place, zs in by.items(): lines.append(f'{place}: ' + ', '.join(zs))
    lines += ['', 'ZIPs for ad targeting: ' + ', '.join(r[0] for r in hit), f'Map of the storm: {SITE_URL}?day={d}']
    return '\n'.join(lines)

def alerts(dry_day=None):
    """Areas live in work/alerts.json (kept off the public repo): [{name, lat, lon, radius_mi, min_in, deliver}].
    deliver 'log' writes the message to work/alerts/ only; nothing is sent anywhere yet."""
    cp = W + '/alerts.json'
    if not os.path.exists(cp): log('alerts: no work/alerts.json, nothing to check'); return
    cfg = json.load(open(cp)); idx = json.load(open(OUT + '/index.json')); _, meta = zip_raster()
    where = {z: (la, lo) for z, la, lo in zip(meta['zip'], meta['lat'], meta['lon'])}
    stp = W + '/state.json'; state = json.load(open(stp)) if os.path.exists(stp) else {}
    days = [x['d'] for x in idx['days']]; last = state.get('alerted_through')
    todo = [dry_day] if dry_day else ([d for d in days if d > last] if last else days[-1:])
    mk(W + '/alerts'); sent = 0
    for d in todo:
        zp = f'{OUT}/z/{d}.json'; rows = json.load(open(zp)) if os.path.exists(zp) else []
        for c in cfg:
            lat0, lon0 = c['lat'], c['lon']
            near = lambda z: z in where and np.hypot((where[z][0] - lat0) * 69.0, (where[z][1] - lon0) * 69.0 * np.cos(np.radians(lat0))) <= c['radius_mi']
            hit = [r for r in rows if r[1] >= round(c.get('min_in', 1.0) * 100) and near(r[0])]
            if not hit: continue
            text = alert_text(c, d, hit); slug = ''.join(ch for ch in c['name'].lower() if ch.isalnum())[:30]
            with open(f"{W}/alerts/{d}-{slug}{'-dryrun' if dry_day else ''}.txt", 'w') as f: f.write(text + '\n')
            mode = c.get('deliver', 'log')
            log(f"ALERT {c['name']} {d}: {len(hit)} ZIPs, deliver={mode}" + (' (dry run)' if dry_day else '') + ('' if mode == 'log' else ' (only log delivery is built; not sent)'))
            print(text, flush=True); sent += 1
    if not dry_day and days: state['alerted_through'] = days[-1]; dump(state, stp)
    log(f'alerts: {len(todo)} day(s) checked, {sent} alert(s) written')

def build(limit=0):
    """With a limit, a full redraw stops after that many days and exits 4, so other jobs get build-lock in between."""
    t0 = time.time(); mk(W + '/kept', W + '/proc', OUT + '/d', OUT + '/p')
    days = sorted(os.path.basename(f)[:8] for f in glob.glob(W + '/mesh/*.grib2.gz') if os.path.basename(f)[:8] >= START.strftime('%Y%m%d'))
    if not days: sys.exit('no radar days: run fetch first')
    land = None; new = []
    for d in days:
        kp = f'{W}/kept/{d}.npz'
        if not os.path.exists(kp) or os.path.getmtime(kp) < os.path.getmtime(f'{W}/mesh/{d}.grib2.gz'):
            if land is None: land = land_mask()
            keep_day(d, land); new.append(d)
    log(f'build: {len(days)} days, {len(new)} new')
    count = np.zeros((NY, NX), np.int16)
    for d in days:
        z = np.load(f'{W}/kept/{d}.npz'); count[z['ys'].astype(int), z['xs'].astype(int)] += 1
    clutter = count >= CLUTTER
    sig = hashlib.sha1(np.packbits(clutter).tobytes()).hexdigest() + f':v{BUILD_VERSION}:{CLUTTER}:{CONF_KM}'
    stp = W + '/state.json'; state = json.load(open(stp)) if os.path.exists(stp) else {}
    full = state.get('sig') != sig
    reps = read_reports(days)
    redo = set(new) | set(days[-RECHECK_DAYS:]) | {d for d in days if not os.path.exists(f'{W}/proc/{d}.npz')}
    if full:
        left = state['left'] if state.get('left_sig') == sig else days
        redo = set(left)
        if limit and len(redo) > limit:
            now = sorted(redo)[:limit]; redo = set(now)
            log(f'full redraw in pieces: {len(now)} of {len(left)} days left')
            for k, d in enumerate(days):
                if d in redo: draw_day(k, d, clutter, reps)
            state.update(left_sig=sig, left=sorted(set(left) - redo)); dump(state, stp); sys.exit(4)
        redo |= set(days[-RECHECK_DAYS:])
    log(f'drawing {len(redo)} days' + (' (full redraw)' if full else ''))
    for k, d in enumerate(days):
        if d in redo: draw_day(k, d, clutter, reps)
    infos = [json.loads(str(np.load(f'{W}/proc/{d}.npz')['info'])) for d in days]
    periods = {'all': days}
    for d in days: periods.setdefault(d[:6], []).append(d)
    touched = {'all'} | {d[:6] for d in (days if full else redo)}
    for pid, pdays in periods.items():
        if pid in touched or not os.path.exists(f'{OUT}/p/{pid}.json'):
            draw_period(pid, pdays); log('period', pid, os.path.getsize(f'{OUT}/p/{pid}.json'))
    nc = score_counties(days, infos, clutter)
    for info, n in zip(infos, score_zips(days, clutter)): info['zips1'] = n
    dump({'days': infos, 'reports': reps, 'periods': [{'id': p, 'n': len(v)} for p, v in periods.items()],
          'clutterDays': CLUTTER, 'updated': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%MZ')}, OUT + '/index.json')
    state.pop('left', None); state.pop('left_sig', None)
    state.update(sig=sig, last_day=days[-1], built=time.strftime('%Y-%m-%d %H:%M')); dump(state, stp)
    log(f'done: through {days[-1]}, {len(reps)} reports, {nc} counties with hail, {time.time() - t0:.0f}s')

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    if cmd == 'fetch': fetch()
    elif cmd == 'build': build(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    elif cmd == 'alerts': alerts(sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == '--day' else None)
    else: sys.exit(__doc__)
