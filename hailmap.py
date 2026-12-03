#!/usr/bin/env python3
"""Hail map pipeline.

  hailmap.py fetch   download NOAA MRMS hail size (MESH) and SPC hail reports up to the latest posted day
  hailmap.py build   clean the radar hail, draw the storm paths, score every county, write site/data

Work files live in $HAILMAP_ROOT/work (default: next to this script); the page and its data in site/.
Runs are incremental: new days, the last few days (late storm reports) and the periods they touch are
redrawn; everything is redrawn when the glitch mask or BUILD_VERSION changes.
"""
import os, sys, json, csv, glob, time, hashlib, datetime as dt, urllib.request, urllib.error
import numpy as np
from scipy import ndimage
import matplotlib; matplotlib.use('Agg')
from matplotlib.figure import Figure
from PIL import Image, ImageDraw
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grib_mesh

ROOT = os.environ.get('HAILMAP_ROOT', os.path.dirname(os.path.abspath(__file__)))
W = ROOT + '/work'; OUT = ROOT + '/site/data'
START = dt.date(2026, 6, 2)
BUILD_VERSION = 1            # bump to force a full redraw after changing the drawing code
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
    g = grib_mesh.read(f'{W}/mesh/{day}.grib2.gz'); d = g['data']
    assert d.shape == (NY, NX) and abs(g['la1'] - LA1) < 1e-6, 'grid changed'
    m = (d >= TH) & land
    lab, n = ndimage.label(m, structure=np.ones((3, 3)))
    if n:
        sizes = ndimage.sum(m, lab, index=np.arange(1, n + 1)); keep = np.zeros(n + 1, bool); keep[1:] = sizes >= MINPIX; m = keep[lab]
    ys, xs = np.nonzero(m)
    np.savez_compressed(f'{W}/kept/{day}.npz', ys=ys.astype(np.int16), xs=xs.astype(np.int16), v=d[ys, xs].astype(np.float32))

def load_kept(day, clutter):
    z = np.load(f'{W}/kept/{day}.npz'); ys, xs, v = z['ys'].astype(int), z['xs'].astype(int), z['v']
    ok = ~clutter[ys, xs]; return ys[ok], xs[ok], v[ok]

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

def build():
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
    redo = set(days) if full else set(new) | set(days[-RECHECK_DAYS:]) | {d for d in days if not os.path.exists(f'{W}/proc/{d}.npz')}
    log(f'drawing {len(redo)} days' + (' (full redraw)' if full else ''))
    for k, d in enumerate(days):
        if d in redo: draw_day(k, d, clutter, reps)
    infos = [json.loads(str(np.load(f'{W}/proc/{d}.npz')['info'])) for d in days]
    periods = {'all': days}
    for d in days: periods.setdefault(d[:6], []).append(d)
    touched = {'all'} | {d[:6] for d in redo}
    for pid, pdays in periods.items():
        if pid in touched or not os.path.exists(f'{OUT}/p/{pid}.json'):
            draw_period(pid, pdays); log('period', pid, os.path.getsize(f'{OUT}/p/{pid}.json'))
    nc = score_counties(days, infos, clutter)
    dump({'days': infos, 'reports': reps, 'periods': [{'id': p, 'n': len(v)} for p, v in periods.items()],
          'clutterDays': CLUTTER, 'updated': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%MZ')}, OUT + '/index.json')
    state.update(sig=sig, last_day=days[-1], built=time.strftime('%Y-%m-%d %H:%M')); dump(state, stp)
    log(f'done: through {days[-1]}, {len(reps)} reports, {nc} counties with hail, {time.time() - t0:.0f}s')

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    if cmd == 'fetch': fetch()
    elif cmd == 'build': build()
    else: sys.exit(__doc__)
