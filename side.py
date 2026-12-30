"""A side root that reuses hailmap.py's drawing code without touching the daily job's own files."""
import os
import hailmap as H

def use(name, shared):
    """Point hailmap at work/<name>. The big land, county and ZIP rasters are linked from the shared work folder."""
    w = f'{H.ROOT}/work/{name}'
    H.mk(w + '/kept', w + '/proc', w + '/mesh', w + '/spc', w + '/out/d', w + '/out/z', w + '/out/p')
    for f in ('land.npy', 'cid.npy', 'zcta.npy', 'zcta_meta.json'):
        if not os.path.lexists(f'{w}/{f}'): os.symlink(f'{shared}/work/{f}', f'{w}/{f}')
    if not os.path.lexists(w + '/out/counties-10m.json'): os.symlink(f'{shared}/site/data/counties-10m.json', w + '/out/counties-10m.json')
    H.W, H.OUT = w, w + '/out'
    return w
