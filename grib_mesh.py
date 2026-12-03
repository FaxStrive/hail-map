"""Minimal GRIB2 reader for NOAA MRMS fields: grid template 3.0 (lat/lon), data template 5.41 (PNG)."""
import gzip, io, struct
import numpy as np
from PIL import Image

def _s(b):  # GRIB sign-magnitude signed int
    v = int.from_bytes(b, "big"); top = 1 << (8 * len(b) - 1)
    return -(v & (top - 1)) if v & top else v

def read(path):
    raw = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    assert raw[:4] == b"GRIB" and raw[7] == 2
    p, out = 16, {}
    while raw[p:p + 4] != b"7777":
        ln = int.from_bytes(raw[p:p + 4], "big"); num = raw[p + 4]; sec = raw[p:p + ln]
        if num == 3:
            assert int.from_bytes(sec[12:14], "big") == 0, "grid template"
            out["ni"], out["nj"] = int.from_bytes(sec[30:34], "big"), int.from_bytes(sec[34:38], "big")
            out["la1"], out["lo1"] = _s(sec[46:50]) / 1e6, _s(sec[50:54]) / 1e6
            out["la2"], out["lo2"] = _s(sec[55:59]) / 1e6, _s(sec[59:63]) / 1e6
            out["di"], out["dj"] = int.from_bytes(sec[63:67], "big") / 1e6, int.from_bytes(sec[67:71], "big") / 1e6
            out["scan"] = sec[71]
        elif num == 5:
            assert int.from_bytes(sec[9:11], "big") == 41, "data template"
            out["R"] = struct.unpack(">f", sec[11:15])[0]; out["E"] = _s(sec[15:17]); out["D"] = _s(sec[17:19])
            out["bits"] = sec[19]
        elif num == 7:
            png = Image.open(io.BytesIO(sec[5:])); x = np.asarray(png, dtype=np.float64)
            out["data"] = ((out["R"] + x * 2.0 ** out["E"]) / 10.0 ** out["D"]).reshape(out["nj"], out["ni"])
        p += ln
    return out
