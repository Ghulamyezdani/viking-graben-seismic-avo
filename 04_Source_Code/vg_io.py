"""Input/output and geometry for Mobil AVO Viking Graben Line 12."""
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEGY = os.path.join(ROOT, "02_Original_Dataset", "seismic.segy")
WORK = os.path.join(ROOT, "work")          # large intermediate arrays (not delivered)
NT, DT = 1500, 0.004
NCMP, NSHOT, NCHAN = 2142, 1001, 120
T = np.arange(NT) * DT


def ibm_to_float(raw):
    """Convert big-endian IBM 32-bit floats to native float32."""
    u = raw.astype(np.uint32)
    sign = np.where(u >> 31, -1.0, 1.0).astype(np.float32)
    expo = ((u >> 24) & 0x7F).astype(np.int32) - 64
    mant = (u & 0x00FFFFFF).astype(np.float32) / np.float32(2 ** 24)
    return sign * mant * np.power(np.float32(16.0), expo.astype(np.float32))


def _records():
    dt = np.dtype([("head", ">i4", 60), ("data", ">u4", NT)])
    return np.memmap(SEGY, dt, "r", 3600)


def headers():
    """Return trace headers as a dict of int arrays (byte positions in comments)."""
    h = np.array(_records()["head"])
    return dict(shot=h[:, 2],        # byte 9, field record
                chan=h[:, 3],        # byte 13, channel (120 = nearest to the vessel)
                cmp=h[:, 5],         # byte 21
                offset=np.abs(h[:, 9]),  # byte 37, m
                sx=h[:, 18], gx=h[:, 20])  # bytes 73 and 81, m


def load_raw():
    """All traces as float32 [trace, time]; converted once and cached."""
    os.makedirs(WORK, exist_ok=True)
    f = os.path.join(WORK, "raw.npy")
    if not os.path.exists(f):
        rec = _records()
        out = np.lib.format.open_memmap(f, "w+", np.float32, (len(rec), NT))
        for i in range(0, len(rec), 12000):
            out[i:i + 12000] = ibm_to_float(np.array(rec["data"][i:i + 12000]))
        out.flush()
    return np.load(f, mmap_mode="r")


def load_well(n):
    """Well logs as a dict; -999.25 becomes NaN. Well 4 = Well A, Well 5 = Well B."""
    d = os.path.join(ROOT, "02_Original_Dataset", "wells")
    def table(name):
        rows = []
        for line in open(os.path.join(d, name)):
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue
        m = max(map(len, rows))
        a = np.array([r for r in rows if len(r) == m])
        a[a < -900] = np.nan
        return a
    log, td, el = table(f"well{n}.log"), table(f"well{n}.Q"), table(f"well{n}.elan")
    vp, vs = (log[:, 6], log[:, 5]) if n == 4 else (log[:, 5], log[:, 6])
    td = td[np.argsort(td[:, 0])]
    oil, gas = (el[:, 7], el[:, 8]) if n == 4 else (el[:, 6], el[:, 7])
    return dict(z=log[:, 0], gr=log[:, 1], rho=log[:, 3], cali=log[:, 4],
                vp=vp * 1e3, vs=vs * 1e3, td_z=td[:, 0], td_t=td[:, 2] / 1e3,
                q=td[:, 3], el_z=el[:, 0], oil=oil, gas=gas)
