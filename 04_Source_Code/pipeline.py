"""Shared preprocessing, velocity model and the eight-workflow driver.

Workflow number = 1 + balancing + 2*decon + 4*Radon (matches the proposal table).
"""
import functools, os, sys, time
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from vg_io import *
import processing as pr

NK = 1100                                 # samples kept after preprocessing (4.4 s)
DX = 12.5
NOFF = 60
OFFN = 274.5 + 50.0 * np.arange(NOFF)     # nominal offset of each 50 m bin
WELL = {4: 808, 5: 1572}                  # CMP of Well A and Well B
QCUT = 0.06                               # Radon cut (s at 3237 m); chosen at Well A, see tune_well_a.py
MAXDIP = np.radians(35)


def well_vrms(n, zw=375.0, vw=1480.0):
    """RMS velocity against two-way time from the well time-depth table."""
    w = load_well(n)
    z = np.r_[0, zw, w["td_z"][::6]]; tt = np.r_[0, 2 * zw / vw, w["td_t"][::6]]
    vi = 2 * np.diff(z) / np.diff(tt)
    e = np.r_[0, np.cumsum(vi ** 2 * np.diff(tt))]
    tt = np.r_[tt, 6.0]; e = np.r_[e, e[-1] + 4300.0 ** 2 * (6.0 - tt[-2])]
    return np.sqrt(np.interp(T[1:], tt, e) / T[1:])


@functools.lru_cache(None)
def vref():
    v = 0.5 * (well_vrms(4) + well_vrms(5))
    return gaussian_filter1d(np.r_[v[0], v], 15)


def geometry():
    h = headers()
    k = (h["offset"] - 262) // 50          # 50 m offset bin, one trace per CMP and bin
    return h["cmp"] - 1, k, h["offset"].astype(np.float64)


def preprocess(balance, decon):
    """Shot-ordered data -> CMP gathers [cmp, offset bin, time], spreading corrected."""
    raw = load_raw(); nfft = 3072
    ff = np.loadtxt(os.path.join(ROOT, "02_Original_Dataset", "FarField.dat"))
    H = pr.bandpass_response(nfft, 3, 7, 75, 95) * pr.designature_response(nfft, ff)
    gain = (T * vref() ** 2 / 1500 ** 2).astype(np.float32)
    scal = np.ones((NSHOT, NCHAN))
    if balance:
        scal, _, _ = pr.balance_scalars(np.load(os.path.join(WORK, "rms.npy")))
    c, k, off = geometry()
    G = np.zeros((NCMP, NOFF, NK), np.float32); O = np.tile(OFFN, (NCMP, 1))
    for i in range(0, len(raw), 6000):
        d = pr.apply_spectrum(np.asarray(raw[i:i + 6000]), H, nfft).astype(np.float32) * gain
        d *= scal.reshape(-1)[i:i + 6000, None].astype(np.float32)
        if decon:
            for j in range(0, len(d), NCHAN):
                d[j:j + NCHAN] = pr.predictive_decon(d[j:j + NCHAN], 0.032, 0.240, 1.6, 4.4)
        G[c[i:i + 6000], k[i:i + 6000]] = d[:, :NK]; O[c[i:i + 6000], k[i:i + 6000]] = off[i:i + 6000]
    return G, O


def nmo_gathers(G, O, V, stretch=0.6, inverse=False):
    n = len(G)
    v = np.repeat(V, G.shape[1], 0)
    return pr.nmo(G.reshape(-1, NK), O.reshape(-1), v, DT, stretch, inverse).reshape(n, -1, NK)


def spreading_fix(N, O, V):
    """The gain used v(t) at recorded time; divergence needs v at zero-offset time."""
    v2 = vref()[:NK] ** 2; t = T[:NK]
    for i in range(len(N)):
        tx = np.sqrt(t ** 2 + (O[i][:, None] / V[i]) ** 2)
        N[i] *= (v2 / np.interp(tx, T, vref() ** 2)).astype(np.float32)
    return N


def radon(N, O, qcut=None):
    live = np.abs(N).max(2) > 0
    R = pr.RadonDemultiple(NK, qcut=QCUT if qcut is None else qcut)
    key = [tuple(O[i][live[i]]) for i in range(len(N))]
    groups = {}
    for i, kk in enumerate(key): groups.setdefault(kk, []).append(i)
    M = np.zeros_like(N)
    for kk, idx in groups.items():
        if len(kk) < 8: continue
        for a in range(0, len(idx), 200):
            ii = np.array(idx[a:a + 200]); L = live[ii[0]]
            M[np.ix_(ii, np.where(L)[0])] = R.multiples(N[np.ix_(ii, np.where(L)[0])], np.array(kk))
    return N - M * (N != 0)


def migrate(N, O, V, k1=100, k2=900):
    """NMO gathers -> prestack time-migrated gathers (flattened) at nominal offsets."""
    n = len(N); On = np.tile(OFFN, (n, 1))
    P = pr.half_derivative(nmo_gathers(N, On, V, 9.0, True).reshape(-1, NK)).reshape(N.shape)
    M = np.zeros_like(P)
    for j in range(NOFF):
        M[:, j] = pr.kirchhoff_offset(np.ascontiguousarray(P[:, j]), OFFN[j] / 2, V, DT, DX, MAXDIP, k1, k2)
    t = T[:NK]                              # outer mute at 60 % stretch, as before migration
    for j in range(NOFF):
        tx = np.sqrt(t ** 2 + (OFFN[j] / V) ** 2)
        M[:, j][tx > 1.6 * np.maximum(t, 1e-3)] = 0
    return M


def workflow_flags(w):
    b = w - 1
    return bool(b & 1), bool(b & 2), bool(b & 4)


def run_workflow(w, V, qcut=None, lo=0, hi=NCMP, pre=None):
    bal, dec, rad = workflow_flags(w)
    G, O = pre if pre is not None else preprocess(bal, dec)
    G, O, V = G[lo:hi], O[lo:hi], V[lo:hi].astype(np.float64)
    N = spreading_fix(nmo_gathers(G, O, V), O, V)
    if rad: N = radon(N, O, qcut)
    return N, migrate(N, O, V)
