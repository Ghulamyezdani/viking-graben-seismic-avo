"""SYNTHETIC checks with known answers (not part of the real-data results)."""
import numpy as np
from processing import *
from vg_io import DT

nt = 1000; t = np.arange(nt) * DT
off = 274.5 + 50 * np.arange(60)
def ricker(t, f=28): a = (np.pi * f * t) ** 2; return (1 - 2 * a) * np.exp(-a)
A, B = 1.0, -0.8                                   # primary amplitude A + B (x/xmax)^2
amp = A + B * (off / 3237) ** 2
v = np.full((60, nt), 2200.0)
prim = np.array([a * ricker(t - np.sqrt(2.0 ** 2 + (x / 2200) ** 2)) for a, x in zip(amp, off)], np.float32)
mult = np.array([1.5 * ricker(t - np.sqrt(1.99 ** 2 + (x / 1800) ** 2)) for x in off], np.float32)

def fit(g, k=500):
    p = np.array([np.abs(g[i, k - 4:k + 5]).max() for i in range(len(g))])
    use = slice(2, 54)
    c = np.polyfit((off[use] / 3237) ** 2, p[use], 1); return c[1], c[0]

n0 = nmo(prim, off, v, DT, 0.6)
a, b = fit(n0); print(f"NMO only            A={a:.3f} B={b:.3f} (true {A}, {B})"); assert abs(b - B) < .05
n1 = nmo(prim + mult, off, v, DT, 0.6)
a, b = fit(n1); print(f"with multiple       A={a:.3f} B={b:.3f}")
R = RadonDemultiple(nt)
n2 = n1 - R.multiples(n1[None], off)[0]
a2, b2 = fit(n2); print(f"after Radon         A={a2:.3f} B={b2:.3f}")
np_ = n0 - R.multiples(n0[None], off)[0]
a3, b3 = fit(np_); print(f"Radon on primary    A={a3:.3f} B={b3:.3f}")
back = nmo(nmo(prim, off, v, DT, 9.), off, v, DT, 9., True)
print("inverse NMO max error", np.abs(back - prim)[:, 450:800].max())
# migration: flat reflector must keep its amplitude at every offset
nx = 500; vm = np.full((nx, nt), 2200.0)
res = []
for i in (0, 20, 40, 59):
    d = np.repeat(ricker(t - np.sqrt(4 + (off[i] / 2200) ** 2))[None], nx, 0).astype(np.float32)
    m = kirchhoff_offset(half_derivative(d), off[i] / 2, vm, DT, 12.5, np.radians(35), 100, 800)
    res.append(np.abs(m[250, 490:511]).max())
print("migrated flat reflector amplitude by offset", np.round(res, 3)); assert np.ptp(res) / np.mean(res) < .03 and min(res) > .9   # linear interpolation costs ~5 % at every offset
# decon: removes a 60 ms reverberation, same filter for all traces
imp = np.zeros((20, nt)); rng = np.random.default_rng(1); imp[:] = rng.standard_normal(nt) ** 3
rv = imp.copy()
for k in range(1, 8): rv[:, 15 * k:] += (-.5) ** k * imp[:, :-15 * k]
o = predictive_decon(rv.astype(np.float32), .032, .2, .4, 3.8)
print("decon corr with truth before/after", round(np.corrcoef(rv[0], imp[0])[0, 1], 3), round(np.corrcoef(o[0], imp[0])[0, 1], 3))
