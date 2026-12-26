"""Prestack processing steps. Arrays are [..., time] float32, dt = 4 ms.

All steps are written so that the change of amplitude WITH OFFSET is either
untouched or changed in a way that can be measured.
"""
import numpy as np
from numba import njit, prange
from scipy.linalg import solve_toeplitz
from vg_io import DT

XMAX = 3237.0          # largest offset, m


# ---------- single-trace steps -------------------------------------------------
def apply_spectrum(d, H, nfft):
    """Filter traces with a frequency response H (length nfft//2+1)."""
    out = np.empty_like(d)
    for i in range(0, len(d), 4000):
        out[i:i + 4000] = np.fft.irfft(np.fft.rfft(d[i:i + 4000], nfft) * H, nfft)[:, :d.shape[1]]
    return out


def bandpass_response(nfft, f1, f2, f3, f4):
    """Zero-phase trapezoid with cosine slopes."""
    f = np.fft.rfftfreq(nfft, DT)
    up = np.clip((f - f1) / (f2 - f1), 0, 1)
    dn = np.clip((f4 - f) / (f4 - f3), 0, 1)
    return np.sin(np.pi / 2 * up) ** 2 * np.sin(np.pi / 2 * dn) ** 2


def designature_response(nfft, farfield, onset=0.028, rec_depth=10.0, vw=1480.0):
    """Phase-only filter that turns the source signature (1 ms samples) and the
    receiver ghost into a zero-phase pulse. Amplitudes are not changed."""
    f = np.fft.rfftfreq(nfft, DT)
    ts = np.arange(len(farfield)) * 0.001 - onset
    S = np.exp(-2j * np.pi * f[:, None] * ts) @ farfield
    S = S * (1 - np.exp(-2j * np.pi * f * 2 * rec_depth / vw))
    ph = np.where(np.abs(S) > 0, S / np.maximum(np.abs(S), 1e-20), 1)
    return np.conj(ph)


def predictive_decon(shot, gap, length, t1, t2, white=0.01):
    """One prediction-error filter per shot, from the average autocorrelation,
    so every offset gets the same filter and relative amplitudes are kept."""
    n, g = int(round(length / DT)), int(round(gap / DT))
    a, b = int(t1 / DT), int(t2 / DT)
    w = shot[:, a:b] * np.hanning(b - a)
    W = np.abs(np.fft.rfft(w, 2 * (b - a))) ** 2
    ac = np.fft.irfft(W.sum(0))[:n + g]
    r = ac[:n].copy(); r[0] *= 1 + white
    p = solve_toeplitz(r, ac[g:g + n])
    pef = np.zeros(n + g); pef[0] = 1; pef[g:] = -p
    nf = shot.shape[1] + n + g
    return np.fft.irfft(np.fft.rfft(shot, nf) * np.fft.rfft(pef, nf), nf)[:, :shot.shape[1]].astype(np.float32)


def balance_scalars(rms, half=25):
    """Shot and channel scalars from log-rms amplitudes [shot, channel].

    Only departures from a smooth trend are corrected: the running median along
    the line (geology) and a cubic in channel number (the real offset trend) stay.
    """
    L = np.log(rms)
    shot = np.median(L - np.median(L, 0), 1)
    pad = np.pad(shot, half, mode="edge")
    trend = np.array([np.median(pad[i:i + 2 * half + 1]) for i in range(len(shot))])
    s = shot - trend
    ch = np.median(L - shot[:, None], 0)
    x = np.linspace(-1, 1, len(ch))
    c = ch - np.polyval(np.polyfit(x, ch, 3), x)
    return np.exp(-(s[:, None] + c[None, :])), s, c


# ---------- moveout ------------------------------------------------------------
@njit(parallel=True, fastmath=True, cache=True)
def nmo(d, off, v, dt, stretch, inverse=False):
    """NMO of d[trace,time] with offsets off[trace], velocity v[trace,time].
    Cubic interpolation. Samples stretched beyond the limit are zeroed."""
    ntr, nt = d.shape
    out = np.zeros_like(d)
    for i in prange(ntr):
        if not inverse:
            for k in range(1, nt):
                t0 = k * dt
                tx = np.sqrt(t0 * t0 + (off[i] / v[i, k]) ** 2)
                if tx / t0 - 1 > stretch:
                    continue
                s = tx / dt; j = int(s)
                if 1 <= j < nt - 2:
                    out[i, k] = cubic(d[i, j - 1], d[i, j], d[i, j + 1], d[i, j + 2], s - j)
        else:
            k0 = 1.0
            for k in range(1, nt):
                tx = k * dt; t0 = tx * tx
                m = min(int(k0), nt - 1)
                for _ in range(8):
                    q = tx * tx - (off[i] / v[i, m]) ** 2
                    t0 = np.sqrt(q) if q > 0 else 0.0
                    m = min(int(t0 / dt + .5), nt - 1)
                if t0 <= 0:
                    continue
                s = t0 / dt; j = int(s)
                if 1 <= j < nt - 2:
                    out[i, k] = cubic(d[i, j - 1], d[i, j], d[i, j + 1], d[i, j + 2], s - j)
                k0 = s
    return out


@njit(fastmath=True, cache=True)
def cubic(a, b, c, d, x):
    return b + 0.5 * x * (c - a + x * (2 * a - 5 * b + 4 * c - d + x * (3 * (b - c) + d - a)))


@njit(parallel=True, fastmath=True, cache=True)
def semblance(g, off, vels, dt, half, stretch):
    """Semblance[time, velocity] of one gather g[trace,time]."""
    ntr, nt = g.shape; nv = len(vels)
    num = np.zeros((nv, nt)); den = np.zeros((nv, nt)); out = np.zeros((nt, nv))
    for iv in prange(nv):
        fold = np.zeros(nt)
        for i in range(ntr):
            for k in range(1, nt):
                t0 = k * dt; tx = np.sqrt(t0 * t0 + (off[i] / vels[iv]) ** 2)
                if tx / t0 - 1 > stretch: continue
                s = tx / dt; j = int(s)
                if j >= nt - 1: continue
                a = g[i, j] + (s - j) * (g[i, j + 1] - g[i, j])
                if a != 0:
                    num[iv, k] += a; den[iv, k] += a * a; fold[k] += 1
        for k in range(nt):
            a = 0.0; b = 1e-30
            for m in range(max(0, k - half), min(nt, k + half + 1)):
                a += num[iv, m] ** 2; b += den[iv, m] * max(fold[m], 1)
            out[k, iv] = a / b if fold[k] > 8 else 0.0
    return out


# ---------- parabolic Radon demultiple -------------------------------------------
class RadonDemultiple:
    """Least-squares parabolic Radon transform on NMO-corrected gathers.

    q is the residual moveout (s) at the largest offset. Energy with q > qcut is
    modelled as multiples and subtracted, so primaries never pass through the
    transform themselves.
    """
    def __init__(self, nt, qmin=-0.10, qmax=0.70, nq=161, qcut=0.05, taper=0.03, eps=0.01, fmax=90.0):
        self.nt, self.nfft = nt, 2 * nt
        self.f = np.fft.rfftfreq(self.nfft, DT)
        self.nf = int(np.searchsorted(self.f, fmax))
        self.q = np.linspace(qmin, qmax, nq)
        self.w = np.clip((self.q - (qcut - taper / 2)) / taper, 0, 1)
        self.eps, self.cache = eps, {}

    def _products(self, off):
        """L W L^H and L L^H per frequency for a full set of offsets (cached)."""
        key = tuple(np.round(off).astype(int))
        if key not in self.cache:
            ph = (np.asarray(off)[:, None] / XMAX) ** 2 * self.q[None]
            L = np.exp(-2j * np.pi * self.f[:self.nf, None, None] * ph).astype(np.complex64)
            Lh = np.conj(L.transpose(0, 2, 1))
            self.cache[key] = ((L * self.w.astype(np.float32)) @ Lh, L @ Lh)
        return self.cache[key]

    def operator(self, off):
        """P = L W (L^H L + e I)^-1 L^H = (L W L^H)(L L^H + e I)^-1, one small matrix
        per frequency. Missing traces just remove rows and columns."""
        off = np.asarray(off); first = off[0] - 50 * round((off[0] - 262) // 50)
        full = first + 50.0 * np.arange(60)
        use = np.round((off - first) / 50).astype(int)
        if len(off) != 60 and np.allclose(full[use], off):
            A, G = self._products(full); ix = np.ix_(range(self.nf), use, use); A, G = A[ix], G[ix]
        else:
            A, G = self._products(off); G = G.copy()
        G = G + self.eps * len(self.q) * np.eye(len(off), dtype=np.complex64)
        return A @ np.linalg.inv(G)

    def multiples(self, g, off):
        """g[cmp, offset, time], all CMPs sharing the same offsets."""
        P = self.operator(off)
        G = np.fft.rfft(g, self.nfft)
        M = np.zeros_like(G)
        M[..., :self.nf] = np.einsum("fxy,cyf->cxf", P, G[..., :self.nf], optimize=True)
        return np.fft.irfft(M, self.nfft)[..., :self.nt].astype(np.float32)


# ---------- migration ------------------------------------------------------------
def half_derivative(d):
    nfft = 2 * d.shape[-1]
    w = 2 * np.pi * np.fft.rfftfreq(nfft, DT)
    return np.fft.irfft(np.fft.rfft(d, nfft) * np.sqrt(-1j * w), nfft)[..., :d.shape[-1]].astype(np.float32)


@njit(parallel=True, fastmath=True, cache=True)
def kirchhoff_offset(d, h, v, dt, dx, maxdip, k1, k2):
    """2D prestack Kirchhoff time migration of one common-offset section.

    d[cmp,time] half-differentiated input, h half offset, v[cmp,time] rms velocity.
    The weight is the stationary-phase value 2 t0 /(v t^1.5 sqrt(2 pi)), which
    returns unit amplitude for a flat reflector at every offset.
    """
    nx, nt = d.shape
    out = np.zeros_like(d)
    tand = np.tan(maxdip)
    c = 2.0 * dx / np.sqrt(2 * np.pi)
    for ix in prange(nx):
        for k in range(k1, k2):
            t0 = k * dt; vv = v[ix, k]; a = 0.25 * t0 * t0; iv2 = 1 / (vv * vv)
            ap = 0.5 * vv * t0 * tand + 60.0
            na = int(ap / dx); acc = 0.0
            for j in range(max(0, ix - na), min(nx, ix + na + 1)):
                u = (j - ix) * dx
                t = np.sqrt(a + (u - h) ** 2 * iv2) + np.sqrt(a + (u + h) ** 2 * iv2)
                s = t / dt; m = int(s)
                if m >= nt - 1: continue
                r = abs(u) / ap
                tap = 1.0 if r < 0.7 else 0.5 * (1 + np.cos(np.pi * (r - 0.7) / 0.3))
                acc += tap * (d[j, m] + (s - m) * (d[j, m + 1] - d[j, m])) / (t * np.sqrt(t))
            out[ix, k] = acc * c * t0 / vv
    return out
