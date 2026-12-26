"""Well logs -> angle-dependent synthetic gathers (exact Zoeppritz)."""
from pipeline import *
from scipy.signal import medfilt, hilbert
from scipy.optimize import least_squares

FINE = 0.001


@np.errstate(invalid="ignore", divide="ignore")
def rpp(vp1, vs1, r1, vp2, vs2, r2, sin1):
    """Exact P-P reflection coefficient (Aki & Richards); sin1 = sine of incidence angle."""
    p = sin1 / vp1
    c = lambda v: np.sqrt((1 - (p * v) ** 2).astype(complex))
    ci1, ci2, cj1, cj2 = c(vp1), c(vp2), c(vs1), c(vs2)
    a = r2 * (1 - 2 * vs2 ** 2 * p ** 2) - r1 * (1 - 2 * vs1 ** 2 * p ** 2)
    b = r2 * (1 - 2 * vs2 ** 2 * p ** 2) + 2 * r1 * vs1 ** 2 * p ** 2
    cc = r1 * (1 - 2 * vs1 ** 2 * p ** 2) + 2 * r2 * vs2 ** 2 * p ** 2
    d = 2 * (r2 * vs2 ** 2 - r1 * vs1 ** 2)
    E = b * ci1 / vp1 + cc * ci2 / vp2; F = b * cj1 / vs1 + cc * cj2 / vs2
    G = a - d * ci1 / vp1 * cj2 / vs2; H = a - d * ci2 / vp2 * cj1 / vs1
    D = E * F + G * H * p ** 2
    return (((b * ci1 / vp1 - cc * ci2 / vp2) * F - (a + d * ci1 / vp1 * cj2 / vs2) * H * p ** 2) / D).real


def gardner_from_a():
    """rho = a Vp^b fitted above the unconformity in Well A (1160-1960 m)."""
    w = load_well(4); s = (w["z"] > 1160) & (w["z"] < 1960) & np.isfinite(w["vp"] * w["rho"])
    b, a = np.polyfit(np.log(w["vp"][s]), np.log(w["rho"][s]), 1)
    return np.exp(a), b


def timed_logs(n):
    """Upscaled (Backus) Vp, Vs, density on a 1 ms two-way-time grid; NaN outside the logs."""
    w = load_well(n); vp, vs, rho = (np.array(w[k]) for k in ("vp", "vs", "rho"))
    for a in (vp, vs, rho):
        g = np.isfinite(a); m = medfilt(np.where(g, a, np.nanmedian(a)), 9); a[g] = m[g]
    if n == 5:                              # no density log above 2749 m in Well B
        a, b = gardner_from_a(); s = (w["z"] < 2690)
        rho[s] = a * vp[s] ** b
        # shear gaps: linear Vs(Vp) fitted to the Well B samples that have both logs
        both = np.isfinite(vp * vs) & s; miss = np.isfinite(vp) & ~np.isfinite(vs) & s
        vs[miss] = np.polyval(np.polyfit(vp[both], vs[both], 1), vp[miss])
    t = np.interp(w["z"], w["td_z"], w["td_t"], np.nan, np.nan)
    e = np.arange(1.3, 3.1, FINE); tc = e[:-1] + FINE / 2
    good = np.isfinite(vp * vs * rho * t); i = np.digitize(t[good], e) - 1
    cnt = np.bincount(i[(i >= 0) & (i < len(tc))], minlength=len(tc)).astype(float); cnt[cnt == 0] = np.nan
    av = lambda x: np.bincount(i[(i >= 0) & (i < len(tc))], x[good][(i >= 0) & (i < len(tc))], len(tc)) / cnt
    R = av(rho); return tc, np.sqrt(1 / av(1 / (rho * vp ** 2)) / R), np.sqrt(1 / av(1 / (rho * vs ** 2)) / R), R


def fill(x, gap=12):
    """Bridge holes up to `gap` ms; longer holes stay NaN."""
    g = np.where(np.isfinite(x))[0]; y = np.interp(np.arange(len(x)), g, x[g], np.nan, np.nan)
    for a, b in zip(g[:-1], g[1:]):
        if b - a > gap: y[a + 1:b] = np.nan
    return y


def sin_angle(t0, x, vint, vrms):
    """Incidence angle from offset (Walden's approximation)."""
    return np.minimum(vint / vrms * x / np.sqrt(x ** 2 + (vrms * t0) ** 2), 0.95)


def reflectivity(n, V):
    """Fine reflectivity [offset, time] at nominal offsets, with sin(angle)."""
    tc, vp, vs, r = timed_logs(n); vp, vs, r = map(fill, (vp, vs, r))
    vr = np.interp(tc, T[:NK], V[WELL[n]])
    out = np.zeros((NOFF, len(tc)))
    vsm = smooth_nan(vp, 100)
    for j, x in enumerate(OFFN):
        s = sin_angle(tc, x, vsm, vr)
        q = rpp(vp[:-1], vs[:-1], r[:-1], vp[1:], vs[1:], r[1:], np.minimum(s[1:] * vp[:-1] / vsm[1:], .97))
        out[j, 1:] = np.nan_to_num(q)
    return tc, out, sin_angle(tc[None], OFFN[:, None], vsm, vr)


def smooth_nan(x, n):
    g = np.isfinite(x).astype(float)
    return gaussian_filter1d(np.where(g > 0, x, 0), n / 2.5) / np.maximum(gaussian_filter1d(g, n / 2.5), 1e-3)


def data_wavelet_spectrum(gather, k1, k2):
    """Smoothed amplitude spectrum of the gathers, on the FINE grid (4096 samples)."""
    d = gather[..., k1:k2].reshape(-1, k2 - k1) * np.hanning(k2 - k1)
    a = np.sqrt((np.abs(np.fft.rfft(d, 1024)) ** 2).mean(0)); a = gaussian_filter1d(a, 10)
    f = np.fft.rfftfreq(4096, FINE)
    return np.interp(f, np.fft.rfftfreq(1024, DT), a, right=0) / a.max()


def convolve(R, spec, phase_deg, shift):
    """Convolve fine reflectivity with a constant-phase wavelet and sample at 4 ms.
    The grid starts at 1.3 s; returned array covers samples 325 onwards."""
    f = np.fft.rfftfreq(4096, FINE)
    W = spec * np.exp(1j * np.radians(phase_deg)) * np.exp(-2j * np.pi * f * (shift + FINE / 2))
    s = np.fft.irfft(np.fft.rfft(R, 4096) * W, 4096)
    return s[..., :1800:4]


K0 = 325                                   # sample index of 1.3 s


def compare(data, syn, sn, k1, k2, smax=0.5, smin=0.05):
    """Correlation, best scale and normalised misfit over angles below 30 degrees."""
    d = data[:, k1:k2]; s = syn[:, k1 - K0:k2 - K0]; a = sn[:, ::4][:, k1 - K0:k2 - K0]
    m = (a < smax) & (a > smin) & (d != 0) & (s != 0)
    d, s = d[m], s[m]
    c = (d @ s) / np.sqrt((d @ d) * (s @ s)); g = (d @ s) / (s @ s)
    return c, g, np.sqrt(((d - g * s) ** 2).sum() / (d @ d))


def tie(data, n, V, spec, k1, k2, phases=np.arange(-180, 180, 5), shifts=np.arange(-0.030, 0.0301, 0.002),
        smax=0.5, refl=None):
    """Grid search for constant phase and shift giving the highest gather correlation."""
    tc, R, sn = refl if refl is not None else reflectivity(n, V)
    a = sn[:, ::4][:, k1 - K0:k2 - K0]; d = data[:, k1:k2]; best = (-2,)
    for sh in shifts:
        s0, s9 = (convolve(R, spec, p, sh)[:, k1 - K0:k2 - K0] for p in (0, 90))
        m = (a < smax) & (a > 0.05) & (d != 0) & (s0 != 0)
        x, y, z = s0[m], s9[m], d[m]
        for ph in np.radians(phases):
            s = np.cos(ph) * x + np.sin(ph) * y
            c = z @ s / np.sqrt((z @ z) * (s @ s))
            if c > best[0]:
                g = z @ s / (s @ s)
                best = (c, int(round(np.degrees(ph))), sh, g, np.sqrt(((z - g * s) ** 2).sum() / (z @ z)))
    return best, R, sn
