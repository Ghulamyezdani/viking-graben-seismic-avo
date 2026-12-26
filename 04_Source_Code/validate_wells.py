"""Fit phase, shift and one scale at Well A for each workflow, freeze them, then test Well B once.

Only a small time shift (+-20 ms) is allowed at Well B, because the two wells have separate
time-depth tables. Phase, spectrum and scale stay as found at Well A.
"""
from wells import *
import csv, json
WIN = {4: (1.60, 2.20), 5: (1.60, 2.48)}     # s; logs with a trusted time-depth table

def attributes(g, sn, k1, k2):
    """Least-squares A and B over 5-30 degrees for one gather [offset,time from K0]."""
    s2 = sn[:, ::4][:, k1 - K0:k2 - K0] ** 2; d = g
    m = (s2 > .09 ** 2) & (s2 < .5 ** 2) & (d != 0)
    n = m.sum(0); x = (s2 * m).sum(0); xx = (s2 ** 2 * m).sum(0); y = (d * m).sum(0); xy = (d * s2 * m).sum(0)
    D = n * xx - x * x; B = (n * xy - x * y) / D; return (y - B * x) / n, B

def evaluate(tag, V, refl):
    z = np.load(os.path.join(WORK, tag + ".npz")); out = {"workflow": tag}
    g = {4: z["gA"], 5: z["gB"]}; ks = {n: (int(a / DT), int(b / DT)) for n, (a, b) in WIN.items()}
    spec = data_wavelet_spectrum(g[4][:, 5:35], *ks[4])
    dA = g[4][58:63].mean(0); b, _, _ = tie(dA, 4, V, spec, *ks[4], refl=refl[4])
    out.update(phase=b[1], shift_A=b[2] * 1e3, scale=b[3])
    def live(q): return q.sum(0) / np.maximum((q != 0).sum(0), 1)
    dB = live(g[5][58:63]); sB = (-2,)
    for sh in np.arange(b[2] - .020, b[2] + .0201, .002):
        s = convolve(refl[5][1], spec, b[1], sh); c = compare(dB, s, refl[5][2], *ks[5])
        if c[0] > sB[0]: sB = (c[0], sh)
    out["shift_B"] = sB[1] * 1e3; keep = {}
    for n, d, sh in ((4, live(g[4][58:63]), b[2]), (5, dB, sB[1])):
        k1, k2 = ks[n]; s = b[3] * convolve(refl[n][1], spec, b[1], sh); L = "AB"[n == 5]
        c = compare(d, s, refl[n][2], k1, k2); out[f"corr_{L}"] = c[0]; out[f"scale_ratio_{L}"] = c[1]
        dd, ss = d[:, k1:k2], s[:, k1 - K0:k2 - K0]
        sn = refl[n][2][:, ::4][:, k1 - K0:k2 - K0]; m = (sn < .5) & (sn > .05) & (dd != 0)
        out[f"misfit_{L}"] = np.sqrt(((dd - ss)[m] ** 2).sum() / (ss[m] ** 2).sum())
        ad, bd = attributes(dd, refl[n][2], k1, k2); as_, bs = attributes(ss, refl[n][2], k1, k2)
        out[f"corr_Aattr_{L}"] = np.corrcoef(ad, as_)[0, 1]; out[f"corr_Battr_{L}"] = np.corrcoef(bd, bs)[0, 1]
        # chance level: the same frozen synthetic against 41 mis-placed time shifts beyond +-60 ms
        nul = []
        for j in np.r_[-35:-14, 15:36]:
            q = d[:, k1 + j:k2 + j]; r = compare(np.pad(q, ((0, 0), (k1, 0))), s, refl[n][2], k1, k1 + q.shape[1])[0]; nul.append(r)
        out[f"null95_{L}"] = np.percentile(nul, 95); keep[L] = (dd, ss, sn, ad, bd, as_, bs)
    return out, keep

if __name__ == "__main__":
    V = np.load(os.path.join(WORK, "vrms.npy")).astype(float); refl = {n: reflectivity(n, V) for n in (4, 5)}
    tags = [t for t in [f"w{i}" for i in range(1, 9)] + ["w8_v98", "w8_v102", "w1_mig", "w8_mig"] if os.path.exists(os.path.join(WORK, t + ".npz"))]
    rows = []
    for t in tags:
        fac = .98 if "v98" in t else 1.02 if "v102" in t else 1
        r, k = evaluate(t, V, refl); rows.append(r)
        np.savez(os.path.join(WORK, "tie_" + t + ".npz"), **{f"{L}{i}": a for L in "AB" for i, a in enumerate(k[L])})
        print(t, " ".join(f"{a}={b:.2f}" for a, b in r.items() if a != "workflow"), flush=True)
    os.makedirs(os.path.join(ROOT, "09_Validation"), exist_ok=True)
    with open(os.path.join(ROOT, "09_Validation", "well_validation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
