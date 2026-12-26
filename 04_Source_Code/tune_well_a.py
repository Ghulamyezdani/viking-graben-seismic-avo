"""Choose the Radon cut at Well A only. Well B is never read here.

The final choice (60 ms) is a judgement, not an automatic optimum. A 40 ms cut ties Well A
slightly better, but the synthetic test shows that it weakens the true AVO gradient more.
"""
from wells import *
import csv

if __name__ == "__main__":
    V = np.load(os.path.join(WORK, "vrms.npy")).astype(float); c = WELL[4]; lo, hi = c - 60, c + 60
    G = np.load(os.path.join(WORK, "pre_010.npy"), mmap_mode="r")[lo:hi].copy(); O = np.load(os.path.join(WORK, "off.npy"))[lo:hi]
    N0 = spreading_fix(nmo_gathers(G, O, V[lo:hi]), O, V[lo:hi]); refl = reflectivity(4, V); rows = []
    k1, k2 = int(1.6 / DT), int(2.2 / DT)
    for q in (None, .04, .06, .08, .10, .13):
        N = N0 if q is None else radon(N0, O, q)
        sp = data_wavelet_spectrum(N[:, 5:35], k1, k2)
        b, _, _ = tie(N[c - lo - 2:c - lo + 3].mean(0), 4, V, sp, k1, k2, refl=refl)
        rows.append(dict(radon_cut_ms="none" if q is None else int(q * 1000), corr=round(float(b[0]), 3), phase_deg=b[1], shift_ms=round(b[2] * 1e3)))
        print(rows[-1], flush=True)
    d = os.path.join(ROOT, "09_Validation"); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "radon_cut_tuning_well_a.csv"), "w", newline="") as f: w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
