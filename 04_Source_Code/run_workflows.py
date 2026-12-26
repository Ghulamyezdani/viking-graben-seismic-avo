"""Run the workflows on the full line and keep compact results.
Usage: run_workflows.py 1 2 ... (add v98 / v102 for the velocity tests, m for migration)
"""
from wells import *

def interval_velocity(V):
    """Smooth Dix interval velocity, used only to convert offset to angle."""
    t = T[1:NK]; v2t = V[:, 1:] ** 2 * t
    vi2 = np.gradient(v2t, DT, axis=1)
    vi = np.sqrt(np.clip(vi2, 1450.0 ** 2, 4500.0 ** 2))
    vi = np.concatenate([vi[:, :1], vi], 1)
    return gaussian_filter(vi, (10, 15))

def avo_fit(N, V, smin=0.09, smax=0.5, half=2):
    """Least-squares A + B sin^2(theta) on 5-CMP supergathers, 5 to 30 degrees."""
    vi = interval_velocity(V); t = T[:NK]; k = np.arange(NK)
    n = len(N); A = np.zeros((n, NK), np.float32); B = A.copy(); S = A.copy(); F = A.copy()
    for i in range(n):
        a, b = max(0, i - half), min(n, i + half + 1)
        live = (N[a:b] != 0).sum(0); g = N[a:b].sum(0) / np.maximum(live, 1)
        s2 = sin_angle(t[None], OFFN[:, None], vi[i], V[i]) ** 2
        m = (s2 > smin ** 2) & (s2 < smax ** 2) & (live > 0)
        c0 = m.sum(0); x = (s2 * m).sum(0); xx = (s2 ** 2 * m).sum(0); y = (g * m).sum(0); xy = (g * s2 * m).sum(0)
        d = c0 * xx - x * x; ok = (c0 >= 8) & (d > 1e-6)
        B[i, ok] = ((c0 * xy - x * y)[ok] / d[ok]); A[i, ok] = (y - B[i] * x)[ok] / c0[ok]
        S[i] = y / np.maximum(c0, 1)
        fm = m & (s2 > 0.38 ** 2); F[i] = (g * fm).sum(0) / np.maximum(fm.sum(0), 1)
    return A, B, S, F

if __name__ == "__main__":
    args = sys.argv[1:]
    V0 = np.load(os.path.join(WORK, "vrms.npy")).astype(float)
    mig = "m" in args; fac = .98 if "v98" in args else 1.02 if "v102" in args else 1.0
    for w in [int(a) for a in args if a.isdigit()]:
        V = V0 * fac; b, d, r = workflow_flags(w); t0 = time.time()
        G, O = preprocess(b, d); N = spreading_fix(nmo_gathers(G, O, V), O, V); del G
        if r: N = radon(N, O)
        tag = f"w{w}" + ("" if fac == 1 else f"_v{int(round(fac * 100))}") + ("_mig" if mig else "")
        if mig: N = migrate(N, O, V)
        A, B, S, F = avo_fit(N, V)
        np.savez(os.path.join(WORK, tag + ".npz"), A=A, B=B, S=S, F=F, gA=N[WELL[4] - 60:WELL[4] + 61], gB=N[WELL[5] - 60:WELL[5] + 61])
        print(tag, "done %.0f s" % (time.time() - t0), flush=True)
