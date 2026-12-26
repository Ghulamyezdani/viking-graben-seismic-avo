"""Automatic, guided semblance picking on every 20th CMP."""
from pipeline import *

def pick(S, vels, guide, lo=0.97, hi=1.14, pen=6.0, k1=120, k2=900, step=5):
    """Dynamic programming: maximise semblance along time with a smooth velocity."""
    ks = np.arange(k1, k2, step); nv = len(vels)
    C = np.zeros((len(ks), nv)); B = np.zeros((len(ks), nv), int)
    r = vels[None] / guide[ks][:, None]
    top = np.where(ks * DT < 2.7, hi, 1.06)[:, None]     # little moveout sensitivity below 2.7 s
    A = np.where((r > lo) & (r < top), S[ks], -5.0)
    rel = r                                 # smoothness is measured relative to the guide
    C[0] = A[0]
    for i in range(1, len(ks)):
        tr = C[i - 1][:, None] - pen * (rel[i][None] - rel[i - 1][:, None]) ** 2 * 100
        B[i] = tr.argmax(0); C[i] = A[i] + tr.max(0)
    j = C[-1].argmax(); path = [j]
    for i in range(len(ks) - 1, 0, -1): j = B[i][j]; path.append(j)
    ratio = rel[np.arange(len(ks)), path[::-1]]
    return np.interp(np.arange(NK), ks, ratio)

def analyse(G, O, centres, guides, vels):
    R, keep = [], {}
    for c in centres:
        a, b = max(0, c - 2), min(NCMP, c + 3)
        g = G[a:b].reshape(-1, NK); o = O[a:b].reshape(-1)
        S = pr.semblance(g.astype(np.float64), o, vels, DT, 6, 0.5)
        R.append(pick(S, vels, guides[c])); keep[c] = S
    return np.array(R), keep


if __name__ == "__main__":
    vels = np.arange(1400, 3401, 25.0)
    gA, gB = (gaussian_filter1d(np.r_[v[0], v], 15)[:NK] for v in (well_vrms(4), well_vrms(5)))
    f = np.clip((np.arange(NCMP) - WELL[4]) / (WELL[5] - WELL[4]), 0, 1)[:, None]
    guide = (1 - f) * gA + f * gB
    f0 = os.path.join(WORK, 'pre_010.npy')
    if os.path.exists(f0): G, O = np.load(f0), np.load(os.path.join(WORK, 'off.npy'))
    else:
        G, O = preprocess(False, True); np.save(f0, G); np.save(os.path.join(WORK, 'off.npy'), O)
    centres = np.arange(20, NCMP - 10, 20)
    V = guide
    for it in range(2):                     # second pass uses demultipled gathers
        ratio, S = analyse(G, O, centres, guide, vels)
        ratio = np.array([np.median(ratio[max(0, i - 2):i + 3], 0) for i in range(len(ratio))])
        ratio = gaussian_filter(ratio, (3, 15))
        full = np.array([np.interp(np.arange(NCMP), centres, ratio[:, k]) for k in range(NK)]).T
        V = guide * full
        if it == 0:
            N = nmo_gathers(G, O, V, 0.6); D = radon(N, O, 0.10)
            G = nmo_gathers(D, O, V, 9.0, True)
    np.save(os.path.join(WORK, "vrms.npy"), V.astype(np.float32))
    np.savez(os.path.join(WORK, "vel_qc.npz"), centres=centres, vels=vels, guide=guide[centres],
             ratio=ratio, S4=S[800], S5=S[1580])
    print("velocity / well guide at 1.0,1.5,2.0,2.5,3.0 s")
    for n, c in WELL.items(): print(n, np.round((V / guide)[c, [250, 375, 500, 625, 750]], 3), V[c, [250, 375, 500, 625, 750]].round())
    r = (V / guide)[:, 250:800]; print("ratio range", r.min(), r.max())
