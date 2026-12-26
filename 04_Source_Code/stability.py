"""How much do the eight processing choices change AVO along the near-Base-Cretaceous reflector?

Horizon: the strong, continuous positive event just above the unconformity (2.41 s at Well B).
The weaker trough of the unconformity itself was tried first, but automatic picks jumped to
other events between CMP 1100 and 1520, so it is not used for statistics.
"""
from run_workflows import *
import csv, itertools, json

# interpreter's control points on the workflow-8 stack (CMP, two-way time in s)
SEEDS = np.array([(950, 2.105), (1000, 2.140), (1100, 2.220), (1250, 2.280), (1400, 2.292), (1500, 2.340),
                  (1572, 2.412), (1700, 2.440), (1800, 2.510), (1900, 2.555), (1950, 2.590)])

def track(S, lo, hi, sign=1, half=8, pen=0.15):
    """Best continuous path within +-32 ms of the control points (dynamic programming)."""
    x = np.arange(lo, hi + 1)
    c = np.round(np.interp(x + 1, SEEDS[:, 0], SEEDS[:, 1]) / DT).astype(int)
    X = gaussian_filter1d(S, 2, axis=0) * sign
    W = np.array([X[i, k - half:k + half + 1] for i, k in zip(x, c)]); W /= np.median(np.abs(W).max(1))
    W = np.minimum(W, 1.5); K = c[:, None] + np.arange(-half, half + 1)
    C = W[0].copy(); back = np.zeros(W.shape, int)
    for i in range(1, len(x)):
        tr = C[:, None] - pen * (K[i][None] - K[i - 1][:, None]) ** 2
        back[i] = tr.argmax(0); C = W[i] + tr.max(0)
    j = C.argmax(); out = np.zeros(len(x))
    for i in range(len(x) - 1, -1, -1): out[i] = K[i, j]; j = back[i, j]
    return x, out

def main():
    L0, L1 = 950, 1920                       # beyond CMP 1921 the event merges with the one below
    z = {w: np.load(os.path.join(WORK, f"w{w}.npz")) for w in range(1, 9)}
    z["98"], z["102"] = (np.load(os.path.join(WORK, f"w8_v{v}.npz")) for v in (98, 102))
    S8 = z[8]["S"]; x, hz = track(S8, L0, L1)
    hs = gaussian_filter1d(hz, 2); np.save(os.path.join(WORK, "bcu.npy"), np.c_[x + 1, hs * DT])
    print("Horizon time at CMP 951, 1100, 1573, 1921:", (hs[[0, 149, 622, -1]] * DT).round(3))
    A, B, F = {}, {}, {}
    for w, q in z.items():
        S, a, b = q["S"], q["A"], q["B"]; aa, bb = [], []
        for i, c in enumerate(x):            # snap to this workflow's own peak within 12 ms
            m = int(round(hs[i])); k = m - 3 + S[c, m - 3:m + 4].argmax()
            aa.append(a[c, k - 1:k + 2].mean()); bb.append(b[c, k - 1:k + 2].mean())
        sm = lambda v: gaussian_filter1d(np.array(v, float), 5)
        A[w], B[w] = sm(aa), sm(bb); s = np.median(np.abs(A[w])); A[w] /= s; B[w] /= s
    np.savez(os.path.join(WORK, "bcu_avo.npz"), x=x + 1, **{f"A{w}": A[w] for w in A}, **{f"B{w}": B[w] for w in B})
    MA, MB = (np.array([d[w] for w in range(1, 9)]) for d in (A, B)); N = (MA * MB > 0).sum(0)
    res = dict(n_cmp=len(x), agree8=float(((N == 0) | (N == 8)).mean()), agree7=float(((N <= 1) | (N >= 7)).mean()),
               grow_all8=float((N == 8).mean()), fall_all8=float((N == 0).mean()),
               spread_A=float(np.median(MA.std(0))), spread_B=float(np.median(MB.std(0))), median_absB=float(np.median(np.abs(MB))))
    R = (MA * MB > 0)[4:]; res["agree_radon4"] = float(((R.sum(0) == 0) | (R.sum(0) == 4)).mean())
    for w in range(1, 9): res[f"medianB_over_A_w{w}"] = float(np.median(B[w]) / np.median(A[w])); res[f"grow_w{w}"] = float((A[w] * B[w] > 0).mean())
    for v in ("98", "102"): res[f"grow_w8_v{v}"] = float((A[v] * B[v] > 0).mean()); res[f"medB_v{v}"] = float(np.median(B[v]) / np.median(A[v]))
    # 2^3 factorial: each contrast is orthogonal, so squared effects split the between-workflow variance
    D = np.array([[1 if f else -1 for f in workflow_flags(w)] for w in range(1, 9)]); names = ["balancing", "deconvolution", "Radon"]
    rows = []
    for nm, M in (("A", MA), ("B", MB)):
        tot = ((M - M.mean(0)) ** 2).sum()
        for r in (1, 2, 3):
            for c in itertools.combinations(range(3), r):
                e = (D[:, c].prod(1)[:, None] * M).mean(0)
                rows.append(dict(attribute=nm, term=" x ".join(names[j] for j in c), median_abs_effect=float(np.median(2 * np.abs(e))), variance_share=float(8 * (e ** 2).sum() / tot)))
    for r in rows: print(r["attribute"], r["term"], round(r["median_abs_effect"], 3), "%.1f%%" % (100 * r["variance_share"]))
    for k, v in res.items(): print(k, round(v, 3))
    out = os.path.join(ROOT, "09_Validation")
    with open(os.path.join(out, "factorial_effects.csv"), "w", newline="") as f: w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
    json.dump(res, open(os.path.join(out, "stability_summary.json"), "w"), indent=1)
    # section-wide vote: how many workflows say that amplitude grows with angle
    vote = sum((gaussian_filter(z[w]["A"] * z[w]["B"], (3, 2)) > 0).astype(np.uint8) for w in range(1, 9))
    np.save(os.path.join(WORK, "vote.npy"), vote)

if __name__ == "__main__": main()
