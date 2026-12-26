"""All report figures. Every figure is drawn from the saved results of the real line,
except figure 5, which is labelled synthetic."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, csv, json
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap
from wells import *
from run_workflows import *
from stability import SEEDS

FIG = os.path.join(ROOT, "07_Figures_and_Visualisations"); os.makedirs(FIG, exist_ok=True)
C = ["#257de0", "#f47230", "#00b894", "#f2a600"]; INK, SEC, GRID = "#191919", "#666666", "#e7e7e7"
DIV = LinearSegmentedColormap.from_list("d", ["#0f4a96", "#6aabf1", "#efefef", "#f59a68", "#b3400f"])
SEQ = LinearSegmentedColormap.from_list("s", ["#cce3fd", "#338ced", "#0e3d7e"])
plt.rcParams.update({"font.family": "Carlito", "font.size": 12, "axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "text.color": INK, "axes.labelcolor": SEC, "xtick.color": SEC, "ytick.color": SEC, "axes.edgecolor": "#c2c2c2", "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 170, "figure.constrained_layout.use": True, "lines.linewidth": 2})
t = T[:NK]; V = np.load(f"{WORK}/vrms.npy").astype(float)
z = lambda n: np.load(f"{WORK}/{n}.npz")
hz = np.load(f"{WORK}/bcu.npy")

def save(n): plt.savefig(os.path.join(FIG, n + ".png")); plt.close(); print(n, flush=True)
def seis(ax, d, x0, x1, t0, t1, title, clip=97, xl="CMP number", yl="Two-way time (s)"):
    v = np.percentile(np.abs(d), clip)
    im = ax.imshow(d.T, aspect="auto", cmap="gray_r", extent=[x0, x1, t1, t0], vmin=-v, vmax=v, interpolation="bilinear")
    ax.set(title=title, xlabel=xl, ylabel=yl); return im
def cbar(im, ax, lab): b = plt.colorbar(im, ax=ax, pad=.01, shrink=.8); b.set_label(lab); b.outline.set_visible(False); return b
def wells(ax, y):
    for n, c, l in ((4, WELL[4], "Well A"), (5, WELL[5], "Well B")):
        ax.axvline(c, color=C[1], lw=1.2); ax.text(c + 8, y, l, color=INK, fontsize=11, weight="bold", bbox=dict(fc="white", ec="none", pad=1, alpha=.8))
def grid(ax): ax.grid(color=GRID, lw=.8); ax.set_axisbelow(True)

def f01():
    fig, ax = plt.subplots(figsize=(12, 4.6)); ax.axis("off"); ax.set(xlim=(0, 12), ylim=(0, 4.6))
    def box(x, y, w, s, fc="#eef5fe"): ax.add_patch(plt.Rectangle((x, y), w, .95, fc=fc, ec="#9dc8f7")); ax.text(x + w / 2, y + .475, s, ha="center", va="center", fontsize=11)
    ar = lambda a, b: ax.annotate("", b, a, arrowprops=dict(arrowstyle="->", color=SEC, lw=1.3))
    top = ["Raw shots\n1,001 × 120", "Band-pass, zero-phase\nsignature, spreading gain", "Shot and channel\nbalancing (on/off)", "Predictive\ndeconvolution (on/off)", "NMO with guided\nvelocity picks"]
    bot = ["Radon demultiple\n(on/off)", "AVO fit, 5–30°\n8 sets of A and B", "Fit at Well A,\nblind test at Well B", "Stability along the\nnear-Base Cretaceous", "Kirchhoff migration\nand interpretation"]
    for i, s in enumerate(top): box(.1 + 2.4 * i, 3.2, 2.1, s, "#fdeee4" if "on/off" in s else "#eef5fe"); i < 4 and ar((2.2 + 2.4 * i, 3.67), (2.5 + 2.4 * i, 3.67))
    for i, s in enumerate(bot): box(.1 + 2.4 * i, .9, 2.1, s, "#fdeee4" if "on/off" in s else "#eef5fe")
    for i in range(3): ar((2.2 + 2.4 * i, 1.37), (2.5 + 2.4 * i, 1.37))
    ax.plot([10.75, 10.75, 1.15], [3.2, 2.5, 2.5], color=SEC, lw=1.3); ar((1.15, 2.5), (1.15, 1.85))
    ax.plot([1.15, 1.15, 10.75], [.9, .45, .45], color=SEC, lw=1.3); ar((10.75, .45), (10.75, .9))
    ax.text(.1, 4.35, "Processing and analysis workflow (orange boxes are the three tested choices)", weight="bold", fontsize=13); save("fig01_workflow")

def f02():
    D = load_raw(); s = np.array(D[500 * 120:501 * 120])[:, ::-1][:, ::-1][::-1]; g = T ** 1.5; near = np.array(D[119::120])
    fig, a = plt.subplots(1, 2, figsize=(13, 6.5)); i1 = seis(a[0], s * g, 262, 3237, 0, 6, "One raw shot record (field record 503)", xl="Source-receiver offset (m)")
    seis(a[1], near * g, 1, 1001, 0, 6, "Nearest channel (262 m) for every shot", xl="Shot number along the line")
    cbar(i1, a, "Amplitude × t^1.5 (arbitrary units)"); save("fig02_raw_data")

def f03():
    D = np.array(load_raw()[60000:72000:10]); ff = np.loadtxt(f"{ROOT}/02_Original_Dataset/FarField.dat"); f = np.fft.rfftfreq(1024, DT)
    amp = lambda d: (lambda q: 20 * np.log10(q / q.max()))(np.sqrt((np.abs(np.fft.rfft(d[:, 400:900] * np.hanning(500), 1024)) ** 2).mean(0)))
    H = pr.bandpass_response(3072, 3, 7, 75, 95) * pr.designature_response(3072, ff); d1 = pr.apply_spectrum(D, H, 3072)
    sh = np.array(load_raw()[60000:60000 + 120]); q = pr.apply_spectrum(sh, H, 3072) * T * vref() ** 2; d2 = pr.predictive_decon(q, .032, .24, 1.6, 4.4)
    fig, a = plt.subplots(1, 2, figsize=(13, 4.6))
    for d, l, c in ((D, "Raw", C[0]), (d1, "Band-pass + signature", C[1]), (d2, "+ deconvolution", C[2])): a[0].plot(f, amp(d), color=c, label=l)
    a[0].set(title="Amplitude spectrum, 1.6–3.6 s", xlabel="Frequency (Hz)", ylabel="Amplitude (dB below peak)", xlim=(0, 125), ylim=(-60, 2)); a[0].legend(loc="lower left"); grid(a[0])
    ts = (np.arange(500) - 28); a[1].plot(ts, ff, color=C[0], label="Supplied signature"); y = np.r_[ff, np.zeros(3596)]
    Z = np.fft.fftshift(np.fft.irfft(np.abs(np.fft.rfft(y)))); a[1].plot(np.arange(-2048, 2048), Z, color=C[1], label="After phase correction")
    a[1].set(title="Source signature before and after zero-phasing", xlabel="Time (ms)", ylabel="Pressure (supplied units)", xlim=(-60, 300)); a[1].legend(); grid(a[1]); save("fig03_spectrum_signature")

def f04():
    _, s, c = pr.balance_scalars(np.load(f"{WORK}/rms.npy")); fig, a = plt.subplots(1, 2, figsize=(13, 4))
    a[0].plot(np.arange(1, 1002), 100 * (np.exp(s) - 1), color=C[0], lw=1); a[0].set(title=f"Shot-strength anomalies (standard deviation {100*s.std():.1f} %)", xlabel="Shot number along the line", ylabel="Departure from local trend (%)")
    a[1].plot(262 + 25 * np.arange(120)[::-1], 100 * (np.exp(c) - 1), color=C[0], lw=1.5); a[1].set(title=f"Channel-sensitivity anomalies (standard deviation {100*c.std():.1f} %)", xlabel="Offset of channel (m)", ylabel="Departure from smooth trend (%)")
    for q in a: grid(q)
    save("fig04_balancing"); return s.std(), c.std()

def f05():
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()): import test_synthetic as ts
    pk = lambda g: np.array([np.abs(g[i, 496:505]).max() for i in range(60)]); fig, a = plt.subplots(1, 2, figsize=(13, 4.6)); x = ts.off
    rows = []
    a[0].plot(x, ts.amp, color=INK, lw=1.5, ls="--", label="True primary")
    a[0].plot(x, pk(ts.n1), color=C[1], label="With multiple"); 
    for q, c in ((.06, C[0]),): a[0].plot(x, pk(ts.n1 - pr.RadonDemultiple(ts.nt, qcut=q).multiples(ts.n1[None], x)[0]), color=c, label="After Radon (60 ms cut)")
    a[0].set(title="SYNTHETIC test: amplitude at the 2.0 s event", xlabel="Offset (m)", ylabel="Peak amplitude", xlim=(262, 3000), ylim=(0, 2.6)); a[0].legend(); grid(a[0])
    cuts = [.04, .06, .08, .1, .13]
    g = [ts.fit(ts.n0 - pr.RadonDemultiple(ts.nt, qcut=q).multiples(ts.n0[None], x)[0])[1] for q in cuts]
    a[1].plot([1e3 * q for q in cuts], [100 * (1 - v / ts.B) for v in g], "o-", color=C[0], ms=8); grid(a[1])
    for q, v in zip(cuts, g): a[1].annotate(f"{100*(1-v/ts.B):.0f} %", (1e3 * q, 100 * (1 - v / ts.B)), xytext=(6, 6), textcoords="offset points")
    a[1].set(title="SYNTHETIC test: gradient lost by Radon on a clean primary", xlabel="Radon cut (ms of residual moveout at 3,237 m)", ylabel="Loss of true gradient (%)", ylim=(-5, 35)); save("fig05_synthetic_radon")
    return dict(zip(cuts, g))

def f06():
    q = np.load(f"{WORK}/vel_qc.npz"); fig, a = plt.subplots(1, 3, figsize=(14, 5.4), width_ratios=[1, 1, 1.9])
    for ax, n, L in ((a[0], 4, "Well A"), (a[1], 5, "Well B")):
        im = ax.imshow(q[f"S{n}"], aspect="auto", cmap=SEQ, extent=[1400, 3400, 4.4, 0], vmin=0, vmax=.5); ax.plot(V[WELL[n]], t, color=C[1], label="Picked"); ax.plot(well_vrms(n)[:NK], t, color="white", ls="--", lw=1.5, label="From well times")
        ax.set(title=f"Semblance near {L}", xlabel="Stacking velocity (m/s)", ylabel="Two-way time (s)", xlim=(1400, 3200), ylim=(3.5, .5)); ax.legend(loc="lower left", fontsize=10, frameon=True, facecolor="#6aabf1", edgecolor="none", framealpha=.95)
    cbar(im, a[1], "Semblance"); im = a[2].imshow(V.T, aspect="auto", cmap=SEQ, extent=[1, 2142, 4.4, 0], vmin=1450, vmax=3000)
    cs = a[2].contour(np.arange(1, 2143), t, V.T, [1800, 2000, 2200, 2400, 2600], colors="white", linewidths=1); a[2].clabel(cs, fmt="%d")
    a[2].set(title="Stacking velocity model", xlabel="CMP number", ylabel="Two-way time (s)", ylim=(3.5, .3)); cbar(im, a[2], "Velocity (m/s)"); save("fig06_velocity")

def f07():
    r1, r8 = z("w3"), z("w7"); fig, a = plt.subplots(2, 3, figsize=(13, 11))
    for r, (g, L, c) in enumerate((("gA", "Well A", 60), ("gB", "Well B", 61))):
        b, d = r1[g][c], r8[g][c]; k = slice(350, 750); v = np.percentile(np.abs(b[:, k]), 97)
        for ax, y, ti in zip(a[r], (b, d, b - d), ("before Radon", "after Radon", "removed energy")):
            im = ax.imshow(y[:, k].T, aspect="auto", cmap="gray_r", extent=[250, 3250, 3, 1.4], vmin=-v, vmax=v); ax.set(title=f"{L}: {ti}", xlabel="Offset (m)", ylabel="Two-way time (s)")
        cbar(im, a[r], "Amplitude")
    save("fig07_radon_gathers")

def f08():
    fig, a = plt.subplots(2, 5, figsize=(14, 10.5), sharey="row"); lims = {4: (1900, 2200), 5: (2500, 3400)}
    for r, n in enumerate((4, 5)):
        w = load_well(n); s = (w["z"] > lims[n][0]) & (w["z"] < lims[n][1]); L = "AB"[r]
        for ax, k, ti, sc in zip(a[r], ("gr", "vp", "vs", "rho"), ("Gamma ray (API)", "P velocity (km/s)", "S velocity (km/s)", "Density (g/cm³)"), (1, 1e3, 1e3, 1e3)):
            ax.plot(w[k][s] / sc, w["z"][s], color=C[0], lw=.8); ax.set_xlabel(ti); grid(ax)
        e = (w["el_z"] > lims[n][0]) & (w["el_z"] < lims[n][1]); a[r, 4].plot(w["oil"][e], w["el_z"][e], color=C[2], lw=1, label="Oil"); a[r, 4].plot(w["gas"][e], w["el_z"][e], color=C[1], lw=1, label="Gas"); a[r, 4].set_xlabel("Fluid volume (fraction)"); a[r, 4].legend(loc="lower right"); grid(a[r, 4])
        a[r, 0].set_ylim(lims[n][::-1]); a[r, 0].set_ylabel("Measured depth (m)"); a[r, 0].set_title(f"Well {L} (file: well {n})")
    save("fig08_well_logs")

def f09():
    fig, a = plt.subplots(2, 4, figsize=(14, 11))
    for r, L in enumerate("AB"):
        d1, s, sn = z("tie_w1")[L + "0"], z("tie_w8")[L + "1"], z("tie_w8")[L + "2"]; d8 = z("tie_w8")[L + "0"]; m = (sn < .5) & (sn > .05); t1 = 1.6 + d1.shape[1] * DT
        for ax, y, ti in zip(a[r], (d1, d8, s), ("workflow 1", "workflow 8", "synthetic from logs")):
            y = np.where(m, y, np.nan); v = np.nanpercentile(np.abs(y), 97); ax.imshow(y.T, aspect="auto", cmap="gray_r", extent=[250, 3250, t1, 1.6], vmin=-v, vmax=v); ax.set(title=f"Well {L}: {ti}", xlabel="Offset (m)", ylabel="Two-way time (s)", xlim=(250, 2600))
        f = lambda y: (lambda q: q / q.std())(np.nansum(np.where(m, y, 0), 0) / m.sum(0)); tt = 1.6 + np.arange(d1.shape[1]) * DT
        for y, c, l in ((d8, C[0], "Workflow 8"), (s, C[1], "Synthetic")): a[r, 3].plot(f(y), tt, color=c, lw=1.6, label=l)
        a[r, 3].set(title=f"Well {L}: 5–30° average", xlabel="Amplitude (normalised)", ylabel="Two-way time (s)", ylim=(t1, 1.6)); a[r, 3].legend(loc="lower right"); grid(a[r, 3])
    save("fig09_well_ties")

def f10():
    R = {r["workflow"]: r for r in csv.DictReader(open(f"{ROOT}/09_Validation/well_validation.csv"))}; ws = [f"w{i}" for i in range(1, 9)]
    lab = ["1  none", "2  balance", "3  decon", "4  balance + decon", "5  Radon", "6  balance + Radon", "7  decon + Radon", "8  all three"]
    fig, a = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True); y = np.arange(8)
    for ax, L, ti in ((a[0], "A", "Well A (used for tuning)"), (a[1], "B", "Well B (blind test)")):
        v = [float(R[w]["corr_" + L]) for w in ws]; n = [float(R[w]["null95_" + L]) for w in ws]; ax.barh(y, v, .55, color=C[0], label="Gather correlation"); ax.plot(n, y, "|", color=INK, ms=16, mew=2, label="95th percentile at wrong time shifts")
        for i, q in enumerate(v): ax.text(max(q, n[i]) + .012, i, f"{q:.2f}", va="center")
        ax.set(title=ti, xlabel="Correlation with log-based synthetic gather", yticks=y, yticklabels=lab, xlim=(0, .62)); ax.grid(axis="x", color=GRID); ax.set_axisbelow(True)
    a[0].invert_yaxis(); a[0].legend(loc="upper right"); save("fig10_blind_validation")

def f11():
    fig, a = plt.subplots(2, 1, figsize=(13, 13))
    for ax, w, ti in ((a[0], "w1", "Workflow 1: no balancing, deconvolution or Radon"), (a[1], "w8", "Workflow 8: all three steps")):
        im = seis(ax, z(w)["S"][60:, 300:825], 61, 2142, 1.2, 3.3, ti + " (5–30° stack)"); wells(ax, 1.27); cbar(im, ax, "Amplitude")
    save("fig11_stacks")

FAULTS = [((1062, 2.20), (1118, 2.62)), ((948, 2.20), (1000, 2.62)), ((440, 1.80), (462, 2.42)), ((1722, 2.60), (1752, 3.05))]
def f12():
    S = z("w8_mig")["S"]; fig, a = plt.subplots(2, 1, figsize=(13, 14))
    for i, ax in enumerate(a): im = seis(ax, S[60:, 300:825], 61, 2142, 1.2, 3.3, ("Prestack time-migrated section, workflow 8", "The same section with my interpretation")[i]); wells(ax, 1.27); cbar(im, ax, "Amplitude")
    ax = a[1]; ax.plot(hz[:, 0], hz[:, 1], color=C[2], lw=2.5, label="Near-Base Cretaceous reflector (tracked)")
    for k, (p, q) in enumerate(FAULTS): ax.plot([p[0], q[0]], [p[1], q[1]], color=C[1], lw=2.2, ls="--", label="Possible fault" if k == 0 else None)
    ax.annotate("Dipping layers cut off\nupwards (angular\nunconformity)", (1830, 2.72), (1880, 3.12), arrowprops=dict(arrowstyle="->", color=INK), bbox=dict(fc="white", ec="none", alpha=.85), fontsize=11)
    ax.legend(loc="lower left", facecolor="white", frameon=True, framealpha=.9, edgecolor="none"); save("fig12_migration_interpretation")

def f13():
    q = z("bcu_avo"); x = q["x"]; fig, a = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    for ax, k, ti in ((a[0], "A", "Intercept A along the near-Base Cretaceous reflector"), (a[1], "B", "Gradient B along the same reflector")):
        for ws, c, l in (((1, 2, 3, 4), C[1], "Workflows 1–4 (no Radon)"), ((5, 6, 7, 8), C[0], "Workflows 5–8 (with Radon)")):
            M = np.array([q[f"{k}{w}"] for w in ws]); ax.fill_between(x, M.min(0), M.max(0), color=c, alpha=.3, lw=0); ax.plot(x, M.mean(0), color=c, label=l)
        ax.axhline(0, color="#c2c2c2", lw=1); ax.set(title=ti, ylabel="Relative to median |A|"); grid(ax); ax.axvline(WELL[5], color=SEC, lw=1, ls=":"); ax.set_xlim(951, 1921)
    a[0].legend(loc="upper right", ncols=2); a[0].set_ylim(-.3, 3); a[1].set_xlabel("CMP number (dotted line: Well B; bands show the range of the four workflows)"); save("fig13_avo_along_horizon")

def f14():
    R = list(csv.DictReader(open(f"{ROOT}/09_Validation/factorial_effects.csv"))); fig, a = plt.subplots(1, 2, figsize=(13, 3.8), sharey=True); lab = ["Balancing", "Deconvolution", "Radon", "Interactions"]
    for ax, k, ti in ((a[0], "A", "Intercept A"), (a[1], "B", "Gradient B")):
        r = [float(q["variance_share"]) * 100 for q in R if q["attribute"] == k]; v = r[:3] + [sum(r[3:])]; ax.barh(lab, v, .5, color=C[0]); [ax.text(q + 1.2, i, f"{q:.0f} %", va="center") for i, q in enumerate(v)]
        ax.set(title=ti, xlabel="Share of the variation between workflows (%)", xlim=(0, 100)); ax.grid(axis="x", color=GRID); ax.set_axisbelow(True)
    a[0].invert_yaxis(); save("fig14_factorial")

def f15():
    v = np.load(f"{WORK}/vote.npy"); S = np.abs(hilbert(z("w8")["S"], axis=1)); e = gaussian_filter(S, (3, 2)); th = np.percentile(e[60:2110, 450:700], 60)
    M = np.ma.masked_where(e < th, v); cm = plt.get_cmap(DIV, 9); fig, ax = plt.subplots(figsize=(13, 6.6)); d = z("w8")["S"][800:2100, 450:700]; seis(ax, d, 801, 2100, 1.8, 2.8, "")
    im = ax.imshow(M[800:2100, 450:700].T, aspect="auto", cmap=cm, extent=[801, 2100, 2.8, 1.8], vmin=-.5, vmax=8.5, alpha=.72, interpolation="nearest"); wells(ax, 1.83); ax.plot(hz[:, 0], hz[:, 1], color=INK, lw=1)
    b = cbar(im, ax, "Workflows where amplitude grows with angle"); b.set_ticks(range(0, 9, 2)); ax.set_title("AVO agreement map: 0 or 8 = all workflows agree; middle values depend on processing"); save("fig15_stability_map")

if __name__ == "__main__":
    want = sys.argv[1:] or [f"{i:02d}" for i in range(1, 16)]
    for w in want:
        r = globals()["f" + w]()
        if r is not None: print("  ", r)
