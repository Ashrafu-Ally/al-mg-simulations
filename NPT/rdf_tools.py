"""
rdf_tools.py  --  g(r) and glass / crystal / liquid indicators for cubic cells.

Numpy + scipy + matplotlib only for the maths; ASE is imported lazily
(only when analysing a trajectory file).

CLI:  python rdf_tools.py <run_directory>
"""
import csv
import json
import os
import sys
import numpy as np
from scipy.signal import find_peaks

R_MAX_DEFAULT = 10.0   # A
NBINS = 200


def _pair_r(pos, L):
    d = pos[:, None, :] - pos[None, :, :]
    d -= L * np.round(d / L)
    return np.sqrt((d ** 2).sum(-1))


def rdf_frame(pos, species, L, r_max, nbins=NBINS):
    """Total and partial g(r) of one cubic frame (minimum-image convention).
    species: list of element symbols.  Returns r, {'total': g, 'Al-Al': g, ...}"""
    pos = np.asarray(pos, float)
    n = len(pos)
    species = np.asarray(species)
    names = sorted(set(species.tolist()))
    idx = np.array([names.index(s) for s in species])
    rr = _pair_r(pos, L)
    iu = np.triu_indices(n, 1)
    rij, ti, tj = rr[iu], idx[iu[0]], idx[iu[1]]
    edges = np.linspace(0.0, r_max, nbins + 1)
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4.0 * np.pi / 3.0 * (edges[1:] ** 3 - edges[:-1] ** 3)
    V = L ** 3
    out = {}
    h, _ = np.histogram(rij, edges)
    out["total"] = 2.0 * h * V / (n * (n - 1) * shell)
    counts = {k: int((idx == k).sum()) for k in range(len(names))}
    for a in range(len(names)):
        for b in range(a, len(names)):
            m = ((ti == a) & (tj == b)) | ((ti == b) & (tj == a))
            h, _ = np.histogram(rij[m], edges)
            na, nb = counts[a], counts[b]
            if a == b:
                if na < 2:
                    continue
                g = 2.0 * h * V / (na * (na - 1) * shell)
            else:
                g = h * V / (na * nb * shell)
            out["%s-%s" % (names[a], names[b])] = g
    return r, out


def rdf_average(frames, r_max=None, nbins=NBINS):
    """frames: list of (pos, species, L).  Average g(r) over frames."""
    if r_max is None:
        r_max = min(R_MAX_DEFAULT, 0.49 * min(f[2] for f in frames))
    acc, r = {}, None
    for pos, sp, L in frames:
        r, g = rdf_frame(pos, sp, L, r_max, nbins)
        for k, v in g.items():
            acc[k] = acc.get(k, 0.0) + v
    return r, {k: v / len(frames) for k, v in acc.items()}


def _smooth(y, w=5):
    pad = w // 2
    return np.convolve(np.pad(y, (pad, pad), mode="edge"), np.ones(w) / w, mode="valid")


def rdf_metrics(r, g):
    """Indicators from a total g(r).  Returns dict or None if r-range too short."""
    gs = _smooth(g)
    m1 = (r >= 2.0) & (r <= 4.2)
    if not m1.any():
        return None
    i1 = int(np.argmax(np.where(m1, gs, -1.0)))
    r1, g1 = float(r[i1]), float(gs[i1])
    lo, hi = 1.12 * r1, min(1.8 * r1, float(r[-1]))
    m2 = (r >= lo) & (r <= hi)
    if m2.sum() < 4:
        return None
    i2 = int(np.argmin(np.where(m2, gs, 1e9)))
    rmin, gmin = float(r[i2]), float(gs[i2])
    R = gmin / g1 if g1 > 0 else float("nan")
    # second-shell sub-peaks (splitting is the classic glass fingerprint)
    ms = (r >= rmin) & (r <= min(2.4 * r1, float(r[-1])))
    pk, _ = find_peaks(gs[ms], prominence=0.04)
    split = len(pk) >= 2
    # deep valleys (g < 0.35) beyond the first peak -> long-range crystalline order
    mv = r >= 1.12 * r1
    vl, _ = find_peaks(-gs[mv], height=-0.35, prominence=0.05)
    return dict(r1=r1, g1=g1, r_min=rmin, g_min=gmin, R_WA=float(R),
                n_second_shell_peaks=int(len(pk)), second_peak_split=bool(split),
                n_deep_valleys=int(len(vl)))


def classify(m):
    """Heuristic label.  Thresholds are rules of thumb: always look at the plot."""
    if m is None:
        return "inconclusive (r-range too short)"
    if m["n_deep_valleys"] >= 3:
        return "crystalline-like"
    if m["n_deep_valleys"] == 2 or (m["n_deep_valleys"] == 1 and m["g_min"] < 0.2):
        return "partially ordered (check plot)"
    if m["R_WA"] >= 0.5:
        return "liquid-like"
    if m["second_peak_split"]:
        return "glass-like (amorphous, split 2nd peak)"
    return "amorphous, unsplit 2nd peak (supercooled-liquid-like)"


def save_rdf(path, r, g):
    keys = ["total"] + sorted(k for k in g if k != "total")
    with open(path, "w") as fh:
        fh.write("# r(A) " + " ".join(keys) + "\n")
        for i in range(len(r)):
            fh.write("%.4f " % r[i] + " ".join("%.5f" % g[k][i] for k in keys) + "\n")


def analyze_frames(frames_meta, outdir, n_melt=None):
    """frames_meta: list of dict(pos, species, L, step, stage, T).
    Writes rdf_melt.dat, rdf_final.dat, rdf_metrics_vs_T.csv, rdf_summary.json, rdf_plot.png"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not frames_meta:
        return None
    r_max = min(R_MAX_DEFAULT, 0.49 * min(f["L"] for f in frames_meta))
    # windows
    melt = [f for f in frames_meta if f["stage"] == "melt"]
    if n_melt:
        melt = [f for f in melt if f["step"] >= 0.5 * n_melt] or melt
    final_stage = frames_meta[-1]["stage"]
    final = [f for f in frames_meta if f["stage"] == final_stage]
    final = final[-max(3, len(final) // 2):] if len(final) > 3 else final
    summary = {"r_max_A": r_max, "n_frames": len(frames_meta)}
    rg = {}
    for name, sel in (("melt", melt), ("final", final)):
        if not sel:
            continue
        r, g = rdf_average([(f["pos"], f["species"], f["L"]) for f in sel], r_max)
        rg[name] = (r, g)
        save_rdf(os.path.join(outdir, "rdf_%s.dat" % name), r, g)
        m = rdf_metrics(r, g["total"])
        summary[name] = dict(frames=len(sel), step_range=[sel[0]["step"], sel[-1]["step"]],
                             T_target=sel[-1]["T"], metrics=m, verdict=classify(m))
    # per-frame metrics vs T
    rows = []
    for f in frames_meta:
        r, g = rdf_frame(f["pos"], f["species"], f["L"], r_max)
        m = rdf_metrics(r, g["total"])
        if m:
            rows.append(dict(step=f["step"], stage=f["stage"], T=f["T"], **m))
    if rows:
        with open(os.path.join(outdir, "rdf_metrics_vs_T.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    with open(os.path.join(outdir, "rdf_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    # plot
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for name, c in (("melt", "tab:red"), ("final", "tab:blue")):
        if name in rg:
            ax[0].plot(rg[name][0], rg[name][1]["total"], c=c, label=name)
    ax[0].set_xlabel("r (A)"); ax[0].set_ylabel("g(r) total"); ax[0].legend(); ax[0].set_title("total g(r)")
    if "final" in rg:
        for k, v in rg["final"][1].items():
            if k != "total":
                ax[1].plot(rg["final"][0], v, label=k)
        ax[1].legend()
    ax[1].set_xlabel("r (A)"); ax[1].set_ylabel("g(r)"); ax[1].set_title("final partial g(r)")
    if rows:
        T = [x["T"] for x in rows]
        ax[2].plot(T, [x["R_WA"] for x in rows], "o-", ms=3, label="g_min/g_max (Wendt-Abraham)")
        ax[2].set_xlabel("T target (K)"); ax[2].set_ylabel("g_min / g_max"); ax[2].invert_xaxis()
        a2 = ax[2].twinx(); a2.plot(T, [x["g1"] for x in rows], "s-", c="tab:green", ms=3)
        a2.set_ylabel("first-peak height g1 (green)")
        ax[2].set_title("structure vs temperature")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "rdf_plot.png"), dpi=130)
    plt.close(fig)
    return summary


def analyze_run(outdir):
    """Read outdir/traj.extxyz (frames carry step/stage/T in their info) and analyse."""
    from ase.io import read
    meta = json.load(open(os.path.join(outdir, "run_meta.json")))
    by_step = {}   # a resumed run can re-write steps after the checkpoint: keep the last copy
    for at in read(os.path.join(outdir, "traj.extxyz"), index=":"):
        by_step[int(at.info["step"])] = dict(
            pos=at.get_positions(), species=at.get_chemical_symbols(),
            L=float(at.cell[0, 0]), step=int(at.info["step"]),
            stage=str(at.info["stage"]), T=float(at.info["T_target"]))
    frames = [by_step[k] for k in sorted(by_step)]
    return analyze_frames(frames, outdir, n_melt=meta.get("n_melt"))


if __name__ == "__main__":
    s = analyze_run(sys.argv[1])
    print(json.dumps(s, indent=2))
