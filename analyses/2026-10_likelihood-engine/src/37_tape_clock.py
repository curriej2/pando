#!/usr/bin/env python3
r"""
37_tape_clock.py -- per-tape editing clock across days 10 / 24 / 45 (../CLAUDE.md section 13, amended; approved 2026-10-23).

DATA  cached `dropout_matrix_{arm}.npz` of ../../2026-08_park-compatibility (cell x 166 tapes: depth, term, recovered, clone),
      Park's cell filter (>= 100 recovered tapes for Initial/Subclone, >= 20 for the mice).
      Initial = Pre-TX, day 10, in vitro;  Subclone = colonies, day 24, in vitro;  Mouse1/2/3 = day 45, in vivo.
MODEL per tape z and arm (day d): X ~ Pois(mu_z(d)), D = min(X, 6), seen only if D >= 1 (zero-truncated: an unedited tape reads as
      all-None, like a missing one). Read categories: exact d = 1..5 (stopped by None), complete (6 sites; X >= 6), and reads stopped
      by an unreadable token after d >= 1 symbols (censored; X >= d). JUNK at d = 0 carries nothing and is dropped.
      MLE of mu on a log grid (0.02 .. 20, step 0.002 in log), parabolic refinement. A fit at the top of the grid (essentially every
      cell at 6) is right-censored: mu >= 20.
STATISTICS  R1 = mu(10)/10, R2 = [mu(24)-mu(10)]/14, R3 = [mu(45)-mu(10)]/35 (edits/tape/day);
      S2 = median_z R2/R1 (vitro days 10-24 vs 0-10), S3 = median_z R3/R1 (vivo days 10-45 vs 0-10); null S = 1 (one constant rate).
      Censored mu(later) gives a lower bound on the ratio; it enters the median at its bound, and the count is reported.
UNCERTAINTY  1,000 bootstraps resampling clones within each arm (cells without a clone are their own unit).
CHECKS  per-tape ratio against the tape's day-10 depth (Spearman; cell-level rate variation would make the ratio fall with depth);
      dispersion index per arm = observed / model variance of the recovered depth (1 = the model's spread; > 1 = extra spread).
Writes results/tape_clock_summary.json, results/tape_clock_pertape.tsv.gz (gitignored: TargetBC ids), figures/fig_tape_clock.png.
"""
from __future__ import annotations

import gzip
import json
import pathlib

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "2026-08_park-compatibility" / "results"
RES = HERE.parent / "results"
FIG = HERE.parent / "figures"
ARMS = {"Initial": 10, "Subclone": 24, "Mouse1": 45, "Mouse2": 45, "Mouse3": 45}
MINTAPES = {"Initial": 100, "Subclone": 100, "Mouse1": 20, "Mouse2": 20, "Mouse3": 20}
UNEDITED, JUNK, COMPLETE = 1, 2, 3
NB = 1000
SEED = 37
GRID = np.exp(np.arange(np.log(0.02), np.log(20.0) + 1e-9, 0.002))
MU_MAX = GRID[-1]


def categories(arm):
    """counts[unit, tape, 11]: exact d=1..5 (0-4), complete (5), censored X>=d for d=1..5 (6-10)."""
    f = np.load(CACHE / f"dropout_matrix_{arm}.npz")
    d, term, rec, clone = f["depth"].astype(int), f["term"], f["recovered"], f["clone"]
    names = f["clone_names"]
    keep = rec.sum(1) >= MINTAPES[arm]
    d, term, rec, clone = d[keep], term[keep], rec[keep], clone[keep]
    bad = np.array([str(names[c]) in ("", "None", "nan") if 0 <= c < len(names) else True for c in clone])
    unit = clone.copy()
    unit[bad] = clone.max() + 1 + np.arange(bad.sum())             # unassigned cells: their own unit
    _, unit = np.unique(unit, return_inverse=True)
    n_unit, k = unit.max() + 1, d.shape[1]
    cat = np.full(d.shape, -1)
    exact = rec & (term == UNEDITED) & (d >= 1) & (d <= 5)
    cat[exact] = d[exact] - 1
    cat[rec & ((term == COMPLETE) | (d == 6))] = 5
    cens = rec & (term == JUNK) & (d >= 1) & (d <= 5)
    cat[cens] = 5 + d[cens]
    counts = np.zeros((n_unit, k, 11), np.int64)
    ci, zi = np.nonzero(cat >= 0)
    np.add.at(counts, (unit[ci], zi, cat[ci, zi]), 1)
    return counts, f["tapes"], int(keep.sum())


def logprob_table():
    """L[g, 11]: log-probability of each category at mu = GRID[g], zero-truncated."""
    mu = GRID[:, None]
    lt = np.log(-np.expm1(-GRID))                                   # log P(X >= 1)
    L = np.empty((GRID.size, 11))
    L[:, :5] = stats.poisson.logpmf(np.arange(1, 6)[None, :], mu)
    L[:, 5] = stats.poisson.logsf(5, GRID)
    L[:, 6:] = stats.poisson.logsf(np.arange(0, 5)[None, :], mu)    # P(X >= d) = sf(d-1), d = 1..5
    return L - lt[:, None]


L = logprob_table()


def fit(counts):
    """counts (..., 11) -> (mu_hat, censored)."""
    ll = counts @ L.T                                               # (..., G)
    g = np.argmax(ll, axis=-1)
    gi = np.clip(g, 1, GRID.size - 2)
    a, b, c = (np.take_along_axis(ll, (gi + o)[..., None], -1)[..., 0] for o in (-1, 0, 1))
    den = a - 2 * b + c
    off = np.where(den < 0, 0.5 * (a - c) / np.where(den < 0, den, -1.0), 0.0)
    logmu = np.log(GRID[gi]) + np.clip(off, -1, 1) * 0.002
    return np.exp(logmu), g >= GRID.size - 1


def ratios(mu10, mu_later, cens_later, days):
    r = (mu_later / mu10 - 1.0) * 10.0 / (days - 10.0)
    return r, cens_later


def dispersion(counts, mu):
    """Observed / model variance of recovered depth, exact + complete reads only (censored reads excluded)."""
    dep = np.arange(1, 7)
    n = counts[..., :6].astype(float)
    tot = n.sum(-1)
    m_obs = (n * dep).sum(-1) / tot
    v_obs = (n * dep ** 2).sum(-1) / tot - m_obs ** 2
    p = np.stack([stats.poisson.pmf(k, mu) for k in range(1, 6)] + [stats.poisson.sf(5, mu)], -1)
    p = p / p.sum(-1, keepdims=True)
    m_mod = (p * dep).sum(-1)
    v_mod = (p * dep ** 2).sum(-1) - m_mod ** 2
    return v_obs / v_mod


def main():
    data = {a: categories(a) for a in ARMS}
    tapes = data["Initial"][1]
    for a in ARMS:
        assert np.array_equal(data[a][1], tapes), f"{a}: tape order differs"
    data["Mice"] = (np.concatenate([data[m][0] for m in ("Mouse1", "Mouse2", "Mouse3")]), tapes,
                    sum(data[m][2] for m in ("Mouse1", "Mouse2", "Mouse3")))
    days = dict(ARMS, Mice=45)
    point = {a: fit(data[a][0].sum(0)) for a in data}
    rng = np.random.default_rng(SEED)
    boot = {a: [] for a in data}
    for b in range(NB):
        for a in data:
            C = data[a][0]
            w = rng.multinomial(C.shape[0], np.full(C.shape[0], 1.0 / C.shape[0]))
            boot[a].append(fit(np.tensordot(w, C, axes=(0, 0))))
    rows = []
    summary = dict(note="Per-tape editing clock (CLAUDE.md section 13, amended). S = median over tapes of the later window's rate "
                        "over the day 0-10 rate; null 1 = one constant rate. Clone bootstrap, 1,000.",
                   cells={a: data[a][2] for a in data}, units={a: int(data[a][0].shape[0]) for a in data},
                   mu_quantiles={a: np.round(np.quantile(point[a][0], [0.05, 0.25, 0.5, 0.75, 0.95]), 3).tolist() for a in data},
                   censored_tapes={a: int(point[a][1].sum()) for a in data},
                   dispersion_median={a: float(np.median(dispersion(data[a][0].sum(0), point[a][0]))) for a in data})
    comps = [("vitro", "days 10-24 vs 0-10", "Subclone")] + [("vivo", "days 10-45 vs 0-10", m)
                                                             for m in ("Mice", "Mouse1", "Mouse2", "Mouse3")]
    for kind, window, arm in comps:
        r, cens = ratios(point["Initial"][0], point[arm][0], point[arm][1], days[arm])
        S = float(np.median(r))
        bs = []
        for b in range(NB):
            rb, _ = ratios(boot["Initial"][b][0], boot[arm][b][0], boot[arm][b][1], days[arm])
            bs.append(np.median(rb))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rho, p = stats.spearmanr(point["Initial"][0], r)
        rows.append(dict(kind=kind, window=window, arm=arm, tapes=int(r.size), censored=int(cens.sum()), S=S, lo=float(lo),
                         hi=float(hi), spearman_ratio_vs_day10_depth=float(rho), spearman_p=float(p)))
    summary["comparisons"] = rows
    (RES / "tape_clock_summary.json").write_text(json.dumps(summary, indent=1))
    with gzip.open(RES / "tape_clock_pertape.tsv.gz", "wt") as fh:
        fh.write("tape\t" + "\t".join(f"mu_{a}\tcens_{a}" for a in data) + "\n")
        for z, t in enumerate(tapes):
            fh.write(str(t) + "\t" + "\t".join(f"{point[a][0][z]:.4f}\t{int(point[a][1][z])}" for a in data) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "note"}, indent=1))
    for r in rows:
        print(f"{r['kind']:5s} | {r['window']:18s} | {r['arm']:8s} | tapes {r['tapes']} (censored {r['censored']}) | "
              f"S = {r['S']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}] | null 1 | Spearman vs day-10 depth {r['spearman_ratio_vs_day10_depth']:+.2f}")
    figure(point, rows, days)


def figure(point, rows, days):
    FIG.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    ax = axes[0]
    x = np.array([10, 24, 45])
    mus = np.stack([point["Initial"][0], point["Subclone"][0], point["Mice"][0]], 1)
    for z in range(mus.shape[0]):
        ax.plot(x, mus[z], color="#1f4e8c", lw=0.4, alpha=0.35)
    med10 = np.median(mus[:, 0])
    xx = np.linspace(10, 45, 50)
    ax.plot(xx, med10 * xx / 10, color="#d9822b", lw=2, ls="--", label="constant rate since Cre (through the median day-10 tape)")
    ax.plot(x, np.median(mus, 0), color="black", lw=2, marker="o", label="median tape")
    ax.set_yscale("log")
    ax.set_xlabel("day since Cre (10: Pre-TX, vitro · 24: Subclone, vitro · 45: mice, vivo)")
    ax.set_ylabel("expected edits per tape, uncapped (μ)")
    ax.set_title("each tape's cumulative editing intensity", fontsize=10)
    ax.legend(fontsize=7.5)
    ax = axes[1]
    for arm, col, lab in (("Subclone", "#6a9f3a", "days 10–24 (vitro, Subclone)"), ("Mice", "#1f4e8c", "days 10–45 (vivo, mice)")):
        r = (point[arm][0] / point["Initial"][0] - 1.0) * 10.0 / (days[arm] - 10.0)
        ax.hist(r, bins=40, histtype="step", lw=2, color=col, label=lab)
    ax.axvline(1.0, color="#d9822b", lw=1.5, ls="--", label="null: constant rate")
    ax.set_xlabel("per-tape rate in the later window ÷ rate in days 0–10")
    ax.set_ylabel("tapes")
    ax.legend(fontsize=7.5)
    ax.set_title("; ".join(f"{r['arm']} S={r['S']:.2f} [{r['lo']:.2f}, {r['hi']:.2f}]" for r in rows[:2]), fontsize=9)
    ax = axes[2]
    for arm, col in (("Subclone", "#6a9f3a"), ("Mice", "#1f4e8c")):
        r = (point[arm][0] / point["Initial"][0] - 1.0) * 10.0 / (days[arm] - 10.0)
        ax.scatter(point["Initial"][0], r, s=8, color=col, alpha=0.7, label=arm)
    ax.axhline(1.0, color="#d9822b", lw=1.5, ls="--")
    ax.set_xlabel("tape's day-10 intensity μ(10)")
    ax.set_ylabel("rate ratio (later ÷ days 0–10)")
    ax.set_title("check: does the ratio fall with the tape's depth?", fontsize=10)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIG / "fig_tape_clock.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
