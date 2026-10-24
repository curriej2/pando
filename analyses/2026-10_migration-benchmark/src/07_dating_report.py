#!/usr/bin/env python3
r"""
07_dating_report.py -- the dating arm's tables (CLAUDE.md "PROPOSAL (2026-10-23) — dating", approved with the misspecified-prior
bracket). Reading rule: bias 0 days = unbiased; smaller median |error| = better; 95% coverage near 95% = honest intervals (well
below = over-confident). Errors are estimate - truth, in days.

PARK (results/park_dating/*.json, 06): point = Step8b's seeding_day; interval = its seeding_ci (upper 'inf' when reported as
  late with an open upper bound). Scored against the true seeding day AND the true liver-MRCA day (what the consensus measures).
OURS (results/ours/{clone}_ch*.npz, 04): per posterior draw (second half of each chain), the day of the MRCA of the liver cells
  on the sampled tree (45 x time) and of that node's parent; point = median MRCA day; 95% interval for the MRCA = equal-tailed
  MRCA quantiles; seeding interval = [2.5% quantile of the parent day, 97.5% of the MRCA day]. Arms reported separately:
  oracle tree prior (rho x1; chains 0-3), rho x10 and rho x0.1 (chains 0 and 2 each).
Writes results/dating_park.tsv, results/dating_ours.tsv; prints both.
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
PD = ROOT / "results" / "park_dating"
OURS = ROOT / "results" / "ours"
SIMS = ROOT / "results" / "sims"


def ci(x):
    lo, hi = x
    return float(lo), (math.inf if str(hi) == "inf" else float(hi))


def open_upper(rows):
    """Step8b's open-upper-bound flag WITHOUT its clock-bootstrap limb: we supply the exact clock and no clock_bootstrap.csv,
    so its clock_hi is NaN and the published flag is True for every clone (found 2026-10-24). Kept: consensus depth within
    0.02 of A (saturation_margin default), or an unbounded tape-bootstrap or threshold-sweep upper end."""
    return {r["clone"]: (float(r["mrca_depth"]) >= float(r["saturation_A"]) - 0.02 or r["boot_hi"] == "inf"
                         or r["sweep_hi"] == "inf") for r in rows}


def park_table():
    recs = [json.loads(f.read_text()) for f in sorted(PD.glob("S*.json"))]
    import csv
    rows = [r for f in sorted(ROOT.glob("park_out_w*/work/clock/seeding_days.csv")) for r in csv.DictReader(open(f))]
    opn = open_upper(rows)
    for r in recs:
        r["park"]["seeding_open_upper"] = opn[r["clone"]]
    groups = {}
    for r in recs:
        setting = f"rho {r['rho']}" if r["gen"] == "a" else f"rho_L {r['rho_L']}, n_L {r['n_L']}"
        groups.setdefault((r["gen"], setting, r["clock"], r["pattern"]), []).append(r)
    out = ["gen\tsetting\tclock\ttiming\tclones\tbias_vs_MRCA_d\tbias_vs_seeding_d\tmedian_abs_err_seeding_d\t"
           "cover95_seeding_pct\tcover95_MRCA_pct\tmedian_width_d\topen_bound_pct\tclock_misfit_d10_45"]
    for key in sorted(groups):
        rs = groups[key]
        pt = np.array([float(r["park"]["seeding_day"]) for r in rs])
        sd = np.array([r["true_seeding_day"] for r in rs])
        md = np.array([r["true_liver_mrca_day"] for r in rs])
        iv = np.array([ci(r["park"]["seeding_ci"]) for r in rs])
        width = iv[:, 1] - iv[:, 0]
        out.append("\t".join(map(str, key)) + f"\t{len(rs)}\t{np.median(pt - md):+.1f}\t{np.median(pt - sd):+.1f}"
                   f"\t{np.median(np.abs(pt - sd)):.1f}\t{100 * np.mean((iv[:, 0] <= sd) & (sd <= iv[:, 1])):.0f}"
                   f"\t{100 * np.mean((iv[:, 0] <= md) & (md <= iv[:, 1])):.0f}\t{np.median(width):.1f}"
                   f"\t{100 * np.mean([bool(r['park']['seeding_open_upper']) for r in rs]):.0f}"
                   f"\t{np.median([r['clock_misfit_d10_45'] for r in rs]):.2f}")
    return out


def mrca_days(parent, h, liver, n):
    """Day of the MRCA of the liver tips and of its parent, on one sampled tree (heights h internal, by node id)."""
    nn = len(parent)
    hh = np.zeros(nn)
    hh[n:] = h
    cnt = np.zeros(nn, np.int64)
    cnt[liver] = 1
    for v in np.argsort(hh, kind="stable"):
        if parent[v] >= 0:
            cnt[parent[v]] += cnt[v]
    full = np.nonzero(cnt == len(liver))[0]
    m = full[np.argmin(hh[full])]
    p = parent[m]
    return 45.0 * (1.0 - hh[m]), (45.0 * (1.0 - hh[p]) if p >= 0 else 0.0)


def ours_table():
    out = ["clone\ttiming\tgen\tarm\tchains\tdraws\ttrue_seeding_d\ttrue_MRCA_d\tMRCA_median_d\tMRCA_lo\tMRCA_hi\tseeding_lo\t"
           "seeding_hi\tcovers_seeding\tcovers_MRCA"]
    clones = (SIMS / "dating_clones.txt").read_text().split()
    for c in clones:
        meta = json.loads((SIMS / f"{c}.json").read_text())
        pk = PD / f"{c}.json"
        if not pk.exists():
            continue
        truth = json.loads(pk.read_text())
        arr = np.load(SIMS / f"{c}.npz")
        n = meta["n"]
        liver = np.nonzero(arr["organ"] == 1)[0]
        for arm, pat in (("oracle", "ch[0-3].npz"), ("rho x10", "ch[0-3]_rho10x.npz"), ("rho x0.1", "ch[0-3]_rho0.1x.npz")):
            files = sorted(OURS.glob(f"{c}_{pat}"))
            if not files:
                continue
            m_d, p_d = [], []
            for f in files:
                z = np.load(f)
                P, H = z["parent"], z["h"]
                for i in range(len(P) // 2, len(P)):
                    a, b = mrca_days(P[i].astype(np.int64), H[i].astype(float), liver, n)
                    m_d.append(a)
                    p_d.append(b)
            if not m_d:
                continue
            m_d, p_d = np.array(m_d), np.array(p_d)
            lo, hi = np.quantile(m_d, [0.025, 0.975])
            slo, shi = np.quantile(p_d, 0.025), hi
            sd, md = truth["true_seeding_day"], truth["true_liver_mrca_day"]
            out.append(f"{c}\t{meta['pattern']}\t{meta['gen']}\t{arm}\t{len(files)}\t{len(m_d)}\t{sd:.1f}\t{md:.1f}"
                       f"\t{np.median(m_d):.1f}\t{lo:.1f}\t{hi:.1f}\t{slo:.1f}\t{shi:.1f}\t{int(slo <= sd <= shi)}"
                       f"\t{int(lo <= md <= hi)}")
    return out


def main():
    a, b = park_table(), ours_table()
    (ROOT / "results" / "dating_park.tsv").write_text("\n".join(a) + "\n")
    (ROOT / "results" / "dating_ours.tsv").write_text("\n".join(b) + "\n")
    print("\n".join(a))
    print()
    print("\n".join(b))


if __name__ == "__main__":
    main()
