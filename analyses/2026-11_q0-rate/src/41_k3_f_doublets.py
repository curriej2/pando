"""Q0 K3-D, doublets by f ALONE (approved by Justin 2026-11-11; proposal in the chat of that day, recorded in the analysis
CLAUDE.md): does a cell whose tapes carry many second histories also carry ~two cells' worth of tape RNA, after Scrublet?

Entries, molecules and Y exactly as src/28 build_entries (molecule rule, prefix rule, variant collapse):
  n_c   = the cell's tapes with >= 1 kept edited molecule
  f_c   = sum_z Y_cz / n_c          (Y_cz = >= 2 kept molecules on the entry; inherited copies INCLUDED)
  R_c   = sum_z U_cz / median_c'(sum_z U_c'z)   (U_cz = UMIs on qualifying molecules, as src/31)
References: R = 1 (typical cell), R ~ 1 + f (second molecules alone, co-expressed ~1:1, no doublet), R = 2 (doublet).
Reading rule (pre-set): doublets present where high-f cells sit at R ~ 2 and clearly above 1 + f; decisive = median R of
f >= 0.3 cells > 1 + (their median f) + 0.3, marginal = within 0.3.  Abandon if R does not separate from 1 + f at f >= 0.3
in ANY arm (then f cannot tell doublets from copies).
Writes results/k3d_f_<group>.json (aggregates only).
  scripts/submit.sh --py /data1/choij10/justin/envs/park-cass/bin/python --part cpu --mem 32G --time 1:00:00 \
      analyses/2026-11_q0-rate/src/41_k3_f_doublets.py Mouse3
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
_spec = importlib.util.spec_from_file_location("k3d", os.path.join(HERE, "28_k3_describe.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
FB = np.linspace(0, 1, 51)      # histogram, 0.02 bins (as src/31)
RB = np.linspace(0, 1, 21)      # ratio bins, 0.05
CUT = 0.3


def q(x, p):
    return float(np.quantile(x, p)) if len(x) else None


def main(group):
    t0 = time.time()
    E = D.build_entries(group, t0)
    ent = E["ent"]
    pc = ent.groupby("CellID").agg(n=("Y", "size"), y=("Y", "sum"), Utot=("U", "sum"))
    pc["f"] = pc["y"] / pc["n"]
    pc["R"] = pc["Utot"] / pc["Utot"].median()
    hi, lo = pc[pc["f"] >= CUT], pc[pc["f"] < CUT]
    out = {"group": group, "cells": int(len(pc)), "Y_entries": int(pc["y"].sum()),
           "f_hist": np.histogram(pc["f"], bins=FB)[0].tolist(),
           "ratio_by_f_bin": [],
           "cut": CUT,
           "hi": {"cells": int(len(hi)), "pct": float(100 * len(hi) / len(pc)),
                  "Y_entries_held_pct": float(100 * hi["y"].sum() / max(pc["y"].sum(), 1)),
                  "R_median": q(hi["R"], 0.5), "R_q25": q(hi["R"], 0.25), "R_q75": q(hi["R"], 0.75),
                  "f_median": q(hi["f"], 0.5), "tapes_median": q(hi["n"], 0.5)},
           "lo": {"cells": int(len(lo)), "R_median": q(lo["R"], 0.5), "f_median": q(lo["f"], 0.5),
                  "tapes_median": q(lo["n"], 0.5)}}
    h = out["hi"]
    if h["cells"]:
        h["margin_vs_1plusf"] = h["R_median"] - (1 + h["f_median"])
        h["verdict"] = ("decisive" if h["margin_vs_1plusf"] > 0.3 else
                        "marginal" if h["margin_vs_1plusf"] > -0.3 else "below 1+f")
    idx = np.clip(np.digitize(pc["f"], RB) - 1, 0, len(RB) - 2)
    for b in range(len(RB) - 1):
        sel = pc[idx == b]
        out["ratio_by_f_bin"].append({"f_lo": float(RB[b]), "cells": int(len(sel)),
                                      "f_median": q(sel["f"], 0.5), "R_median": q(sel["R"], 0.5),
                                      "R_q25": q(sel["R"], 0.25), "R_q75": q(sel["R"], 0.75),
                                      "tapes_median": q(sel["n"], 0.5)})
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(RES, f"k3d_f_{group}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("f_hist", "ratio_by_f_bin")}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
