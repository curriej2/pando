"""Q0 read-level teaching figures + read atlas, stage 2 (approved 2026-11-04).  No new statistics: the only numbers
shown are per-tape state shares already computed by Step 1M (results/closed_pertape_<group>.tsv.gz).

Reads come from 08_read_atlas.py (results/read_atlas/extract_<group>.json): real reads, each parsed by Park's own
Step1a.process_chunk.  Drawing (block layout) uses the same rules as the parser -- a monomer is any 14-nt window within
2 mismatches of TGATGGTGAGCACG -- but every Site/monomer_num printed is Park's own output, never ours.
Edit-table row = Step5's bare-read semantics: "" and "NA" both become None.

Outputs (gitignored -- real reads with cell and tape barcodes; lab-internal only):
  figures/reads/fig_A_parse_walkthrough.png   one open and one closed-short read of the same tape, same day, every step
  figures/reads/fig_B_tape_over_time_<tape>.png  states (rows) x day 10 / 24 / 45 (columns) for one tape
  figures/reads/fig_C_edge_cases.png          read-through, junk site, unparsed, unedited-short
  results/read_atlas/atlas_<group>.txt        25 annotated examples per state
"""
import importlib.util
import json
import os
import sys
import types

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RA = os.path.join(HERE, "..", "results", "read_atlas")
RES = os.path.join(HERE, "..", "results")
FIGD = os.path.join(HERE, "..", "figures", "reads")
STEP1A = "/data1/choij10/justin/tools/lung-xenograft-lineage/Step1a_tape_from_BAM_pipeline.py"
GROUPS = [("Initial", 10), ("Subclone", 24), ("Mouse3", 45)]
FOCAL = ["GTTGCGTGTT", "TTTGGTTCAC"]
STATE_NAME = {"U": "unedited", "O": "open (6 sites, not full)", "F": "full (6 of 6)",
              "C": "closed short (m = d < 6)", "P": "short, still open (d < m < 6)"}

sys.modules.setdefault("pysam", types.ModuleType("pysam"))
try:
    import tqdm  # noqa: F401
except ImportError:
    _m = types.ModuleType("tqdm"); _m.tqdm = lambda x, **k: x; sys.modules["tqdm"] = _m
_spec = importlib.util.spec_from_file_location("step1a", STEP1A)
S1A = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(S1A)
FEND, REND, MONO, MEND, B4 = S1A.TARGET_FEND, S1A.TARGET_REND, S1A.MONOMER, S1A.MONOMER_END, S1A.B4_TARGETBC
SPACER = "AAGAGCTCGCTGTA"

INK, MUTED, SURF = "#2b2b29", "#6f6e68", "#fcfcfb"
COL = {"flank": "#c9c8c1", "key": "#7a9a8a", "M": "#e4e3dc", "Mx": "#f0d9a8", "ins": "#2a78d6", "junk": "#d0302e",
       "END": "#2b2b29", "spacer": "#b9b7ae", "B4": "#e8c9a6", "TBC": "#eb6834", "REND": "#c9c8c1",
       "rt": "#a03080", "gap": "#d0302e"}


def mm(a, b):
    return sum(x != y for x, y in zip(a, b))


def segments(read):
    """Block layout of a read from the left flank to the right flank (same rules as Step1a)."""
    read = read.upper()
    i0 = read.find(FEND)
    if i0 < 0:
        return None
    segs = [("flank", FEND[:7]), ("key", FEND[7:10]), ("M", FEND[10:])]
    cas = read[i0 + len(FEND):]
    i, gap = 0, ""

    def flush(after_end):
        nonlocal gap
        if gap:
            if after_end and gap == SPACER:
                segs.append(("spacer", gap))
            elif len(gap) == 7 and not after_end:
                segs.append(("ins", gap))
            elif len(gap) > 24:
                segs.append(("rt", gap))
            else:
                segs.append(("junk", gap))
            gap = ""
    seen_end = False
    while i < len(cas):
        if cas.startswith(MEND, i):
            flush(seen_end); segs.append(("END", MEND)); i += len(MEND); seen_end = True; continue
        if cas.startswith(B4, i):
            flush(True); segs.append(("B4", B4)); i += len(B4); segs.append(("TBC", cas[i:i + 10])); i += 10
            continue
        if cas.startswith(REND, i):
            flush(True); segs.append(("REND", REND)); break
        if not seen_end and i + 14 <= len(cas) and mm(cas[i:i + 14], MONO) <= 2:
            flush(False); k = mm(cas[i:i + 14], MONO)
            segs.append(("M" if k == 0 else "Mx", cas[i:i + 14])); i += 14; continue
        gap += cas[i]; i += 1
    flush(seen_end)
    return segs


def park_steps(read):
    """Park's parse of one read, step by step, using Step1a's own constants and functions."""
    seq = read.upper()
    tape = seq.split(FEND)[1].split(REND)[0]
    tbc = tape.split(B4)[1] if B4 in tape else ""
    trimmed = tape[:tape.find(MEND)] if MEND in tape else tape
    hits = S1A.find_mutated_monomer(trimmed, MONO, mismatch_count=S1A.ALLOWED_MONOMER_MISMATCH, include_intact=True)
    parsed = S1A.process_chunk([{"seq": read, "cell": "c", "umi": "u"}])["c"]
    (key, _), = parsed.items()
    return {"cassette": tape, "TargetBC": tbc, "trimmed": trimmed, "anchor_found": MEND in tape,
            "hits": hits, "monomer_num": key[2], "sites": list(key[1])}


def table_row(sites):
    return ["None" if s in ("", "NA") else s for s in sites]


def draw_track(ax, y, segs, scale=1.0, h=0.55, labels=True, fs=6.5):
    x = 0.0
    for kind, s in segs:
        wdt = len(s) * scale
        ax.add_patch(Rectangle((x, y), wdt, h, facecolor=COL[kind], edgecolor="white", lw=0.6))
        if labels:
            txt = {"ins": s[:4], "M": "M", "Mx": "M*", "END": "END", "B4": "", "TBC": s, "key": "GGA",
                   "flank": "", "spacer": "spacer", "REND": "", "junk": f"{s[:6]}…({len(s)})" if len(s) > 8 else s,
                   "rt": f"read-through ({len(s)} nt)"}[kind]
            tc = "white" if kind in ("ins", "END", "TBC", "junk", "rt", "key") else INK
            if txt and wdt >= 3:
                ax.text(x + wdt / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, color=tc,
                        family="monospace" if kind in ("ins", "TBC", "junk") else None)
        x += wdt
    return x


def load_extract(g):
    return json.load(open(os.path.join(RA, f"extract_{g}.json")))


def shares(g, tape):
    t = pd.read_csv(os.path.join(RES, f"closed_pertape_{g}.tsv.gz"), sep="\t").set_index("tape").loc[tape]
    tot = sum(t[s] for s in ["U", "O", "F", "C", "P", "X"])
    return {s: 100 * t[s] / tot for s in ["U", "O", "F", "C", "P"]}, int(tot)


def top_read(e):
    for s in e["structures"]:
        if s["read"] and s["sites"] == e["sites"] and s["monomer_num"] == e["m"]:
            return s["read"], s["n_UMI"]
    return None, 0


def fig_A(ex):
    """Same tape, same day: an open read and a closed-short read at the same depth, every parse step."""
    cand = [e for e in ex["Initial"] if e["purpose"] == f"focal:{FOCAL[0]}" and e["state"] in ("O", "C")]
    best = None
    for c in [e for e in cand if e["state"] == "C"]:
        for o in [e for e in cand if e["state"] == "O"]:
            if best is None or abs(c["d"] - o["d"]) < abs(best[0]["d"] - best[1]["d"]):
                best = (c, o)
    if best is None:
        print("[fig A] no O/C pair on the focal tape at day 10"); return
    pair = [best[1], best[0]]
    fig = plt.figure(figsize=(17, 11), dpi=200); fig.patch.set_facecolor(SURF)
    fig.text(0.02, 0.975, f"How Park's parser reads two tapes  —  tape {FOCAL[0]}, day 10 (Initial), same depth",
             fontsize=14, weight="bold", color=INK, va="top")
    fig.text(0.02, 0.948, "Top: a tape that is still open.  Bottom: a tape whose unused units are gone.  "
             "Every Site/monomer_num line is Step1a's own output on this real read.", fontsize=9.5, color=MUTED,
             va="top")
    for row, e in enumerate(pair):
        read, n = top_read(e)
        if read is None:
            continue
        st = park_steps(read)
        y0 = 0.50 - row * 0.47
        ax = fig.add_axes([0.02, y0 + 0.30, 0.96, 0.1]); ax.axis("off")
        segs = segments(read)
        L = draw_track(ax, 0, segs, fs=7)
        ax.set_xlim(-1, 215); ax.set_ylim(-0.1, 0.7)
        ax.text(L + 2, 0.27, f"{sum(len(s) for _, s in segs)} nt\nleft→right flank", fontsize=7.5, color=MUTED,
                va="center")
        fig.text(0.02, y0 + 0.415, f"{'OPEN' if e['state'] == 'O' else 'CLOSED SHORT'}   ·   cell {e['cBC']} "
                 f"({e['sample']})   ·   tape {e['TargetBC']}   ·   {n} UMIs carry this structure "
                 f"(of {sum(s['n_UMI'] for s in e['structures'])} over its top structures)",
                 fontsize=10, weight="bold", color=INK)
        tr = st["trimmed"]
        lines = [
            ("1  cut the read at the left flank (…GGA + monomer 1) and the right flank", st["cassette"]),
            ("2  TargetBC = the 10 nt after CATGCCCAAA", st["TargetBC"]),
            (f"3  trim at the array-end anchor {MEND}  ({'found' if st['anchor_found'] else 'NOT found'})", tr),
            (f"4  every 14-nt window within 2 mismatches of {MONO}: {len(st['hits'])} hits  →  "
             f"monomer_num = {len(st['hits'])} + 1 = {st['monomer_num']}", "  ".join(st["hits"]) or "(none)"),
            ("5  split on those hits; first 6 pieces = Site1…Site6 (missing pieces padded with \"\")",
             " | ".join(f'"{s}"' for s in st["sites"])),
            ("6  what the edit table records (Step5: \"\" → None)", " | ".join(table_row(st["sites"]))),
        ]
        for j, (lab, val) in enumerate(lines):
            yy = y0 + 0.26 - j * 0.042
            fig.text(0.02, yy, lab, fontsize=8.6, color=INK)
            fig.text(0.04, yy - 0.019, val, fontsize=7.6, color=COL["ins"] if j == 5 else MUTED,
                     family="monospace", weight="bold" if j == 5 else "normal")
    fig.text(0.02, 0.012, "Blocks: grey = flank / monomer (M; M* = 1–2 mismatches); GGA = key; blue = insert "
             "(4-nt symbol shown; +GGA key); black = array-end anchor; orange = TargetBC.  Block width ∝ nt.",
             fontsize=8, color=MUTED)
    fig.savefig(os.path.join(FIGD, "fig_A_parse_walkthrough.png"), dpi=200, facecolor=SURF)
    print("[fig A] written")


def fig_B(ex, tape):
    states = ["U", "O", "F", "C", "P"]
    fig = plt.figure(figsize=(21, 10.5), dpi=180); fig.patch.set_facecolor(SURF)
    fig.text(0.01, 0.975, f"One tape through the experiment  —  tape {tape}", fontsize=14, weight="bold",
             color=INK, va="top")
    fig.text(0.01, 0.948, "Each cell: one real read (randomly drawn among entries with enough UMIs) parsed by "
             "Step1a.  Percent = share of this tape's clean entries in that state on that day (Step 1M counts).",
             fontsize=9.5, color=MUTED, va="top")
    for c, (g, day) in enumerate(GROUPS):
        sh, tot = shares(g, tape)
        fig.text(0.13 + c * 0.29 + 0.13, 0.905, f"day {day}  ({g}; {tot:,} clean entries)", ha="center",
                 fontsize=11, weight="bold", color=INK)
        for r, s in enumerate(states):
            ax = fig.add_axes([0.13 + c * 0.29, 0.75 - r * 0.17, 0.27, 0.07]); ax.axis("off")
            ax.set_xlim(-1, 215); ax.set_ylim(-0.1, 0.7)
            pool = [e for e in ex[g] if e["purpose"] == f"focal:{tape}" and e["state"] == s]
            e = pool[0] if pool else None
            read, n = top_read(e) if e else (None, 0)
            if read is None:
                ax.text(100, 0.3, "no example with ≥ 3 UMIs", ha="center", fontsize=8, color=MUTED)
            else:
                draw_track(ax, 0, segments(read), fs=5.5)
                st = park_steps(read)
                ax.text(0, -0.28, f"monomer_num {st['monomer_num']} · table: {'|'.join(table_row(st['sites']))}",
                        fontsize=6.3, family="monospace", color=INK, va="top")
                ax.text(0, -0.62, f"cell {e['cBC']} · {n} UMIs" + (f" · (UMI floor relaxed to {e['umin']})"
                                                                   if e["umin"] < 10 else ""),
                        fontsize=6, color=MUTED, va="top")
            ax.text(214, 0.85, f"{sh[s]:.1f}%", ha="right", fontsize=10, weight="bold", color=COL["ins"])
            if c == 0:
                fig.text(0.01, 0.78 - r * 0.17, STATE_NAME[s], fontsize=10, weight="bold", color=INK, va="center")
    fig.savefig(os.path.join(FIGD, f"fig_B_tape_over_time_{tape}.png"), dpi=180, facecolor=SURF)
    print(f"[fig B] {tape} written")


def fig_C(ex):
    names = [("edge:RT", "read-through: array-end anchor missing"), ("edge:JUNK", "junk site (length ≠ 7)"),
             ("edge:NA", "unparsed: no monomer found"), ("edge:U_short", "unedited but short (m < 6)")]
    rows = []
    for key, lab in names:
        for g, day in GROUPS[::-1]:
            pool = [e for e in ex[g] if e["purpose"] == key and top_read(e)[0]]
            if pool:
                rows.append((lab, g, day, pool[0])); break
    fig = plt.figure(figsize=(17, 2.2 + 2.0 * len(rows)), dpi=200); fig.patch.set_facecolor(SURF)
    H = 2.2 + 2.0 * len(rows)
    fig.text(0.02, 1 - 0.25 / H, "Edge cases, parsed by Step1a", fontsize=14, weight="bold", color=INK, va="top")
    for i, (lab, g, day, e) in enumerate(rows):
        read, n = top_read(e)
        st = park_steps(read)
        top = 1 - (0.9 + 2.0 * i) / H
        fig.text(0.02, top, f"{lab}   ·   day {day} ({e['sample']})   ·   cell {e['cBC']}   ·   tape "
                 f"{e['TargetBC']}   ·   {n} UMIs", fontsize=10, weight="bold", color=INK)
        ax = fig.add_axes([0.02, top - 0.75 / H, 0.96, 0.5 / H]); ax.axis("off")
        ax.set_xlim(-1, 260); ax.set_ylim(-0.1, 0.7)
        draw_track(ax, 0, segments(read), fs=6.5)
        fig.text(0.02, top - 1.05 / H, f"note = '{e['note']}'   ·   monomer_num {st['monomer_num']}   ·   sites "
                 f"{' | '.join(repr(s) for s in st['sites'])}", fontsize=7.6, family="monospace", color=MUTED)
        fig.text(0.02, top - 1.35 / H, f"edit table: {' | '.join(table_row(st['sites']))}", fontsize=7.6,
                 family="monospace", color=COL["ins"], weight="bold")
    fig.savefig(os.path.join(FIGD, "fig_C_edge_cases.png"), dpi=200, facecolor=SURF)
    print("[fig C] written")


def render_struct(read):
    segs = segments(read) or []
    lab = {"flank": None, "key": None, "M": "M", "Mx": "M*", "END": "END", "spacer": "sp", "B4": None,
           "REND": "|R"}
    out = []
    for k, s in segs:
        if k in ("ins",):
            out.append(f"[{s}]")
        elif k in ("junk", "rt"):
            out.append(f"<{k}:{s if len(s) <= 20 else s[:8] + '…' + s[-8:]}({len(s)})>")
        elif k == "TBC":
            out.append(f"TBC={s}")
        elif lab.get(k):
            out.append(lab[k])
    return " ".join(out)


def atlas(ex):
    for g, day in GROUPS:
        with open(os.path.join(RA, f"atlas_{g}.txt"), "w") as fh:
            fh.write(f"READ ATLAS — {g} (day {day}).  Real reads, parsed by Park's Step1a.  Lab-internal only.\n"
                     "Structure legend: [xxxxGGA] insert · M monomer (M* 1–2 mismatches) · END array-end anchor · "
                     "sp spacer · TBC TargetBC · |R right flank · <junk:..> / <rt:..> non-insert sequence.\n\n")
            for purpose in sorted({e["purpose"] for e in ex[g]}):
                for e in [x for x in ex[g] if x["purpose"] == purpose]:
                    fh.write(f"=== {purpose}  state={e['state']}  cell={e['cBC']} ({e['sample']})  tape={e['TargetBC']}"
                             f"  table n_UMI={e['n_UMI_table']}  m={e['m']} d={e['d']}  winner reproduced="
                             f"{e['winner_reproduced']}\n")
                    fh.write(f"    edit table: {' | '.join(table_row(e['sites']))}\n")
                    for s in e["structures"][:4]:
                        if s["read"]:
                            fh.write(f"    {s['n_UMI']:4d} UMIs  m={s['monomer_num']}  {render_struct(s['read'])}\n")
                    fh.write("\n")
        print(f"[atlas] {g} written")


def main():
    os.makedirs(FIGD, exist_ok=True)
    ex = {g: load_extract(g) for g, _ in GROUPS}
    for g, _ in GROUPS:
        ok = sum(e["winner_reproduced"] for e in ex[g])
        print(f"[check] {g}: winner reproduced {ok}/{len(ex[g])}")
    fig_A(ex)
    for t in FOCAL:
        fig_B(ex, t)
    fig_C(ex)
    atlas(ex)


if __name__ == "__main__":
    main()
