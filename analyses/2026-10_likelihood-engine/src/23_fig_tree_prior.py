"""Teaching figure for the tree prior on node heights (notes §G.4.39-40): what the curve means and how it is used.

Model: one founder at height 1 (h = fraction of the experiment remaining; harvest at h = 0); every cell divides
at rate b and dies at rate delta (per experiment); at harvest each surviving cell is sequenced with probability rho.
Settings: turnover theta = delta/b = 0.5, rho in {0.25, 0.01, 0.0005}, growth r = b - delta = ln(n/rho) with n = 210
(the tree library's rule: expected population at harvest n/rho).

(a) s(h): probability that ONE cell alive at height h leaves at least one sequenced descendant.
    Dots: Monte Carlo (family size at harvest from the birth-death count law, notes §S3.3.2, then binomial capture).
(b) for rho = 0.01, the fate of that cell's family, three outcomes summing to 1: died out / alive but no cell
    captured / at least one sequenced (= s(h)).
(c) m(h) = rho e^{rh} / s(h): how many sequenced descendants it has on average, IF it has any.
(d) the comb: an n = 20 library tree with tips in drawing order; each internal node sits directly above the gap
    between the two neighbouring tips it joins, so the n-1 node heights are the n-1 "teeth". Cutting at a height h
    splits the tips into families; the teeth taller than h are the family boundaries.
(e) the prior curve p~1(h) for the three rho, against node heights of forward-simulated library trees (n = 210).
(f) how it is used: log p~1(h) is a landscape for each node's height; one library tree's nodes placed on it.

Key identity, checked numerically here: P(tooth > h) = 1/m(h)  (a family at h is a run of tips ended by the first
tooth taller than h; runs are geometric because teeth are independent) => P(tooth <= h) = 1 - 1/m(h); conditioning
on every node lying below the founder gives the CDF G(h) = [1 - 1/m(h)] / [1 - 1/m(1)].
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[0] / "figures"
RES = HERE.parents[0] / "results"
SIM = HERE.parents[1] / "2026-09_simulator"
spec = importlib.util.spec_from_file_location("bd", SIM / "src" / "01_bdtree.py")
bd = importlib.util.module_from_spec(spec)
sys.modules["bd"] = bd
spec.loader.exec_module(bd)
LIB = SIM / "results" / "tree_library"

INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#a3a29c", "#e4e3df", "#fcfcfb"
BLUE, ORANGE = "#2a78d6", "#eb6834"
RAMP = {0.25: "#6da7ec", 0.01: "#2a78d6", 0.0005: "#104281"}       # ordinal blue: more sparse = darker
plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
})
rng = np.random.default_rng(21102026)
N_CELLS, THETA, RHOS = 210, 0.5, [0.25, 0.01, 0.0005]


def subtitle(a, txt):
    a.text(0, 1.03, txt, transform=a.transAxes, fontsize=8.3, color=INK2, va="bottom", linespacing=1.3)


def params(rho):
    b, d, _ = bd.rate_params(N_CELLS, rho, THETA)
    return b, d


def s_of(h, b, d, rho):
    """P(a cell alive at height h leaves >= 1 sequenced descendant)."""
    r, K = b - d, b * (1 - rho) - d
    return rho * r / (b * rho + K * np.exp(-r * h))


def pgf(z, h, b, d):
    """E[z^N(h)] for the family of one cell after time h (notes §S3.3.2), and P(N(h) = 0)."""
    u = np.exp((b - d) * h)
    al = d * (u - 1) / (b * u - d)
    be = b * (u - 1) / (b * u - d)
    return al + (1 - al) * (1 - be) * z / (1 - be * z), al, be


def m_of(h, b, d, rho):
    return rho * np.exp((b - d) * h) / s_of(h, b, d, rho)


def G_of(h, b, d, rho):
    return (1 - 1 / m_of(h, b, d, rho)) / (1 - 1 / m_of(1.0, b, d, rho))


def dens(h, b, d, rho):
    """p~1(h) = dG/dh, the engine's prior density on one branching height (normalised on (0,1))."""
    r, K = b - d, b * (1 - rho) - d
    e = np.exp(-r * h)
    p1 = rho * r ** 2 * e / (b * rho + K * e) ** 2
    norm = rho * (-np.expm1(-r)) / (b * rho + K * np.exp(-r))
    return p1 / norm


def heights(parent, branch):
    h = np.zeros(parent.size)
    for v in range(parent.size - 1):                     # children before parents (library convention)
        h[parent[v]] = h[v] + branch[v]
    return h


def load(n, rho):
    trees = []
    for f in sorted(LIB.glob(f"trees_n{n}_rho{rho:g}_th{THETA:g}_r*.npz")):
        z = np.load(f)
        trees += [(z["parent"][i].astype(int), z["branch"][i].astype(float)) for i in range(z["parent"].shape[0])]
    return trees


def planar(parent, n):
    """In-order layout: tips get x = 0..n-1 in drawing order; each internal node sits at the gap between the
    last tip of its left subtree and the first tip of its right subtree (x = i + 0.5)."""
    nn = parent.size
    ch = [[] for _ in range(nn)]
    for v in range(nn - 1):
        ch[parent[v]].append(v)
    x = np.zeros(nn)
    tip_rank = [0]

    def visit(v):
        if v < n:
            x[v] = tip_rank[0]; tip_rank[0] += 1
            return
        a, c = ch[v]
        visit(a)
        x[v] = tip_rank[0] - 0.5
        visit(c)
    sys.setrecursionlimit(10000)
    visit(nn - 1)
    return x, ch


# ------------------------------------------------------------------ checks before drawing
chk = {"n": N_CELLS, "theta": THETA, "rhos": RHOS}
hg = np.linspace(1e-4, 1, 400)
for rho in RHOS:
    b, d = params(rho)
    F, al, _ = pgf(1 - rho, hg, b, d)
    chk[f"rho{rho:g}"] = {
        "b_per_expt": b, "delta_per_expt": d,
        "max|s - (1 - pgf(1-rho))|": float(np.max(np.abs(s_of(hg, b, d, rho) - (1 - F)))),
        "max|G - bds_G|": float(np.max(np.abs(G_of(hg, b, d, rho) - bd.bds_G(hg, b, d, rho, 1.0)))),
        "integral of p~1 over (0,1)": float(np.trapezoid(dens(np.linspace(0, 1, 20001), b, d, rho),
                                                          np.linspace(0, 1, 20001))),
        "h_star = ln((1-theta)/rho)/r": float(np.log((1 - THETA) / rho) / (b - d)),
        "s(0)": float(s_of(0.0, b, d, rho)), "s(1)": float(s_of(1.0, b, d, rho)),
        "m(1)": float(m_of(1.0, b, d, rho)),
    }

# (a) Monte Carlo of s(h): family size from the count law, then binomial capture
HMC_GRID = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
REPS = 200000
mc = {}
for rho in RHOS:
    b, d = params(rho)
    _, al, be = pgf(0.0, HMC_GRID, b, d)
    est, se = [], []
    for a_, b_ in zip(al, be):
        alive = rng.random(REPS) >= a_
        N = np.where(alive, rng.geometric(1 - b_ if b_ < 1 else 1.0, REPS), 0)
        hit = rng.binomial(N, rho) > 0
        est.append(hit.mean()); se.append(hit.std() / np.sqrt(REPS))
    est, se = np.array(est), np.array(se)
    z = (est - s_of(HMC_GRID, b, d, rho)) / np.maximum(se, 1e-12)
    mc[rho] = est
    chk[f"rho{rho:g}"]["MC s(h): worst |z| over 11 heights"] = float(np.max(np.abs(z[se > 0])))

# (e) library node heights against the curve: decile occupancy
lib_h = {}
for rho in RHOS:
    b, d = params(rho)
    trees = load(N_CELLS, rho)
    hs = np.concatenate([heights(p, br)[N_CELLS:] for p, br in trees])
    lib_h[rho] = hs
    edges = [0.0] + [float(np.interp(q, G_of(hg, b, d, rho), hg)) for q in np.arange(0.1, 1.0, 0.1)] + [1.0]
    occ = np.histogram(hs, edges)[0] / hs.size
    chk[f"rho{rho:g}"].update({
        "library trees": len(trees), "library node heights": int(hs.size),
        "decile occupancy (expect 0.1 each)": [round(float(o), 4) for o in occ],
        "median: curve vs library": [float(np.interp(0.5, G_of(hg, b, d, rho), hg)), float(np.median(hs))],
    })

# (d) an n = 20 tree; identity check P(tooth > h) = 1/m(h) on the n = 20 library cell
small = load(20, 0.01)
b20, d20, _ = bd.rate_params(20, 0.01, THETA)
teeth = np.concatenate([heights(p, br)[20:] for p, br in small])
for hh in (0.2, 0.4, 0.6):
    chk.setdefault("n20_rho0.01: P(tooth>h | below founder) library vs curve", {})[f"h={hh}"] = [
        float(np.mean(teeth > hh)), float(1 - G_of(hh, b20, d20, 0.01))]
RES.mkdir(exist_ok=True)
(RES / "fig_tree_prior_numbers.json").write_text(json.dumps(chk, indent=1))
print(json.dumps(chk, indent=1))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(2, 3, figsize=(16, 9.6))
fig.subplots_adjust(hspace=0.62, wspace=0.28, left=0.05, right=0.985, top=0.86, bottom=0.07)
fig.suptitle("The tree prior on branching heights: where the curve comes from and how it is used "
             f"(turnover δ/b = {THETA}, clone of n = {N_CELLS} cells)", fontsize=13, fontweight="bold", x=0.05,
             ha="left")
H = np.linspace(0, 1, 500)

# (a)
a = ax[0, 0]
for rho in RHOS:
    b, d = params(rho)
    a.plot(H, s_of(H, b, d, rho), color=RAMP[rho], label=f"ρ = {rho:g}")
    a.plot(HMC_GRID, mc[rho], "o", ms=5, mfc=SURF, mec=RAMP[rho], mew=1.5)
    hs_ = np.log((1 - THETA) / rho) / (b - d)
    a.plot([hs_], [s_of(hs_, b, d, rho)], "D", ms=7, color=RAMP[rho], mec=SURF, mew=1.5)
a.axhline(1 - THETA, color=MUTED, lw=1, ls="--")
a.text(0.99, (1 - THETA) * 1.25, "ceiling 1 − δ/b: the family never dies out", ha="right", fontsize=8,
       color=INK2)
a.set_yscale("log"); a.set_ylim(3e-4, 1); a.set_xlim(0, 1)
a.set_xlabel("height h of the cell (0 = harvest, 1 = founder)")
a.set_ylabel("s(h) = P(≥ 1 sequenced descendant)")
a.set_title("(a) Will anything of this cell be sequenced?", loc="left", pad=34)
subtitle(a, "starts at ρ: a cell at harvest is caught or not\n◆ = h*, where its family expects ~1 caught cell;"
            "  ○ = Monte Carlo")
a.legend(frameon=False, fontsize=8.5, loc="lower right", bbox_to_anchor=(1, 0.08))
a.grid(axis="y", color=GRID, lw=0.6)

# (b)
a = ax[0, 1]
rho = 0.01
b, d = params(rho)
F, al, _ = pgf(1 - rho, H, b, d)
s = 1 - F
missed = F - al
a.fill_between(H, 0, s, color=BLUE, lw=0)
a.fill_between(H, s, s + missed, color="#d9d8d3", lw=0)
a.fill_between(H, s + missed, 1, color=ORANGE, lw=0, alpha=0.85)
for y in (s, s + missed):
    a.plot(H, y, color=SURF, lw=2)
a.text(0.78, 0.22, "≥ 1 descendant\nsequenced = s(h)", color="white", fontsize=9, ha="center", fontweight="bold")
a.text(0.22, 0.5, "family alive at harvest,\nbut no cell captured", color=INK, fontsize=9, ha="center")
a.text(0.80, 0.83, "family died out\nbefore harvest", color="white", fontsize=9, ha="center", fontweight="bold")
a.set_xlim(0, 1); a.set_ylim(0, 1)
a.set_xlabel("height h of the cell"); a.set_ylabel("probability")
a.set_title(f"(b) The three fates of the cell's family (ρ = {rho:g})", loc="left", pad=34)
subtitle(a, "young families (small h) are tiny, so capture misses them;\nold ones are big enough to be caught, "
            "unless they died out")

# (c)
a = ax[0, 2]
for rho in RHOS:
    b, d = params(rho)
    a.plot(H, m_of(H, b, d, rho), color=RAMP[rho], label=f"ρ = {rho:g}")
a.axhline(N_CELLS, color=MUTED, lw=1, ls="--")
a.text(0.02, N_CELLS * 1.25, f"n = {N_CELLS} sampled cells", fontsize=8, color=INK2)
a.set_yscale("log"); a.set_xlim(0, 1); a.set_ylim(0.8, 1000)
a.set_xlabel("height h of the cell")
a.set_ylabel("m(h) = mean sequenced descendants, given ≥ 1")
a.set_title("(c) How big is its sampled family, if it has one?", loc="left", pad=34)
subtitle(a, "m(h) = ρe$^{rh}$ / s(h) = expected sequenced descendants ÷ P(any)\n"
            "key identity: P(a branch point is older than h) = 1 / m(h)")
a.legend(frameon=False, fontsize=8.5, loc="lower right")
a.grid(axis="y", color=GRID, lw=0.6)

# (d)
a = ax[1, 0]
par, br = small[3]
hh = heights(par, br)
x, ch = planar(par, 20)
CUT = 0.45
for v in range(20, 39):
    c0, c1 = ch[v]
    a.plot([x[c0], x[c1]], [hh[v], hh[v]], color=MUTED, lw=1.2)
    for c in (c0, c1):
        a.plot([x[c], x[c]], [hh[c], hh[v]], color=MUTED, lw=1.2)
a.plot([x[38], x[38]], [hh[38], 1.0], color=MUTED, lw=1.2)
a.plot([x[38]], [1.0], "s", color=INK2, ms=6)
a.text(x[38] + 0.3, 0.985, "founder (h = 1)", fontsize=8, color=INK2, va="top")
for v in range(20, 39):
    tall = hh[v] > CUT
    a.plot([x[v], x[v]], [0, hh[v]], color=ORANGE if tall else BLUE, lw=3.2, solid_capstyle="round", alpha=0.9)
    a.plot([x[v]], [hh[v]], "o", ms=5, color=ORANGE if tall else BLUE, mec=SURF, mew=1)
a.axhline(CUT, color=INK, lw=1, ls="--")
nfam = 1 + int(np.sum(hh[20:] > CUT))
a.text(19.4, CUT + 0.02, f"cut at h = {CUT}: {nfam} families", ha="right", fontsize=8.5, bbox=dict(fc=SURF, ec="none", pad=1))
a.plot(np.arange(20), np.zeros(20), "v", color=INK2, ms=5)
a.set_xlim(-0.8, 19.8); a.set_ylim(-0.03, 1.05); a.set_xticks([])
a.set_xlabel("the 20 sampled cells, in drawing order"); a.set_ylabel("height h")
a.set_title("(d) The comb: one tooth per branch point", loc="left", pad=34)
subtitle(a, "each branch point sits over the gap between the two neighbours it joins;\n"
            "teeth taller than the cut (orange) separate families: families = 1 + teeth above h")

# (e)
a = ax[1, 1]
for rho in RHOS:
    b, d = params(rho)
    a.hist(lib_h[rho], bins=np.linspace(0, 1, 41), density=True, histtype="stepfilled", color=RAMP[rho],
           alpha=0.18, lw=0)
    a.plot(H, dens(H, b, d, rho), color=RAMP[rho], label=f"ρ = {rho:g}")
a.set_xlim(0, 1); a.set_ylim(0, None)
a.set_xlabel("branching height h"); a.set_ylabel("prior density p̃1(h)")
a.set_title("(e) The prior curve on one branching height", loc="left", pad=34)
subtitle(a, "line = closed form G′(h), with G(h) = [1 − 1/m(h)] / [1 − 1/m(1)]\nshaded = node heights of "
            f"{len(load(N_CELLS, RHOS[0]))} forward-simulated library trees per ρ")
a.legend(frameon=False, fontsize=8.5, loc="upper right")

# (f)
a = ax[1, 2]
rho = 0.01
b, d = params(rho)
Hf = np.linspace(0.005, 0.995, 400)
lp = np.log(dens(Hf, b, d, rho))
a.plot(Hf, lp, color=RAMP[rho])
par, br = load(N_CELLS, rho)[0]
hv = heights(par, br)[N_CELLS:]
lpv = np.log(dens(hv, b, d, rho))
a.plot(hv, lpv, "o", ms=4, color=ORANGE, mec=SURF, mew=0.6, alpha=0.9)
for h0 in (0.12, 0.8):
    l0 = np.log(dens(h0, b, d, rho))
    slope = (np.log(dens(h0 + 1e-4, b, d, rho)) - l0) / 1e-4
    dx = 0.09 * np.sign(slope)
    a.annotate("", xy=(h0 + dx, l0 + 0.35), xytext=(h0, l0 + 0.35),
               arrowprops=dict(arrowstyle="->", color=INK, lw=1.5))
    a.text(h0 + dx / 2, l0 + 0.6, "pull", ha="center", fontsize=8)
a.set_xlim(0, 1)
a.set_xlabel("branching height h"); a.set_ylabel("log p̃1(h)   (nats)")
a.set_title(f"(f) How it is used (ρ = {rho:g})", loc="left", pad=34)
subtitle(a, f"the same landscape for every node; dots = the {hv.size} nodes of one tree\n"
            f"tree prior = sum of their log p̃1 = {lpv.sum():.0f} nats; slope = the prior's pull")
a.grid(axis="y", color=GRID, lw=0.6)

fig.savefig(OUT / "fig_tree_prior.png", dpi=150)
print("wrote", OUT / "fig_tree_prior.png")
