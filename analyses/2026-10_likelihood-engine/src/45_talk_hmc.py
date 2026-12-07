#!/usr/bin/env python3
r"""
45_talk_hmc.py -- lab-meeting figures: why HMC rather than a random walk for the continuous block (approved by Justin
2026-10-25). Textbook Gaussian targets only, no data. A gradient is counted as 2.4 likelihood evaluations (the engine's
measured ratio, 0.094 s vs 0.039 s at n = 210, k = 30), so "same compute" is fair to the random walk.

  (1) zig-zag: 2-D Gaussian with SDs 1 and 0.05 along axes tilted 45 degrees (a narrow valley, like the rate-time ridge).
      Random-walk Metropolis (isotropic step: the best of a scan, by independent draws per evaluation) vs static HMC (identity mass matrix;
      step and path length: the best of a scan), both from the centre, both unpreconditioned, same budget of 3,000 likelihood-equivalents;
      reported as independent draws along the valley per budget, from long runs (one fixed seed drawn). ⚠ A first version (SD 0.1, start
      at one end, one run) favoured the random walk: its 'distance' was mostly drift from the tail to the centre.
  (2a) standard Gaussian in D dimensions; from a typical point (a draw from the target), the chance a random-walk step of the
       size that works in 2-D (s = 2.38/sqrt(2) per coordinate) is accepted, against D.
  (2b) evaluations per independent draw of q_1 (conservative ESS: min of ESS(q_1), ESS(q_1^2), batch means), each method tuned for its D: random walk
       s = 2.38/sqrt(D) (optimum, acceptance ~0.23); HMC eps = 0.9 D^(-1/4), integration time ~ U(1, 2), so ~D^(1/4) steps.
       HMC evaluations = gradients x 2.4. Reproduces notes sec. G.4.15 (RW ~2.5 D; HMC 3-18 gradients for D = 10-1,000).
Figures: figures/talk/hmc_{1_zigzag,2_dimensions}.png.  Numbers: results/talk_hmc.json.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

ENG = pathlib.Path(__file__).resolve().parent.parent
OUT = ENG / "figures" / "talk"
GRAD_COST = 2.4
RW_C, HMC_C, INK, INK2 = "#b45309", "#1d4ed8", "#111827", "#6b7280"
plt.rcParams.update({"font.size": 15, "axes.titlesize": 17, "axes.labelsize": 15, "xtick.labelsize": 13,
                     "ytick.labelsize": 13, "axes.spines.top": False, "axes.spines.right": False})


# ------------------------------------------------------------------------------------------------- samplers
def rwm(logp, x0, s, n, rng):
    x, lp = x0.copy(), logp(x0)
    out, acc = [x.copy()], 0
    for _ in range(n):
        y = x + s * rng.standard_normal(x.shape)
        ly = logp(y)
        if np.log(rng.random()) < ly - lp:
            x, lp = y, ly
            acc += 1
        out.append(x.copy())
    return np.array(out), acc / n


def hmc_step(logp, grad, x, eps, L, rng):
    p = rng.standard_normal(x.shape)
    xn, pn = x.copy(), p.copy()
    path = [xn.copy()]
    pn += 0.5 * eps * grad(xn)
    for i in range(L):
        xn += eps * pn
        path.append(xn.copy())
        if i < L - 1:
            pn += eps * grad(xn)
    pn += 0.5 * eps * grad(xn)
    h0 = -logp(x) + 0.5 * p @ p
    h1 = -logp(xn) + 0.5 * pn @ pn
    ok = np.log(rng.random()) < h0 - h1
    return (xn if ok else x), ok, np.array(path)


def ess_batch(x, nb=50):
    x = np.asarray(x, float)
    n = len(x) // nb * nb
    b = x[:n].reshape(nb, -1).mean(1)
    var = x[:n].var()
    return float(n * var / (b.var() * (n // nb))) if b.var() > 0 else float(n)


# ------------------------------------------------------------------------------------------------- figure 1
def run_pair(logp, grad, x0, u_long, budget, s_rw, eps, Lrange, rng):
    rw, acc_rw = rwm(logp, x0, s_rw, budget, rng)
    x, used, hm, paths, nacc = x0.copy(), 0.0, [x0.copy()], [], 0
    while True:
        L = int(rng.integers(*Lrange))
        if used + L * GRAD_COST > budget:
            break
        x, ok, path = hmc_step(logp, grad, x, eps, L, rng)
        used += L * GRAD_COST
        paths.append((path, ok))
        hm.append(x.copy())
        nacc += ok
    hm = np.array(hm)
    return rw, acc_rw, hm, paths, nacc, float(np.ptp(rw @ u_long)), float(np.ptp(hm @ u_long))


def ess_cons(v):
    """Conservative effective sample size: the smaller of ESS(x) and ESS(x^2), so anti-correlated draws (which a Gaussian
    target rewards in ESS(x)) are not counted as more than independent."""
    v = np.asarray(v, float)
    return min(ess_batch(v), ess_batch(v ** 2))


def ess_rw_mean(logp, x0, s_, u, n, seeds):
    return float(np.mean([ess_cons(rwm(logp, x0, s_, n, np.random.default_rng(sd_))[0] @ u) / n for sd_ in seeds]))


def ess_hmc_mean(logp, grad, x0, eps, lr, u, n, seeds):
    out = []
    for sd_ in seeds:
        r_ = np.random.default_rng(sd_)
        x, xs, g_ = x0.copy(), [], 0
        for _ in range(n):
            L = int(r_.integers(*lr))
            x, ok, _ = hmc_step(logp, grad, x, eps, L, r_)
            xs.append(x @ u)
            g_ += L
        out.append(ess_cons(np.array(xs)) / (g_ * GRAD_COST))
    return float(np.mean(out))


def fig_zigzag(out):
    th = np.pi / 4
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    sd = np.array([1.0, 0.05])                                   # a valley 20x longer than it is wide
    Pinv = R @ np.diag(1 / sd ** 2) @ R.T
    logp = lambda q: -0.5 * q @ Pinv @ q
    grad = lambda q: -Pinv @ q
    u = R[:, 0]
    x0 = np.zeros(2)                                             # every run starts in the middle of the valley
    BUDGET, SEEDS = 3000, range(11, 16)
    # tuning: each sampler gets the setting with the most independent draws (along the valley) per evaluation
    s_grid = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0)
    rw_scan = {s_: ess_rw_mean(logp, x0, s_, u, 100000, SEEDS) for s_ in s_grid}
    s_best = max(rw_scan, key=rw_scan.get)
    s_small = 0.1
    h_grid = [(e, T) for e in (0.04, 0.06, 0.08) for T in (1.2, 1.6, 2.4, 3.2, 4.0)]
    lr_of = lambda e, T: (max(1, int(0.75 * T / e)), int(1.25 * T / e) + 1)
    h_scan = {k_: ess_hmc_mean(logp, grad, x0, k_[0], lr_of(*k_), u, 3000, SEEDS) for k_ in h_grid}
    e_best, T_best = max(h_scan, key=h_scan.get)
    LR = lr_of(e_best, T_best)

    rng = np.random.default_rng(1000)                             # the drawn examples: one fixed seed each, not chosen
    runs = []
    for s_ in (s_small, s_best):
        ch, acc = rwm(logp, x0, s_, BUDGET, np.random.default_rng(1000))
        runs.append(("rw", s_, ch, acc, rw_scan.get(s_, ess_rw_mean(logp, x0, s_, u, 100000, SEEDS)) * BUDGET))
    x, used, hm, paths, nacc = x0.copy(), 0.0, [x0.copy()], [], 0
    while True:
        L = int(rng.integers(*LR))
        if used + L * GRAD_COST > BUDGET:
            break
        x, ok, path = hmc_step(logp, grad, x, e_best, L, rng)
        used += L * GRAD_COST
        paths.append(path)
        hm.append(x.copy())
        nacc += ok
    hm = np.array(hm)
    ess_h = h_scan[(e_best, T_best)] * BUDGET

    fig, axes = plt.subplots(1, 3, figsize=(24, 8.6), sharex=True, sharey=True)
    for ax in axes:
        for k_ in (1, 2, 3):
            ax.add_patch(Ellipse((0, 0), 2 * k_ * sd[0], 2 * k_ * sd[1], angle=45, fc="none", ec="#d1d5db", lw=1.2))
        ax.add_patch(Ellipse((0, 0), 4 * sd[0], 4 * sd[1], angle=45, fc="#f3f4f6", ec="none", zorder=0))
        ax.plot(*x0, "s", ms=11, color=INK, zorder=6)
        ax.set_aspect("equal")
        ax.set_xlim(-2.4, 2.4)
        ax.set_ylim(-2.4, 2.4)
        ax.set_xlabel("unknown 1")
    axes[0].set_ylabel("unknown 2")
    heads = ["a  random walk, small steps", "b  random walk, its best step size", "c  HMC"]
    blurbs = ["accepted {acc:.0f}% of the time, but each step barely moves", "big steps: rejected {rej:.0f}% of the time, "
              "so it mostly sits still", ""]
    for ax, (kind, s_, ch, acc, ess_), head, blurb in zip(axes[:2], runs, heads, blurbs):
        ax.plot(ch[:, 0], ch[:, 1], "-", color=RW_C, lw=1.0, alpha=0.8, zorder=3)
        ax.plot(ch[:, 0], ch[:, 1], "o", color=RW_C, ms=3, zorder=4)
        ax.set_title(f"{head}\n{blurb.format(acc=100 * acc, rej=100 * (1 - acc))}\n≈ {ess_:.0f} independent draws",
                     loc="left", fontsize=15.5)
    for path in paths:
        axes[2].plot(path[:, 0], path[:, 1], "-", color=HMC_C, lw=1.0, alpha=0.3, zorder=3)
    axes[2].plot(hm[:, 0], hm[:, 1], "o", color=HMC_C, ms=7, mec="white", mew=1.0, zorder=5)
    axes[2].set_title(f"{heads[2]}\n{len(paths)} moves, accepted {100 * nacc / len(paths):.0f}%, each one travelling far\n"
                      f"≈ {ess_h:.0f} independent draws", loc="left", fontsize=15.5)
    fig.suptitle(f"A narrow valley (two unknowns that trade off), the same {BUDGET:,} likelihood evaluations each.\n"
                 "Small random steps shuffle; the best random walk takes big steps that are mostly rejected. In 2-D that trick "
                 "still works — with many unknowns it does not (next figure).", x=0.01, ha="left", fontsize=17)
    fig.text(0.01, 0.012, f"One gradient counted as {GRAD_COST} likelihood evaluations.  Neither method is told the valley's "
             "direction; each sampler's settings are the best of a scan.\n"
             "Independent draws = effective sample size along the valley (the smaller of ESS of x and of x²), mean of 5 long "
             "runs — read as rough.  Faint lines = HMC's simulated paths; dots = where it stopped.",
             fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.11, 1, 0.90))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return dict(budget=BUDGET, valley_sd=sd.tolist(), rw_scan={str(k_): v * BUDGET for k_, v in rw_scan.items()},
                hmc_scan={f"eps={k_[0]},T={k_[1]}": v * BUDGET for k_, v in h_scan.items()},
                rw_small=dict(step=s_small, accept=runs[0][3], ess_per_budget=runs[0][4]),
                rw_best=dict(step=s_best, accept=runs[1][3], ess_per_budget=runs[1][4]),
                hmc=dict(eps=e_best, T=T_best, L=list(LR), moves=len(paths), accept=nacc / len(paths), ess_per_budget=ess_h))


# ------------------------------------------------------------------------------------------------- figure 2
def accept_fixed_step(D, s, rng, n=4000):
    x = rng.standard_normal((n, D))
    y = x + s * rng.standard_normal((n, D))
    lr = -0.5 * ((y ** 2).sum(1) - (x ** 2).sum(1))
    return float(np.mean(np.minimum(1.0, np.exp(np.minimum(lr, 0)))))


def cost_rw(D, rng, n):
    logp = lambda q: -0.5 * q @ q
    x0 = rng.standard_normal(D)
    chain, acc = rwm(logp, x0, 2.38 / np.sqrt(D), n, rng)
    return n / ess_cons(chain[:, 0]), acc


def cost_hmc(D, rng, n):
    logp = lambda q: -0.5 * q @ q
    grad = lambda q: -q
    eps = 0.9 * D ** -0.25
    x = rng.standard_normal(D)
    xs, grads, acc = [], 0, 0
    for _ in range(n):
        L = max(1, int(np.ceil(rng.uniform(1.0, 2.0) / eps)))
        x, ok, _ = hmc_step(logp, grad, x, eps, L, rng)
        xs.append(x[0])
        grads += L
        acc += ok
    e = ess_cons(np.array(xs))
    return grads * GRAD_COST / e, grads / e, acc / n


def fig_dimensions(out):
    rng = np.random.default_rng(2510202)
    Ds = [2, 5, 10, 20, 50, 100, 200, 500]
    s2 = 2.38 / np.sqrt(2)
    accfix = [accept_fixed_step(D, s2, rng) for D in Ds]
    rw, hm, hm_g, acc_rw, acc_hm = [], [], [], [], []
    for D in Ds:
        c, a = cost_rw(D, rng, n=max(40000, 400 * D))
        rw.append(c)
        acc_rw.append(a)
        c, g, a = cost_hmc(D, rng, n=4000)
        hm.append(c)
        hm_g.append(g)
        acc_hm.append(a)

    fig, axes = plt.subplots(1, 2, figsize=(18, 7.2))
    ax = axes[0]
    ax.plot(Ds, [100 * a for a in accfix], "-o", color=RW_C, lw=3, ms=8)
    for D, a in zip(Ds, accfix):
        if D in (2, 10, 100, 500):
            lab = f"{100 * a:.0f}%" if a >= 0.01 else f"1 in 10$^{{{int(round(-np.log10(a)))}}}$"
            ax.annotate(lab, (D, 100 * a), xytext=(6, 12), textcoords="offset points", fontsize=14, color=RW_C,
                        fontweight="bold", ha="left")
    ax.set_xscale("log")
    ax.set_xticks(Ds, [str(d) for d in Ds])
    ax.minorticks_off()
    ax.set_ylim(-3, 60)
    ax.set_xlabel("number of unknowns")
    ax.set_ylabel("chance a random step is accepted (%)")
    ax.set_title("a  The random step that works in 2-D, taken from a typical point:\n"
                 "with more unknowns it almost always lands off the typical set", loc="left", fontsize=16)
    ax.text(0.97, 0.62, "each direction adds a little extra distance;\nover hundreds of directions it adds up\n"
            "to a jump outward, into a region of\nmuch lower probability", transform=ax.transAxes, fontsize=12.5,
            color=INK2, ha="right")

    ax = axes[1]
    ax.plot(Ds, rw, "-o", color=RW_C, lw=3, ms=8, label="random walk (step shrunk to keep accepting)")
    ax.plot(Ds, hm, "-o", color=HMC_C, lw=3, ms=8, label=f"HMC (gradient counted as {GRAD_COST} evaluations)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(Ds, [str(d) for d in Ds])
    ax.minorticks_off()
    ax.set_xlabel("number of unknowns")
    ax.set_ylabel("likelihood evaluations per independent draw")
    i = Ds.index(500)
    ax.text(470, hm[i] * 3.2, f"{rw[i] / hm[i]:.0f}× fewer\nat 500 unknowns", fontsize=14, fontweight="bold",
            va="bottom", ha="right")
    ax.plot([500, 500], [hm[i], rw[i]], color=INK2, lw=1.2, ls=":")
    ax.legend(frameon=False, fontsize=12.5, loc="upper left")
    ax.set_title("b  Cost of one independent draw, each method tuned:\n"
                 "the random walk's grows with every unknown; HMC's barely does", loc="left", fontsize=16)
    fig.text(0.01, 0.01, "Ideal bell-shaped target (standard Gaussian), not our posterior; the topology moves are not included.  "
             "At 2–5 unknowns the random walk is as good or better;\nthe gap opens as unknowns are added.  "
             "Independent draws: the smaller of ESS of x₁ and x₁², batch means (rough).", fontsize=12, color=INK2)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return dict(D=Ds, accept_fixed_step=accfix, fixed_step=s2, rw_evals_per_ess=rw, rw_accept=acc_rw,
                hmc_evals_per_ess=hm, hmc_grads_per_ess=hm_g, hmc_accept=acc_hm,
                ratio_at_500=rw[i] / hm[i])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    out = dict(grad_cost=GRAD_COST, zigzag=fig_zigzag(OUT / "hmc_1_zigzag.png"),
               dimensions=fig_dimensions(OUT / "hmc_2_dimensions.png"))
    (ENG / "results" / "talk_hmc.json").write_text(json.dumps(out, indent=1))
    d = out["dimensions"]
    print(json.dumps(out["zigzag"], indent=1))
    for D, a, r, h, g, ar, ah in zip(d["D"], d["accept_fixed_step"], d["rw_evals_per_ess"], d["hmc_evals_per_ess"],
                                    d["hmc_grads_per_ess"], d["rw_accept"], d["hmc_accept"]):
        print(f"D={D:4d}  fixed-step accept {a:.4f} | RW evals/ESS {r:8.1f} ({r / D:.2f} x D, acc {ar:.2f}) | "
              f"HMC grads/ESS {g:6.1f} -> evals {h:7.1f} (acc {ah:.2f}) | ratio {r / h:6.1f}")


if __name__ == "__main__":
    main()
