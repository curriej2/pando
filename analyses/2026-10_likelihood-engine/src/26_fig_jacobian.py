#!/usr/bin/env python3
r"""
26_fig_jacobian.py -- teaching figure: what the Jacobian term does for the silencing prior, and how an exponential prior
(density > 0 at Gamma_T = 0) compares with a log-normal one (density 0 at 0) on the silencing shelf.

Requested by Justin 2026-10-21/22 (notes G.4.47). Uses the profile curves of 24_profile_shapes.py as stand-in likelihoods
(profile != marginal: the shapes are illustrative, not posterior results):
    shelf   = task 1  (Lam_T 2.9, Hbar 0):    data exclude Gamma_T above ~0.021, flat below
    pinned  = task 37 (Lam_T 5.5, Hbar 0.10): Gamma_T pinned, 95% width 0.70 log units
Below the grid floor (Gamma_T = 1e-5) the shelf is extended at its floor value.

Priors:  E  Gamma_T ~ Exponential(mean 0.1), stated on Gamma_T  =>  log p(u) = -e^u/m - log m + u   (u = log Gamma_T)
         A  log Gamma_T ~ N(log 0.06, 1), stated on u           =>  no Jacobian
Panels:  a prior on Gamma_T; b the same prior on u with / without the Jacobian, against 2e6 exact draws; c shelf
posterior on u, with / without; d pinned posterior on u, with / without; e shelf posterior on Gamma_T under E vs A;
f rough attribution P(silencing | m cells of a clade all missing) averaged over Gamma_T, by prior and case.
Attribution in f: s / (s + (1 - s) pi^m), s = 1 - exp(-Gamma_T l), pi = 0.3, l = median stem length of m-cell clades on the
run's tree (0.161 / 0.125 / 0.044 for m = 1 / 3 / 5); silencing only on the clade's stem -- rough arithmetic.
Writes figures/fig_jacobian.png and results/fig_jacobian_numbers.json.
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE.parent / "results"
FIG = HERE.parent / "figures"
M = 0.1
MU_A, S_A = math.log(0.06), 1.0
U = np.linspace(-30, 1.5, 20001)
DU = U[1] - U[0]
C_WITH, C_WITHOUT, C_A, C_LIK = "#1f4e8c", "#d9822b", "#6a9f3a", "#999999"
STEMS = {1: 0.161, 3: 0.125, 5: 0.044}
PI = 0.3


def log_prior_E(u, jac=True):
    return -np.exp(u) / M - math.log(M) + (u if jac else 0.0)


def log_prior_A(u):
    return -0.5 * ((u - MU_A) / S_A) ** 2 - math.log(S_A * math.sqrt(2 * math.pi))


def loglik(task):
    d = json.loads((RES / "profile_shapes" / f"task{task:02d}.json").read_text())
    g, P = np.array(d["grid"]), np.array(d["P"])
    return np.interp(U, g, P, left=P[0], right=P[-1]), d


def normalise(logd, lo=None):
    w = np.exp(logd - logd.max())
    if lo is not None:
        w = np.where(U >= lo, w, 0.0)
    return w / (w.sum() * DU)


def quantile(dens, q):
    c = np.cumsum(dens) * DU
    return float(U[np.searchsorted(c, q)])


def attribution(post_u):
    out = {}
    G = np.exp(U)
    for m, ell in STEMS.items():
        s = 1 - np.exp(-G * ell)
        a = s / (s + (1 - s) * PI ** m)
        out[m] = float(np.sum(a * post_u) * DU)
    return out


def main():
    nums = {}
    rng = np.random.default_rng(22102026)
    draws = np.log(rng.exponential(M, 2_000_000))
    pE = normalise(log_prior_E(U))
    nums["prior_E_mean_u_formula"] = float(np.sum(U * pE) * DU)
    nums["prior_E_mean_u_draws"] = float(draws.mean())
    nums["no_jacobian_integral_by_window"] = {str(L): float(np.sum(np.exp(-np.exp(U[U >= -L]) / M)) * DU)
                                             for L in (10, 20, 30)}
    lik_shelf, d_shelf = loglik(1)
    lik_pin, d_pin = loglik(37)

    fig, ax = plt.subplots(2, 3, figsize=(15.5, 9.2))
    # a: prior on Gamma
    a = ax[0, 0]
    g = np.linspace(0, 0.45, 600)
    a.plot(g, stats.expon(scale=M).pdf(g), color=C_WITH, lw=2, label="exponential, mean 0.1 (E)")
    a.plot(g, stats.lognorm(s=S_A, scale=0.06).pdf(g), color=C_A, lw=2, ls="--", label=r"log-normal $\mathcal{N}(\log0.06,1)$ (A)")
    a.axvspan(0, 0.021, color="#dddddd", zorder=0)
    a.text(0.06, 9.0, "data allow only this\n(no-silencing clone,\n" + r"$\Lambda_T$=2.9)", fontsize=8, va="top")
    a.set_xlabel(r"$\Gamma_T$ (silencing exposure; $\bar H\approx\Gamma_T$ when small)")
    a.set_ylabel(r"density per unit $\Gamma_T$")
    a.set_title("a  The prior, stated on $\\Gamma_T$", loc="left", fontsize=11)
    a.legend(fontsize=8, frameon=False)
    # b: same prior on u, with / without Jacobian, vs exact draws
    b = ax[0, 1]
    win = U >= -12
    b.hist(draws[draws >= -12], bins=120, density=True, color="#cccccc", label="2,000,000 exact draws of $\\log\\Gamma_T$")
    b.plot(U[win], np.exp(log_prior_E(U[win])), color=C_WITH, lw=2, label=r"with Jacobian: $-e^u/m-\log m\,+\,u$")
    b.plot(U[win], np.exp(log_prior_E(U[win], jac=False) + math.log(M)) * 0.5, color=C_WITHOUT, lw=2, ls="--",
           label=r"without: $-e^u/m$  (scaled by 1/2 to fit)")
    b.set_xlim(-12, 1.5)
    b.set_xlabel(r"$u=\log\Gamma_T$ (what the particle moves)")
    b.set_ylabel(r"density per unit $u$")
    b.set_title("b  The same prior, on the particle's ruler", loc="left", fontsize=11)
    b.text(-11.6, 0.43, "without: flat to the left forever\n(area grows with the window:\n"
           + ", ".join(f"{float(v):.1f}" for v in nums["no_jacobian_integral_by_window"].values())
           + r" for $u>-10,-20,-30$)", fontsize=8, color=C_WITHOUT, va="top")
    b.legend(fontsize=7.5, frameon=False, loc="upper right")
    # c: shelf posterior on u
    c = ax[0, 2]
    post_with = normalise(lik_shelf + log_prior_E(U))
    lo_c = -30
    post_wo = normalise(lik_shelf + log_prior_E(U, jac=False), lo=lo_c)
    c.plot(U, np.exp(lik_shelf) * post_with.max(), color=C_LIK, lw=1.2, ls=":", label="profile likelihood (rescaled)")
    c.plot(U, post_with, color=C_WITH, lw=2, label="posterior, with Jacobian")
    c.plot(U, post_wo, color=C_WITHOUT, lw=2, ls="--", label=f"posterior, without (cut at $u$={lo_c})")
    c.set_xlim(-30, 1.5)
    c.set_xlabel(r"$u=\log\Gamma_T$")
    c.set_ylabel("posterior density per unit $u$")
    c.set_title("c  No-silencing clone: the Jacobian decides", loc="left", fontsize=11)
    mw, mo = quantile(post_with, 0.5), quantile(post_wo, 0.5)
    nums["shelf_median_Gamma_with"] = math.exp(mw)
    nums["shelf_median_Gamma_without_cut_-30"] = math.exp(mo)
    c.text(-29, post_with.max() * 0.62, f"median $\\Gamma_T$: with {math.exp(mw):.4f}\n"
           f"without {math.exp(mo):.1e} — and it keeps\nfalling as the cut moves left", fontsize=8, va="top")
    c.legend(fontsize=7.5, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.0))
    # d: pinned posterior on u
    dd = ax[1, 0]
    pw = normalise(lik_pin + log_prior_E(U))
    po = normalise(lik_pin + log_prior_E(U, jac=False))
    dd.plot(U, pw, color=C_WITH, lw=2, label="with Jacobian")
    dd.plot(U, po, color=C_WITHOUT, lw=2, ls="--", label="without")
    dd.axvline(d_pin["phi_true"], color="black", lw=0.8, ls=(0, (2, 2)))
    dd.set_xlim(-4.5, -1.0)
    nums["pinned_median_Gamma_with"] = math.exp(quantile(pw, 0.5))
    nums["pinned_median_Gamma_without"] = math.exp(quantile(po, 0.5))
    dd.set_xlabel(r"$u=\log\Gamma_T$   (dotted line: truth, $\Gamma_T$=0.105)")
    dd.set_ylabel("posterior density per unit $u$")
    dd.set_title("d  Clone with 10% silencing: the data dominate", loc="left", fontsize=11)
    dd.text(-4.4, pw.max() * 0.95, f"median $\\Gamma_T$: with {nums['pinned_median_Gamma_with']:.4f}\n"
            f"without {nums['pinned_median_Gamma_without']:.4f}", fontsize=8, va="top")
    dd.legend(fontsize=8, frameon=False, loc="upper right")
    # e: shelf posterior on Gamma, E vs A
    e = ax[1, 1]
    pE_shelf = post_with
    pA_shelf = normalise(lik_shelf + log_prior_A(U))
    G = np.exp(U)
    for dens, col, ls, lab in ((pE_shelf, C_WITH, "-", "exponential (E)"), (pA_shelf, C_A, "--", "log-normal (A)")):
        e.plot(G, dens / G, color=col, lw=2, ls=ls, label=lab)    # density per unit Gamma = density per u / Gamma
    e.set_xlim(0, 0.04)
    e.set_ylim(0, None)
    e.axvline(0.021, color=C_LIK, lw=1, ls=":")
    e.text(0.0215, e.get_ylim()[1] * 0.9 if e.get_ylim()[1] > 0 else 1, "data's 95%\nedge", fontsize=8, va="top")
    nums["shelf_median_Gamma_E"] = math.exp(quantile(pE_shelf, 0.5))
    nums["shelf_median_Gamma_A"] = math.exp(quantile(pA_shelf, 0.5))
    nums["shelf_q95_Gamma_E"] = math.exp(quantile(pE_shelf, 0.95))
    nums["shelf_q95_Gamma_A"] = math.exp(quantile(pA_shelf, 0.95))
    e.set_xlabel(r"$\Gamma_T$")
    e.set_ylabel(r"posterior density per unit $\Gamma_T$")
    e.set_title("e  No-silencing clone: which prior?", loc="left", fontsize=11)
    e.text(0.0005, e.get_ylim()[1] * 0.55,
           f"median: E {nums['shelf_median_Gamma_E']:.4f}, A {nums['shelf_median_Gamma_A']:.4f}\n"
           f"95% upper: E {nums['shelf_q95_Gamma_E']:.4f}, A {nums['shelf_q95_Gamma_A']:.4f}", fontsize=8)
    e.legend(fontsize=8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.75))
    # f: attribution
    f = ax[1, 2]
    pA_prior = normalise(log_prior_A(U))
    cases = [("no silencing,\nprior E", attribution(pE_shelf)),
             ("no silencing,\nprior A", attribution(pA_shelf)),
             ("data silent,\npost. = prior E", attribution(pE)),
             ("data silent,\npost. = prior A", attribution(pA_prior))]
    nums["attribution"] = {k.replace("\n", " "): v for k, v in cases}
    width = 0.2
    cols = ["#9ecae1", "#4292c6", "#08519c"]
    for j, m in enumerate(STEMS):
        f.bar(np.arange(len(cases)) + (j - 1) * width, [cs[1][m] for cs in cases], width, color=cols[j],
              label=f"{m} cell{'s' if m > 1 else ''} missing together")
    f.set_xticks(np.arange(len(cases)))
    f.set_xticklabels([cs[0] for cs in cases], fontsize=8)
    f.set_ylabel("P(silencing | the cells are missing)  (rough)")
    f.set_ylim(0, 0.6)
    f.set_title("f  How often a missing tape is called silencing", loc="left", fontsize=11)
    f.legend(fontsize=8, frameon=False, loc="upper left")
    for axx in ax.flat:
        axx.spines[["top", "right"]].set_visible(False)
        axx.tick_params(labelsize=8)
    fig.suptitle("The Jacobian term for the silencing prior, and what the prior does on the shelf "
                 "(likelihoods: profile curves from the 2026-10-21 run — illustrative)", fontsize=11.5)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(FIG / "fig_jacobian.png", dpi=150)
    (RES / "fig_jacobian_numbers.json").write_text(json.dumps(nums, indent=1))
    print(json.dumps(nums, indent=1))


if __name__ == "__main__":
    main()
