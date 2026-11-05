"""Q0 Step 0: read Park's clock through our sequential hard-wall model (proposal approved 2026-11-03,
notes/q0_draft.md "PROPOSAL (2026-11-03, reworded ...)").

Our model, per tape: X ~ Poisson(mu) write attempts, mu(t) = integral of lambda (edits/tape); filled sites
D = min(X, N), N = 6.  E_N(mu) = sum_{j=1..N} P(X >= j) (sites/tape, all tapes);
Ebar(mu) = E_N(mu) / (1 - exp(-mu)) (sites per EDITED tape, Park's convention).
Park: E_P(t) = A (1 - exp(-t/tau)).  Translation mu_P(t) = Ebar^{-1}(E_P(t)), defined for E_P > 1.
S2 = [mu(24) - mu(10)]/14 / (mu(10)/10),  S3 = [mu(45) - mu(10)]/35 / (mu(10)/10);  1 = no slowdown.

Pre-set check (abandon if it fails): E_N and Ebar against 10^6 Poisson draws at mu in {0.5, 1, 3, 5, 8};
PASS iff every |z| <= 4 (10 comparisons).
Writes ../results/step0.json and ../figures/q0_step0_implied_rate.png.  No data read.
"""
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import poisson

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results", "step0.json")
FIG = os.path.join(HERE, "..", "figures", "q0_step0_implied_rate.png")
N = 6
A, TAU = 4.9553, 10.7089                                # Park's published clock
OURS_MU = {10: 2.848, 24: 4.601, 45: 5.407}             # median per-tape mu-hat (37_tape_clock.py)
OURS_S = {"S2": 0.45, "S3": 0.25}                       # recorded: median of per-tape ratios
INK, MUTED, FAINT, SURF, OURS, PARK = "#2b2b29", "#6f6e68", "#c9c8c1", "#fcfcfb", "#2a78d6", "#eb6834"


def E_N(mu):
    return float(sum(poisson.sf(j - 1, mu) for j in range(1, N + 1)))


def Ebar(mu):
    return E_N(mu) / (1 - math.exp(-mu))


def Ebar_inv(e):
    if not 1 < e < N:
        return None
    return brentq(lambda m: Ebar(m) - e, 1e-9, 80, xtol=1e-12)


def E_P(t):
    return A * (1 - math.exp(-t / TAU))


def ratios(m10, m24, m45):
    r1 = m10 / 10
    return {"S2": ((m24 - m10) / 14) / r1, "S3": ((m45 - m10) / 35) / r1}


def mc_check(rng, n=1_000_000):
    rows, ok = [], True
    for mu in (0.5, 1, 3, 5, 8):
        x = rng.poisson(mu, n)
        d = np.minimum(x, N)
        e = d.mean()
        z1 = (e - E_N(mu)) / (d.std(ddof=1) / math.sqrt(n))
        de = d[x >= 1]
        z2 = (de.mean() - Ebar(mu)) / (de.std(ddof=1) / math.sqrt(de.size))
        ok &= abs(z1) <= 4 and abs(z2) <= 4
        rows.append({"mu": mu, "E_N_closed": E_N(mu), "E_N_mc": float(e), "z_E_N": float(z1),
                     "Ebar_closed": Ebar(mu), "Ebar_mc": float(de.mean()), "z_Ebar": float(z2)})
    return rows, bool(ok)


def main():
    rng = np.random.default_rng(3112026)
    mc, mc_pass = mc_check(rng)
    print("[check] Monte Carlo", "PASS" if mc_pass else "FAIL",
          "worst |z| =", round(max(max(abs(r["z_E_N"]), abs(r["z_Ebar"])) for r in mc), 2))
    if not mc_pass:
        raise SystemExit("pre-set check failed: stop and re-propose")

    grid = np.linspace(0.05, 30, 3000)
    eb = np.array([Ebar(m) for m in grid])
    assert np.all(np.diff(eb) > 0), "Ebar is not monotone on the grid"

    park_E = {d: E_P(d) for d in (10, 24, 45)}
    park_mu = {d: Ebar_inv(park_E[d]) for d in (10, 24, 45)}
    assert all(v is not None for v in park_mu.values()), "inverse undefined at an anchor"
    E_scale = ratios(park_E[10], park_E[24], park_E[45])
    S_P = ratios(park_mu[10], park_mu[24], park_mu[45])
    S_ours_medians = ratios(OURS_MU[10], OURS_MU[24], OURS_MU[45])

    t = np.linspace(2.6, 45, 800)
    mu_t = np.array([Ebar_inv(E_P(x)) for x in t])
    lam_t = np.gradient(mu_t, t)
    t_lower = -TAU * math.log(1 - 1 / A)

    out = {
        "check_monte_carlo": {"pass": mc_pass, "rows": mc},
        "park_E_P": park_E, "park_E_scale_ratios": E_scale,
        "park_mu_P": park_mu, "park_implied_S": S_P,
        "ours_mu_medians": OURS_MU, "ours_ratios_from_medians": S_ours_medians,
        "ours_recorded_S": OURS_S,
        "gap_S3_P_minus_ours": S_P["S3"] - OURS_S["S3"],
        "gap_S2_P_minus_ours": S_P["S2"] - OURS_S["S2"],
        "mu_P_minus_ours_at_day": {d: park_mu[d] - OURS_MU[d] for d in (10, 24, 45)},
        "park_curve_below_one_before_day": t_lower,
        "lambda_P_at_day": {str(d): float(np.interp(d, t, lam_t)) for d in (3, 5, 10, 17, 24, 31, 38, 45)},
        "window_means_P": {"0-10": park_mu[10] / 10, "10-24": (park_mu[24] - park_mu[10]) / 14,
                           "10-45": (park_mu[45] - park_mu[10]) / 35},
        "window_means_ours": {"0-10": OURS_MU[10] / 10, "10-24": (OURS_MU[24] - OURS_MU[10]) / 14,
                              "10-45": (OURS_MU[45] - OURS_MU[10]) / 35},
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), indent=1)
    print(json.dumps({k: out[k] for k in ("park_mu_P", "park_implied_S", "ours_ratios_from_medians",
                                          "gap_S3_P_minus_ours", "window_means_P", "window_means_ours",
                                          "lambda_P_at_day")}, indent=1))

    # ---------------- figure ----------------
    fig, ax = plt.subplots(figsize=(11, 6.2), dpi=200)
    fig.patch.set_facecolor(SURF)
    ax.plot(t, lam_t, color=PARK, lw=2.4, label="speed our model needs to reproduce Park's curve, λ_P(t)")
    wp, wo = out["window_means_P"], out["window_means_ours"]
    for (a, b), key, ls in (((0, 10), "0-10", "-"), ((10, 24), "10-24", "-"), ((10, 45), "10-45", "--")):
        ax.plot([a, b], [wp[key]] * 2, color=PARK, lw=1.3, ls=ls, alpha=0.7)
        ax.plot([a, b], [wo[key]] * 2, color=OURS, lw=2.2, ls=ls)
        ax.text(b + 0.4, (wo[key] + wp[key]) / 2, f"days {key}:  ours {wo[key]:.3f}  ·  Park {wp[key]:.3f}",
                fontsize=7.5, color=INK, va="center")
    ax.plot([], [], color=OURS, lw=2.2, label="our window means (median tape): days 0–10, 10–24 (in vitro), "
            "10–45 dashed (in vivo)")
    ax.plot([], [], color=PARK, lw=1.3, alpha=0.7, label="Park's curve, same windows")
    ax.axvspan(0, t_lower, color="#ecebe5")
    ax.text(t_lower / 2, 0.5, "Park's curve < 1 site: no translation", ha="center",
            va="center", rotation=90, fontsize=7.2, color=MUTED)
    ax.text(27, 0.42, "S = (mean speed in the later window) ÷ (mean speed over days 0–10)\n"
            f"S₂ = {wp['10-24']:.3f} ÷ {wp['0-10']:.3f} = {S_P['S2']:.2f}   (days 10–24, in vitro)\n"
            f"S₃ = {wp['10-45']:.3f} ÷ {wp['0-10']:.3f} = {S_P['S3']:.2f}   (days 10–45, in vivo)\n"
            "Park's numbers shown; ours are medians of per-tape ratios (0.45, 0.25),\n"
            "so they are not exactly the ratio of the blue window means",
            fontsize=8, color=INK, va="top")
    ax.set_xlim(0, 60)
    ax.set_ylim(0, max(0.55, float(lam_t.max()) * 1.05))
    ax.set_xlabel("day since recording started", fontsize=9)
    ax.set_ylabel("write speed (attempts per tape per day)", fontsize=9)
    ax.set_title(f"Step 0: Park's curve read through our hard-wall model.   Implied S₂ = {S_P['S2']:.2f}, "
                 f"S₃ = {S_P['S3']:.2f}   (ours: 0.45, 0.25;  1 = no slowdown)", fontsize=10, loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7.6, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG, dpi=200, facecolor=SURF)
    print("wrote", os.path.abspath(FIG))


if __name__ == "__main__":
    main()
