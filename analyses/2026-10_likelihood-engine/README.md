# likelihood engine — findings

## Session 27 (cont., 2026-10-22/23) — the toy: fixed-topology NUTS on a clone with known truth (`src/28`–`32`)

Approved proposal: `CLAUDE.md` §10. Array `1957049` (56 one-chain tasks, `-p cpu`, 2 cores, 8 G). One simulated clone ($n$=210,
$k$=30, $\Lambda_T$=5.5) in two versions, $\bar H$=0.10 and $\bar H$=0; stages A (node heights, $D$=209) → B (+ editing level and
tape speeds, 241) → C (+ silencing, 242) → D (+ dropout, 485); 5 chains each (4 from prior draws, 1 from the mode).
**Status at writing:** A–C complete; D complete for $\bar H$=0, 700/1,000 draws for $\bar H$=0.10; dense-mass runs still in warm-up.

- **C1 (is the target what we wrote down?) PASS** — likelihood off, NUTS reproduces an exact prior sampler: worst |z| 2.83 over
  436 tests (no-effect value 0; PASS ≤ 3.5). Dropping the node Jacobian fails it (worst |z| 609, 207 tests > 3.5). `fig_toy_c1.png`.
- **Geometry (dashboard):** **0 divergences in 44 likelihood-on chains**; E-BFMI ≥ 0.68 (pass ≥ 0.3); no draw at the depth limit;
  15–36 leapfrog steps per draw. Every check passes at stages A–C except the mode-to-typical-set drop ("D/2"), and stage D fails
  the ESS/$\hat R$ rule on **one** quantity, the tape-offset centre $\mu$ (bulk ESS 308 of 5,000 draws; rule ≥ 400; $\hat R$ 1.013,
  rule ≤ 1.01). `fig_toy_traces.png`.
- ⚠⚠ **Both are diagnosed and neither is a sampler defect** (notes §G.4.54): the D/2 rule assumes a near-Gaussian posterior, and
  in non-centred hierarchical blocks the joint mode is the un-pooled fit (at the mode $\sigma_\alpha$=4.4 vs posterior 0.63), so the
  drop exceeds $D/2$ by +8 SD at stage D while all five chains agree on the typical set; and the slow directions ($\mu$ 308,
  $\Lambda_T$ 649, $\sigma_\beta$ 748) are the hyper-levels of the **tape** blocks, which the data pin — every quantity the data
  identify has bulk ESS 2,500–9,700. Proposed fix (not run): centre the tape blocks.
- ⚠ **Prediction wrong:** centring the cell offsets did not provoke divergences — the posterior of $\sigma_\alpha$ ([0.53, 0.74])
  never approaches the funnel neck at 0. The test had no teeth at this truth.
- **Truth recovery (one dataset; weak):** 96–98% of the 209 true node heights inside their 95% intervals (expect ≈95%);
  every scalar truth inside its interval. `fig_toy_heights.png`, `fig_toy_params.png`.
- **The shelf (no-silencing clone):** posterior $\bar H$ median 0.21%, 95% upper bound 0.85% (stage D), against the prior's 6.7%
  / 25.9% — the data push the bound down 29×; the profile data edge was 0.47%. The silencing clone: 7.8% [5.1, 10.4], truth 10%.
  `fig_toy_shelf.png`. ⚠ The pre-registered "contraction of log Γ SD" reads 0.96 (≈ no contraction) and is the wrong metric on a shelf.
- **Profile watch item:** per-tape rate (geometric mean) 5.12 [4.81, 5.44] edits/tape vs truth 4.995 — +2.5%, not the profile's +8%.

## Session 27 (2026-10-21) — the likelihood's shape, parameter by parameter (`src/24`, `src/25`)

Approved proposal: `CLAUDE.md` §9 (full version). Array `1577097`, 48/48 COMPLETED, longest task 45 min, ~1.9 GB.
**One simulated clone** (library tree $n$=210, $\rho$=0.1, $\theta$=0.3, $k$=30, Park-like panel), 2 × 2 over $\Lambda_T\in\{2.9,5.5\}$
× $\bar H\in\{0,0.10\}$. Profile drop $P$ (others re-fitted) and slice drop $S$ (others at truth), nats, likelihood only.
Figures `fig_profiles_main.png`, `fig_profiles_tape_cell.png`, `fig_height_slices.png`; numbers
`results/profile_shapes_summary.json`. ⚠ **Profile ≠ marginal**: classes, not posterior widths.

**Reliability.** Truth check PASS 48/48. Points where only one of three starts found the maximum (> 0.5 nats): **39 of
1,008 (3.9%)** — the run stands. Per curve, **8 of 48 trip the 10% rule** and are not used for classification: logr_slow
(2.9, 0); logLam, logGam, logr_fast, logr_slow, beta_hi, sym_W (2.9, 0.10); beta_hi (5.5, 0.10). Five of the eight are the
(2.9, 0.10) dataset, whose full fit also stopped 1.87 nats short of the best profile point — see the ⚠ finding below.

**Results, by the pre-registered rule** (95% width = extent of $P\ge-1.92$, sampled units; ⚠ for $\Lambda_T$ the width is
below the grid spacing 0.15, so it is a coarse interpolation):
- **$\Lambda_T$: pinned.** 95% width 0.18 log units at $\Lambda_T$=2.9 ($\bar H$=0), 0.078 / 0.071 at 5.5 ($\bar H$=0 / 0.10). Width ÷ prior SD
  (0.5) = 0.37 / 0.16 / 0.14 ⇒ rule: "report sensitivity" at 2.9, "negligible" at 5.5. ⚠ The rule compares a 95% width
  (≈ 4 likelihood SDs) with one prior SD, so it is ~4× conservative: the Gaussian shrinkage weight
  $w=\sigma_L^2/(\sigma_L^2+s^2)$ is 0.9% / 0.15% / 0.12%. ⚠ **At $\Lambda_T$=5.5 the maximum sits 0.08 log units (8%) above
  the truth** (1.69 vs 1.61, centred coordinates), outside the ±0.04 profile half-width in both silencing settings — a bias
  of maximisation over 481 nuisance parameters (Neyman–Scott), or one dataset; the toy's posterior will say which.
- **$\Gamma_T$, no silencing ($\bar H$=0): left shelf, both $\Lambda_T$.** The data exclude $\Gamma_T$ above **0.021 ($\bar H$ 2.1%)** at
  $\Lambda_T$=2.9 and **0.0048 ($\bar H$ 0.47%)** at 5.5 (−1.92 crossing); the drop is < 0.5 nats below 0.0056 / 0.0012 and
  ~0 at the grid floor (1e-5). The proposed prior $\mathcal N(\log0.06,1)$ puts **14.8% / 0.6%** of its mass below those
  edges — at 5.5 the prior and the data barely overlap, so the posterior would sit against the data's wall, placed by the
  conflict. ⇒ §G.4.43's stylised case, seen.
- **$\Gamma_T$, $\bar H$=0.10: pinned.** (5.5, 0.10): 95% width 0.70 log units (factor ×/÷1.42), width ÷ prior SD 0.70 ⇒ rule:
  "report sensitivity"; shrinkage weight ≈ 3%. Maximum at $\Gamma_T$=0.081 vs truth 0.105, truth inside. (2.9, 0.10) flagged.
- **Tape speeds $r_z$: pinned** for every read tape (widths 0.14–0.47 log units; slowest tape widest). No right shelf: at
  these $\Lambda_T$ no tape is full in every cell.
- **Cell offsets $\alpha_c$: pinned but weak** — widths 1.7–2.5 logit units (30 entries per cell), $\sigma_L\approx0.5$ against the
  true spread $s_\alpha$=0.7 ⇒ a hierarchical prior would shrink each cell ~1/3 of the way to the mean. "Many weak", as derived.
- **Tape offsets $\beta_z$: pinned**, widths 0.66–1.7 logit units (210 entries per tape).
- **Symmetries, exact**: $\alpha+c/\beta-c$ max $|P|$ ≤ 7e-6 (3 datasets), 1.6e-4 (2.9, 0.10); $\Lambda_T$ × mean $r$ ≤ 3e-8 (3),
  1.4e-3 (2.9, 0.10). **Rate shape $W$ vs node times: exact at $\bar H$=0** (max $|P|$ 4.6e-7 / 1.0e-4) — the 12-tip probe of
  §G.4.42 at full scale. **At $\bar H$=0.10 broken, weakly:** at (5.5, 0.10) the whole ±3 log-ratio range (20-fold early/late
  rate) costs at most 4.3 nats and the 95% set spans roughly −1.8 to +1.8 (factor ~6 either way); ⚠ that curve is jagged
  (optimiser), so read the size, not the shape. ⇒ silencing timing carries only a few nats about the rate shape.
- **Node heights (slices, others at truth): no shelves.** 95% slice sets cover 29–95% of each node's window (between its
  children and its parent). ⚠ **My §G.4.44 prediction "late nodes near-flat once tapes are full" was not seen here**: the
  late 2-tip node is *better* constrained at $\Lambda_T$=5.5 (29–34% of its 0.24-wide window) than at 2.9 (56–59%); at 5.5
  only about half of tapes saturate, so more edits simply mean more information. Slices understate uncertainty.

⚠⚠ **Finding not in §G.4.44: a never-read tape re-opens the $\Lambda_T$ × $r$ symmetry.** In (2.9, 0.10) tape 15 was silenced on
the founder's stem — **0 reads in 210 cells**. Its $r_z$ and $\beta_z$ are then completely free (its $\beta$ profile is flat to
2e-7), and under the "mean log r = 0" constraint its $r_z$ absorbs the overall level: the $\Lambda_T$ profile is **flat over
$\Lambda_T$ ≈ 1.2–3.5** (log 0.19–1.24). Verified by re-fitting at three points: tape 15's log speed went −13.6 / 0.2 / 8.9
while log $\Lambda_T$ + mean log speed of the other 29 tapes stayed 0.82 / 0.94 / 0.94. This also explains the wide
"trade" widths of the other $r_z$ there and plausibly the optimiser trouble. ⇒ a constraint on the mean is not enough:
the **hierarchical prior on $\log r_z$ is required**, because it holds an unread tape's speed (and so $\Lambda_T$). ⚠ **Park
relevance:** the "clone-wide layer" (7–33% of missing entries, §0) is exactly such tapes, so per-clone fits will carry
several; each needs its speed and dropout held by priors shared across tapes/clones.

## Session 26 (2026-10-12 → 10-20) — sampler design; HMC deep dive (Betancourt §1–§6, complete); teaching figures; implementation handoff

No scientific run. HMC deep dive under way (Betancourt 2017, `refs/hmc.pdf`, his notation); records in
`notes/sciphy_notes.md` §G.4 (sampler roles; HMC-within-Gibbs §G.4.9; reporting §G.4.10; Betancourt
§1–§3.1 §G.4.11–G.4.16). **Scaling probe** (`src/11_probe_rwm_hmc_scaling.py`, Gaussian targets, seconds):
random-walk Metropolis ≈2.5×D evaluations per independent draw vs HMC 3–18 gradients for D = 10–1,000
(≈117× fewer at D=400, ≈50× wall-clock at our gradient/likelihood cost ratio); along an SD ratio k, RWM ∝ k²,
HMC ∝ k. *Reading rule: evaluations per independent draw — fewer is better; the ratio is the speed-up on an
ideal target, not against BEAST's one-node operators.*
**Phase-plane figure** (`src/16_fig_phase_plane.py`, `figures/fig_hmc_phase_plane.png`, 2026-10-19) — Hamilton's
equations as walking the contours of $H$: Gaussian circles with rotated-gradient arrows, the kick/drift
staircase, a lopsided ($\log$-Exp) posterior's egg-shaped contours, the projected $q$ trace across momentum
redraws, and the kept draws against the target (mean −0.572 vs −0.577). *Reading rule: arrows tangent to
contours = density kept; the squares in panel d are the samples.*
**Why-posterior figure** (`src/17_fig_why_posterior.py`, `figures/fig_hmc_why_posterior.png`) — one orbit's U-shaped
dwell, the Rayleigh spread of orbit sizes, the stacked U's summing to the bell, head-count × dwell time (the
fraction of orbits reaching $q$ is $e^{-q^2/2}$; average dwell among them constant at 0.399), and one kept
endpoint per trajectory matching the target. *Reading rule: c — layers sum to the black curve; d — the flat
lower line means the posterior's shape is all head-count.*
**Swing figure** (`src/18_fig_swings.py`, `figures/fig_hmc_swings.png`) — swing size = pull-back + push; the push is
the same N(0,1) wherever the chain sits (SD 0.999 near vs far) while swing size differs (median 0.73 vs 2.08);
chains from $q_0=4$ fall in within one or two transitions; 100-D Gaussian at equal cost (3,000 evaluations):
lag-1 correlation 0.993 random walk vs 0.295 HMC. *Reading rule: d — the flatter, faster-crossing trace
explores more per unit cost.*
**Mass-matrix figure** (`src/19_fig_mass_matrix.py`, `figures/fig_hmc_mass_matrix.png`) — same-cost trajectories under
$M=I$ / diagonal / dense on an elongated valley and a tilted ridge, the rescaled/whitened views, warm-up
windows learning $M$ (step size 0.23 → 0.85) and the adapted widths read back off $M$ (within ≈10%).
*Reading rule: rows 1–2 — longer travel along the valley for the same cost = better $M$; h — blue bars
matching grey = $M$ has learned the posterior's widths.* ⚠ A fixed trajectory length with a learned $M$
returned to its start (sampling SD 1.91 vs 6) until jittered — see notes §G.4.27.
**Leapfrog figure** (`src/20_fig_leapfrog.py`, `figures/fig_hmc_leapfrog.png`) — one annotated leapfrog step showing
where $\epsilon$ enters (½ε per kick, ε per drift), the same time at two step sizes, Euler spiral vs leapfrog loop
(energy 0.5→114 vs a bounded band), the stability limit ($\epsilon\omega<2$) and a divergence when stiffness
changes. *Reading rule: c/d — staying on the dashed contour / near 0.5 = accurate; e/f — a curve that
shoots up = a divergence.*
**NUTS-selection figure** (`src/21_fig_nuts_selection.py`, `figures/fig_hmc_nuts_selection.png`) — pick probabilities ∝ $e^{-H}$
on one trajectory; the crowd test (one transition from an exactly-correct crowd, ε = 1.2: SD 1.002 with
$e^{-H}$ weights, 1.131 uniform, 1.209 endpoint uncorrected; truth 1); correlation of successive samples vs
trajectory length (endpoint rule ±1 at half/full swings; whole-trajectory pick ≈0 beyond ¾ swing). *Reading
rule: b — only the curve that matches black is a valid rule; c — closer to 0 is better.* ⚠ A fourth panel
("fraction of transitions that stay put") was dropped: it contradicted my claim that re-picking the start is
rare (notes §G.4.32).
**Shadow-landscape figure** (`src/22_fig_shadow.py`, `figures/fig_hmc_shadow.png`) — leapfrog (ε = 0.9) lies exactly on the
swing of a wider, shallower valley (shadow energy conserved to 1.7×10⁻¹⁵; turning point 1.442 → 1.498); the $e^{-H}$
weight equals true ÷ shadow density at each position; uniform pick SD 1.117 (shadow 1.120) vs $e^{-H}$ pick 0.996.
*Reading rule: c — every point on the curve means the weight depends only on position; d — only the blue histogram
matches the true posterior.*
**Probes recorded in the notes, not as figures (all scratch, seconds):** §4.1 E-BFMI ≈1.0 Gaussian vs 0.72 / 0.51
Student-t (§G.4.26); §5.1 Euler drift 0.5 → 114 vs leapfrog error ∝ ε², stability limit εω < 2 (§G.4.29); §5.2
uncorrected bias SD 1.248 → 1.008 corrected, ΔH ∝ √D (§G.4.30); §5.3 efficiency peaks at acceptance ≈0.65–0.85
(§G.4.35); §6 HMC on the funnel: 3 divergences in 6,000 with P(v<−3) 0.066 vs 0.159, non-centred 0 and 0.152
(§G.4.36). **Implementation handoff: CLAUDE.md §8.**
**Teaching figures** (Justin's request; `src/07_fig_coordinates.py`, seconds, login node):
`figures/fig_coord_A_exp1.png` — $\lambda\sim$Exp(1) summarised in $\lambda$ and $\log\lambda$;
`figures/fig_coord_B_node.png` — an **illustrative** late node, $h\sim$Beta(1.5, 6), not fitted,
summarised in calendar / ratio-coordinate / recorder time. *Reading rule (both): where the coloured
marks coincide the summary is a property of the posterior; where they split, of the coordinates.*
Mode, HPD and "average the coordinate then convert" split; median, equal-tailed interval and the mean
of the reported quantity coincide. Fig B: MAP date 36.0 / 40.9 / 42.6 across the three rulers vs a
ruler-free median of 37.2. Grid values cross-checked by 2×10⁶-draw Monte Carlo. ⚠ The palette
validator could not run (cluster Node v10 too old); colours are the reference palette's slots 1–3,
documented as passing all-pairs.
**Teaching figures for Betancourt §1.2** (`src/08_fig_density_volume.py`): `figures/fig_volume_1_rings2d.png`
— 2-D Gaussian in rings of width 0.5 SD: density per ring falls, ring area grows, probability per ring
peaks at 0.5–1.5 SD (28% / 28%) while the innermost ring holds 12%; 2×10⁶ draws agree to 3 decimals.
`figures/fig_volume_2_shellsD.png` — density × shell size in $D$ = 1/2/10/100; peak at $\sqrt{D-1}$ =
0/1/3/9.95 SD. *Reading rule: the shaded curve is where draws land; its peak moves away from the mode as
$D$ grows.*
`figures/fig_volume_3_allcoords.png` (`src/09_fig_all_coordinates.py`) — "near the mode means near the centre
in every coordinate at once": $P$(all within ±$c$ SD) $=p_c^D$ against $D$ (below 1% at $D$=12 / 99 / ~1,700
for $c$=1/2/3; our $D$≈200–800 marked), one $D$=400 draw coordinate by coordinate, and its distance
accumulating as $\sqrt k$ to 19.5 SD. *Reading rule: in panel a, a curve near the bottom means
"essentially never".*
`figures/fig_funnel_pathology.png` (`src/10_fig_funnel.py`) — Betancourt §2.3 on Neal's funnel: random-walk
Metropolis at 37% acceptance, 4 chains from exact draws: $P(v<-3)$ estimates 0.05–0.34 against truth 0.159,
split $\hat R$ 1.08 / 1.16; non-centred, same sampler and step: 0.14–0.16, $\hat R$ 1.00. *Reading rule: a healthy
run converges onto the dashed truth with all chains together.*

**Validation figures for the PI update (2026-10-13; Justin approved fig 1 of a proposed set of four).**
`figures/fig_val1_sciphy.png` (`src/12_fig_val_sciphy.py`, replots `results/validate_sciphy.json`, nothing
recomputed). Revised to one panel at Justin's request: total log-likelihood per dataset, SciPhy vs ours, 50
datasets, V6a coding only (blanks as observed blanks), on the identity line; annotated with the worst per-tape
relative difference, 1.4e-15 over 1,500 tapes. *Reading rule: points on the line = same number.* Framing:
SciPhy's likelihood = ours at π = 0, Γ_T = 0, no censoring, λ₀ constant in time, one ξ, blank founder (per-tape
r_z kept — SciPhy has per-tape clocks). The simulated data contain no dropout or silencing.
`figures/fig_val2_exact.png` (`src/13_fig_val_exact.py`, replots `validate_engine.json` + `validate_closeout.json`):
one row per exact check — revised at Justin's request to V1 enumeration, V1 full state space, V2, V3 only (V4, V8a dropped from the figure, still PASS), mark = worst error over the
check (V1/V4 saved only their worst, so all rows show the worst), against each row's pre-fixed tolerance and the
float64 rounding band. Worst 1.3e-15 to 1.8e-14; margin to tolerance 90× (V4) to 7.5×10⁶× (V8a). V1/V2 at random
parameters with every layer on; V3 dropout + censoring in 90/90 clones, silencing 67, time-varying rate/comp 22.

`figures/fig_val4_gradients.png` (`src/15_fig_val_gradients.py`; approved "you can make this figure"): (a) all 360
V5 relative errors by quantity vs the 1e-5 line — 359 at ≤2.5e-7, the floor ~1e-8 set by the h = 1e-5 reference itself;
(b) the outlier's step ladder, **re-run** by `src/14_probe_grad_ladder.py` (job 19801344, seconds) → `results/v5_ladder.json`.
The probe reproduces the recorded autodiff (2679.07139773103) and h = 1e-5 value (2679.7352913490613) exactly; central-difference
error vs autodiff 2.5e-2 / 2.5e-4 / 2.5e-6 / 2.3e-8 / 5.2e-8 at h = 1e-4 … 1e-8 (h = 1e-3 undefined: evaluates Γ_T < 0);
the rise at 1e-8 is roundoff. ⚠ Minor: Session 22's "2.6e-2 at h 1e-4" divided by |autodiff|; V5's definition divides by
max(|fd|, 1), giving 2.5e-2. Same diagnosis, no conclusion moves. V5′ (formal ladder over all entries) still open.

## Session 25 (2026-10-12) — validation closeout: V8 and V6 PASS; V5′ re-proposed before running

Approved by Justin 2026-10-12 ("go ahead with the engine validation"). Proposal as approved: V5′
(gradients against a Richardson-extrapolated finite difference at a fixed step $h=10^{-4}\max(|\theta|,1)$,
one-sided at a boundary, tolerance $10^{-5}$ unchanged), V8a (new hard check), V8⁺ (2,000 fresh trees at
the failing cell + 4 neighbours), V6 (SciPhy's Java likelihood, base model). `03_validate_engine.py` is
untouched as the record of the 2026-10-06 run. New: `src/05_validate_closeout.py` (V8a, V8⁺),
`src/06_validate_sciphy.py` + `src/06_sciphy_harness/V6Harness.java` (V6). Results
`results/validate_closeout.json`, `results/validate_sciphy.json`.

**Reading rule (pre-fixed).** Hard checks: worst error below tolerance. Statistical: $z$ = mean/se across
trees, no effect = 0; $|z|\le3$ PASS, 3–5 marginal, $>5$ defect (a real 20-tree deficit would return near
$z\approx-30$ at 2,000 trees).

| check | compared against | configs | worst | tol | verdict |
|---|---|---|---|---|---|
| V8 regression | the V8 statistic recomputed on the library trees of the failing cell vs the recorded $z$ | 10 deciles | 0.0 | 1e-9 | reproduces −3.00 / −3.03 exactly |
| V8a | engine's prior density on one branching height, integrated $0\to x$, vs the simulator's CDF `bds_G` | 360 (18 cells × 20 $x$) | 1.3e-15 | 1e-8 | **PASS** |
| V8⁺ | fresh trees (2,000/cell, seed 61012026, disjoint from the library): decile occupancy + root PIT, $|z|$ | 55 (5 cells × 11) | \|z\| 2.55 | 3.0 | **PASS** |
| V6a | engine vs SciPhy's `SciPhyTreeLikelihood`, per-tape ℓ, blank tape coded as an observed blank | 1,500 (50 trees × 30 tapes) | 1.4e-15 | 1e-8 | **PASS** |
| V6b | the same, blank tape coded MISSING (Park's coding; exercises the all-missing-subtree path) | 1,500 | 1.4e-15 | 1e-8 | **PASS** |
| V6 teeth | SciPhy given every clock rate × (1 + 10⁻⁴) | 30 | 1.6e-5 | must exceed 1e-8 | detected, 1,600× tol |

**V8⁺ in words.** At the cell that tripped (64 cells, ρ = 0.25, turnover δ/b = 0.3) the two low deciles
are **+0.53 and +0.35** at 2,000 trees, against −3.00 / −3.03 at 20. Worst |z| over the 55 statistics is
2.55 (n = 25, decile 9), about the expected maximum of 55 chance draws; every decile holds 0.1 ± 0.0035
of the branchings. ⇒ the 2026-10-06 trip was chance.
⚠⚠ **And the 2026-10-06 rule was miscalibrated — a defect in my check design, third time in this
project.** With 20 trees per cell, $z$ is $t_{19}$, not normal: $P(|t_{19}|>3)=0.0074$, so **1.46 trips
were expected by chance over 198 cells, not the 0.53 the rule assumed**. The observed SD of $z$ over all
198 cells, 1.058, matches $t_{19}$'s 1.057. Same lesson as sessions 18 (check E) and 21 (rung-2 smoke):
*a t-statistic over ~20 trees needs a t threshold, or far more trees.*

**V6 in words.** Our engine reproduces SciPhy's own code (azwaans/SciPhy commit `2a49194`, source
unmodified, compiled against BEAST 2.7.7; one `SciPhyTreeLikelihood` per tape) to $1.4\times10^{-15}$ —
float rounding — with dropout, censoring and silencing switched off. Coverage: library trees $n$ = 25/64/210
× 3 ρ × 2 turnovers, $\Lambda_T$ ∈ {1, 2.5, 4, 5.5, 8} edits/tape, $k$=30, $M$=114, Park $\xi^L$; full tapes
0–79% of entries (the saturation tail), blank tapes 0–47% (in V6b these all enter as missing). ⇒ **our
likelihood contains SciPhy's as an exact special case.** This is the only check written by someone else;
it rules out a misconception shared by engine and simulator *for the base model*. The emission and
silencing layers still rest on first-principles enumeration (V1/V2). Infrastructure (not committed):
BEAST 2.7.7 and the compiled classes under `/data1/choij10/justin/tools/`.

**⚠ V5′ was NOT run — the approved step size was wrong, found by a probe before writing it.** The
2026-10-06 diagnosis implies the failing entry ($\partial J/\partial\Gamma_T$ at $\Gamma_T=0$, tree 16,
autodiff 2,679.0714) behaves like $\log(a+b\Gamma_T)$ with $b/a\approx2.7\times10^3$, i.e. it curves on
a scale $\approx3.7\times10^{-4}$ in $\Gamma_T$ — comparable to the proposed $h=10^{-4}$. Probe (one-sided
Richardson, relative error vs autodiff): **2.6e-3 at h = 1e-4** (would FAIL), 4.7e-6 at 1e-5, 4.6e-9 at
1e-6, 3.9e-11 at 1e-7 — converging on autodiff at the $O(h^3)$ rate. ⇒ the engine gradient is correct
(again); my proposed reference would have manufactured a failure. A fixed smaller step is not safe either:
roundoff grows as $\epsilon|J|/h$ and $|J|$ reaches $10^4$ nats on the larger trees. Re-proposed to Justin
as a step ladder selected by agreement between adjacent steps (never by agreement with autodiff).

## Session 22 (2026-10-06) — engine built; validation FAILED BY RULE on two check-set issues

Approved by Justin 2026-10-06 (CLAUDE.md, PROPOSAL parts 1–2, "proceed with building using all proposed
decisions"). Write-up: `writeup/likelihood_engine.tex` (10 pp). Code: `src/01_engine_ref.py` (NumPy
reference twin + full-state-space and literal-enumeration references), `src/02_engine.py` (JAX
engine, float64), `src/03_validate_engine.py`, `src/04_time_engine.py`. Environment
`/data1/choij10/justin/envs/pando-jax` (python 3.12, jax 0.11.2 with CUDA 12, numpy 2.5.3, scipy
1.18.1), built **from conda-forge only** — the first attempt was pulling from Anaconda's commercial
`repo.anaconda.com` channel (inherited from the user's conda config) and was stopped. `scripts/submit.sh`
gained optional `--py` and `--gres` flags (default behaviour unchanged).

**Full validation (seed 6102026, job 17612197, 6 min, 2.5 GB). Pre-fixed rule: hard checks below
tolerance; statistical worst |z| ≤ 3. Verdict: FAIL — V5 over tolerance; V8 two trips.**

| check | compared against | configs | worst | tol | verdict |
|---|---|---|---|---|---|
| V1 | twin vs dense full state space (41 states, no slot logic) | 340 | 3.7e-15 | 1e-10 | PASS |
| V1 | twin vs literal enumeration of every hidden history | 144 | 5.8e-15 | 1e-10 | PASS |
| V2 | sum of L over every possible set of reads = 1 | 30 | 1.8e-14 | 1e-10 | PASS |
| V3 | JAX vs twin, per-tape ℓ, simulator data on library trees n 25–210 | 2,700 | 1.9e-15 | 1e-10 | PASS |
| V4 | closed-form kernel vs matrix exponential | 1,000 | 1.1e-14 | 1e-12 | PASS |
| V5 | autodiff vs central finite differences (step 1e-5) | 360 | **2.5e-4** | 1e-5 | **FAIL** |
| V7 | mean score at the truth (12 cells: 2 settings × 6 scores) | 12 | \|z\| 1.96 | 3.0 | PASS |
| V8 | tree prior vs library branching heights (18 cells × 11) | 198 | \|z\| **3.03** | 3.0 | **2 trips** |

**⚠ V5 — a defect in my CHECK, not the engine (diagnosed, job 17615735).** One comparison of 360
failed: d(Σℓ)/dΓ_T on a tree with the "no silencing" setting, i.e. at Γ_T = 0, where the gradient is
large (2,679.07) and strongly curved. All other 359 agree to ≤ 2.5e-7. Shrinking the finite-difference
step: central-difference error 2.6e-2 (h 1e-4) → 2.5e-4 (1e-5) → 2.5e-6 (1e-6) → 2.3e-8 (1e-7) —
falling 100× per 10× step, the signature of step-size (truncation) error in the reference; it converges
to the autodiff value. (At h 1e-3 the difference is undefined: it evaluates Γ_T < 0.) ⇒ the gradient
is correct; the check's fixed step was too coarse at a boundary point of high curvature. **Not patched —
an amended V5 is proposed to Justin.**

**⚠ V8 — two adjacent deciles in ONE library cell (n = 64, ρ = 0.25, θ = 0.3): z −3.00 and −3.03**
— fewer branchings in the lowest two deciles of the prior's CDF (i.e. near harvest) than the iid
conditioned density predicts. Same cell, same numbers as the quick run, because V8 reads the FIXED
library trees (20 per cell): the "re-run at a new seed" rule cannot apply. No global bias (198 cells:
mean z ≈ −0.1, SD ≈ 1.1). Within a cell the deciles share trees and sum to zero, so the two trips are
closer to one deviation than two. Unresolved: chance in 20 trees, or a real mismatch between the prior
formula and the library's conditioning. **Proposed follow-up: fresh trees for that cell.**

**Timing (descriptive, k = 30 tapes; median of 5; float64).**

| cells n | likelihood, CPU 1 core | gradient, CPU | likelihood, A100 | gradient, A100 |
|---|---|---|---|---|
| 25 | 0.006 s | 0.008 s | 0.025 s | 0.034 s |
| 210 | 0.039 s | 0.094 s | 0.19 s | 0.25 s |
| 1,976 | 0.33 s | 2.1 s | 1.7 s | 2.2 s |
| 11,081 | 2.0 s | **121 s** | 9.5 s | 12.9 s |

Compile 5–8 s (130 s CPU / 38 s GPU at n = 11,081, gradient included). ⚠ **The forward likelihood
scales linearly (CPU), but the CPU gradient is super-linear at large n** (2.1 s → 121 s for 5.6× more
cells, ≈ n^2.3): reverse-mode through the per-node `lax.scan` saves the whole per-node array at every
step. The GPU is slower than one CPU core on the forward pass at every size (thousands of small
sequential steps). Both point to the same fix — process nodes **level by level** (sequential steps =
tree depth, not node count) — an implementation change that would need V3/V5 re-run. Not done.

**Not yet done:** V6 (SciPhy's Java likelihood cross-check; separate setup: BEAST 2.7 + SciPhy package
+ the `java` module).
