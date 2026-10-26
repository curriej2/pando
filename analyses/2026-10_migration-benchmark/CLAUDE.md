# Analysis: migration-count benchmark (Park's parsimony vs our posterior)

**Design and approvals:** `../2026-10_likelihood-engine/CLAUDE.md` §12 (proposal), §13 (per-tape clock → B2), and the
decisions recorded there on 2026-10-23. This file is the run record.

**⭐ CURRENT STATE (2026-10-24 09:30).** Park side complete: grid (Table A), near-optimal arm (28 clones × 21 trees), dating
(280 clones, README). Ours: 144 chains running (counting `2253508` 96, dating `2253795` 48; v1; 46 h cap ⇒ **all end ≈ 22:50
Sun 2026-10-25**). Measured at k = 166 on the first 24 past warm-up: warm-up 5.3–8.3 h, **11.8 s/iteration** (10.6–19.3) ⇒
7,300–12,000 post-warm-up iterations projected (stop line 2,000 — clear); 0 divergences; parsimony-start chains already inside the
truth-start chains' RF range. Owed before results land: the counting / near-optimal report script (design §12).

**⭐ STATE (2026-10-26).** All chains ended: 136 of 144 returned draws (S1041/S1401 never left warm-up). First read (README
"Ours … FIRST READ"): ASDSF passes in every n = 196/210 configuration, fails in all four n = 259 grafted clones; ⚠ S1341 (unconverged)
puts P(k=3) = 1.00 vs $m^F$ = 2, undiagnosed. **Presentation showcase built** (`src/09_showcase.py`, README "Showcase"): A1–A3
(S0603), B (S0363/S0403), C (ρ bracket), D (S0363). ⚠⚠ Two findings from it: S0603's P(3) = 0.68 is a uniform split over three
orderings (no information), and a 10× ρ error moves the liver-ancestor date outside its own 95% interval in all four arms.
Owed: formal §12 Table B + near-optimal report, `07` on ours, S1341 diagnosis (proposal), a decision on rerunning the grafted
clones (warm-up cost; engine CLAUDE.md §13), a Park version of the showcase on request.
**Showcase built 2026-10-26 (README "Showcase", "Dating views"):** A1–A5, A4b, B, C, D, D2 calibration. Parked by Justin: the
explanation of date widths (re-propose with realistic simulations: free clock shape, sampled ρ). Still awaiting Justin's go:
the A4 "edit not shared" counterfactual (settles the A3 intermediate attribution; the branch-length check suggests the edit DOES
lift that split, i.e. my earlier "correction" is likely wrong); the low-split decomposition (suggested dropping).

**State (2026-10-23).**
- Step 1 ✅ Park's repo cloned to `/data1/choij10/justin/tools/lung-xenograft-lineage` (@01b7629, unmodified); env
  `/data1/choij10/justin/envs/park-cass` (py 3.11, their pinned numpy/pandas/scipy/dendropy/networkx/PyYAML/matplotlib +
  numba, ete3; Cassiopeia and pysam omitted — not used by 7b–7g); R 4.3.0 + `ape` 5.8.1 in `/data1/choij10/justin/envs/R-park-lib`.
  `config.yaml` (in their repo) points `out` at `park_out/`. Pilot on 5 clones: runs end to end with **no code changes**,
  18–158 s/clone; selected seeding count = truth in 5/5 (sanity check only).
- Step 2 ✅ `src/01_simulate.py`: B2 clock (library trees × 42/45 ⇒ founder day 3, the root edge carries days 0–3), clocks i/ii
  share every random number, generators (a) paint / (b) graft, Fitch truth $m^F$ (lung root), Park export.
  **⚠ Infeasible cells dropped (Justin, 2026-10-23):** neutral painting cannot place a late (day 31–40) liver clade of ≥ 5 cells
  at $\rho$=0.002 — branches alive then with ≥ 5 sampled tips, median per tree: 0.0 at $\rho$ 0.002, 0.3 at 0.01, 1.3 at 0.02,
  3.6 at 0.05, 6.6 at 0.1. The 240 (a)-$\rho$0.002 clones with any late migration are dropped ⇒ **1,200 clones**. ⚑ Reading:
  under neutral growth and sparse capture a late metastasis has almost no sampled descendants, so Park-like *large late* liver
  clades need generator (b). **$n_L$ = 63** (not 60: no 60-tip library trees at $\rho_L$=0.0005). 18 of 1,200 clones have
  $m^F<m$ (sister liver clades). **Our 24** (clock ii): (a) E/EE/EEE at $\rho$ 0.002 and L/EL/LL/ELL/LLL at $\rho$ 0.1, reps 0–1
  (late patterns moved to 0.1 because they are infeasible at 0.002 — my adjustment, flagged); (b) $n_L$ 63, both $\rho_L$,
  L/EL/LL/ELL, rep 0. Check clones: mean edited depth 4.8 (Park mice 4.83–5.04), missing 37%.
- Step 3 ✅ (see below) Park grid: array `2198359` (100 tasks over the manifest). Near-optimal arm (`src/03_near_optimal.py`): 20 starts per
  paired clone (10 seeds of `7d`; 10 NJ starts perturbed by 30 random rooted NNIs), each through 7b→7g; array `2199021`.
- Step 4: launch delegated to me under Justin's rule (engine CLAUDE.md, 2026-10-23): T-C1 v2 PASS ✅ (worst |z| 2.70/438,
  0 divergences) + parsimony trees present + the ESS(RF)/hour choice at the 4 h read; 48 h cap.
- Step 3 ✅ Park grid complete (1,200/1,200, no errors): **96.0% correct**; failure region only (a) $\rho$=0.1 EEE (40–45%), EE and
  EEL (80–85%) — README. Near-optimal arm running. ⚑ Our 24 do not include the failure region except via (a)-0.1 patterns with a
  late migration; whether to swap some in is Justin's call (asked 2026-10-23).
- **Swap (Justin, 2026-10-23):** our 24 lose the six (a)-$\rho$0.002 early-only clones (S0001, S0003, S0081, S0083, S0201, S0203 —
  parsimony 100% correct there) and gain six from the failure region, (a) $\rho$=0.1, clock ii: S0561 EEE ($k_{\rm sel}$ 1 vs
  $m^F$ 3), S0567 EEE (2 vs 3), S0563 EEE (3 vs 3), S0449 EE (1 vs 2), S0441 EE (2 vs 2), S0603 EEL (2 vs 3) — both mis- and
  correctly-counted, to see whether our posterior separates them. ⚠ Chosen on parsimony's outcome: our numbers on these six
  are not representative of the grid. Near-optimal arm for them: array `2203896`.

## PROPOSAL (2026-10-23) — dating the metastatic founder: Park's consensus depth vs our posterior (✅ APPROVED 2026-10-23, run)

**1. Question.** On single-founder clones (the only case Park's estimator is defined for), how far from the truth, in days, are
Park's dating and our posterior, and do their intervals contain the truth at the stated rate? ⇒ whether our pipeline adds value on
the paper's headline dates, where counting gave it little room.
**2. Design.** *Truth* per clone: the true seeding day $d_m$ (the simulated migration time) and the true liver MRCA day $d_{\rm MRCA}$
(the sampled liver cells' most recent common ancestor) — Park's estimator targets the second and reports it as the first, so both
are scored. *Park:* `Step8b` as published (liver-cell consensus depth per recovered tape, threshold sweep 0.6–0.8, tape bootstrap,
founder anchoring, "late, open upper bound" when near the ceiling), with **the true clock in their functional form**: per clone,
$A,\tau$ fitted by least squares to the true expected depth per edited tape, $E^{\rm true}(d)=\mathrm{mean}_z\,\mathbb E[\min(X,6)\mid X\ge1]$,
$X\sim\mathrm{Pois}(r_z\Lambda_TW(d))$, at their calibration days 10/17/24/31/38/45 (their code unchanged; only `clock_params.json`
is ours). *Ours:* per posterior draw, the time of the MRCA of the liver cells (topology and heights both sampled), and the
seeding interval = that node's parent-to-node branch; rate shape fixed at truth — an oracle clock on both sides.
*Clones.* Park: every $m^F$=1 clone of the grid (286; both clocks). Ours: 8 clones, clock ii — the 4 single-founder clones already
in our 24 (all late: (a)-$\rho$0.1 L reps 0–1; (b) $n_L$ 63 L, both $\rho_L$) **+ 4 early ones** ((a)-$\rho$0.1 E reps 0–1; (b) $n_L$ 63 E,
both $\rho_L$) = 16 more chains. Bonus, no comparison: our per-clade dates in the multi-seeding clones.
*Metrics.* Error = estimate − truth (days; point estimate = Park's reported day, our posterior median); median error (bias),
median |error|; coverage of the 95% interval (Park's bootstrap+threshold interval; our equal-tailed posterior interval);
median interval width (days); for Park, share reported as "late, open" and whether $d_m$ lies inside $[\text{lower},45]$.
**3. Could be wrong.** Defeated: clock error (both given the true clock — ours exactly, Park's in its own form, so a form misfit
is part of their method and is reported as $\max|A(1-e^{-d/\tau})-E^{\rm true}|$); topology error (ours marginalises it; Park's is
topology-free by design). **Not defeated:** the real in-vivo clock is unknown and is probably the dominant error on real data
(a separate sensitivity study); 8 clones for ours ⇒ coverage is coarse (±~30 points) — bias and |error| are the readable numbers;
the simulator is our model under (a). **Stop** if `Step8b` needs code changes beyond `clock_params.json` and inputs (fidelity).
**4. Output (mock).** Reading rule: bias 0 days = unbiased; |error| smaller is better; coverage ≈ 95% = honest intervals
(well below = over-confident).
`method | clones | timing | bias vs d_MRCA (days) | bias vs d_m | median |error| vs d_m | 95% coverage of d_m | median width | open-bound %`
e.g. `Park | 143 | late | +1.8 | +4.9 | 5.2 | 61% | 6.0 | 22%` · `ours | 4 | late | +0.3 | +2.1 | 2.4 | 4/4 | 9.5 | —`.
Figure: estimate against truth (days) per clone, both methods, with intervals; Park's grid-wide bias by pattern, generator, clock.
**Cost.** `Step8b` on 286 clones: minutes. Ours: 16 more chains at the step-4 settings (48 h cap). Per-clone clock fits: seconds.
- **Dating APPROVED (Justin, 2026-10-23) with the misspecified-prior bracket:** ours = oracle tree prior (r, c fixed at the library
  values) + $\rho$×10 and $\rho$×0.1 (c scaled, r unchanged; chains 0 and 2 each), on 8 single-founder clones (clock ii): early
  S0361, S0363 ((a) ρ0.1 E), S0901, S1261 ((b) n_L 63 E); late S0401, S0403, S0921, S1281 (already in our 24). S0443 (EE whose
  two clades are sisters, $m^F$=1) excluded: its seeding day is ambiguous. ⚠ Report dating only as the bracket, never the oracle
  alone (Park's estimator has no tree prior). T2 (sampled r, c) to be built separately.
  Park side (`src/06_park_dating.py`): `Step8b` unchanged on all 280 single-founder E/L clones, true clock in Park's form per clone
  (config input: `params.dated_clones` per worker + `clock_params.json`); 10 workers with their own repo copy and clock dir.
  Smoke: S0000 (E) Park 18.0 d [14.9, 22.7] vs true seeding 12.2 d / liver MRCA 18.3 d — it measures the MRCA, as expected.
  ⚠ Park's functional form misfits the true B2 clock by up to ~0.75 edits/tape (days 1–45; the 10–45 range recorded separately).
- **⚠ Fixed before launch (2026-10-23):** `34_topology.Gibbs.warmup` closed over the tree's Data, so XLA constant-folded the
  (nn, k, N) arrays; at k = 166 compilation stalled (32 min for a 30-step smoke). Now compiled with Data as a traced argument.
- **⚠ k = 166 smoke (2026-10-23/24).** Job `2206385` (30-step warm-up) TIMED OUT at 1.5 h with no output, after the compile fix.
  Stage probe (`2228494`, S0401, n = 210): logdensity compiles in 3 s, 0.114 s/eval; gradient compiles in 7 s, **0.338 s/eval**
  (3.6× k = 30's 0.094); warm-up 3 steps 15 s (step size 0.70), **10 steps 1,101 s (step size 0.012)** — so the stall was long
  NUTS trajectories while dual averaging is young, not compilation. Peak RSS 3.3 G. k = 30 chains adapted to step size 0.15 in
  ~4,000 s / 1,000 steps (≈ 4 s/step) and sample at 3.2 s/iteration. ⇒ projection (NOT measured): k = 166 adapts to ≈ 0.06
  (posterior ≈ √(166/30) tighter), ≈ 100 gradients ≈ 35 s/step, warm-up ≈ 10 h, ≈ 3,500 iterations in the 46 h cap vs burn-in
  780–1,120 at k = 30. **Launch check:** at the first checkpoints, if measured cost projects < 2,000 post-warm-up iterations in
  46 h, stop and ask Justin.
- **⚠ Park dating — open-bound flag was 100% everywhere (found 2026-10-24).** `Step8b` sets `open_upper` if its clock-bootstrap
  upper end is non-finite; we supply the exact clock and no `clock_bootstrap.csv`, so `clock_hi` = NaN and every clone was flagged.
  The reported `seeding_ci` is the tape-bootstrap CI and is unaffected. `07` now recomputes the flag from Park's other limbs
  (depth ≥ A − 0.02, or an unbounded bootstrap / sweep end) using `park_out_w*/work/clock/seeding_days.csv`. Coverage and width
  columns were never affected. ⚑ Also: Step8b floors the clone-founder day at the day-10 transplant in 170/280 clones (our founder
  is day 3) — affects only the founder-anchored variant, not `seeding_day`.
- **Step 4 LAUNCHED 2026-10-24 with sampler v1** (narrow + wide exchange, no re-tuning), under Justin's rule applied at MATCHED
  sampling time (every k = 30 chain truncated to its first 4 h after warm-up; v1 had run ~8 h, so its untruncated second half
  would have been flattered). Median ESS(RF) per sampling-hour / ASDSF (truth+perturbed) / far-start burn-in (iterations) /
  second-half divergences per chain: **v1 22.2 / 0.0153 / 783–1,140 / ≤ 1** · **v2a 24.9 / 0.0161 / 594–1,136 / 7 in one
  perturbed-start chain ⇒ DISQUALIFIED** (limit 1) · **v2b 16.4 / 0.0193 / 585–1,078 / 0** (the 1,000-step re-tuning costs
  ~1.2 h at k = 30, which the rate pays for). Highest qualifying rate = v1. ⚠ 6 chains per version, so the 22 vs 25 vs 16 spread
  is not a precise ranking; v2a's slide moved far starts in faster (median far burn-in 776 vs 1,075) but the divergence limit was
  set in advance and is applied as written. Arrays: counting `2253508` (96 tasks), dating `2253795` (48 tasks; the first
  submission `2253509` failed at once — `--wrap` runs `sh`, no process substitution; fixed in `08`). `-p cpu -c 2 --mem 6G`, 48 h.
- **⚠⚠ Cost stop-rule TRIGGERED, caught late (2026-10-25 18:12).** My waiter died when a session ended, so the check I
  promised at the first checkpoints was not applied while it could still act. State at 41 h: 136 of 144 chains past warm-up;
  warm-up 5.3–34.4 h (median 14.9); sampling 10.7–65.5 s/iteration (median 26.5); **18 chains project < 2,000 post-warm-up
  iterations** by the 46 h cap (as low as ~710) — almost all generator (b) $n_L$ 63 clones (n = 259: warm-up median 29.8 h,
  59 s/iteration, vs n = 210: 15.2 h, 24 s) and the ρ×0.1 dating chains (≈ 44–51 s/iteration); **8 chains (S1041, S1401, all
  four each) never finished warm-up** and will produce nothing. ⚠ My earlier projection (≈ 3,500, then 7,300–12,000) was
  biased low by the same error the HPC notes warn about for MaxRSS: it was measured on the first chains to finish warm-up,
  which are the cheapest. Not cancelled: the cap ends every chain ≈ 22:50 tonight, and cancelling would only lose draws.
  Justin asked to decide follow-ups (rerun the slow clones with a longer cap; resume support; or report them as not converged).
