# migration-count benchmark — findings

## Park's published pipeline on 1,200 simulated clones (Table A; `src/05_park_report.py`, 2026-10-23)

Reading rule: Park's automated seeding count $k_{\rm sel}$ (Step7g: walk out from $k_{\min}$ while tape-bootstrap support ≥ 0.95)
against the truth $m^F$ (Fitch count of organ changes on the true tree, lung root). Correct = equal; under-count = fewer seedings
than the truth (the "single founder" false negative when $m^F\ge2$). A cell below 50% correct is a failure region.
Full table `results/park_tableA.tsv` (per clone: `results/park_perclone.tsv`); figure `figures/fig_park_confusion.png`.

- **Overall 96.0% correct**, 3.8% under-counted, 0.2% over-counted. By truth: $m^F$=1 99.3% (286 clones), $m^F$=2 96.8% (406),
  $m^F$=3 93.5% (508). Errors are almost all under-counts (merged seedings).
- **The one failure region: several EARLY migrations under neutral painting at $\rho$=0.1** — EEE 45% / 40% correct (clocks i / ii,
  20 clones each, every error an under-count), EE 85% / 85%, EEL 80% / 80%. Everything else ≥ 80% correct, nearly all 100%.
- ⚠ **My expectation was wrong**: I predicted LATE migrations (little recorder left, especially under clock ii) would be where
  parsimony fails. Late patterns are counted correctly almost everywhere (LLL 95–100%). What fails is several early seedings
  in a densely captured tree — plausibly because few lineages alive at days 12–20 have ≥ 5 sampled descendants (median 4.5 per
  tree at $\rho$=0.1, as low as 1.7), so three early seeders are often close relatives, separated by few edits. That is the
  seeder-separation axis we chose not to sweep, re-entering through the generator. Unverified as the mechanism.
- **Counting is easier than reconstruction.** The parsimony tree's distance to the truth (RF ÷ 2(n−2); 0 = identical) is 0.04–0.12
  under (a) but rises to 0.31–0.43 for late large liver clades under (b) with clock ii, while the count stays correct — the λ
  penalty uses the organ labels, so liver clades are recovered as blocks even when their insides are poorly resolved.
- Clock ii (front-loaded) vs i: counts barely differ; tree accuracy is worse under ii (RF roughly 1.5–2× in (b)).
- ⚠ Favourable to parsimony in ways Park's data are not: no collision screen needed, organ labels exact, one organ pair, no
  ClonalBC multiplicity, the simulator's dropout model. And favourable to us under (a), where the simulator is our model.

## Park's dating (Step8b) on the 280 single-founder clones, given the true clock (`src/06`, `src/07`; 2026-10-24)

Reading rule: error = Park's seeding day − the true seeding day (days; 0 = unbiased); coverage = share of clones whose reported
95% interval (tape bootstrap) contains the true day (95% = honest; well below = over-confident). 10–20 clones per cell ⇒ coverage
good to ±10–20 points. Clock given in Park's form $A(1-e^{-d/\tau})$, fitted to the true B2 clock (misfit 0.11 / 0.28 edits/tape
over days 10–45 for clocks ii / i). Full table `results/dating_park.tsv`.

- **Early migrations (days 12–20):** bias +0.8 to +6.5 d, median |error| 1.3–6.5 d, coverage **30–90%** — over-confident in most
  cells (worst: (b) $\rho_L$ 0.25, $n_L$ 20, clock ii — 30%, +6.5 d). Median interval width 6–12 d.
- **Late migrations (days 31–40):** 90–100% reported "late, open upper bound"; median |error| 4.4–9.0 d; coverage 90–100%, which
  the open bound makes nearly automatic.
- The estimate sits **between** the seeding day and the liver cells' MRCA (bias vs the MRCA 0 to −7 d) — ⚠ corrects my smoke
  reading (one clone) that it measures the MRCA.
- ⚠ Step8b's own open-bound flag was 100% because we supply no clock bootstrap; recomputed from its other limbs. The interval
  itself was never affected. Step8b also floors the clone-founder day at the day-10 transplant in 170/280 clones (our founder is
  day 3); this touches only its founder-anchored variant, not the seeding day scored here.

## Ours (k = 166): finished 2026-10-25/26 — FIRST READ, PRELIMINARY (formal §12 report not yet written)

144 chains (96 counting, 48 dating), sampler v1, launched 2026-10-24 00:51, 46 h cap. **136 finished; the 8 chains of S1041 and
S1401 (generator b, n = 322) never left warm-up and returned no draws** (killed at the 48 h limit) ⇒ counting covers 22 of 24
clones. Probe scripts outside the repo (`/data1/choij10/justin/tmp_probe/bench_first_read.py`); nothing below is a Table B number yet.
- **Convergence (pre-registered rule: ASDSF > 0.05 ⇒ "not converged", not a result).** ASDSF = mean over clades (≥ 0.1 in any
  chain) of the SD of clade frequency across chains; 200 thinned draws per chain, so ~0.01–0.02 is its noise floor. Every
  n = 196/210 configuration passes (0.007–0.025, 34 configurations); **all four n = 259 grafted clones fail** (S0961 0.063,
  S0981 0.101, S1321 0.058, S1341 0.065) — 674–2,424 iterations after ~30 h warm-ups. 0 divergences in every second half.
- **Counting, 18 converged clones.** Park's $k_{\rm sel}=m^F$ in 14/18 (misses S0449, S0561, S0567, S0603, all under-counts with
  early migrations) ⚠ on a set enriched for Park's failure region (the 2026-10-23 swap) — not Park's rate (96.0% on 1,200).
  Our $P(k=m^F)\ge0.94$ in 17/18; S0603 0.68 (see the showcase: that number is an unresolved triplet, not evidence for 3).
- ⚠ **S1341** (b, LL, n = 259; unconverged): our $P(k=3)=1.00$ vs $m^F=2$ (Park correct). Both truth-start chains left $k=2$
  within 3 and 22 iterations and never returned ⇒ the posterior as written prefers three seedings on this clone; candidates are
  tree-prior misspecification under grafting or data. Undiagnosed; a proposal is owed before it is quoted either way.
- **Parameter-level gate (2026-10-26, `src/09_showcase.py check` + a probe over all 22 converged clones):** the dropout
  hyper-level μ fails split R̂ ≤ 1.01 / bulk ESS ≥ 400 in **17 of 22** converged clones (R̂ to 1.036, ESS 83–504) — the toy's
  known slow direction (engine CLAUDE.md §10: moving μ moves all tape offsets together; diagonal metric). The identified mean
  logit passes everywhere. Where the count is genuinely uncertain the count indicator's ESS is short (S0603 362, S0483 208,
  S0523 100): topology moves slowly between near-equivalent arrangements. The liver-MRCA day passes in every arm of S0361,
  S0363, S0401, S0403. Clones passing every quantity: S0363, S0403, S0563, S0901, S1261.

## Showcase for presentations — "what a posterior gives you" (Justin's go 2026-10-26; `src/09_showcase.py`)

Truth shown; Park's estimates deliberately NOT shown (a Park version may follow once these are digested). Examples fixed by rule
before drawing; clones simulated under our model (generator a), tree prior at the simulated values except in C.
**Gate, amended by Justin before any figure was drawn:** R̂ ≤ 1.01 and bulk/tail ESS ≥ 400 on what each figure reports plus the
log posterior; parameter failures recorded as caveats. S0603 kept by Justin's choice as a declared exception (count indicator
ESS 362; P(k) shown with ±2 MCSE). S0361/S0401 swapped for **S0363/S0403** by the original rule (they pass everything). C's ρ×0.1
arms fail the log-posterior ESS (163/275; 2 chains of 687/828 draws) — disclosed in its caption; Justin decides whether C stays.
- **Revised 2026-10-26 after Justin's reading** (he read A1 as one big seeding and A3's "3" as two): the S0603 consensus is
  DROPPED — the unresolved order is a three-way polytomy there, and its by-size layout puts the two liver groups side by side,
  which reads as one seeding (the true tree drawn the same way looks like that too: the separating branch is 4.5 h). The orders
  figure is now **A1** (`fig_show_A1_orders.png`, shown first) with every seeding marked ◆ on its branch, including the 5-cell
  late group nested in the lung group (A3 hid it inside the blue triangle, so its "3" looked like 2). A2 lost its "true number"
  arrow (truth marked under the axis only). **D** `fig_post_densitree_S0363.png` (+ consensus).
- **A2** `fig_show_A2_count.png`: S0603 (EEL, $m^F$ = 3, 210 cells, 149 liver). P(3) = **0.68 ± 0.05**, P(2) = 0.32 ± 0.05
  (±2 MCSE; 9,870 draws, 4 chains). Tree prior alone: median **55** seedings (95%: 49–59), ≤ 4 in 0 of 4,000 draws.
- **A1 (was A3)** `fig_show_A1_orders.png`: three groups — liver A (53 cells), a lung group (35 lung cells + the 5-cell late liver group
  nested inside it), liver B (91). True splits at days 13.43 / 13.62 (**4.5 h apart**); expected new slots filled on that inner
  branch, summed over 166 tapes at the true rates, **3.2** (4.1 uncapped), before dropout. Posterior over the three
  arrangements: **36% (true) / 32% / 33%** — i.e. **uniform within Monte Carlo error.** ⚠⚠ **This changes how A2 reads:** the
  data carry essentially no information on the ORDER of these three lineages; P(3) = 0.68 ≈ 2/3 because two of the three orderings
  imply three seedings. The posterior is right to be unsure, but 0.68 is not "leaning to the truth" — show A2 only with A3.
  The 5-cell group is one clade in 100% of draws. ⚠ First version of A3 drew 100% "other": the lung group was defined without
  the nested liver cells, so it was never a clade — fixed before reporting.
- **A3 — the edits that define a split, as a GENERAL property** (Justin's go 2026-10-26: not tied to seedings; groups relabelled
  1/2/3). `fig_show_A3_evidence.png`, `fig_show_A3_all_splits.png`; `09_showcase.py evidence`. Every internal branch v of the true
  tree poses a three-way question (v's two child groups X, Y; v's sister Z). Group reading $s_z(G)$ = longest common prefix of tape
  z over G's cells — **written** (true tapes, before dropout) or **observed** (reads we have); shared edits supporting pairing
  (X,Y): $S_{XY}=\sum_z(|\mathrm{lcp}(s_X,s_Y)|-|\mathrm{lcp}(s_X,s_Y,s_Z)|)$ over tapes where all three have a reading.
  Posterior from 2,000 thinned draws (4 chains' second halves). Examples fixed by rule before drawing: candidates = branches
  with all three groups ≥ 5 cells and < 20% of draws breaking a group (8 of 208); LOW = the most even
  posterior over the three orders; HIGH = the median observed S among candidates with posterior ≥ 0.99 (7).
  **LOW** = the A1 triplet (40/53/91 cells; inner branch 4.5 h, ~3.2 edits expected): **0 written, 0 visible** on every pairing ⇒
  posterior 36/32/32%. The recorder happened to write nothing on that branch (Poisson), so dropout is not the reason here.
  **HIGH**: groups 15/28/18 cells, inner branch 2.3 d (day 19.3), ~32 expected: **30 written, 29 visible** for the true pairing,
  0 and 1 (a coincidental match) for the others ⇒ 100%. **All 208 branches** (`_all_splits`): posterior clade probability
  vs observed defining edits, Spearman **0.71**; 0 visible edits ⇒ 0.03–0.58; 1 ⇒ mostly 0.85–1.0 (a few
  0.27–0.63, unexamined); ≥ 2 ⇒ ≈ 1 (one at 0.88). Consistent with the proposal's prediction that one visible shared symbol is
  strong evidence (q ≈ 0.017 ⇒ ~4 nats). ⚠ S is a parsimony-style count on groups taken from the TRUE tree — an illustration of
  what the posterior responds to, not its computation; impossible on real data as drawn. ⚑ The search did not need to leave S0603;
  a third category ("written but lost to dropout") was not sought.
- **A3 revised (2026-10-26, Justin): an INTERMEDIATE example and the edits marked on the cartoons.** One row per example
  (cartoons | shared-edit bars | the tapes). Marks: ● a visible shared edit written once on the branch the order gives the two
  groups; ○ written there but unreadable; red ✕ on BOTH groups' own branches = a visible shared edit that order can explain only
  by a coincidental second write. **Intermediate selection rule — AMENDED after seeing the candidates (disclosed):** as first
  stated (groups ≥ 5, < 20% "other", true order closest to 0.65 in [0.60, 0.75]) it picks S0561 node 412 (0.65) with **0 edits
  written or visible** — a caveat, not an example: splits with no defining edits can reach ~0.6–0.65 (1 such splits in
  range across the 22 converged clones), so edits are not the posterior's only information (branch lengths and the tree prior
  contribute). Final rule: groups ≥ 3; < 20% other; true order in [0.60, 0.75]; ≥ 1 visible edit for the true pairing and none
  for the others; closest to 0.65 — pool 7 (S0361 234 0.737, S0363 355 0.677, S0641 344 0.717, S0681 412 0.74, S0901 380 0.627, S1261 362 0.682, S1261 377 0.611). Chosen **S0901
  node 380** (generator b, converged, passes the parameter gate): groups 10/13/4 cells, inner branch 1.9 h, ~1.4 edits expected,
  **2 written, 1 visible** ⇒ true order **0.63** (0.18 / 0.19). ⚠ One visible edit gave much less than my "~50:1 per shared
  symbol" (that used the AVERAGE coincidence 1/q ≈ 60): its symbol is common, 4.4% of edits ⇒ ~1 in 23; and an edit on a 1.9 h
  branch is itself unlikely. That this balance gives ~0.63 is my interpretation, not verified. The legend now says the odds
  depend on the symbol, and the row states 1 in 23. ⚠ Also seen in the candidate search: "visible" can exceed "written"
  (S1261 node 377: 1 written, 2 visible) — a group reading over only the read cells can extend past the true common prefix when
  the cells lacking a symbol were not read. The statistic is an illustration; this is one way it differs from the posterior.
- **A4 — symbol frequency** (Justin's go 2026-10-26; `src/10_symbol_counterfactual.py`, `fig_show_A4_symbol.png`,
  `results/symbol_counterfactual.json`). On the intermediate split (S0901 node 380), symbol 1 at slot 2 of tape 30 — the one
  visible defining edit — is replaced by a symbol of another frequency in every cell of groups 1+2; the posterior is re-weighted
  by the engine's exact tape-30 likelihood at the simulation's true tape parameters (true dropout regenerated from the
  simulator's seeds; the regenerated `detected` and symbols are identical to the stored ones). 4,000 draws; weight ESS
  ≥ 2,400 at every point. **P(true order) by the symbol's share of edits: 0.1% → 0.98, 0.3% → 0.95, 0.6% → 0.90, 1.8% → 0.78, 3.1% → 0.69, 3.4% → 0.68, 4.4% → 0.63.** Symbol 1 is the MOST common symbol in
  the alphabet, so the ladder spans the alphabet's common end. ⭐ The method weighs how surprising a match is: the same edit
  as a 0.1% symbol would give 0.98; as an average symbol (1.8%), 0.78.
  ⚠⚠⚠ **UNDER REVIEW (2026-10-26, later the same day): the correction below rests on the "not seen" counterfactual, which set
  ALL of groups 1+2's tape-30 reads missing — removing timing/depth information as well as the shared edit — so it is not "the
  edit absent". At the true node times tape 30's shared edit favours the true order by +1.2 / +1.3 nats (`11`), which suggests
  the edit does contribute. An "edit not shared" counterfactual is re-proposed; until it runs, neither the correction nor the
  original A3 caption should be quoted. The ladder points are unaffected.**
  ⚠⚠ **This corrects the A3 intermediate row's attribution (a claim, not just a number):** with the edit NOT seen (tape 30 set
  missing in groups 1+2) the posterior is **0.67**, slightly ABOVE the actual 0.63. So the 0.63 is
  **not** "one visible edit's worth": at 4.4% the shared symbol is about neutral (an edit on a 1.9 h branch is about as unlikely as a
  coincidental double write of the commonest symbol — my interpretation, now supported in direction by the curve crossing the
  "not seen" line near 3.3%), and the ≈ 0.67 comes from information OTHER than defining edits, which the shared-edit count
  cannot see. Inner branch in true-order draws: median 2.3 h (95% 0.1–9.0) vs true
  1.9 h — the posterior does not need to stretch it. ⚠ Parameters fixed at truth: a clean "what if" in the
  model, not a re-analysis; on real data ξ is estimated.
- **Silencing in action — Proposal 3 (Justin's go 2026-10-26; `11 silencing`, array `2846846`, `results/silencing/`,
  `results/silencing_summary.json`).** First a search for splits informed ONLY by silencing (no visible defining edit, ≥ 1 tape
  silenced on the inner branch) found none: across 746 splits with groups ≥ 3, 376 have inner-branch silencing (196 with ≥ 2
  tapes) but only ONE has no visible defining edit (S0449 node 399, failed the groups-together filter) — silencing and edits both
  scale with branch length, so they co-occur. ⚠ My earlier "~0.07 expected silencing events" was for the 4.5 h branch only.
  Then the measured contribution: 15 candidate splits (groups ≥ 3, < 20% other, ≥ 2 tapes silenced on the inner branch,
  P(true order) 0.40–0.98); 10 with weight ESS ≥ 200 in both counterfactuals. Removing the silenced tapes from all three groups
  changes P(true order) by -0.017 to +0.007; restoring the silenced reads from the true tapes, -0.015 to +0.012.
  **By the pre-set rule (< 0.03 across all candidates) silencing adds nothing measurable here** — but every candidate's order is
  already carried by 16–71 visible shared edits on a 30–233 h branch (a ceiling), so this says
  "silencing is redundant where it occurs at these settings", not "the method ignores it".
- **Slide trims (Justin 2026-10-26):** `fig_show_A4_symbol.png` is now the curve only (no inner-branch inset, no "not seen",
  ⅓ or average-symbol lines; the last point labelled "the actual edit (symbol 1)"); `fig_show_A3_all_splits.png` lost its
  example labels and circles and its title now says "every split of the TRUE tree" — each point is a clade of the true tree,
  y = share of posterior trees containing it, x = visible defining edits from the true groups (so posterior-only false clades are
  not shown; a consensus-based version would be needed for real data).
- **Why some TRUE splits sit near 0 (Justin's question, 2026-10-26; probe on the cached S0603 split table, preliminary).**
  9 of 208 true splits have posterior < 0.25, all with 0 visible defining edits. Three patterns: (i) **homoplasy + hidden true
  edit** (3 splits, p 0.04 / 0.05 / 0.11; groups of 1–6 cells): the true pairing's edit was written but hidden by dropout (1 written,
  0 visible) while a coincidental duplicate write visibly supports a wrong pairing ⇒ 89–96% on a wrong order, 0 "other" — the
  method weighs the readable evidence correctly; the evidence misleads. (ii) **dilution** (5 splits, p 0.08–0.19): 69–92% "other"
  — tiny groups with no edits holding them together; the true order not specifically disfavoured. (iii) one unexplained case
  (p 0.10, three single cells, 90% on wrong orders, no visible shared edit either way; plausibly timing/depth). ⚠ Whether such
  confident errors are as rare as the posterior says is a calibration question across clones — not yet measured properly.
- **A4b — why a short branch weakens a shared edit** (Justin's suggestion and go 2026-10-26; replaces "refit node times per
  order"; `10_symbol_counterfactual.py branch`, `fig_show_A4b_branch.png`, `results/branch_length_check.json`). One tape (30), one
  slot (2), closed form: chance a branch writes symbol s = (1 − e^(−μ)) ξ_s, μ = r₃₀ Λ_T ΔW; true order = one write on the inner
  branch, other order = two coincident writes on the groups' own branches (true tree: 117 h and
  36 h for the order pairing groups 1+3). Log-odds for the truth vs the engine's exact tape-30 ratio at the
  same node heights: **agree within 0.40 nats for inner branches 1–10 h** (the posterior's range is 0.1–9 h); at 19 h the closed
  form overshoots by 0.74 nats for one alternative (beyond the 0.5-nat check — later edits/saturation the closed form ignores;
  outside the posterior's range). Justin's interpretation is **supported**: the same edit is worth ~0.4–0.8 nats at 1 h, ~1.2
  at the true 1.9 h, ~2.4–3 at 10 h; as a 0.1% symbol it would be worth ~5 nats at 1.9 h.
  ⚠ **Bears on the A4 correction under review:** at the true heights the edit is worth +1.1 to +1.3 nats (~3:1) against EACH
  alternative; alone that gives P(true) ≈ 3/(3+1+1) ≈ 0.6, close to the posterior's 0.63 — suggesting the edit IS what lifts this
  split, and that my "not the edit's doing" correction was wrong. Not settled: fixed heights, not the marginal; the "edit not
  shared" counterfactual (awaiting Justin's go) would settle it.
- **A4b slide version** (Justin 2026-10-26): `fig_show_A4b_branch.png` = ONE curve (symbol 1), linear axes only, legend outside (Justin's choice); bands =
  95% posterior ranges of the shared branch in true-order draws (0.1–9.0 h, median
  2.3 h, 2,518 draws) and of group 1's own branch in draws pairing groups 1+3
  (100–147 h, median 122 h, 715 draws). Chance of writing
  symbol 1 into the slot at the medians: **~1 in 2,065 vs ~1 in 50**. The two-panel analysis version
  with the engine check is kept as `fig_A4b_branch_check.png`.
- **A5 slide trim (Justin 2026-10-26):** x-axis shows j = 0–2 only (j = 3 fragile, j = 5 not estimable — both still in the JSON),
  no ⅓ line, cell counts under each group in the cartoons (40 / 53 / 91); footer states the split has no edits written or visible.
- **A5 — silencing in action, Proposal 4** (Justin's go 2026-10-26; `11 addsil` job `2855874`, `addsil_report`, `addsil_fig`;
  `fig_show_A5_silencing.png`; numbers in `results/split_information.json` "addsil"). The LOW split (S0603 node 301, groups
  40/53/91, inner branch 4.5 h, no defining edits, P(true) 0.36): what-if j tapes (read in all three groups, 155 candidates) are
  missing in EVERY cell of groups 1+2 (a silencing event on the shared branch), group 3 untouched; posterior re-weighted by the
  exact likelihood at true parameters, 4,000 draws, 20 random tape choices per j, a choice kept only if weight ESS ≥ 200.
  **P(true order): j=0 0.36 · j=1 0.54 (0.46–0.58; 19/20 kept) · j=2 0.75 (0.63–0.79; 13/20) · j=3 ≈ 0.86 (only 2/20 kept,
  fragile) · j=5 not estimable (0/20)** — the re-weighted posterior moves too far from the existing draws. By the pre-set rule
  (rise ≥ 0.3 above ⅓ by j=2): **the method clearly uses shared silencing as evidence of relatedness.** ⚠ My prediction "near 1
  at j=1" was WRONG: one shared silenced tape is only ~2:1. My reading (unverified): as with the edit, the alternative is two
  independent silencing events on the groups' own, much longer branches, which is not much less likely than one event on a
  4.5 h branch — the branch-length logic again. A what-if on simulated data; the earlier search showed silencing occurs
  naturally only on long branches that already carry many edits.
- **Dating views D1–D4** (Justin's go 2026-10-26; `src/12_dating_views.py`, array `2909848`, `results/dating_nodes/`,
  `results/dating_views.json`). ⚠ **Clock shape known throughout** — the sampler fixes the relative editing rate over time at
  the truth (only its scale Λ_T is inferred); ξ, silencing shape, tree prior (except the ρ arms) and Λ_pre = 0 also fixed.
  Every internal node of the TRUE tree in the 22 converged clones (4,542 nodes; 4,108 dated = clade in ≥ 50%
  of 2,000 posterior trees); date = MRCA of the clade in draws containing it.
  **D2 calibration (`fig_show_D2_calibration.png`) — STANDS.** Coverage of 50 / 80 / 95% equal-tailed intervals:
  painted clones **50% / 80% / 95%** (3,407 nodes, 18 clones; clone-bootstrap 95% CI at 95%: 94.6–96.3%) —
  honest; grafted clones (single-process tree prior misspecified) **40% / 65% / 82%** (701 nodes, 4 clones, per clone 65–97%) —
  over-confident; tree prior with capture assumed 10× higher **17% / 35% / 54%**, 10× lower **11% / 25% / 44%** (8 clones, 2 short chains each) —
  badly over-confident and BIASED (PIT piles at one end: higher assumed capture ⇒ dates too late; lower ⇒ too early).
  ⚠⚠ **Implication for any real-data dating: interval honesty here depends on the tree prior being right; mouse ρ is unknown ⇒
  ρ must be sampled (T2) or bracketed, as already decided — this now quantifies the cost of not doing so across all nodes.**
  ⚠⚠ **D1 / D3 / D4 FAILED their own reading rules — my hypothesis was wrong:** width vs expected edits on the node's three
  adjacent branches, Spearman **+0.15** pooled (+0.24 per-clone median; rule: < −0.5 drives it, |ρ| < 0.2 does
  not); width vs the recorder's per-day information **-0.20**; and the rule-chosen worked pair had MORE edits around
  the loose node (W 3.98 d, E 107) than the tight one (W 1.37 d, E 68). Total edits on adjacent branches is not what sets a date's
  width (plausibly: a long branch carries many edits but its length is uncertain in absolute days). Figures deleted.
  ⏸ **PARKED (Justin, 2026-10-26):** a branch-length-aware measure (node information Σ E_i/L_i² over adjacent branches) was
  proposed and NOT run — this setting (clock shape known, tree prior at truth) is too unlike real data for an explanation of date
  widths to transfer. Revisit with more realistic simulations (free clock shape with a prior; sampled ρ / T2).
- **B** `fig_show_B_dating.png` (oracle prior). Liver cells' ancestor 95%: early S0363 **day 17.0–18.9 (2.0 d)**, late S0403
  **31.1–34.5 (3.4 d)**; seeding window (2.5% of parent day → 97.5% of ancestor day): early **8.4–18.9 (10.5 d)**, late
  28.5–34.5 (6.0 d). True ancestor and seeding days inside both. ⚠ **My prediction "early tight, late wide" was wrong in
  emphasis**: the ancestor intervals differ only 1.7×; the larger contrast is the seeding window, which is the length of the
  branch above the ancestor — 10.5 d in the early clone because its liver ancestor's parent is the clone's root (~day 9). The
  message the figure supports: the ancestor is dated to days; the seeding is bracketed by a branch.
- **C** `fig_show_C_robustness.png`. Reading rule (set in the proposal): ancestor median shift < half the simulated-ρ 95% width ⇒
  robust. **Not robust in either clone:** early ×10 **+1.5 d**, ×0.1 **−1.5 d** vs half-width 1.0; late ×10 **+2.3 d**, ×0.1
  **−3.2 d** vs 1.7. ⚠⚠ **All four wrong-ρ ancestor intervals exclude the true ancestor day** (early [18.5, 20.4] and [15.4, 17.5]
  vs 18.4; late [33.7, 36.7] and [27.6, 31.6] vs 32.6); the seeding windows still contain the true seeding day in 3 of 4 (early
  ×0.1 [7.6, 17.5] misses 18.4). Direction: assumed capture higher ⇒ later dates. ⇒ **A 10× error in ρ moves dates by more than
  their stated precision**; mouse ρ is unknown, so a Park dating claim needs ρ sampled (T2) or bracketed, as already decided
  ("never the oracle alone"). Two clones; magnitude only indicative.

## Posterior-over-trees views — PROTOTYPES on unconverged chains (2026-10-24; engine CLAUDE.md §14)

`figures/fig_post_{consensus,densitree,treespace,mrca_matrix}_S0483.png`, `fig_post_answer_{count,dating}.png`, drawn from the
chains at 350–1,050 iterations. **Layout tests only — no number here is to be quoted.** What they showed at drawing time, to be
re-checked on the full runs: P(k) mode = $m^F$ on all 7 clones then past warm-up (none from parsimony's failure region yet);
S0483's 21 parsimony trees sit 42–68 RF from the truth vs the posterior's 28–48, apart from the posterior cloud in the MDS
(2 axes 23% of variance, rank agreement 0.61); in 3 of 4 dated clones the posterior liver-MRCA interval contained the true MRCA,
but ⚠ in **S0921** (generator b, misspecified tree prior, 2 chains, 375 draws) the 95% interval [30.6, 33.3] d **excluded** the
true MRCA (35.3 d) and the seeding window excluded the true seeding day (34.2 d) — unconverged and misspecified at once; exactly
the case the ρ-bracket is for. Watch it in the full run.
