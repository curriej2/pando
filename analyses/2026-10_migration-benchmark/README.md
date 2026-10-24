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

## Ours (k = 166): running

144 chains (96 counting, 48 dating), sampler v1, launched 2026-10-24 00:51; each stops at 46 h ⇒ **≈ 22:50 Sun 2026-10-25**.

## Posterior-over-trees views — PROTOTYPES on unconverged chains (2026-10-24; engine CLAUDE.md §14)

`figures/fig_post_{consensus,densitree,treespace,mrca_matrix}_S0483.png`, `fig_post_answer_{count,dating}.png`, drawn from the
chains at 350–1,050 iterations. **Layout tests only — no number here is to be quoted.** What they showed at drawing time, to be
re-checked on the full runs: P(k) mode = $m^F$ on all 7 clones then past warm-up (none from parsimony's failure region yet);
S0483's 21 parsimony trees sit 42–68 RF from the truth vs the posterior's 28–48, apart from the posterior cloud in the MDS
(2 axes 23% of variance, rank agreement 0.61); in 3 of 4 dated clones the posterior liver-MRCA interval contained the true MRCA,
but ⚠ in **S0921** (generator b, misspecified tree prior, 2 chains, 375 draws) the 95% interval [30.6, 33.3] d **excluded** the
true MRCA (35.3 d) and the seeding window excluded the true seeding day (34.2 d) — unconverged and misspecified at once; exactly
the case the ρ-bracket is for. Watch it in the full run.
