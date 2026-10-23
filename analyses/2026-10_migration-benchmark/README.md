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
