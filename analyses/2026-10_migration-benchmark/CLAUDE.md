# Analysis: migration-count benchmark (Park's parsimony vs our posterior)

**Design and approvals:** `../2026-10_likelihood-engine/CLAUDE.md` §12 (proposal), §13 (per-tape clock → B2), and the
decisions recorded there on 2026-10-23. This file is the run record.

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
- Step 3 ⏳ Park grid: array `2198359` (100 tasks over the manifest). Near-optimal arm (`src/03_near_optimal.py`): 20 starts per
  paired clone (10 seeds of `7d`; 10 NJ starts perturbed by 30 random rooted NNIs), each through 7b→7g; array `2199021`.
- Step 4: launch delegated to me under Justin's rule (engine CLAUDE.md, 2026-10-23): T-C1 v2 PASS ✅ (worst |z| 2.70/438,
  0 divergences) + parsimony trees present + the ESS(RF)/hour choice at the 4 h read; 48 h cap.
- Step 3 ✅ Park grid complete (1,200/1,200, no errors): **96.0% correct**; failure region only (a) $\rho$=0.1 EEE (40–45%), EE and
  EEL (80–85%) — README. Near-optimal arm running. ⚑ Our 24 do not include the failure region except via (a)-0.1 patterns with a
  late migration; whether to swap some in is Justin's call (asked 2026-10-23).
