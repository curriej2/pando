# Analysis: Q0 — how much of the editing-rate fall is saturation, artefact, and real?

⏸ **PARKED 2026-12-07 (Justin).** Superseded as the project's foundation by `analyses/2026-12_heritability/`
(root `CLAUDE.md` thread **0-HERIT**). **Not abandoned and not wasted** — ⭐ this directory's product that still
matters downstream is the **OBSERVATION MODEL**, not $S_3$: effective capacity (5.44 / 5.47 / 5.36 sites against
6.000 for no truncation), constitutive array truncation (~51% of reads shorter than 6 units, static over days
17–45), the K6 copy filter, depth-0 censoring, and per-cell rate spread **CV ≈ 0.129**. That is what makes a
simulated colony Park-like rather than toy-like, so it feeds the heritability negative control directly.
⚠⚠ Two things to carry forward before quoting anything here: the **F1 mark check FAILED** (2026-11-17), so the
own-capacity refit is approximate and its model error is not in the CIs; and **in the three mice the Step D1 Part A
likelihood is DEGENERATE** — do not quote the mouse CVs (0.300 / 0.359 / 0.399).
⚠⚠ **Per-division vs per-time editing is unresolved**, and the two are *exactly unidentifiable* from a mean
depth-vs-calendar-time curve — so no amount of further $S_2$/$S_3$ work can settle it. See 0-RATE-PARKED.

**The question and its legs:** `notes/q0_draft.md` (draft + proposals) and `notes/foundation_questions.md` (Q0–Q5).
Opened 2026-11-03.

**State (2026-11-03).**
- ✅ `src/01_fig_two_saturation_models.py` → `figures/q0_t1_two_saturation_models.png` — teaching figure
  (Justin's request): our hard-wall model vs Park's room-left model, per tape and on average. Model
  arithmetic + simulated tapes from Park's published A, τ; no data. Deliberately does NOT compute Step 0's
  implied rate.
- ✅ `src/03_fig_slowdown_family.py` → `figures/q0_t2_slowdown_family.png`: teaching figure, the meaning of S₂/S₃ on Park's axes.
- ✅ Step 0 (approved, run 2026-11-03): `src/02_step0.py`. Implied S₂/S₃ = 0.48/0.27 vs ours 0.45/0.25 ⇒ same slowdown; dispute = saturation shape. README.
- ✅ Figures T1/T2/Step 0 cleaned (labels, legend, S arithmetic box; numbers unchanged, `step0.json` byte-identical).
- ✅ **Write-up `writeup/q0_rate.tex`** (pdflatex, 12 pp): data, hard-wall model ($E_N$, $\bar E$), per-tape clock (37), Park's
  clock, Step 0, T2, heterogeneity (⚠ withdraws the "0.27 vs 0.25 ⇒ no heterogeneity" argument), next steps.
- ⚠ **Step 1N (approved and run 2026-11-04): ABANDONED by its pre-set criterion.** `src/04_array_length.py` <group>
  (park-cass env, `-p cpu`, ≤ 7.3 GB) → `src/05_array_merge.py` → `results/array_summary.json`,
  `figures/q0_step1N_array_length.png`. No tape has π ≥ 0.9 (median 0.60). Diagnosis: on edited real reads
  `monomer_num` tracks called depth (m = d in 85% on Mouse3), so it measures array length only on unedited
  entries ⇒ ⚠ correction to `pipeline_trace.md` §3. Dead-end numbers recorded, verdict withheld
  (`notes/q0_draft.md`). (Depth-6 ceiling re-proposal superseded by Step 1M.)
- ⭐ **Read-level look (2026-11-04):** m = d entries are physically `I1 M … I_d END` — the unused units are absent, so a
  tape at depth d < 6 can be CLOSED (looks full) while the edit table records it as open ⇒ μ̂ biased down. Short
  array vs write-coupled truncation not yet separated; next = joint m × d at day 10 vs 45 (proposal). `notes/q0_draft.md`.
- ⭐⭐ **Step 1M (approved and run 2026-11-04):** `src/06_closed_tapes.py` <group> → `src/07_closed_merge.py` →
  `results/closed_summary.json`, `figures/q0_step1M_closed_tapes.png`. p₁₀ = 0.60 (rule: "(1)"), falls to ≤ 0.11 by day 45
  (short arrays fill); Δ_z median +6.6 pts (intermediate). ⚠⚠ Unedited short 7.5% vs edited 40.1% at day 10, on every
  tape ⇒ neither framed hypothesis; leading = editing-tied unit loss that leaves the tape open. Closed-short tapes are
  37–57% of edited entries at day 45 and are read as open by `37` ⇒ **S₃ = 0.25 / S₂ = 0.45 biased down; refit
  (Step 1c) with C as observed closure is next (proposal).**
- ✅ **Read-level teaching set (2026-11-04):** `src/08_read_atlas.py` <group> (BAM '*' region; 43–81 min) → `src/09_read_figs.py`;
  figs A/B/C + atlas in GITIGNORED `figures/reads/`, `results/read_atlas/` (real barcodes, lab-internal). Park's parser
  reproduces 500/500 winners. ⚠⚠ Atlas shows >1 molecule per cell × TargetBC in 5–23 of ~165 picks per arm (e.g. a closed
  4-site + a full 6-site sharing insert 1) ⇒ copy number or doublets; winner-take-all may drive part of the 'short' share.
  Quantification = proposal.
- ✅ **Fig L (approved and built 2026-11-05):** `src/10_fig_length_states.py` → `figures/q0_L_{a..e}_*.png` (aggregates, committable).
  Open tapes 67% → 37% → 7–21%; closed short 14% → 27% → 32–48%; writable sites left 2.71 → 1.10 → 0.21–0.61 vs a 6-site model's
  3.22 → 1.62 → 0.98–1.16 (1.9–4.9× over-count at day 45). ⚠ Excluded (RT + junk) is 7–13%, not the ~2–3% I wrote in the
  proposal; it rises with time ⇒ Step 1c should keep junk entries.
- ⚠ **Step 1D (approved and run 2026-11-05): ABANDONED by rule** (other-clone foreign match 50–57% in Subclone / Mouse1 / Mouse2).
  Design flaw: 'other clone' ≠ contamination (ClonalBC multi-integrants / separately labelled relatives). Numbers recorded, not
  interpreted (`notes/q0_draft.md`). Δ_S < 0.6 pts in every arm (independent of source). Re-proposal: relatedness from other tapes.
- ⚠ **Step 1D′ (approved 2026-11-05): ABANDONED on the Mouse3 test** (clone-mate sensitivity 2–37% < 50%). κ is cleanly bimodal; the
  threshold rule (99th pct of random pairs) fails because >1% of random pairs are relatives in clone-dominated captures.
  Re-proposal: an analytic Binomial stranger threshold.
- ⚠ **Step 1D″ (approved 2026-11-05): ABANDONED by the gap rule** (Subclone_2 gap 6.4% > 5%). Also my p₂ estimator kept self-pairs ⇒
  biased up where clones are few (Subclone, Mouse1) ⇒ conservative thresholds. Recorded, not interpreted: unrelated ≤ 11% everywhere
  (an upper bound); the κ-free partner-clone test gives +44 to +64 pts in Initial / Subclone / Mouse1. Re-proposal owed.
- ⚠ **Step 1C (approved 2026-11-05; B = 20,000 disclosed): ABANDONED on the Mouse3 test** (R_z > 0 in 72% < 80%; small clones don't
  resolve below clone level). Recorded: 66% of testable pairs have ≥ 50% of the clone carrying a second molecule. Re-proposal owed.
- ⭐⭐ **Step 1C′ (approved 2026-11-05), mice:** Tier A clone-wide second copies are INHERITED FROM THE CLONE FOUNDER (copy-prefix ratio ≥ 2 in
  79–98% of 53–146 pairs per mouse; δ = 0 ⇒ copy predates the tape's first edit; mostly clone-specific; ≈ 1.5% of clone × tape combos).
  Tier B subclade gains present-not-dominant in Mouse3 (35%), not shown in Mouse1/2 (Mouse1 B-resolution-limited). `src/17`, `src/18`.
- ⚠ **1C′ caveat (2026-11-05): cross-tape PCR chimeras never tested** — every match test so far was within one TargetBC; a template
  switch in the constant END→B4 region writes tape B's (inherited) history on tape A's barcode and reproduces every Tier A signature.
  ✅ **Step 1K (approved + run 2026-11-06), caveat CLOSED:** K1 (`src/19`, fig `q0_step1K1_chimeras.png`) |excess| ≤ 0.11 pts every
  arm/class ⇒ cross-tape chimeras immaterial. K2 (`src/20` per capture, BAM '*', Park's parser reproduces 15/16 captures exactly,
  Initial_2 0.009% off → `src/21` per arm): Tier A median UMI ownership ω = 1.0 in all mice ⇒ SEPARATE MOLECULES; 1C′ survives.
  ω is bimodal (≥ 96% at <0.05 or ≥0.95 in mice) ⇒ the threshold-free molecule criterion. ⚠ The UMI flag (≥3 UMIs, ≥20%) misses
  separate molecules (Initial 890 k unflagged vs 484 k flagged) ⇒ 1D–1C′ prevalences are lower bounds; origin (copy vs ambient /
  doublet) needs lineage ⇒ K3 (own proposal). `k2_struct_*.tsv.gz` gitignored. Teaching fig `src/24_fig_k2.py` →
  `figures/q0_step1K2_ownership.png` (schematic of ω + Mouse3 histograms + all arms + what the flag missed; aggregates). Relabelled 2026-11-10: "unflagged minor" → "unflagged: strongest other row" (= highest-UMI clean non-top row of ANY
  relation to T on an unflagged entry, whereas the flagged classes plot the strongest EDIT-DISTINCT row); definitions printed in panel b; numbers unchanged.
- ✅ **K2 follow-up (`src/25`, approved 2026-11-06):** mouse minors at ω ≈ 0 are 1-nt variants (94–97% of minors). Own-UMI DIFFERENT
  histories discarded by winner-take-all = 11.5 / 9.6 / 4.6 / 3.5 / 3.3% of entries (Initial / Subclone / M1 / M2 / M3); the old flag missed
  19–31% of them. ⚠⚠ Corrects K2's "890 k vs 484 k" and fig panel d's 67–38% (those were mostly PREFIX molecules; fig regenerated).
  ⚠⚠ NEW: prefix molecules (T's inserts, other depth) OWN their UMIs (92–98%): 75% of Initial minors, falling to ~2% in mice ⇒ RNA
  lag / stalled copy / unit loss; may bias day-10 depth down ⇒ direction check owed (own go).
- ✅ **Prefix-direction check (`src/26`, approved 2026-11-06):** own-UMI prefix molecules in 19.5% (d10) / 7.1% (d24) / 0.5–1.2% (mice) of
  entries; deeper vs shallower ≈ 50/50, one edit apart, loser has ½ the UMIs, T open ⇒ fits RNA lag. Δ̄ = 0.143 / 0.047 / ≤ 0.008 edits/tape ⇒
  MATERIAL by the pre-set rule; correcting it makes the slowdown STRONGER (back-of-envelope S₃ ≈ 0.23, not a fit). ⇒ add F2 to Step 1c(a) (needs go).
- ⭐ **DECISION (Justin, 2026-11-06): one-edit rule** — two qualifying molecules one edit apart, shared inserts identical ⇒ keep the deeper.
  Fig `src/27_fig_prefix.py` → `figures/q0_prefix_lag.png`: the call changes in 10.15% (d10) / 3.52% (d24) / 0.17–0.54% (d45) of entries.
  Revised 2026-11-10 (Justin, panel b): under each own-UMI prefix bar, a thin bar = % of entries with ≥ 1 own-UMI EDIT-DISTINCT second
  molecule (src/30 k2_genuine_*.json): 11.97 / 9.71 / 4.62 / 3.58 / 3.32% vs prefix 19.53 / 7.10 / 1.20 / 0.47 / 0.74% (Initial / Subclone /
  M1 / M2 / M3) ⇒ from day 24 on, most own-UMI second molecules are NOT prefix-explained and go to copy vs ambient handling. Not a partition.
  ⚠ Under the one-edit rule Δ̄(d10) − Δ̄(d45) ≈ 0.096 ⇒ BETWEEN the pre-set lines (just below material), correcting "MATERIAL" above.
- ⭐ **DECISION (Justin): prefix rule** — any prefix pair ⇒ keep the deeper. Check (`src/30`): genuine second molecules (≥ 2 UMIs, ω ≥ 0.95,
  not prefix) remain in 12.3 / 9.9 / 4.8 / 3.7 / 3.5% of entries (Initial / Subclone / M1 / M2 / M3), median 4–6 UMIs, δ = 0 in 64–87% ⇒ NOT ~0.
  ⚠ 22–35% of those entries hold ≥ 2 genuine different histories (≥ 3 molecules) ⇒ much may be foreign; origin needs K3 Stages 1–2.
- ✅ **K3-D (approved 2026-11-09, descriptive):** `src/28`, `src/29` → `figures/q0_k3d_describe.png`.
  - D1: in-vitro DOUBLET mode at f ≈ 0.5–0.6, valley ~0.2–0.3. Cells f ≥ 0.3: 14.4 / 11.2 / 2.7 / 0.6 / 0.2%, holding ~¾ of in-vitro
    Y = 1 entries. ⚠ Corrects the reading of `src/30`'s in-vitro rates.
  - D2: s ≥ 0.5 (modal fork, U ≥ 10) in 0.5 / 0.7 / 4.6 / 2.6 / 2.9% of testable pairs, all low-Q (clone-specific).
  - D3: high band rises to ~0.8 (mice). The middle band is flat (M2/M3, subclade-like) or rising (M1/Subclone, weak copy), and
    Subclone shows leakage (Q ≈ 0.3).
  - Calling method = Justin's call.
- ✅ **K3-D doublet follow-up (`src/31`, `src/32` → `figures/q0_k3d_doublets.png`):** f′ excludes the clone's modal fork (copies). Cells
  f′ ≥ 0.3 carry 1.85–2.75× the arm's tape UMIs (rest 0.93–1.00×) ⇒ doublets; 14.2 / 8.5 / 2.4 / 0.4 / 0.2% of cells, despite Park's Scrublet.
  High-share copy pairs are robust to cuts 0.2–0.4. ⚠ Mouse1's middle band was partly doublet-fed (9.8 → 6.9%).
- ⚠ **2026-11-11: the R reference in `q0_k3d_doublets.png` panel B should be 1 + f′, not 1** (R includes the second molecules) —
  mice unaffected, Initial weakened (README). Line not yet added (Justin).
- ✅ **Doublets by f alone (approved + run 2026-11-11; `src/41` → `src/42` → `figures/q0_k3d_f_doublets.png`):** median R of f ≥ 0.3 cells
  minus (1 + their median f) = +0.27 Initial (marginal), +0.43 / +0.83 / +1.55 / +1.22 Subclone / M1 / M2 / M3 (decisive; M2 40 cells, M3 6).
  ⚠ In vitro R ≈ 1 (< 1 + f) at f 0.3–0.45 and ≈ 2 only from f ≈ 0.5 ⇒ the 0.3 cut mixes copies/depth with doublets.
- ⭐ **DECISIONS (Justin, 2026-11-09):** doublet cut f′ ≥ 0.3 (for now); keep ONE copy per clone × tape, chosen consistently (leaning:
  cell coverage; a per-tape whitelist of permitted prefixes).
- ✅ **K4 (approved + run 2026-11-09; `src/33`, `src/34` → `figures/q0_k4_flips.png`):** in high-share copy pairs, median flip rate r =
  0.36–0.45 in every arm; copies co-expressed 1:1 (φ̂ 0.45–0.51); mice r ≈ r̂, D ≈ 1.2–1.6 ⇒ sampling noise, not silencing. Flipped entries are
  0.03–0.30% of arm entries (high band), concentrated on affected clone × tapes. Middle band: Q < 0.05 copy-like, Q ≥ 0.05 leakage (r ≈ 0.03).
  ⇒ consistent single-copy selection warranted; keep-A adds 6–12% missing on affected pairs.
- ⏳ **K5 proposed (2026-11-09): the prefix BLACKLIST** (Justin's descent: siblings that co-occur in cells ⇒ keep coverage, blacklist the other;
  drop molecules not tapes; sporadic collisions ⇒ UMI winner). K5a = describe ψ over all sibling pairs; K5b = apply.
  ⚠ **K5a STOPPED after the Mouse3 smoke test:** ψ = both ÷ smaller branch is high for contamination too (shuffle reaches 1.0; all 115 observed
  ≥ 0.65). ⏳ **Re-proposed K5a′:** report ψ_small AND ψ_large (both ÷ larger branch); the copy vs contamination split lives in ψ_large.
  ✅ **K5a′ RUN (`src/35`, `src/36` → `figures/q0_k5a_cooccurrence.png`):** K4 forks all scored, ψ_large 0.50–1.0; mice bimodal (contamination
  < 0.05, copies 0.8–1.0). ⚠ No clean gap by the pre-set guide: shuffled max 0.60–0.79 (thin tail, 0.07–4.4% of shuffled pairs ≥ 0.5). Initial = a
  continuum (1,410 pairs at 0.2–0.5, site 1), not interpreted.
- ⏳ **K5c (D1) proposed 2026-11-09:** call copies per sibling pair by an exact test against an explicit contamination null
  (branch-specific ambient from other clones + homotypic-doublet term), budget ≤ 1 false call per arm; θ̂/φ̂ copy-model fit descriptive.
  ⚠ **K5c STOPPED (Mouse3 smoke test): negative control 41 calls > 3.** Diagnosis: the shuffle reassigns second molecules only among cells that
  already had one ⇒ copies' B molecules return to their own clone ⇒ an invalid null. ⚠⚠ The same shuffle was used in K3-D and K5a′; their shuffled
  tails were inflated, and K5a′'s "no clean gap" is withdrawn as stated. Positive control 15/15, fit check 0.89–1.03, 153 calls (θ̂ 0.9).
  ⚠ **K5c′ ABANDONED by rule:** shuffled calls 4 / 31 / 34 (mice), Mouse1 positive control 76%. Cause: an ASYMMETRIC null (contamination BY S modelled,
  contamination WITH L ignored). Initial/Subclone jobs cancelled. ✅ **K5a′ redrawn with the corrected uniform reference:** null max ψ_large
  0.27–0.46, none ≥ 0.5, vs K4 forks ≥ 0.50–0.64 ⇒ a clean gap in every arm (supersedes "no clean gap"). Justin chose the null-calibrated cut.
  ⏳ **K5d proposed (2026-11-10):** c* = smallest ψ_large with ≤ 1 expected null pair per arm (B = 20 uniform draws; U-weighted sensitivity).
  ✅ **K5d mice (approved + run 2026-11-10; `src/38`, `src/39` → `figures/q0_k5d_nullcut.png`):** c_apply 0.50 / 0.55 / 0.45 (Mouse1/2/3), set by the
  UMI-weighted null each time; called 312 / 105 / 89 (by eye 312 / 113 / 88); K4 100%; split halves identical; 0 doublet flags. Decisive, but
  c*_U − c* = 0.10 sits on the marginal line in Mouse2/3.
  ⚠⚠ **K5d STOPPED:** the null moved only analysed cells' second molecules (strength 0.43 / 0.52 / 0.54 / 0.83 / 0.99 of a full-capture pool, Initial/M1/M3/M2/Subclone)
  ⇒ the mouse cuts, Initial's run, and K5a′'s "clean gap" are suspended. ⏳ K5d′ (full-capture pool) proposed. Teaching schematic `src/40` → `figures/q0_k5_method_schematic.png`.
  ⚠ **K5d′ needs amending (2026-11-10): ABSORPTION** — contaminants landing on a cell that already carries that structure merge and never reach the pool
  ⇒ pool ≈ (1 − s_S) × contamination (toy MC confirms); repair = recipient only among cells that could show the molecule. Schematic panels e/f rebuilt (label-free null, toy MC).
- ⭐ **K6 (Justin's design, 2026-11-10/12): the MES rule REPLACES K5d** — per clone × tape × parent node, a pair is an MEP iff neither symbol is ≥ the other (UMIs) in > τ of its
  cells (count floor w_min); keep the max-coverage clique of the MEP graph, solved exactly on the conflict graph; recurse by site. ⏳ **PROPOSAL (2026-11-12):** 24-setting grid
  (ties × τ × w_min) × 5 arms + clique-search cross-check (needs networkx). `notes/q0_draft.md`.
  ✅ **Approved 2026-11-12 (with the untested-share column); Mouse3 smoke test RUN** (`src/43_k6_mes.py`, 28 s): solvers agree 352/352 (complement
  fastest), K4 15/15 in all 24 settings, changed 1.02% / missing added 0.28% of entries at (½, 0.10, 2). ⚠ τ inert (nothing tested in 0.05–0.35) ⇒ w_min is
  the knob (Jaccard 0.66 between 2 and 3, small nodes); ⚠ blind-spot monitor as built measures genuine terminal writes (34%), withdrawn.
  ⏳ Re-proposal (blind-spot monitor + w_min stability in the reading rule) before the other four arms. `src/44_k6_figs.py` written, not run.
  ✅ **All five arms RUN 2026-11-13** (statistics added, algorithm unchanged; Mouse3 reproduces exactly). Solvers agree on 20,532 problems; 24/24 settings
  admissible everywhere (190/190 K4 forks). ⚠ w_min NOT stable (Jaccard 0.42–0.66) ⇒ setting not data-determined → semi-synthetic truth (proposal owed).
  ⚠ τ moves Subclone/M2 missingness (1.31 → 0.84%, 0.64 → 0.44%) — corrects "τ inert". ⚠⚠ Subclone 1,270 suspect conflicts, ≤ 0.69% of entries of its
  1.08% missing added (possible false subclade deletion, row A9). ⚠ Blind-spot depth-matched control invalid; upper bound 0.03–0.20% of entries.
  Figs `q0_k6a_score_hist.png`, `q0_k6b_grid.png`.
  ⏳ **K6-S proposed 2026-11-13:** semi-synthetic truth — transplanted copies (tape z′ relabelled as z, thinned ν) for sensitivity; merged distinct clones
  (relatedness-guarded, natural between-clone traffic) for false conflicts; picks the setting; tests Subclone's suspects. `notes/q0_draft.md`.
  ✅ **K6-S approved 2026-11-13; Mouse3 smoke test RUN** (`src/45`): realism PASS (UMI share 0.49, r 0.34, K4-shaped); Se 0.75 stratified / 0.99 K4-shaped (misses =
  weak donors, ≤ 1 co-detected cell); FC 0.12–0.15%; BS ≤ 0.22% of recipient cells, flat in abundance (recurrence). Picks (≥, 0.05, 2) on Mouse3. ⏳ Three reading
  points (decisive Se population, FC columns, BS as bound) before the other arms.
  ✅ **K6-S all arms RUN 2026-11-14:** realism passes everywhere. ⚠⚠ Subclone FC 4.6–12.6% in ≥ 20-cell units in EVERY setting (others ≤ 0.63%) ⇒ Subclone needs a
  contamination-aware rule; its suspect conflicts are plausibly leakage deletions. ⚠⚠ Test C scoring wrong where site 1 has subclade structure (Initial: 65/106 K4-shaped
  'misses' dropped BOTH dominants, harmless mixing) ⇒ ⏳ re-proposed outcome scoring (caught ⇔ < 2 cells still hold both sources). Setting choice withheld.
  ⏳ **K6-T proposed 2026-11-14 (Justin: no contamination-aware rule):** choose τ on a copy-vs-deletion curve — extended τ grid to 0.50, outcome scoring, Fig 1 map
  p = max(τ, w_min/n) in the (n, p) plane, Fig 2 flip entries prevented vs genuine entries deleted per arm + real-table panel. `notes/q0_draft.md`.
  ⚠ **K6-T STOPPED 2026-11-14 by its pre-set check** (mice: outcome vs dominant K4-shaped Se differ 0.38–0.63): "< 2 co-held cells" is absolute and fails large units on a few
  untestable minor-branch cells (Mouse3 median R₀ 79 → R₁ 1). ⏳ Re-proposed: y = 1 − ΣR₁/ΣR₀, caught ⇔ R₁ ≤ 0.1·R₀ (no rerun needed). `src/47` written, not run.
  ⚠ **Re-scoring also tripped the check (0.13–0.23 in mice); diagnosis: the CHECK's premise was wrong** — residual co-held cells are minor branches of the losing copy
  (225/231 molecules, Mouse3), untestable ⇒ kept; the outcome score is the honest one. ⏳ Justin: retire/replace the check and read via the knee, and/or a K6 extension.
  ✅ **Option (a) RUN 2026-11-14** (`src/47` → `q0_k6t_map.png`, `q0_k6t_choice.png`): no setting meets both targets in any arm ⇒ knee. Subclone τ 0.1 → 0.3: FC 8.9 → 2.9%,
  real missing 1.08 → 0.63%, y 96.9 → 89.4%; mice flat to 0.3; Initial prefers low τ (y 74 → 58%). Leak (minor branches left) largest in Initial ⇒ option (b) there.
  ⏳ Justin: common τ 0.2–0.3 (½/≥, w_min 2) or arm-specific (Subclone 0.3, others 0.1).
  ⭐ **Justin (2026-11-14): flipping is the enemy, missing is cheaper ⇒ keep τ low.** Checked: τ doesn't touch contamination flips except in Subclone (0.42 → 0.30% at τ 0.1
  for 0.18% deleted). ⏳ **K6-E proposed** (error budget flipped vs missing, λ = 0.25/0.5/1, needs a short `src/45` rerun for M_C) and ⏳ **K6-M proposed** (confident membership at
  conflict nodes: binomial copy test, φ₀ 0.2/0.35/0.5; runs after K6-E). `notes/q0_draft.md`.
  ✅ **K6-E RUN 2026-11-14** (Justin's UMI-rule flip definition, majority recomputed after filtering; `src/45` rerun + `src/48` → `q0_k6e_budget.png`):
  **τ = 0.05, ties ½, w_min 2 (marginal; ⚠ grid edge — the mice still improve at 0.05).** Copy flips removed at τ 0.05: mice/Subclone 86–97%, Initial 35%;
  contamination flips 1–8 per 1,000 do not respond to τ. ⏳ Next: K6-M at this setting (Initial's leak); optional τ ∈ {0, 0.02} extension.
  ✅ **τ 0.01/0.02 added (Justin):** shared τ reproduce exactly; below 0.05 flips fall ≤ 2.6 per 1,000 while τ 0.01 adds 22–28 missing in Mouse1/2 (big clones). The rule mechanically outputs 0.01 (wide skewed bootstrap ⇒ "flat"); ⚠ recommend τ 0.05 (0.02 equivalent). Grid-edge caveat retired.
  ⏳ **K6-M rewritten 2026-11-14** (old symmetric test would have dropped the kept dominant branch — never run): assign each leftover kept branch at a called node to a copy by which big branch (winner vs dropped) its cells co-hold; keep iff Λ > c. Ceiling: 49–56% of remaining copy flips sit in called units. Awaiting Justin.
  ✅ **K6-M RUN 2026-11-14** (`src/45`/`49`/`50`; real-table gate PASS exact ×5): signature real (n ≥ 3: losing branches dropped 43–66% vs kept 5–20%) but partial. c = 0, per 1,000: ΔE(λ 0.5) Initial −8.9, Mouse1 −2.0 (both beyond CI), Mouse3 −1.5, Mouse2 +0.9, Subclone +3.1 (+0.86 pts real deletion). Rule ⇒ MARGINAL ⇒ adopt at c = 0; ⚠ Mouse2/Subclone point estimates wrong-signed ⇒ ⏳ Justin: everywhere vs Initial/Mouse1/Mouse3 only. ε irrelevant.
  ⛔ **K6-M DROPPED (Justin, 2026-11-14): filter = K6 alone, τ 0.05, ties ½, w_min 2; leak quoted as residual.** ⏳ Next: copies figure set (proposal).
  ⏳ **Act I proposal written 2026-11-15** (figs I-1 schematic, I-2 prevalence breakdown, I-3 flipping example + K4 summary; `src/51`/`52`). Awaiting Justin.
  ✅ **Act I BUILT 2026-11-15** (`src/51`/`52` → `figures/act1_fig{1,2,3}_*.png`; gate PASS exact ×5): ≥ 2 histories 3.3–12.3% of entries; copies 8.7–17.5% of those in the mice (Mouse1 below the 10% line: doublets 36%), 1.5–2.6% in vitro (doublets 61–76%); copies = 0.18–0.58% of all entries. Example: ⏳ Justin picks among 3 Mouse1 candidates (rank 1 provisional; #3 cleanest). ⏳ Next: Act II proposal.
  ✅ **Revised 2026-11-16 (Justin):** fig I-2 = one panel, ≥ 2 histories split doublet vs other (finer classes dropped — K6's job); fig I-3 b/c relabelled.
  ✅ Fig I-3 candidate-3 version kept separately (`act1_fig3_flipping_cand3.png`). ⏳ **Act II proposal written 2026-11-16** (II-1 toy run through production code, II-2 gallery of 3 real nodes by fixed rules, II-3 (n, p) decision map; gates vs `src/43`). Awaiting Justin.
  ✅ **Act II BUILT 2026-11-16** (`src/53`/`54` → `figures/act2_fig{1,2,3}_*.png`; all gates PASS exactly): toy through production code; gallery = Mouse1 copy node (keeps {B, D} 58 cells over A 53), Mouse1 subclade node (nothing to test), Initial 37-branch node (8 conflicts); map: 88–91% of directions untested ⇒ w_min governs. 
  ⏸ **PARKED 2026-11-16 (Justin): drop the w_min floor?** Notes "PARKED (Justin, 2026-11-16)": removing it adds ≥ 3.8–5.4 conflicting pairs per current one; D's evidence in case 1 is its co-occurrence with A (a tested conflict), not with B (a 1–1 split, untested). ⚠ Corrected my claim that Test C has no small copies (hosts < 20 cells = 60–68% of transplants). Revisit as a K6-E grid extension (w_min 1, any shared cell).
  ⏳ **Act III proposal written 2026-11-16** (III-1 Test C cartoon + real transplant + realism + coverage; III-2 Test G cartoon + guard + two real units; III-3 scoring on those units; gates vs `k6s_units`). Awaiting Justin.
  ✅ **Act III BUILT 2026-11-16** (`src/55`/`56` → `figures/act3_fig{1,2,3}_*.png`; all gates PASS exactly): planted copies inside the realism windows but slightly less balanced than real ones (Initial most: minority share 0.39 vs 0.51); coverage median co-detection 0.17–0.48; guard medians at chance except Subclone 0.025. ⚠ III-2c1 rule pick muddled (within-clone copies) → rank 2 offered. ⚠⚠ Subclone false-conflict example: A's symbol in 18/143 B cells at up to 30 UMIs ⇒ not ambient-like; bears on the K6-S "leakage-driven" reading. ⏳ Next: Act IV proposal.
  ✅ **Act III revised 2026-11-16 (Justin):** tests renamed Copy Test / Contamination Test; III-1b = Mouse3 unit with no flips left (20 → 0 of 55, 7 missing; rule C0); Contamination Test reports recoloured by the clone owning the reported branch (the Mouse3 "no green after" was a colouring bug — K6 had resolved clone A's own copy). ⚠ K6-S "genuine dominant dropped" is an upper bound (counts within-clone copy resolutions).
  ⏳ **Act IV proposal written 2026-11-16** (IV-1 error budget; IV-2 real tables: the Act I example before/after + changed/missing per arm; IV-3 residuals: leak / too weak / contamination, catch rate vs co-detection, cost by source; gates vs recorded JSONs). Awaiting Justin.
  ✅ **Act IV BUILT 2026-11-16** (`src/57`/`58` → `figures/act4_fig{1,2,3}_*.png`; gates PASS exactly): budget per arm; the Act I example becomes one block after K6 (52 cells B, 10 missing, 4 = branch D); real-table cost 0.14–1.31% missing; residual flips split leak / weak / contamination. ⚠⚠ IV-3b STOPPED (my "caught" definition is met before K6 at low co-detection — the K6-T defect); re-proposed as share of copy flips removed per co-detection bin. ⏳ Awaiting Justin.
  ✅ **Act IV revised 2026-11-16 (Justin):** IV-1 (main figure) without bootstrap / equal-cost line; IV-3b built = share of copy flips removed by co-detection (gate PASS). ⭐ Initial removes only 39% even at co-detection ≥ 0.5 (others 91–98%) ⇒ not a weak-copy problem; consistent with site-1 subclade structure (untested). Figure set Acts I–IV complete.
  ⏳ **K6-F proposal written 2026-11-16** (is Initial's shortfall caused by copies split across subclades at site 1? F1 prevalence of site-1 fragmentation Initial vs mice; F2 copy-flip removal by fragmentation class; F2b coin-flip vs wrong-copy cells). Awaiting Justin.
  ✅ **K6-F RUN 2026-11-16** (`src/59`/`60`, gates PASS): site-1 fragmentation F = 0.57 Initial vs 0.04–0.12 mice (4–7× in matched strata, DECISIVE); fragmented units carry 95% of Initial's remaining copy flips, but its clone-wide units remove 0.70 vs mice 0.92–0.98 (MARGINAL; 0.91 for hosts ≥ 20 cells); remaining flips 67–82% wrong-copy cells in every arm ⇒ copy-level rule, not w_min. ⚠ F ≈ 2× my prediction — possible handle on Λ_pre (untested).
  ✅ **Write-up `writeup/copies.tex` (2026-11-17, pdflatex, 19 pp):** the copies story following Acts I–IV + K6-F, with intuitive descriptions of the rule and of every figure, the scoring math, open issues and the corrections list.
- ⏸ **Step K3 (calling designs of 2026-11-06) superseded by K3-D** (lineage copy caller: foreign floor + detection model, δ = 0 + copy-prefix ratio, subclade gains by an
  exact hypergeometric scan on held-out trees) — `notes/q0_draft.md`. Justin: settle K3 before Step 1c(a).
- ⏳ **Step 1c(a) proposed 2026-11-06** (observed-capacity refit of `37`: closed-short tapes as P(X ≥ d)) — ⛔ SUPERSEDED 2026-11-17.
- ⭐ **2026-11-17 (Justin): Step 1c redesigned on the refined K6 table** — decisions in `notes/q0_draft.md` "DISCUSSION + DECISIONS (2026-11-17)": junk censored at Pr(X ≥ d+1), read-through at Pr(X ≥ d), out-of-alphabet 7-nt = writes; junk entries added back after K6 only where they agree with it (fallback rule, K6 input unchanged); unedited stay dropped (zero-truncated). ⭐ Derived: F1 is exact for μ under write-tied loss (mark factor cancels). ⏸ Parked: junk molecules voting in K6 at clean depths; unedited as a copy category. Justin: approve Stages 1–2 first, Stage 3 after reading them. ⏳ **PROPOSAL (2026-11-17): Step 1c Stages 1–2** (`src/61` refined table + gates G1/G2 vs `closed_`/`k6_<arm>.json`; `src/62` composition, mark check, junk bookkeeping) — ✅ APPROVED + RUN 2026-11-17.
- ✅ **Step 1c Stages 1–2 RUN 2026-11-17** (`src/61` → `refined_<arm>`, `src/62` → `refined_stage2.json`, figs `q0_1c_a_composition.png`,
  `q0_1c_b_marks.png`). Gates G1/G2 exact ×5. Refinement moves every tape state < 1 pt (truncation record already complete in Step 1M).
  ⚠⚠ **Mark check VIOLATED (decisive):** open-at-depth-j short share falls d10 → d45 by −21.1 (j = 3) / −30.2 (j = 4) pts, > 90% of tapes;
  also d10 → d24 in vitro ⇒ F1 not exact; my lag explanation wrong (gap 24.7 → 26.3). ⛔ **STOPPED before Stage 3**; ⏳ Justin: how to model
  loss (suggested first: s vs cell editing activity within a day). Junk: B 0.3–1.1%, D1/D2 closed; "construct-type" label confounded
  with inherited malformed writes.
- ✅ **Step 1c Stage 3 FIRST ESTIMATE RUN 2026-11-17** (`src/63` → `capacity_refit_summary.json`, fig `q0_1c_stage3_refit.png`; approved after the
  expanded math). R1 gate PASS (4.2e-4). Own capacity (F1) on the refined table: **S₃ 0.243 → 0.391 [0.360, 0.433], S₂ 0.437 → 0.537 [0.435, 0.707];
  truncation explains ~20% (PARTIAL); a ~2.5× slowdown survives.** Order check 0.409; flagged junk immaterial; F1 open-share fit 0.94–0.97 (F0 1.21 at d45).
  ⚠ APPROXIMATE (mark check failed). ⚠⚠ Mice disagree under F1 (S₃ 0.35 / 0.51 / 0.46). ⏳ Next (Justin): the loss model (s vs cell activity), Legs 1–2.
- ✅ **Step C1 clone-matched S RUN 2026-11-17** (`src/64` → `clone_matched_summary.json`, fig `q0_C1_clone_matched.png`). Gate exact. Mice pooled (ESS 646):
  F1 S₃ (b) 0.412 → (d) 0.359, **Δ_comp −0.052 [−0.111, −0.002]** (F0 −0.036, immaterial) ⇒ lineage turnover does NOT make the slowdown; day-45 lineages slightly fast
  at day 10 (few dominant clones; reach-vs-absent depth differs 0.04 edits/tape). Per mouse + Subclone UNINFORMATIVE (ESS < 500). ⚠ my wait loop exited early twice;
  both re-render identity checks re-verified. ⏳ Remaining illusion candidates: silent dead ends, site 6, non-editing cells (Step D), time origin, depth.
- ✅ Fig `q0_1c_stage3_refit.png` redrawn T2-style by `src/65_fig_stage3.py` (summary JSON only; no R0, no rung labels; separate S₂ / S₃ windows). `src/63` no longer draws it.
- ✅ **Step 6C cap-5 RUN 2026-11-18** (`src/66` → `cap5_summary.json`, fig `q0_6C_cap5.png`). Gate exact. Own capacity: S₃ 0.391 → 0.382, **Δ₆ −0.009 [−0.015, −0.002]**
  (S₂ −0.009) ⇒ site 6 NOT a driver; site-6 rate check not triggered. Hard wall Δ₆ +0.054 = 5-site closed-short tapes re-scored (truncation leaking in), not site 6.
  Null band −0.002 [−0.004, 0]. ⚠ Mice bootstrap stratified per mouse here (CIs differ slightly from src/63). ⏳ Remaining illusion candidates: silent dead ends,
  non-editing cells (Step D), time origin, depth.
- ⭐⭐ **BULK IN-VITRO SERIES ARRIVED 2026-12-04** → `data/in_vitro_bulk/` (gitignored). Per-TargetBC counts at days 17/24/31/38/45 +
  FASTQs + **Park's generating notebook**. Inventory + provenance: `notes/q0_draft.md` "NOTE (2026-12-04)" (supersedes the 2026-11-18
  availability note). **165/166 tapes present at all 5 days; `monomer_num` present; unedited tapes present ⇒ NO zero truncation.**
  ⭐ Manuscript confirms **gDNA** (Wizard kit, 2 µg, 23+12 cycles) ⇒ no RNA lag, no transcription-linked capture; ⚠ no UMIs.
  ⭐⭐ **Park's bulk parser repeats our F0 error**: sites past `monomer_num` are written `''` (= reached, unedited), not `NA`, so closed-short
  arrays inflate the denominator ⇒ $A$ = 4.9553 / $\tau$ = 10.7089 expected to move ($A$ up, $\tau$ down). The bulk series is fitted
  jointly with $A$, $\tau$ via `f_rescale` = 1.0839, so it SETS the clock's day 17–45 shape. ⚠⚠ Two manuscript claims at risk
  ("< 1.4% of 6-site arrays saturating"; "accumulated each week without saturating"). Untested — no number of ours moves.
  ⚠⚠ **Batch confounded with time:** days 17 / 24+31 / 38+45 are three sequencing runs; days 38+45 on a non-MiSeq instrument at 26×
  the depth — i.e. the asymptote and the rise come from different runs. ⚠ 38% of rows have a malformed TargetBC; day 31 ~8 reads/tape.
  ⏳ **Step 1B (own-capacity re-scoring of the bulk series) proposed next.** Asks owed to Jihye Park: passaging schedule days 17–45; why the instrument changed.
- ✅ **Step 1B RUN 2026-12-04** (`src/67` 40 s / 1.26 GB → `results/bulk_clock_summary.json`, `bulk_pertape.tsv.gz` gitignored;
  `src/68` → `figures/q0_1B_bulk_clock.png`). Notes: "RESULT (2026-12-04)".
  **Gates:** G1 exact (max |Δpct| = 0.00e+00 over 5 days × 6 sites; all `core_seq_count` match). G2 PASS — our re-fit of Park's own
  series returns A 4.9555 / τ 10.7082 / φ 1.0840 vs published 4.9553 / 10.7089 / 1.0839 (7 points, 3 params, unweighted TRF).
  ⭐ Free gate: our refined single-cell tables reproduce Park's anchors (Initial 3.0585 vs 3.028; Subclone 4.4391 vs 4.416).
  ⭐ Assertion: 0 reads with a filled site beyond `monomer_num` ⇒ capacity = min(m, 6) is the parser's own convention.
  **Result (L1, the headline):** A 4.9555 → **5.0473** [5.0294, 5.0654], τ 10.708 → **11.244** [11.144, 11.347] — both just outside
  Park's own CI (A [4.880, 5.044], τ [10.317, 11.089]). Day 34–45 share of the record 2.72% → **3.09%** (decisive needed > 10%);
  largest implied-date shift **+0.88 d** (decisive needed > 1.5 d) ⇒ **MARGINAL by the pre-set rule: real defect, no dated claim moves.**
  ⚠ **Prediction wrong:** I said τ would FALL; it ROSE (the fix lifts late points proportionally more: +8.3% d17 vs +11.8% d45).
  ✅ **Batch leverage does NOT bite** (abandon criterion not triggered): dropping the day-38/45 run moves A by +0.0013 (L1) / −0.0298 (P)
  vs the +0.092 correction. ⚠ Batch signature real though — malformed-TargetBC share 4.6% → 11.5/18.2% → 37.3/37.7% at the run boundaries;
  excluding them moves A by −0.012. All inclusion sensitivities A ∈ [5.035, 5.101].
  ⚠⚠ **Coherence defect disclosed:** under L1 with Park's uncorrected anchors φ = 0.9832 < 1, impossible for a zero-truncation factor.
  Correcting the anchors restores φ = 1.0429 (A 5.3861, τ 11.586). Headline NOT promoted after the fact; verdict unchanged (3.30%, +1.41 d).
  ⭐ The anchors are a ~4× bigger lever on A than the bulk fix (+0.34 vs +0.09).
  ⭐⭐ **ARRAY LENGTH IS STATIC** — m = 6 share 49.1 / 49.0 / 48.8 / 48.4 / 48.3% and mean capacity 5.228 → 5.258 sites across days
  17 → 45, while mean depth rises 3.656 → 4.550. The only moving bin (m = 2) moves AT a run boundary ⇒ artefact. ⇒ **short arrays are
  CONSTITUTIVE, not write-coupled**; ~half of all arrays were already short before day 17.
  ⚠⚠ Step 1M's "editing-tied unit loss" is not supported over days 17–45 (different assay/window, so not a direct contradiction).
  ⭐ Makes own-capacity (F1) MORE defensible — a static length distribution is what F1 needs; S₃ 0.243 → 0.391 better supported than
  "APPROXIMATE" implied, label stands until the single-cell depth-conditional shift is reconciled.
  ⚠⚠ **"996 recordable sites" (166 × 6) is wrong: mean capacity 5.23–5.26 ⇒ ≈ 870, 13% fewer.** Bears on "< 1.4% of 6-site arrays saturating".
  **Held out (direction only):** day-45 mice 4.981 vs clock-predicted 4.881 ⇒ in vivo slightly FASTER, not slower (Q0 part iv / R1.2).
  ⏳ **NEXT, each its own proposal: (1) Step 1B′ per-tape capacity** (is array length a fixed property of each TargetBC, bulk vs single-cell?
  — could reconcile Step 1M); (2) Step D; (3) Legs 1–2.
- ✅ **Step 1B′ RUN 2026-12-04** (`src/69` 19 s → `results/capacity_identity.json`, `capacity_pertape.tsv.gz` gitignored;
  `src/70` → `figures/q0_1Bp_capacity_identity.png`). Notes: "RESULT (2026-12-04): Step 1B′". 166 shared tapes.
  **ANSWER: NO — capacity is NOT a fixed property of the TargetBC.**
  **Gate A PASS decisively:** β = **0.038** [−0.011, 0.107] sites of length per site of depth (STOP at 0.50). Day 17 → 45 the mean
  tape gained **+0.859 sites of depth** and **lost 0.064 sites of length** ⇒ Step 1B's static-capacity observation is **not
  circular**, and edit-dependent truncation is capped at ~1.8% of mean capacity. Gate A′ (single cell, diagnostic) β = 0.123.
  **Gate B FAIL:** bulk vs single-cell per-tape capacity r = **0.421** (threshold 0.50; per arm 0.16–0.59); levels differ too
  (5.19 bulk vs 5.46 single cell — the read-length direction). ⇒ **P2 NOT ADMISSIBLE by the pre-set rule**; recorded, not read.
  **P1 (the answer):** $R^2_{\rm tape}$ = **0.017 / 0.030 / 0.029** at days 17 / 38 / 45 against a **reliability ceiling of 0.90**
  and total Var(m) ≈ 0.85 sites² (shuffle null 0.002; between-day r 0.74–0.89). **Within-tape SD 0.91 sites vs between-tape SD
  0.16 sites** (34× in variance). Contrast on the same tapes: mean depth spans 8-fold, mean length 1.14-fold ⇒ tape identity is
  hugely informative about RATE and nearly uninformative about CAPACITY. ⇒ by the reading rule (R² ≤ 0.3) **a real within-tape
  process exists; F1 stays APPROXIMATE; S₃ = 0.391 NOT upgraded; the engine still needs a loss/truncation model.**
  ⭐⭐ **The shape: all 166 tapes peak at m = 6 (47.3% of reads) and all 105 bimodal tapes have their second mode at EXACTLY m = 4
  (17.7%)** — none at 3 or 5. A universal two-unit event at a fixed per-molecule rate (tandem-repeat recombination, or a fixed
  molecular/read artefact — **this design cannot separate them**).
  **P3 null:** bimodality is NOT the K6 copy-called tapes (Spearman 0.108, p = 0.17; Fisher OR 1.60, p = 0.20).
  ⚠⚠ **Corrects Step 1B (same day): consequence 4 ("capacity should be a per-TargetBC property, fixed and heritable") is REFUTED**
  — do NOT put a per-tape capacity vector in the engine/simulator; the "996 → ≈ 870 recordable sites" correction stands (it is a
  marginal). Consequence 2 (F1 more defensible) SURVIVES on a narrower argument — F1 never needed within-tape constancy, only the
  independence Gate A shows — but ⚠ I was wrong to suggest the APPROXIMATE label could be lifted, and ⚠ a NEW complication appears:
  a single-cell entry's `monomer_num` is a winner-take-all consensus over a heterogeneous molecule pool, untested, direction unknown.
  ⚠ **Two design defects disclosed:** (i) Gate B is mis-ordered — with a between-tape SD of 0.16 sites, r = 0.42 is equally
  consistent with attenuation ($\rho_{\rm sc} \approx 0.2$) as with disagreement, and **I never computed single-cell reliability**;
  (ii) the split-half ceiling bounds noise in $\bar m_z$ only — it does **not** bound per-molecule truncation artefact, as I claimed.
  ✅ **Step 1B's clock numbers are untouched:** L1 estimates Pr(filled | covered), which equals Pr(X ≥ i) under exactly the
  independence Gate A verifies ⇒ A = 5.047, τ = 11.244, MARGINAL verdict all stand, whatever causes the short arrays.
  **No measured number moves.** ⏳ **NEXT, each its own proposal: (1) single-cell split-half reliability of $\bar m_z$** (minutes;
  the one number that makes Gate B readable); (2) **Step D**; (3) Legs 1–2.
- ✅ **Step 1B″ RUN 2026-12-04** (`src/71` 14 min / 64 GB → `results/capacity_within.json`; `src/72` →
  `figures/q0_1Bpp_within_cell.png`). Notes: "RESULT (2026-12-04): Step 1B″" + the AMENDMENT block. 12.4 M cell × tape units.
  **ANSWER: GENOMIC, unanimous in 5/5 arms ⇒ Justin's reading confirmed — the day-45 single-cell capacity readout IS the molecule.**
  Design: in single-cell cDNA many transcripts come from ONE genomic locus, so genomic length is constant within a cell × tape and
  any disagreement among a cell's own molecules must be technical. $\mathcal A_k$ = P(a random $k$-subset all report the same $m$);
  bounds **both computed, neither fitted** — genomic ceiling 1, technical floor $\sum_m g(m)^k$; $\Theta_k$ interpolates (0 = read
  artefact, 1 = genomic). **Gate PASS ×5** (winner vs Park's `p_m`, mismatch 0.13–0.39%, abandon at > 1%).
  **$\Theta_4$ = 0.969 / 0.994 / 0.999 / 0.999 / 0.999** (Initial / Subclone / M1 / M2 / M3) against technical floors 0.05–0.13;
  at $k$ = 2 floors are 0.35–0.44 vs observed 0.986–0.9998. Holds across $k$ = 2,3,4,6 (drift ≤ 0.006). **All molecules report one
  length in 96.8–99.9% of units.**
  ⭐ **Justin's amendment (one ARRAY per unit) implemented as PREFIX COHERENCE** — the literal "one structure per unit" forces
  $\mathcal A_k$ = 1 and destroys the statistic; a truncated read is a *prefix*, a second copy *conflicts at a shared filled site*.
  Ladder L0 → L1 (minus doublets + `k6_missing`) → L2 (minus incoherent) = headline. **It moved $\Theta$ by ~0.001** ⇒ right to
  require, demonstrably not carrying the result. Copy-like units 4.1–5.8% of multi-molecule units.
  ⚠⚠ **My pre-set reading rule was MIS-SPECIFIED and by its letter returns AMBIGUOUS 5/5.** I required "$\Psi_{\rm cell}$ within its
  null"; measured 0.052–0.106 vs shuffle nulls 0.008–0.012 (5–13×). **That was a significance test where a magnitude was needed** —
  at $n$ in the millions any cell factor clears its null. Corrected: a cell factor strong enough to pin each cell × tape to one
  length would need $\Psi_{\rm cell}$ near 1; at 0.05–0.11 it is ~10× too weak ⇒ GENOMIC stands, cell factor bounded at ~a tenth.
  Recorded rather than read past.
  ⚠⚠ **Corrects my own inference of the same day:** I argued from bulk flatness (m = 6 share 49.1 → 48.3%) that constant per-division
  contraction was excluded ~10× and tilted toward TECHNICAL. Arithmetic stands, inference did not — flatness excludes *ongoing*
  loss, not finished loss. ⇒ **the shortening is genomic, post-founder, complete before day 17, static after** = the day −11 → ~17
  window (transduction, puromycin selection, bottleneck, early expansion).
  ✅ **Four numbers I had put at risk now STAND:** Fig L writable-sites-left (0.21–0.61 at d45 vs a 6-site model's 0.98–1.16);
  Step 1M's closed-short tapes genuinely closed; **≈ 870 recordable sites** (not 996); capacity enters the engine as a
  **per-(cell, tape) constant drawn once before recording** — not the observation model, not an absorbing state.
  ✅ $S_3$ 0.391 / $S_2$ 0.537 and $A$ 5.047 / $\tau$ 11.244 unaffected; $S_3$ keeps APPROXIMATE (mark check untouched).
  ⭐ **1B′ Gate B's failure is now attributable to BULK's read-level truncation** (single cell is internally consistent to 99.9%);
  ⚠ asserted from direction, not measured. ⭐ Initial is the outlier as expected (Θ 0.969; only 82.2% untestable vs 93.6–99.6%) —
  K6-F's site-1 fragmentation in an independent statistic.
  ⏳ **NEXT, each its own proposal: (1) WHEN was it set** — the single-cell nested decomposition tape ⊃ clone ⊃ cell, declared
  inadmissible in 1B′ on a Gate B that is now undercut ⇒ **re-propose on its own merits, do NOT read it out of the 1B′ JSON after
  the fact**; a clone-level share ≈ 0 dates it before the day-3 bottleneck. (2) **Step D**. (3) Legs 1–2.
- ✅ **§G.5 "Relaxed molecular clocks" written 2026-12-05** into `notes/sciphy_notes.md` (line ~4505; root CLAUDE.md section map updated):
  close read of Thorne/Kishino/Painter 1998, Drummond et al. 2006, Drummond & Suchard 2010. Key imports: **the non-circular
  heritability test** (fit under an *uncorrelated* rate prior, read parent–child rate covariance off the **posterior** — §G.5.6);
  **CV of branch rates is the field's clocklikeness statistic** (marsupials 0.32, viral higher ⇒ our CV ≈ 0.55 envelope is a real
  regime — §G.5.7); **strict clock when the clock is relaxed puts the true rate in the 95% HPD only 3–11% of the time** (§G.5.8);
  **RLC** $r_b = r_{\rm pa(b)}\psi_b$ with $P(K_{\rm rlc}=0)$ as an explicit strict-clock test, motivated by *dense taxon sampling
  with many short related lineages* = our clones exactly (§G.5.11/12); Thorne's **rate–time rescaling move** (likelihood cancels —
  §G.5.3). ⚠⚠ **Does not port: our process saturates** (7–21% of tapes open at day 45) ⇒ late branches carry almost no rate
  information; that is the binding constraint on Step D's power. ⚠ **My two descriptive heritability designs are withdrawn**
  (increment correlation; the $\Lambda(t_s)/\Lambda(T)$ closed-form null) — §G.5.15 item 2.
- ⏳ **Step D1 PROPOSED 2026-12-05** (`notes/q0_draft.md` "PROPOSAL (2026-12-05): Step D1"). Step D splits: **D1** = is the residual
  $S_3 = 0.391$ slowdown manufactured by pooling cells of different speed? (no tree, no relatedness, no circularity); **D2** = is the
  rate heritable? (Drummond's way, inside the engine — blocked on the rate hook + a sampler). D1 mechanism: $\hat\mu_z$ is a
  capacity-censored zero-truncated MLE **pooled over cells**, so a rate mixture biases it down *more where censoring bites*
  (day 45, 7–21% open) than where it does not (day 10, 67% open) ⇒ $S_3 < 1$ with no deceleration. Estimate $\widehat{\rm CV}(r_c)$
  by moments against a **no-cell-effect parametric bootstrap** that keeps each cell's own tape set and capacity vector, then push
  simulated no-deceleration arms through `63` **unmodified** and read $S_3^{\rm het}$ (null 1.00; decisive $\le 0.50$ or $\ge 0.85$).
  Deliverables `src/73`/`src/74`. **Awaiting Justin's go — nothing written or launched.**
- ✅ **Step D1 PART A RUN 2026-12-05** (`src/73` five one-arm jobs 42 s–7.6 min, ≤ 1.9 GB → `results/percell_spread_<arm>.json`,
  `percell_rhat_<arm>.tsv.gz` gitignored; `src/74` → `figures/q0_D1a_percell_spread.png`). Notes: "RESULT (2026-12-05): Step D1 Part A".
  **ANSWER: cells differ only MILDLY — CV(r_c) ≈ 0.13 where the measurement is admissible.**
  Design: split each cell's tapes into two halves sharing no molecules, fit ϱ = log r on each, and take
  **Cov(ϱ^A, ϱ^B) = Var(ϱ)** — the noise cancels by construction, so **no noise model is used** (which matters: `37` measured the
  depth distribution UNDER-dispersed vs Poisson). Tape baselines = `63` rung R4, read from disk, never refitted.
  **Gates:** G0 our extended grid reproduces `63`'s per-tape μ̂_z to **1.6e-13**; G0b our bucket rule = `63.categories` **exactly (0)**;
  A3 fast-vs-slow ≡ random split **PASS 5/5** ⇒ the multiplicative form μ_cz = r_c μ̂_z(a) holds.
  ⭐⭐ **Subclone passes EVERY criterion: CV = 0.129 [0.118, 0.142]** (G1 perm 0.005, deciles flat 0.12–0.14, edge 0.0000,
  runaway |ϱ̂|>1 = 0.01%). **Initial's robust core agrees: 0.129 edge-excluded, 0.09–0.12 in deciles 2–10.** Two arms, 14 days apart,
  different populations, ±0.001. ⇒ **less than half the marsupial 0.32 (MORE clocklike than a mammalian alignment), and far below
  the ≈0.55 the back-of-envelope needs to manufacture the whole residual slowdown.**
  ⭐ Independent corroboration in the clean arm: Fisher route (assumes Poisson noise) vs covariance route (assumes none) agree to
  **1%** in Subclone (0.196 vs 0.198); they diverge increasingly elsewhere (Mouse3 0.245 vs 0.788).
  ⭐ No tension with `37`: CV 0.13 raises the dispersion index by only ≈0.05 (my arithmetic, not a fit).
  ⚠⚠ **NO MOUSE NUMBER IS ADMISSIBLE — power artefact.** Day 45 leaves 7–21% of tapes open ⇒ median **2** (Mouse2) / **5** (Mouse3)
  open entries per cell, ~1–2 per half; **18.3% / 14.6% of cells run away to |ϱ̂|>1 vs 0.01% in Subclone**, landing on discrete
  off-diagonal attractors (fig panel a). **Mouse2 FAILS G1** (perm V 0.0261 [0.0173, 0.0503], 21% of signal) ⇒ recorded, not read;
  Mouse3 marginal (0.0108, 7%); Mouse1 passes G1 but **A4 triggered** (deciles 0.55 → 0.14). The arm ordering
  (0.13 < 0.26 < 0.30 < 0.36 < 0.40) tracks the runaway fraction, not biology.
  ⚠⚠ **Corrections, mine:** (i) my interim reading of the Mouse3 smoke arm — "my pre-registered prediction CV < 0.3 was wrong" — is
  **WITHDRAWN**; it holds in every arm that passes its gates, and the smoke arm was the least informative, not the most.
  (ii) **the A2 edge flag did not measure what I claimed** — it catches only the extreme grid index, reading 0.0004–0.0014 in the mice
  while 15–18% of their cells sat pinned at *interior* attractors; the separating diagnostic is the |ϱ̂|>1 fraction, **added after
  seeing the figure, descriptive, in no verdict**. (iii) three defects fixed before any number was read (ϱ-grid too narrow ⇒ 21.8% at
  the boundary; Fisher floor let 1/I blow up to −4e10; decile diagnostic on the wrong estimator). (iv) a small positive G1 offset
  survives even in passing arms and grew with the wider grid (shared entry count + tape set).
  ⭐ Side finding: **between-clone rate spread EXCEEDS within-clone everywhere** (all-cells CV 0.20–0.79 vs within-clone 0.13–0.40) —
  founder prefix Λ_pre plus genuine between-clone differences; its own question.
  ⏳ **Part B proposable, with one structural change forced by this:** S₃ compares day 45 to day 10, so the artefact depends on the CV
  in **both** arms and only the day-10 one is measured ⇒ **Part B must report S₃^het as a sensitivity curve over the mice's assumed
  CV**, anchored at 0.13, not as a single number. Needs its own proposal.
- ⚠⚠ **D1 Part A DEFECT FOUND 2026-12-05 (Justin, from fig panel a): the mice's four clusters are a LIKELIHOOD
  DEGENERACY, not a measurement.** `notes/q0_draft.md` "⚠⚠ DEFECT (2026-12-05, same day)". Read-only probes +
  one profile-likelihood evaluation; **no refit, and no recorded number moves.**
  **Mechanism:** censored buckets (F/C/J/R = "depth $\ge d$") are monotone increasing in $r$ and asymptote, so a
  cell with **no exact-depth (O/P) entry** has no interior maximum. Its profile is flat to **0.004 nats above
  $\varrho\approx1$**, and the argmax is set by float noise + `37`'s parabolic refinement ⇒ every such cell lands
  on the same constant (Mouse3: median $\varrho$ **2.036**, 5–95% [1.91, 2.26], $n$=689). **Two exact entries out
  of twenty destroy it** (argmax → 0.19). Zero-open is a **cell** property ⇒ same constant in both halves ⇒ the
  four clusters: cigar at (0,0) = exact entries in both halves (the signal); (2,2) = none at all; (2,0)/(0,2) = one half only.
  **Decisive count — zero-open cells vs the recorded $|\hat\varrho|>1$:** Initial 0.00 / 1.65%, Subclone 0.01 / 0.01%,
  Mouse1 2.38 / 2.30%, Mouse2 **18.73 / 18.32%**, Mouse3 **15.77 / 14.56%**; runaway cells' median open entries = **0**
  in all four. Near-identity, not association.
  **Alternative RULED OUT:** rung-R4 baselines have **1 of 166** mouse tapes below $\hat\mu_z=1$ and **none** below 0.5
  (Initial 1.17–4.57, Subclone 1.80–12.81, Mice 0.69–10.49) ⇒ no "slow-tape lever". Its absence is why the artefact is a
  tight blob rather than a smear.
  **Consequences.** ✅ **Headline UNTOUCHED**: Subclone 0.129 [0.118, 0.142] (0.01% affected), Initial edge-excluded 0.129
  (0.00% zero-open), G0/G0b/A3, Fisher-vs-covariance 1%. 🔁 **Re-attributed**: "no mouse number admissible — power artefact"
  → "— an identified degeneracy"; Mouse2's G1 FAIL (0.0261, 21%) and Mouse3's 0.0108 now have a mechanism (zero-open survives
  a within-tape label permutation, so it manufactures exactly the covariance G1 detects). ⚠ **WITHDRAWN**: any suggestion the
  mouse CVs are *inflated and correctable* — **the net sign is not determined by inspection** (on-diagonal blob adds covariance,
  the two off-diagonal blobs subtract; Mouse2's off-diagonal population is 2× the on-diagonal: 37% of cells at 1–2 open vs 18.7%
  at none). ⇒ *inadmissible*, not *biased by x*.
  ⛔ **Filtering cannot rescue the mice**: a fast cell fills its tapes, so zero-open is enriched for the fast tail ⇒ dropping
  those cells truncates it (CV biased DOWN), keeping them substitutes a constant (sign indeterminate). Median day-45 cell has
  2–5 open tapes — the information is not there.
  ⭐ **Positive reading (an independent Q0 finding): by day 45, 16–19% of Mouse2/Mouse3 cells have NO tape at a readable
  intermediate depth** — Fig L's 7–21%-open measured per *cell*, and the concrete reason §G.5's relaxed clock does not port to
  late branches.
  ⚠ **Initial's runaways are a different, undiagnosed population** (1.65%, median 13 open vs 83 — not the plateau, which needs 0);
  not blocking, since Part B anchors on a value both clean arms give.
- ✅ **Step D1 PART B RUN 2026-12-06** (`src/75_mixture_bias.py`, job 17219833, 10 min 43 s, 2.3 GB, `-p cpu` →
  `results/mixture_bias.json`; `src/76_mixture_figs.py` → `figures/q0_D1b_mixture_bias.png`). Notes:
  "RESULT (2026-12-06): Step D1 Part B". **Deterministic quadrature — no generator, no random draws, no seed.**
  **ANSWER: pooling a mixture manufactures ~14% of the observed slowdown; faking ALL of it needs CV ≈ 0.8.**
  Design: under "rate constant in time", marginalise the F1 observation rule over a cell-rate distribution by
  quadrature (the $X\ge1$ event INSIDE the integral), calibrate $\lambda_z$ per tape so the day-10 output equals
  the real $\hat\mu_z$(Initial), push through **`37.fit` unmodified**, form $S$ exactly as `63` does.
  **Gates ALL PASS:** G0 $S_3^{\rm het}$=1.000004 at CV 0 · G1 calibration **1.4e-13** rel · G2 **1.33e-15** vs
  `37.logprob_table` on live buckets, **0** on unreachable, all six capacities · G2b fitter == `T.fit` **0.00e+00** ·
  ⭐ **G3 the harness proof: no wall + no truncation ⇒ $S_3^{\rm het}$ = 1.000000 EXACTLY at every CV** · G3a 0.9941 ≠ 1 ·
  G4 the O/P/C/F restriction moves observed $S_3$ 0.391 → **0.396** (+0.005), $S_2$ 0.537 → 0.546; full counts
  **reproduce `63` exactly** · G5 capacity consistency 100.00% (C: m=d; F: m≥6) · A1 family spread **16%** (<30%) ·
  A2 monotone 8/8.
  **Result (observed restricted $S_3$ = 0.396):** at the measured in vitro CV 0.129 → $S_3^{\rm het}$ **0.918, Φ = 0.136**;
  at Subclone all-cells 0.198 → 0.841, Φ = 0.264; **CV\* = 0.83 (lognormal) / 0.69 (gamma) = 5.4–6.4× the measured
  0.129** and 2.2–2.6× the marsupial 0.32 (§G.5.7). **DECISIVE against the artefact by the pre-set rule** (Φ ≤ 0.20 and
  CV\* ≥ 0.258), cleared even in the worst corner (gamma × day-10 CV 0.500: Φ 0.184, CV\* 0.68).
  ⭐ **B-2, the parameter-free case: for $S_2$ BOTH CVs are measured (0.129/0.129) ⇒ $S_2^{\rm het}$ = 0.959 vs observed
  0.546, i.e. mixing explains 9.1%.** ⚠ All-cells bracket (0.500/0.198) gives 20.6% ⇒ honest range **9–21% ($S_2$),
  14–26% ($S_3$)**.
  ⭐ **B-3: 94% of the manufactured slowdown is CAPACITY CENSORING, 6% zero-truncation** (97.5/2.5 at CV 0.198;
  101/−1 at CV\*). Mechanism in one line: by day 45 the true record is ≈ **13.6 write attempts into a mean capacity of
  5.36 sites** (2.5× over), so a fast cell's tapes say only "≥ capacity" and the fit listens to the slow cells.
  ⚠ **My pre-registered B-3 prediction was right in direction but the magnitude makes it moot** — truncation is ≤ 6%,
  so the "compete vs reinforce" correction flagged at proposal time changes nothing.
  ⭐ **Pre-registered expectation CONFIRMED and it removes the weak input:** day 10 is lightly censored, so its CV barely
  matters — 0.129 → 0.500 shifts CV\* only 0.828 → 0.823; day-10 spread ALONE gives $S_3^{\rm het}$ 0.998/0.996/0.991
  ⇒ **Initial's unvetted all-cells 0.500 is irrelevant.**
  **NO RECORDED NUMBER MOVES.** First-order arithmetic (a subtraction, NOT a refit): the ~2.5× slowdown becomes ~2.1×
  at CV 0.129, ~1.8× at CV 0.198 ⇒ **$S_3$ = 0.391 / $S_2$ = 0.537 stand as recorded** and "a ~2.5× slowdown survives"
  stands, with the mixture explanation now quantified instead of waved off by my envelope. A real correction needs the
  mixture inside `63`'s likelihood — its own step.
  ⚠⚠ **The day-45 CV is ASSUMED and Part A showed it is unmeasurable from these data** ⇒ the result is a REQUIREMENT
  ("the mice would need to be 5–6× more heterogeneous than the flask"), not a refutation. ⚠ $S_3$ keeps APPROXIMATE
  (mark check untouched). ⚠ J/R/X entries (9–15%) excluded from both sides; if depth-dependent, Φ would be LARGER.
  ⚠ Two defects fixed before any number was read (first submission 17219426): G0 as coded compared an ASYMMETRIC
  setup (day-10 CV 0.129/0.5 against day-45 CV 0) instead of the null, and the extended diagnostic tables carried
  `-inf` which gave `0 × -inf = nan` in the no-wall path. Headline path (`37.fit`, `37.L`) was never affected.
  ⏳ **NEXT, each its own proposal: (1) the mixture inside `63`'s likelihood** (turns Φ into an actual correction to
  $S_3$); (2) **D2** (rate heritability, Drummond's way — blocked on the rate hook + a sampler); (3) Legs 1–2.
