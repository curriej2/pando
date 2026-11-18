# Q0 — findings

## Teaching figure T1 — two ways a tape can saturate (2026-11-03)
`figures/q0_t1_two_saturation_models.png` (`src/01`). Our hard wall (one editable site, speed independent of
depth until 6) vs Park's curve read as a mechanism (speed ∝ room left). Model arithmetic only.

## Step 0 — Park's clock read through our model (2026-11-03, approved, RUN)
`src/02_step0.py` → `results/step0.json`, `figures/q0_step0_implied_rate.png`. Inputs: Park's published
$A$ = 4.9553, $\tau$ = 10.7089 d; our recorded median per-tape $\hat\mu$ (2.848 / 4.601 / 5.407 edits/tape at day
10 / 24 / 45). Pre-set Monte Carlo check of $E_N$, $\bar E$ (10⁶ draws, 5 values of μ): **PASS, worst |z| = 1.05**.

Reading rule (set before the run): $|S_3^P-0.25|<0.05$ ⇒ same slowdown, the dispute is the saturation shape;
$\ge0.8$ ⇒ decisive discrepancy. S = (mean write speed in the later window) ÷ (mean speed over days 0–10);
1 = no slowdown.

| row | day 10 | day 24 | day 45 | S₂ (10–24 d) | S₃ (10–45 d) |
|---|---|---|---|---|---|
| Park, own scale (filled sites per edited tape; saturation included) | 3.008 | 4.428 | 4.881 | 0.337 | 0.178 |
| **Park's curve read through our model** (write attempts per tape, $\mu_P$) | 2.880 | 4.819 | 5.637 | **0.48** | **0.27** |
| ours (median per-tape $\hat\mu$, edits/tape) | 2.848 | 4.601 | 5.407 | 0.44 (recorded 0.45) | 0.26 (recorded 0.25) |

**⇒ $S_3^P - S_3$ = 0.273 − 0.25 = +0.023: inside the ±0.05 band. Same slowdown.** Park's curve, read through our
hard-wall model, needs the write speed to fall to 27% (days 10–45 vs 0–10). We estimated 25%. The two analyses do
not conflict about what happened to the tapes; they disagree only about whether to call it saturation (Park's
room-left shape) or a falling write speed (our hard wall).

**What this settles and what it does not.**
- ✅ **The "4× unexplained discrepancy" scenario is dead.** Our S₃ is Park's own curve re-expressed, to 0.02.
- ⭐ **Host vs time (Q0 part iii), first read.** Every point Park fitted is **in vitro** (two single-cell anchors
  plus five bulk days, 17–45; the mice were held out). Read through our model, the *in-vitro* curve already implies
  a 10–45 d speed of 27% of the 0–10 d speed; our *in-vivo* estimate is 25%. ⇒ No sign of a host-specific
  slowdown beyond what the in-vitro curve already contains (gap 0.02). Bears directly on R1.2 ("same rate in the
  host"). ⚠ Not yet quotable: see caveats.
- ⚠ **Not independent confirmation that the slowdown is real.** Park's day-10/24 anchors come from the same
  single-cell captures as our $\hat\mu$, so agreement there is partly built in. The bulk series (days 17–45) is an
  independent assay, but in vitro. A depth or filter artefact (Q0 part ii) would bias both analyses alike ⇒
  **Legs 1–2 are still needed**, now to test whether the shared slowdown is real, not to reconcile two numbers.
- ⚠ Caveats on the 0.02: Park's curve is a pooled mean over tapes and $E_N$ is concave, so $\mu_P$ is biased low
  (direction known, size not); ours is a median tape; short arrays are untreated. All are of the order of the gap.
- ⚠ **The continuous curve $\lambda_P(t)$ is Park's exponential form, not data.** Only the window means are
  constrained by measurements; the spike near day 2.6 is an artefact of $E_P<1$ before day 2.41.
  (λ_P: 0.62 at day 3 → 0.23 at day 10 → 0.08 at day 24 → 0.014 at day 45 attempts per tape per day.)

**⇒ Q0 reframed.** (a) *Which saturation shape is right?* Testable: the two models predict different spreads of
depth across tapes at a given time, and the one-editable-site mechanism (§0.2) favours the hard wall. (b) *Is the
shared slowdown real?* Legs 1–2. (c) *Host-specific?* First read says no; re-check after (a), (b), Step 1.

## Teaching figure T2 — what S₂ = 0.48 and S₃ = 0.27 mean (2026-11-03)
`figures/q0_t2_slowdown_family.png` (`src/03`; Justin's request). Our hard-wall model at one speed to day 10,
then S × that speed, drawn on Park's axes (days × filled sites per edited tape). S = 1 overshoots Park's curve;
**S₃ = 0.27 is the factor that lands on Park's curve at day 45, S₂ = 0.48 the one that lands at day 24.** Our
median estimates sit close to those curves. One-step schedules are a simplification: a steadily falling speed
explains why S₂ (to day 24) exceeds S₃ (to day 45), and why neither one-step curve follows Park's between anchors.

## Write-up (2026-11-03)
`writeup/q0_rate.tex` → `q0_rate.pdf`: every equation used so far, explained. ⚠ Withdraws the "pooled 0.27 vs per-tape 0.25 ⇒ heterogeneity is not the cause" argument (notes/q0_draft.md, correction at the end): Park's 0.27 is a one-rate reading of a curve built from different points, so the 0.02 gap cannot be attributed.

## Step 1N — array length from `monomer_num` (2026-11-04, approved, ABANDONED by rule)

`src/04_array_length.py` + `src/05_array_merge.py`. No tape reaches $\pi_z \ge 0.9$ (median 0.60) ⇒ abandoned.
Diagnosis: on edited real reads `monomer_num` tracks called depth (m = d in 85% of junk-free Mouse3 entries); on
unedited reads it is the site count (94% read 6). ⚠ Corrects `notes/pipeline_trace.md` §3. Dead-end junk numbers
were recorded, but no verdict was drawn (`notes/q0_draft.md`).

## Read-level look and Step 1M — closed short tapes (2026-11-04, approved)

- **Reads:** an m = d entry is physically `I1 M … I_d END`. The unused units are gone, so the tape is as closed as a
  full one, yet the edit table shows it open.
- **Step 1M** (`src/06`, `src/07`; `figures/q0_step1M_closed_tapes.png`):
  - p = P/(P+C) = 0.60 at day 10, falling to ≤ 0.11 at day 45 (short arrays fill up);
  - matched-tape Δ_z median +6.6 pts (intermediate);
  - ⚠⚠ short on 40.1% of edited entries vs 7.5% of unedited, on every tape ⇒ neither framed hypothesis holds; the
    leading one is an editing-tied unit loss that usually leaves the tape open.
- **Consequence:** closed-short tapes are read as open by `37` ⇒ **S₃ = 0.25 / S₂ = 0.45 overstate the slowdown**;
  the magnitude awaits the Step 1c refit.

## Read-level teaching set (2026-11-04, approved; gitignored)

`src/08_read_atlas.py` + `src/09_read_figs.py` → `figures/reads/` and `results/read_atlas/` (real reads and barcodes;
lab-internal, NOT committed). Park's parser reproduces the winner row in 500 / 500 picks.
- Fig A: an open and a closed-short read at the same depth; both look identical in the edit table.
- Fig B: one tape through days 10 / 24 / 45.
- Fig C: edge cases. An "unparsed" row is a tape closed at depth 1.
- ⚠⚠ The atlas shows more than one molecule per cell × tape barcode in 5–23 of ~165 picks per arm ⇒ extra copies
  or doublets; quantifying this is the next proposal.

## Fig L — tape length and state across the experiment (2026-11-05, approved)

`src/10_fig_length_states.py` → `figures/q0_L_{a,b,b2,c,d,e}_*.png`, `results/length_states_summary.json`.
- **States:** open tapes fall 67% → 37% → 7–21%; closed short rises 14% → 27% → 32–48%.
- **Capacity:** writable sites left are 2.71 → 1.10 → 0.21–0.61 per tape, against a 6-site model's 3.22 → 1.62 →
  0.98–1.16 (a 1.9–4.9× over-count at day 45).
- **Per tape:** short shares are tight at day 10 (34–44%) and spread at days 24 / 45.
- **Capture:** the closed share is flat across capture quintiles.
- **L-b2** adds marginals: 6-site arrays are 61% / 60% / 41–57% of kept entries; 5-site 26% / 28% / 30–36%;
  4-site 9% / 9% / 10–19%.
- ⚠ Excluded (read-through + junk) is 7–13% of entries, not the ~2–3% stated in the proposal; it rises with time.

## Step 1D — more than one molecule per cell × tape (2026-11-05, approved, ABANDONED by rule)

`src/11_multimolecule.py` + `src/12_multi_merge.py`. The abandon rule tripped: other-clone foreign match was
50–57% in Subclone / Mouse1 / Mouse2. The "other clone" label cannot separate contamination from shared ancestry
under different ClonalBCs. Recorded, not interpreted:
- prevalence 2.4–10.3% of evaluable entries;
- day-10 flags spread evenly over tapes, mouse flags concentrated by (clone, tape);
- Δ_S < 0.6 pts in every arm.

Re-proposal pending (relatedness from the other tapes).

## Steps 1D′ / 1D″ / 1C (2026-11-05, approved; each ABANDONED by rule) and Step 1C′ (RUN, mice)

- **1D′:** κ threshold from random pairs failed, because captures are dominated by a few clones.
- **1D″:** gap rule tripped on Subclone; my p₂ estimator kept self-pairs. Unrelated-match share ≤ 11% everywhere
  (an upper bound) ⇒ contamination is not the main source.
- **1C:** small clones don't resolve below clone level.
- ⭐⭐ **1C′ (`src/17`, `src/18`, `figures/q0_step1C_clades.png`):** in all three mice, clone-wide second copies
  are inherited from the clone founder (copy-prefix ratio ≥ 2 in 79–98% of Tier A pairs; the copies predate the
  tape's first edit; mostly clone-specific; ≈ 1.5% of clone × tape combinations). Subclade gains: present but not
  dominant in Mouse3, not shown in Mouse1 / Mouse2. Details and caveats in `notes/q0_draft.md`.

## Step 1K — is a second tape molecule real? (2026-11-06, approved, RUN)

- **K1, spliced copies (`src/19`, `src/22`, `figures/q0_step1K1_chimeras.png`).** A second molecule almost never carries
  another tape's history from the same cell. The excess over the top-molecule baseline is ≤ 0.11 percentage points in every
  arm and class, against a 5-pt line for "immaterial". So cross-tape PCR chimeras do not explain the Tier A copies.
- **K2, UMI ownership (`src/20`, `src/21`).** We re-parsed every capture's BAM with Park's own parser; it reproduces his table
  exactly in 15 of 16 captures. Ownership ω is the share of a structure's UMIs on which it holds the read majority:
  ≈ 1 means a separate molecule, ≈ 0 means a PCR derivative.
  - Tier A second copies have median ω = 1.0 in all three mice, so they are separate molecules.
  - Unflagged minors that pass Park's 2-UMI filter sit at ω ≈ 0 in 92–96% of cases in the mice, so they are derivatives.
  - ω is bimodal, which makes it a threshold-free rule for whether a structure is a molecule.
- ⚠ The old UMI flag misses many separate molecules, especially in vitro. That makes earlier second-molecule prevalences
  lower bounds. Whether such a molecule is a genomic copy or an ambient/doublet one is decided by lineage (K3, to be proposed).
  Full table: `notes/q0_draft.md` "Step 1K — RESULT".
- Teaching figure (Justin's request): `src/24_fig_k2.py` → `figures/q0_step1K2_ownership.png`.
  (a) how ω is computed; (b) its bimodal distribution on Mouse3; (c) every arm; (d) the share of own-UMI second molecules
  the old flag missed: Initial 67%, Subclone 53%, mice 37–39%.
- **Follow-up (`src/25`):** what the unflagged minors are.
  - In the mice the ω ≈ 0 minors are 1-nt variants: sequencing/PCR errors.
  - Different histories that own their UMIs, the ones winner-take-all throws away: 11.5% of cell × tape entries in Initial,
    9.6% in Subclone, 3.3–4.6% in the mice. The old flag missed 19–31% of them.
  - ⚠ This corrects the earlier "67–38% missed" (panel d is regenerated).
  - ⚠⚠ New: molecules sharing T's inserts but at a different depth ("prefix") own their UMIs. They are 75% of Initial's minors
    and ~2% in the mice; the interpretation is open. `notes/q0_draft.md`.
- **Prefix-direction check (`src/26`):** cell × tape entries holding two states of one history, d and d + 1, each owning its UMIs:
  19.5% at day 10, 7.1% at day 24, 0.5–1.2% at day 45. The winner is the deeper state about half the time.
  - Fits RNA lag: older transcripts still present.
  - The depth lost, Δ̄, is 0.14 edits/tape at day 10 vs ≤ 0.008 at day 45, which is material by the pre-set rule. Correcting it
    makes the slowdown stronger; the refit (Step 1c F2) is proposed.
- ⭐ **One-edit rule adopted (Justin):** when two molecules are one edit apart, keep the deeper.
  - `figures/q0_prefix_lag.png` shows how often it changes Park's call: 10.15% of entries at day 10, 3.52% at day 24, 0.17–0.54%
    at day 45.
  - The depth it restores (Δ̄) is 0.101 / 0.035 / ≤ 0.005 edits/tape. ⚠ That is just below the pre-set materiality line, which
    corrects the earlier "material".
- ⏳ Step K3, the lineage copy caller, is proposed in `notes/q0_draft.md`.
- ⭐ **Prefix rule (Justin):** any prefix pair ⇒ keep the deeper. Even after it, genuine second molecules remain in 3.5–12.3% of
  cell × tape entries (`src/30`): mostly different from the first insert, with a median of 4–6 UMIs.
  - ⚠ 22–35% of those entries hold three or more distinct molecules, so a good part is probably foreign RNA rather than copies.
    The K3 lineage test separates the two.
- **K3-D (2026-11-09, descriptive):** `figures/q0_k3d_describe.png`.
  - **Doublets:** a clear doublet population in vitro, 11–14% of cells at f ≈ 0.5–0.6, holding about ¾ of in-vitro second-history
    entries. Few in the mice.
  - **Clone-specific recurring pairings:** carried by at least half of a clone's well-captured cells in 3–5% of testable mouse
    clone × tape pairs and about 0.5% in vitro.
  - **Levelling off:** for those pairs the share rises with UMI depth to about 0.8.
  - **The intermediate band** mixes subclade-like copies (flat), weakly expressed copies (rising) and leakage from dominant clones
    (Subclone). Details are in `notes/q0_draft.md`.
- **Doublet follow-up (`figures/q0_k3d_doublets.png`):** once real copies are discounted, high-f′ cells carry about 2× the tape
  UMIs of other cells, so they are doublets.
  - They are 14% / 8.5% of in-vitro cells, even after Park's Scrublet filter, and few in the mice.
  - Removing them (cuts 0.2–0.4) leaves the clone-specific high-share pairings essentially unchanged.
  - ⚠ **Caveat found 2026-11-11 — the panel B reference line is wrong.** R (total tape UMIs ÷ arm median) includes the second
    molecules themselves, so a non-doublet whose second molecules are co-expressed ~1:1 sits near **R ≈ 1 + f**, not 1. The f′
    figure draws only R = 1. Against 1 + f the mouse result stands. Initial's 1.85× (f′ mostly 0.5–0.6, so 1 + f′ ≈ 1.5–1.6) is
    weakened, not overturned. The per-bin comparison by f′ has not been redrawn (Justin: not yet).
- **Doublets by f alone, copies included (approved + run 2026-11-11; `src/41` → `src/42` → `figures/q0_k3d_f_doublets.png`).**
  - **Purpose.** Show that doublets persist after Scrublet without relying on f′'s copy handling.
  - **Definitions.** f = share of a cell's *recorded* tapes (≥ 1 kept edited molecule) that carry ≥ 2 kept molecules.
    R = the cell's total tape UMIs ÷ the arm's median.
  - **Pre-set rule.** Decisive if, among f ≥ 0.3 cells, median R > 1 + (their median f) + 0.3.
  - **Result.** Margins over 1 + f (no-doublet value 0):
    - Initial **+0.27, marginal** (R 1.84× vs 1.57);
    - Subclone **+0.43** (2.00 vs 1.57);
    - Mouse1 **+0.83** (2.34 vs 1.51, 327 cells);
    - Mouse2 **+1.55** (2.95 vs 1.40, **40 cells**);
    - Mouse3 **+1.22** (2.61 vs 1.39, **6 cells**).
    - Every margin except Initial's is decisive; the mouse margins rest on thin counts. The abandon rule was not triggered.
    - Cells with f < 0.3 sit at R 0.93–1.00×.
    - f ≥ 0.3 holds 14.4 / 11.2 / 2.7 / 0.6 / 0.2% of cells, the same as K3-D D1; the f histograms are identical to `src/31`'s.
  - ⚠ **Initial is marginal because 0.3 is the wrong cut in vitro.** At f 0.3–0.45 the in-vitro cells sit at **R ≈ 1, below 1 + f**,
    which looks like copies or depth rather than doublets. R rises to about 2 only from **f ≈ 0.5**, the doublet mode. The f ≥ 0.3
    median mixes the two groups.
  - ⚠ **Not defeated.** High-f cells also recover more tapes (median 110–132 vs 88–109), which fits doublets *and* deeper
    capture. Clone-mate doublets cannot raise f, so this undercounts. The 1 + f line assumes the second molecule carries as many
    UMIs as the top.
- **K4, copy flipping (`figures/q0_k4_flips.png`):** where a clone carries two copies of a tape, about 4 in 10 clone-mates report
  the other copy in Park's table (median flip rate 0.36–0.45 in every arm).
  - The copies are equally expressed, so this is sampling noise, not biology.
  - Flipped entries are 0.03–0.30% of each arm's entries, concentrated in the affected clone × tapes, where sisters then look
    unrelated.
  - A consistent single-copy rule is warranted.
- **K5a′, co-occurrence of sibling branches (`figures/q0_k5a_cooccurrence.png`):** the share of the larger branch's cells that also
  carry the smaller one separates contamination (near 0) from copies (0.8–1.0) in the mice and Subclone.
  - All K4 copy forks sit at 0.5–1.0.
  - The shuffled reference's thin tail reaches 0.6–0.8, so there is no perfectly clean gap.
  - Initial shows a continuum that is not yet interpreted.

### K6 — the MES copy filter, Mouse3 smoke test (2026-11-12; `src/43_k6_mes.py`, approved)
The rule (Justin's design): within each clone × tape × prefix node, two sibling inserts conflict when one is at least as strong (UMIs)
as the other in more than τ of the other's cells AND in at least w_min cells. Keep the largest-coverage set with no conflicts, then descend.
- **The three solvers agree exactly:** conflict-graph pieces, clique enumeration on the mutual-exclusion graph, and brute force give the
  same optimum and the same set on 352/352 node problems. The complement route is fastest; all are negligible on Mouse3.
- **Every K4 copy fork (15/15) is caught in all 24 settings.**
- At ties ½, τ 0.10, w_min 2, the filter changes the reported sequence of **1.02%** of entries and makes **0.28%** missing (no-effect value 0).
- ⚠ **τ does nothing on Mouse3.** No pair that passes the count floor scores between 0.05 and 0.33, so the count floor w_min decides.
  Raising w_min from 2 to 3 removes a third of the conflicts (overlap 0.66), almost all in nodes under 20 cells. The edit table moves by
  only 0.08 points.
- ⚠ The first blind-spot monitor (lone-branch entries, 34%) counted genuine single-cell terminal edits. It is withdrawn and a
  replacement is proposed. The other four arms wait for that go (`notes/q0_draft.md`).

### K6 on all five arms (2026-11-13; figures `q0_k6a_score_hist.png`, `q0_k6b_grid.png`)
- **The algorithm is sound.** The three solvers agree on all 20,532 node problems. Every one of the 24 settings catches all 190 K4 copy
  forks in every arm.
- **The setting is not determined by the data.**
  - The count floor w_min changes the conflict set by a third to a half (overlap 0.42–0.66 between w_min 2 and 3), mostly in nodes of 2–9 cells.
  - τ changes the missingness in Subclone (1.31 → 0.84% of entries) and Mouse2 (0.64 → 0.44%).
  - Choosing a setting needs a semi-synthetic ground truth.
- At ties ½, τ 0.10, w_min 2, the filter changes 0.66–1.14% of entries and makes 0.13–1.08% missing. Subclone is the highest on both.
- ⚠⚠ **Subclone has 1,270 suspect conflicts:** pairs of branches that each own their own cells yet are rarely seen together. Their smaller
  sides hold up to 0.69% of entries, against Subclone's 1.08% made missing. Some of these may be genuine subclades that the filter deletes.
  That would be false heritable loss (row A9). This is unresolved.
- ⚠ The blind-spot excess test failed its own control: the control entries are not matched on how common a sequence is. What remains is
  an upper bound: 0.03–0.20% of entries could be contamination from a labelled clone in the same capture.

### K6-T: choosing τ (2026-11-14; `q0_k6t_map.png`, `q0_k6t_choice.png`)
- **The decision map** plots every synthetic pair at (n = cells in the branch, p = share of those cells where the other symbol is at least
  as strong). The rule calls a copy when the point lies above p = max(τ, 2/n). Subclone's false calls cluster at p ≈ 0.15–0.35 in branches of
  10–300 cells; real copies spread up to 1.0.
- **No τ meets both targets in any arm** (copies resolved ≥ 95% and false conflicts ≤ 1%):
  - In the mice, the losing copy's small minor branches survive and cap copy resolution at about 0.88–0.95.
  - In Subclone, false conflicts fall below 1% only at τ 0.5.
- **The trade-off:** Subclone is the only arm where τ costs real missingness. Raising τ from 0.10 to 0.30 cuts its added missingness from
  1.08% to 0.63% of entries, while co-held cells resolved fall from 97% to 89%. The mice are indifferent up to τ 0.30. Initial prefers a low τ.
- The leftover flips are largest in Initial, which motivates extending K6 to remove the losing copy's minor branches.

### K6-E: an error budget, flipped vs missing (2026-11-14; `q0_k6e_budget.png`)
- A **flip** is a cell whose reported molecule (the one with the most UMIs) comes from the copy that wins in fewer cells, or, for
  contamination, from the other clone. **Missing** = a cell that had a report and lost it. Both are counted per 1,000 entries of the synthetic unit.
- **Rule's choice: τ = 0.05 (ties ½, w_min 2), marginal.** The mice are clearly best at 0.05. Initial and Subclone can't tell 0.05 from 0.10.
  ⚠ 0.05 is the bottom of the tested grid, so the true optimum may be lower.
- **Copies drive everything.** At τ 0.05 the filter removes 86–97% of copy flips in the mice and Subclone, but only 35% in Initial
  (252 → 165 per 1,000; the minor-branch leak). Raising τ to 0.30 saves little missingness and costs 18–25 flips per 1,000.
- **Contamination flips (1–8 per 1,000) barely respond to τ.** Only Subclone moves (4.2 → 2.6), so weighting copies vs contamination doesn't matter.
- K6 keeps the copy present in more cells. In 9–31% of calls that copy wins in fewer cells, and keeping it minimises missingness.
- **τ 0.01 and 0.02 added:** going below 0.05 removes at most 2.6 more flips per 1,000, while τ 0.01 adds 22–28 missing entries per 1,000 in Mouse1/2, where big clones make a 1% threshold catch stray molecules. τ 0.05 stands, with 0.02 equivalent.

### K6-M: assigning leftover small branches to a copy (2026-11-14; `q0_k6m_assign.png`, `q0_k6m_budget.png`)
- **The copy signature is real but separates only partly.** Among leftover branches of ≥ 3 cells, K6-M drops 43–66% of the losing copy's
  and 5–20% of the kept copy's own.
- **Flips vs missing, per 1,000 entries, at c = 0:** Initial loses 17 flips for +16 missing (ΔE −8.9 at λ 0.5). Mouse1 and Mouse3 gain 1.5–2.
  Mouse2 and Subclone come out slightly worse. Subclone's real-table deletion rises from 1.31% to 2.17% of entries.
- **The rule says marginal, so adopt at c = 0.** Whether to adopt in every arm or only in Initial, Mouse1 and Mouse3 is open for Justin.

Write-up of the whole copies story (Acts I–IV + K6-F): `writeup/copies.tex` (pdflatex, 19 pp).

### Copies figure set, Act I: the problem (2026-11-15; `act1_fig1_sources.png`, `act1_fig2_prevalence.png`, `act1_fig3_flipping.png`)
- **How common:** 3.3–12.3% of entries carry two or more distinct edited histories after PCR by-products and re-reads are removed.
- **What those are:** in vitro they are mostly doublet cells (61–76%). In the mice, copies the clone actually carries make up 8.7–17.5% of them; the rest are unlabelled cells, clones too small to judge, and sporadic second histories.
- **Scale:** copies are only 0.18–0.58% of all entries, but where they occur about half the cells report the "other" copy, as sampling predicts.

### Copies figure set, Act II: how K6 decides (2026-11-16; `act2_fig1_toy.png`, `act2_fig2_gallery.png`, `act2_fig3_map.png`)
- **Toy clone:** run through the production code; every number in the figure is the code's output.
- **Three real nodes:**
  - a copy, where K6 keeps the largest set of branches that can coexist;
  - genuine subclades, which never share a cell, so all are kept;
  - an Initial node with 37 branches.
- **Decision map:** 88–91% of sibling-pair directions are untested (fewer than 2 informative cells) and 6–11% are conflicts. So w_min, not τ, decides most pairs.

### Copies figure set, Act III: how K6 was tested (2026-11-16; `act3_fig1_testC.png`, `act3_fig2_testG.png`, `act3_fig3_scoring.png`)
- **Test C (planted copy):** cartoon; one real transplant (Mouse1, planted copy kept, flips 13 → 4 of 30 cells; the 4 left are 1–2-cell host branches,
  the minor-branch leak); realism vs real K4 copies (inside the windows, planted copies slightly less balanced, most in Initial); coverage of weak copies.
- **Test G (merged unrelated clones):** cartoon; relatedness guard (median agreement at chance, Subclone 0.025); a mouse unit with no false conflict and a
  Subclone false conflict. ⚠ In the Subclone example clone A's symbol sits in 18 of B's 143 cells at up to 30 UMIs, often stronger than B's own — not
  ambient-like; bears on reading Subclone's false conflicts as leakage (no number moves).
- **Scoring:** the two units cell by cell (correct / flipped / missing); tallies equal the recorded K6-E counts exactly.

### Copies figure set, Act IV: what K6 buys, costs, and leaves (2026-11-16; `act4_fig1_budget.png`, `act4_fig2_real.png`, `act4_fig3_residuals.png`)
- **Budget:** copy flips removed 86–97% (mice, Subclone), 35% (Initial) at 70–113 missing per 1,000 synthetic entries; contamination flips do not move.
- **Real tables:** the Act I example becomes one block after K6; changed 0.67–1.19% and missing 0.14–1.31% of all entries; every known copy caught.
- **What is left:** half the remaining copy flips are the small-branch leak, half are copies too weak to call; contamination 1–8 per 1,000.
  IV-3b: share of copy flips removed by co-detection — Initial removes only 39% even where both copies are usually seen together (others 91–98%),
  so its shortfall is not about weak copies.

### K6-F: why K6 underperforms on Initial (2026-11-16; `q0_k6f_fragmentation.png`)
- Site 1 is split across subclades for 57% of Initial's cells vs 4–12% in the mice (4–7× in matched clone sizes): day-10 clones descend from day-3
  founders whose tapes were often still empty, so each copy breaks into small subclade-specific branches.
- Fragmented Copy Test units carry 95% of Initial's remaining copy flips; fragmentation halves K6's removal in every arm. Initial's clone-wide units
  remove 0.70 (mice 0.92–0.98; 0.91 for hosts ≥ 20 cells) ⇒ marginal on cause.
- What is left is mostly wrong-copy cells (67–82%, every arm) ⇒ a copy-level assignment rule would help more than lowering w_min.

## Step 1c, Stages 1–2 — the refined edit table and a look before fitting (2026-11-17)
`src/61_refined_table.py` → `results/refined_<arm>.*` (per-entry tables gitignored); `src/62_refined_figs.py` → `results/refined_stage2.json`,
`figures/q0_1c_a_composition.png`, `figures/q0_1c_b_marks.png`. Full record: `notes/q0_draft.md` "RESULT (2026-11-17)".
- **Table:** Park's report and the refined report side by side for every cell × tape.
  - The refined report applies the molecule rule, prefix rule, doublet removal and K6 (½, 0.05, 2), plus a junk fallback
    placed in K6's tree.
  - Gates exact in all five arms: Step 1M's counts and K6's recorded changed / missing counts.
- **Refinement barely touches truncation:** every tape state moves < 1 pt of edited entries. The truncation record was already in Step 1M.
- ⚠⚠ **The mark check fails (decisive).**
  - Among open tapes at depth 3–4, the share that lost a unit falls from day 10 to day 45 by 21–30 pts on > 90% of tapes, and
    by 18–20 pts already at day 24 (in vitro).
  - So the F1 likelihood (each tape read at its own capacity) is not exact.
  - My lag explanation was wrong (the gap grew, 24.7 → 26.3 pts).
  - Stopped before the refit; loss needs modelling first.
- Junk: dropped-by-K6 share 0.3–1.1% (no flag); deferred counts D1/D2 < 0.25% (closed). ⚠ The "construct-type" tape label
  cannot separate a construct defect from an inherited malformed insert.

## Step 1c, Stage 3 — first estimate with each tape at its own capacity (2026-11-17)
`src/63_capacity_refit.py` → `results/capacity_refit_summary.json`; figure `figures/q0_1c_stage3_refit.png` redrawn by `src/65_fig_stage3.py` in the style of Fig T2 (separate day-24 and day-45 windows from day 10; Justin 2026-11-17). Record: `notes/q0_draft.md`
"RESULT (2026-11-17): Step 1c Stage 3".
- **Gate:** `37` re-run reproduces its recorded numbers (max deviation 4 × 10⁻⁴).
- **The slowdown.** S₃ = (days 10–45 write speed) ÷ (days 0–10 speed), median over tapes; 1 means no slowdown.
  - With closed-short tapes read as full at their own length, S₃ rises from 0.24 to **0.39 [0.36, 0.43]**, and S₂ from 0.44 to
    **0.54 [0.44, 0.71]**.
  - Truncation explains about 20% of the slowdown. A ~2.5× fall in write speed survives.
  - ⚠ Approximate: the mark check failed, so the model error is not in the intervals.
- **Checks.**
  - Refinement and the new junk rules move S₃ by ≤ 0.013.
  - The result does not depend on rung order.
  - The own-capacity model fits the open-tape share (0.94–0.97 observed/predicted); the hard wall does not at day 45 (1.21).
- ⚠ **New: the mice now disagree.** S₃ is 0.35 in Mouse1 vs 0.46–0.51 in Mouse2/3. Uninterpreted.

## Step C1 — clone-matched S: does lineage turnover create the slowdown? (2026-11-17)
`src/64_clone_matched.py` → `results/clone_matched_summary.json`, `figures/q0_C1_clone_matched.png`.
- 99% of labelled day-45 cells belong to ClonalBCs seen at day 10. Re-measuring the day-10 speed on exactly the lineages harvested
  at day 45 (each day-10 cell weighted to its clone's day-45 share) gives S₃ **0.36 [0.34, 0.39]**, against 0.41 for all labelled
  cells (own capacity).
  - Δ_comp −0.05 [−0.11, −0.00]; under the hard wall −0.04 [−0.05, +0.01].
  - ⇒ **No**: the surviving lineages were not slow editors at day 10. If anything they were slightly fast, driven by a few
    dominant clones.
- Clones that reach a mouse and clones that don't differ by 0.04 edits/tape in day-10 depth.
- Per-mouse and Subclone versions are uninformative by the pre-set ESS rule.

## Step 6C — capacity capped at 5: is site 6 behind the slowdown? (2026-11-18)
`src/66_cap5.py` → `results/cap5_summary.json`, `figures/q0_6C_cap5.png`.
- Ignoring site 6 entirely (every tape read with at most 5 usable sites) leaves the own-capacity estimate where it was.
  - S₃ 0.39 → 0.38, Δ₆ −0.009 [−0.015, −0.002]; S₂ 0.54 → 0.53.
  - Not a driver (rule: |Δ₆| < 0.05). The site-6 rate check is not triggered.
- Under the hard wall the same cap raises S₃ 0.24 → 0.30 (+0.054). That is the 5-site closed-short tapes being re-scored as full, i.e.
  part of the truncation correction leaking in, not a site-6 effect.
- Null band from 100 simulations under the model: Δ₆ −0.002 [−0.004, 0.000].
