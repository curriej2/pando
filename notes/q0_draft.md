# Q0 (draft, 2026-11-02): how much of the rate fall is saturation, artefact, and real?

High-level only — the question, the approach, the data. Not yet a proposal; no compute proposed.
Companions: `notes/claim_audit.md` (Q4, which claims depend on this), `notes/reviewer_map.md`
(§Group B, where $S_2$/$S_3$ are recorded), `notes/data_inventory_labcopy.md` (what exists on disk).

---

## 1. The question, restated

My first phrasing — *"is $S_3 = 0.25$ an artefact of unmatched sequencing depth?"* — is too narrow,
and after the F6 correction it is also the wrong shape. The quantity has at least four contributions
and the useful question separates them:

> **Of the fall in editing rate from the pre-transplant window (days 0–10) to the in-vivo window
> (days 10–45), how much is (i) saturation of the array, (ii) measurement artefact from unmatched
> sequencing depth and filter settings, and (iii) a real fall in the per-site rate — and of (iii),
> how much is host-specific rather than simply time-dependent?**

The fourth split matters because **the in-vitro arm declines too** ($S_2 = 0.45$ over days 10–24
against days 0–10, where 1 = no change). So even a large real decline is not automatically a
vivo-vs-vitro story, and the letter's current honest statement (`reviewer_map.md` line 161) turns on
exactly this.

**What changes depending on the answer.**

- If (ii) is large, every rate number we have recorded moves, and so does what we write about R1.2.
- If (iii) is non-zero after (i) and (ii) are removed, then their single-exponential
  $E(t)=A(1-e^{-t/\tau})$ is **misspecified**: it attributes to saturation a decline that is partly
  real. That biases the dates of C2, and the direction depends on the curvature between the two
  anchors — which is Q1's shape tier. ⚠ Q0 does **not** determine the sign; it determines whether
  there is anything there to find.
- If (i) accounts for essentially all of it, the clock stands as published, R1.2 gets a short
  confident answer, and Q1 shrinks to estimating a scale.

---

## 2. Step 0, which is free and should happen before anything else

⚠⚠ **The null for $S_2$/$S_3$ is not currently determined, and it decides how big Q0 is.**

Their fit is the solution of $dE/dt=(A-E)/\tau$ — a **constant rate per remaining site**, with the
whole aggregate decline produced by saturation. So what their model predicts for our ratios depends
on whether our saturation correction is the same object as theirs:

| | their curve predicts | we measured |
|---|---|---|
| $S_2$ = aggregate rate (10–24 d) ÷ (0–10 d), dimensionless, 1 = no change | 0.337 | 0.45 [0.38, 0.51] |
| $S_3$ = aggregate rate (10–45 d) ÷ (0–10 d), dimensionless, 1 = no change | 0.178 | 0.25 [0.24, 0.26] |
| either, with saturation removed from both sides | 1.000 | — |

Reading rule: if our numbers belong on the first two rows, we measured a *milder* decline than their
own model — no conflict, and Q0 is a tidying exercise. If they belong on the third row, their model
predicts 1.000 and we measured 0.25 — a 4× discrepancy, and Q0 is adjudicating a real
misspecification.

**This is settled by writing the saturation correction used for $S_2$/$S_3$ in the same symbols as
$dE/dt=(A-E)/\tau$ and seeing whether they are the same object. No data, no compute.** Everything
below should wait on it.

---

## 3. The approach, at a high level

Three legs, in dependency order.

### Leg 1 — bound the two artefact mechanisms *within* library

The depth/filter worry is really two mechanisms pulling opposite ways, which is why I could not call
the sign in `data_inventory_labcopy.md` §2:

- **(M1) entry recovery / depth-0 censoring.** A tape is observed only if it clears the UMI
  threshold. Deeper sequencing rescues marginal tapes, and marginal tapes are *shallow* tapes — we
  measured $\mathrm{corr}(\text{depth},\text{dropout}) = -0.33$ to $-0.63$. So deeper sequencing
  **lowers** apparent depth ⇒ in-vivo looks slower ⇒ biases $S_3$ **down**.
- **(M2) consensus calling.** With few UMIs on an entry, the deepest insertion can be missed. Deeper
  sequencing **raises** apparent depth ⇒ in-vivo looks faster ⇒ biases $S_3$ **up**.

Both are measurable inside a single library, with no cross-arm comparison and therefore no
confounding by arm or day:

- **1a.** Does called depth depend on per-entry capture $n_{\rm UMI}$, with a cell-level fixed
  effect absorbing the cell's true depth and overall capture? If flat above the ≥2-UMI threshold,
  **M2 is negligible** — which also makes the cheap version of Leg 2 valid.
- **1b.** Does a cell's mean called depth depend on how many tapes were recovered in that cell? This
  is M1 at the cell level, the analogue of the tape-level correlation we already have.

Leg 1 is the gate on Leg 2's cost: if 1a comes back flat, Leg 2 can be done by thinning the existing
entry table; if not, Leg 2 must re-run their caller on thinned BAMs, which is a different order of
expense.

### Leg 2 — intervene on sequencing depth, don't condition on it

⚠ **The confound the design must defeat: arm, day and sequencing depth are collinear by
construction.** Initial is the earliest *and* the shallowest (7,569–15,500 reads/cell); the mice are
the latest *and* the deepest (29,273–140,638); Subclone sits between on both. Nothing in the native
data separates them.

The fix is to generate depth variation **within** library — downsample each library along a ladder,
recompute the depth estimand at a **common** filter setting, and read the rate ratio at matched
depth. Within-library thinning is orthogonal to day and arm by construction.

⭐ **Why intervene rather than stratify.** The cheaper alternative is to compare arms within matched
strata of observed per-cell recovery. We have already paid for that lesson once: *stratifying on an
estimate does not hold the truth fixed* — a no-structure simulation still moved 14.9% → 28.2%. And
if matching is used at all it must be by **rank, not decile** (deciles inflated folds by up to 20%).
Downsampling intervenes on the covariate instead of conditioning on a downstream observable, which
is why it is worth the extra cost.

**What this design does not defeat:**

1. ⚠⚠ **Matching reads/cell does not match recorder molecules per cell.** In-vivo cells are
   transcriptionally lower-output — that is the whole of Supplementary Note 1 and the 77%
   non-recovered population — so at matched sequencing depth they still carry fewer TAPE molecules.
   ⇒ a **second matching variable is needed**: per-cell total TAPE UMIs, matched by rank.
2. ⚠ **Downsampling only goes down.** The common depth is capped by the shallowest library. If the
   depth–rate curve is still steep there, we are extrapolating. ⭐ **Pre-specified abandon
   criterion:** if the curve has not flattened at the shallowest common depth, report that and stop —
   do not extrapolate, carry wider bounds into Q1 instead.
3. ⚠ Binomial thinning of reads is not identical to having sequenced less (UMI collapse differs
   slightly). It is what CellRanger's own downsampling does, and is defensible, but it is an
   assumption and should be stated.

**Decisive readings, fixed in advance.** Flat curve in every arm ⇒ the covariate is not the
explanation, $S_2$/$S_3$ stand, Q0 closes in one line. Steep curve with the arms converging at
matched depth ⇒ our recorded numbers move and the letter changes. Steep and still rising at the
floor ⇒ inconclusive by criterion 2 above.

### Leg 3 — reconstruct their calibration (partly blocked)

How much does the held-out in-vivo day-45 point actually constrain their fit, and what free
parameters does the "rescaled bulk-amplicon series" carry? ⚠ Needs the weekly bulk series, which we
do not have — the standing ask to Jihye Park. Not on the critical path for Legs 1–2, but it is the
only route to the clock *shape*, so it serves Q1 as well.

---

## 4. Data needed

**Permission gate first.** Everything in tiers 1–2 sits in `/data1/choij10/jihye/Cancer_Lineage/`.
Read access is not permission to use; clear it with Jihye and Junhong before any of it enters an
analysis.

### Tier 1 — Leg 1 (small; one in-vitro and one in-vivo library suffices)

| item | why |
|---|---|
| `*/TAPE-from-BAM/*.csv` for ≥1 in-vitro + ≥1 in-vivo library | the only table carrying per-entry capture: `cBC, TargetBC, Site1–6, n_reads, n_UMI, monomer_num, note` |

Nothing else. Both 1a and 1b are regressions on this one table.

### Tier 2 — Leg 2

| item | why |
|---|---|
| `*/TAPE-from-BAM/*.csv`, **all** arms | the thinning substrate. Initial A1/B1/C1 · Subclone A1/A2 · Mouse1 A1–A6 · Mouse2 A9–A12 · Mouse3 A7/A8 |
| ⭐ Mouse 4 A13–A16, if usable | a **fourth in-vivo arm at its own sequencing depth** — a free extra point on the depth–rate curve, and a free replicate. Pending the "why was it excluded" question |
| `*/count_*/outs/metrics_summary.csv` | reads/cell and saturation per library: sets the ladder and locates each library on it |
| the `TAPE_10X_read2fromBAM_*` scripts | the consensus rule and the UMI threshold; also what we would re-run if Leg 1 fails |
| per-cell `TAPE_TargetBC` abundance (`features.tsv.gz` + filtered matrix) | the **second matching variable** of §3.2.1. ⚠ present in the lab CellRanger outs, **absent from the Dropbox copy** |
| a common edit-table filter setting, applied by us | the DM_Calculation sweep gives the eight settings' definitions; which were used per arm is a standing ask |
| ⏳ `molecule_info.h5` | **check first** whether the custom `TAPE_TargetBC` feature appears there — if it does, read-level thinning without touching the BAM. One of the cheapest probes on the list |
| ⚠ `possorted_genome_bam.bam` (~3.8 GB × ~28) | **only if Leg 1 fails.** Re-running their caller on thinned BAMs is a different order of cost, and a reason to hope 1a comes back flat |

### Tier 3 — Leg 3, not in hand

| item | status |
|---|---|
| ⭐ `TAPE_Amplicon_Detailed_Counts.csv`, the weekly bulk amplicon series | standing ask to Jihye Park. Also the only constraint on the clock *shape*, so it serves Q1 |
| the per-arm edit-table filter settings used for the published analysis | ask |
| documentation of the bulk-series "rescaling" in the clock fit | Methods read + ask |

---

## 5. Open items

- ⚠ Step 0 (§2) is unresolved and gates the rest.
- ⏳ Does `molecule_info.h5` carry the TAPE custom feature? Cheap, unchecked, changes Leg 2's cost.
- ⚠ P3 of `claim_audit.md` (unique patterns 75,000 → 150,000) needs the weekly library depths before
  its apparent ~4× deceleration can be read as anything.
- ⚑ Not in Q0: R1.17/§H.9.11 (capture inside the tree distance) and R1.10 (depth vs cell state).
  Both are recovery confounds, neither is helped by a better rate estimate.
