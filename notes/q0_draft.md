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

---

## PROPOSAL (2026-11-03, reworded after discussion): Q0 Step 0 — two saturation models, one curve — ✅ APPROVED + RUN 2026-11-03

*Reworded at Justin's request; the computation is unchanged from the first version. ⚠ Correction to my
first wording: S₂/S₃ are not "measured" rate falls. Both our likelihood and Park's curve include saturation;
S₂/S₃ are the slowdown left over **after our model's** saturation is accounted for, so they are model-dependent.
Teaching figure: `analyses/2026-11_q0-rate/figures/q0_t1_two_saturation_models.png`.*

**The two models.** *Ours (hard wall):* one editable site at a time (§0.2), so the next write arrives at the
same speed whatever the depth, until all $N=6$ sites are full. *Park's curve read as a mechanism (room left):*
$dE/dt=(A-E)/\tau$, i.e. speed proportional to slots remaining, slowing from day 0. Fed the same flattening
curve, Park attribute all of the flattening to saturation; our model attributes only the end of it to the wall,
and the rest to a falling write speed $\lambda$.

**Question.** If Park's fitted curve is taken as exactly right, how much must the write speed fall under *our*
model to reproduce it? Implied $S_3^P\approx$ our 0.25 ⇒ both readings describe the same data and the dispute is
only which saturation shape is right. $\approx1$ ⇒ our 0.25 cannot come from the curve's shape and must be
artefact or a real host effect. In between ⇒ the gap is Q0's target.

**Math.** Per tape $X(t)\sim\mathrm{Pois}(\mu(t))$ write attempts, $\mu(t)=\int_0^t\lambda$ (edits/tape), filled
sites $D=\min(X,N)$. Mean filled sites per tape $E_N(\mu)=\sum_{j=1}^N\Pr(X\ge j)$; per *edited* tape (Park's
convention) $\bar E(\mu)=E_N(\mu)/(1-e^{-\mu})\ge1$. Park $E_P(t)=A(1-e^{-t/\tau})$, $A$ = 4.9553 sites/tape,
$\tau$ = 10.7089 d (least squares on 7 points, `Step8a`). Translation $\mu_P(t)=\bar E^{-1}(E_P(t))$, defined for
$t>2.41$ d. $S_3^P=\frac{[\mu_P(45)-\mu_P(10)]/35}{\mu_P(10)/10}$, $S_2^P$ over 10–24 d; 1 = no slowdown. Implied
speed $\lambda_P(t)=d\mu_P/dt$. Check $E_N$, $\bar E$ against 10⁶ Poisson draws at 5 values of μ.

**What could make it wrong.** *Defeated:* comparing quantities on different scales (F6). *Not defeated:*
(i) Park's curve averages tapes of different speeds; inverting an average biases $\mu_P$ low (direction known);
(ii) short arrays (Step 1b); (iii) Park's form is impossible below 1 site per edited tape (before 2.4 d).
Abandon if the Monte Carlo check fails or the inverse is undefined at an anchor.

**Output.** Table, 3 rows (Park on its own scale · Park read through our model · ours) × day 10 / 24 / 45, $S_2$,
$S_3$; one panel of $\lambda_P(t)$ (edits·tape⁻¹·day⁻¹) vs day with our three window means as steps.
**Reading rule:** $|S_3^P-0.25|<0.05$ ⇒ same slowdown, the dispute is the saturation shape (next: which shape fits
the depth distributions); $S_3^P\ge0.8$ ⇒ decisive discrepancy (Legs 1–2 first); between ⇒ report $S_3^P-0.25$.
**What it changes downstream:** whether our engine's time-varying $\lambda(t)$ is required by Park's own data;
how Park's depth-to-day conversion errs (worst late); the R1.2 answer; how much weight Legs 1–2 carry.
Cost: seconds; Park's published A, τ and our recorded medians only.

**RESULT (2026-11-03).** Monte Carlo check PASS (worst |z| 1.05). Park's curve read through our model implies
**S₂ = 0.48, S₃ = 0.27** (ours 0.45, 0.25) ⇒ $S_3^P-S_3$ = +0.023, **inside the ±0.05 band: same slowdown; the
dispute is the saturation shape.** ⭐ Park's fitted points are all in vitro, so the first read on Q0 part (iii) is
*no host-specific slowdown beyond the in-vitro curve*. ⚠ Not independent: the single-cell anchors share our
captures, so a shared artefact is not excluded (Legs 1–2 still needed). Full write-up:
`analyses/2026-11_q0-rate/README.md`.

⚑ **Heterogeneity as an alternative to a per-tape slowdown (Justin, 2026-11-03; = Q3).** Constant-speed tapes
with *different* speeds make an *average* curve flatten (fast tapes hit the wall first) with no tape slowing.
Three forms: **(a) between tapes:** largely guarded already, since S₂/S₃ are per-tape ratios (one $\hat\mu_z$ per tape
per arm, then the median); Step 0's translation, by contrast, uses Park's *pooled* curve and is exposed. Pooled
0.27 vs per-tape 0.25 ⇒ between-tape spread is not producing the slowdown (it would push the pooled value well
below the per-tape one). **(b) short arrays:** a tape with $N_z<6$ read as $N=6$ looks like a slowing tape ⇒ the
strongest remaining form, untested ⇒ **Step 1b moved ahead of 1a** (proposed). **(c) between cells within a tape:**
untested; observed under-dispersion (0.44–0.91 of Poisson) argues against a wide mixture, but the cap also
under-disperses, so not decisive. ⚠ Correction to my wording in chat: our curves pass through Park's *curve* at
day 10 (3.008), not the Initial measurement (3.028).

⚠ **Correction to the paragraph above (2026-11-03, later; Justin's question "isn't 0.27 based on one rate?").** Yes:
Park's $S_3^P = 0.27$ inverts ONE pooled curve as if it came from one tape with one $\mu$ — fully exposed to between-tape
heterogeneity (which, at late days where nearly all tapes are edited, pushes a one-rate $S$ DOWN, by concavity of $E_N$).
Our 0.25 is per-tape and is not. My line "pooled 0.27 vs per-tape 0.25 ⇒ between-tape spread is not producing the
slowdown" is **withdrawn**: Park's 0.27 is not *our* tapes pooled (different points incl. the bulk series, a fitted
exponential form, a different denominator), so the 0.02 gap cannot be attributed to heterogeneity or anything else alone.
No recorded number moves. Replacement: the heterogeneity-only forward test (each tape its day-10 speed and $N_z$, no
slowdown, pooled the Park way, read through Step 0's inverse) — to be proposed after Step 1b. Back-of-envelope only: the
5th-percentile day-10 tape ($\hat\mu$ 2.35) at constant speed reaches ≈10.6 attempts by day 45 (≈5.9 of 6 sites), so
day-10-sized speed differences with 6-site tapes cannot hold the day-45 mean near 5; short arrays and between-cell
spread remain open. Write-up: `analyses/2026-11_q0-rate/writeup/q0_rate.tex`.

---

### PROPOSAL (2026-11-04): Step 1N — array length per tape, and tapes that stop accepting edits

*Label:* the 2026-11-03 text above calls this "Step 1b"; that label already belongs to Leg 1's M1 test
(cell-level recovery). Renamed **1N** here; "Step 1b (short arrays)" above means this step. Covers Justin's
mechanisms (1) short arrays and (3) dead-end edits (2026-11-04 list); not yet run.

**Question.** Does every one of the 166 tapes have 6 sites, and does a measurable fraction of tapes stop
accepting edits early? Both make the depth curve flatten with no slowdown in write rate. If either is
material, our $S_3 = 0.25$ is biased **down** and must be refitted with $N_z$ and $\varepsilon$ (Step 1c), and
the claim "$A = 4.96 < 6$ ⇒ rate heterogeneity" (§H.9, R1.1b) must be retracted. If neither is material,
both mechanisms drop out of Q0 and $S_3$ stands against them.

**Math.** Unit of data: an *entry* $(c,z)$ = the Step5 winner row (max $n_{\rm UMI}$) for cell $c$ and tape
$z$, read from `TAPE_raw` with `keep_default_na=False`, for cells in our EditTables and the 166 tapes.
Rows with `monomer_num` = 1 (unparsed) are excluded. For each entry:
- $m_{cz}$ = `monomer_num` (sites in the read; on a clean read this equals the array's site count,
  verified exhaustively on synthetic reads, `pipeline_trace.md` §3 box);
- $d_{cz}$ = called depth, the number of leading non-empty sites;
- the **junk** flag: a site string that is neither a designed-length insert nor read-through. Read-through
  is the ~51 nt of constant sequence left in the last site when the array-end anchor is missing; it is
  identified by the spacer `AAGAGCTCGCTGTA` and classed separately.

**(1) Array length.** $\hat N_z$ = the mode of $m_{cz}$ over junk-free entries; $\pi_z$ = the share of those
entries at the mode (consistency, 0–1). A **fixed short array** has $\hat N_z < 6$ with $\pi_z \ge 0.9$ in every
arm. **Mixed** means $\pi_z < 0.9$ (a candidate second copy under one TargetBC).

**(3) Dead ends.** A dead end leaves junk in the *last* filled site. A random read or sequencing error
leaves junk at any site. So:
- $b_T$ = the share of edited entries whose junk is terminal (%);
- $b_I$ = the share whose junk is interior, per interior site (%);
- both tabulated per arm.

Under dead ends, $b_T$ rises with editing (day 10 → 24 → 45) and exceeds $b_I$. Under technical error,
both are flat in time and roughly equal. For scale, a per-write kill probability $\varepsilon$ makes the
6-site asymptote $\sum_{j=1}^{6}(1-\varepsilon)^{j-1}$, so **$\varepsilon \approx 0.077$ alone would pull it from 6 to
4.96**, and $\varepsilon = 0.05$ to 5.30.

**What could make it wrong.**
- *Defeated:*
  - mistaking a short array for slow editing ($m$ is read from the read's structure, not from its edits);
  - a fixed contraction vs an acquired block (consistent across cells and arms vs rising with day);
  - read-through (classed separately).
- *Not defeated:*
  - **Silent dead ends** (a valid-looking insert that kills the PAM) leave no junk, so $b_T$ is a **lower
    bound** on $\varepsilon$. A null here does not exclude (3); the depth-shape test in Step 1c does.
  - Longer arrays give longer reads and more chances for error, so $b_I$ is compared **per site**, not
    per entry.
  - Capture selection (mechanism 4b) could under-represent short tapes. The mode $\hat N_z$ is robust to
    that, but entry shares are not.
- *Abandon if* fewer than 80% of tapes reach $\pi_z \ge 0.9$. In that case `monomer_num` is not a stable
  array property; stop and re-propose at the read level.

**Output.**
- Table A, 5 rows indexed by $\hat N_z \in$ {≤4, 5, 6, ≥7, mixed}. Columns: tapes (of 166) · share of
  edited entries at day 45 (%) · median day-45 $\hat\mu_z$ (edits/tape, from `37`).
- Table B, 5 rows (Initial d10, Subclone d24, Mouse1/2/3 d45). Columns: edited entries · $b_T$ (%) ·
  $b_I$ per site (%) · read-through (% of entries).
- Figure, two panels: (a) histogram of $\hat N_z$ across the 166 tapes, marker size = $\pi_z$; (b) per-tape
  $b_T$ (%) against day-matched mean depth $\bar d_z$ (sites), coloured by day.

**Reading rule.**
- *Short arrays:* the no-effect value is all 166 tapes at $\hat N_z = 6$.
  - **Decisive:** tapes with $\hat N_z < 6$ carry ≥ 5% of day-45 edited entries ⇒ Step 1c is required, and
    $S_3$ moves up.
  - Marginal: 1–5%.
  - Also report the entry-weighted mean $\hat N_z$ against both 6 and 4.96, i.e. how much of $A < 6$
    short arrays explain on their own.
- *Dead ends:* the no-effect value is $b_T \approx b_I$, flat from day 10 to day 45.
  - **Decisive:** day-45 $b_T - b_I \ge 5$ points and rising with day (implies $\varepsilon \gtrsim 0.05$, an
    asymptote ≤ 5.3).
  - Marginal: 1–5 points.

**What it changes downstream.** Whether Step 1c fits $N_z$, $\varepsilon$, both or neither. Whether the
heterogeneity-only forward test uses $\hat N_z$. Whether the "$A < N$" argument survives. Whether the
likelihood engine needs a per-tape $N_z$ and/or a "blocked" absorbing state (the same Dollo machinery as
silencing).

**Cost.** Five Slurm jobs (one per group), `-p cpu`, 16 G, under 1 h, reusing `04_funnel.py`'s loader.
Reads `/data1/choij10/jihye/Cancer_Lineage/` **read-only**. Writes the per-tape TSV to `results/`
(gitignored) and aggregate JSON plus the figure to `analyses/2026-11_q0-rate/`. ⚠ Initial failed the
fig 4 gate on 436 of 37.7M entries; it is kept, since the d10 comparison needs it, with that recorded.

**RESULT (2026-11-04): Step 1N ABANDONED by its pre-set criterion. The array-length leg is void as designed;
the dead-end leg's verdict is withheld.** `src/04_array_length.py` (5 jobs, ≤ 7.3 GB, ≤ 53 s) + `src/05_array_merge.py`;
`results/array_summary.json`; `figures/q0_step1N_array_length.png`.
- **Abandon check.** The criterion was "fewer than 80% of tapes reach $\pi_z \ge 0.9$"; **no tape reaches it.**
  Median $\pi_z$ = 0.60 and the 5th percentile 0.45: on the median tape only 60% of junk-free entries share
  one `monomer_num`.
- **What broke (diagnostic on Mouse3, 240,219 junk-free entries, not a result).** On real reads `monomer_num`
  tracks **called depth**, not array length:
  - $m = d$ in **85.3%** of junk-free entries;
  - among edited entries at depth 1–5, $m = d$ in 78.9% and $m = 6$ in only 17.0%;
  - on **unedited** entries ($d = 0$), $m = 6$ in **94.1%** (1,165 of 1,238).

  So on most edited reads, Step1a finds **no unedited monomer copies after the last insert**, and the last
  filled site runs straight into the array end.
- ⚠⚠ **Correction to `pipeline_trace.md` §3 box ("`monomer_num` on a clean read IS the array's site count").**
  That claim was verified on **synthetic** reads built from Step1a's constants, which assumed intact
  downstream monomers. It holds for **unedited** real reads and **fails for edited ones**. Consequences:
  - No recorded depth or rate number moves, because sites after the last insert read `""` either way.
  - The premise of Step 1N's array-length leg dies.
  - The molecular reason (array architecture, or the "6th-ins_trimmed" processing) is **unknown**.
- **Dead-end leg, numbers recorded and NOT interpreted.** $b_T$ = terminal junk, % of edited entries; $b_I$ =
  interior junk, % per site; no-effect value $b_T \approx b_I$.

  | arm (day) | $b_T$ | $b_I$ | $b_T - b_I$ (pts) |
  |---|---|---|---|
  | Initial (10) | 3.93 | 1.40 | 2.53 |
  | Subclone (24) | 3.99 | 1.45 | 2.54 |
  | Mouse1 (45) | 5.38 | 1.29 | 4.09 |
  | Mouse2 (45) | 3.48 | 2.24 | 1.24 |
  | Mouse3 (45) | 4.46 | 1.45 | 3.02 |

  The mechanical rule says "marginal" (day-45 mean gap 2.78 pts). The verdict is withheld for three reasons:
  - **(a)** The finding above means terminal and interior sites are not bounded by the same sequence: the
    last site ends at the exact-match array end, an interior site at a ≤2-mismatch monomer. So $b_T$ vs
    $b_I$ is not the like-for-like contrast the design assumed.
  - **(b)** The excess is flat from day 10 to day 24 (2.53 vs 2.54).
  - **(c)** Junk is **concentrated by tape**: pooled $b_T$ exceeds the median over tapes (Subclone 3.99 vs
    1.96%), and a handful of tapes sit at 30–100%. That is a construct signature, not a per-write one.

  ±1-nt strings are 67% of terminal and 90% of interior junk on Mouse3.
- **Re-proposal** (in chat 2026-11-04): array length from two readouts that do not rely on `monomer_num` on
  edited reads — the depth-6 ceiling ratio per tape, and `monomer_num` on unedited entries only. The
  dead-end leg waits for a read-level look at why $m$ falls to $d$.

**READ-LEVEL LOOK (2026-11-04, approved inspection; no statistic).** Published Mouse3 LV BAM, read-only (`samtools 1.20`).
Scripts are in `/data1/choij10/justin/scratch/readlook.{py,sh}`, outside the repo; output has cell barcodes masked.
Twelve cell × tape examples, 3 per class, each with 8–126 UMIs. All reads are 259 nt and reach the right
flank, so read length is ruled out.
- **Design, as read.** The left flank ends in key `GGA` + monomer 1. Each downstream unit is a *truncated*
  monomer `TGATGGTGAGCACG` with no key. Each insert is 7 nt = 4-nt symbol + `GGA`, i.e. it supplies the key
  that activates the next unit. The array closes with `END` = `TGATGGTGACTACATCTA`, which shares the prefix
  `TGATGGTGA` with the monomer.
  - Unedited: `M M M M M END` (6 empty sites).
  - Full: `I1 M I2 M I3 M I4 M I5 M I6 END`.
  - Open at depth 3 (m = 6): `I1 M I2 M I3 M M M END`.
- **m = d entries are a third state: `I1 M … M I_d END`.** The d-th insert sits directly against the array
  end, and the 6 − d unused units are physically absent. This is consistent across all of a cell × tape's
  UMIs (110–126 UMIs for the dominant structure), so it is the cell's molecule, not a per-molecule PCR or RT
  artefact. Minority contracted structures (2 UMIs each) do occur and look like PCR/RT stutter.
- **Consequence.** An m = d tape looks exactly like a FULL tape and is plausibly closed to further writing.
  It is not known whether `GGA`+`END` is a target, but the edit table records it as open: depth d, sites
  d+1..6 `None`, identical to a still-writable tape. Two side-effects:
  - our per-tape μ̂ treats closed tapes as slow ⇒ biased **down**, worst at late days;
  - a tape closed at d = 1 parses as `I1` alone ⇒ no monomer ⇒ `NA`×6 ⇒ "unparsed".
- **Two hypotheses, not yet separated.**
  - **(1) Pre-existing short arrays that have filled.**
  - **(3) Truncation coupled to a write**, e.g. a deletion from the active site to `END` via the shared
    `TGATGGTGA`, i.e. a dead end.

  Diagnostic counts (Mouse3, NOT a result) lean to (3). A 5-unit array at μ = 5.4 should be partly filled in
  ~37% of entries, but m = 5 entries are partly filled in only 5.5%. Against (3): unparsed rows are rare
  (≤ 0.12%) and closures rise steeply with d (d = 2: 744 → d = 5: 78,062), which a constant per-write hazard
  does not predict. ⇒ The decisive test is the joint m × d table at **day 10** (Initial), where tapes are
  mid-writing, against day 45. Proposal owed.

### PROPOSAL (2026-11-04, approved as written same day): Step 1M — closed tapes at day 10 vs day 45, matched by tape

**Question.** Are short tapes short from the start (mechanism 1: contraction at or soon after integration) or
made short during editing (mechanism 3: a write truncates the array)?
- Either way, Step 1c must treat closed tapes as closed.
- If (1), each tape gets a fixed site count $N_z$.
- If (3), each write gets a closure probability, and the engine needs an absorbing "closed" state.

**Math.**
- **Entries.** An entry is one cell × tape, the winner row, non-RT and junk-free, with `monomer_num` $m$ and
  called depth $d \le m$.
- **States.** U: $d = 0$. O: $m = 6$, $d < 6$. F: $m = 6 = d$. **C**: $m = d < 6$ (closed short). **P**:
  $d < m < 6$ (short, still open). X: $m \ge 7$.
- **$p = P/(P + C)$**, the share of short arrays still open.
  - Under (1), at day 10 ($\mu \approx 2.85$) a 5-site array has $p \approx 0.83$ and a 4-site array 0.66; a
    5-site array has $p \approx 0.37$ at day 45.
  - Under (3), $p \approx 0$ at every day.
- **Matched tapes.** $s_{z,{\rm day}} = (P + C)/(O + F + C + P)$ and $\Delta_z = s_{z,45} - s_{z,10}$, in
  percentage points, with the mice pooled. Under (1), $\Delta_z \approx 0$; under (3), $\Delta_z > 0$.
- **Also:** the modal closure depth per tape at day 10 vs day 45, and the share of unedited entries with
  $m < 6$ per arm.

**What could make it wrong.**
- *Defeated:*
  - the $m = d$ ambiguity ($m$ and $d$ are classified jointly);
  - tape-specific effects (each tape is compared with itself).
- *Not defeated:*
  - **capture bias towards shorter molecules** (closed arrays are up to 70 nt shorter) mimics (3) in $s$.
    Guard: within each arm, the closed share by quintile of cell total tape UMIs; it should not fall as
    capture rises. $p$ is immune;
  - lineage selection between days;
  - a mixture of (1) and (3), which gives an intermediate $p$;
  - (1) at integration vs early inherited contraction (within-clone unanimity; a later step).
- *Abandon if* the five states cover less than 95% of non-RT, junk-free entries, or day 10 has fewer than
  2,000 P + C entries.

**Output.**
- Table A per arm: sub-full edited entries · C, P, O (% of sub-full) · $p$ · unedited with $m < 6$ (%).
- Figure: (a) $s_{z,10}$ vs $s_{z,45}$ with the identity line; (b) modal closure depth, day 10 vs day 45.

**Reading rule.**
- $p_{10} < 0.1$ ⇒ (3) decisive; $p_{10} > 0.5$ ⇒ (1) decisive; between ⇒ a mixture.
- Median $\Delta_z \ge 10$ pts with ≥ 80% of tapes above the line ⇒ (3) decisive; the no-effect value is
  $\Delta_z = 0$.
- The capture check passes if the closed share does not fall with capture.

**RESULT (2026-11-04): Step 1M.** `src/06_closed_tapes.py` (5 jobs, ≤ 3.5 min) + `src/07_closed_merge.py`;
`results/closed_summary.json`; `figures/q0_step1M_closed_tapes.png`. No abandon: the five states cover
97.7–98.7% of kept entries; day 10 has 1.72M P + C entries.
- **Rule 1, $p = P/(P + C)$:** $p_{10}$ = **0.60** ⇒ by the pre-set rule, **"(1) decisive"**. $p$ then falls:
  0.23 (d24), 0.11 / 0.03 / 0.04 (mice). **Short arrays are mostly open at day 10 and fill up over time.**
  ⇒ A closing write (mechanism 3 as framed) is **rejected** as the main route.
- **Rule 2, matched tapes:** median $\Delta_z$ = **+6.6 pts** (IQR −6.1 to +17.5), 66% of 165 tapes above
  the line ⇒ **intermediate** (neither decisive nor no-effect). Day-10 $s_z$ is tight, 21–50% (median
  40%); day 45 spreads 3–92%. Spearman between days = 0.39.
- **Closure depth:** 5 on 162 of 163 tapes at day 10. At day 45 it is unchanged on 131, **shallower** (4) on
  31, deeper on 1 — the opposite of (3)'s prediction.
- **Capture guard** (closed share, lowest → highest capture quintile):
  - Initial 17.9 → 16.1%, Mouse1 64.9 → 59.2%, Mouse2 87.6 → 86.0% ⇒ **falls; fails the guard, at most
    a few points**;
  - Subclone rises (41.1 → 44.2%); Mouse3 is flat (82.4 → 81.8%).
  - So capture bias is too small to make the 16 → 47% rise in closed short tapes (% of edited entries), but
    it is not zero.
- ⚠⚠ **The verdict's label does not hold as worded: "(1) = short from integration" is contradicted by two
  results of this run.** My two-hypothesis framing was **not exhaustive**.
  - **(i) Unedited vs edited.** At day 10 only **7.5%** of *unedited* entries are short ($m < 6$), against
    **40.1%** of *edited* ones. A length fixed at integration would give equal shares.
  - **(ii) Every tape is affected.** Day-10 $s_z$ is ~40% on **every** tape (21–50%), not 0 or 100% as a
    length fixed in one parental line would give.
  - Population short share is flat over time: 40.1 / 39.5 / 41.8% (d10 / d24 / Mouse1), with Mouse2/3
    at 58 / 49% plausibly from lineage composition.
  - ⇒ **Leading hypothesis, untested: a unit is lost in a process tied to (early) editing, in roughly
    a third of tapes. It usually leaves the tape open, and the tape then fills to $m < 6$ sites.** Mostly
    one unit (closure at 5); a second loss accumulates by day 45 (closure at 4 on 31 tapes).
- ⚠⚠ **Effect on recorded numbers — MOVES $S_3$ (direction known, magnitude not).**
  - Our hard-wall model treats only $d = 6$ as closed. Closed-short tapes (C), read as open-but-not-writing,
    are **16.2% of edited entries at day 10, 30.4% at day 24, and 37.3 / 56.6 / 47.1% in the mice**.
  - Truly open tapes (O + P) fall from **79.2% (d10) to 42.2% (d24) to 24.5 / 8.0 / 12.3% (mice)**.
  - ⇒ the per-tape $\hat\mu$ (37) is biased **down**, most at day 45 ⇒ **$S_3 = 0.25$ and $S_2 = 0.45$
    overstate the slowdown.** Whether any slowdown survives is **open** until Step 1c refits with C as
    observed closure.
  - Also strengthens the alternative to "$A = 4.96 < 6$ ⇒ rate heterogeneity" (§H.9, R1.1b): closed short
    arrays cap depth at 4–5 sites.
  - Bears on the simulator's editing layer and the engine, both of which assume every tape has 6 open slots.

**READ-LEVEL TEACHING SET (2026-11-04, approved; illustration, no new statistic).** `src/08_read_atlas.py` <group>
pulls reads for seeded random picks (not top-UMI) from all captures of Initial / Subclone / Mouse3. All TAPE reads
are unmapped, so it uses the BAM's `'*'` region. Run time 43–81 min per group. `src/09_read_figs.py` renders.
Outputs are gitignored (real reads + barcodes; lab-internal, Justin 2026-11-04): `figures/reads/fig_A_parse_walkthrough.png`,
`fig_B_tape_over_time_{GTTGCGTGTT,TTTGGTTCAC}.png`, `fig_C_edge_cases.png`, `results/read_atlas/atlas_<group>.txt`.
- ✅ **Check:** Park's own `process_chunk`, re-run on the pulled reads, reproduces the raw-table winner row in
  **500 / 500** picks.
- **Fig A:** same tape, day 10, depth 4. The open read is 184 nt flank-to-flank and the closed-short read 156 nt
  (two 14-nt units absent). Both become `…|None|None` in the edit table.
- **Fig C:**
  - an "unparsed" row that is a tape **closed at depth 1** (`GGA M I1 END` → no monomer → `NA`×6 → all
    `None`);
  - a read-through whose anchor lost 6 nt, putting a 46-nt constant string into Site 4 as a "symbol";
  - a 6-nt (1-nt-deleted) insert followed by further normal writes, i.e. that junk did not close the tape.
- ⚠⚠ **NEW CAVEAT, seen in the atlas, not measured: more than one molecule per cell × TargetBC.**
  Example: one Mouse3 cell × tape has 30 UMIs of a closed 4-site array and 21 UMIs of a full 6-site array. They
  share insert 1 and diverge from insert 2.
  - In this hand sample, a second distinct structure with ≥ 30% of the top structure's UMIs (and ≥ 5 UMIs)
    appears in **23 / 167** Initial picks, **11 / 167** Subclone and **5 / 164** Mouse3. Many of these differ in
    `monomer_num` (5 vs 6).
  - Candidates:
    - **(a)** two copies of the tape locus (H1299 is aneuploid; a duplication after the first edit gives the
      shared prefix);
    - **(b)** doublets of clone-mates, who share early edits;
    - **(c)** contamination, unlikely at ≥ 5 UMIs.
  - Discriminators: (b) is cell-wide, i.e. many tapes at once in one cell; (a) is tape-specific and heritable
    across clone-mates.
  - **Bears on recorded numbers:** Step 1M's states come from Step5's winner-take-all (one structure per
    cell × tape). If a short and a 6-site copy coexist, "short" partly reflects which copy wins. That can move the
    40% short share and $p$. It also re-raises the "no copy-number step" construct issue (§H.9), now with direct
    evidence. Quantifying it is a proposal.

### PROPOSAL (2026-11-05, approved as written): Fig L — tape length and editing state across the experiment (plots only)

Source: Step 1M aggregates (`results/closed_<arm>.json`, `closed_pertape_<arm>.tsv.gz`). States are U / O / F / C / P /
X as in Step 1M, plus **excluded** (read-through + junk). One new piece of arithmetic, **sites left**:
- $r = m - d$ for U, O and P, and $r = 0$ for F and C; compared against our model's $r_6 = 6 - d$ (0 for F);
- $m \ge 7$ is excluded from both;
- the gap $\bar r_6 - \bar r$ (sites/tape) is the capacity the 6-site model wrongly believes is left.

Panels:
- **L-a:** stacked composition per arm (6 bars, mice separate, categorical x-axis).
- **L-b:** $m \times d$ heatmaps per arm, with the diagonal = closed.
- **L-c:** $\bar r$ vs $\bar r_6$ per arm.
- **L-d:** per-tape slope chart of $s_z$, day 10 → 24 → 45 (typical and outlier tapes labelled, not barcoded).
- **L-e:** supplementary capture check.

Footnotes:
- winner rows only (the multi-molecule caveat);
- closures at $d = 1$ are invisible (parse as `NA`);
- only captured tapes appear;
- the arms are different populations.

**RESULT (2026-11-05): Fig L built** (`src/10_fig_length_states.py`; `figures/q0_L_{a..e}_*.png`;
`results/length_states_summary.json`). Plots only; every number is from Step 1M aggregates.
- **L-a (% of parsed entries):**
  - **open** (O + P) falls from 67% (d10) to 37% (d24) to 21 / 7 / 11% (mice);
  - **closed short** rises from 14% to 27% to 32 / 48 / 41%;
  - **full** rises from 4% to 24% to 30–35%;
  - **short** (P + C) is 34% / 35% / 36, 49, 43%. A 6-site model expects 0; the unedited baseline is 7.5%.
- **L-b ($m \times d$):**
  - at day 10 the 5-site row is spread over $d$ = 1–5 (short arrays at every depth, including after a single
    edit), and by day 45 it has collapsed onto the diagonal;
  - the 4-site diagonal grows to 9–19% at day 45;
  - almost all short arrays are missing one or two units.
- **L-c (writable sites left per tape):**
  - actual: 2.71 (d10), 1.10 (d24), 0.61 / 0.21 / 0.33 (mice);
  - what a 6-site model assumes: 3.22, 1.62, 1.16 / 1.01 / 0.98;
  - the gap is 0.51–0.80 sites/tape. At day 45 the model counts **1.9–4.9× more remaining capacity than exists**.
- **L-d (per-tape short share):** day 10 is tight (10th–90th percentile 34–44%); day 24 (16–66%) and day 45
  (26–67%) are wide; the median is flat (40 → 38 → 46%). The spread appearing after day 10 fits lineage structure
  (few large clones carry particular tape states) better than a fixed per-tape propensity. **Interpretation, not
  tested.**
- **L-e:** within each arm, the closed share is flat across capture quintiles (≤ 6 pts) ⇒ not a capture artefact.
- ⚠ **Correction to the proposal:** I wrote that excluded entries (read-through + junk) were "~2–3%". They are
  **6.9% (d10), 9.5% (d24), 11.1–13.0% (mice)**, rising with time. Junk needs a written site, so excluded entries are
  plausibly more edited than kept ones, and dropping them biases the shown composition towards less-edited states.
  This is unquantified. **Bears on Step 1c:** the refit should keep junk entries at their depth, not drop them.
  The read-through rate itself was correctly recorded (≈ 0.7–1.5%); the error was in the sum.

### PROPOSAL (2026-11-05, approved as written): Step 1D — more than one molecule per cell × tape: copies, doublets or contamination?

**Question.** Does a cell × tape entry carry two distinct molecules, and why? This decides whether Step 1c and the
engine can keep the winner row, whether cells need a doublet filter, and whether the model needs copy number (which
would violate irreversibility). It also re-checks the ~40% Step 1M short share against winner-take-all.

**Math.**
- Data: all raw-table rows, our EditTable cells, the 166 tapes, keyed by CellID; clones from ClonalBC.
- Entry $e = (c, z)$: the top row $T_e$ (the Step5 winner, $u_T$ UMIs) must be clean (non-RT, no junk). $A_e$ = the
  highest-UMI clean row that is **edit-distinct** from $T_e$ ($u_A$ UMIs): at some site both carry 7-nt inserts in
  the arm's 99.95% frequency alphabet that differ at ≥ 2 nt. Single-nt errors and PCR stutter cannot produce this.
- **Length-distinct** = same inserts, different $m$; tallied separately and not flagged.
- $\varphi_e = u_A/(u_T + u_A) \in [0, 0.5]$. Flag $\delta_e = 1$ iff $u_A \ge 3$ and $\varphi_e \ge 0.2$. Grid:
  $u_A \in \{2, 3, 5\} \times \varphi \in \{0.1, 0.2, 0.33\}$.
- **Foreign match:** is $A_e$'s exact structure the top structure of another cell in the same capture (other
  clone / same clone only / none)?
- **Test D (doublets):** $g_c$ = flagged share of cell $c$'s evaluable entries. Null = shuffle flags across cells
  within (clone, tape). Statistic: share of cells above the null's 99th percentile (obs − null), plus
  Spearman($g_c$, total tape UMIs).
- **Test K (copies):** in clones of ≥ 20 cells, $h_{C,z}$ = flagged share of the clone's cells on tape $z$. Null =
  shuffle flags across tapes within each cell. Statistic: share of flags in pairs with $h \ge 0.5$, obs ÷ null.
  **Parental duplicates** = tapes flagged in ≥ 30% of entries in every arm.
- **Test S:** $\Delta_S = s(\text{all}) - s(\text{entries without an edit- or length-distinct alternative})$, in
  pts, with $s = (P + C)/(O + F + C + P)$.

**Not defeated:**
- identical copies are invisible (a lower bound);
- detection rises with capture (compare within arm; report by capture quintile);
- UMI double-counting across rows;
- clone-mate doublets look like copies within a clone (Test D separates them).

**Abandon if** ≥ 50% of flagged entries have an other-clone foreign match.

**Reading rules:**
- prevalence < 2% ⇒ negligible (winner rows OK); 2–10% marginal; > 10% ⇒ must be modelled;
- doublets ⇔ high-$g$ excess ≥ 2 pts and Spearman > 0;
- inherited copies ⇔ concentration ratio ≥ 2;
- $|\Delta_S| < 2$ pts ⇒ Step 1M stands.

**Outputs:** Table M1 (prevalence, grid, foreign match, length-distinct, $\Delta_S$); Table M2 (Tests D, K,
parental duplicates); Fig D a–c.

**RESULT (2026-11-05): Step 1D ABANDONED by its pre-set criterion.** `src/11_multimolecule.py` (≤ 4 min/group) +
`src/12_multi_merge.py`; `results/multi_summary.json`; `figures/q0_step1D_multimolecule.png` (descriptive only).
- **What tripped.** Other-clone foreign match was **50.4%** (Subclone), **53.1%** (Mouse1) and **56.8%** (Mouse2)
  against the ≥ 50% rule; Initial was 30.0% and Mouse3 36.7%.
- **What broke in the design (my error).** "Other clone" was meant to read as contamination, but it cannot separate
  contamination from **shared ancestry under different ClonalBCs**:
  - multi-integrant cells (MOI 0.3 ⇒ ~14% multi-integrants, with puromycin selecting for them; §H.9) put one
    lineage under 2+ barcodes;
  - relatives labelled separately before expansion.

  A deep ($d \ge 3$) structure matching another cell's top is almost never homoplasy, so an other-clone match
  means **contamination OR relatedness**, and the test cannot tell which.
- **Numbers recorded, NOT interpreted:**
  - flagged prevalence (u_A ≥ 3, φ ≥ 0.2): 10.3 / 7.8 / 3.4 / 2.6 / 2.4% (Initial → Mouse3), grid 1.5–12.6%;
  - length-distinct-only ≤ 0.16%;
  - Test D excess 10.3 / 10.2 / 2.2 / 0.4 / 0.1 pts;
  - Test K concentration obs/null 37 / 2.5 / 675 / (null 0) / (null 0);
  - one tape is flagged in ≥ 30% of entries in every arm; two tapes sit at 65–77% at days 10 and 45;
  - per-tape flag rates are uniform at day 10 (median 9.5%, 90th pct 10.7%) and low but tape-concentrated in
    the mice;
  - the flag rate rises with capture in every arm.
- **Test S does not depend on attributing the source:** $\Delta_S$ = +0.59 / +0.20 / +0.27 / +0.31 / +0.05 pts
  (all < 2). Removing every entry with a distinct second molecule leaves the short share unchanged. Recorded;
  whether it may be quoted is Justin's call, since the step as a whole was abandoned.
- **Re-proposal (owed):** replace the clone label with relatedness read from the OTHER 165 tapes (the disjoint
  tape split) between the cell and its matched cell, against random same-capture cells. Add a doublet-partner test:
  does a high-$g$ cell's set of second molecules match one specific other cell across many tapes?

### PROPOSAL (2026-11-05, approved as written): Step 1D′ — second molecules: own lineage or contamination?

**Flags** are unchanged from 1D. The analysis uses **deep** flagged entries ($A_e$ with ≥ 3 inserts; a chance match
between unrelated lineages ≈ $q^3 \approx 5\times10^{-6}$).
- **Match set** $M_e$: other cells of the same capture whose top structure on tape $z$ equals $A_e$ exactly.
- **Kinship** $\kappa_{cc'}$: over tapes ≠ $z$ where both cells carry a clean molecule with ≥ 2 inserts (≥ 10 such
  tapes required), the share with identical first two inserts. Strangers ≈ $q^2 \approx 3\times10^{-4}$ per tape.
- $\kappa^*$ = 99th percentile over random same-capture pairs. **Sensitivity** = share of clone-mate pairs with
  $\kappa \ge \kappa^*$.
- Classes:
  - **related match**: some $c' \in M_e$ has $\kappa \ge \kappa^*$;
  - **unrelated match**: $M_e$ non-empty, none reaches $\kappa^*$;
  - **private**: $M_e$ empty.
- **Null related share:** per entry, $|M_e|$ random same-capture cells; **lineage excess** = obs − null (pts).
- **Partner-clone test** (high-$g$ cells: $g_c$ > the 1D null 99th percentile, ≥ 5 deep flags):
  $\omega_c$ = the largest share of the cell's deep flags whose $M_e$ includes one clone $K$. Null: shuffle match
  sets within (capture, tape).

**Not defeated:**
- copies vs relative-doublets;
- ambient from clone-mates in captures dominated by one clone (the null is uniform, not abundance-weighted);
- the κ coverage requirement.

**Abandon if** sensitivity < 50% or null related share ≥ 50% in any arm.

**Reading rules:**
- unrelated ≥ 50% ⇒ contamination;
- related + private ≥ 50% and lineage excess ≥ 10 pts ⇒ lineage-borne;
- doublet excess ≥ 2 pts ⇒ doublets.

Justin, at approval: (i) why not the manuscript's distance? (κ ≈ its per-tape prefix divergence, binarised at 2
inserts, for a crisp stranger floor; the $1-\mathrm{shared}/\sqrt{L_iL_j}$ validation distance carries capture);
the tree distance is offered as a later sensitivity check. (ii) Inherited copies would need clade-level unanimity
(the A9-style test), proposed separately if 1D′ points to lineage.

**RESULT (2026-11-05): Step 1D′ ABANDONED by its pre-set criterion, on the Mouse3 test run; the other arms were not
run.** `src/13_lineage_attrib.py` (12 s on Mouse3); `results/lineage_Mouse3.json`.
- **What tripped.** Clone-mate sensitivity at $\kappa^*$ was **32% / 37% / 1.8%** (LL1 / LL2 / LV) < 50%.
- **What broke (my error).** $\kappa^*$ = the 99th percentile of *random* same-capture pairs. Park captures are
  dominated by a few clones, so > 1% of random pairs are relatives (2.1% of pairs have $\kappa \ge 0.5$ in LL1/LL2,
  41.8% in LV). The 99th percentile therefore sits inside the relatives' mode ($\kappa^*$ = 0.89–0.99).
- **The measure itself is sound.** $\kappa$ is cleanly bimodal: random pairs are 97% below 0.05 (LL1/LL2), and
  clone-mates are 97–98% at or above 0.05 (median bin ≈ 0.83).
- **Diagnostic, not a result:** 91% of matched pairs ($c$, $c' \in M_e$) have $\kappa \ge 0.5$, and 0.9% have
  $\kappa < 0.05$. The class shares printed by the run used the broken $\kappa^*$ and are **not interpretable**.
- **Re-proposal:** an analytic stranger threshold. For a pair with $n$ co-observed tapes, $\kappa$ for unrelated
  lineages ~ Binomial($n$, $p_2$)/$n$, with $p_2$ the per-tape chance that two unrelated cells share a 2-insert
  prefix (the sum of squared 2-prefix frequencies, averaged over tapes). Per-pair threshold = the Binomial upper
  tail at $10^{-3}$. Everything else unchanged.

**RESULT (2026-11-05): Step 1D″ ABANDONED by its pre-set criterion (gap rule).** `src/14_lineage_attrib2.py`
(≤ 2 min/group) + `src/15_lineage_merge.py`; `results/lineage2_*.json`; `figures/q0_step1D2_lineage.png`.
- **What tripped:** Subclone_2 gap share (random pairs with 0.05 ≤ κ < 0.5) = **6.4%** > 5%; Subclone_1 was 4.0%.
  Every other capture: gap ≤ 1.7%, clone-mate sensitivity 65–100%.
- **What broke — two things.**
  - **(1) My estimator error.** $p_2$ was the plug-in homozygosity $\sum w^2$, which includes each lineage paired
    with itself. With few independent clones it is biased up (≥ 1/(number of clones) even if all differ). Clone-
    weighted $p_2$: Initial 0.0014, Mouse3 0.027, Mouse2 0.048, Subclone 0.18, Mouse1 0.26. In Subclone and Mouse1
    the Binomial "stranger" curve peaks at κ ≈ 0.2–0.25 while the random pairs' lower mode sits at 0 (Fig D″ a).
    So the thresholds there (κ ≈ 0.32–0.41 at 100 tapes) were too high, i.e. conservative. Fix: the self-pair-free
    estimator $\sum_{i \ne j} w_i w_j 1[\text{same}] / \sum_{i \ne j} w_i w_j$.
  - **(2) Subclone is genuinely graded.** Its random pairs fill 0.05–0.5 at a roughly flat ~3×10⁻³ per bin. This is
    independent of $p_2$, which the gap rule does not use. Plausibly, subclones were picked from an already-edited
    pool, so different subclones are distant relatives. The binary related/unrelated question does not fit
    Subclone.
- **Recorded, not interpreted** (deep flagged entries; related / unrelated / private; null related):
  - Initial 291k; 16 / 0.4 / 83%; null 0.05%;
  - Subclone 323k; 55 / 10 / 35%; null 47%;
  - Mouse1 35k; 50 / 11 / 39%; null 34%;
  - Mouse2 15k; 68 / 0.3 / 31%; null 57%;
  - Mouse3 5.7k; 44 / 0.8 / 55%; null 18%.
  - Related matches with a different ClonalBC: 60–85%.
  - **Direction is known:** inflated thresholds move entries from related to unrelated, so the unrelated shares
    (≤ 11%) are **upper bounds**. No arm comes near the 50% contamination line.
- **Partner-clone test (uses no κ, only clone labels and a shuffle null):** excess of high-$g$ cells whose second
  molecules point to one lineage:
  - Initial **+63.7 pts** (4,265 high-$g$ cells; top partner = own clone in 35%);
  - Subclone **+56.2** (4,433);
  - Mouse1 **+44.0** (382);
  - Mouse3 +5.3 (32);
  - Mouse2 0 (86).

  Recorded; whether it may be quoted is Justin's call (as with $\Delta_S$ in 1D).
- **Re-proposal (owed):** the unbiased $p_2$; Subclone handled separately (graded relatedness, not binary) or dropped
  from the binary question.

### PROPOSAL (2026-11-05, approved as written; one parameter changed at build, disclosed): Step 1C — are second molecules carried by whole clades?
Trees per (clone, tape z) from the other tapes ($1 - \kappa_{\rm full}$, UPGMA). Clade statistic $\Lambda_{\max}$ (Bernoulli
in vs out) against carrier shuffles within (clone, capture quintile); Bonferroni over tested pairs. Divergence-point
test ($\delta$ = shared leading inserts of the dominant and second molecules). Doublet call as a by-product.
Held-out-tape tree check $R_z$.
- **Abandon if** $R_z > 0$ in < 80% of tested pairs in any mouse.
- **Justin's corrections at approval:** doublets are identified by the test, not removed first (agreed). Scrublet:
  the manuscript runs it per library (`expected_doublet_rate = 0.01`) plus a 15,000-gene cap. It is largely blind to
  same-type doublets in a single cell line, and its per-cell score files are **not on disk**.
- **Disclosed change at build:** $B$ = 20,000 shuffles, not 1,000. With Bonferroni over ~100 pairs, 1,000 shuffles
  cannot reach the corrected threshold.

**RESULT (2026-11-05): Step 1C ABANDONED by its pre-set criterion on the Mouse3 test; the other mice were not run.**
`src/16_clade_test.py`; `results/clade_Mouse3.json`, `clade_pairs_Mouse3.tsv.gz` (gitignored).
- **What tripped:** $R_z > 0$ in **72.2%** of 90 testable pairs (< 80%); none undefined.
- **What broke:** tree resolution in **small clones**. Clones with ≥ 91 evaluable cells pass in 88–100% of their
  pairs (5 clones, 36 pairs). Clones of 15–68 cells pass in 0–100% (median clone ≈ 50–67%): tape $z$'s early prefix
  is shared clone-wide, so sisters ≈ random clone-mates.
- **Recorded, not interpreted:**
  - 12 / 90 pairs significant;
  - **65.6% of testable pairs have ≥ 50% of the clone's cells carrying a second molecule on that tape** (a raw
    carrier share, independent of any tree);
  - among significant pairs, the median $\delta$ modal share is 1.00 vs 0.71 null, and copy-prefix sharing 45% vs
    15% null;
  - 21 doublets called (0.7% of cells).
- **Re-proposal (owed):** eligibility per pair (clone ≥ ~80 cells on $z$ and $R_z > 0$) instead of a global abandon,
  plus a tree-free whole-clone class tested by divergence-point consistency.

### Step 1C′ (re-proposal approved 2026-11-05; Tier A rule amended before the run and approved) — RESULT, three mice
`src/17_clade_test2.py` (≤ 5.5 min, ≤ 3.6 GB per mouse) + `src/18_clade_merge.py`; `results/clade2_*.json`;
`figures/q0_step1C_clades.png`. No abandon: 26 / 790 / 98 eligible Tier B pairs (Mouse3 / Mouse1 / Mouse2).
- ⭐⭐ **Tier A (clone-wide carriers, ≥ 50% of a clone's cells carry a second molecule on that tape): INHERITED
  FROM THE CLONE FOUNDER in all three mice.**
  - Copy-prefix ratio ≥ 2 in **98% (60 pairs, Mouse3), 89% (146, Mouse1), 79% (53, Mouse2)** of Tier A pairs
    (rule ≥ 50%).
  - Median copy-prefix sharing 31–33% within the clone vs 3–11% for the same tape in other clones.
  - Median carrier share 67–72% of the clone's cells; detection is incomplete, so the true share is higher.
  - **δ = 0 for essentially every carrier** (median share 1.0): the two molecules differ from the first insert on,
    so the second copy existed before that tape's first edit in the lineage.
  - **Mostly clone-specific:** only 2–3 tapes per mouse are Tier A in ≥ 3 clones (2–5 in ≥ 50% of the clones
    tested on them).
  - Scale: Tier A pairs are ≈ 1.4–1.6% of all (clone × tape) combinations in clones of ≥ 20 cells (denominator =
    clones × 166 tapes; a lower bound, since identical or undiverged copies are invisible).
- **Tier B (subclade carriers, tree from the other tapes): significant in 34.6% (9 / 26, Mouse3; rule ⇒ present,
  not dominant), 7.1% (7 / 98, Mouse2; not shown), 1.8% (14 / 790, Mouse1; not shown).** Significant clades:
  - π_in 0.63–0.75 vs π_out 0–0.04;
  - median clade = 41–56% of the clone;
  - copy-prefix ratio ≥ 2 in 67–86%;
  - Fig C a (Mouse1, a 282-cell clone): carriers form one contiguous subclade.
  - ⚠ **Mouse1's Tier B is resolution-limited:** Bonferroni over 790 pairs needs $p \le 6.3\times10^{-5}$, while
    $B$ = 20,000 gives a minimum $p = 5.0\times10^{-5}$. A pair passes only with zero exceedances, so 1.8% is a
    lower bound.
- **Doublets called:** 0.3% (Mouse3), 2.1% (Mouse1), 0% (Mouse2) of cells.
- **What it changes:**
  - ⭐ copy number is a real, inherited, mostly **clone-level** character, fixed in the founder before editing on
    that tape;
  - it affects a small share of (clone, tape) combinations (~1.5%, lower bound);
  - where present, winner-take-all can switch between copies across clone-mates, so sisters look unrelated on that
    tape (a tree-inference hazard; irreversibility violated at the level of the winner row);
  - the Step 1M short share is unaffected (Δ_S < 0.6 pts, 1D);
  - **modelling options:** (i) mask the flagged (clone, tape) combinations, or (ii) a two-array likelihood for them.
- **Not yet run:** Initial and Subclone (Subclone needs sizing; its clones reach 27,000 cells).
- **Candidate explanation, untested:** H1299 is aneuploid. Clone founders differing in chromosome copy number would
  give clone-specific sets of co-gained tapes. Testable by whether Tier A tapes co-occur across clones (tapes on
  one gained chromosome travel together).

---

### ⚠ CAVEAT on Step 1C′ (2026-11-05, found while designing the copy caller) — cross-tape chimeras were never tested

Park's `Step1a` keys UMIs by **(cell, TargetBC, parsed structure)** (`insertion_info = (TargetBC, ins_site_tuple,
monomer_num)`; `umi_counter[umi] += 1`): no per-UMI consensus, a UMI counts under every structure that one of its reads
parsed to, a single read suffices, and the only filter is n_UMI ≥ 2 per structure. Every foreign-match / kinship test so far
(1D, 1D″, 1C′) compared structures **within one TargetBC**. A PCR template switch in the ~42 nt constant to all 166 tapes
between the inserts and the TargetBC (END → spacer → B4) writes tape B's insert history onto tape A's barcode. That
artefact is (i) shared by clone-mates (B's history is inherited), (ii) different from A's history from insert 1 (δ = 0),
(iii) clone-specific — **every Tier A signature**, provided one partner tape B dominates. Arguments against: Tier A needs
φ ≥ 0.2 in ~70% of carriers, high for a chimera rate. Untested ⇒ **"inherited from the clone founder" stands only as
"something inherited is read on that barcode" until K1 runs.** No number moves yet.

### PROPOSAL (2026-11-05): Step 1K — what qualifies as a true second tape copy? (K1 chimeras, K2 UMI ownership)

**Question.** Is a secondary molecule a separate template (copy / doublet / ambient) or a PCR product of a molecule already in
the cell? If Tier A secondaries are chimeras or derivatives, the 1C′ headline and any two-array likelihood fall; if they own
their UMIs and match no other tape, the qualifying rule becomes mechanistic rather than a UMI-count threshold.

**K1 (raw CSVs, minutes).** Entry e = (cell c, tape A); S = a clean non-top structure with depth d_S ≥ 3 (chance identity of
two independent histories ~ q^3 ≈ 5e-6 per tape pair, q = 0.0170). M_cell(S) = 1 if S (sites + m) equals any structure of
another tape B ≠ A in the same cell; M_mate, M_cap the same against one random clone-mate / one random same-capture cell.
Baseline = the same indicators for the TOP structure T (a real molecule). Excess = P(M_cell | S) − P(M_cell | T), in points.
Also the top partner tape's share of matches.

**K2 (BAM '*' pass, Park's parser unmodified, per capture).** For structure s in entry e: U_s = UMIs with ≥ 1 read on s;
owned O_s = UMIs where s holds the read majority within (c, A). Ownership ω_s = |O_s|/|U_s| (0–1; no-effect baseline =
the dominant's ω ≈ 1). r_s = median reads per owned UMI (vs the dominant's). PCR derivative of A's own molecules ⇒ ω ≈ 0,
low r; separate RNA molecule ⇒ ω ≈ 1.

**What could make it wrong.** Defeats: chimeras (K1), PCR errors/derivatives (K2), without UMI thresholds. Does NOT defeat:
an early-cycle chimera can own a UMI (K1 still catches it if its partner is in the cell or capture); ambient / doublet
molecules own UMIs (handled in K3 by lineage). Abandon K2 if the dominant's median ω < 0.8 (UMI tags unusable on these
reads) or a Mouse3 capture needs > 8 h.

**Output.**
```
K1  arm      class            n_S   M_cell %  baseline(T) %  excess pts  M_mate %  M_cap %  top partner share %
    Mouse3   Tier A secondary  ...    xx.x        0.x          +xx         ...       ...       xx
    Mouse3   other flagged     ...
    (5 arms × {Tier A [mice], other flagged, unflagged minor})
K2  arm      class            n_UMI  ω median  share ω<0.5 %  r_s median (reads/UMI)  dominant r
    (same rows + "dominant")
```
**Reading rule.** K1 excess ≥ 50 pts on Tier A ⇒ Tier A is chimera-borne, 1C′ headline withdrawn; ≤ 5 pts ⇒ chimeras
immaterial; between ⇒ mixture, matched S excluded from K3. K2 Tier A ω median ≥ 0.8 ⇒ separate molecules; ≤ 0.2 ⇒ PCR
derivatives; between ⇒ mixture. **K3 (separate proposal) = the caller: copy number K_Cz as a clone-level latent from
qualifying secondaries, per-cell UMIs entering only as detection, then copy-count distributions and duplication events per arm.**

### Step 1K — RESULT (approved 2026-11-06, run as proposed): K1 + K2, all five arms

**K1 (`src/19_chimera_k1.py`, `results/k1_<arm>.json`, `figures/q0_step1K1_chimeras.png`).** Second molecules with ≥ 3
inserts. Excess = P(S matches another tape's history in the same cell) − the same for the top molecule (baseline), in
percentage points; rule: ≥ 50 pts ⇒ chimera-borne, ≤ 5 pts ⇒ immaterial.
- **Every arm and class: |excess| ≤ 0.11 pts** (≈ 45× inside the 5-pt line). Tier A: Mouse1 0 of 8,258 second molecules matched
  (excess −0.012 pts), Mouse2 3 of 6,669 (+0.015), Mouse3 2 of 2,150 (+0.046).
- No Tier A (clone, tape) pair has a majority of carriers matching another tape (0/60, 0/146, 0/53).
- Matches to a random clone-mate or same-capture cell ≤ 0.05%.
- Positive control (Mouse3): the matching code finds 100% of molecules on their own cell × tape, so these zeros are real.
- ⇒ **Cross-tape spliced copies are immaterial; the 1C′ caveat is closed for whole-history chimeras.** In-array hybrids are
  invisible to K1 and are K2's job.

**K2 (`src/20_umi_k2.py` per capture → `src/21_k2_group.py`, `results/k2_run_<capture>.json`, `results/k2_<arm>.json`).**
- **Reproduction gate.** All 16 captures re-parsed from the BAMs with Park's Step1a, unmodified.
  - 15 of 16 match the raw table exactly: every row, every n_UMI.
  - Initial_2: 418 of 4.41 M rows absent from ours (0.009%); n_UMI equal on 99.77% of shared rows. Too small to move anything;
    not chased.
- **Ownership ω** = share of a structure's UMIs on which it holds the strict read majority within (cell, tape).
  - No-effect value: ω ≈ 1 for a separate molecule (the top molecule's value); a PCR derivative of a molecule already in the
    cell sits at ω ≈ 0.
  - Rule: Tier A median ω ≥ 0.8 ⇒ separate molecules, ≤ 0.2 ⇒ PCR derivatives. Abandon if the top molecules' median < 0.8.

Shares are % of structures in each class (rows); ω bins: < 0.05 / 0.05–0.95 / ≥ 0.95.
```
arm       class            structures  ω median  ω<0.05 %  ω mid %  ω≥0.95 %  reads/owned UMI (top's)
Mouse3    top                 240,219    1.0        0.1      1.6      98.3       40
          Tier A second         2,173    1.0        0.0      1.8      98.1       31.75
          unflagged minor     114,072    0.0       96.4      0.6       3.0       35 (r_all 1)
Mouse1    Tier A second         8,537    1.0        0.1      4.0      95.9       15.5  (top 16)
          unflagged minor     497,446    0.0       94.6      0.7       4.7
Mouse2    Tier A second         6,735    1.0        0.0     10.0      90.0        3    (top 4)
          unflagged minor     133,366    0.0       92.5      1.2       6.3
Subclone  flagged second      364,783    1.0        0.0      6.7      93.2        7.5  (top 8)
          unflagged minor   1,235,548    0.0       65.3      3.4      31.3
Initial   flagged second      484,324    1.0        0.0     10.2      89.8        6    (top 6)
          unflagged minor   1,135,085    1.0       13.5      8.1      78.4
```
- **Verdict: Tier A second copies are SEPARATE MOLECULES** in all three mice: median ω 1.0, ≥ 90% at ω ≥ 0.95, reads per UMI equal
  to the top molecule's. Abandon rule not triggered (top median ω = 1.0 in every arm). In-array hybrids would share the top
  molecule's UMI and sit at ω ≈ 0; at most 0.1% of Tier A does. **With K1, the 1C′ headline (inherited clone-wide copies)
  survives both artefact tests.**
- ⭐ **ω is bimodal, which answers the "defensible rule" question.**
  - In the mice, 96–99% of every class sits at < 0.05 or ≥ 0.95, so "owns its UMIs" needs no tuned threshold.
  - In the mice the old UMI flag (≥ 3 UMIs and ≥ 20% share, `src/11`) agrees with ω for 92–96% of the structures it rejected.
  - Unflagged minors that pass Park's own ≥ 2-UMI filter are overwhelmingly PCR/sequencing derivatives: they appear in several
    UMIs but are always the minority structure inside them (r_all median 1 read).
  - ⇒ Park's n_UMI ≥ 2 filter does not separate molecules from derivatives; ownership does.
- ⚠ **Caveat, not yet interpreted: the UMI flag MISSES separate molecules, heavily in vitro.**
  - Unflagged minors with ω ≥ 0.95 vs flagged seconds:
    - Initial 890 k vs 484 k;
    - Subclone 387 k vs 365 k;
    - mice 23 k / 8.4 k / 3.4 k vs 37 k / 15.6 k / 5.8 k (Mouse1/2/3).
  - Affected recorded numbers: every second-molecule prevalence from Steps 1D–1C′ used the flag, so they are LOWER bounds on
    separate molecules (e.g. 1C′'s "≈ 1.5% of clone × tape combos"). The Tier A conclusions do not move: the classes K1/K2
    tested are unchanged.
  - ⚠ ω cannot tell a genomic copy from an ambient or doublet molecule; both own their UMIs. Why Initial's minors are mostly
    separate (78% vs 3–6% in the mice) is open: a lower UMI filter, a shallower library, real multi-copy tapes or ambient RNA
    are all possible. **Origin is decided by lineage (K3), not by ω.**
- ⇒ **K3 (own proposal):** qualifying secondary = ω ≥ 0.95 (molecule) AND carried in a lineage-consistent pattern
  (copy, clone-level latent); then copy-count distributions and duplication events per arm.

#### ⚠ Clarification of Step 1K's classes (2026-11-06, raised by Justin's question; no number moves, one claim narrowed)
- **Top T** = Step5's winner for each (cell, tape): the raw-table row with the most UMIs. Ties go to the first row in file
  order and are not broken by reads.
- **Flagged second A** = the highest-UMI clean row that is EDIT-DISTINCT from T: at some site, both inserts are in the alphabet
  and differ at ≥ 2 nt. It is flagged if it has ≥ 3 UMIs and ≥ 20% of the pair's UMIs.
- **Unflagged minor N** = the highest-UMI clean non-top row of ANY kind. It is not required to be edit-distinct, so it includes
  1-nt variants of T and T's own history at a different `monomer_num`.
- ⚠ So the 92–96% of mouse minors at ω ≈ 0 are partly rows that nobody would call a candidate copy. The claim stands only as
  narrowed:
  - **What holds:** Park's ≥ 2-UMI rows include many derivatives. Winner-take-all hides them, because derivatives rarely win,
    so they are harmless in his pipeline. They matter once winner-take-all is replaced by "keep every row".
  - **What does not follow:** that the ≥ 2-UMI floor should go.
- ⚠ Likewise, panel d's "missed" own-UMI minors are not all distinct histories. An own-UMI minor with T's inserts at a different
  m is a separate molecule but not a different record. The split by relation to T is an open check, not run.

#### Step 1K follow-up — RESULT (approved by Justin 2026-11-06): what the unflagged minors are (`src/25`, `results/k2_minor_<arm>.json`)
Descriptive check; no decision rule. N = the highest-UMI clean non-top row of each unflagged entry, classified by how it
relates to T over the sites both fill, then crossed with ω.
Each cell: share of minors / % of that relation at ω ≥ 0.95.
```
relation to T                         Initial d10    Subclone d24   Mouse1        Mouse2        Mouse3
1-nt variant                          12.6% / 9.0    66.8% / 0.9    95.4% / 0.4   93.7% / 0.4   96.6% / 0.3
prefix (same inserts, other depth)    75.0% / 92.4   24.2% / 95.7    2.2% / 98.1   1.9% / 97.7   1.3% / 98.4
edit-distinct (different history)      8.5% / 85.2    8.6% / 84.8    2.3% / 91.6   4.3% / 91.4   1.6% / 85.4
same inserts, other m                  3.9% / 20.7    0.2% / 85.5    0.0           0.1           0.0
out-of-alphabet difference             0.0            0.1            0.0           0.0           0.4 / 0.0
```
- **The ω ≈ 0 mass in the mice is 1-nt variants.** They are 94–97% of minors, and 98.6–99.2% of them sit at ω < 0.05:
  sequencing/PCR derivatives that recur in ≥ 2 UMIs. Harmless under winner-take-all; they need ownership only once it goes.
- ⚠⚠ **NEW, uninterpreted: "prefix" molecules own their UMIs.**
  - A prefix molecule carries the same inserts as T up to its own depth, but a different depth. 92–98% of them own their
    UMIs, so they are separate RNA molecules, not PCR truncations, which would share T's UMIs.
  - They are 75% of Initial's minors (786 k own-UMI), 24% of Subclone's (287 k), and 1.3–2.2% in the mice. The share falls with
    harvest day, as the editing rate does.
  - Candidate readings, not distinguished: (i) transcripts made BEFORE the tape's latest edit, still present (RNA lag);
    (ii) a second tape copy that stopped editing (closed / silenced) after duplicating; (iii) unit loss (Step 1M) on one copy.
  - Why it bears on Q0: if winner-take-all sometimes picks the shallower, older molecule, depth is biased DOWN, most at day 10,
    and S₂/S₃ move. Direction and magnitude unknown. ⇒ cheap direction check (is N shallower or deeper than T; which one
    wins), own go.
- **Corrected count of what winner-take-all discards: a DIFFERENT history that owns its UMIs** (the strongest edit-distinct
  alternative A has ω ≥ 0.95). As % of evaluable cell × tape entries:
  - Initial 11.5%, Subclone 9.6%, Mouse1 4.6%, Mouse2 3.5%, Mouse3 3.3%.
  - The old flag missed 19 / 24 / 29 / 31 / 28% of these, mostly because A had < 3 UMIs (75–94% of the unflagged).
  - ⚠ Not every one is a genomic copy (ambient / doublet ⇒ K3).
- ⚠⚠ **CORRECTION to the K2 RESULT above and to fig panel d (first version).**
  - "Unflagged minors with ω ≥ 0.95 vs flagged: Initial 890 k vs 484 k …" and panel d's "flag missed 67 / 53 / 39 / 37 / 38%"
    counted ANY own-UMI minor row, mostly prefix molecules (Initial 786 k of 890 k). The rows were counted correctly, but read
    as "separate molecules the flag missed", which overstated the different histories it missed by about 2–3.5×.
  - The figure's panel d is regenerated with the corrected count. "1D–1C′ prevalences are lower bounds" still holds,
    at 19–31% missed.
  - The open "why is Initial different" question is answered: its minors are mostly prefix molecules.

#### Prefix-direction check — spec fixed before the run (Justin's go, 2026-11-06), `src/26_prefix_direction.py`
- **Rows tested.** Every evaluable entry (clean top T). Over ALL its clean non-top rows, keep the "own-UMI prefix" rows: shared
  filled sites identical to T, depth ≠ d_T, ω ≥ 0.95.
- **Per arm:**
  - % of entries with ≥ 1 such row;
  - of those, % where a row is DEEPER than T (the winner is the shallower molecule), % SHALLOWER only, % both;
  - for the deeper case: (d_T, d_deep) counts; share of n_UMI ties with T (the winner was then decided by file order); median
    n_UMI(deep)/n_UMI(T); share with T closed (m_T = d_T);
  - **Δ̄** = Σ (d_deepest own-UMI prefix − d_T) over entries with a deeper row ÷ all evaluable entries, in edits per tape;
    against mean d_T.
- **Reading rule.**
  - Mostly deeper ⇒ winner-take-all keeps the OLDER, shallower molecule and biases depth down. Mostly shallower ⇒ it keeps the
    current state; the prefix rows are older transcripts or stalled copies and do not bias depth.
  - Materiality, from `37`'s fit (μ(10) = 2.85, μ(45) = 5.41): raising μ(10) by 0.1 edits/tape lowers S₃ by ≈ 0.02.
    ⇒ Δ̄(day 10) − Δ̄(day 45) ≥ 0.1 is material for Q0, < 0.03 immaterial.
  - Note the sign: a day-10 downward bias, once corrected, makes the slowdown STRONGER, the opposite direction to truncation.

#### Prefix-direction check — RESULT (`results/k2_prefix_<arm>.json`)
Own-UMI prefix row = all shared inserts identical to the winner T, a different depth, ω ≥ 0.95.
```
arm (day)        entries with one   deeper / shallower / both   gain   loser/winner UMIs   UMI tie   T closed   Δ̄ (edits/tape)   mean d_T
Initial (10)          19.5%            58 / 41 / 2 %             +1          0.50             6.0%      0.0%        0.143           2.79
Subclone (24)          7.1%            55 / 44 / 1 %             +1          0.50             8.3%      0.0%        0.047           4.38
Mouse1 (45)            1.2%            51 / 48 / 0.3 %           +1          0.56            13.1%      0.1%        0.008           4.85
Mouse2 (45)            0.47%           44 / 56 / 0.5 %           +1          0.50            11.0%      0.3%        0.003           5.01
Mouse3 (45)            0.74%           47 / 52 / 0.9 %           +1          0.60            13.5%      0.1%        0.004           5.04
```
(gain = median depth step of the deepest own-UMI prefix over T; loser/winner = median n_UMI ratio; every prefix row was found
in the K2 tables.)
- **Direction is close to 50/50.** Winner-take-all is not biased toward the older molecule per se. Two states are present (d and
  d + 1, almost always one edit apart), and the winner is the one with more UMIs; the loser has about half as many.
- **Signature fits RNA lag best:**
  - the share falls 16–40× from day 10 to day 45, tracking the editing rate;
  - the step is one edit;
  - T is open (not closed) in 99.7–100% of the deeper cases, which argues against unit loss on the winner.
  - Not excluded: a second copy that is one edit behind (lineage test = K3).
- **Materiality by the pre-set rule: MATERIAL.** Δ̄(day 10) − Δ̄(day 45) = 0.143 − ≤ 0.008 ≈ 0.14 edits/tape (≥ 0.1).
  - Back-of-envelope on `37`'s medians, mean-depth shift treated as a μ shift (not a fit):
    S₃ 0.257 → ≈ 0.23; S₂ 0.44 → ≈ 0.39 (the day-24 shift 0.047 included).
  - ⇒ correcting the lag makes the slowdown STRONGER, opposite to truncation. Do not quote; the refit is the number.
- **Caveats on Δ̄:**
  - It is a LOWER bound on lag, since it needs both states captured; a cell holding only the old transcript is invisible.
  - It is the "deepest molecule" correction. If the deeper molecule belongs to a second copy rather than the current state of
    the same tape, it is the wrong correction.
  - UMI ties (6–13.5% of deeper cases) were settled by file order.
- ⇒ **Proposal amendment for Step 1c(a)** (needs a go): add fit F2 = F1 with each entry's depth taken from its deepest own-UMI
  prefix molecule. Then F1 − F0 = truncation, F2 − F1 = lag, each reported against the same gate.

#### ⭐ DECISION (Justin, 2026-11-06): the one-edit rule
Two qualifying molecules (≥ 2 UMIs, ω ≥ 0.95) with all shared inserts identical and depths differing by ONE ⇒ keep the DEEPER, drop
the shallower. Reason: the deeper state is the tape's DNA at harvest.
- **Prevalence** (`src/27_fig_prefix.py` → `figures/q0_prefix_lag.png`): the call changes in 10.15% of entries at day 10, 3.52% at
  day 24, 0.17–0.54% at day 45. Steps of ≥ 2 edits (11–19% of the deeper cases) are outside the rule.
- ⚠ **CORRECTION to the materiality verdict above.** "MATERIAL" used Δ̄ over any step (0.143). Under the adopted one-edit rule,
  Δ̄ = 0.101 (d10) / 0.035 (d24) / 0.002–0.005 (d45), so Δ̄(d10) − Δ̄(d45) ≈ 0.096. That falls BETWEEN the pre-set lines (≥ 0.1
  material, < 0.03 immaterial): just below material. The back-of-envelope S₃ shift shrinks from ≈ −0.03 to ≈ −0.02. Still a
  reason to include it in the Step 1c refit (as F2 = the one-edit rule), not a headline.

#### ⭐ DECISION (Justin, 2026-11-06): the prefix rule (extends the one-edit rule)
If one structure is a prefix of the other (all shared inserts identical, ANY depth step), keep the deeper; the shallower adds no
information. I also treat identical inserts at a different `monomer_num` as covered (flagged to Justin).

#### Check — RESULT: genuine second molecules after removing prefixes (`src/30_genuine_seconds.py`, `results/k2_genuine_<arm>.json`)
Genuine = clean non-top row, n_UMI ≥ 2, ω ≥ 0.95, not prefix-related to the top. Counted over ALL rows of each entry.
```
arm (day)        entries with a genuine   of which: different   ≥ 5 UMIs   median UMIs   UMIs ÷ top's   δ = 0   ≥ 2 genuine different
                 second (% of entries)     history (edit-dist.)   (% entr.)  (strongest)   (median)      (%)     histories (% of those)
Initial (10)          12.28                    11.97                7.50         6           0.58          86.6        35.0
Subclone (24)          9.88                     9.71                5.41         5           0.57          71.4        22.1
Mouse1 (45)            4.81                     4.62                2.03         4           0.62          75.1        21.7
Mouse2 (45)            3.69                     3.58                1.73         4           0.62          64.2        26.1
Mouse3 (45)            3.49                     3.32                1.66         5           0.67          66.9        24.1
```
(1-nt variants that own their UMIs: ≤ 0.5% of entries. Every row was found in the K2 tables.)
- **NOT essentially zero.** 3.3–12.0% of cell × tape entries carry a second molecule with a different history that owns its UMIs.
  - These agree with the strongest-alternative count (3.3–11.5%); counting every row adds ≤ 0.5 pts.
  - They are not weak: median 4–6 UMIs, about 0.6× the top's; ≥ 5 UMIs in 1.7–7.5% of entries.
  - Mostly δ = 0 (64–87%), i.e. different from insert 1. That is consistent with a copy, or with RNA from ANOTHER clone; not with
    clone-mate RNA.
- ⚠ **22–35% of these entries hold ≥ 2 genuine different histories**, i.e. ≥ 3 distinct molecules on one tape in one cell.
  - Two copies plus lag cannot make that, so a substantial part of the signal is likely FOREIGN (ambient RNA / doublets) or ≥ 3
    copies.
  - ⇒ Prevalence alone does not answer "copy or foreign". The clone-structure test (K3 Stages 1–2) does.
  - 1C′'s inherited copies were ≈ 1.5% of clone × tape combinations; the cell-level share they explain is not yet computed.

### PROPOSAL (2026-11-06): Step K3 — which second molecules are a second COPY of the tape? (lineage caller)

**Question.** For each (clone C, tape z): does the clone carry two genomic copies of z (K_Cz = 2), or are its cells' second
molecules foreign (ambient RNA, doublets)?
- The call decides which molecules enter the tree data: two arrays, one array, or the lineage-consistent one instead of Park's
  UMI winner.
- It also gives the copy-number distribution and the duplication events per arm (Justin's question).
- **If K = 2 is rare** (≤ 2% of powered clone × tape): masking those combinations suffices.
- **If K = 2 is common** (> 5%): the two-array likelihood is needed.

**Inputs per cell c, tape z** (after K1, K2 and the one-edit rule).
- *Qualifying molecules*: clean, n_UMI ≥ 2, ω ≥ 0.95; one-edit prefix pairs collapsed to the deeper.
- **Y_cz** = 1 if ≥ 2 qualifying molecules remain that are EDIT-DISTINCT (≥ 2 nt at a site, both in the 99.95% alphabet).
- **U_cz** = UMIs on qualifying molecules.
- **δ_cz** = the first site at which the two histories differ (δ = 0: different from insert 1).
- Cells failing 1C′'s doublet rule (≥ 5 multi-molecule tapes, mostly not lineage carriers) are removed. Clones = ClonalBC, which
  is independent of the tapes.

**Stage 1: is the carrier count above the foreign floor?** Pairs (C, z) with n_C ≥ 20 cells evaluable on z.
- **Foreign rate.** ε_{k,z} = P(Y = 1) for capture k and tape z under one copy (dimensionless, per cell × tape). Estimated as the
  MEDIAN over clones (≥ 20 cells) of capture k of the clone's carrier rate on z. This is robust while fewer than half the clones
  carry a copy of z (1C′: ≈ 1.5% of combinations).
  - Tapes whose median exceeds 3× the capture's median over tapes are marked "parental candidates". For them ε is the capture's
    median over all tapes.
- **Test.** k_Cz = Σ_c Y_cz against Poisson-binomial(ε_{k(c),z}); one-sided p.
- **Call threshold.** p ≤ 1 / N_test, an ABSOLUTE budget of ≤ 1 expected false call per arm (the house criterion, §0a).
- **Detection model**, for power and fit only, not for the test:
  - under K = 2, P(Y = 1) = 1 − (1 − ε)(1 − π(U_cz; φ));
  - π(U; φ) = P(X ≥ 2 and U − X ≥ 2), with X ~ Binomial(U, φ);
  - φ ∈ (0, 0.5] = the minority copy's expected share of the tape's UMIs. Label-free, and it uses the ≥ 2-UMI floor exactly.
  - φ̂ by maximum likelihood on called pairs.
  - **Powered** = P(call | K = 2, φ = 0.3) ≥ 0.8, computed from the clone's own U's. Unpowered pairs are UNDETERMINED, not K = 1.

**Stage 2: is the second history inherited, not foreign?** On Stage-1 calls.
- **δ = 0 in ≥ 80% of carriers.** A copy that predates the tape's first edit differs from insert 1, whereas foreign RNA from
  CLONE-MATES shares the clonal prefix (δ ≥ 1).
- **Copy-prefix ratio ≥ 2**, as in 1C′:
  - observed = share of random carrier pairs (400) whose second molecules share their first δ + 1 inserts;
  - null = the same for carriers on z in OTHER clones of the arm;
  - this is what defeats ambient RNA from other clones.
- Both ⇒ **K = 2**. Stage 1 called but Stage 2 failed ⇒ "foreign excess", reported separately.

**Stage 3: subclade gains (K varies within a clone).** Pairs with n_C ≥ 80.
- Tree from the OTHER 165 tapes, which breaks the circularity of reading relatedness from tape z.
- For each clade of m cells within a clone of n, with k carriers in the clone: the carriers inside the clade, j ~ Hypergeometric
  (n, k, m) under "no clade structure".
- Exact tail, so no permutation is needed. This removes 1C′'s resolution floor (Mouse1 needed p ≤ 6.3×10⁻⁵ with B = 20,000).
- Bonferroni over clades × pairs, at ≤ 1 expected false per arm.
- δ ≥ 1 is ALLOWED here: a copy made after editing began shares the prefix up to the duplication. Clade concentration in a tree
  built from other tapes is the origin evidence.

**Selection rule produced** (per cell × tape):
- **K = 2:** keep both molecules and assign each to copy A or B by its first-insert family (two arrays; a missing copy is
  dropout).
- **K = 1 (powered):** keep the molecule consistent with the clone's family on z, even when it is not the UMI winner. The swap
  rate is reported.
- **Undetermined:** keep Park's winner (after the one-edit rule), flagged.
- **Parental tapes** (K = 2 in ≥ 50% of powered clones): two arrays arm-wide.

**What could make it wrong.**
- **Defeated:** PCR derivatives (ω), cross-tape chimeras (K1), RNA lag (one-edit rule; Y requires edit-distinct), ambient RNA
  from other clones (ε floor and the other-clone null), cell-level capture depth (detection model), circularity (ClonalBC for
  Stages 1–2, a held-out tree for Stage 3).
- **Not defeated:**
  1. Copies duplicated after editing began but carried clone-wide (δ ≥ 1, whole clone) fail Stage 2's δ rule. Clone-level K = 2
     counts are therefore LOWER bounds.
  2. Homotypic doublets and clone-mate ambient RNA can, in a deeply structured clone, concentrate in a clade (Stage 3).
     Mitigation: the doublet filter, and requiring ≥ 3 carriers.
  3. ε̂ is biased up on tapes copied in many clones (handled by the parental flag); ×1.5 and ×0.67 sensitivity runs are reported.
  4. φ is assumed constant within a clone.
  5. Clones under 20 cells are uncallable; their share of cells is reported.
- **Abandon / re-propose if:**
  - the positive control fails: < 80% of 1C′ Tier A pairs with ratio ≥ 2 (231 in the mice) called K = 2;
  - ε̂ is unstable: median |log₂| ratio between random halves of the clones > 1;
  - the detection model misfits: median observed / predicted carriers on called pairs outside 0.8–1.25. Calls are then kept, but
    the K = 1 vs undetermined split is withdrawn.

**Output.**
```
Table 1 (per arm)  clones≥20 (cells covered %) | (C,z) tested | powered | K=2 called (Stage 1 / +Stage 2) | foreign excess
                   | expected false | Tier A recovered x/231 | parental tapes | median φ̂ | obs/pred carriers
Table 2 (per arm)  clones by number of K=2 tapes among powered tapes: 0 | 1 | 2 | 3 | ≥4   (+ mean tapes per cell, 166 + K=2)
Table 3 (per arm)  entries: two arrays % | lineage swap (Park's winner inconsistent) % | undetermined %
Table 4 (per arm)  Stage 3: pairs eligible | subclade gains called | median clade share of clone | δ distribution
Figure             (a) K=2 tapes per clone, per arm; (b) tape × clone call matrix (parental vs clone-specific);
                   (c) power: P(call) vs n_C and φ at observed U
```

**Reading rule.**
- **Prevalence:** K = 2 ≤ 2% of powered pairs ⇒ mask; > 5% ⇒ two-array likelihood; between ⇒ either, decided on Table 3's swap
  rate.
- **Events:**
  - a parental tape that recurs in all arms ⇒ one duplication in the parental line;
  - clone-specific calls ⇒ founder-level events (reported per 100 clones tested);
  - Stage 3 calls ⇒ events during the experiment;
  - the same tape sets recurring across clones ⇒ aneuploidy candidate (descriptive).
- **Swap rate ≥ 1% of entries** in K = 1 clone-tapes ⇒ Park's winner rows carry lineage noise worth correcting in the tree data.

**Cost.** Minutes per arm from the existing K2 tables. Subclone/Initial need ≤ 128 GB, by K2's sizing. Stage 3 needs trees for
clones ≥ 80 cells (1C′ built them in ≤ 5.5 min per mouse; Subclone to be sized on its largest clone first). Deliverables:
`src/28_k3_caller.py <arm>`, `src/29_k3_merge.py`; per-cell calls gitignored.

### PROPOSAL (2026-11-06, RESTATED — supersedes the K3 text above where they differ): Step K3, the lineage copy caller

**Why ambient RNA can, and mostly cannot, make genuine seconds** (Justin asked).
- **How it gets in.** Cells lyse during dissociation; their polyadenylated RNA, tape transcripts included, floats in the suspension.
  Each droplet encloses a cell plus some of that fluid. Ambient molecules are captured on the same bead and get the droplet's cell
  barcode and their OWN UMI, so they own their UMIs (ω ≈ 1) and carry another cell's whole history. Typical 10x ambient share is a
  few % of UMIs, higher after tissue dissociation (the mouse arms).
- ⚠ **Why the 2-UMI floor mostly blocks it.** One ambient molecule = one UMI. To reach n_UMI ≥ 2 the droplet must catch ≥ 2 ambient
  molecules of the same tape with the SAME history. That is plausible only when the capture's ambient pool is dominated by one
  history (a large clone dominating the capture) and implausible in a diverse capture (Initial: ~8,000 clones).
- **Predictions.** Ambient seconds cluster at 2–3 UMIs; the same foreign history recurs in cells of MANY clones of a capture; it
  matches the top history of the capture's dominant clone; and it should be rarer in Initial.
- **The data do not look mostly ambient.** Median 4–6 UMIs; the most prevalent arm is Initial, the most diverse. So the earlier
  "probably foreign" leaned on ambient more than the UMI argument allows. The ≥ 3-molecule entries are better candidates for
  doublets or ≥ 3 copies; doublets still need an in-vitro check (1C′ ran the doublet call on the mice only).
- **Cross-cell PCR chimeras** (another cell's history spliced onto this cell's barcode during pooled PCR) inherit this cell's UMI
  ⇒ ω ≈ 0 ⇒ already removed by ownership, as K1/K2 showed for cross-tape chimeras.

**Data rules applied first** (decided):
- molecule rule: n_UMI ≥ 2, ω ≥ 0.95, clean;
- prefix rule (any depth step, and identical inserts at another m) ⇒ keep the deeper.
Per cell c, tape z:
- **G_cz** = the genuine molecules left;
- **Y_cz** = 1 if G_cz holds ≥ 2 molecules with different histories (≥ 2 nt at a shared site, alphabet);
- **U_cz** = UMIs on G_cz;
- **δ_cz** = the first site where the two strongest histories differ.
Clones = ClonalBC, which is independent of the tapes.

**Stage 0 — doublet filter (all five arms).** A heterotypic doublet shows genuine seconds on MANY tapes at once. A cell is called a
doublet if Y = 1 on ≥ 5 tapes and ≥ 50% of those are not lineage carriers (1C′'s rule), with the expected count under the arm's
per-tape Y rates as the yardstick. Doublets are removed before Stages 1–3. Reported: the doublet rate per arm, the share of Y = 1
entries they held, and the share of ≥ 3-molecule entries they held.

**Stage 1 — more carriers than background?** (C, z) with n_C ≥ 20 cells evaluable on z.
- **Background.** ε_{k,z} (capture k, tape z) = P(Y = 1) under one copy, from ambient RNA, missed doublets or anything else. It is
  estimated as the median over capture k's clones of the clone carrier rate on z. Capture-specific, because ambient pools are.
- **Test.** carriers k_Cz vs Poisson-binomial(ε); one-sided p; call if p ≤ 1/N_test (≤ 1 expected false call per arm).
- **Parental flag.** A tape whose median rate exceeds 3× the capture median over tapes takes ε from the capture median over tapes.
- **Detection model**, for power and fit only. Under two copies, P(Y = 1) = 1 − (1 − ε)(1 − π(U; φ)), with
  π(U; φ) = P(X ≥ 2 and U − X ≥ 2), X ~ Bin(U, φ), and φ ≤ 0.5 = the minority copy's UMI share. A pair is powered if a φ = 0.3 copy
  would be called with probability ≥ 0.8; unpowered pairs are UNDETERMINED.

**Stage 2 — is the second history inherited, not foreign?** On Stage-1 calls; three criteria, all required for K = 2.
- (i) **δ = 0 in ≥ 80% of carriers.** The copy predates the tape's first edit; clone-mate RNA would share the clonal prefix.
- (ii) **Copy-prefix ratio ≥ 2**, as in 1C′: carrier pairs whose second molecules share their first δ + 1 inserts, vs the same on z
  in other clones.
- (iii) **NEW, the ambient test: foreign-match share < 50%.** Foreign-match = the carrier's second history (depth ≥ 3) EXACTLY equals
  the top history of a cell of ANOTHER clone in the same capture; chance identity ≈ q³ ≈ 5×10⁻⁶. A copy's history is clone-specific;
  an ambient one is another clone's top.
- Calls failing any criterion = "foreign excess", reported with which criterion failed.

**Stage 3 — copies gained during the experiment.** Clones with n_C ≥ 80.
- Tree from the other 165 tapes (held out).
- For each clade (m cells of n, with k carriers in the clone), carriers inside j ~ Hypergeometric(n, k, m).
- Exact tail; Bonferroni over clades × pairs at ≤ 1 expected false per arm; ≥ 3 carriers.
- δ ≥ 1 is allowed, since a copy made after editing began shares the prefix up to the duplication.

**Selection rule, what-could-go-wrong, abandon rules, outputs, reading rule, cost:** as in the first K3 text, with these
additions:
- abandon also if Stage 0 calls > 10% of cells in any arm (the doublet model is wrong);
- Table 1 gains a "doublets removed" column and a "foreign excess by failed criterion" column;
- a Stage-0 table: doublet rate, share of Y = 1 entries and of ≥ 3-molecule entries removed.

### PROPOSAL (2026-11-09): K3-D — DESCRIPTIVE look at doublets and fork carrier shares (no calls, no thresholds)
Supersedes both K3 texts above as the next step (Justin: simple pairing test; look at the data before choosing a calling method).

**Question.** What do (i) the per-cell share of tapes with a genuine second history and (ii) the clone-level recurrence of a
pairing ("fork") actually look like?
- Bimodal shapes ⇒ simple cut-offs are defensible.
- Continuous shapes ⇒ the calling method must model detection or subclades.

**Definitions** (after the molecule rule n_UMI ≥ 2, ω ≥ 0.95, and the prefix rule; per cell c, tape z):
- **U_cz** = UMIs on the qualifying molecules (count).
- **Y_cz** = 1 if ≥ 2 remain with different histories.
- **Fork** of the two strongest structures = their shared prefix up to the first differing site δ, plus the unordered pair of inserts at
  that site. Later edits are ignored, so prefix-extended descendants carry the same fork.
- **f_c** = Σ_z Y_cz ÷ (tapes recovered in c), a proportion.
- For a clone C (≥ 20 cells) and tape z, the **modal fork** F = the fork carried by the most cells of C.
- **Carrier share** s(C, z; u) = (cells of C with U_cz ≥ u carrying F) ÷ (cells of C with U_cz ≥ u). Reported at u = 2, 6, 10, 20
  (u = 2: every evaluable cell).
- **Q** (diagnostic only) = the share of OTHER clones' cells, same captures, holding any molecule on F's branch (prefix-compatible
  with the carriers' consensus second structure).
- **Shuffled reference** = second molecules permuted among carriers WITHIN capture × tape. This keeps each capture's pool and carrier
  rate but breaks the clone association; recompute s.

**Output.**
- Fig D1: histogram of f_c per arm (log count), marking the expected singlet (3–12%) and heterotypic-doublet (~60–80%) positions; f_c vs
  tapes recovered.
- Fig D2: histogram of s at u = 10 over (C, z) with ≥ 20 such cells, observed vs shuffled, per arm; 1C′ Tier A pairs marked.
- Fig D3: s vs u for pairs grouped by s(u = 10) in thirds, to show whether detection rises with U as the binomial predicts.
- Table: pairs per arm, the share of pairs with s(10) in [0, 0.1), [0.1, 0.5), [0.5, 1]; median Q per band; shuffled max s.

**Reading guide** (descriptive; no calls made):
- D1: a second mode well above the singlet mass ⇒ a doublet cut at the valley. No mode ⇒ doublets are not separable by this
  statistic.
- D2: observed mass at high s, absent from the shuffled reference ⇒ clone-level copies are discrete, and a share cut is defensible.
  A smear ⇒ partial/subclade copies or expression variation, which need a model.
- D3: for a real copy, s rises with u toward a plateau. Flat ⇒ the detection argument is wrong.

**What could make it wrong.**
- The modal fork is chosen from the data, which inflates s in small clones; the shuffled reference shows by how much.
- Doublets are not removed in this pass. They cannot produce s ≥ 0.5 unless they are half of a clone's cells.
- Subclade gains appear as intermediate s; this pass cannot tell them from low-expression copies.

**Cost.** Minutes per arm from the K2 tables (Subclone/Initial ≤ 128 GB). `src/28_k3_describe.py <arm>` + `src/29_k3_figs.py`.

#### K3-D — RESULT (approved 2026-11-09, run as proposed; `src/28_k3_describe.py`, `src/29_k3_figs.py`, `figures/q0_k3d_describe.png`)
Descriptive; no calls. One disclosed presentation change: D3 groups pairs into s(10) BANDS (< 0.1, 0.1–0.5, ≥ 0.5), not thirds,
because 86–94% of pairs sit below 0.1.

**D1, doublets: a clear second population IN VITRO.**
- f = the share of a cell's tapes with a genuine second history. Initial and Subclone show a separate mode at f ≈ 0.5–0.6, above a
  valley at f ≈ 0.2–0.3.
- Cells at f ≥ 0.3: Initial 14.4%, Subclone 11.2%, Mouse1 2.7% (a flat tail, no clear mode), Mouse2 0.6%, Mouse3 0.2%.
- Approximate share of all Y = 1 entries held by those cells, from the histogram assuming equal tapes per cell: 73% / 74% / 32% / 7%
  / 3%.
- Consistent with 10x multiplets at in-vitro loading (~19 k cells per capture; 10x guidance ≈ 0.4–0.8% per 1,000 cells recovered ⇒
  ~8–15%). The mode sits below my predicted 0.6–0.8; a crude recovery calculation, r² over the union, gives ≈ 0.6–0.67.
- ⚠ **CORRECTION to the "genuine seconds" check (`src/30`):** the in-vitro rates 12.3% (Initial) / 9.9% (Subclone) are ~¾
  doublet-like cells. My "Initial is the most prevalent, so not ambient" argument was right about ambient, but the explanation is
  doublets, which I had not checked in vitro.

**D2, carrier share of the modal fork** (cells with U ≥ 10; pairs with ≥ 20 such cells):
```
arm         pairs   s ≥ 0.5 (pairs, %)   0.1–0.5 (%)   shuffled max s   median Q (s≥0.5 / 0.1–0.5 / <0.1)   δ = 0 in s≥0.5
Initial     19,106      93  (0.5%)           7.1          0.18             0.015 / 0.0013 / 0.0001              100%
Subclone     1,666      11  (0.7%)           6.4          0.28             0.0065 / 0.31 / 0.30                 100%
Mouse1       1,443      66  (4.6%)           9.8          0.45             0.0026 / 0.14 / 0.011                 73%
Mouse2         728      19  (2.6%)           3.3          0.50             0.011 / 0.012 / 0.0046                89%
Mouse3         510      15  (2.9%)           4.1          0.62             0.0069 / 0.013 / 0.0051               73%
```
- **High-share pairs exist in every arm and are clone-specific** (Q ≤ 0.015 in the ≥ 0.5 band): copy-like, not leakage.
  - ⚠ The shuffled reference reaches 0.45–0.62 in the mice, because in clone-dominated captures shuffling returns a clone's own
    seconds. So s alone does not separate copy from leakage there; Q does.
- **Subclone's low and middle bands have Q ≈ 0.30:** their recurring second branch is common in other clones, which is the leakage
  signature (few huge clones dominate its captures).
- **1C′ Tier A pairs** (testable 101 / 35 / 29 in Mouse1/2/3) split between the middle band (46 / 19 / 17) and the high band
  (55 / 16 / 12). So "Tier A" ≠ "s ≥ 0.5 of the same fork" (different statistic: any flagged second over all evaluable cells).

**D3, does s level off as u rises?** Median s at u = 2 → 10 → 30:
- High band:
  - mice 0.57–0.60 → 0.70–0.75 → 0.80–0.83: rises toward ~0.8, not 1;
  - Initial 0.57 → 0.60 → 0.67 and Subclone 0.54 → 0.65 → 0.59 (n = 11): flatter.
- Middle band, two shapes:
  - **flat** in Mouse2 / Mouse3 (≈ 0.31 → 0.37 → 0.36–0.43): a FIXED fraction of cells carries the fork regardless of depth ⇒ looks
    like a copy carried by part of the clone (subclade);
  - **steeply rising** in Mouse1 (0.06 → 0.14 → 0.33) and Subclone (0.04 → 0.12 → 0.27): detection-limited ⇒ looks like a
    clone-wide but weakly expressed second copy (small φ). In Subclone, also leakage (Q 0.31, and its LOW band rises too, to 0.11),
    since more UMIs catch more foreign molecules.
- Low band: ≈ 0 throughout (Subclone excepted, as above).

**What it says for choosing a method (Justin's call):**
- **Doublets:** a cut at f ≈ 0.3 sits in a real valley in vitro; little to remove in the mice.
- **Copies:** a discrete high-share, low-Q group is present (mice ~3–5% of testable pairs, in vitro ~0.5%). The middle band mixes
  subclade copies (flat), weak copies (rising) and leakage (high Q). A share cut alone will not sort it; s-vs-u shape + Q do.
- **Not yet done:** D2 / D3 with the f ≥ 0.3 cells removed. Doublets could shift the in-vitro shares.

#### Were these cells already doublet-filtered? YES, by transcriptome (checked in Park's code, 2026-11-09)
- `Step3_scrublet_doublet_detection.py` runs Scrublet per 10x library on the gene-expression matrix:
  `expected_doublet_rate = 0.01`, automatic threshold (fallback `call_doublets()`), min_counts 2, min_cells 3, gene variability
  85th pct, 30 PCs.
- `Step4c` drops `predicted_doublet == TRUE` before integration. The exported cell list = post-Scrublet cells, and Step5 stage 0
  restricts the edit tables to it (`pipeline_trace.md` §5, D8). Our tables are that Step5 output (fig-4 rebuild exact for
  Mouse1/2/3 and Subclone) ⇒ **every cell in K3-D already passed Scrublet.**
- **Why a doublet mode survives in vitro** (reasoning, not yet measured):
  1. Scrublet finds doublets by transcriptome difference from simulated cell pairs. In a monoculture (H1299 in vitro) nearly every
     doublet is transcriptionally homotypic, the case Scrublet documents it cannot see.
  2. The expected rate of 0.01 is far below 10x guidance at ~19 k cells per capture (~8–15%).
  - TAPE sees these doublets anyway: two clones carry different histories (genotype-based detection, like demuxlet / souporcell).
  - In vivo, human–mouse-stroma doublets carry one tape set, so they are invisible to f but visible to Scrublet; only human–human
    cross-clone doublets show in f.
- Scrublet's per-library call CSVs were not found under `20250914_Seurat_R-server` (depth 6); not searched further.

#### K3-D doublet follow-up — RESULT (approved 2026-11-09; `src/31_k3_doublets.py`, `src/32_k3_dbl_figs.py`, `figures/q0_k3d_doublets.png`)
`src/28` was refactored into `build_entries()` + `main()`; its Mouse3 output is byte-identical (runtime excluded) to the first run.
f′ = share of a cell's tapes whose second history is NOT its clone's modal fork (≥ 20-cell clones, fork carried by ≥ 3 cells).
- **Copies discounted** (second histories equal to the clone's modal fork): Initial 16 k of 548 k Y = 1 entries (3%), Subclone 105 k
  of 434 k (24%), mice 18–27%.
- **The high-f′ cells are doublets.** UMI ratio = the cell's total tape UMIs ÷ the arm's median (1 = singlet, 2 = two cells).
```
arm        cells f′ ≥ 0.3 (%)   their UMI ratio   rest   their share of Y = 1 entries   (cut 0.2 / 0.4: cells %)
Initial        5,351 (14.2)          1.85         0.93            76%                         15.6 / 12.7
Subclone       3,380 (8.5)           2.06         0.95            61%                         10.1 / 7.1
Mouse1           289 (2.4)           2.41         0.98            36%                          3.1 / 1.7
Mouse2            26 (0.4)           2.75         1.00             7%                          0.9 / 0.2
Mouse3             6 (0.2)           2.61         1.00             4%                          0.5 / 0.1
```
  - Initial's ratio sits near 1 for f′ < 0.45 and crosses 2 at the mode (f′ 0.55–0.65), so the valley cells are mostly singlets.
  - Subclone's ratio is already 1.5–1.9 at f′ 0.05–0.25, a candidate same-clone (homotypic) doublet population, given its huge
    clones (not tested).
- **The clone-level copy picture barely moves.** Cuts 0.2 / 0.3 / 0.4 give near-identical results; cut 0.3 vs none:
  - s ≥ 0.5 pairs: Initial 93 → 82; Subclone 11 → 12; Mouse1 66 → 62; Mouse2 19 → 19; Mouse3 15 → 15.
  - Initial's rate rises 0.49 → 0.71% only because 19,106 → 11,552 pairs remain testable once its doublets leave clones.
  - The high-band s-vs-u curves are unchanged (mice → 0.81–0.85 at u = 30). Subclone's (n = 12) now rises to 0.74 instead of
    falling.
  - The middle band shrinks where doublets fed it: Mouse1 9.8 → 6.9% (5.8% at cut 0.2), Subclone 6.4 → 5.9% (3.6% at 0.2).
    Mouse1's middle-band curve then moves up and flattens (u = 2 → 30: 0.21 → 0.38 at cut 0.3, vs 0.06 → 0.33 uncut). ⇒ Part of
    Mouse1's "rising, weakly expressed copy" shape was doublet contamination; ⚠ that revises the K3-D reading.
- **Bottom line:** doublets are real (≈ 2× tape UMIs), they hold most in-vitro second-history entries, and the cut is robust between
  0.2 and 0.4. They do not create or remove the high-share, clone-specific pairs. Cut choice: Justin's call.

#### ⭐ DECISION (Justin, 2026-11-09): doublet cut f′ ≥ 0.3, for now
Justin asked whether plain f ≥ 0.3 would be simpler. Cells flagged, f vs f′ at 0.3:
- Initial 14.4% vs 14.2%; Subclone 11.2% vs 8.5%; Mouse1 2.7% vs 2.4%; Mouse2 0.6% vs 0.4%; Mouse3 0.2% vs 0.2%.
- The difference is material only in Subclone (~1,070 cells). f would remove cells partly BECAUSE they carry real copies, which
  biases the copy analysis against exactly the clones that have copies.

#### Direction (Justin, 2026-11-09): keep ONE copy per clone × tape, chosen consistently; leaning: by cell coverage
Envisioned as a per-tape WHITELIST of permitted prefixes, built from the prefixes seen on a TargetBC: which co-occur in a cell, and
which have the highest cell coverage. Next after the flip measurement. Two-column (both copies) deferred.

### PROPOSAL (2026-11-09): K4 — how prevalent is copy flipping in Park's edit tables?

**Question.** In clone × tape pairs where the clone carries two copies, how often do clone-mates report DIFFERENT copies in Park's
edit table? And is that sampling noise or lineage-structured?
- Low flip rates on few entries ⇒ winner-take-all is harmless here, and the selection rule is cosmetic.
- Substantial flip rates ⇒ Park's tables carry false lineage signal on these tapes, and consistent selection is needed.

**Pairs.** Doublets removed (f′ ≥ 0.3). (Clone C, tape z) with ≥ 20 cells and a modal fork F = (prefix p, δ inserts; x vs y at site
δ + 1); bands of s(10): ≥ 0.5 and 0.1–0.5. Q is reported per pair.

**Definitions.**
- **Branch of a molecule:** A if its first δ sites equal p and site δ + 1 = x; B if = y; otherwise AMBIGUOUS (too short, or a
  different insert, e.g. foreign).
- **Labels:** A = the branch detected in MORE cells (coverage). Labels only; nothing is selected yet.
- **Park's reported history** = the Step5 winner (most UMIs, ties by file order).
- **Flip rate** r_Cz = cells whose winner is B ÷ cells whose winner is A or B. 0 = no flips; ≈ 0.5 = coin flip; ≤ 0.5 by the
  labelling. Plus the share of cells whose winner is ambiguous.
- **Copy share** φ_c = U_B / (U_A + U_B) in cells holding both branches (molecule rule applied); φ̂ = pooled share for the pair.
- **Expected flip from sampling alone:**
  r̂ = mean over cells of P(B wins | U_c, φ̂) = P(X > U_c − X) + ½ P(X = U_c − X), with X ~ Binomial(U_c, φ̂).
- **Dispersion** D = Σ_c (B_c − U_c φ̂)² / [U_c φ̂(1 − φ̂)] ÷ (n − 1) over both-branch cells. 1 = binomial noise; ≫ 1 = cells differ
  in copy share beyond noise (subclade silencing, expression).
- **Scale:** entries flipped (winner = B) as % of all the arm's entries; and the cells that would become missing under keep-A
  (assignable molecules only on B), as % of the pair's cells.

**What could make it wrong.**
- **Defeated:**
  - foreign molecules (ambiguous, so excluded from r);
  - doublets (removed);
  - RNA lag (a lagging molecule keeps its branch label).
- **Not defeated:**
  1. The fork is chosen from the same data, so weak pairs look more copy-like (report r by band, and by Q < / ≥ 0.05).
  2. For δ > 0, shallow molecules are ambiguous. If copy B is systematically shallower, r is biased down (the ambiguous share is
     reported).
  3. φ̂ is estimated from the same cells as r̂, which flatters r ≈ r̂.
  4. D cannot tell subclade silencing from cell-to-cell expression noise (a lineage test would; not in this pass).
- **Abandon** if the median ambiguous-winner share exceeds 30% in the high band of any arm (labelling fails).

**Output.**
```
per arm × band   pairs | cells (winner A / B / ambiguous) | r median [IQR] | r̂ median | φ̂ median | D median
                 | entries flipped (% of arm entries) | keep-A added missing (% of pair cells, median)
figure  (a) r vs s(10) per pair, Q-coloured; (b) r vs r̂ with the diagonal; (c) φ_c pooled per band; (d) D per pair (log)
```

**Reading rule.**
- **Median r in the high band:**
  - < 0.05 ⇒ flipping negligible;
  - ≥ 0.1 ⇒ real, and selection needed;
  - between ⇒ marginal; decide on the "entries flipped" scale.
- **r ≈ r̂ and D ≈ 1** ⇒ sampling noise (copies expressed at a stable ratio). **r ≫ r̂ or D > 3** ⇒ cells differ in which copy they
  express, possibly lineage-structured (genuine flips, e.g. silencing of one copy in a subclade).
- **Entries flipped < 0.1% of an arm's entries** ⇒ negligible for tree reconstruction whatever r is.

**Cost.** Minutes per arm, reusing `src/28.build_entries` and the Step5 winners. `src/33_flip_rate.py`, `src/34_flip_fig.py`.

#### K4 — RESULT (approved 2026-11-09, run as proposed; `src/33_flip_rate.py`, `src/34_flip_fig.py`, `figures/q0_k4_flips.png`)
`src/28.build_entries` now also returns `mol` and `ev` (no change to its outputs). Abandon rule not hit: the median ambiguous-winner
share in the high band is 4–16% (≤ 30%).

**High band** (s(10) ≥ 0.5; doublets removed). r = share of the clone's cells whose Park winner is copy B (0 none, 0.5 coin flip);
r̂ = sampling-only expectation; φ̂ = copy B's UMI share; D = dispersion (1 = binomial noise).
```
arm        pairs   r median [IQR]       r̂     φ̂     D median (D>3)   flipped entries (% of arm)   keep-A adds missing (median % of pair cells)
Initial      82    0.45 [0.36, 0.56]   0.56   0.51   2.29 (27%)          1,081 (0.03%)                  5.8
Subclone     12    0.37 [0.31, 0.42]   0.33   0.45   1.75 (0%)           5,743 (0.15%)                 11.9
Mouse1       62    0.43 [0.36, 0.51]   0.45   0.48   1.21 (0%)           2,021 (0.20%)                  8.2
Mouse2       19    0.41 [0.36, 0.52]   0.46   0.49   1.62 (5%)           1,644 (0.30%)                  6.9
Mouse3       15    0.36 [0.30, 0.51]   0.49   0.50   1.35 (0%)             437 (0.19%)                  7.9
```
- **Flipping is REAL and large wherever a copy exists:** median r 0.36–0.45 in every arm, far above the 0.1 line. In these
  clone × tape pairs, roughly 4 in 10 clone-mates report the other copy.
- **It is sampling noise, not biology:**
  - the two copies are expressed ~1:1 (φ̂ 0.45–0.51);
  - in the mice r ≈ r̂ (median r − r̂ −0.02 to −0.09) and D ≈ 1.2–1.6.
  - So the reported copy is close to a coin flip per cell. There is no sign of one copy being silenced in subclades; Initial's
    higher D (27% > 3) is unexplained (residual doublets?).
- **Scale:** high-band flipped entries are 0.15–0.30% of each arm's entries (above the 0.1% "negligible" line) except Initial
  (0.03%). With the middle band, 0.16–0.62%.
  - Small in aggregate but CONCENTRATED: on an affected tape of an affected clone, sisters disagree from the first insert on
    (δ = 0 in 71–100%), i.e. they look maximally unrelated on that tape.
- **Middle band:** copy-like where Q < 0.05 (r 0.33–0.45). Leakage where Q ≥ 0.05: Subclone r 0.04 over 76 of 93 pairs, and Mouse1
  r 0.03 over 33 pairs; there the foreign branch almost never wins (r ≪ r̂). ⇒ **Q < 0.05 is what separates copies from leakage in
  the middle band**, consistent with K3-D.
- Initial's middle band: 854 pairs, 61% of winners ambiguous (mostly small clones); not interpreted.
- **Keep-A cost:** 6–12% of the affected pair's cells become missing (median), only on those tapes in those clones.
- ⇒ **The consistent single-copy selection is warranted.** Its inputs: copies are co-expressed, so "which copy" must be chosen by
  rule, not by UMIs.

### PROPOSAL (2026-11-09): K5 — the prefix BLACKLIST (Justin's algorithm), in two steps: K5a describe, K5b apply

**Question.** Which branches of a tape's history within a clone are a second COPY (systematically co-occur in the same cells), to be
blacklisted so each cell reports one consistent copy? K5a asks whether co-occurrence separates copies from noise cleanly enough to
cut. K5b applies the cut and measures what the cleaned tables cost and fix.

**Input per (clone C, tape z).**
- Cells of C, doublets removed (f′ ≥ 0.3).
- Molecules after the molecule rule (n_UMI ≥ 2, ω ≥ 0.95, clean, edited), the prefix rule and the 1-nt-variant collapse (`src/28`
  kept set).
- U_cz = UMIs on them. Clones ≥ 20 cells.

**The descent (K5a explores every branch; nothing is blacklisted yet).**
- Level k = 1..6. For each parent prefix p of length k − 1, the CHILDREN are the distinct inserts g at site k among molecules
  extending p.
- **Branch coverage** n_g = cells with ≥ 1 molecule on branch p+g.
- **For each sibling pair (g, h) under one parent:**
  - m = cells holding molecules on both branches (all cells);
  - **co-occurrence share ψ = cells with both ÷ min(n_g, n_h), over well-captured cells (U_cz ≥ 10).**
  - Reading: ψ ≈ 0 = never together (lineage split, or one copy per cell); ψ near the detection ceiling (0.6–0.85, K3-D) =
    together in most cells (copy).
  - Scored only if min(n_g, n_h) ≥ 5 well-captured cells and m ≥ 3; otherwise reported as "too small".
- **Per-pair descriptors:**
  - level k;
  - coverages;
  - Q of the smaller branch (share of OTHER clones' cells, same captures, carrying it);
  - the median UMI ratio (tape UMIs ÷ arm median) of the co-occurring cells, a homotypic-doublet signature;
  - whether the pair is a K4 high-band fork (positive control).
- **Shuffled reference:** non-top molecules permuted among cells within capture × tape (as K3-D), then recompute ψ.

**What could make it wrong.**
- **Defeated:**
  - lineage splits (ψ = 0 unless noise);
  - PCR derivatives (ω);
  - RNA lag (prefix rule);
  - heterotypic doublets (removed);
  - detection (well-captured cells, min-based share).
- **Not defeated:**
  1. Homotypic doublets and clone-mate ambient RNA create co-occurrence between REAL lineage branches, most at deep levels (where
     relatives share a prefix). K5a is designed to show how much.
  2. A tiny branch inflates ψ by chance; hence the coverage and m floors.
  3. Deep-level pairs nested inside a copy's subtree are not independent of it.
- **Abandon / re-propose if** fewer than 80% of the K4 high-band forks appear as scored sibling pairs at their known split with
  ψ ≥ 0.3. That would mean the descent or ψ is mis-defined.

**K5a output.**
```
per arm: sibling pairs total | never co-occur (m = 0) | too small | scored, by ψ band [0,.05) [.05,.2) [.2,.5) [.5,1]
         same split by level (1, 2, ≥3) and by Q (< / ≥ 0.05); K4 forks recovered x/y and their ψ; shuffled max ψ
figure:  ψ histogram per arm × level (log count), observed vs shuffled, K4 forks marked; ψ vs min coverage; ψ vs UMI ratio of co-occurring cells
```
**K5a reading guide.**
- A mode near 0 (lineage splits plus noise), a separate mode at 0.5–0.9 holding the K4 forks, and a GAP between ⇒ cut in the gap
  (K5b).
- No gap ⇒ the threshold needs a detection-aware model; re-propose.
- Intermediate ψ concentrated at deep levels, high Q or a UMI ratio ≈ 2 ⇒ contamination or homotypic doublets, not copies.

**K5b (outline; its own go after K5a sets the cut ψ\*).**
- Descend from the root. At each level, the co-occurrence graph among siblings has edges where ψ ≥ ψ\* (and m ≥ 3). In each
  connected set, keep the highest-coverage branches that never co-occur; blacklist the rest; descend only into kept branches.
- Per cell: drop blacklisted molecules (not the tape). The tape is missing only if nothing kept remains.
- Residual (sporadic, below-cut) collisions: keep the UMI winner in that cell.
- Stop when no cell holds two non-prefix-related molecules.
- Clones < 20 cells: Park's winner after the prefix rule, flagged.
- **Outputs:**
  - blacklist size (entries per arm, per clone, by level);
  - entries whose reported history changes vs Park;
  - added missingness (per arm, per affected pair);
  - flip rate in the K4 pairs after cleaning (target ≈ 0);
  - cleaned per-clone tables (gitignored).
- **Checks:**
  - positive control: K4 high-band forks blacklisted at their split, ≥ 80%;
  - false-positive watch: blacklisted branches with ψ near the cut, and whether their blacklisting removes a contiguous subclade.

**Cost.** Minutes per arm. `src/35_blacklist_describe.py`, `src/36_blacklist_fig.py` (K5a); K5b scripts later.

#### ⚠ K5a STOPPED after the Mouse3 smoke test (2026-11-09): ψ, as defined, cannot separate copies from contamination
Mouse3 only (`src/35_blacklist_describe.py`, `results/k5a_Mouse3.json`). Recorded, not interpreted:
- 113,381 sibling pairs, 1,073 co-occurring, 958 "too small", 115 scored. The positive control passed: 15 / 15 K4 forks at
  ψ 0.91–1.0.
- **All 115 scored pairs have ψ ≥ 0.65 (mostly ≥ 0.95).** The shuffled reference scores MORE pairs (180), spread over ψ 0.05–1.0,
  median ~0.5, max 1.0.
- **What broke:** ψ divides by the SMALLER branch.
  - A foreign or sporadic branch exists only as an extra molecule in cells that also carry the clone's own branch, so
    P(other branch | this branch) is high for contamination as well as for a copy. The shuffle, built from such add-ons, reaches
    ψ = 1.0.
  - The "noise mode near 0" I predicted cannot appear: noise-level pairs fail the m ≥ 3 floor, so the scored set is pre-selected
    for co-occurrence.
  - The information that separates the cases is in the OTHER conditional: how often the LARGER branch's cells also carry the
    smaller one. Copy ≈ the detection ceiling; contamination ≈ background; subclade copy ≈ the subclade's share.
- Per the approval rule: stopped, not patched; the other four arms were not run. Re-proposal below.

### RE-PROPOSAL (2026-11-09): K5a′ — both conditional shares per sibling pair
Same input, descent, floors (min well-captured coverage ≥ 5, m ≥ 3), descriptors and shuffled reference as K5a. Only the statistic
changes. Over well-captured cells (U ≥ 10):
- **ψ_small** = cells with both ÷ coverage of the smaller branch (K5a's ψ);
- **ψ_large** = cells with both ÷ coverage of the larger branch.
Expected positions:

| case | ψ_small | ψ_large |
|---|---|---|
| copy (both copies in nearly every cell, ~1:1) | high (~0.9–1) | high (≈ detection, 0.6–0.9) |
| copy in a subclade only | high | ≈ the subclade's share of the clone |
| contamination (foreign or clone-mate add-on) | high or middling | ≈ background (≤ 0.05) |
| lineage split + noise | low | low (mostly filtered as "too small") |

**Output.**
- Per arm: a 2-D scatter / heat map of ψ_large vs ψ_small, observed vs shuffled, K4 forks marked, coloured by level and by Q.
- Marginal histograms of ψ_large.
- Counts per ψ_large band [0, .05), [.05, .2), [.2, .5), [.5, 1].
- Shuffled max ψ_large.

**Reading guide.**
- K4 forks and the shuffle occupy different ψ_large ranges with a gap ⇒ ψ_large is the K5b cut (with Q as the second key in the
  middle).
- The shuffle reaching the K4 range ⇒ no cut from co-occurrence alone; re-propose (e.g. a detection-aware expected ψ_large per pair).
- Abandon: < 80% of K4 forks scored at their split.

**Not defeated (new):** ψ_large for a copy depends on coverage balance; a weakly expressed copy (low φ) gives lower ψ_large. K4 says
φ̂ ≈ 0.5 for the known copies, but weak copies would sit with subclade copies.

#### K5a′ — RESULT (approved 2026-11-09; `src/35_blacklist_describe.py`, `src/36_blacklist_fig.py`, `figures/q0_k5a_cooccurrence.png`)
ψ_large = cells with both branches ÷ cells with the larger branch (well-captured cells, U ≥ 10); scored pairs: smaller branch ≥ 5 such
cells and m ≥ 3. Abandon rule not hit: every K4 high-band fork was scored at its split (82/82, 12/12, 62/62, 19/19, 15/15).
```
arm        scored   ψ_large: <.05   .05–.2   .2–.5   ≥ .5   | K4 forks ψ_large min / median | shuffled: scored, ≥ .5 (%), 99th pct, max
Initial     3,059          1        291     1,410   1,357   |       0.50 / 0.80             |   142,  6 (4.2%), 0.59, 0.60
Subclone    4,271      2,708      1,128      263     172    |       0.64 / 0.85             | 8,642,  6 (0.07%), 0.25, 0.69
Mouse1        531         86         44       89     312    |       0.60 / 0.90             |   936, 25 (2.7%), 0.56, 0.71
Mouse2        355        205         16       21     113    |       0.58 / 0.86             |   548, 14 (2.6%), 0.53, 0.68
Mouse3        115          4          8       15      88    |       0.62 / 0.91             |   180,  8 (4.4%), 0.69, 0.79
```
- **ψ_large does what ψ_small could not.**
  - The mice are bimodal: a contamination mass at ψ_large < 0.05 (Mouse2: 205 pairs, 118 of them at site ≥ 3 — the deep-level
    clone-mate contamination I warned about) and a copy mode at 0.8–1.0 holding every K4 fork.
  - Subclone is dominated by ψ_large < 0.05 (2,708 pairs, half with Q ≥ 0.05): leakage, as K3-D found; its K4 forks sit at 0.64–0.93.
- ⚠ **By the pre-set reading guide, NO clean gap:** the shuffled reference reaches 0.60–0.79, overlapping the bottom of the K4 range
  (0.50–0.64).
  - The overlap is a thin tail: shuffled pairs at ψ_large ≥ 0.5 are 0.07–4.4% of shuffled scored pairs.
  - In counts, 6 / 6 / 25 / 14 / 8 shuffled pairs vs 1,357 / 172 / 312 / 113 / 88 observed at ≥ 0.5.
  - The shuffle scrambles ALL non-top molecules (copies' included), so it is a pessimistic contamination reference.
- **Initial is different:** a continuum, with 1,410 pairs at 0.2–0.5, nearly all split at site 1, mostly Q < 0.05. Not interpreted.
  Possibilities: weakly detected copies; same-clone doublets (invisible to f′) on tapes the founder had not yet edited. Note: at site 1
  a branch is ONE insert, so Q ≈ that symbol's frequency, and Q is a weak discriminator there.
- More pairs pass ψ_large ≥ 0.5 than there are K4 forks (e.g. Mouse1 312 vs 62). K5 scores every sibling pair, including copies
  carried by part of a clone and multiple forks per tape; K4 scored only the modal fork of high-share pairs.
- **For choosing the K5b cut** (Justin's call):
  - a false call in the overlap is mostly benign: blacklisting the smaller, contaminating branch is the right action anyway;
  - it is harmful only if the clone's OWN branch is the less-covered one;
  - two genuine lineage branches cannot reach ψ_large ≥ 0.5 by doublets (that would need half the larger subclade to be doublets).

### PROPOSAL (2026-11-09): K5c (D1) — calling a sibling pair a copy against an explicit contamination null (no ψ cut)
Justin: avoid thresholds without a principled process. This replaces the ψ_large cut.

**Question.** For each sibling pair, is the smaller branch present in the larger branch's cells more often than contamination
(ambient RNA plus residual doublets), estimated WITHOUT using this clone, can explain?
- Calls become K5b's blacklist candidates, decided by a pre-set false-call budget rather than a cut chosen by eye.
- The same output says what Initial's continuum is.

**Setup.** Clone C, tape z, doublets removed (f′ ≥ 0.3); molecules after the molecule and prefix rules (the K5a input). Sibling pair at
level k: L = the branch carried by more cells, S = the other.
- C_L = cells of C with ≥ 1 molecule on L; n_L = |C_L|.
- Y_c = 1 if cell c ∈ C_L also carries a molecule on S.
- T = Σ_{c∈C_L} Y_c = cells carrying both (counts).
- U_c = the cell's UMIs on tape z.
- All cells are used; there is no well-captured restriction.

**Null (contamination) rate per cell**, in probability per cell:
ε0_c = ε_amb,S(cap_c, u_c) + h_C(cap_c) · s_S
- **ε_amb,S(cap, u):** the share of cells of OTHER clones in capture cap, in the same U tertile u (arm tertiles), that carry a molecule
  on S that is not their top molecule's branch. This is the rate at which an unrelated cell picks up that specific branch, so it is
  branch-specific, captures dominant-clone leakage, and lets contamination grow with U.
- **h_C(cap):** the expected rate of same-clone (homotypic) doublets for clone C, h_C = d · w_C, where:
  - w_C = C's share of the capture's cells;
  - d = total doublet rate = H / (1 − Σ_j w_j²);
  - H = the share of the capture's cells removed as heterotypic doublets (f′ ≥ 0.3).
- **s_S** = n_S / n_C, the chance that a same-clone partner carries S.

**Decision.**
- p = P(T′ ≥ T), with T′ ~ Poisson-binomial(ε0_c over c ∈ C_L), exact.
- **Call "copy" iff p ≤ 1/N**, N = the pairs tested in the arm (≤ 1 expected false call per arm; the house absolute-budget criterion).
- Every co-occurring sibling pair (T ≥ 1) is tested; the coverage and m floors are dropped. Each pair also gets its best achievable
  p (as if T = n_L):
  - **called:** p ≤ 1/N;
  - **not a copy (powered):** not called, but best p ≤ 1/N;
  - **undetermined:** best p > 1/N (too few cells to decide either way).

**Copy-model fit** (descriptive only; not used to call).
- Model: P(Y_c = 1) = 1 − (1 − ε0_c)(1 − θ π_c(φ)).
  - π_c(φ) = P(X ≥ 2 | U_c − X ≥ 2), X ~ Binomial(U_c, φ). That is, the copy shows with ≥ 2 UMIs, given L showed.
  - θ ∈ [0, 1] = the share of L's cells carrying the copy (1 = clone-wide; < 1 = a subclade copy).
  - φ = the copy's UMI share.
- Estimated by maximum likelihood on a grid. Also reported: the LR Λ = ℓ(θ̂, φ̂) − ℓ(θ = 0), in nats.
- Fit check on called pairs: observed vs predicted carriers by U bin. The copy model predicts a rise with U.

**What could make it wrong.**
- **Defeated:**
  - branch-specific contamination, including dominant-clone leakage (ε_amb from other clones);
  - same-clone doublets (h);
  - contamination rising with UMI depth (U tertiles);
  - detection (no U cut; π in the fit);
  - arbitrary floors (replaced by "undetermined");
  - multiple testing (the budget).
- **Not defeated:**
  1. h uses the REMOVED heterotypic share as its yardstick. If heterotypic doublets are under-detected, h is too low, which is
     anti-conservative. Sensitivity: h × 2, reporting the calls lost.
  2. At level 1 a branch is one insert, so other clones carry it partly as their own copies' first insert. ε_amb is then
     overestimated (conservative there).
  3. Nested pairs are dependent, so Bonferroni is conservative.
  4. Subclade copies (θ < 1) are called when the excess is strong; whether K5b blacklists them like clone-wide copies is a K5b
     decision.
- **Controls:**
  - positive: ≥ 80% of the K4 high-band forks called;
  - negative: the whole procedure rerun on the shuffled reference (second molecules permuted within capture × tape, ε0 re-estimated
    from the shuffled data), allowing ≤ 3 calls per arm (P(> 3) ≈ 0.02 at a budget of 1).
- **Abandon** if either control fails.

**Output.**
```
per arm  pairs tested (T ≥ 1) | called | not a copy (powered) | undetermined | K4 forks called x/y | shuffled calls | calls lost at h × 2
called   θ̂ median [IQR] | φ̂ median | share θ̂ ≥ 0.8 | by level | ψ_large of called vs not called
Initial  the 0.2–0.5 ψ_large pairs split into called / not a copy / undetermined, with their θ̂
figure   (a) −log10 p vs ψ_large per pair, the 1/N line, K4 forks ringed; (b) θ̂ of called pairs;
         (c) observed vs predicted carriers by U bin (fit check); (d) −log10 p for the shuffled reference
```
**Reading rule.**
- Calls = K5b's blacklist candidates; no further threshold.
- θ̂ ≈ 1 ⇒ clone-wide copy; intermediate θ̂ ⇒ partial (subclade) copy.
- **Initial:**
  - continuum pairs mostly called with θ̂ near 1 and a good fit ⇒ weakly detected copies;
  - mostly not a copy / undetermined ⇒ noise.
- Fit check outside 0.8–1.25 ⇒ the detection model misfits; θ̂ and φ̂ are not interpretable. Calls stand, since they rest only on the
  null.

**Cost.** Minutes per arm, extending `src/35` (shared descent) as `src/37_k5c_calls.py` plus `src/38_k5c_fig.py`.

#### ⚠ K5c STOPPED after the Mouse3 smoke test (2026-11-09): the negative control failed, and the CONTROL is what is broken
Mouse3 (`src/37_k5c_calls.py`, `results/k5c_Mouse3.json`). Recorded, not interpreted:
- 1,073 pairs tested: 153 called, 675 not a copy, 245 undetermined.
- Positive control 15 / 15. h × 2 loses 0 calls.
- Fit check observed / predicted by U bin 0.89 / 0.99 / 1.03 / 0.99.
- Called pairs: θ̂ median 0.90 [0.66, 1.0], φ̂ median 0.30.
- **Negative control: 41 shuffled calls (rule ≤ 3) ⇒ abandon by the pre-set rule.**

**Diagnosis** (probe on the same run; `scratch/k5c_diag.py`):
- The 41 shuffled calls have a "foreign" branch carried by a median 28 cells of a ~120-cell clone, with T ≈ 18× the null expectation.
- Cause: the shuffle permutes non-top molecules among the cells that ALREADY had one, so recipients are the original carriers.
  - A clone with a real copy holds most of a capture's carriers, so its copy-B molecules land back in its own cells.
  - Other clones, with few carriers, rarely receive them. Pick-up is clone-structured in the control, which violates exactly the
    null the test assumes (uniform pick-up within capture × U tertile).
  - Nothing physical works that way: ambient molecules do not prefer cells that already hold a second molecule.
- ⚠⚠ **The SAME carrier-restricted shuffle was used in K3-D (D2) and K5a/K5a′.** Their "contamination-like" shuffled tails (K3-D mice
  s up to 0.45–0.62; K5a′ ψ_large up to 0.60–0.79) were inflated by reassigning copies' second molecules into their own clones.
  K5a′'s "no clean gap" verdict rested on that tail, so it is withdrawn as stated, pending a valid reference. No observed number
  moves.

### RE-PROPOSAL (2026-11-09): K5c′ — same test, valid negative control
- Identical test, null, budget, fit and positive control as K5c.
- **Only the negative control changes:** each non-top molecule is reassigned to a cell drawn uniformly from ALL cells of its capture
  evaluable on that tape (not only original carriers). This is a world with pure uniform contamination. ε0 is re-estimated from it,
  and the full procedure rerun, with ≤ 3 calls per arm.
- **Optional, same fix:** re-draw K5a′'s shuffled panel with the corrected reference, so its tail is re-read.
- Abandon rules unchanged.

#### ⚠ K5c′ ABANDONED by rule (mice; Initial / Subclone jobs cancelled) — the null is asymmetric
`src/37_k5c_calls.py` with the uniform shuffle (`results/k5c_Mouse{1,2,3}.json`). Recorded, not interpreted:
- Shuffled calls: Mouse3 4, Mouse1 31, Mouse2 34 (rule ≤ 3).
- Positive control: Mouse1 47 / 62 = 76% (rule ≥ 80%); Mouse2 19 / 19; Mouse3 15 / 15.
- Observed calls: 153 / 694 / 203; θ̂ medians 0.86–0.92.
- **What broke** (my design): the test conditions on cells carrying L and models only contamination BY S.
  - A cell whose own history is on S, contaminated WITH L, enters C_L and co-occurs with certainty, but the null gives it P = ε_S.
  - Contamination in the L direction is therefore uncounted, and T is inflated wherever both branches are common in the clone,
    in shuffled and observed data alike.
- **Fix, if this route is kept:** a symmetric null over ALL cells of the clone, by own (top) branch:
  P(both | top on L) = ε_S; P(both | top on S) = ε_L; P(both | top elsewhere) ≈ ε_L ε_S.

#### K5a′ shuffled panel REDRAWN with the corrected (uniform) reference — there IS a clean gap (`figures/q0_k5a_cooccurrence.png`)
Corrected-null max ψ_large vs the K4 copy forks' min ψ_large (observed pairs unchanged):
- Initial: null max 0.27 (only 3 null pairs scorable) vs K4 min 0.50.
- Subclone: 0.43 vs 0.64.
- Mouse1: 0.38 vs 0.60. Mouse2: 0.46 vs 0.58. Mouse3: 0.33 vs 0.62.
- **Zero corrected-null pairs reach ψ_large ≥ 0.5 in any arm.**
- ⇒ Supersedes "no clean gap" (withdrawn above). A cut placed from the null reference — the smallest ψ_large at which the null
  predicts ≤ 1 false pair per arm, estimated from several shuffles — is calibrated, not chosen by eye.
- ⚠ Initial's null yields very few scorable pairs (uniform contamination rarely gives ≥ 3 co-occurring cells), so its tail needs
  many shuffles to estimate.

### PROPOSAL (2026-11-10): K5d — a ψ_large cut set by the contamination null (Justin chose this over K5c″)
**Question.** At what ψ_large does K5b start blacklisting a sibling pair as a copy, with the cut read off a null instead of eyeballed?
- What it changes: the eyeballed 0.5 is confirmed if c* lands near the K4 minimum (0.50–0.64). If c* lands low, Initial's call set
  grows from 1,357 pairs (ψ_large ≥ 0.5) toward 3,059 (all scored). Initial is the day-10 point of the S₂ / S₃ refit.

**Math.** Every definition below is unchanged from K5a′.
- **Unit:** sibling branches g, h under one parent prefix at level k, within clone C on tape z.
- **Well-captured cell:** U_cz ≥ 10 UMIs on the tape's kept molecules.
- n_g^wc = well-captured cells with ≥ 1 molecule on g; m^wc = well-captured cells with molecules on both.
- **ψ_large = m^wc / max(n_g^wc, n_h^wc)**, a share in [0, 1]. A value of 1 means every cell on the larger branch also carries the smaller.
- **Scored** iff min(n^wc) ≥ 5 and m ≥ 3 (m counted over all cells).
- **Null world b = 1..B, B = 20:** each non-top molecule (rank ≥ 1 in its cell × tape) is moved to a cell drawn uniformly, with
  replacement, from all evaluable cells of its capture on that tape. Top molecules stay put. Then the descent and ψ_large are rerun.
- **F(c) = (1/B) Σ_b #{scored null pairs with ψ_large ≥ c}**, in pairs per arm: the expected number of contamination-only pairs
  above c.
- **c* = the smallest c on {0.05, 0.10, …, 0.95} with F(c) ≤ 1.** This is an absolute budget of one false pair per arm, as K5c had.
- **Call** a pair iff it is scored and ψ_large ≥ c_apply = max(c*, c*_U); c*_U is defined below.
- **Assumption:** a contamination molecule lands in a cell independently of the cell's clone (ambient; heterotypic doublets are
  already removed by f′).
- The null's non-top pool also contains copies' second molecules, so it over-states contamination and c* errs HIGH (conservative).

**What could make it wrong.**
- **Defeated:** uniform ambient contamination at any intensity, including leakage from dominant clones (Subclone's K5a failure).
- **Sensitivity:** recipients drawn ∝ U_c, since a better-captured cell captures more ambient too. This gives c*_U, and the applied
  cut is the larger of the two.
- **NOT defeated:** co-occurrence that is clone-structured but not a copy:
  - homotypic doublets (two subclades of one clone, invisible to f′);
  - recurrent within-cell artefact molecules.
- **Bound for the homotypic doublets:** predicted ψ_hd = h_C · n_S / n_C per called pair.
  - h_C = d_cap · w_C is the same-clone doublet rate. d_cap = H_cap / (1 − Σ_j w_j²), where H_cap is the share of the capture
    removed as doublets and w are the clone shares in the capture (as in src/37).
  - n_S / n_C is the share of the clone carrying the smaller branch.
  - A call with ψ_large < 3 ψ_hd is flagged.
- **The artefact molecules are unbounded.**
- ⚠ **Initial:** the one uniform draw gave 3 scored null pairs (max 0.27) vs 3,059 observed, so c* probably lands ≤ 0.3.
  - That would show the continuum is not uniform contamination. It would NOT show it is copies; it hands the question to the
    unbounded confound.
  - Pre-stated: K5b then runs Initial at both c_apply and 0.5 and reports the difference.
- **Out of scope:** too-small pairs (m ≥ 1 but unscorable; Initial 37,202) are neither called nor cleared.
- **Abandon if:**
  - any arm has < 80% of its K4 high-band forks at ψ_large ≥ c_apply; or
  - c* from draws 1–10 and c* from draws 11–20 differ by > 0.10 in any arm (the tail is not estimable at B = 20).

**Output.** `results/k5d_<arm>.json` and `figures/q0_k5d_nullcut.png`. Mock (placeholder numbers):
```
arm       null scored   c*    F(c*)    c* draws     c*_U   c_apply   observed scored ≥ c_apply   K4 forks ≥ c_apply   flagged ψ_large < 3ψ_hd
          pairs / draw  (ψ)   (pairs)  1–10/11–20   (ψ)    (ψ)       (pairs / scored, %)         (n / N)              (pairs)
Initial          3.1    0.15   0.40    0.15/0.15    0.20   0.20      2,600 / 3,059 (85%)         82 / 82              12
Subclone       5,480    0.45   0.85    0.45/0.45    0.50   0.50        170 / 4,271 (4%)          12 / 12               0
Mouse1/2/3      ...
```
- **Figure:** one panel per arm. x = ψ_large threshold c, 0–1 in steps of 0.05; y = pairs with ψ_large ≥ c on a log scale.
  - Observed (black); F(c) (grey line, band = min–max over the 20 draws); F_U(c) (dashed).
  - A vertical line at c_apply; the K4 forks' ψ_large as ticks along the x axis.
- **Reading rule:** observed(c) = F(c) means nothing beyond contamination above c.
  - c_apply ≈ 0.5: the eyeballed cut stands.
  - c_apply ≤ 0.3: the blacklist grows (expected in Initial).
  - **Decisive:** observed ≥ c_apply is ≥ 20× F(c*), K4 ≥ 80%, and the two halves of the draws give c* within 0.05.
  - **Marginal:** the halves differ by 0.10, or c*_U − c* > 0.10.
- **Cost:** new src/38, which imports src/35's descent; 20 null draws per arm; about 10 min (mice) to about 1.5 h (Initial,
  Subclone); memory as K5a.

#### K5d — RESULT, mice (approved 2026-11-10; `src/38_k5d_nullcut.py`, `src/39_k5d_fig.py` → `figures/q0_k5d_nullcut.png`)
No abandon rule hit. K4 forks above the applied cut: 62 / 62, 19 / 19, 15 / 15. c* from draws 1–10 and from 11–20 are identical in all three mice.
```
arm      null pairs/draw     c*     c*_U   c_apply   called / scored    by eye (≥ 0.5)   K4 min ψ_large   flagged ψ_hd
         (uniform / UMI)    (ψ)    (ψ)    (ψ)       (pairs, %)         (pairs)          (ψ)              (pairs)
Mouse1      321 / 414       0.45   0.50   0.50      312 / 531 (59%)    312              0.60              0
Mouse2      346 / 424       0.45   0.55   0.55      105 / 355 (30%)    113              0.58              0
Mouse3       67 /  80       0.35   0.45   0.45       89 / 115 (77%)     88              0.62              0
```
- **Decisive by the pre-set rule.** Observed above c* is 503× / 575× / 140× the uniform null's expectation F(c*) (rule ≥ 20×).
- ⚠ **Marginal criterion at its edge:** c*_U − c* = 0.05 / **0.10 / 0.10**. The rule says marginal if > 0.10, so these are not
  marginal, but they sit on the line. The UMI-weighted null, not the uniform one, sets the cut in every mouse.
- **The eyeballed 0.5 survives in the mice.** Calls change by 0 / −8 / +1 pairs.
  - Mouse2: the UMI-weighted null expects 2.75 contamination-only pairs at ψ_large ≥ 0.5, so 0.5 would have spent ~2.75× the budget
    there. Hence 0.55, which drops 8 pairs.
- ⚠ **Thin margin above the positive control in Mouse2:** the lowest K4 fork sits at 0.585, 0.035 above c_apply = 0.55.
- **Same-clone doublet bound:** largest ψ_hd among called pairs is 0.0014–0.0040, against calls ≥ 0.45 ⇒ doublets cannot produce
  these calls (0 flagged).
- Calls are mostly site-1 splits (271 / 94 / 80 of 312 / 105 / 89).
- Initial and Subclone are still running.

#### ⚠⚠ K5d STOPPED (2026-11-10): the null I ran is DILUTED and does not match the approved spec
Found while drawing the method schematic (`src/40` → `figures/q0_k5_method_schematic.png`); checked with `src/38b_k5d_dilution_probe.py`, one
uniform draw per arm.
- **The approved spec:** each non-top molecule is moved to a random evaluable cell of its capture × tape.
- **What `src/38` (inheriting `src/35`) did:** it moved ONLY the second molecules of cells in ANALYSED clone × tapes (n_C ≥ 20). Molecules that landed on
  cells outside them (small clones, unassigned cells) dropped out of the descent.
- **Null strength in analysed cells, relative to a full-capture pool** = (moved × retained ÷ analysed share of entries) ÷ all second molecules:

  | arm | analysed share of entries | moved molecules retained in analysed cells | null strength |
  |---|---|---|---|
  | Initial | 0.40 | 0.44 | **0.43** |
  | Mouse1 | 0.46 | 0.46 | **0.52** |
  | Mouse3 | 0.41 | 0.49 | **0.54** |
  | Mouse2 | 0.66 | 0.78 | 0.83 |
  | Subclone | 0.98 | 0.98 | 0.99 |

- ⇒ **Withdrawn:** "the null over-states contamination ⇒ c* errs high" (proposal; schematic panel e). With roughly half the contamination
  intensity in Initial, Mouse1 and Mouse3, the direction is unknown.
- **Numbers affected (no observed number moves):**
  - K5d mouse cuts 0.50 / 0.55 / 0.45 and "the eyeballed 0.5 survives": suspended.
  - Initial's K5d run (finished; recorded, NOT interpreted): null 5.8 scored pairs per draw, c* 0.30, c*_U 0.35, 2,008 calls vs 1,357 at 0.5,
    K4 82 / 82.
  - ⚠ Initial's near-empty null (3–6 scored pairs per draw) may be largely this dilution.
  - The K5a′ redraw's "clean gap in every arm" (null max 0.27–0.46) used the same code ⇒ suspended.
  - Subclone was cancelled mid-run (its null was ~full strength, but it gets rerun with the rest).
- **Fix proposed (K5d′):** the pool = every rank ≥ 1 molecule of every evaluable non-doublet cell in the capture × tape (all clones, small ones and
  unassigned included). Recipients are all evaluable cells, as before. Only molecules landing in analysed clone × tapes enter the descent, and
  analysed cells' top molecules stay. Everything else is as approved. The pool then holds every observed second molecule, copies included ⇒ at
  least the real contamination.
- ⚠ **Correction to the K5d′ line above (2026-11-10, found while rebuilding the schematic for Justin): the full-capture pool is NOT
  "at least the real contamination" for every branch.** *Absorption:* a contaminant identical (or prefix-compatible) to a molecule the
  recipient already owns merges into it (molecules are structures; the prefix rule drops the shallower), so it never appears as a second
  molecule and never enters the pool. For a contaminating branch S, pool ≈ (1 − s_S) × the S molecules in flight, where s_S = share of the
  capture's cells on that tape that already carry S. Two biases now run in opposite directions: copies' second molecules in the pool
  (over-supply ⇒ conservative) and absorption (under-supply by s_S, for the contamination pairs the null exists to model).
  - Checked by toy Monte Carlo (R = 2,000 cells, 400 S contaminants, uniform landing; scratch, not committed): null ÷ real pick-up rate
    0.98 / 0.91 / 0.72 / 0.52 at s = 0.02 / 0.10 / 0.30 / 0.50, i.e. ≈ 1 − s.
  - Size: s_S ≤ the source lineage's share of the capture ⇒ a few % in the mice (negligible), possibly material in Subclone (clone-dominated
    captures) and wherever one lineage dominates a capture. Not measured.
  - Repair (same toy): drop each pooled molecule only on cells that could have SHOWN it (recipient's own molecule not prefix-compatible;
    rejection sampling). Null ÷ real = 1.00 at every s. ⇒ **K5d′ must be amended before it runs (its own proposal).**
- Schematic `src/40` rebuilt: panel e draws the label-free capture null on a 60-cell toy capture (clone C + an unanalysed clone D + 36 other
  cells), with the design rationale and the absorption caveat; new panel f is a 5,000-draw toy Monte Carlo of what the null does to each pair
  kind (copy 0.79 → median 0.30 when scored ≈ ψ·w_C with w_C = 1/3; contamination pairs ~0.29–0.31 → median 0.38 when scored; the split, never
  together, picks up the same rate). Toy numbers only.

### DESIGN (Justin, 2026-11-10 → 11-12): K6 — the mutually-exclusive-set (MES) rule replaces K5d
Justin judged K5d (ψ_large + capture null, now needing an absorption repair) too complex and not robust enough. His algorithm, refined in
discussion: genomic copies trade UMI wins inside a cell (K4: flip rate r = 0.36–0.45); contamination almost never out-competes a cell's own
molecule (K4 leakage r ≈ 0.03). So test, per pair of sibling symbols, how often one is at least as strong as the other, and keep a set of
symbols that are pairwise mutually exclusive. Decisions:
- MEP = mutually exclusive pair (Justin's term; "MAP" was a typo). MES = a CLIQUE of the MEP graph (not a cycle: a cycle can contain two
  copies; counterexample A↔B↔C↔D↔A with copies A, C).
- Unit = clone × tape × parent node, not tape arm-wide: a site-1 symbol recurs in many clones (1/q ≈ 57), so pooling dilutes copies and drops
  other clones' genuine writes. ClonalBC only groups cells into trees.
- U = SUM of UMIs over the cell's kept sequences in the branch. Prefix rule keeps the deeper. A cell holding two sequences of the selected MES
  reports its UMI majority (exact tie → deeper: CONFIRMED by Justin 2026-11-12).
- Ties searched (">", "½", "≥"); τ start 0.10, grid; w_min start 2, try 3; untested directions = exclusive (defined in the 2026-11-12 decisions block under the K6 proposal).
- Subclade-dominant copy (inherited switch of which copy wins, below shared site-1 history): misleads one tape locally; judged minor
  (Justin: most such cases are caught as non-MEPs); flagged only.
- Selection computed on the CONFLICT graph (complement of the MEP graph), each connected piece solved EXACTLY (never by pairwise duels or
  greedy picks — a star centre beats each leaf but loses to the leaves together). Equivalent to the max-weight clique; Justin asked for a
  clique-search implementation as a cross-check.
- ⚠ Correction to my own worked example (Justin caught it): a copy edited before the founder is clone-wide and conflicts with EVERY copy-1
  symbol (a star), not with one. Separate-pair pieces arise only when both copies were empty at the founder. With Λ_pre ≈ 1.21 edits/tape,
  stars may be the common site-1 shape; the complement's speed advantage is then small, the equivalence unaffected.

### PROPOSAL (2026-11-12): K6 — run the MES rule over a parameter grid, with a clique-search cross-check
**Question.** Is there a region of (tie rule, τ, w_min) where the MES rule catches every K4 copy fork and its calls are stable? Yes ⇒ it
becomes the copy filter for the edit table (K5d retired) and one setting is chosen for writing tables (next step); no ⇒ it needs a
ground truth (semi-synthetic injected copies) before use.

**Math.** Clone C (ClonalBC), tape z, level k = 1..6, parent P = inserts at sites 1..k−1. Cells = non-doublet (f′ < 0.3) cells of C.
Kept sequences = molecule rule as `src/28` (parse-clean, edited, n_UMI ≥ 2, UMI ownership ω ≥ 0.95, prefix rule, variant collapse — kept,
confirmed by Justin 2026-11-12).
- U_{A,c} = Σ UMIs of cell c's kept sequences under P with insert A at site k (UMIs). n_A = cells with U_{A,c} > 0 (cells).
- w_{B|A} = Σ_{c: U_{A,c}>0} ( [U_{B,c} > U_{A,c}] + h·[U_{B,c} = U_{A,c}] ), h = 0 (">"), ½ ("½"), 1 ("≥"). p_{B|A} = w_{B|A}/n_A ∈ [0, 1]:
  share of A's cells where B is at least as strong.
- Direction A→B conflicts iff w_{B|A} ≥ w_min AND p_{B|A} > τ. MEP iff neither direction conflicts. Pair score s = max(p_{B|A}, p_{A|B}).
- MES = clique of the MEP graph; choose S* = argmax Σ_{i∈S} n_i (cells, additive). Sequences under P with insert ∉ S* are dropped; recurse
  into every i ∈ S* at level k+1.
- **Solvers (must agree):** (i) production — connected pieces of the conflict graph, exact branching max-weight independent set;
  (ii) check — enumerate all maximal cliques of the MEP graph (networkx `find_cliques`, Bron–Kerbosch), take max Σ n_i; also max UNION
  coverage (both objectives are monotone, so the optimum is a maximal clique); cap 10⁵ cliques per node, else networkx
  `max_weight_clique`; (iii) brute force on every piece ≤ 15 symbols. ✅ networkx 3.7 installed into `envs/pando` (2026-11-12, Justin's go).
- Flags: ψ_{B|A} = m_AB/n_A (m_AB = cells with both). Subclade-dominant flag = an MEP with max ψ ≥ 0.5. Suspect conflict = a conflict
  between two OWN branches (each the UMI majority in ≥ 50% of its cells) that rarely co-occur (m_AB / min(n_A, n_B) < 0.5).
- Grid: tie {>, ½, ≥} × τ {0.05, 0.10, 0.15, 0.20} × w_min {2, 3} = 24 settings × 5 arms. All clones with ≥ 2 cells on the tape; reported
  by clone size (2–19, ≥ 20).

**What could make it wrong.** Defeated: contamination and doublets that lose to the own molecule (any intensity); capture-wide leakage (no
null needed); arbitrary ClonalBC cut times (labels only group). NOT defeated: copies co-detected in ≤ ~2τ of cells (Initial's continuum
sits there); subclade-dominant copies (flag only); false conflicts from ties / residual doublets in small nodes — these manufacture
subclade-structured missingness that mimics row A9, so suspect conflicts are reported; there is no ground truth for lineage splits.
- **Stop** (no grid numbers reported): solvers disagree on any node's optimum weight ⇒ bug.
- A setting is **admissible** in an arm iff 100% of reached K4 high-band forks are conflicts (a fork whose parent was dropped earlier is
  counted separately as "not reached").
- **No plateau** (Jaccard of conflict-pair sets < 0.8 between every pair of neighbouring τ among admissible settings) ⇒ the setting is not
  data-determined ⇒ re-propose with a semi-synthetic truth. Do not tune.

**Output.** `src/41_k6_mes.py <arm>` (one job per arm, all 24 settings; Mouse3 first as smoke test — solver check + runtime — then the
other four), `src/42_k6_figs.py`; `results/k6_<arm>.json` (aggregates), `results/k6_pairs_<arm>.tsv.gz` (GITIGNORED). No edit table yet.
```
Solver check (per arm, all settings pooled):
arm     nodes ≥2 symbols  pieces  max piece  pieces>15  optimum agree   same set (ties)  time compl./clique/brute (s)  union≠sum nodes
Mouse3        4,210        1,130      6          0      4,210 / 4,210   4,207 (3)        2.1 / 9.8 / 30.5              12
Grid (per arm, 24 rows; placeholder):
tie  τ     w_min  K4 caught  conflicts  Jaccard to τ±0.05  entries changed  missing added  suspect conflicts  dominant flags
½    0.10  2      15 / 15    131        0.93 / 0.95        0.21%            0.05%          4                  1
```
- Entries changed / missing added = share of all cell × tape entries whose recorded sequence changes / becomes missing vs the no-filter table
  (same molecules, cell reports its UMI-majority sequence). Missing added has no-effect value 0.
- Figures: (a) per arm, histogram of s over all tested pairs, τ grid marked, K4 forks as ticks — expected low mode ≲ 0.05, high ≳ 0.25;
  (b) per arm, each metric vs τ, one line per tie rule, w_min by line style.
- **Reading rule.** Solver agreement must be exact. **Decisive:** τ = 0.10 admissible in all five arms at some (tie, w_min) with Jaccard ≥ 0.9
  to both τ neighbours. **Marginal:** Jaccard 0.8–0.9, or admissible in only some arms. Arm differences are reported, not averaged.
- **Cost:** input as K5a′ (`src/28` build_entries dominates); 24 descents per arm (estimated minutes–tens of minutes, not measured);
  memory as K5a′; `-p cpu`.

**Decisions + clarification (2026-11-12, Justin).** Exact UMI tie between two MES sequences in one cell ⇒ record the deeper. Variant
collapse kept. networkx installed. Proposal itself NOT yet approved.
- *"Untested directions count as exclusive"* means: since w_{B|A} counts only cells carrying BOTH symbols, w_{B|A} ≤ m_AB. A direction whose
  count floor fails (w_{B|A} < w_min) has too little co-detection to judge and defaults to "no conflict". This is distinct from a TESTED
  exclusive direction (w ≥ w_min, p ≤ τ). Consequences: a pair co-detected in < w_min cells is always an MEP; a symbol seen in one cell can
  never conflict, so it is always kept. Default chosen because the opposite (untested ⇒ conflict) would drop small genuine branches and
  manufacture subclade-structured missingness (row A9 confound). Cost: a real copy rarely co-detected (small node / low capture) passes as an
  MEP and both copies are kept ⇒ the cells split between copies on that tape.
- ⏳ Proposed amendment (needs go with the proposal): report per setting the share of pairs (i) untested (m_AB < w_min) and (ii) the share whose
  max direction fails only on the count floor), by node size, so the reach of the default is visible.

### RESULT (2026-11-12): K6 Mouse3 smoke test — solvers agree, K4 15/15 everywhere; STOPPED before the other arms on two findings
`src/43_k6_mes.py Mouse3` (job 10444624, 28 s, 2.2 GB; renumbered from the proposed 41, which was taken). Inputs: 106 clones, 161,511
entries in clones ≥ 2 cells, 168,278 molecules; prefix tree 156,346 nodes (29,048 with ≥ 2 children), 2,737 co-occurring sibling pairs.
- **Solver check PASS.** 352 distinct node problems over the 24 settings: production (conflict-graph pieces, exact branching), clique
  enumeration of the MEP graph (networkx) and brute force agree on the optimum in 352/352, and on the SET in 352/352 (0 ties). Self-test
  3,000 random graphs, 0 disagreements. Largest piece 6 symbols; ≤ 10 maximal cliques per node; no cap hit. Total solve time: complement
  0.006 s, clique 0.019 s, brute 0.034 s ⇒ complement fastest, as Justin expected; all negligible here. Union-coverage objective picks a
  different set in 17/352 problems, gaining ≤ 3 cells ⇒ sum vs union immaterial on Mouse3.
- **Admissible in all 24 settings** (K4 high-band forks 15/15 reached and caught in every setting).
- Default (½, τ 0.10, w_min 2): 426 conflict pairs in 240 nodes, 84% at site 1; median ψ_large 0.71 (copy-like). Entries whose reported
  sequence changes vs the unfiltered UMI-majority table: **1.02%** (2–19-cell clones 0.67%, ≥ 20 1.26%); entries made missing **0.28%**
  (no-effect value 0 for both). Suspect conflicts 2. 55 nodes hold a TRIANGLE of mutual conflicts (≥ 3 copies, or 2 copies + an
  always-losing minor symbol; not separated).
- ⚠ **Finding 1 — τ is inert on Mouse3; w_min is the operative knob.** Among pairs passing the count floor, only 8 are non-conflicts
  (s ≤ 0.33) against 426 conflicts (10th percentile s = 0.375) ⇒ nothing lives in τ 0.05–0.20, so neighbouring-τ Jaccard is 0.99 by
  construction and the proposal's plateau test is uninformative. w_min 2 → 3: conflicts 426 → 281, Jaccard **0.66** (w_min 3 ⊂ w_min 2);
  the loss is concentrated in nodes < 20 cells (275 → 152; ≥ 20: 151 → 129). Effect on the table is small: changed 1.02 → 0.94%,
  missing added 0.279 → 0.269%. Reading: small-node calls are under-determined by the data, not tuned by τ.
- ⚠ **Finding 2 — my blind-spot monitor does not measure the blind spot.** "Reported sequence passes through a branch carried by this
  cell alone" fires on 34% of entries (49% in 2–19-cell clones), 87% of them at sites 3–6: it is dominated by GENUINE single-cell
  terminal writes. Withdrawn; do not quote. Re-proposal below.
- Amendment (proposal) column as defined: among CO-OCCURRING pairs, 72–79% have m < w_min = 2 in every node-size bin; pairs never
  co-detected outnumber co-detected ones 30–150× in every bin. Untested-MEP "dominant flags" (2,210) are tiny pairs (m = n = 1–2) and
  carry no information; tested dominant flags = 6.
- ⏳ **Re-proposal (needs go before the other four arms):** (a) blind-spot monitor = reported entries that depart from their clone at a
  node of ≥ 10 cells where the cell is alone and the dominant sibling holds ≥ 90% of the node's cells; for those with depth ≥ 2, the share
  whose full sequence matches a kept molecule of ANOTHER clone in the same capture, against the same share for ordinary reported entries
  of matched depth (the excess is the contamination signature); (b) reading rule adds w_min stability (Jaccard between w_min 2 and 3 and
  the change in entries changed / missing added), reported by node size; the τ plateau is reported but no longer decisive alone.

### RESULT (2026-11-13): K6 on all five arms — the algorithm is fixed, the setting is NOT data-determined in w_min
Justin's go 2026-11-13 (statistics only: blind-spot monitor + w_min stability; algorithm unchanged). Jobs 10636542–47, 0.5–6.5 min,
≤ 14 GB. ✅ Mouse3 rerun reproduces the smoke test exactly (all 24 settings, solver check, score histograms).
Figures `figures/q0_k6a_score_hist.png`, `figures/q0_k6b_grid.png` (`src/44`).
- **Solvers agree everywhere:** 20,532 distinct node problems (Initial 12,249 / Subclone 6,058 / M1 1,300 / M2 573 / M3 352), same optimum
  AND same set in all, 0 ties. Brute force covers all but 325 pieces > 15 symbols (Initial 21, Subclone 275, M2 29), which the clique search
  alone checks; largest piece 68 symbols, up to 12,456 maximal cliques in one node, no cap hit. Production is ~100× faster than the clique
  search on Subclone (0.27 vs 27 s). Union-coverage would pick a different set in 151–1,233 problems per arm, median gain 1–3 cells.
- **Admissible in 24/24 settings in every arm:** all 190 K4 high-band forks (82 / 12 / 62 / 19 / 15) reached and caught in every setting.
- Default (½, 0.10, 2), share of entries whose reported sequence changes / becomes missing (no-effect 0): Initial 0.66 / 0.13% ·
  Subclone 1.14 / **1.08%** · M1 0.96 / 0.33% · M2 1.01 / 0.50% · M3 1.02 / 0.28%.
- **τ by the proposal's rule: decisive** (neighbour Jaccard ≥ 0.93 in every setting of every arm). ⚠⚠ **Correction to my Mouse3 reading
  "τ is inert":** true for Mouse1/Mouse3 only. Initial and Subclone have hundreds of tested pairs at s 0.05–0.30 (fig a), and in Subclone and
  Mouse2 τ moves the TABLE even while the conflict-set Jaccard stays ≥ 0.93: missing added 1.31 → 0.84% (Subclone) and 0.64 → 0.44% (M2)
  across τ 0.05 → 0.20; suspect conflicts 1,670 → 660 and 51 → 16. ⇒ conflict-set Jaccard understates a setting's effect where a few
  large-node pairs carry it; the table metrics, not Jaccard, are the stability measure.
- ⚠ **w_min is NOT stable in any arm:** Jaccard (w_min 2 vs 3, at ½, 0.10) 0.42 / 0.54 / 0.58 / 0.58 / 0.66, below the proposal's 0.8 in all
  five; the loss is in small nodes (2–4 cells: 0.03–0.16). Table effect: changed −0.04 to −0.20 pts (Initial largest, 0.66 → 0.46%),
  missing added −0.01 to −0.14 pts (Subclone largest). ⇒ by the proposal's no-plateau rule, **the setting is not data-determined; do not
  tune — choose w_min (and τ for Subclone) on a semi-synthetic truth.**
- ⚠⚠ **Subclone suspect conflicts: 1,270** (two own branches, rarely co-detected) at the default, against 2–107 elsewhere. The smaller sides hold
  ≤ 26,642 cells = **≤ 0.69% of entries** (upper bound, reachability ignored) against Subclone's 1.08% missing added ⇒ up to ~⅔ of Subclone's
  added missingness may be GENUINE subclades deleted by false conflicts (cross-contamination in > τ of a branch's cells; Subclone has the
  known leakage, Q ≈ 0.3). Median co-detection in these pairs is 30% of the smaller branch — ambiguous between leakage and poorly
  co-detected copies. If false, this manufactures exactly the subclade-structured missingness read as heritable loss (row A9). Other arms ≤ 0.13%.
- ⚠ **Blind-spot monitor: the depth-matched control is invalid** (excess −29 / −14 / −10 / −4 pts in Subclone / M1 / M2 / M3; +1.1 Initial).
  Candidates are unique within their clone, hence rare sequences, while ordinary entries match other clones through common sequences and
  related, separately labelled clones (the Step 1D lesson) ⇒ the control is not matched on sequence frequency. Withdrawn as an excess.
  What survives is an UPPER BOUND on blind-spot entries traceable to a labelled clone in the same capture: candidates (entries departing alone
  from a ≥ 90%-dominant node of ≥ 10 cells, 0.25–1.42% of entries) whose full sequence matches another clone = **0.030 / 0.035 / 0.197 / 0.040 /
  0.133% of entries** (Initial / Subclone / M1 / M2 / M3). Not covered: sources outside labelled clones or the capture, and depth-1 candidates
  (1,202 Initial, 490 Subclone, ≤ 65 per mouse).
- Untested share (amendment), default: 64–94% of co-detected pairs have m < 2, highest in 2–4-cell nodes; pairs never co-detected
  outnumber co-detected ones by 30–150×.
- **⇒ NEXT (each its own proposal):** (1) semi-synthetic ground truth — inject known copies and known cross-contamination into real clones
  and measure, per (τ, w_min), copies caught vs genuine splits wrongly dropped; this picks the setting. (2) Decompose Subclone's suspect
  conflicts (leakage vs low-co-detection copies) before any Subclone table is written.

### PROPOSAL (2026-11-13): K6-S — a semi-synthetic ground truth to validate K6 and choose (tie, τ, w_min)
**Question.** On real clones with KNOWN injected copies and KNOWN distinct lineages, which K6 setting catches copies while leaving genuine
splits intact, and is Subclone's suspect-conflict excess what natural cross-contamination produces? A setting that passes ⇒ it writes the
edit table; none passes in an arm ⇒ that arm needs an extra rule, not a setting; Subclone's suspects matching the injected false-conflict
rate ⇒ they are leakage-driven deletions and must be repaired before Subclone is used.

**Design (algorithm unchanged; only its input is altered).**
- *Test C — transplanted copies (sensitivity).* For a clone C and two of its tapes z ≠ z′, relabel every kept molecule of z′ in C's cells as z
  (fresh molecule ids), then run K6 on C × z. The transplant is a real separately-integrated, separately-expressed, heritable record ⇒ a
  realistic second copy: its own Λ_pre prefix, subclade splits, UMI counts and per-cell capture. Thinning ν ∈ {1, 0.5, 0.25} (each cell's
  transplanted molecules kept with probability ν) spans co-detection down into the known blind range (≲ 2τ). Truth: two sources.
  **Caught** ⇔ at the node where host and transplant first diverge, the selected set holds branches of ONE source only; report which source won.
- *Test G — merged distinct lineages (false conflicts).* Pool two clones A, B on one tape z, using only cells in captures they share (so the
  natural ambient/doublet traffic between them is present, not simulated). Truth: two genuine lineages ⇒ any conflict between an A-branch and
  a B-branch (each ≥ 90% owned by its clone) at their first divergent node is **false**. Relatedness guard (Step 1D lesson): keep pairs whose
  site-1 consensus agrees on ≤ 10% of commonly captured tapes (chance ≈ q = 0.017; relatives agree on most).
- Sampling per arm (seeded): ≤ 2,000 (C, z, z′) triples and ≤ 500 (A, B) pairs × their common tapes, stratified over node size
  (2–4, 5–9, 10–19, 20–99, ≥ 100 cells) so Subclone-sized nodes are represented. All 24 settings on each.

**Math.** Per setting s and arm: sensitivity Se_s(ν, size) = caught / injected (no-effect 0, ideal 1); false-conflict rate FC_s(size) = merged
pairs with ≥ 1 cross-lineage conflict / merged pairs (ideal 0); entry costs = share of the synthetic clone's entries made missing that belong to a
genuine branch (Test G) and share still reporting the losing source (Test C). Realism: achieved co-detection φ = cells with both sources /
cells with either, and flip rate r (as K4), both at ν = 1.

**What could make it wrong.** Defeated: the missing ground truth (truth is known by construction); unrealistic contamination (Test G keeps the
real between-clone traffic). NOT defeated: (i) transplanted z′ may be expressed less like a same-TargetBC copy than real copies are ⇒ realism
check; (ii) between-clone ambient may be weaker than between sibling SUBCLADES of one clone (same organ niche, homotypic doublets) ⇒ FC is a
lower bound for within-clone splits; (iii) the relatedness guard may leave residual relatives ⇒ FC biased up. **Abandon** (re-propose, do not
reinterpret) if at ν = 1 achieved r falls outside 0.25–0.55 or median φ outside 0.3–0.7 (K4: r 0.36–0.45, φ̂ 0.45–0.51), or < 50 guarded pairs
in an arm.

**Output.** `src/45_k6_synth.py <arm>` (reuses `src/43` unchanged; Mouse3 first as smoke test) → `results/k6s_<arm>.json`; `src/46_k6s_figs.py`.
```
Realism (per arm):   arm  transplants  median φ (ν=1)  median r (ν=1)   K4 φ̂ / r      guarded pairs
                     M3      1,200          0.48            0.41        0.47 / 0.40       310
Per setting (24 rows per arm; placeholder):
tie  τ     w_min  Se ν=1 / 0.5 / 0.25   FC small (<20) / large (≥20) nodes   genuine entries made missing   losing source still reported
½    0.10  2      0.99 / 0.93 / 0.71    0.4% / 2.1%                          0.02%                          0.01%
```
Figure: per arm, Se (ν = 1) vs FC, one point per setting (colour = tie, marker = w_min, τ labelled); second panel Se vs achieved φ.
**Reading rule.** Choose, among settings with FC ≤ 1% at every node size in every arm, the one with the highest minimum Se(ν = 1); ties → fewer
genuine entries made missing. **Decisive:** that setting has Se(ν = 1) ≥ 0.95 in all arms. **Marginal:** 0.80–0.95, or FC ≤ 1% only in some arms
(report arm-specific). No setting reaches FC ≤ 1% in an arm ⇒ that arm needs a contamination-aware rule (new proposal). Subclone: compare
FC at its node sizes with its observed suspect-conflict rate — comparable ⇒ suspects are leakage-driven; far lower ⇒ they are something else.
**Cost:** input as `src/43` (≤ 6.5 min, ≤ 14 GB) plus ~2,500 small re-runs of the per-clone tree per arm (estimated minutes); `-p cpu`.
**Amendments under discussion (2026-11-13, Justin's questions; pending go).**
- ⚠ Cell-level thinning withdrawn: it removes whole cells' copy molecules but leaves the survivors at full UMI strength, which models no real
  process. The real process is a weakly expressed or poorly captured integration (the tape axis, β_z): fewer transcripts ⇒ fewer UMIs per
  molecule AND fewer detections (through n_UMI ≥ 2). ⇒ Justin's alternative adopted: stratify donor tapes z′ by their NATURAL recovery in C
  (share of C's cells with a kept edited z′ molecule) and report Se against achieved co-detection φ. Fallback only if the natural range does not
  reach φ < 0.2: binomial UMI thinning (each UMI kept with probability ν, molecule rule re-applied), which reproduces both effects.
  ⚠ Natural low-recovery donors are also shallower (dropout–depth corr −0.33 to −0.63) ⇒ report donor depth alongside.
- Test G: stratify by (smaller, larger) branch size within the shared captures. The contamination a cell receives from a lineage scales with
  that lineage's abundance in the capture (ambient and doublet partners are capture-wide), whether it is an unrelated clone or a sibling
  subclade ⇒ caveat (ii) reduces to abundance matching; homotypic-doublet excess within a clone remains the unmatched part.
- ⚠⚠ **Ownership guard REPLACED (Justin caught it, 2026-11-13).** "Branch ≥ 90% owned by one clone" censors the very scenario Test G tests:
  contamination erodes branch purity (presence-based: A 10 cells + 10 contaminated B cells ⇒ X-branch 50% A ⇒ excluded). Counting cells by
  majority molecule fixes that example but still fails when stray X lands in B cells whose own Y was not captured (X is then their majority;
  2% of 1,000 B cells ⇒ X 33% A-owned ⇒ excluded) — the small-A / large-B case that matters most. **New rule:** each clone's symbol at a node
  = its DOMINANT symbol (majority molecule in the most of that clone's cells), decided from that clone's cells alone BEFORE pooling; score
  (A's symbol, B's symbol) after pooling with NO purity requirement; skip a level only on a chance collision (identical dominant insert),
  scoring the first site where the dominant sequences differ; stratify by true clone sizes in the shared captures, not pooled branch sizes.
- ⭐ Proposed addition (needs go): Test G measures the blind spot directly — share of B cells whose REPORTED sequence is A's symbol (stray
  molecule winning where the own one is missing), with known truth and built-in abundance matching; replaces the failed depth-matched control.
  ✅ **Addition APPROVED (Justin, 2026-11-13).** Definition: BS_{A→B} = B cells (shared captures, evaluable on z) whose REPORTED sequence passes
  through A's dominant symbol at the scored node ÷ B cells evaluable on z; both directions per pair; per setting; stratified by the donor's
  share of the shared captures' cells (contamination scales with abundance). No-effect value 0. Compare with the earlier upper bound
  (0.03–0.20% of entries) after scaling by abundance. ⏳ The K6-S run as a whole still awaits an explicit go.

### RESULT (2026-11-13): K6-S Mouse3 smoke test — passes both abandon rules; three reading points before the other arms
Approved 2026-11-13. `src/45_k6_synth.py Mouse3` (job 10721767, 2.3 min, 2.2 GB): 2,000 transplants (25/25 strata filled), 495 guarded pairs
→ 9,828 merged units (site-1 agreement quartiles 0.009 / 0.018 / 0.027, max 0.10).
- ⚠ **Correction made before the run:** the proposal compared co-detection with K4's φ̂, but φ̂ is a UMI SHARE (U_B/(U_A+U_B) in cells holding
  both). The realism check now uses UMI share and K4's flip r, on K4-shaped transplants (host ≥ 20 cells, both recoveries ≥ 0.5).
- **Realism PASS** (418 K4-shaped): UMI share 0.49 (K4 0.45–0.51), flip r 0.34 (K4 0.36–0.45; band 0.25–0.55). Co-detection quartiles over all
  transplants 0.24 / 0.48 / 0.67 (no K4 reference).
- **Test C** at (½, 0.10, 2): Se 0.75 over the stratified sample; K4-shaped 0.99. By host size 0.33 / 0.72 / 0.86 / 0.92 / 0.92 (2–4 … ≥ 100
  cells); by co-detection 0.22 / 0.58 / 0.64 / 0.81 / 0.89 (< 0.1 … ≥ 0.5); by donor recovery 0.47 → 0.89. Every miss is "no conflict
  called". Probe (not committed): of 502 misses, the two dominant branches co-occur in 0 cells in 159, 1 cell in 187 (untested at w_min 2),
  ≥ 2 in 156; in hosts ≥ 20 the donor branch is a median 3 cells and tested misses have ψ_large 0.05–0.10 (caught 0.33–0.75) ⇒ misses are
  EVIDENCE-LIMITED (weak donors), not harmless subclade mixing (my guess, wrong). Residual cost: 8% of a unit's reported entries still from
  the minority source, mean.
- **Test G:** FC 0.12–0.15% in every setting (< 20-cell nodes 0.08–0.14%, ≥ 20 0.17%); finest bins ≤ 0.5% except 10–19|≥ 100 = 1.02%
  (1 of 98 units). Genuine dominant dropped for any reason 0.9–1.2%; genuine entries lost 0.26–0.39% of unit entries.
- **Blind spot:** BS = 0.22% of recipient cells report the other clone's symbol after filtering (0.26% before), and it does NOT rise with donor
  abundance (0.24% at < 1% abundance, 0.14% at 10–25%) ⇒ mostly independent recurrence of a common insert, not contamination; ≤ 0.22% is an
  upper bound on the contamination part.
- **Trade-off (Mouse3):** w_min 2 → 3 costs ~15 pts of Se (0.75 → 0.60) for ≤ 0.03 pts of FC; ties "≥" add ~3 pts Se at no FC cost; τ barely
  matters. The selection rule would pick (≥, 0.05, 2): Se 0.78, K4-shaped 0.99, FC 0.15%.
- ⏳ **Reading points needing Justin before the other arms:** (1) the decisive line "Se(ν = 1) ≥ 0.95" referred to unthinned transplants;
  with natural-recovery donors the overall Se is set by the sampling design ⇒ proposal: decisive on K4-shaped Se, with stratum curves and
  the residual minority-source share reported; (2) the FC criterion applied to the mock's two columns (< 20 / ≥ 20), fine bins descriptive
  (a 1-in-98 bin otherwise fails it); (3) BS read as an upper bound because recurrence dominates.

### RESULT (2026-11-14): K6-S on all five arms — Subclone fails the false-conflict test; Test C's scoring is wrong where site 1 has subclade structure
Justin's go 2026-11-14 with the three reading points. Jobs 10907440–43 (2–8.5 min, ≤ 14 GB). `src/46_k6s_figs.py` → `results/k6s_summary.json`,
`figures/q0_k6s_a_tradeoff.png` (fig b not drawn: no setting chosen).
- **Realism PASS in every arm** (K4-shaped; UMI share / flip r): Initial 0.39 / 0.33 · Subclone 0.47 / 0.39 · M1 0.48 / 0.35 · M2 0.50 / 0.36 ·
  M3 0.49 / 0.34 (K4 0.45–0.51 / 0.36–0.45; band 0.3–0.7 / 0.25–0.55). Initial's UMI share is the lowest.
- **Guarded pairs:** 464 / **56** / 495 / 495 / 495; site-1 agreement ≤ 0.10 everywhere. Subclone has 13 clones ⇒ 56 pairs (abandon floor 50),
  nearly all large–large, and its 1,058 units are correlated within pairs.
- ⚠⚠ **Test G: Subclone FAILS in every setting.** False conflicts in units whose larger clone has ≥ 20 cells: **4.6–12.6%** (12.2% at ½, 0.05, 2 →
  5.6% at ½, 0.20, 2; 8.9% at the default), against ≤ 0.63% in all four other arms (< 20-cell units ≤ 0.18% everywhere). ⇒ by the reading
  rule no setting is admissible in all arms, and **Subclone needs a contamination-aware rule, not a setting.** This is direct evidence that real
  between-clone traffic in Subclone is enough to call false conflicts between genuine lineages in large nodes ⇒ its 1,270 suspect conflicts
  (≤ 0.69% of entries) are plausibly leakage-driven deletions of genuine subclades (row A9 risk). Caveat: 56 pairs from 13 clones.
- **Test C (dominant-symbol scoring), K4-shaped Se at (½, 0.10, 2):** Initial **0.69** · Subclone 0.99 · M1 0.99 · M2 0.97 · M3 0.99.
  ⚠⚠ **The scoring is wrong for Initial's shape.** Of Initial's 106 K4-shaped misses, **65 dropped BOTH dominant branches** (54 with the
  conflict called); its dominant branches cover only ~60% (host) / ~36% (donor) of host cells ⇒ site-1 subclade structure (tapes often still
  empty at the founder). The clique then keeps a mix of minor branches from both sources, which is harmless when no cell holds two kept
  sources, yet "exactly one dominant kept" scores it as a miss. 41 misses keep both dominants (mostly ≤ 1 co-detected cell ⇒ evidence-
  limited, as in Mouse3). Mice: 3–5 K4-shaped misses each. Probe scripts in `logs/` (not committed).
- **Blind spot (upper bound, recurrence included):** 0.81% of recipient cells (Initial) · 0.26–0.35% (Subclone) · 0.12% (M1) · 0.19% (M2) · 0.22% (M3).
- Among the four non-Subclone arms, every setting has FC ≤ 0.63%; w_min 3 costs 13–19 pts of overall Se for ≤ 0.2 pts of FC; ties "≥" and
  τ 0.05 give the highest Se. Setting choice WITHHELD until Test C is re-scored.
- ⏳ **Re-proposal (needs go): outcome-based Test C scoring.** Residual co-held share R = unit cells holding SURVIVING molecules of both
  sources ÷ unit cells with any surviving molecule (unfiltered value = co-detection). **Caught ⇔ fewer than 2 cells still hold both sources**
  (fixed across settings, so Se is comparable). Report R, cells made missing by the filter, and the old dominant-symbol score (both-kept /
  both-dropped split) beside it. Same units, same seeds; Test G and the blind spot unchanged.

### PROPOSAL (2026-11-14): K6-T — choose τ on a copy-vs-deletion trade-off curve (no contamination-aware rule)
Justin's direction (2026-11-14): no contamination-aware rule; pick τ to catch copies that would flip while adding little missingness from
false deletions, shown as an intuitive curve across arms plus a map of when a pair is called.

**Question.** Is there one τ (with tie rule and w_min) that catches ≥ 95% of K4-shaped copies in every arm while deleting genuine lineages in
≤ 1% of large-node merged units, Subclone included? Yes ⇒ that setting writes the edit table and Subclone needs no extra rule. No ⇒ the knee
of the curve plus an explicit flip-versus-missing weight (Justin's call) decides, and Subclone's residual cost is quoted with the table.

**Math.** Symbols as K6 (clone × tape × parent node; U, n_A, w_{B|A}, h, τ, w_min).
- Per sibling pair, the stronger direction: k = w (cells where the other symbol is at least as strong; ties weighted h), n = that branch's cells,
  p = k/n. Conflict ⇔ **p > max(τ, w_min/n)** — one boundary in the (n, p) plane: the count floor w_min/n for small n, τ for large n.
- **Test C, outcome scoring (replaces "exactly one dominant kept").** Co-held cells R₁ = unit cells holding SURVIVING molecules of both sources
  (before filtering R₀ = co-detected cells). **Caught ⇔ R₁ < 2** (fixed across settings). Flip entries: f₀ = unit cells whose unfiltered report
  comes from the minority source (source reported in fewer cells); f₁ = the same after filtering, set to 0 for caught units. **y = flip entries
  prevented = 1 − Σf₁/Σf₀** (pooled over units, entries). No-effect 0, ideal 1.
- **Test G cost.** Lost entries ℓ = owner cells whose unfiltered report passes through a dominant symbol that was dropped, and whose report
  changed or vanished, counted only in units where the cross-lineage pair was a conflict. **x = genuine entries deleted = Σℓ / Σ unit entries**
  (all units; also for units whose larger clone has ≥ 20 cells). No-effect 0.
- FC (≥ 20-cell units), as before. Uncertainty: bootstrap over whole clone pairs (G) and whole clones (C), B = 1,000, 95% percentile intervals.
- Grid: ties {>, ½, ≥} × **τ {0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50}** × w_min {2, 3} = 48 settings; same units and seeds as K6-S.

**What could make it wrong.** Defeated: the missing ground truth (synthetic), Initial's harmless subclade mixing scored as misses (outcome
scoring). NOT defeated: (i) contamination between unrelated clones may understate that between sibling subclades (homotypic doublets) ⇒ x
and FC are lower bounds; (ii) Subclone rests on 56 pairs from 13 clones ⇒ wide intervals (shown); (iii) x and y are per-event rates, not
arm-level counts (the real prevalence of copies vs genuine splits is unknown) ⇒ a companion panel shows the actual edit-table movement;
(iv) τ is chosen on the same arms it will be applied to (one scalar; mild). **Stop (bug, not a finding)** if, in the mice — where site 1 shows
little subclade structure — K4-shaped Se under outcome scoring differs from the dominant-symbol score by > 0.05.

**Output.** `src/45` amended (τ grid, outcome scoring, per-pair (n, k, p) of each synthetic test pair, per-unit cells); `src/43` rerun with the
extended τ grid (statistics only, algorithm unchanged) for the real-table panel and the real-pair background; `src/47_k6t_figs.py`.
- **Fig 1 `q0_k6t_map.png`** — one panel per arm: x = n (cells in the branch, log), y = p; synthetic copies (filled if caught / hollow if
  missed; size = co-detection), synthetic distinct-lineage pairs (open circles, red if falsely called), real pairs as grey density; boundaries
  p = max(τ, w_min/n) for τ = 0.10, 0.20, 0.30, 0.50, solid w_min 2 / dashed 3; drawn at the chosen tie rule.
- **Fig 2 `q0_k6t_choice.png`** — (left) one curve per arm: x = genuine entries deleted (%), y = flip entries prevented (%), points labelled
  by τ, w_min 2 solid / 3 dashed, bootstrap bars; (right) real edit table vs τ: entries changed and missing added (% of the arm's entries).
```
Chosen-setting table (one row per arm; placeholder):
arm      tie τ    w_min  FC ≥20 cells [95% CI]  Se K4-shaped (outcome)  flip entries prevented  genuine entries deleted  real: changed / missing added
Subclone ½   0.30  2     0.8% [0.2, 2.1]        0.97                    0.93                    0.10%                    0.9% / 0.5%
```
**Reading rule.** Choose the SMALLEST τ (ties → w_min 2, then the tie rule with the highest minimum y) such that in every arm FC (≥ 20-cell
units) ≤ 1% and K4-shaped outcome Se ≥ 0.95. **Decisive:** such a common τ exists and Subclone's FC interval upper bound ≤ 2%. **Marginal:**
it exists only with arm-specific τ, or Subclone's interval crosses 2%. **None:** present the knee of Fig 2 and decide with an explicit weight
(e.g. one flipped entry = two missing entries — a flip writes false history, a missing entry only costs information the dropout model
already handles); Justin's call. **Cost:** minutes per arm for each of `src/43` and `src/45`; `-p cpu`.

### RESULT (2026-11-14): K6-T STOPPED by its pre-set check — the outcome rule "< 2 co-held cells" does not scale with unit size
Approved 2026-11-14. `src/43` rerun with τ to 0.50 (statistics only; the earlier 24 settings reproduce exactly). `src/45` amended (first submission
failed on a 3-vs-4 tuple unpack, fixed and rerun; the earlier 24 settings reproduce exactly). **Stop check fired:** in the mice, K4-shaped
outcome Se differs from the dominant-symbol score by 0.38 / 0.45 / 0.63 (M3 / M2 / M1) > 0.05 ⇒ per the proposal, a defect, not a finding.
Nothing below is interpreted; `src/47` (figures, choice) NOT run.
- **Diagnosis (Mouse3, ½ / 0.10 / 2):** of 418 K4-shaped transplants, 415 are dominant-caught; among them the filter takes co-held cells from a
  median R₀ = 79 to R₁ = 1 (quartiles 0 / 2; 90th percentile 4) — 0.7% of co-held cells remain at the median, 2.6% / 7.1% at the 75th / 90th.
  The residue is minor branches each co-detected with the other source in ~1 cell, which the count floor can never act on by design. An
  ABSOLUTE cut (R₁ < 2) therefore fails large units on a handful of untestable cells (outcome K4-shaped Se 0.72 vs dominant 0.99). My design
  error. The f-based flip metric y inherits the same cut (f₁ zeroed only for "caught" units) ⇒ also withdrawn.
- ⏳ **Re-proposal (fixed in advance, not tuned on these data):** y = co-held cells resolved = **1 − ΣR₁ / ΣR₀** (entries; scale-free; harmless subclade
  mixing leaves no co-held cell, so it scores correctly; no threshold). **Caught ⇔ R₁ ≤ 0.1·R₀** (≥ 90% of the unit's co-held cells resolved).
  Stop check unchanged (mice, |outcome − dominant| ≤ 0.05 on K4-shaped). Computable from the stored R₀ / R₁ columns — no rerun of `src/45`.

### RESULT (2026-11-14, cont.): the scale-free re-scoring also trips the check — and the CHECK's premise is what is wrong
Approved re-scoring (y = 1 − ΣR₁/ΣR₀; caught ⇔ R₁ ≤ 0.1·R₀) applied in `src/47`; the pre-set check stopped it before any choice or figure:
max over the 48 settings of |outcome − dominant| K4-shaped Se = 0.13 / 0.13 / 0.23 (M3 / M2 / M1), Subclone 0.08, Initial 0.52.
- **Where (diagnostic):** systematic, not at extreme settings — 27–58 (Mouse3) and 35–88 (Mouse1) K4-shaped units are dominant-caught yet keep
  > 10% of their co-held cells, against 0–5 units the other way.
- **What (probe, Mouse3 ½ / 0.10 / 2, 29 such units, 228 residual co-held cells):** of the losing source's surviving molecules in those cells,
  **225 sit on OTHER branches at the scored site** (minor branches of the losing copy) and 6 collide into the kept dominant branch. Each minor branch
  is co-detected with the kept copy in too few cells to be tested, so it counts as exclusive and survives — the cost of "untested directions count
  as exclusive" flagged on 2026-11-12, now measured. Cells holding the kept copy plus a surviving minor branch of the other still flip.
- ⚠ **Correction (mine):** the stop check assumed outcome and dominant scores agree in the mice "because site 1 shows little subclade
  structure". That premise was wrong — the dominant score is blind to minor branches of the losing copy. The outcome score measures the real
  residual flip exposure; the check, not the metric, was mis-specified. Disclosed: the rule was set before the data, the diagnosis after.
- ⚠ **Consequence seen during the diagnosis (not a reading):** mouse K4-shaped outcome Se is ≤ ~0.94 at every setting (e.g. Mouse3 ½ / 0.10 / 2:
  0.93, Mouse1 0.86), so the decisive line "≥ 0.95 in every arm" is likely unreachable ⇒ the reading rule's "none" branch (knee + explicit weight).
- ⏳ **Decision needed (Justin):** (a) accept the outcome score as the y-axis and retire the stop check (optionally replace it with a directional
  sanity check — outcome-caught-but-dominant-missed ≤ 2% of K4-shaped units, observed 0–5 of 377–418 — disclosed as chosen after seeing it);
  then run `src/47` and read via the knee; and/or (b) consider a K6 extension that also removes the losing copy's minor branches (an algorithm
  change, own proposal).

### RESULT (2026-11-14, cont.): K6-T read via the knee (option a) — no setting meets both targets; recommendation for Justin
Justin chose option (a): outcome score kept as the y-axis, pre-set stop check retired (its premise was wrong). One-way sanity check (chosen after
seeing the data, disclosed, non-blocking): outcome-caught-but-dominant-missed ≤ 2% of K4-shaped units — Initial 13% (the harmless subclade mixing
the outcome score exists to credit), Mouse2 2.5% (marginal), others ≤ 1.7%. `src/47` → `figures/q0_k6t_map.png`, `q0_k6t_choice.png`,
`results/k6t_summary.json`. Bootstrap over whole clones (C) / pairs (G), B = 1,000.
- **No setting meets "FC (≥ 20 cells) ≤ 1% and K4-shaped outcome Se ≥ 0.95" in ANY arm** — mouse outcome Se tops out at 0.88–0.95 (minor
  branches of the losing copy survive), Subclone FC ≤ 1% only at τ = 0.5. ⇒ the reading rule's "none" branch: knee + explicit weight.
- At ties ½, w_min 2 (y = co-held cells resolved; FC in ≥ 20-cell units, 95% CI; real table = changed / missing added, % of entries):
  - **Subclone:** τ 0.10 → y 96.9%, FC 8.9% [6.7, 11.3], real 1.14 / 1.08% · τ 0.20 → 94.1%, 5.6% [4.2, 7.0], 1.07 / 0.84% · **τ 0.30 → 89.4%,
    2.9% [2.0, 4.0], 0.91 / 0.63%** · τ 0.40 → 78.3%, 1.6% [0.9, 2.4], 0.59 / 0.35%.
  - **Mice:** y 96–98% at τ 0.10, 92–94% at τ 0.30, then falls fast (83–87% at 0.40); FC ≤ 0.24% everywhere; real changed and missing added
    flat up to τ 0.30 (changes ≤ 0.14 pts).
  - **Initial:** y 74% at τ 0.10, 68% at 0.20, 58% at 0.30; FC ≤ 0.5%; real changed 0.66 → 0.55%, missing 0.13 → 0.10%.
  - x (genuine entries deleted per merged-lineage entry) ≤ 0.36% everywhere (Subclone at τ 0.05), ≤ 0.04% in the mice.
  - Ties "≥" add 1–4 pts of y (most in Initial) for ≤ 0.08 pts more missing; w_min 3 lowers y (most in Initial) and trims Subclone missing ~0.1 pt.
- **Knee in entries (Subclone, the only arm where τ costs real missingness):** τ 0.10 → 0.30 removes 0.45 pts of added missing while
  changed falls 0.23 pts (an upper bound on flips no longer fixed — changed also includes false switches) ⇒ break-even at a weight of
  "one flip = two missing entries". Mice are indifferent up to 0.30; Initial prefers low τ (loses copy resolution, saves little missingness).
- **Leftover flips (for option b):** at τ 0.10, of transplanted copies, "minor branches of the losing copy left" = 467 Initial (vs 479 resolved),
  393 Subclone, 260 / 224 / 165 mice (of ~2,000) ⇒ the leak matters most in Initial; worth a K6 extension there.
- ⏳ **Justin's call:** a common τ (recommended ½ or ≥, τ = 0.20–0.30, w_min 2) or arm-specific (Subclone 0.30; Initial and mice 0.10).

### DISCUSSION (2026-11-14): Justin — flipping is the enemy; keep τ low; "no read beats a flipping read"
Justin's framing (adopted): every entry ends correct, FLIPPED (reports a sequence not its own history — from a copy OR contamination) or
MISSING; the filter's job is to turn flips into missing without turning too many correct entries into missing; missing is cheaper than a flip.
Checked against stored Test G output (½, w_min 2): contamination-driven flips (blind-spot rate) do NOT respond to τ in Initial (0.80% → 0.81%)
or the mice (0.12–0.26% → 0.12–0.25%); in Subclone 0.42% → 0.26 / 0.30 / 0.37% at τ 0.05 / 0.10 / 0.30, for 0.36 / 0.18 / 0.01% genuine entries
deleted. Mechanism: the filter removes a stray molecule only if its branch is dropped — a large lineage's strays in a small lineage's cells
survive any τ. Back-of-envelope on Subclone Test G only: flips + λ·missing is flat, minimum ≈ τ 0.10 at λ = 0.25, ≈ 0.20 at λ = 0.5.
⇒ low τ (≈ 0.10) is defensible under Justin's weighting; τ cannot fix kept-lineage contamination or the untested minor-branch leak.

### PROPOSAL (2026-11-14): K6-E — an error budget (flipped vs missing entries) to fix τ
**Question.** Which τ (ties ½ / ≥, w_min 2 / 3) minimises flipped + λ·missing entries in each arm, for λ = 0.25, 0.5, 1 (λ = the cost of a missing
entry relative to a flipped one; Justin: λ < 1)? One τ* across arms and λ ≤ 0.5 ⇒ it writes the table; arm-dependent ⇒ arm-specific τ; a flat
curve ⇒ take the lowest τ in the flat region (Justin's stringency preference).

**Math (per synthetic unit, counts of entries; truth known).**
- Copies (Test C): F_C = R₁ (cells still holding surviving molecules of both copies — a coin-flip report); M_C = cells with a report before
  filtering and none after (needs a rerun to store). Before filtering F_C = R₀, M_C = 0.
- Contamination (Test G): F_G = cells reporting the OTHER lineage's dominant symbol (= bs_AB·n_B + bs_BA·n_A); M_G = genuine entries deleted
  because the cross pair was a conflict (ℓ). Before filtering F_G = baseline blind spot, M_G = 0.
- Per arm, test and setting: rates per 1,000 unit entries, f = ΣF/Σentries, m = ΣM/Σentries; error E_λ = f + λ·m. The decision sums the two tests,
  E = E_C + E_G (each synthetic entry weighted equally — the real prevalence of copies vs contamination is unknown; separate curves shown so any
  disagreement is visible). 95% intervals by bootstrap over whole clones (C) and clone pairs (G), B = 1,000.

**What could make it wrong.** (i) R₁ overstates copy flips (only some co-held cells report the minority copy) ⇒ favours low τ; (ii) the blind-spot
count includes independent recurrence ⇒ overstates contamination flips prevented ⇒ favours low τ; (iii) equal weighting of the two tests is an
assumption; (iv) between-clone contamination may understate within-clone (homotypic doublets). (i)–(ii) push the same way, so if E still prefers
a higher τ the conclusion is robust; if it prefers low τ, say so with that caveat.

**Output.** `src/45` rerun storing M_C (and F_G counts directly); `src/48_k6e_budget.py` → `figures/q0_k6e_budget.png`: one panel per arm,
x = missing per 1,000 entries, y = flipped per 1,000 entries, two curves (copies, contamination) with points labelled by τ, the "before filtering"
point marked, iso-cost lines for λ = 0.25 / 0.5 / 1; a strip below each panel: E(τ) for the three λ. `results/k6e_summary.json`.
```
arm   λ     τ*    flipped / 1,000 (before → after)   missing / 1,000 added   E at τ* [95% CI]   E at τ 0.30
M3    0.25  0.10  14.2 → 1.1                         2.3                     1.7 [1.4, 2.0]     2.6
```
**Reading rule.** No-effect = the "before" point. **Decisive:** one τ* (± one grid step) for all λ ≤ 0.5 in every arm, and E at τ* below E at the
neighbouring grid steps beyond their intervals. **Marginal:** τ* differs by arm, or E is flat within its interval across ≥ 3 grid steps (then take the
lowest τ in the flat region). Cost: `src/45` minutes per arm; `src/48` seconds.

### AMENDMENT (Justin, 2026-11-14): K6-E's copy flips follow the UMI rule
F_C as proposed (= R₁, every co-held cell) is replaced. **A flip is a cell whose UMI-rule report (top n_UMI, exact tie → deeper) comes from
the copy that wins in FEWER cells**, counted over every cell where either copy wins — including cells that recovered only one copy.
Justin's reasoning: had the copy been called, K6 would most likely have kept the copy winning more cells. **The majority is recomputed in the
state being scored** (unfiltered reports before, filtered reports after), so a call that keeps the other copy is not scored as all-flips.
Source is known per molecule in Test C, so within-copy branching is never a flip (my "harmless subclade mixing" objection does not apply here).
Test G flips were already UMI-rule (`fg0`/`fg1`). Missing unchanged (M_C = report before, none after). Diagnostic added: how often K6 keeps the
copy winning fewer cells.

### RESULT (2026-11-14): K6-E — τ = 0.05 by the rule (MARGINAL); the choice is made entirely by copies, and 0.05 is the grid edge
`src/45` rerun (K6-E columns only; filter and sampling unchanged, Mouse3 2:19 → Subclone 7:34, ≤ 14.3 GB) → `src/48_k6e_budget.py` →
`figures/q0_k6e_budget.png`, `results/k6e_summary.json`. Units: entries (cell × tape) per 1,000 entries of the synthetic unit; no-effect =
before filtering (missing 0). Ties ½, w_min 2 unless stated; λ = cost of a missing entry relative to a flipped one.

**Reading rule applied.** τ* for λ ≤ 0.5 is 0.05 or 0.10 in every arm (one grid step ⇒ condition 1 holds), but it is not sharp against its
neighbours in Initial or Subclone (paired bootstrap difference E(0.10) − E(0.05) includes 0), and Subclone is flat over 4 steps at λ 0.5 ⇒
**marginal ⇒ lowest τ in the flat region = 0.05.** Mice: sharp at 0.05 for λ 0.25 and 0.5. Same verdict and τ in all six (tie, w_min) families;
w_min 2 beats w_min 3 (E at τ 0.05, λ 0.5: Initial 207.8 vs 229.4, mice by 3–5), ties ½ / ≥ / > within 2 of each other except Initial.
⚠ "Beyond their intervals" was implemented as a paired difference (the marginal bands overlap even where the paired difference is decisive).

**What drives it — copies (Test C).** UMI-rule flips per 1,000 unit entries, before → after at τ 0.05 → after at τ 0.30:
Initial 252 → 165 → 218 · Subclone 149 → 11 → 30 · Mouse1 209 → 29 → 47 · Mouse2 244 → 8 → 33 · Mouse3 224 → 26 → 46.
⇒ at τ 0.05 the filter removes **86–97% of copy flips in the mice and Subclone, but only 35% in Initial** (the minor-branch leak + missed
copies; K6-M's target). Missing added (whole unit) at τ 0.05 is 70–113 per 1,000 and falls only to 49–95 by τ 0.30, so raising τ buys little
missingness and costs 18–25 flips per 1,000 in every arm except Initial (+54).
**Contamination (Test G) does not move.** Flips before 1.2–8.0 per 1,000 and essentially unchanged at any τ in Initial and the mice; only
Subclone falls (4.2 → 2.6 at τ 0.05) at a missing cost of 3.6 per 1,000 (1.8 at τ 0.10). The G flip count includes independent recurrence
(upper bound), so most of it is probably not contamination at all. ⇒ the C + G equal-weighting assumption does not matter.

**⚠ Caveats (none overturns a recorded number; one limits the claim).**
- ⚠⚠ **τ = 0.05 is the bottom of the grid, and the mice are still improving there** (sharp vs 0.10). The rule picks 0.05, but the optimum may
  lie below it — "0.05" is a ceiling on τ*, not its location. Lower τ means conflict iff w ≥ w_min (2 cells), so w_min becomes the binding knob.
  The gain per step is small (mice E falls 1–2 per 1,000 from 0.10 to 0.05, λ 0.25). Extending the grid to τ ∈ {0, 0.02} is a proposal.
- **Justin's "we'd keep the majority" holds in 69–91% of calls**: K6 keeps the copy winning fewer cells in 9–10% (Subclone, Mouse3), 13–14%
  (Mouse1/2) and 22–31% (Initial) of resolved calls. This is not an error: K6 keeps the copy *present* in more cells, and the cells made
  missing are the dropped copy's single-copy cells (= its holders − co-held), so keeping the most holders minimises missingness. The
  recomputed majority scores these calls correctly.
- **These are rates conditional on a copy / contamination being present** in the unit, not edit-table rates. Real-table cost from K6-T
  stands (Subclone missing added 1.08% of entries at τ 0.10; mice flat).
- M_C counts every cell in the unit that loses its report; restricted to cells whose baseline report lies inside the transplanted pair it is
  30–105 per 1,000 instead of 70–113 (Initial's other 40 are conflicts elsewhere on the host tape). τ* with the restricted count is 0.05 in
  every arm at λ 0.25 and 0.05–0.10 at λ 0.5–1 — unchanged.
- Bootstrap clusters are thin in Subclone (13 clones for C, 53 pairs for G) and intervals are wide and right-skewed in the mice (one or two
  big clones dominate), e.g. Mouse1 E 69.6 [57.3, 117.4] at τ 0.05, λ 0.5.

**⇒ Recommendation:** τ = 0.05, ties ½, w_min 2 for the edit table, quoted as "the lowest τ tested; the optimum may be lower". Next: K6-M
(confident membership) at this setting — Initial's 165 remaining flips per 1,000 are its target — and, optionally, the τ ∈ {0, 0.02} extension.

### RESULT (2026-11-14, cont.): K6-E with τ = 0.01 and 0.02 added (Justin's request) — the grid-edge worry is resolved; 0.05 stands
Grid extended in `src/43` TAUS; `src/45` × 5 arms + `src/48` rerun. **Reproduction: every shared τ matches the 8-point run exactly (max |diff| 0).**
Per 1,000 unit entries, ties ½, w_min 2, going from τ 0.05 → 0.02 → 0.01:
- **Flips barely fall**: copies −0.1 to −1.9 in the mice, −2.6 in Subclone, +4 in Initial; contamination unchanged except Subclone (−0.3).
- **Missing jumps at 0.01 in the arms with big clones**: copies Mouse1 78 → 79 → 100, Mouse2 113 → 117 → 141, Subclone 72 → 77 → 80 plus
  contamination 3.6 → 7.6 → 12.6. Mouse3 (largest clone 210 cells) and Initial are flat, and Initial is identical at 0.01 and 0.02.
  ⇒ consistent with (not verified) the floor w_min/n = 2/n: below τ = 2/n, τ has no effect. So τ 0.01 binds only in branches of > 200 cells,
  where 1% means a handful of stray molecules or contaminants.
- **E (λ 0.5)** at τ 0.01 / 0.02 / 0.05: Initial 211 / 211 / 208 · Subclone 58 / 54 / 52 · Mouse1 79 / 70 / 70 · Mouse2 80 / 68 / 66 · Mouse3 62 / 63 / 64.
  τ 0.02 and 0.05 are within 2 of each other in every arm except Subclone (+1.8); 0.01 is worse by 9–14 in Mouse1/2 and Subclone and better by
  1.6 only in Mouse3.
⚠⚠ **The reading rule now outputs τ = 0.01 mechanically, and I do not recommend it.** "Lowest τ in the flat region" admits 0.01 because the
paired bootstrap intervals are wide and right-skewed in the mice (one or two big clones dominate), so 0.01 is "not distinguishable" from the
minimum even where its point estimate is 9–14 worse. With a wider grid the rule chases the grid edge, which is a defect of the rule, not a
property of the data. **Recommendation unchanged: τ = 0.05** (0.02 is equivalent within ±2 per 1,000; 0.05 keeps Subclone's contamination
deletions at half). ⇒ The earlier caveat "0.05 is a ceiling on τ*, not its location" is retired: the optimum lies at 0.02–0.05 in four arms
and below 0.05 by < 2 per 1,000 in Mouse3. Pre-extension results kept in `results/k6e_grid8/`.

### ~~PROPOSAL (2026-11-14): K6-M — "confident membership"~~ — SUPERSEDED same day by "PROPOSAL (2026-11-14, rewritten): K6-M" below
⚠ **Design defect found on rewrite (never run):** the test below is symmetric (min(n_b, n_b′)) and marks BOTH branches of an unrejected pair
non-confident, so the kept dominant branch would be dropped alongside any small untestable sibling. Replaced by a per-branch two-sided
assignment with per-node plug-in co-detection.
**Question.** At nodes where K6 has called at least one conflict (so a copy is known to be present), how many flips are removed and how many
genuine entries lost if a kept branch is reported only when there is positive evidence that it is not a copy of another kept branch?
Large flip reduction at small cost ⇒ add to K6 (this is option b); otherwise the leak is quoted as a residual.

**Math.** At a node with ≥ 1 conflict, after the MES selection, a kept branch b is CONFIDENT iff for every other kept branch b′ at that node the
copy hypothesis is rejected: P(Binomial(min(n_b, n_b′), φ₀) ≤ m_{bb′}) < α, where m = cells holding both, n = branch cells, φ₀ = the co-detection a
weak copy would still show, α = 0.05. Non-confident branches are dropped (their molecules removed, as for any dropped branch). Nodes with no
conflict are untouched (default "untested = exclusive" kept there). With m = 0 this requires min(n) ≥ ln α / ln(1 − φ₀): 5 cells at φ₀ = 0.5,
14 at φ₀ = 0.2. Grid: φ₀ ∈ {0.2, 0.35, 0.5}, at the K6-E setting.

**What could make it wrong.** Defeated: the leak at copy nodes (minor branches of the losing copy are small and rarely co-held ⇒ cannot reject
⇒ dropped). NOT defeated: genuine small subclades of the KEPT copy at the same node are dropped too (row A9 risk) — measured in Test C, where the
kept source's own minor branches are genuine; nodes without a called conflict keep their leak.
**Output.** Same units: Test C — F_C and the kept source's genuine minor-branch cells lost; Test G — M_G; real table — entries made missing,
by level. Figure: the K6-E budget panel with K6-M points added per φ₀. **Reading rule:** adopt the φ₀ minimising E_λ (λ as K6-E) if it lowers E
beyond its interval; else record the leak as a residual and stop. Runs after K6-E (needs its setting).

### PROPOSAL (2026-11-14, rewritten): K6-M — assign each leftover small branch to a copy by which big branch its cells co-hold
**Probe behind it (K6-E output, no new compute; τ 0.05, ties ½, w_min 2, Test C).** Remaining copy flips split by whether K6 called the copy
(dominant pair in conflict, one kept): **49–56% of the remaining flips sit in CALLED units in every arm** — per 1,000 of those units' entries,
after K6: Initial 137 (before 269), Mouse1 19, Mouse3 15, Subclone 8, Mouse2 5. The rest are in uncalled units (weak or missed copies), which
K6-M cannot touch. ⇒ K6-M's ceiling ≈ half the remaining copy flips: per 1,000 unit entries, Initial 81, Mouse1 16, Mouse3 13, Subclone 6, Mouse2 4.

**Question.** At nodes where K6 called a conflict, does dropping kept branches that lack positive evidence of belonging to the kept copy
remove enough flips to be worth the genuine small subclades it also drops? Lower E_λ beyond its interval ⇒ add to K6; else the leak is a
quoted residual.

**Math.** At a node with ≥ 1 called conflict, after the MES selection: W = kept branches that won a called conflict, D = dropped branches,
R = the other kept branches (never in a called conflict — the leak candidates). For b ∈ R with n_b cells (cells holding a kept molecule of b):
x_b = cells of b that also hold a branch in W; y_b = cells of b that also hold a branch in D (exact, from cell sets).
Plug-in co-detection from the called conflict itself: φ_W = share of D's cells that also hold W; φ_D = share of W's cells that also hold D.
ε = stray co-holding rate (molecules not from the cell's own lineage), fixed 0.02 (0.05 as sensitivity).
- H_copy (b is the losing copy's branch): x_b ~ Bin(n_b, φ_W), y_b ~ Bin(n_b, ε).
- H_gen (b is a genuine subclade of the kept copy): x_b ~ Bin(n_b, ε), y_b ~ Bin(n_b, φ_D).
- Λ_b = ln P(x_b, y_b | H_gen) − ln P(x_b, y_b | H_copy) [nats; > 0 favours genuine]. **Keep b iff Λ_b > c**, else drop b with its subtree.
  c ∈ {0, ln 3, ln 10} nats. No evidence (x = y = 0) ⇒ Λ ≈ ln[(1 − φ_D)/(1 − φ_W)] ≈ 0 ⇒ dropped for c > 0 — "no read beats a flipping read".
Assumptions: one copy carries one symbol per cell at site k (sibling branches of a copy exclusive except strays); every cell carries both
copies; two lineages at the node (three-copy nodes treated as kept-vs-dropped). Nodes without a called conflict are untouched.

**What could make it wrong.** Defeated: the leak at called nodes — a losing-copy branch is caught by co-holding cells whoever wins the UMI
contest, with evidence from both sides. NOT defeated: (i) uncalled copies (half the residual); (ii) genuine small subclades with no co-holding
evidence are dropped (n = 1 shows nothing with probability ≈ 1 − φ ≈ 0.5); (iii) at false-conflict nodes (contamination) both clones' small
branches have x ≈ y ≈ ε and are dropped — Test G measures it; (iv) a subclade that silenced the other copy (row A9) carries no co-holding and
looks genuine; (v) φ from small nodes is noisy. **Abandon (not reinterpret):** if, in Test C called units, the assignment is no better than
chance — losing-copy branches with n_b ≥ 3 dropped at a rate ≤ the kept copy's own branches with n_b ≥ 3, at c = 0.

**Output.** `src/45` + `src/48` with K6-M as a post-step (and in `src/43` for the real table), τ 0.05, ties ½, w_min 2. (1) **Assignment check
(Test C, source known):** share of R branches dropped, by true copy (losing / kept) × n_b (1, 2, 3–4, 5–9, ≥ 10), per arm and c.
(2) **Budget:** the K6-E panel with one K6-M point per c, arrowed from K6 at τ 0.05. (3) Table:
```
arm      c [nats]  copy flips /1,000 (K6 → K6-M)  missing /1,000, C (K6 → K6-M)  missing /1,000, G (K6 → K6-M)  ΔE λ0.5 vs K6 [95% CI]  real table: extra missing [% entries]
Initial  ln 3      165 → 110                       70 → 85                        0.7 → 1.0                       −47 [−60, −35]          +0.4
```
**Reading rule.** No-effect = ΔE = 0 (K6 alone). c* = the point-estimate minimum of E at λ 0.5 (λ 0.25 / 1 reported). **Decisive:** ΔE(c*) < 0
with its paired 95% interval below 0 in every arm, and real-table extra missing ≤ 1% of entries (about K6's own deletion). **Marginal:** below 0
beyond the interval in some arms and not above 0 beyond it in any ⇒ adopt (flips are the enemy), stated per arm. Otherwise do not adopt. Not
"lowest c in a flat region" (that rule chased the grid edge in K6-E). Cost: minutes per arm.

### RESULT (2026-11-14): K6-M run as proposed — the copy signature is real but only partly separates; MARGINAL by the rule (adopt at c = 0)
`src/45` (K6-M post-step, `k6m_lambda`), `src/49_k6m_real.py` (real table), `src/50_k6m_figs.py` → `figures/q0_k6m_assign.png`,
`figures/q0_k6m_budget.png`, `results/k6m_summary.json`, `results/k6m_real_<arm>.json`. Base K6 = ties ½, τ 0.05, w_min 2.
**Gate: base K6 on the real table reproduces `src/43` exactly in all five arms** (changed and missing-added % identical to every digit).
ε = 0.05 gives the same answers as ε = 0.02 to within 0.1 per 1,000 everywhere ⇒ ε is not a live choice. Numbers below: ε = 0.02.

**(1) Assignment check (Test C, true copy known; leftover branches at the divergence node of called units).** Share dropped at c = 0, branches
of ≥ 3 cells: losing copy's 43–66% vs the kept copy's own 5–20% (Initial 43 / 20, Subclone 66 / 17, Mouse1 46 / 13, Mouse2 65 / 13,
Mouse3 64 / 5) ⇒ **abandon rule not met in any arm; the signature is real.** But separation is incomplete: 34–57% of losing-copy branches of
≥ 3 cells are kept, and the kept copy's 1-cell branches are dropped 19–49% (Subclone 49%). Raising c drops more of both, roughly in parallel.
Hypotheses, NOT checked: (i) a losing branch's cells whose kept-copy molecule lies on a kept *minor* branch (R, not W) don't count as
co-holding — strongest where site 1 has subclade structure (Initial); (ii) 1-cell branches carry little evidence either way.

**(2) Budget, per 1,000 unit entries, K6 → K6-M at c = 0** (copy flips; copy missing; ΔE at λ 0.5 [paired 95% CI]; real-table extra missing):
- Initial  164.5 → 147.6; 69.8 → 86.1; **−8.9 [−15.4, −5.5]**; +0.23 pts (0.14 → 0.37% of entries)
- Mouse1   29.3 → 25.9; 77.9 → 80.7; **−2.0 [−4.5, −1.4]**; +0.08 pts
- Mouse3   26.4 → 21.7; 70.6 → 77.0; −1.5 [−4.1, +1.6]; +0.04 pts
- Mouse2   7.8 → 6.0; 113.0 → 118.3; +0.9 [−4.6, +1.5]; +0.35 pts
- Subclone 11.5 → 9.0; 72.1 → 82.7; +3.1 [−0.8, +7.8]; **+0.86 pts (1.31 → 2.17%)**
Contamination flips and missing move by ≤ 0.8 per 1,000. K6-M removes 21–43% of the leak ceiling (Initial 17 of ~81, mice 2–5 of 4–16).
At λ 0.25: better beyond its interval in Initial (−13.0), Mouse1 (−2.7), Mouse3 (−3.1); Mouse2 −0.5 and Subclone +0.3 not distinguishable.
Higher c removes more flips at a steeper missing cost; c = ln 3 is the per-arm optimum only in Initial (−10.4).

**Reading rule.** Common c* = 0 (also the per-arm c* in 4 of 5 arms). ΔE(c*) is below 0 beyond its interval in Initial and Mouse1 and
above 0 beyond its interval in none; real-table extra missing ≤ 1 pt everywhere ⇒ **MARGINAL ⇒ adopt at c = 0, stated per arm.**
⚠ **What the verdict hides:** Mouse2 and Subclone have point estimates on the WRONG side (+0.9, +3.1 at λ 0.5), and Subclone pays
+0.86 points of real-table deletion (66% more than K6's own 1.31%) for 2.5 fewer flips per 1,000 synthetic units. The rule allows adoption
there because the intervals include 0, not because it helps. ⇒ Defensible alternatives for Justin: (a) adopt everywhere at c = 0 (the rule;
consistent with λ ≤ 0.25); (b) adopt in Initial, Mouse1, Mouse3 only, where the point estimate helps.
**Effective? Partly.** It does what it was designed to do in Initial (the target), which is where the leak was largest; elsewhere the gain is
1.5–2 per 1,000 or a loss. No recorded number moves: K6's τ 0.05 results stand unchanged as the base.

### DECISION (Justin, 2026-11-14): K6-M dropped for now
Gain judged marginal (clear only in Initial and Mouse1). **Not adopted; the edit-table filter is K6 alone at τ 0.05, ties ½, w_min 2.** The
minor-branch leak is a quoted residual. K6-M may be revisited later; its code stays in `src/45`/`49`/`50` (switchable, base columns untouched).
Next: a figure set telling the whole copies story (prevalence → algorithm with real examples → validation tests → results).

### PROPOSAL (2026-11-15): Copies figure set, ACT I — the problem (second molecules exist, and they cause flips)
Justin 2026-11-14: one figure set telling the copies story, proposed act by act (I problem · II algorithm · III tests · IV results).
Act I = three figures. Fig I-1 is a schematic; I-2 and I-3 read existing pipeline objects (`src/28.build_entries`, K2 ω, K3-D, K4) — no new
statistic, but I-2's breakdown and I-3's example need new extraction (`src/51_act1_prevalence.py`, `src/52_act1_figs.py`).

**Question.** How common are second molecules in Park's tape data, what are they, and does the reported edit table pick them up as flips?
If clone-level copies are a negligible share of entries the copy filter is cosmetic; if they are concentrated and flip in ~4 of 10 cells,
it is needed — the figure set's premise. (K4 already says the latter; Act I shows it plainly.)

**Fig I-1 — where a second molecule comes from (schematic, no data).** One cell × tape: reads → UMIs → distinct structures; the UMI rule
(most UMIs, exact tie → deeper) picks the reported history. Four sources of a second structure, each tagged with what removes or flags it:
PCR by-product (owns almost none of its UMIs, ω < 0.95 — K2), same history read differently (shorter prefix / sequencing variant — prefix
and variant rules), a second cell (doublet, f ≥ 0.3 — K3-D), a second template in the same cell (genomic copy, or a contaminating molecule).

**Fig I-2 — prevalence, per arm (stacked bars, % of entries).** Entry = cell × tape with ≥ 1 clean edited row (d ≥ 1). Each entry gets ONE
class, first that applies, in pipeline order:
- (a) all-entries bar: **one structure** · **extras were PCR by-products only** (ω < 0.95) · **extras were the same history read
  differently** (prefix / variant / unedited rows) · **≥ 2 distinct histories remain** (Y = 1, the input K6 sees).
- (b) the Y = 1 entries only, 100% bar: **doublet cell** (f ≥ 0.3, removed) · **clone too small to judge** (clone × tape with < 20 cells at
  U ≥ 10 — no carrier share) · **clone-wide copy** (the entry's fork is the clone's modal fork with s(10) ≥ 0.5) · **part-clone copy** (modal
  fork, s(10) 0.1–0.5, Q < 0.05) · **leakage pattern** (modal fork, s(10) 0.1–0.5, Q ≥ 0.05) · **sporadic** (not the modal fork, or s(10) < 0.1).
  s(10) = share of the clone's cells with U ≥ 10 that carry the modal fork; Q = share of other clones' cells in the same captures holding the
  fork's branch (both K3-D, unchanged). Counts printed on each segment.
**Fig I-3 — what a copy does to the edit table (one real clone × tape + the five-arm summary).**
- (a) rows = cells of one high-band clone × tape (doublets removed), sorted by copy-B share φ_c; columns: UMIs on copy A, UMIs on copy B, the
  reported copy (UMI rule). Inserts drawn as coloured blocks (no sequences, no barcodes; "clone A").
- (b) the same cells, pairwise shared-prefix length ON THIS TAPE (0–6 sites), ordered by reported copy: the clone splits into two blocks that
  look unrelated from site 1 (δ = 0) — an artefact of which copy won.
- (c) K4 across arms: per high-band pair, flip rate r (share of cells reporting copy B; 0 = none, 0.5 = coin flip) vs r̂ (sampling-only
  expectation), diagonal = pure sampling; arm-coloured. Inset: flipped entries as % of each arm's entries (0.03–0.30%).
- **Example-selection rule (stated before looking):** mouse arms, K4 high band (s(10) ≥ 0.5, Q < 0.05), 30–80 cells (all rows legible),
  δ = 0; rank by |r − 0.5|; show Justin the top 3 as a candidate sheet, he picks.

**What could make it wrong.** (i) Class order decides attribution where classes overlap (e.g. a doublet cell carrying a clone-wide copy is
counted as doublet) — the order is the pipeline's and is printed on the figure. (ii) "Clone too small to judge" will be large (median clone ~8
cells) — it is an honest "unknown", not a copy-free share. (iii) s(10), Q and the bands are K3-D's, chosen from the same data; they describe,
they do not call. (iv) The example is chosen for legibility; (c) carries the generality. Abandon nothing — descriptive; but if I-2's Y = 1
total differs from K3-D's recorded rates by > 0.5 points in any arm, stop (different input) before drawing.

**Output mock (I-2a, one bar per arm; % of entries, counts on segments):**
```
arm       entries    one structure   PCR by-products only   same history, read differently   ≥ 2 distinct histories
Mouse3    161,511        88.0%              6.0%                      4.5%                           1.5%
```
**Reading rule.** I-2: no-effect = the last segment ≈ 0. The figure's message holds if the clone-wide + part-clone copy segments are a
visible share of Y = 1 in every mouse arm (≥ 10%) and doublets dominate Y = 1 in vitro (K3-D: ~¾). I-3: points on the diagonal at r ≈ 0.4
= copies flip by sampling alone; points far below the diagonal = selection is not random (would undercut the premise).

### RESULT (2026-11-15): Copies figure set, ACT I built as proposed
`src/51_act1_prevalence.py` (5 arms, ≤ 6 min, ≤ 20 GB) → `src/52_act1_figs.py` → `figures/act1_fig1_sources.png`, `act1_fig2_prevalence.png`,
`act1_fig3_flipping.png`, `act1_fig3_candidates.png`; `results/act1_prev_<arm>.json`. **Gate PASS in all five arms, exactly:** the ≥ 2-histories
share over entries with a qualifying molecule equals K3-D's recorded Y rate to every digit, and the class agrees with the pipeline's Y in every
entry (0 mismatches). One disclosed definitional choice: the doublet class uses the pipeline's f′ (foreign-fork share ≥ 0.3), the rule that
actually removes cells, rather than K3-D's f.

**I-2a (all entries, % of entries).** One structure 49–69%. PCR by-products only: 42–45% in Mouse1/Mouse3, 20% Mouse2, 17% Subclone, 7% Initial.
Same history read differently: 16% Initial (RNA lag / prefix, as recorded), 6% Subclone, ≤ 1.2% mice. No qualifying molecule 1.5–7%.
**≥ 2 distinct histories: Initial 12.3%, Subclone 9.3%, Mouse1 4.5%, Mouse2 3.4%, Mouse3 3.3%.**
**I-2b (those entries, % of them).** Doublet cell: Initial 76%, Subclone 61%, Mouse1 36%, Mouse2 7%, Mouse3 4%. No clone label: 16–25% in
the mice. Clone too small to judge: 37% Mouse3, 14–17% Mouse1/2, 15% Initial, 0.1% Subclone. **Copies (clone-wide + part-clone): Mouse3
17.5%, Mouse2 13.9%, Mouse1 8.7%, Subclone 2.6%, Initial 1.5%** = 0.58 / 0.47 / 0.39 / 0.24 / 0.18% of ALL entries. Leakage pattern 0–8%
(Mouse2 8.4%); sporadic 6–37%.
**Reading rule:** copies ≥ 10% of the ≥ 2-history entries in every mouse arm — **met in Mouse2 and Mouse3, NOT in Mouse1 (8.7%)**: Mouse1's
doublets take 36% of its multi-history entries; among non-doublet ones copies are 13.6%. In vitro, doublets dominate (76% / 61%; K3-D's ~¾ was
for f, Subclone is lower under f′). Copies are a small share of entries everywhere (0.18–0.58%) — the K4 point: rare in aggregate, concentrated.

**I-3.** Example rule as stated: the top 3 across mouse arms are all Mouse1 (34, 34, 66 cells; r 0.50, 0.50, 0.52). ⚠ Candidates 1–2 have 14
and 10 of 34 cells reported as AMBIGUOUS — neither copy's site-1 symbol, mostly cells holding no molecule of either copy — so they illustrate
less cleanly; candidate 3 (66 cells, 6 ambiguous, r 0.52 vs sampling-only 0.41) is the cleanest. The main figure uses rank 1 provisionally
(the rule); Justin picks. Panel (c) = K4 high band unchanged (190 copies; points scatter around the diagonal).
⚠ Not checked: what the ambiguous cells in candidates 1–2 are (third lineage in the ClonalBC clone, contamination, or reads too short).

### REVISION (Justin, 2026-11-16): Act I figures — presentation only, no number changes
- **Fig I-2 reduced to one panel.** The ≥ 2-histories segment is split into doublet cell (removed) vs everything else (→ K6). The finer breakdown
  (copy / part-clone / leakage / sporadic / too small / no label) is dropped from the figure: those assignments are what the algorithm decides
  (Act II), and showing them first would claim we can make them without it. The numbers stay in `results/act1_prev_<arm>.json`. Doublet vs other,
  % of all entries: Initial 9.3 / 3.0 · Subclone 5.7 / 3.6 · Mouse1 1.6 / 2.9 · Mouse2 0.2 / 3.1 · Mouse3 0.1 / 3.2.
- **Fig I-3 (b) and (c) relabelled:** (b) both axes named (cell i / cell j, grouped by reported copy, group names on the ticks), colourbar
  = inserts shared from site 1 until the histories first differ, A-vs-B block annotated; (c) axes spelled out (observed vs capture-only expected
  share of cells reporting copy B; B = the copy seen in fewer cells), regions above/below the diagonal labelled, legend and inset moved.

### PROPOSAL (2026-11-16): Copies figure set, ACT II — how the algorithm (K6) decides
Fig I-3 with candidate 3 also kept as a separate file (`act1_fig3_flipping_cand3.png`, Justin 2026-11-16). Act II = three figures, all at the adopted
setting (ties ½, τ = 0.05, w_min = 2). `src/53_act2_extract.py` (real nodes, reusing `src/43` load/tree/solver and `src/45` run_batch), `src/54_act2_figs.py`.

**Question.** Can a reader follow, from pictures alone, how K6 turns a clone × tape's molecules into one consistent history — and do real nodes behave
as the toy says? Nothing in the project's conclusions changes; the figures are judged by whether every number they print is the production code's.

**Symbols (house K6 notation).** At one node (clone × tape × shared prefix up to site k − 1), each child BRANCH b = the insert at site k.
n_b = cells holding ≥ 1 kept molecule of b. U_{b,c} = UMIs of cell c on b. For an ordered pair (b → b′):
w = Σ over cells holding b of ([U_{b′,c} > U_{b,c}] + ½[U_{b′,c} = U_{b,c}]) — cells where b′ is at least as strong (ties count ½); p = w / n_b.
Direction is a conflict iff w ≥ w_min = 2 AND p > τ = 0.05; untested if w < 2 (counts as exclusive). A pair conflicts if either direction does.
K6 keeps the mutually exclusive set of branches with the most cells (UMIs break ties), drops the rest with everything below them, and repeats at site k + 1.

**Fig II-1 — the algorithm on a toy clone (schematic, numbers from the code).** A hand-built clone of 8 cells: two copies (site-1 symbols X, Y),
two genuine subclades under X at site 2 (p, q), one stray molecule z in one cell. Panels: (a) the molecules per cell (strips + UMI dots); (b) the
prefix tree with n per branch; (c) counting w and p for X–Y (both directions) and X–z; (d) the conflict graph and the kept set (coverage
written out for each candidate set); (e) site 2 under X (p, q never in the same cell → kept), the final report per cell (z kept as untested, but its
cell still reports X by the UMI rule). **The toy is run through the production `src/43` functions; every printed n, w, p, decision and coverage is
the code's output.** Stop if the code disagrees with the intended story (then the toy, not the code, is redesigned and the discrepancy reported).

**Fig II-2 — gallery of three real nodes.** Each row: left, the branch graph (circles = branches, area ∝ n, label n; a line joins branches that
share ≥ 1 cell, labelled with p in each direction; red = conflict, grey = tested and exclusive, dotted = untested; kept filled, dropped hollow);
right, the cell × branch UMI matrix (rows = cells, shade = UMIs) with each cell's report before and after K6. No barcodes; inserts as colours.
Selection rules, fixed before looking; the top-ranked node is drawn, ranks 2–3 go on a candidate sheet:
1. **A copy:** the site-1 node of the Act I candidate-3 clone × tape (continuity with Fig I-3).
2. **Genuine subclades:** mouse arms, a node of 30–80 cells with no conflict and the most branches of ≥ 5 cells.
3. **A hard case:** Initial, a site-1 node of 20–60 cells with ≥ 1 conflict and the most branches — many small branches, some untestable (the leak).
**Gate:** every drawn decision must equal the production run's selection at the base setting for that node (assert; stop on mismatch).

**Fig II-3 — the decision map.** Every tested direction b → b′ of every co-occurring sibling pair, one panel per arm: x = n_b (log, cells),
y = p; density shading. Boundary p = max(τ, w_min / n_b): below w_min/n (n small) = untested; below τ = exclusive; above both = conflict. Region
counts printed per panel. Gallery pairs and the Act I example marked. **Gate:** per arm, the number of conflicting PAIRS recomputed here equals
`src/43`'s conflicts_all at (½, 0.05, 2), else stop.

**What could make it wrong.** (i) Examples chosen for legibility — fixed rules and a candidate sheet limit cherry-picking, but a single node is never
typical; II-3 carries the generality. (ii) The map shows directions; a decision is per pair (either direction), and which branch is dropped is decided by
coverage in the next step — the map cannot show that, Fig II-1(d) does. (iii) Branch statistics are computed after the molecule rules (ownership,
prefix, variant), so a reader comparing with raw reads will see fewer structures — stated in the caption. (iv) The toy's z illustrates why "untested =
exclusive" is mostly harmless (the UMI rule then decides within the cell) and where it is not (the minor-branch leak, shown in II-2 row 3 and Act IV).

**Output mock (II-3, one panel per arm).**
```
x: n_b, cells holding branch b [log, 1 to 10^4]      y: p, share of those cells where the other branch is at least as strong [0-1]
regions  untested (w < 2): 61%   exclusive (p ≤ 0.05): 9%   conflict: 30%      (placeholder shares of tested directions)
```
**Reading rule.** Descriptive. II-1 succeeds if its printed numbers are the code's (gate); II-2 if each row's drawn decisions match the production
run (gate) and the three cases show conflict → one kept, no conflict → all kept, many branches → largest exclusive set kept; II-3's no-effect reading is
"all pairs untested/exclusive" (nothing filtered); conflicts concentrated at large n and high p = copies, a band at small n near the w_min/n curve =
the decisions w_min controls. Cost: minutes (`src/53` reads the existing tree for 5 nodes; II-3 reads `k6_pairs_<arm>.tsv.gz`).

### RESULT (2026-11-16): Copies figure set, ACT II built as proposed
`src/53_act2_extract.py` (toy + 4 arms, ≤ 5 min, ≤ 13 GB) → `src/54_act2_figs.py` → `figures/act2_fig1_toy.png`, `act2_fig2_gallery.png`,
`act2_fig2_candidates.png`, `act2_fig3_map.png`; `results/act2_toy.json`, `act2_gate_<arm>.json`, `act2_summary.json` (per-cell node detail
`act2_detail_<arm>.json` gitignored). **All gates PASS:** every extracted node's conflict set equals `src/43`'s stored bits; the map's
conflicting pairs equal `src/43`'s conflicts_all exactly in all five arms (15,423 / 7,646 / 1,512 / 726 / 431).
Two bugs of mine, caught before showing: branch labels ran out past Z on Initial's 37-branch node (job failed; fixed, rerun); the toy's X-vs-z line
printed the wrong direction (w = 0 instead of 1; fixed — still untested).
- **II-1 toy:** production code gives X–Y p = 0.31 / 0.58 (conflict), X–z w = 1 (untested although p = 1.00), kept {X, z} = 9 cells vs {Y, z} 7;
  p, q kept; c4 and c6 switch from copy Y to X.
- **II-2 gallery (rank 1 of each rule):** (1) Mouse1 candidate-3 site-1 node, 66 cells, 5 branches, 6 conflicts — K6 keeps {B (53), D (5)} = 58
  cells over {A (53)} alone, because A conflicts with every other branch; A, C, E dropped; cells that held only A become missing. (2) Mouse1 site-5
  node, 68 cells, 7 branches of 7–15 cells, NO cell holds two branches ⇒ nothing tested, all kept (block-diagonal matrix). (3) Initial site-1 node,
  54 cells, 37 branches (22 of them 1–2 cells), 8 conflicts, 5 dropped — including the largest branch (11 cells), which conflicts with several others.
- **II-3 map:** of all tested directions, **88–91% are untested (w < 2)**, 0–3% tested-and-coexist, 6–11% conflict. ⇒ w_min, not τ, governs most
  sibling pairs (consistent with the 2026-11-13 w_min instability); untested directions sit mostly at n ≤ 10.

### PARKED (Justin, 2026-11-16): drop the w_min = 2 floor? — revisit later, no compute now
Prompted by Fig II-3 (88–91% of directions untested) and gallery case 1's branch D. Read from recorded objects only (`act2_detail_Mouse1.json`,
`src/43`'s `floor_only` at ½ / 0.05 / 2); no new statistic.
- **Branch D (Mouse1 case 1, 5 cells).** All 5 cells also hold A; A–D is a TESTED conflict (A ≥ D in 3.5 of D's 5 cells, p = 0.70). Only 2 hold B,
  and they split one each ⇒ B–D w = 1 in both directions (p 0.20 on D's side, 0.02 on B's) ⇒ untested. D survives because A is dropped and D's
  association with A is not carried forward; it then reports in 4 cells. Without the floor: B–D conflicts, kept set {B, E} (55 cells) beats {A} (53);
  D's cells → 2 B, 2 E, 1 missing. E (2 cells, only ever with A and D, never B) survives under ANY floor — so the floor-free rule removes D but
  promotes E, and "drop a small branch sharing a cell with an MES member" would not catch E either.
- ⚠ **The 88–91% counts DIRECTIONS, including w = 0 ones no floor change touches.** Pair level: 74–80% of co-occurring sibling pairs share exactly one
  cell; 65–81% (within the node-size bins `src/43` tabulates) are conflict-free ONLY because of the floor (p > τ with 0 < w < 2) ⇒ removing it adds
  ≥ 3.8–5.4 conflicting pairs per current one (Mouse3 … Subclone; no-change = 1×). For n_b ≤ 20, 1/n_b ≥ τ ⇒ τ becomes inert and K6 reduces to
  "siblings that share a cell cannot coexist".
- **For:** catches small copies like D; matches "no read beats a flipping read" (λ < 1); removes the knob already shown unstable (w_min 2 vs 3);
  may help Initial most (τ 0.05 removes only 35% of its copy flips; its nodes look like gallery case 3).
- **Against:** one shared cell is also the signature of an ambient molecule, UMI / barcode swap, PCR chimera, or a WITHIN-clone doublet (f′ ≥ 0.3
  removes only cross-clone doublets) ⇒ genuine small subclades and their subtrees are dropped for no flip saved; the 53-vs-53 copy choice in case 1
  is decided by debris (D's 5 cells now, E's 2 without the floor); debris that meets only dropped branches (E) is still missed; the targeted version
  of this idea (K6-M's co-holding signal) was marginal (ΔE −8.9 to +3.1 per 1,000).
- ⚠⚠ **CORRECTION to what I told Justin the same day:** I said Test C "plants copies only when the host has ≥ 20 cells and both recoveries ≥ 0.5,
  so it never contains a D-sized copy". **Wrong** — that is the K4-shaped subset used for the realism check. Test C stratifies hosts by node size
  and donors by natural recovery: hosts < 20 cells are 60–68% of transplants, donor recovery < 0.5 is 43–48%, K4-shaped only 9–21%; median
  co-detection 0.17–0.48, 10th percentile 0–0.10. ⇒ Test C as built DOES contain small / weakly co-detected copies and would see the benefit as well
  as Test G the cost. A dedicated small-copy arm is optional, not required. (A D-like minor variant inside a big-copy node is a different shape and
  is represented only incidentally.)
- **When it returns:** add w_min = 1 and "any shared cell" (w ≥ ½) to the K6-E grid at τ 0.05 (`src/43` WMINS + `src/45` + `src/48`), read flips vs
  missing as before. Own proposal.

### PROPOSAL (2026-11-16): Copies figure set, ACT III — how we tested K6 (semi-synthetic truth)
Three figures; every number is read from the existing K6-S / K6-E outputs (`k6s_units_<arm>.tsv.gz`, `k6s_<arm>.json`, `k4_pairs_<arm>.tsv.gz`) or from
a rebuilt unit that must reproduce them. `src/55_act3_extract.py` (picks and rebuilds ≤ 3 units per figure, reusing `src/43` / `src/45` unchanged),
`src/56_act3_figs.py`. Setting throughout: ties ½, τ 0.05, w_min 2.

**Question.** Can a reader see how the two tests manufacture a known answer, believe the planted copies look like real ones, and know exactly what
"flipped" and "missing" count before Act IV quotes them? Nothing in the conclusions changes; the figures are judged by their gates.

**Symbols (as in K6-S / K6-E).** Test C: clone C, host tape z, donor tape z′ (a different integration of the same cells); the transplant relabels C's
z′ molecules as z. Co-detection φ = cells holding both sources / cells holding either (no unit). UMI share = donor UMIs / all UMIs over co-detected
cells (K4's φ̂). Flip rate r = cells whose top molecule comes from the source present in FEWER cells / all cells (0 = none, 0.5 = coin flip).
K4-shaped = host ≥ 20 cells and both recoveries ≥ 0.5. Test G: unrelated clones A, B pooled on tape z using only cells from captures holding both;
agreement a = share of commonly captured tapes (≥ 10, z excluded) on which their site-1 consensus is identical (chance ≈ q = 0.017; guard a ≤ 0.10).
Each clone's symbol = its dominant sequence from its own cells, fixed before pooling. False conflict = K6 calls a conflict on (A's symbol, B's symbol).
Scoring per unit, per 1,000 unit entries (cell × tape with a report before filtering): C flip = report from the copy winning fewer cells (majority
recomputed in the state scored; `fl0` / `fl1`); C missing = report before, none after, whole unit (`mc_all`); G flip = a cell reporting the OTHER
clone's symbol (`fg0` / `fg1`); G missing = genuine entries lost where the cross pair was called a conflict (`lostc`).

**Fig III-1 — Test C, planting a known copy.** (a) Cartoon: clone C's cells, tapes z and z′ side by side; z′'s molecules relabelled into z ⇒ one node,
two sources, source known per molecule. Labels say what is real (prefix, subclades, UMIs, per-cell capture) and what is not (z′ has its own TargetBC,
so its expression is not co-regulated like a same-TargetBC copy). (b) One real transplant as a gallery matrix (cells × branches at the divergence node,
branches coloured by TRUE source, report before / after). Rule: mice, K4-shaped, 30–80 cells, caught at base, rank by |r − that arm's K4 median r|
(most typical first); ranks 2–3 on a candidate sheet. (c) Realism: per arm, real K4 high-band copies vs K4-shaped transplants, UMI share and r side by
side, abandon windows shaded (0.3–0.7, 0.25–0.55). (d) Coverage: distribution of φ over ALL transplants per arm, K4 copies' φ range marked —
shows the test runs down into weak copies (median 0.17–0.48) where K4 has no reference.

**Fig III-2 — Test G, unrelated clones with their real contamination.** (a) Cartoon: two clones sharing captures; ambient molecules and doublet
remnants carry B's molecules into A's cells; pool on z; dominant symbols fixed per clone first; a false conflict and a blind-spot cell drawn. (b) The
relatedness guard: per arm, distribution of a over guarded pairs, chance q and the 0.10 guard marked (only guarded pairs were stored — said in the
caption). (c) Two real units as matrices, cells grouped by TRUE clone: row 1 = mice, 30–80 cells, ≥ 1 cell holding both clones' symbols, no false
conflict, rank by the number of such cells; row 2 = Subclone, a false conflict at base (the failure Act IV reports), smallest unit; cells capped at
every cross-holding cell + 30 random per clone if larger (stated).

**Fig III-3 — how we score.** The III-1b and III-2c row-1 units again, one strip of cells each, every cell marked correct / flipped / missing
before and after K6, with the tallies per 1,000 unit entries and the definitions above printed beside them.

**Gates (stop and report on any failure).** Each rebuilt unit reproduces its `k6s_units` row exactly (φ, UMI share, r, `fl0`, `fl1`, `mc_all`,
`fg0`, `fg1`, `lostc` at base); III-1c medians equal `k6s_<arm>.json`'s recorded realism medians.

**What could make it wrong.** (i) Examples are chosen for legibility; fixed rules + candidate sheets limit cherry-picking; III-1c/d and III-2b carry the
generality. (ii) Realism is checkable only on K4-shaped transplants (9–21% of them); the weak-copy majority has no real reference. (iii) Test G's
traffic is between unrelated clones; within-clone (homotypic doublet) traffic may be heavier ⇒ its false-conflict rate is a lower bound for genuine
subclades — written on III-2a. (iv) III-3 must not suggest flips are counted on the real tables; they are counted only where truth is known — caption.

**Output mock (III-1c, one panel per statistic).**
```
x: arm (Initial, Subclone, Mouse1, Mouse2, Mouse3); two boxes per arm: real K4 copies | planted (K4-shaped)
y (left): UMI share of copy B over co-detected cells [0-1], window 0.3-0.7 shaded    y (right): flip rate r [0-1], window 0.25-0.55
n under boxes:  real 24 | planted 418   (placeholders)
```
**Reading rule.** Descriptive. III-1c: planted and real boxes overlap inside the windows (already PASS by the K6-S rule — the figure shows it, it does
not re-test it); a planted median outside a window would contradict the recorded PASS ⇒ stop. III-2b: all mass ≤ 0.10, concentrated near q. III-3:
tallies equal the table (gate). Cost: minutes, `-p cpu`.

### RESULT (2026-11-16): Copies figure set, ACT III built as proposed (one disclosed definitional change; two ⚠ findings from the examples)
`src/55_act3_extract.py` (5 arms, 0.5–3.3 min, `-p cpu`) → `src/56_act3_figs.py` → `figures/act3_fig1_testC.png`, `act3_fig2_testG.png`,
`act3_fig3_scoring.png`, `act3_fig_candidates.png`; `results/act3_gate_<arm>.json`, `act3_summary.json` (per-cell detail `act3_detail_<arm>.json`
gitignored). **All gates PASS:** every K4-shaped transplant rebuilt from `k6s_units` reproduces its co-detection, donor UMI share and r exactly
(342 / 181 / 377 / 400 / 418), and every drawn unit reproduces its recorded K6-E counts exactly (C: e0, fl0, fl1, mc_all; G: L, e0, fg0, fg1, lostc,
conf); recomputed realism medians equal `k6s_<arm>.json`. One bug of mine caught on first render: the G examples are tagged G1/G2 and the drawing code
tested for "G" (clone strip missing) — fixed before showing.
- ⚠ **Disclosed change (definitional, found while building):** K4's φ̂ is the UMI share of the copy present in FEWER cells; Test C's recorded UMI
  share is the DONOR's (arbitrary). III-1c plots the planted share re-oriented to the minority source so the two are defined alike; the recorded
  donor share is the gate. No recorded number changes.
- **III-1c realism (medians, planted vs real K4 high band; minority UMI share | flip rate r):** Initial 0.39 vs 0.51 | 0.33 vs 0.45 · Subclone
  0.45 vs 0.45 | 0.39 vs 0.37 · Mouse1 0.44 vs 0.48 | 0.35 vs 0.43 · Mouse2 0.44 vs 0.49 | 0.36 vs 0.41 · Mouse3 0.44 vs 0.50 | 0.34 vs 0.36. All
  inside the windows (as recorded); planted copies are slightly LESS balanced and flip slightly less than real ones — 4–6 points of share in the mice,
  12 in Initial. ⇒ Initial's planted copies are the least realistic (weaker minority copy than its real copies); worth stating beside Initial's Test C
  numbers in Act IV.
- **III-1d coverage:** co-detection of ALL transplants, median 0.17 (Subclone) – 0.48 (Mouse3), 10th percentile 0.00–0.10; real K4 copies
  (cells holding both / all cells) median 0.58–0.67. The test runs well below anything the real reference covers.
- **III-2b guard:** median site-1 agreement per pair 0.016–0.018 in Initial and the mice (chance q ≈ 0.017), **0.025 in Subclone** (53 pairs with
  units; 56 guarded pairs recorded in K6-S — 3 produced no evaluable tape).
- **Examples (rules as fixed):** III-1b Mouse1, 30 cells, co-detection 0.83 — conflict called (p 0.53 / 0.28), planted copy kept; flips 13 → 4
  of 30 entries (433 → 133 per 1,000), 1 missing. ⇒ the 4 remaining flips are host-source minor branches of 1–2 cells (D–G), untested and kept: the
  minor-branch leak, visible in one picture. III-2c1 Mouse3 (A 20 + B 13 cells) and III-2c2 Subclone (A 32 + B 143) — see the two ⚠ below.
- ⚠ **The III-2c1 rule pick is a muddled illustration.** "Most cells holding both clones' symbols" selected a unit where BOTH clones carry their
  own within-clone structure on this tape: clone A has two co-occurring site-1 branches (16 and 14 cells, conflict 0.66 / 0.18 — a within-clone
  copy), and clone B's symbol co-occurs with three other B branches. Cross-clone traffic is only 3 A cells holding B's symbol (3, 4, 26 UMIs).
  K6 resolves the within-clone copies (A's dominant symbol dropped, 5 cells made missing) and leaves the 2 contamination flips untouched (untested).
  Correct by Test G's criterion (no false conflict) but not the intended picture. Candidate rank 2 (Mouse2, A 2 + B 41 cells: one stray B molecule
  in A's cells, nothing called) is the clean version → Justin's call.
- ⚠⚠ **The Subclone false conflict does not look like ambient contamination.** 18 of clone B's 143 cells hold clone A's symbol at 2–30 UMIs, and in
  8 of the 11 cells holding both it is AT LEAST AS STRONG as B's own — ambient strays should be weak. Candidates (untested): undetected cross-clone
  doublets, or a site-1 insert genuinely shared by a B subclade (residual relatedness — this pair's agreement is 0.07, near the guard, and Subclone's
  median agreement 0.025 is above chance). The conflict deletes 15 of A's 32 reports while B's flips fall 18 → 3. **Affects the K6-S interpretation**
  ("real between-clone traffic is enough to call false conflicts ⇒ Subclone's suspects are leakage-driven"), **not any recorded number.** One unit
  is not a measurement; quantifying it (UMI strength of cross-held symbols across Subclone's false-conflict units; agreement vs FC) is a proposal.
- Minor (labels only): in `src/55` a G cell that is both "lost" and vanished is labelled "missing" in the per-cell JSON; counts and gates use separate
  arrays and no drawn figure depends on it.

### REVISION (Justin, 2026-11-16): Act III — tests renamed, a Copy Test example with no residual flips, Contamination Test report colouring fixed
- **Renamed on the figures:** Test C → **Copy Test**, Test G → **Contamination Test** (code, file names and earlier notes keep C / G).
- **Copy Test example (III-1b) — new rule C0 = rule C restricted to units with no flips left after K6 (recorded fl1 = 0).** `src/55` rerun on the
  mice (gates PASS exactly again). Pick: **Mouse3, 55 cells, host on 48, co-detection 0.64, planted UMI share 0.49, r 0.36** — the two copies'
  dominant branches (47 host / 42 planted cells) conflict at p 0.29 / 0.49, the host copy is kept, and flips go **20 → 0 of 55 entries (364 → 0
  per 1,000) at 7 cells made missing** (cells holding only the planted copy). C0 candidates exist in all three mouse arms (9 extracted, all fl1 = 0).
  The original rule's pick (Mouse1, flips 13 → 4, the minor-branch leak) moves to the candidate sheet. III-3 now scores the C0 unit.
- ⚠ **Display bug of mine (no number changes): the Contamination Test before / after columns were coloured by "passes through the clone's dominant
  symbol".** In the Mouse3 unit clone A carries its own second site-1 branch (A, 16 cells) beside its dominant symbol B* (14 cells; conflict
  0.66 / 0.18 — a within-clone copy). K6 keeps A and drops B*, so every A cell ends up reporting branch A — which, not being A's dominant symbol,
  was painted grey, so the "after" column showed no green and looked like a failure. Recoloured by the clone that OWNS the reported branch (majority
  of its molecules): after K6, 15 A cells report green, 2 report B's symbol (the contamination flips, untested and untouched), 3 are missing (held
  only the dropped B* / E branches); B's cells report purple, 2 missing. No conflict between A's and B's branches — correct, as Justin read it.
- ⚠ **Consequence for one recorded statistic:** K6-S's "genuine dominant dropped for any reason" (0.9–1.2%, Mouse3 smoke test) counts exactly this
  case — a clone's dominant symbol dropped because K6 resolved a copy WITHIN that clone — as harm. It is therefore an upper bound on harm to genuine
  lineages. It never entered a decision (FC, lostc and the K6-E counts do not include it).

### PROPOSAL (2026-11-16): Copies figure set, ACT IV — what K6 buys, what it costs, what is left
Three figures at the adopted setting (ties ½, τ 0.05, w_min 2). Every number is READ from recorded outputs (`k6e_summary.json`, `k6_<arm>.json`,
`k6s_units_<arm>.tsv.gz`, `k6s_<arm>.json`) except IV-2a, which needs one small extraction. `src/57_act4_extract.py` (IV-2a only), `src/58_act4_figs.py`.

**Question.** Does the story's bottom line hold in one view — K6 removes most copy flips for a small number of missing entries, leaves
contamination flips alone, and what remains is identifiable — and is it honest about where it does not (Initial, Subclone)? Nothing in the
conclusions changes; the figures are judged by their gates.

**Symbols (as recorded).** All synthetic rates are per 1,000 unit entries (entry = cell × tape with a report before filtering), summed over units.
Copy flip = report from the copy reported in fewer cells, majority recomputed in the state scored (Copy Test); contamination flip = a cell reporting
the other clone's dominant history (Contamination Test); missing = a report before, none after; false-conflict deletion = genuine entries lost where
K6 called the A–B pair (`lostc`). Real tables: changed = entries whose reported molecule changed; made missing = entries with no report after;
both as % of ALL entries of the arm. "Called" Copy Test unit = the two dominant branches in conflict and exactly one kept.

**Fig IV-1 — choosing τ: the error budget (K6-E, simplified).** One panel per arm: x = missing per 1,000, y = flipped per 1,000; the Copy Test
curve over τ 0.01–0.50 (points labelled at 0.01 / 0.05 / 0.20 / 0.50), the "before filtering" star (missing 0), τ 0.05 ringed with its bootstrap
interval, one iso-cost line E = flipped + 0.5·missing through it. Contamination drawn as a second, short curve (it barely moves). Panel subtitle =
copy flips before → after at τ 0.05 and the share removed (recorded: 86–97% mice / Subclone, 35% Initial).

**Fig IV-2 — on the real tables.** (a) The Act I / Act II example (Mouse1 clone × tape, gallery case 1) after K6: left, the Fig I-3b heat map
(pairwise inserts shared from site 1, cells grouped by reported copy) BEFORE; right, the same cells AFTER, regrouped — the two "unrelated" blocks
should become one clone (A-only cells shown as missing rows). Needs the full reported history per cell after K6 (`src/57`: rebuild that clone ×
tape with `src/43` / `src/45` unchanged). (b) Per arm, two bars, % of all entries: reported history changed / made missing (recorded at τ 0.05:
Initial 0.67 / 0.14, Subclone 1.19 / 1.31, Mouse1 0.97 / 0.35, Mouse2 1.00 / 0.64, Mouse3 1.02 / 0.28), split by clone × tape size (< 20, ≥ 20
cells); the K4 copies caught printed above each arm (82/82, 12/12, 62/62, 19/19, 15/15).

**Fig IV-3 — what is left.** (a) Remaining flips after K6 per 1,000 synthetic entries, one stacked bar per arm: copy flips in CALLED units (the
leak through small untested branches) · copy flips in uncalled units (copy too weak to call) · contamination flips (untouched by τ). (b) Copy
Test catch rate vs co-detection (bins < 0.1, 0.1–0.2, 0.2–0.3, 0.3–0.5, ≥ 0.5), one line per arm, with the number of units per bin — the
sensitivity floor. (c) The cost side: missing per 1,000 by source (Copy Test cells left without a report; Contamination Test false-conflict
deletions), one bar per arm — Subclone's deletions stand out. Caveat box on the figure: Initial's planted copies are less balanced than its real
ones (III-1c); Subclone's false conflicts may not be ambient leakage (III-2c2, ⚠ untested); the w_min floor question is parked.
"Caught" in (b) = outcome scoring (fewer than 2 cells still hold both sources after K6, `co_` column), not the dominant-symbol score (wrong for
Initial's shape, K6-S result).

**Gates (stop on failure).** IV-1 curves equal `k6e_summary.json` (half | wmin2) exactly; IV-2b equals `k6_<arm>.json` at (½, 0.05, 2); IV-3a's
three segments sum to the recorded copy-after + contamination-after flips per arm, and its called share reproduces the recorded 49–56%;
IV-2a: K6's decisions at the site-1 node equal Act II gallery case 1, and the BEFORE heat map's grouping equals Act I's reported-copy grouping
for the cells both contain (Act I used Park's Step5 winner, ours the UMI rule — any disagreement is printed, not hidden).

**What could make it wrong.** (i) Synthetic rates are conditional on a copy / contaminant being present; they are not edit-table prevalences —
IV-2b is the only real-table panel, and the two must not be read on one scale (separate figures, stated). (ii) The before/after heat map is one
clone × tape, chosen in Act I; IV-2b and IV-1 carry generality. (iii) IV-3a's "too weak" segment includes copies untested at w_min 2 (the parked
question) — labelled as such. (iv) Equal weighting of the two tests in E (as in K6-E) — shown separately so no weighting is hidden.

**Output mock (IV-3a; per 1,000 synthetic unit entries, placeholders).**
```
arm       copy, called (leak)   copy, not called (weak)   contamination   total remaining   [before filtering: copy | contamination]
Mouse3          13                     13                      3                29                    224 | 3
```
**Reading rule.** Descriptive. IV-1: the star → ring distance is what K6 buys; a ring left of / below the iso-cost line through the star = net gain
at λ 0.5. IV-2a: one block after = the copy no longer splits the clone. IV-2b: missing ≤ ~1% of entries reads "cheap"; Subclone (1.31%) is the
exception and gets its caveat. IV-3a: the leak segment is what K6-M targeted (dropped); the weak segment is the w_min / evidence floor;
contamination is outside K6's reach. Cost: `src/57` minutes on Mouse1 (`-p cpu`), `src/58` seconds.

### RESULT (2026-11-16): Copies figure set, ACT IV built — IV-1, IV-2 and IV-3a/c as proposed; ⚠ IV-3b STOPPED (design error), re-proposed
`src/57_act4_extract.py` (Mouse1, 1 min) → `src/58_act4_figs.py` → `figures/act4_fig1_budget.png`, `act4_fig2_real.png`, `act4_fig3_residuals.png`;
`results/act4_gate.json`, `act4_summary.json` (per-cell histories as integer codes, `act4_detail_Mouse1.json`, gitignored). **Gates PASS:** the site-1
node of the example equals Act II gallery case 1 exactly (5 branches: n, UMIs, kept); IV-3a's segments and both missing counts equal `k6e_summary`
(half | wmin2, τ 0.05) exactly in every arm; IV-1 and IV-2b are read directly from the recorded JSONs.
- **IV-1 (per 1,000 synthetic unit entries, τ 0.05):** copy flips Initial 252 → 164 (35% removed, 70 missing) · Subclone 149 → 11 (92%, 72) · Mouse1
  209 → 29 (86%, 78) · Mouse2 244 → 8 (97%, 113) · Mouse3 224 → 26 (88%, 71). Contamination flips 8.0 → 8.1 / 4.2 → 2.6 / 1.2 → 1.2 / 1.9 → 1.9 /
  2.6 → 2.2 (missing 0.2–3.6). Recorded numbers, now in one panel each.
- **IV-2a (Mouse1 example, 66 cells):** before, 33 cells report copy A and 28 copy B, and the two groups share 0 inserts (look unrelated); after, 52
  report copy B and form one block, 10 have no report (held only dropped branches), and **4 report branch D** — the 5-cell branch Justin flagged in the
  w_min discussion — which still looks unrelated (differs at site 1). Before-grouping vs Act I (Park's Step5 winner): ours 33 / 28 / 5 other, Act I
  29 / 31 / 6 ambiguous (Act I's A/B labels may be swapped: both copies hold 53 cells) — small disagreement, printed, not hidden.
- **IV-2b (real tables, % of ALL entries, τ 0.05):** changed / missing Initial 0.67 / 0.14 · Subclone 1.19 / 1.31 · Mouse1 0.97 / 0.35 · Mouse2
  1.00 / 0.64 · Mouse3 1.02 / 0.28; higher within clone × tapes of ≥ 20 cells in every arm; every known K4 copy caught (82/82, 12/12, 62/62, 19/19, 15/15).
- **IV-3a (flips left, per 1,000):** copy-called leak / copy-not-called / contamination: Initial 81 / 84 / 8 · Subclone 6 / 5 / 2.6 · Mouse1 16 / 13 /
  1.2 · Mouse2 4 / 4 / 1.9 · Mouse3 13 / 13 / 2.2. Called share 49–56% (reproduces the recorded probe). **IV-3c:** missing by source — Copy Test 70–113,
  contamination false-conflict deletions 0.2–0.7 except Subclone 3.6.
- ⚠⚠ **IV-3b STOPPED — my design error, caught on the first read of the output.** The proposed "caught" (fewer than 2 cells still hold both copies
  after K6) is satisfied BEFORE K6 in 24–76% of units in the lowest co-detection bin (< 0.1) — so the left end of the curve credited K6 with copies it
  never touched — and is too strict at high co-detection (small branches of both sources survive in ≥ 2 cells: Initial 0.31 at ≥ 0.5). This is the
  same defect that stopped K6-T ("< 2 co-held cells does not scale with unit size"); I should have caught it in the proposal. Panel drawn blank,
  marked WITHHELD; no number from it is quoted.
- **RE-PROPOSAL (IV-3b), needs go:** plot the SHARE OF COPY FLIPS REMOVED by K6 within each co-detection bin, 1 − Σ fl1 / Σ fl0 over the Copy Test
  units in the bin (fl0 / fl1 = K6-E flips before / after; Justin's flip definition), one line per arm, with Σ fl0 and the unit count printed per
  bin. No-effect = 0, everything removed = 1. It needs no "caught" threshold, is in the same units as IV-1, and its bins sum (flip-weighted) to IV-1's
  "% removed". Could make it wrong: at low co-detection most flips are single-copy cells reporting the minority copy, which K6 can only fix by
  dropping that copy (turning them missing) — so pair it with missing added per bin (Σ mc_all / Σ ents) on a second axis or panel.

### RESULT (2026-11-16): ACT IV revisions (Justin) — IV-3b built as re-proposed; IV-1 simplified
- **IV-1** (Justin: the main figure to highlight): bootstrap whiskers and the equal-cost line removed; star, curve and τ 0.05 ring kept. No number changes.
- **IV-3b built (approved):** share of copy flips removed by K6 within each co-detection bin (1 − Σ fl1 / Σ fl0) and missing added per 1,000 entries
  in the bin. **Gate PASS:** flip-weighted over bins, the share removed equals IV-1's in every arm. Share removed, co-detection < 0.1 → ≥ 0.5:
  Initial 0.02 / 0.09 / 0.24 / 0.31 / **0.39** · Subclone 0.46 / 0.79 / 0.96 / 0.85 / 0.98 · Mouse1 0.30 / 0.69 / 0.79 / 0.85 / 0.91 · Mouse2
  0.74 / 0.88 / 0.97 / 0.96 / 0.98 · Mouse3 0.35 / 0.64 / 0.74 / 0.91 / 0.93. Missing added rises with co-detection in every arm (9–21 → 86–139 per
  1,000): the more often both copies are seen together, the more K6 removes and the more single-copy cells of the dropped copy go missing.
  Most flips sit at high co-detection (Initial 7,629 of 10,709 flips before filtering are in the ≥ 0.5 bin).
- ⭐ **What it says about Initial:** its shortfall is NOT a weak-copy problem — at co-detection ≥ 0.5, where every other arm removes 91–98% of copy
  flips, Initial removes 39%. Consistent with (not tested here) the recorded K6-S explanation: day-10 tapes are often still unedited at the clone
  founder, so each copy splits into many small site-1 branches (Initial's dominant branches cover only ~60% host / ~36% donor of host cells; gallery
  case 3: 37 branches, 22 of 1–2 cells), most pairs stay untested under w_min 2, and both the leak (81 per 1,000) and the "not called" (84) segments
  are large. ⇒ Initial is where the parked w_min question would matter most.

### PROPOSAL (2026-11-16): K6-F — is Initial's shortfall caused by copies that are split across subclades at site 1?
Prompted by Act IV (Initial removes 39% of copy flips even at co-detection ≥ 0.5; the other arms 91–98%). Hypothesis (reasoning only, untested):
day-10 Initial clones descend from day-3 founders whose tapes were often still empty (≈ e^−1.21 ≈ 30% at Park's E(3) = 1.21 edits/tape, rough), so
a copy's site 1 was written separately in each subclade; mouse clones pass a second bottleneck at injection (day ≈ 10, E ≈ 3.0, ≈ 5% empty), so
their copies are clone-wide. Fragmented copies defeat K6's cell-level rule by a cross-subclade PATCHWORK (copy 1 kept in one subclade, copy 2 in
another; no cell holds both) and by fragments too small to test (w < 2). `src/59_k6f.py <arm>` (reads `src/43` load / tree and `src/45` run_batch
unchanged; re-runs only the Copy Test units already listed in `k6s_units`), `src/60_k6f_fig.py`.

**Question.** Is site-1 fragmentation much more common in Initial than in the mice, and does it account for Initial's poor copy-flip removal?
Yes ⇒ the remedy is a copy-level rule, not a setting (Initial's Copy Test numbers get this explanation in Act IV, and K6-M / the parked w_min question
are re-scoped to Initial); no ⇒ the explanation is dropped and Initial's shortfall stays unexplained.

**Math.** Data: `src/43` kept molecules (molecule rule, prefix rule, variant collapse, doublets removed, labelled clones).
- Clone C, tape z: n_Cz = cells of C holding ≥ 1 kept edited molecule on z (cells). For a site-1 insert a, its clone share
  π_Cz(a) = (cells of C holding a kept molecule on z whose site 1 is a) / n_Cz (0–1; a clone-wide copy has π ≈ its recovery, typically 0.6–0.9).
- a_c = site-1 insert of cell c's reported history (UMI rule). **Fragmentation f_Cz** = share of C × z's cells with π_Cz(a_c) < θ, θ = 0.5
  (0 = every cell reports a site-1 insert held by most of the clone; 1 = none does). **Arm-level F** = cell-weighted mean of f_Cz over C × z
  with n_Cz ≥ 20, reported within clone × tape size strata (20–49, 50–99, ≥ 100 cells) because Initial's clones are small (largest 127 cells).
- **F1 (prevalence):** F per arm and stratum. Null (fragmentation not specific to Initial): F_Initial / F_mouse ≈ 1 in matched strata.
- **F2 (consequence):** Copy Test units split by fragmentation of the two ORIGINAL tapes in the clone, f_host = f_Cz and f_donor = f_Cz′
  (classes: both < 0.2 "clone-wide" · one ≥ 0.2 · both ≥ 0.2). Per class and arm: share of copy flips removed, 1 − Σ fl1 / Σ fl0 (recorded K6-E
  columns, τ 0.05), and missing added per 1,000 entries. Null: removal does not depend on class.
- **F2b (which failure):** re-run K6 on the Copy Test units and attribute each remaining flipped cell (reports the minority source after K6):
  **coin-flip cell** = it still holds a surviving molecule of the majority source too (untested co-occurrence, failure 2); **wrong-copy cell** =
  its surviving molecules are all minority-source (patchwork or an un-dropped copy, failure 1). The two counts sum to fl1 per unit (gate).

**What could make it wrong.** Defeated: dropout makes a clone-wide copy look non-clone-wide (π < θ), but in-vitro recovery is HIGHER than in vivo
(edit table holds 84–90% vs 14–38% of called cells), so dropout inflates the MICE's F — against the hypothesis; Copy Test units have known truth, so
F2 needs no assumption about which branch is a copy. NOT defeated: (i) F1 measures the consequence, not the cause — low mouse F fits a second
bottleneck at engraftment but also in-vivo selection of one dominant subclade; (ii) θ = 0.5 and the 0.2 class cut are choices — F is also shown
as a curve over θ ∈ {0.3, 0.5, 0.7}; (iii) Subclone's timeline (when colonies were picked) is unchecked, so it is reported, not used as a control.
**Abandon (do not reinterpret):** F_Initial ≤ 1.5 × F_mouse in every shared stratum (fragmentation not specific to Initial), OR Initial's clone-wide
class removes < 0.6 of copy flips (fragmentation present but not the cause). F2b: gate fails ⇒ stop.

**Output.**
```
F1  arm        C×z (n ≥ 20)   F, 20-49 cells   F, 50-99   F, ≥ 100   [F at θ 0.3 / 0.7, all strata]
    Initial        1,830          0.27            0.24        0.22         0.18 / 0.35
    Mouse1           410          0.06            0.05        0.05         0.03 / 0.10        (placeholders)
F2  arm      class (host / donor)    units   copy flips before   share removed   missing added /1,000
    Initial  clone-wide / clone-wide   310         2,100              0.88              80
    Initial  fragmented (either)      1,430        8,600              0.25              65
F2b arm      flips left /1,000   coin-flip cells   wrong-copy cells
    Initial        164                 70                94
```
Figure: (a) F against θ, one line per arm; (b) share of copy flips removed by class, bars per arm with unit counts; (c) F2b stacked bars.
**Reading rule.** F1: no-effect = ratio 1; **decisive** if F_Initial ≥ 3 × F_mouse in every shared stratum, **marginal** 1.5–3×. F2: no-effect = equal
removal across classes; **decisive** if Initial's clone-wide class removes within 0.1 of the mice's (≈ 0.9) and its fragmented classes carry ≥ 70% of
Initial's remaining copy flips; **marginal** if clone-wide removal is 0.6–0.8. F2b says which remedy fits: mostly wrong-copy cells ⇒ a copy-level
assignment rule (K6-M's idea); mostly coin-flip cells ⇒ the w_min floor. Cost: F1 reads `src/43` load + tree (≤ 7 min, ≤ 14 GB per arm); F2b re-runs
≤ 2,000 small units per arm (minutes); `-p cpu`.

### RESULT (2026-11-16): K6-F — site-1 fragmentation is 4–7× more common in Initial (DECISIVE); it accounts for 95% of Initial's remaining copy flips, but Initial's clone-wide units still fall short (MARGINAL by the rule); remaining flips are mostly wrong-copy cells in every arm
Run as proposed: `src/59_k6f.py` × 5 arms (`-p cpu`, ≤ 7 min each) → `src/60_k6f_fig.py` → `figures/q0_k6f_fragmentation.png`, `results/k6f_<arm>.json`,
`k6f_summary.json` (per-unit table gitignored). **Gate PASS in all five arms:** every Copy Test unit re-run reproduces its recorded fl0 and fl1
exactly, and coin-flip + wrong-copy cells sum to fl1 in every unit.
- **F1 (F = share of cells whose reported site-1 insert is held by < half the clone; clone × tapes ≥ 20 cells; θ 0.5):** Initial **0.57**
  (20–49 cells 0.55 · 50–99 0.70 · ≥ 100 0.71, one clone × tape only) vs Mouse1 0.12 (0.14 / 0.10 / 0.13) · Mouse2 0.04 (0.10 / 0.14 / 0.03) ·
  Mouse3 0.09 (0.08 / 0.11 / 0.08) · Subclone 0.11 (0.48 / 0.38 / 0.11; its small clone × tapes are poorly recovered tapes of large clones).
  Ratio Initial / mouse in matched strata **4.0–6.7× at 20–49 and 4.9–6.8× at 50–99** (≥ 100 has a single Initial clone × tape) ⇒ **decisive by the
  rule (≥ 3× in every shared stratum).** Holds over θ: Initial 0.41 / 0.71 at θ 0.3 / 0.7, mice 0.03–0.16. 72% of Initial's clone × tapes (≥ 20 cells)
  have f ≥ 0.2, against 22% in Mouse1.
- ⚠ **F is about twice my rough prediction (≈ 0.3 from e^−1.21).** Two readings, neither tested: founder tapes emptier than E(3) = 1.21 implies
  (Λ_pre is recorded as uncertain on [0, 1.21] — "~8,000 cells vs ~8,000 clones"), or F counts more than founder emptiness (a subclade larger than half
  the clone counts as clone-wide, so F is not P(empty); ClonalBC groups could also merge lineages). **F is not an estimator of Λ_pre**, but it is a
  candidate handle on it — bears on the engine's Λ_pre prior, own proposal if wanted.
- **F2 (share of copy flips removed by K6, τ 0.05, by the fragmentation of the clone's two original tapes; units in brackets):**
  Initial clone-wide **0.70** (404) · one fragmented 0.42 (659) · both 0.27 (675). Mice / Subclone clone-wide 0.92–0.98, one fragmented 0.77–0.90,
  both 0.40–0.53. **Fragmented classes carry 95% of Initial's remaining copy flips** (✓ ≥ 70%), and 1,334 of its 1,738 units are fragmented.
  **But Initial's clone-wide class removes 0.70, not within 0.1 of the mice (0.92–0.98) ⇒ MARGINAL by the rule (0.6–0.8), not abandoned.**
  Pre-declared sensitivity, hosts ≥ 20 cells: Initial clone-wide **0.91** (55 units) — within 0.1 of the mice (0.94–0.99). ⇒ the shortfall in the
  all-units clone-wide class sits in small hosts, where f is too coarse to detect fragmentation (n_Cz < 5 cannot fall below θ 0.5 except at 3
  cells), so some fragmented copies are classed clone-wide. Plausible, not shown; quote the main (marginal) result, the sensitivity beside it.
- ⭐ **Fragmentation hurts K6 in every arm, not only Initial:** both-fragmented units lose ~half their removal everywhere (0.40–0.53 vs 0.92–0.98).
  Initial is special because fragmentation is 4–7× more common there, not because K6 behaves differently on it.
- **F2b (remaining copy flips per 1,000 unit entries, coin-flip / wrong-copy cells):** Initial 54 / 111 · Subclone 2.6 / 8.9 · Mouse1 5.2 / 24.1 ·
  Mouse2 2.6 / 5.3 · Mouse3 7.4 / 19.0 ⇒ **wrong-copy cells are 67–82% of what is left in every arm.** By the reading rule this points to a COPY-LEVEL
  assignment rule (K6-M's idea) rather than the w_min floor, which acts on coin-flip cells (the smaller part). ⚠ "Wrong-copy" mixes the cross-subclade
  patchwork with cells of a copy K6 never called (only the minority copy recovered); F2b does not separate the two.
- **Bears on:** the Act IV caption for Initial (its shortfall = site-1 fragmentation, quoted as decisive on prevalence, marginal on cause); the
  parked w_min question (would target the minority of remaining flips); K6-M (dropped as marginal overall — this result says where it should help).

### PROPOSAL (2026-11-06): Step 1c(a) — does tape truncation account for the slowdown? (observed-capacity refit of `37`)

**Question.** If each tape is read with its OWN array length instead of 6 sites, how much of S₂ = 0.45 / S₃ = 0.25 remains?
All gone ⇒ the "slowdown" is a capacity artefact and Park's front-loaded clock shape is unsupported by per-tape data; unchanged ⇒
truncation is not the explanation and Legs 1–2 / a real fall carry it; partial ⇒ the explained share is the number to quote.

**Math.** Per tape z and arm (day t ∈ {10, 24, 45}), X ~ Pois(μ_z(t)) write attempts (edits/tape, uncapped); entries
zero-truncated (observed only if d ≥ 1), clone bootstrap ×1,000, S₂ = median_z R₂/R₁, S₃ = median_z R₃/R₁ — all exactly `37`.
Only the per-entry likelihood term changes, by Step 1M state (m = `monomer_num`, d = called depth):
| state | F0 = `37` (hard wall, N = 6) | F1 = observed capacity |
|---|---|---|
| O (m = 6, d < 6), P (d < m < 6) | P(X = d) | P(X = d) |
| F (m = d = 6) | P(X ≥ 6) | P(X ≥ 6) |
| **C (m = d < 6, closed short)** | P(X = d) — "stopped writing" | **P(X ≥ d) — "full at its own length"** |
| junk / read-through, X (m ≥ 7) | as `37` (censored X ≥ d / N = 6) | identical to F0 |
each divided by P(X ≥ 1). F0 is run on the NEW entry table and cells, as a reproduction gate. Explained share =
(S_F1 − S_F0)/(1 − S_F0). Check: per arm, observed closed entries (C + F) ÷ the number F1 predicts (Σ P(X ≥ m | X ≥ 1)).

**What could make it wrong.** Defeated: tape-speed spread (per-tape ratios, as `37`); data-source drift (F0 gate). NOT defeated:
(i) F1 treats m as fixed in advance — if loss is caused by writes, m depends on μ (option (b) is the check); (ii) closures at d = 1
parse as NA and are invisible (≤ 0.12% unparsed); (iii) winner-take-all (Δ_S < 0.6 pts); (iv) arms are different populations;
(v) cell-to-cell rate variation (under-dispersion 0.44–0.91 argues against a wide mixture). Abandon if F0 misses `37`'s S₂ or S₃
by more than 0.02, or the new entry table holds < 95% of `37`'s cells.

**Output.**
```
fit                       S₂ d10–24 ÷ d0–10 [95% CI]   S₃ d10–45 ÷ d0–10 [95% CI]   median μ(10) / μ(24) / μ(45)   tapes censored   closed obs/pred
F0 hard wall (37 rerun)       0.45 [0.38, 0.51]           0.25 [0.24, 0.26]            2.85 / 4.60 / 5.41               0 / 0 / 0           —
F1 observed capacity          0.xx [ , ]                  0.xx [ , ]                    x / x / x                        n / n / n         1.0x
(+ S₃ per mouse under F0 and F1; + explained share for S₂ and S₃)
```
Reading rule (1 = constant rate): S_F1 CI reaching ≥ 0.9 ⇒ truncation accounts for essentially all of the slowdown;
S_F1 − S_F0 < 0.05 ⇒ truncation immaterial; otherwise report the explained share. If > 50% of tapes are censored (μ at the grid
top) in an arm, S is a lower bound there ⇒ "the data cannot exclude no slowdown" is the reading. closed obs/pred outside 0.9–1.1
⇒ the capacity model misfits that arm (flag, do not reinterpret). Figure: per-tape μ at days 10/24/45 under F0 vs F1 (two
panels, `37` style) + histograms of R₃/R₁ for both fits against the null.

**Cost.** Entries from `06_closed_tapes.py`'s builder (≤ 3.5 min/arm, `-p cpu`), fits + bootstrap minutes. `src/23_capacity_refit.py`;
per-tape table gitignored (TargetBC), summary JSON + figure committed.

---

### DISCUSSION + DECISIONS (Justin, 2026-11-17): Step 1c redesigned on the refined (K6) table — no compute

Return to the rate question now that copies are settled (K6 adopted 2026-11-14). The 2026-11-06 Step 1c(a) text above is
**superseded** by the proposal that follows this block (to be written). Recorded here: what was established in discussion.

**(1) What the refined table adds for truncation (checked against code, nothing run).**
- No refined edit table exists on disk: `src/43` writes aggregates only ("No edit table is written"). Building it is step one.
  The molecule key includes `monomer_num`, so m travels with every kept molecule.
- Most of the truncation record is already in Step 1M (winner-take-all moves the short share < 0.6 pts, Step 1D; copies are
  0.18–0.58% of entries). The refinement matters most at **day 10** via the prefix rule: a lagging transcript of a tape just
  closed reads as OPEN one site shallower (prefix molecules in 19.5% of day-10 entries vs ≤ 1.2% at day 45), and μ(10) is the
  denominator of every S.
- Within an entry, molecules almost never differ only in m ("same inserts, other m": 0.0–0.2% of minors in the mice /
  Subclone; 3.9% in Initial, mostly ω < 0.95) ⇒ length is a property of the template, not RT/PCR slippage (an inference from
  an existing table, not a designed test).

**(2) ⭐ Derivation: F1 is exact for μ when truncation is caused by writes.** X(t) ~ Pois(μ(t)) write attempts. Write i carries a
mark Lᵢ ≥ 0 (unwritten units deleted); capacity c_i = c_{i−1} − 1 − Lᵢ, c₀ = array length at integration; writing stops at c = 0.
Observed d writes and m = d + c_d.
- open (c_d > 0): Pr(X = d) · Pr(L₁..L_d leave c_d);  closed (c_d = 0): Pr(X ≥ d) · Pr(marks reach 0 exactly at write d);
  both ÷ Pr(X ≥ 1).
- The mark factor is free of μ ⇒ cancels in the MLE ⇒ exactly F1. ⇒ caveat (i) of the 2026-11-06 text ("m depends on μ") is
  defeated, under three conditions: (a) loss is tied to writes, not to time (supported: short 40% of edited vs 7.5% of
  unedited; at day 10 the short share rises with d, 23% at d = 1 → 70% at d = 5, recorded `closed_Initial.json`); (b) the mark
  distribution does not change with time; (c) a loss removes only unwritten units.
- **Testable consequence of (b):** among OPEN entries at fixed d, the distribution of m depends on the marks only, so it must
  match across days 10 / 24 / 45 per tape. A pooled glance at the recorded tables (NOT a result): P(m = 5 | d = 2, open) 0.22
  Initial vs 0.26 Mouse1/2 (agree); P(m = 5 | d = 4, open) 0.49 vs 0.24 (disagree) — the day-10 lag artefact above would
  produce exactly this ⇒ run the check on the refined table, per tape.
- **Back-of-envelope expectation (pre-registered, not a result):** a constant day-10 speed gives μ(45) ≈ 2.85 × 4.5 = 12.8, so
  Pr(X ≤ 5) = 1.2% (4.8% for the 5th-percentile day-10 tape, μ = 2.35). Step 1M recorded 8.0–24.5% of edited day-45 entries
  as open. F1 still scores open entries as Pr(X = d) ⇒ **expect S₃ to rise but not reach 1.** A residual is either a real
  per-tape slowdown or a non-editing subset of cells; the per-tape model cannot tell them apart (⇒ a later Step D).

**(3) DECISIONS (Justin).**
- **Junk** (a site of length ≠ 0, 7): censored at the **exact** term **Pr(X ≥ d+1)**, d = clean inserts before the first junk
  token (the token is itself a write; ±1-nt strings are 67% of terminal / 90% of interior junk on Mouse3, Step 1N). Right
  whether or not the bad write closed the tape. ⚠ `37` used Pr(X ≥ d) ⇒ μ̂ slightly low, more at day 45 (junk rises with time).
  Censored entries are excluded from any capacity summary.
- **Read-through:** Pr(X ≥ d) (not a write).
- **Out-of-alphabet 7-nt inserts:** ordinary writes (the clock needs the count, not the identity). `37` censored them.
- **Tapes with concentrated junk** (Step 1N: a handful at 30–100%): flagged; S reported at Pr(X ≥ d) and Pr(X ≥ d+1) for them.
- **Junk entries are added back after K6, only where they agree with it.** Locate the clean prefix h₁..h_d in its clone × tape's
  K6 tree: (A) on kept nodes at every site ⇒ add back; (B) leaves the kept tree at a site ≤ d ⇒ missing, as a clean molecule
  there would be; (C) reaches a node K6 never ruled on ⇒ add back (K6's own convention: untested = kept); (D) junk token at a
  node where K6 split siblings ⇒ add back (either sibling says "a write happened at d+1"). Reasons: symmetry (whether an entry
  stays must not depend on whether its read was malformed), one table for tree and clock, contamination. Expected effect on S
  small (copies write at the same rate, an assumption) ⇒ report the A/B/C/D counts.
- **Fallback rule:** junk molecules never vote in K6 and fill only entries with no surviving clean molecule. Count (do not yet
  act on) entries where a junk molecule is deeper than the reported clean one with a compatible prefix (the day-10 lag case).
- **K6 input unchanged** (as validated). Clean molecules inside junk-winner entries stay out; count those on kept branches.
- **Junk molecules pass the same molecule rule** (n_UMI ≥ 2, ω ≥ 0.95). ✅ Checked 2026-11-17: junk structures carry ω in the
  K2 tables (Mouse3_LV: 20,975 junk structures, all with ω; count includes read-through and PCR derivatives).
- **Unedited tapes stay dropped** (they are removed before the prefix rule, `src/28`: `d >= 1`; an unedited molecule would
  always lose the prefix rule anyway). The fit stays zero-truncated, so they never enter. The "observed unedited" rung is
  deferred. Unedited share of kept winner entries (Step 1M): Initial 6.79%, Subclone 0.81%, mice 0.21–0.52%.

**(4) ⏸ PARKED for later (Justin, 2026-11-17).**
- **Junk molecules voting in K6 at their clean depths.** A molecule with junk at site 4 could still vote on the site-1..3
  splits (its clean prefix is readable there). Adds evidence to shallow conflict tests; changes K6's validated input, so it
  needs its own rerun + gates.
- **Unedited as its own category in copy detection** (a dead copy that never edits vs RNA lag from before the first edit).
  Harmless for the tree (always loses); matters only if unedited entries enter the clock. In the mice the 0.2–0.5% unedited
  entries are ~1,000× the no-slowdown expectation (Pr(X = 0) ≈ 3 × 10⁻⁶ at μ = 12.8) and match the slowed μ̂ — dead copies or
  a non-editing lineage would also produce them ⇒ clone-wide vs scattered is a Step D question.

---

### PROPOSAL (2026-11-17): Step 1c, Stages 1–2 — build the refined edit table; look before fitting (Stage 3, the refit ladder, is proposed separately after this is read)

**Question.** (Stage 1) Can we build one edit table with each entry's array length that carries every rule adopted so far (molecule
rule, prefix rule, doublets, K6, junk fallback), and does it reproduce the recorded tables exactly when the rules are switched off?
(Stage 2) Before any fit, (a) what does refinement do to the tape-state composition, (b) does the data support condition (b) of the
F1 derivation (the mark distribution does not change with time), and (c) what is the junk bookkeeping? **What changes:** (b) decides
whether Stage 3's F1 rung is justified as derived. If it fails, F1 needs a time-dependent mark model and Stage 3 is re-proposed. (a)
and (c) say where in the data a Stage 3 change will come from.

**Stage 1 — the table (`src/61_refined_table.py <arm>`).**
- **Universe.** Park's called cells in our EditTable × the 166 tapes, raw TAPE rows, as `src/06`/`src/19`.
- **Two reports per entry (c, z), side by side.**
  - **Park report:** Step5's winner row (max n_UMI), as Step 1M.
  - **Refined report:**
    1. Molecule rule (n_UMI ≥ 2, ω ≥ 0.95), prefix rule (keep the deeper), 1-nt variant collapse, doublet cells removed
       (f′ ≥ 0.3) — all exactly `src/28`/`src/43`.
    2. K6 at (ties ½, τ 0.05, w_min 2) inside its units (labelled clone × tape with ≥ 2 cells). Outside the units the UMI rule
       over kept molecules applies, with no K6 decision.
    3. **Junk fallback** for entries with no surviving clean molecule: the strongest junk/read-through molecule passing the
       same molecule rule (ties: deeper d, then key), placed in its clone × tape K6 tree by its clean prefix h₁..h_d:
       - (A) on kept nodes at every site ⇒ add back;
       - (B) leaves the kept tree at a site ≤ d ⇒ missing;
       - (C1) entry outside K6's units, (C2) prefix reaches a node with no clean molecule ⇒ add back;
       - (D) junk token at a node where K6 split siblings ⇒ add back.
- **Per-entry fields** (both reports):
  - d = number of leading 7-nt sites (any 7-nt string is a write, alphabet or not);
  - m = `monomer_num`;
  - censor type: none / junk (first non-7-nt site non-empty ⇒ counts as write d+1) / read-through (`MONOMER_END`) / junk-after-hole
    (first non-7-nt site empty ⇒ ordinary entry; later junk ignored, counted).
- **States** (Step 1M's, extended):
  - O: m = 6, 1 ≤ d < 6; P: 1 ≤ d < m < 6 (open);
  - C: m = d < 6 (closed short); F: m = d = 6; X: m ≥ 7;
  - J: junk-censored ⇒ Stage 3 term Pr(X ≥ d+1); R: read-through-censored ⇒ Pr(X ≥ d);
  - U (d = 0) kept in the table and unused by the fit.
  - X ≥ 0 is write attempts per tape, as `37`.
- **GATES (exact, else stop before Stage 2).**
  - G1: Park reports reproduce `closed_<arm>.json` (`parsed_entries`, `kept_nonrt_junkfree`, every `state_counts` entry).
  - G2: the refined pipeline up to K6 reproduces `k6_<arm>.json` at (half, 0.05, 2): `doublets_removed`, `entries_all`, and the
    changed / missing-added counts (`src/49`'s 0.01-pt rule).
- **Abandon also if** refined cells < 95% of (Park cells − doublets) in any arm.
- **Outputs.** `results/refined_<arm>.tsv.gz` (GITIGNORED: barcodes) + `results/refined_<arm>.json` (aggregates). `-p cpu`, park-cass
  env, 48 G (src/43's footprint), minutes to < 1 h per arm.

**Stage 2 — figures and tables only, no fits (`src/62_refined_figs.py`).**
- **(a) Composition.** % of edited entries (d ≥ 1, plus J/R) in O+P / C / F / X / J / R, Park vs refined, per arm. Writable sites left
  r̄ = mean(m − d) over O+P (0 for C, F; J/R excluded), sites/tape.
- **(b) Mark check.**
  - For tape z, arm-day a ∈ {10, 24, 45 (mice pooled)}, depth j ∈ {1, 2, 3, 4}:
    s_{z,a,j} = % of OPEN entries at depth j (j < m ≤ 6) that are short (m < 6).
  - Under condition (b), Pr(m | d = j, open) depends on the marks only, so s_{z,a,j} is the same at every day.
  - Δ_{z,j} = s_{z,45,j} − s_{z,10,j} (pts); also day 24 − day 10.
  - Eligible (z, j): ≥ 30 open entries from ≥ 5 clones in both arms. CIs by resampling clones (1,000).
  - Computed on refined AND Park reports. ⭐ Prediction, stated now: the pooled day-10 vs day-45 gap seen on Park's winner rows at
    j = 4 (P(m = 5 | open) 0.49 vs 0.24) shrinks on the refined table, because the prefix rule removes the lag transcripts that read
    a closed tape as open one site shallower. If it does not shrink, my lag explanation is wrong.
- **(c) Junk bookkeeping**, per arm:
  - junk entries (% of entries); A / B / C1 / C2 / D (% of junk entries);
  - junk-after-hole; site-1 junk (d = 0: uninformative in a zero-truncated fit); R entries;
  - reported molecules with an out-of-alphabet 7-nt insert (`src/28`'s 99.95% alphabet; now ordinary writes);
  - the two deferred counts (% of entries): D1 = a junk molecule deeper than the reported clean one with a compatible prefix;
    D2 = clean molecules inside junk-winner entries that sit on kept branches;
  - **flagged tapes**: junk ≥ 20% of the tape's edited Park entries in any arm, called *construct-type* if ≥ 50% of its junk is one
    (site, string) pair. These get the Pr(X ≥ d) sensitivity in Stage 3.

**What could make it wrong.**
- *Defeated:*
  - refinement effects confounded with cell or tape mix (both reports on identical entries);
  - the lag artefact in (b) (prefix rule, with Park reports as the control);
  - tape-specific mark rates (per-tape Δ).
- *NOT defeated:*
  - (i) **lineage composition.** Marks are inherited and day-45 open entries come from few large clones, so the effective n is
    clones, not cells (⇒ clone bootstrap, ≥ 5 clones);
  - (ii) **mark rate correlated with a cell's editing speed.** Day-45 open entries are selected on slow cells, so Δ ≠ 0 could
    mean speed-coupling rather than time-dependence. Either breaks F1's factorisation, so either is a real finding for Stage 3,
    but (b) cannot say which;
  - (iii) **capture length bias** (closed arrays are shorter amplicons) touches (a) only. Step 1M's guard put it at ≤ 6 pts across
    capture quintiles;
  - (iv) case C's "untested = kept" mirrors K6, but is not validated for junk.
- *Abandon:* G1 or G2 not exact; cell retention < 95%; fewer than 50 eligible tapes at every j (then (b) is reported as
  UNINFORMATIVE, not as a pass).

**Output (mock; placeholder numbers).**
```
Table A — composition, % of edited entries (Park → refined); r̄ in sites/tape
arm (day)        cells (doublets removed)   O+P            C              F              X        J        R        r̄
Initial (10)     n (x.x%)                   xx.x → xx.x    xx.x → xx.x    xx.x → xx.x    x.x→x.x  x.x→x.x  x.x→x.x  x.xx → x.xx
Subclone (24)    …
Mouse1/2/3 (45)  … (3 rows)
```
Reading rule (A): descriptive. A state moving ≥ 5 pts is where Stage 3's R3 rung will move; < 1 pt is immaterial.
```
Table B — mark check; s = % of open entries at depth j that are short; Δ in pts (no-effect value 0)
j   eligible tapes   median s, day 10   median Δ 24−10 [95% CI]   median Δ 45−10 [95% CI]   tapes Δ45 < 0   median Δ 45−10, Park reports
1   n                xx.x               +x.x [ , ]                 +x.x [ , ]                 xx%             +x.x
2–4 …
```
Reading rule (B), on refined reports:
- |median Δ45−10| < 5 pts at every j ⇒ **consistent** (F1 justified as derived);
- ≥ 15 pts at any j with ≥ 80% of eligible tapes on the same side ⇒ **violated (decisive)** ⇒ STOP, discuss before Stage 3;
- otherwise **marginal** ⇒ Stage 3 proceeds with the flag.

Figure (b): per-tape s at day 45 vs day 10, one panel per j, identity line, refined (top row) vs Park (bottom row).
```
Table C — junk bookkeeping, per arm
arm   junk % entries   A / B / C1 / C2 / D (% of junk)   added back % entries   after-hole   site-1   R %   rare-7nt %   flagged tapes (construct)   D1 %   D2 %
```
Reading rule (C):
- B > 10% of junk entries ⇒ junk comes disproportionately from dropped copies ⇒ flag;
- D1 or D2 ≥ 1% of a day's entries ⇒ raise before Stage 3 (the fallback / unchanged-input choices may matter);
- < 0.5% ⇒ closed.

**Cost.** Five array tasks (`-p cpu`, 48 G), then figures in seconds. Nothing in Stage 2 is fitted. Stage 3 is proposed after Justin
has read Stage 2.

### RESULT (2026-11-17): Step 1c Stages 1–2 — table built, gates exact ×5; ⚠⚠ the mark check is VIOLATED (decisive) ⇒ STOPPED before Stage 3 by the pre-set rule

`src/61_refined_table.py` (5 jobs, `-p cpu`, 42 s – 6 min 45 s, peak 2.5–16.6 GB) → `results/refined_<arm>.{tsv.gz,json}`,
`results/refined_tapes_<arm>.tsv.gz` (gitignored); `src/62_refined_figs.py` → `results/refined_stage2.json`,
`figures/q0_1c_a_composition.png`, `figures/q0_1c_b_marks.png`, `results/refined_flagged_tapes.tsv.gz` (gitignored). Run as proposed.
- **Stage 1 gates: PASS exactly in all five arms.**
  - G1: the Park reports reproduce every Step 1M count.
  - G2: doublets, entries and the changed / missing counts reproduce `k6_<arm>.json` to the integer.
  - Cell retention is 99.99–100% of non-doublet cells. Doublets removed: 14.2 / 8.5 / 2.4 / 0.4 / 0.2% of Park's cells
    (Initial / Subclone / Mouse1–3), as recorded in K3-D.
  - The Mouse3 smoke-test outputs reproduced exactly on the full run.
- **(a) Composition — refinement is IMMATERIAL for the truncation record.**
  - Every state moves by < 1 pt of edited entries in every arm (largest: Initial closed-short 14.2 → 15.0, Subclone open
    37.9 → 37.2).
  - Sites left per tape: Initial 2.48 → 2.39, the others ≤ 0.03.
  - ⇒ The truncation record was already complete in Step 1M; Stage 3's R3 rung is expected to move S very little.
  - ⚠ This tempers the premise that the refined tables add truncation information: they make the record consistent, not larger.
- **(b) Mark check — VIOLATED (decisive) by the pre-set rule, at j = 3 and 4.**
  - s = % of open entries at depth j that are short (m < 6). Δ = s(day 45, mice pooled) − s(day 10); no-effect value 0.
  - Refined median Δ, j = 1 → 4: −5.6 [−7.6, −3.7], −6.4 [−8.6, −4.9], **−21.1 [−22.2, −19.0]**, **−30.2 [−32.5, −28.7]** pts;
    91 / 93% of the 162 / 161 eligible tapes are on the median's side at j = 3 / 4.
  - Day 24 − day 10 (in vitro only) is also violated: −7.0, −11.3, −17.6, −20.2 pts (j = 3, 4: 84 / 86% on side) ⇒ **not
    host-specific.**
  - Pooled s at j = 4: 50.4% (d10) → 33.2% (d24) → 24.1% (d45), monotone in time.
  - At day 10, s rises with depth (22.6 → 28.6 → 35.1 → 50.4%), as a per-write loss predicts. At day 45 it is flat
    (21.2 → 28.6 → 18.4 → 24.1%).
  - Park's reports give the same numbers to ≤ 2 pts ⇒ a property of the data, not of the pipeline.
  - ⚠⚠ **My prediction FAILED.** I predicted the pooled j = 4 gap would shrink on the refined table (lag transcripts removed).
    It went 24.7 → 26.3 pts. ⇒ **the RNA-lag explanation offered in the 2026-11-17 discussion is WRONG.**
  - ⇒ **Condition (b) of the F1 derivation fails.** Among tapes that stopped at depth j, the later the harvest, the fewer have
    lost a unit. Under write-tied marks that do not depend on time or on the cell, this share would be the same at every day.
    F1 is therefore not exact. Its direction of error is not known, and I do not claim F0/F1 bracket the truth.
  - **Candidate readings, NOT tested:**
    1. the per-write loss probability fell with time;
    2. loss is coupled to editing activity (e.g. editor nicking events that do not complete a write), so open tapes at later
       days, which are enriched for slow cells, carry fewer losses;
    3. the write rate depends on the array state (short arrays leave "open at depth j" faster).
    - (1) and (2) both break the factorisation; (b) cannot separate them.
    - Not (i) a time hazard on open tapes: that predicts s RISING with time.
- **(c) Junk bookkeeping.**
  - Junk-fallback entries: 6.1 / 8.7 / 10.5 / 11.8 / 11.0% of entries.
  - Case B (dropped by K6): 0.3–1.1% of junk entries ⇒ **no flag** (rule: > 10%).
  - D1: 0.15 / 0.06 / 0.007% and D2: 0.11 / 0.22 / 0.08% of day 10 / 24 / 45 entries ⇒ **both closed** (< 0.5%).
  - ⚠ Case C1 (outside K6 units) is 26% of junk entries in Initial, 2% in Subclone and **57–59% in the mice**: mostly labelled
    cells whose clone × tape has < 2 clean entries (Mouse2 33.5 k of 47.9 k), or unlabelled cells (Mouse1 53.8 k of 71.2 k).
    These are added back unchecked, by design.
  - Site-1 junk (d = 0; uninformative under zero truncation) is 15–26% of added-back junk.
- ⚠ **Flagged tapes: 53 flagged, 47 "construct-type" — but the rule does not separate a construct defect from an INHERITED
  malformed write.**
  - No tape reaches 20% junk in Initial (max 12.9%, median 6.6%). All flags come from clone-dominated arms (max 95% Mouse1,
    75% Mouse2, 73% Subclone).
  - One malformed insert inherited by a large clone produces exactly the one-(site, string) signature.
  - A construct defect would show at day 10 too ⇒ most flags are probably inheritance (inference, not tested).
  - Recorded; the d-vs-d+1 sensitivity in Stage 3 is unaffected as a check, but "construct" is not a valid label. (Correction to my
    proposal's design.)
- **⇒ STOPPED before Stage 3 (pre-set rule). Decision for Justin:** how to model loss before refitting.
  - My suggestion: a descriptive split of time vs activity — within ONE day, s against the cell's editing activity measured on
    OTHER tapes. Coupling predicts s rising with activity; pure time-dependence predicts flat.
  - Then choose between a time-windowed and an activity-coupled loss term in a joint (μ, loss) model.

### PROPOSAL (2026-11-17b): Step 1c Stage 3 as a FIRST ESTIMATE — the own-capacity refit (F1), knowing it is approximate

*Justin's question after the mark-check stop: can we get an initial estimate of the slowdown, or whether it exists, by treating
truncated tapes as having a smaller capacity, and see how far that moves the curve?*

**Question.** If each closed-short tape (m = d < 6) counts as FULL at its own length, how much of S₂ = 0.45 / S₃ = 0.25 is left?
- All of it gone ⇒ the "slowdown" is mostly capacity, and Park's front-loaded clock shape loses its per-tape support.
- Unchanged ⇒ truncation is not the explanation.
- In between ⇒ the explained share is the number to quote, labelled approximate.

**Why F1 is still a fair first estimate after the stop.** Every per-entry statement F1 makes is literally true:
- a closed-short tape physically has no unused units (read-level look, 2026-11-04), so "X ≥ d" is correct;
- an open tape at d had exactly d writes land.

What the failed mark check removes is the guarantee that *which* tapes ended up closed carries no extra information about μ.
⇒ F1 has a model error of UNKNOWN sign that its bootstrap interval does not contain.

**Math.** Symbols as `37`:
- X_z(a) ~ Pois(μ_z(a)): write attempts on tape z by the harvest of arm a (edits/tape).
- Zero truncation: every term ÷ Pr(X ≥ 1).
- MLE of μ on `37`'s log grid [0.02, 20]. A fit at 20 is right-censored.
- R₁ = μ(10)/10, R₂ = [μ(24) − μ(10)]/14, R₃ = [μ(45) − μ(10)]/35 (edits·tape⁻¹·day⁻¹).
- S₂ = median_z R₂/R₁, S₃ = median_z R₃/R₁ (dimensionless). **Null 1 = one constant rate.**
- 1,000 clone bootstraps within each arm. Mice pooled by stacking units, as `37` does; per mouse too.

Per-entry terms (states from `src/61`):

| state | F0 (hard wall, N = 6) | F1 (own capacity) |
|---|---|---|
| open O, P (d < m ≤ 6) | Pr(X = d) | Pr(X = d) |
| full F (m = d = 6) | Pr(X ≥ 6) | Pr(X ≥ 6) |
| **closed short C (m = d < 6)** | **Pr(X = d)** | **Pr(X ≥ d)** |
| junk J | Pr(X ≥ d+1) | Pr(X ≥ d+1) |
| read-through R | Pr(X ≥ d) | Pr(X ≥ d) |
| long X (m ≥ 7) | hard wall: Pr(X = d) if d < 6, Pr(X ≥ 6) if d = 6 | same |

U entries and d = 0 junk carry no information and are dropped (term = 1).

**Ladder** (one change per rung):

| rung | data | model | role |
|---|---|---|---|
| R0 | `37`'s cache | `37` | as recorded |
| R1 | `37`'s cache, re-run through the new script | `37` | **gate:** reproduces R0 exactly |
| R2 | Park's winner rows | F0, new censoring (any 7-nt = write; junk d+1; read-through d) | our reading of Park's report |
| R3 | refined table | F0 | molecule rules + doublets + K6 + junk fallback |
| R4 | refined table | **F1** | **the truncation effect** |
| R2′ | Park's winner rows | F1 | order check |

Sensitivity: the 53 flagged junk tapes at Pr(X ≥ d).

**What could make it wrong.**
- *Defeated:*
  - tape-to-tape speed differences (per-tape ratios, as `37`);
  - data-source drift (R1 gate);
  - attributing a refinement effect to truncation (R3 vs R4 on identical entries; R2′ checks order).
- *NOT defeated:*
  - **(i) the failed mark check:** loss tied to time or to cell activity makes F1 approximate, error of unknown sign;
  - **(ii) cell-to-cell rate variation** within a tape (as `37`). Under-dispersion argues against a wide mixture, not decisively;
  - **(iii) arms are different populations;**
  - **(iv) depth / recovery artefacts** (Legs 1–2), untouched.
- *Fit check:* expected open entries under F1 = Σ_entries Pr(1 ≤ X < m_e | X ≥ 1, μ̂_z), against observed, per arm.
- *Abandon if* R1 misses R0's S₂, S₃ or median μ̂ by more than 0.005.

**Output (mock).**
```
rung  data / model                      median μ̂ d10 / d24 / d45 (edits/tape)   S₂ [95% CI]      S₃ [95% CI]      S₃ M1/M2/M3     tapes μ̂ at 20, d45   open d45 obs/pred
R0    `37` recorded                       2.85 / 4.60 / 5.41                      0.45 [0.38,0.51]  0.25 [0.24,0.26]  0.24/0.24/0.28   0                     —
R1    `37` re-run (gate)                  x.xx / x.xx / x.xx                      …
R2    F0, Park rows, new censoring        …
R3    F0, refined                         …
R4    F1, refined                         …
R2′   F1, Park rows (order check)         …
```
Plus truncation's explained share, (S_R4 − S_R3)/(1 − S_R3), for S₂ and S₃.

**Figure.** Median μ̂ (edits/tape) against harvest day (10, 24, 45), one line per rung (R0, R3, R4 emphasised). Dashed line =
the median day-10 tape continuing at constant speed (μ̂(10)·t/10, i.e. S = 1). Second panel: histograms of per-tape R₃/R₁ under R3
vs R4, with the null at 1.

**Reading rule** (1 = constant rate):
- S under R4 with a CI reaching ≥ 0.9 ⇒ truncation accounts for essentially all of the slowdown;
- S_R4 − S_R3 < 0.05 ⇒ truncation immaterial;
- otherwise quote the explained share.
- If > 50% of tapes sit at the grid top at day 45 under R4, S₃ is a LOWER bound, and the reading is "cannot exclude no slowdown".
- Open obs/pred outside 0.9–1.1 ⇒ F1 misfits that arm: flag, do not reinterpret.
- Every R4 number is labelled "approximate (mark check failed)".
- Pre-registered expectation (2026-11-17): S₃ rises but does not reach 1, because 8–25% of edited day-45 entries are open and
  a constant speed allows ≲ 1–5%.

**Cost.** `src/63_capacity_refit.py`, from the refined tables + `37`'s cache. Minutes on `-p cpu`; per-tape table gitignored; JSON +
figure committed.

#### MATH, expanded (Justin's request, 2026-11-17) — for PROPOSAL 2026-11-17b. No compute; the toy numbers are invented counts
**0. One data point.** An entry is one cell c × one tape z, in one arm, harvested on day t_a (Initial 10, Subclone 24, mice 45).
From its reported molecule:
- d = inserts written (filled sites from site 1);
- m = sites physically on the molecule (`monomer_num`): 6 for an intact array, fewer once units are lost;
- open = d < m; closed = d = m; closed-short = d = m < 6.

**1. The per-tape Poisson clock.** One site is writable at a time, so a tape is a counter.
- λ_z(t) = editing rate (expected write attempts per day).
- μ_z(t) = ∫₀ᵗ λ_z(s) ds = expected attempts by day t (edits/tape) = the tape's clock reading.
- X ~ Poisson(μ) = attempts that actually happened: Pr(X = k) = e^{−μ} μ^k / k!.
- Hard-wall depth D = min(X, N), N = 6.
- Assumptions: μ(0) = 0; one μ per tape per arm (shared by all cells); writes independent.
- Checked: at μ = 5.4, Pr(X ≥ 6) = 0.454 and mean min(X, 6) = 4.74. At μ = 12.8, Pr(X ≥ 6) = 0.988.

**2. Likelihood.** Per tape × arm, the product over entries of Pr(observation | μ), with μ̂ the maximiser on a log grid [0.02, 20].
- *exact* terms Pr(X = d) have slope d/μ − 1, which pulls μ toward d;
- *at-least* terms Pr(X ≥ d) have slope Pr(X = d−1)/Pr(X ≥ d) > 0, which only pushes μ up
  (since d/dμ Pr(X ≥ d) = Pr(X = d−1));
- zero truncation (unedited = missing in the table): every term ÷ Pr(X ≥ 1), adding slope −e^{−μ}/(1 − e^{−μ}) per entry.

**3. S.**
- R₁ = μ(10)/10, R₂ = [μ(24) − μ(10)]/14, R₃ = [μ(45) − μ(10)]/35 (edits·tape⁻¹·day⁻¹).
- S₂ = median_z R₂/R₁, S₃ = median_z R₃/R₁ (1 = constant speed).
- A per-tape factor r_z in λ_z = r_z λ₀(t) cancels in the ratio.
- Recorded medians: R₁ = 0.285, R₃ = 0.073 ⇒ 0.26 (recorded S₃ = 0.25, a median of ratios, not a ratio of medians).
- Constant speed predicts μ(45) = 12.8.
- Clone bootstrap ×1,000.

**4. What F1 changes.**
- Closed-short goes from Pr(X = d) (F0: "the clock stopped at d with room to spare") to Pr(X ≥ d) ("full at its own length").
- Toy (invented counts):
  - day-45 tape, 10 open at d = 4, 45 closed-short at d = 5, 45 full: μ̂ 6.15 → 8.73;
  - day-10 tape, 60 open at d = 2, 25 at d = 3, 15 closed at d = 4 (m = 4): μ̂ 2.29 → 2.41;
  - toy S₃ 0.48 → 0.75.
- Closed-short is ~15% of edited entries at day 10 vs 41–48% at day 45 ⇒ F1 lifts μ(45) more than μ(10) ⇒ S rises.
- Open entries are what hold μ(45) down. A tape with none goes to the grid top (toy: 19.98) ⇒ censored ⇒ its ratio is a lower bound.

**5. Why approximate.** Pr(entry) = Pr(count | capacity) × Pr(capacity came out this way). F1 keeps only the first factor. The mark
check showed the second varies with time or cell ⇒ it carries μ-information that F1 ignores; the sign of the error is unknown.

### RESULT (2026-11-17): Step 1c Stage 3, first estimate — own capacity lifts S₃ from 0.24 to 0.39; truncation explains ~20% of the slowdown, the rest survives (APPROXIMATE)

`src/63_capacity_refit.py` (1 job, `-p cpu`, 4 min 54 s, 3.3 GB) → `results/capacity_refit_summary.json`,
`results/capacity_refit_pertape.tsv.gz` (gitignored), `figures/q0_1c_stage3_refit.png`. Run as proposed.

**Gate.** R1 (`37` re-run through its own functions, same seed and loop order) matches R0 to max |dev| 4.2 × 10⁻⁴ ⇒ PASS (rule
≤ 0.005). ⚠ Not bit-identical. Most likely a numpy/scipy version difference: this ran in `park-cass`, `37` in `pando`. Not
investigated; no number quoted here moves at that size.

**Reading rule** (S = later-window write speed ÷ day 0–10 speed, median over 166 tapes; null 1 = constant speed):
- R4's CI reaching 0.9 ⇒ truncation explains it all;
- S_R4 − S_R3 < 0.05 ⇒ truncation immaterial;
- otherwise quote the explained share (S_R4 − S_R3)/(1 − S_R3).

| rung | median μ̂ d10 / d24 / d45 (edits/tape) | S₂ (d10–24) [95% CI] | S₃ (d10–45, mice) [95% CI] | S₃ M1 / M2 / M3 |
|---|---|---|---|---|
| R0 `37` recorded | 2.85 / 4.60 / 5.41 | 0.448 [0.380, 0.505] | 0.250 [0.238, 0.257] | 0.236 / 0.244 / 0.278 |
| R2 Park rows, F0, new censoring | 2.87 / 4.72 / 5.49 | 0.455 [0.388, 0.513] | 0.256 [0.245, 0.264] | 0.246 / 0.254 / 0.280 |
| R3 refined, F0 | 2.95 / 4.75 / 5.49 | 0.437 [0.367, 0.498] | 0.243 [0.234, 0.252] | 0.232 / 0.243 / 0.268 |
| **R4 refined, F1** | **3.10 / 5.45 / 7.33** | **0.537 [0.435, 0.707]** | **0.391 [0.360, 0.433]** | **0.346 / 0.506 / 0.458** |
| R2′ Park rows, F1 (order check) | 3.02 / 5.38 / 7.36 | 0.559 [0.453, 0.723] | 0.409 [0.371, 0.453] | 0.358 / 0.527 / 0.473 |
| R4s flagged junk tapes at Pr(X ≥ d) | 3.09 / 5.43 / 7.29 | 0.533 [0.426, 0.749] | 0.388 [0.359, 0.430] | 0.343 / 0.505 / 0.458 |

- **Verdict by the rule: PARTIAL.**
  - S₃ rises by +0.148 (0.243 → 0.391) and S₂ by +0.100.
  - Neither CI reaches 0.9.
  - **Explained share: S₃ 19.5%, S₂ 17.7%** of the gap to 1.
  - ⇒ Read at its own capacity, the median tape's later-window speed is ~39% of its day 0–10 speed (mice), not ~25%.
    **A slowdown of roughly 2.5× survives truncation** in this approximate model. The pre-registered expectation ("rises,
    does not reach 1") holds.
- **Non-truncation rungs are small, in the predicted directions.**
  - New censoring (R0 → R2): S₃ +0.006.
  - Refinement (R2 → R3): S₃ −0.013, through the prefix rule's day-10 depth (median μ̂(10) 2.87 → 2.95).
  - Order check: F1 on Park's rows gives S₃ 0.409, within 0.02 of R4 ⇒ the truncation effect does not depend on rung order.
  - Flagged junk tapes are immaterial (R4s − R4 = −0.003).
- **Fit check** (open entries, observed / predicted at the point μ̂; flag outside 0.9–1.1):
  - F1: 0.97 / 0.96 / 0.94 (Initial / Subclone / mice) ⇒ fits;
  - F0: 1.05 / 1.13 / **1.21** ⇒ F0 misfits the day-24 and day-45 open shares;
  - ⚠ The check is weak: it uses the same μ̂, so near-1 is partly built in. F0's 1.21 shows it is not automatic.
- No tape at the grid top under any rung ⇒ no S is a censored lower bound.
- ⚠⚠ **NEW: under F1 the three mice disagree.**
  - S₃ is 0.346 [0.329, 0.361] in Mouse1 against 0.506 [0.400, 0.590] in Mouse2 and 0.458 [0.420, 0.492] in Mouse3.
  - Mouse1's interval excludes the other two. Under F0 the mice agreed to within 0.04.
  - Their closed-short shares differ (32.8 / 48.2 / 41.0% of edited entries, refined), so the F1 correction is larger where
    truncation is more common.
  - **Not interpretable yet**: a host difference, and F1's unsigned error varying by mouse, both fit.
- ⚠ **Every R4 number is APPROXIMATE.** The mark check failed (Stage 2), so F1's model error is not in these intervals. Its sign is
  unknown.
- **Untouched:** depth/recovery artefacts (Legs 1–2) and cell-to-cell rate variation.
- **Bears on recorded numbers:**
  - S₂ = 0.45 and S₃ = 0.25 remain the hard-wall numbers.
  - The own-capacity first estimate is S₂ ≈ 0.54, S₃ ≈ 0.39. Quote it as approximate, with the explained share (~20%).
  - This MOVES the numbers but does NOT overturn the claim that the editing rate falls.

### PROPOSAL (2026-11-17c): Step C1 — clone-matched S: is part of the "slowdown" a change in WHICH lineages are sampled?

**Feasibility count (probe, 2026-11-17).** Labelled, non-doublet cells; ClonalBC = clone.
- Mice: 469 ClonalBCs are shared with Initial. They hold **99% of labelled day-45 cells** (13,727) but only **39% of labelled day-10
  cells** (11,796 of 30,312). 208 shared clones have ≥ 5 cells in both arms, 69 have ≥ 20.
- Subclone: 11 shared clones hold 93% of its cells, but only 410 day-10 cells.

**Question.** Did the lineages harvested at day 45 already edit more slowly at day 10 than the day-10 average?
- If yes, part of S₃ < 1 is lineage turnover (selection between day 10 and day 45), not a fall in any lineage's write speed.
  The per-cell clock is then less front-loaded than S₃ says.
- If no, composition is excluded and S₃ stands.

**Math.** `37`'s per-tape Poisson clock with the Stage 3 terms (F1 primary, F0 alongside; zero-truncated; refined table). Only
the CELLS feeding the day-10 fit change.
- Sets:
  - (a) all cells (= R4 / R3);
  - (b) labelled cells only;
  - (c) matched: day-10 cells from clones seen in the later arm;
  - (d) **matched + reweighted**: each day-10 cell of clone C gets weight w_C = q_C / p_C, where q_C and p_C are C's shares of the
    later arm's and of day 10's matched labelled cells. The day-10 fit then describes the population that is harvested at
    day 45.
- Weighted log-likelihood per tape: ℓ_z(μ) = Σ_cells w_C · log term(c, z; μ). Effective number of day-10 cells:
  ESS = (Σw)² / Σw².
- S₃ = median_z R₃/R₁ as before (null 1).
- **Composition effect Δ_comp = S₃(d) − S₃(b)** (no-effect 0; > 0 ⇒ the day-45 lineages were slow already at day 10).
- **Paired clone bootstrap ×1,000:** resample ClonalBCs once and take each drawn clone's cells in both arms. Δ_comp and its CI come
  from the same draws.
- Mice pooled (q from pooled mice) and per mouse; S₂ (Subclone) secondary.
- **Descriptive panel first.**
  - Per shared clone with ≥ 5 day-10 cells: day-10 tape-centred depth (mean over the clone's edited entries of d − that tape's
    day-10 mean, edits/tape).
  - Against log₁₀ of the clone's share of day-45 cells, with clones absent from mice drawn at the floor.

**What could make it wrong.**
- *Defeated:*
  - lineage-level composition: fixed traits of a ClonalBC (integration sites, copy number, editor expression, fitness);
  - circularity: clone identity comes from ClonalBC, not from tape edits.
- *NOT defeated:*
  - (i) selection WITHIN a ClonalBC after day 0 (sub-lineages; e.g. a clone's editor-silenced cells expanding);
  - (ii) a few clones dominating day 45 ⇒ large weights, low ESS;
  - (iii) labelling itself may track cell output, and about half of mouse cells are unlabelled ⇒ (b) is the reference, not (a);
  - (iv) F1's unsigned error, depth artefacts and between-cell rate variation, unchanged.
- *Uninformative (report, don't interpret)* if the day-10 ESS under (d) is < 500 cells, or the shared clones with ≥ 5 day-10 cells
  cover < 50% of day-45 labelled cells.

**Output (mock).**
```
set                              clones   day-10 cells (ESS)   day-45 cells   median μ̂ d10 / d45   S₃ F1 [95% CI]   S₃ F0 [95% CI]
(a) all cells                      —       42,xxx               2x,xxx         3.10 / 7.33          0.39 [ , ]       0.24 [ , ]
(b) labelled only                 x,xxx    30,312               14,xxx         x.xx / x.xx          …                …
(c) matched                       469      11,796               13,727         …                    …                …
(d) matched + reweighted          469      11,796 (ESS x,xxx)   13,727         …                    …                …
Δ_comp = (d) − (b): F1 +0.xx [ , ], F0 +0.xx [ , ];  per mouse (d) − (b): M1 / M2 / M3;  S₂ (Subclone) rows likewise
```
Figure: (A) the descriptive scatter; (B) per-tape R₃/R₁ under (b) vs (d), with the identity line.

**Reading rule.**
- |Δ_comp| < 0.05 ⇒ composition is not a contributor.
- Δ_comp ≥ 0.10 with the paired CI excluding 0 ⇒ material: report the share of the gap to 1 that it closes.
- S₃(d)'s CI reaching ≥ 0.9 ⇒ composition explains the slowdown.
- Δ_comp < 0 ⇒ the day-45 lineages were FAST at day 10, so the per-cell slowdown is larger than measured.

**Cost.** `src/64_clone_matched.py` reads the refined tables and reuses `src/63`'s fit and bootstrap. Minutes on `-p cpu`.
JSON + figure committed; per-clone tables gitignored.

### RESULT (2026-11-17): Step C1 — clone-matched S. Lineage turnover does NOT create the slowdown; if anything the day-45 lineages were slightly FAST at day 10

`src/64_clone_matched.py` (2 min 13 s, 1.9 GB) → `results/clone_matched_summary.json`, `results/clone_matched_clones.tsv.gz`
(gitignored), `figures/q0_C1_clone_matched.png`. Run as proposed.
- **Gate:** set (a) reproduces `src/63` R4 and R3 point estimates exactly (deviation 0).
- ⚠ **Process note (my error, no number moves).** My job-wait loop exited on a misleading `sacct` line, so two "byte-identical"
  re-render checks ran early: Stage 2's (`src/62`) and this one's. Both were re-verified after the jobs had genuinely ended:
  identical.

**Reading rule.**
- Δ_comp = S₃(d) − S₃(b); no-effect value 0.
- |Δ| < 0.05 ⇒ not a contributor; ≥ +0.10 with CI excluding 0 ⇒ material; < 0 ⇒ the day-45 lineages were fast at day 10.
- Uninformative if the day-10 ESS of set (d) is < 500 or coverage < 50%.

**Mice pooled (informative: ESS 646 day-10 cells, coverage 95%).**
- Own capacity (F1):
  - (a) all cells 0.391; (b) labelled 0.412 [0.367, 0.484]; (c) matched 0.418 [0.368, 0.485];
  - (d) matched + reweighted **0.359 [0.337, 0.391]**;
  - **Δ_comp −0.052 [−0.111, −0.002]**.
- Hard wall (F0): (b) 0.249 → (d) 0.213; Δ_comp −0.036 [−0.048, +0.005] (immaterial).
- ⇒ **Composition cannot be what makes S₃ < 1.** Re-measuring the day-10 speed on the lineages actually harvested at day 45
  LOWERS S₃ slightly. The magnitude is borderline: −0.052 sits on the 0.05 line under F1 and inside it under F0. The direction
  is negative under both models.
- Per mouse: ESS 382 / 189 / 434 ⇒ **UNINFORMATIVE by the pre-set rule**. Point Δ (F1) −0.019 / −0.131 / −0.041, all the same sign;
  not interpreted.
- Subclone (S₂): 11 shared clones, ESS 186 ⇒ **UNINFORMATIVE**; Δ +0.17 not interpreted.

**Descriptive panel (clones with ≥ 5 day-10 cells: 1,607, of which 412 reach a mouse).**
- Mean day-10 tape-centred depth is +0.026 edits/tape for clones that reach a mouse and −0.018 for those that do not ⇒ there is
  **no selection on day-10 editing speed at the lineage level**.
- Among present clones, Spearman(depth, log day-45 share) = 0.01.
- Weighted by day-45 share, the depth is +0.19 edits/tape (~6% of μ̂(10) ≈ 3). So Δ_comp is carried by a few dominant clones
  that happened to be slightly deep, not by a trend. That also explains the wide paired CI.

**Labelled vs all cells.** (a) 0.391 → (b) 0.412: restricting to ClonalBC-labelled cells raises S₃ by 0.02. Small; recorded.

**NOT defeated.** Selection WITHIN a ClonalBC after day 0 (sub-lineages); F1's unsigned error; depth artefacts; between-cell rate
variation.

**Bears on recorded numbers.** None move. The first-estimate S₃ ≈ 0.39 stands. Test 4 of the "illusion" list (lineage turnover) is
answered NO at the lineage level. The remaining candidates are: silent dead ends, site 6, a non-editing cell subpopulation, the
time origin, depth recovery.

### PROPOSAL (2026-11-18): Step 6C — capacity capped at 5: does what happens at site 6 drive the measured slowdown?

**Question.** If site 6 carries no information, i.e. every tape is read as if it had at most 5 usable sites, how far do S₂ and S₃ move?
- Site 6 is already known to be anomalous: on Mouse3 the per-tape fit sees 2.09× the expected tapes stopping at depth 5 and 0.82× at 6,
  and q is elevated at site 6 in 5/5 arms.
- If the 6th write is slow, fails, or is mis-read, tapes at depth 5 with a 6th site (d = 5, m = 6) are counted as OPEN and pull the
  day-45 clock down.
- Big move ⇒ part of the "slowdown" is a site-6 effect ⇒ next, a site-specific write-rate check (outline below).
- No move ⇒ site 6 is excluded as an explanation.

**Math.** `37`'s per-tape Poisson clock on the refined table, exactly as Stage 3, with the capacity cut to c = min(m, 5) (own capacity)
or c = 5 (hard wall). Write-attempt count X ~ Pois(μ_z) by harvest; zero-truncated.
- Per-entry terms, in `37`'s categories:
  - open below the cap (d < c) ⇒ Pr(X = d);
  - at the cap (d ≥ c, including every d = 5 or 6 entry with m ≥ 5) ⇒ Pr(X ≥ c);
  - closed short below 5 (m = d ≤ 4): own capacity ⇒ Pr(X ≥ d), hard wall ⇒ Pr(X = d);
  - junk ⇒ Pr(X ≥ min(d+1, 5)); read-through ⇒ Pr(X ≥ min(d, 5)); m ≥ 7 ⇒ as an m = 6 tape.
- ⇒ The only information removed is whether a tape that reached 5 went on to 6.
- S₂ = median_z R₂/R₁, S₃ = median_z R₃/R₁, with R₁ = μ(10)/10, R₂ = [μ(24) − μ(10)]/14, R₃ = [μ(45) − μ(10)]/35 (edits·tape⁻¹·day⁻¹).
  Null 1 = constant speed.
- **Δ₆ = S(cap 5) − S(cap 6)**, per model: no-effect 0; > 0 ⇒ site 6 makes the slowdown look larger.
  CI from a **paired** clone bootstrap ×1,000: the same draws feed cap 6 and cap 5.
- **Null calibration.** Capping throws information away, so under a correct model it should only add noise, not shift S.
  - Simulate each arm's entries from the hard-wall cap-6 fit: Poisson at each tape's μ̂, the observed number of entries per tape,
    and the same zero truncation.
  - Refit at cap 6 and cap 5; repeat ×100.
  - ⇒ The spread of Δ₆ when site 6 behaves like every other site.
- **Gate:** the cap-6 fits reproduce Stage 3's point S and median μ̂ exactly.

**What could make it wrong.**
- *Defeated:*
  - anything specific to site 6 (slow, failing, or mis-parsed 6th writes; the "6th-ins" processing);
  - the extra estimator noise of capping (null calibration).
- *NOT defeated:*
  - (i) an impairment that starts at site 5 or earlier (a cap at 5 hides only site 6);
  - (ii) at day 45, cap-5 entries are mostly "≥ 5", so a tape's μ̂ rests on few exact entries. Grid-top fits are counted, and S is a
    lower bound if > 50% of tapes hit the top;
  - (iii) the failed mark check (own capacity stays approximate);
  - (iv) between-cell rate variation; depth artefacts.

**Output (mock).**
```
fit (refined table)        capacity   median μ̂ d10 / d24 / d45   S₂ [95% CI]      S₃ [95% CI]      S₃ M1 / M2 / M3     tapes at grid top d45
hard wall                  6           2.95 / 4.75 / 5.49        0.44 [ , ]       0.24 [ , ]       0.23/0.24/0.27      0
hard wall                  5           x.xx / x.xx / x.xx        …                …                …                   n
own capacity               6           3.10 / 5.45 / 7.33        0.54 [ , ]       0.39 [ , ]       0.35/0.51/0.46      0
own capacity               5           …                         …                …                …                   n
Δ₆ = cap 5 − cap 6 (paired CI): hard wall S₃ +0.xx [ , ], own capacity S₃ +0.xx [ , ]; S₂ likewise; null Δ₆ (S₃, 2.5–97.5%): [ , ]
```
Figure: T2 style (as `src/65`), own capacity at cap 6 vs cap 5. (a) speed schedules with S₂ / S₃ bands; (b) clock readings with the
fitted medians. Hard-wall rows in the table only.

**Reading rule** (null 1 = no slowdown; Δ₆ no-effect 0):
- Δ₆ inside the null band, or |Δ₆| < 0.05 ⇒ site 6 is not a driver.
- Δ₆ ≥ 0.10 with the paired CI excluding 0 and outside the null band ⇒ material ⇒ propose the site-6 rate check.
- S₃ at cap 5 with a CI reaching 0.9 ⇒ the measured slowdown is largely a site-6 effect.
- > 50% of tapes at the grid top ⇒ S₃ at cap 5 is a lower bound: report it, do not interpret.

**Follow-up only if material (outline, NOT proposed).** A per-site write-rate check.
- For each step k → k+1 (k = 1..5), among entries with room for a (k+1)-th write: the observed share that advanced, against the
  Poisson prediction at the tape's μ̂.
- That gives a site-specific rate ratio h_{k+1} (1 = the site writes like the others), per day.
- Is h₆ < 1, and is it lower at day 45 than at day 10?

**Cost.** `src/66_cap5.py` reuses `src/63`/`37`'s fit (≈ 5 min) + the null simulation (≈ 100 small refits). `-p cpu`. JSON + figure
committed; per-tape table gitignored.

### RESULT (2026-11-18): Step 6C — capacity capped at 5. Site 6 is NOT a driver of the slowdown (own capacity: Δ₆ = −0.009)

`src/66_cap5.py` (1 min 4 s, 2.4 GB) → `results/cap5_summary.json`, `results/cap5_pertape.tsv.gz` (gitignored),
`figures/q0_6C_cap5.png` (labels offset in a `--fig-only` redraw from the saved JSON; no number changed). Run as proposed.
- **Gate:** cap-6 point estimates reproduce Stage 3 (R3, R4) exactly (deviation 0).
- ⚠ Disclosed design detail: the pooled-mice bootstrap draws each mouse's units separately (stratified), whereas `src/63` drew
  once over the stacked units. The cap-6 CIs therefore differ slightly from Stage 3's (e.g. own-capacity S₃ [0.360, 0.433] in
  both; S₂ [0.433, 0.745] vs [0.435, 0.707]). Point estimates are identical.

**Reading rule.**
- Δ₆ = S(cap 5) − S(cap 6); no-effect 0; > 0 ⇒ site 6 makes the slowdown look larger.
- |Δ₆| < 0.05 or inside the null band ⇒ not a driver; ≥ 0.10 with paired CI excluding 0 ⇒ material.

**Null band** (hard-wall cap-6 fit simulated ×100, refit at both caps): Δ₆(S₃) −0.002 [−0.004, −0.000];
Δ₆(S₂) 0.000 [−0.002, +0.003].

**Own capacity (primary):**
- S₃ 0.391 → 0.382 [0.350, 0.425], **Δ₆ −0.009 [−0.015, −0.002]**.
- S₂ 0.537 → 0.528 [0.427, 0.727], Δ₆ −0.009 [−0.027, +0.007].
- Per mouse, Δ₆(S₃) −0.009 / −0.015 / −0.017.
- No tape at the grid top.
- ⇒ **Not a driver by the rule** (|Δ₆| < 0.05). The shift is just outside the null band but tiny, and NEGATIVE: if anything, site 6
  makes the slowdown look very slightly SMALLER.
- **The site-6 write-rate follow-up is not triggered.**

**Hard wall (for comparison):**
- S₃ 0.243 → 0.297 [0.286, 0.332], Δ₆ +0.054 [+0.045, +0.091].
- S₂ 0.437 → 0.484, Δ₆ +0.047 [+0.018, +0.120].
- Per mouse, Δ₆(S₃) +0.055 / +0.145 / +0.063.
- ⇒ On the 0.05 line, not material.
- **Why the hard wall moves and own capacity does not.** Capping at 5 re-scores every 5-site closed-short tape (m = d = 5), the most
  common truncated length, from "stopped at 5" to "full". That is part of the own-capacity correction leaking in through the cap,
  not a site-6 effect. Once truncation is handled (own capacity), removing site 6 changes nothing. Mouse2, the mouse with the most
  closed-short tapes (48%), moves most under the hard wall (+0.145).

**Interpretation, NOT tested.** The earlier "site 6 is anomalous" signal (Mouse3 per-tape fit: 2.09× the expected tapes stopping at
depth 5, 2026-09-15) was read under a 6-site hard wall. It is plausibly the 5-site closed arrays rather than a slow 6th write. Site
6's elevated q (insert composition) is a separate matter and is untouched.

**Bears on recorded numbers.** None move. The first-estimate S₃ ≈ 0.39 stands. The "illusion" list loses site 6. Remaining: silent
dead ends, a non-editing cell subpopulation (Step D), the time origin, depth recovery.

### NOTE (2026-11-18): the bulk in-vitro amplicon series — availability and what it could add (no compute)
**Availability (checked 2026-11-18).**
- Not on disk: a targeted search of `/data1/choij10/jihye` and `/data1/choij10/justin` for amplicon files finds only an unrelated
  ENGRAM synTAPE file.
- The files `0_BulkAmplicon/TAPE_Amplicon_Global_Summary.csv` (per-site insertion %, days 17/24/31/38/45) and
  `TAPE_Amplicon_Detailed_Counts.csv` ("per-TargetBC record", schema not documented; Step8a lists it as an input but does not read
  it) are deposited under GEO GSE339406, which is private under review (Justin confirms; no public release shown).
- In hand from Park's repo (`demo/tree_input/clock/clock_params.json`): only the five raw all-tape means,
  3.641 / 4.062 / 4.324 / 4.406 / 4.549 filled sites per tape at days 17 / 24 / 31 / 38 / 45. Their weekly increments
  (+0.42 / +0.26 / +0.08 / +0.14) are pooled means under the cap and truncation, so they cannot be read as rates.
- Assay type: the notes record the bulk CLONE frequencies as gDNA (§H.9, item 6). That the TAPE amplicon is also gDNA is likely but
  not confirmed from the Methods.

**What it could add, if the files arrive.**
- (i) The only in-vitro time course across days 17–45. Within-bulk speed ratios (e.g. days 17–31 vs 31–45) need no cross-assay
  calibration. Compared with the mice, they would separate a time-dependent slowdown from a host-specific one (Q0 part iii).
- (ii) An independent, probably gDNA, readout. No RNA lag, no transcription-linked capture, no zero truncation (unedited tapes
  visible), and silenced integrations still counted. So several "illusion" candidates (depth/recovery, a non-editing subpopulation
  hidden from scRNA) would be checked by a different measurement.
- (iii) If the per-TargetBC file carries structures with array length: per-tape own-capacity fits at five timepoints.

**What it cannot add.**
- Anything before day 17: the day 0–10 denominator still comes from the single-cell day-10 anchor (cross-assay; Park's f_rescale).
- Cell, clone or within-cell structure.
- PCR without UMIs (probably) favours short amplicons, i.e. closed-short arrays.
- The parallel culture is a third population.

⇒ Worth the GEO reviewer-token request (already the recommended single ask, `pipeline_trace.md` top box). Ask also for the
Detailed_Counts schema.

### NOTE (2026-11-18): a separate HEK293T time-recording experiment on disk — a possible in-vitro time course for Q0 (looked at, not used)
`/data1/choij10/jihye/Cancer_Lineage/20250331_JY250107_293T_cAMP/` (646 G, read-only). Its configs point to an original home at
`/data1/choij10/jihye/Time-Recording/…`. **Not part of the Park metastasis data; unpublished.**
- **Design** (from `multi_config_JH250722A{1,2}`): two 10x captures, each multiplexed with CMOs into 10 samples: D0_bg, then D7, D14 and
  D21, each as bg / R1 / R2. Reading "bg" as background and R1/R2 as replicate treated arms (cAMP, from the directory name) is an
  inference, not confirmed.
- Earlier pilot captures (JY250107C1/C2, JH250611A1/A2) test TAPE capture and enrichment.
- **Contents:** Cell Ranger count/multi runs, fastqs, CMO counts, a Seurat pipeline, and per-sample per-cell TAPE tables
  (`TAPE_analysis/*_multi_TAPE_allCellBC_ins-corr_monomer-corr_fx-filter_PJH.csv`).
  - Columns: `cBC, TargetBC, monomer_num, ins_count, n_reads, n_UMI, note`, i.e. depth d and array length m per molecule.
  - **No insert identities.**
- ⚠ **A different recorder construct.** Monomer `TCGCCGGAGCTGAG` vs Park's `TGATGGTGAGCACG`; different target flanks. Different cell
  line (293T vs H1299).
- **Why it may matter for Q0.** It is a single-cell in-vitro time course (days 0 / 7 / 14 / 21) with a background arm. The own-capacity
  clock could be fitted at four timepoints with no host, testing whether editing speed falls with time in vitro. The D0 sample bears on
  the time origin (any edits at day 0?).
- **Caveats:** different construct, cell line and possibly induction scheme; unpublished. Read permission covers this directory, but
  using it in an analysis should be cleared with Jihye Park first.

### NOTE (2026-12-04): the bulk in-vitro amplicon series IS ON DISK — inventory, provenance from the manuscript, and a parser defect in Park's own bulk pipeline (no compute)

Justin obtained the series; it sits at `data/in_vitro_bulk/` (510 MB, gitignored). **This supersedes the availability half of
"NOTE (2026-11-18): the bulk in-vitro amplicon series"** (which recorded it as absent, GEO GSE339406 private). The "what it could add"
half of that note stands, with the amendments below.

#### 1. Inventory

| file(s) | content |
|---|---|
| `TAPE_Amplicon_Global_Summary.csv` | 5 rows, days 17/24/31/38/45: `core_seq_count` + `Site1–6_insertion(%)`. **These are the five bulk points in Park's `clock_params.json`.** |
| `InVitroParallel_Week{1..5}_TAPE_counts.csv` | ⭐ the per-TargetBC detailed counts — the file recorded as missing. Columns `TargetBC, Site1..6, n_reads, monomer_num, note`; 6,338–166,566 rows. Week *i* = day 17/24/31/38/45. |
| 5 paired FASTQs | the raw reads, 2×149–151 nt |
| `20260527_FigS1_In Vitro Parallel_InsertionFraction_PJH.ipynb` | ⭐ the complete generating parser: FLASH merge → monomer sliding window → per-TargetBC counts → the summary |
| `In-vitro-parallel_TAPE.zip` | 96 MB, apparently the same CSVs; not unpacked |

**Structural facts (cheap probes, no fit).**
- **165 of the 166 single-cell TargetBCs appear at all five timepoints.** Same construct pool ⇒ per-tape rates are directly comparable
  with `37`'s single-cell fits.
- `monomer_num` is present ⇒ the Step 1M / Step 1c truncation apparatus transfers unchanged.
- **Unedited tapes are present** (e.g. a `monomer_num = 5` row with all six sites empty) ⇒ **no depth-0 censoring**. Every single-cell
  fit in this project has been zero-truncated; the bulk series is not. This is a genuinely new constraint, not a repeat of one.
- ⚠ **Read depth varies 28× across timepoints**: `core_seq_count` 93,785 / 11,278 / 6,522 / 170,836 / 181,181 at days 17/24/31/38/45.
  Day 31 is ~8 clean reads per tape and may not support per-tape work at all.
- ⚠ **38% of day-45 rows carry `note = TARGETBC_LEN;`** (TargetBC not 10 nt). Clean-barcode reads are ~62% of `core_seq_count`
  (87,968 / 8,564 / 5,458 / 105,765 / 111,297 at the five days). Needs an explicit handling rule before per-tape work.
- `monomer_num` ≥ 7 on 2.7% of day-45 rows (window over-counting); `monomer_num = 1` (wholly unparsed) on 11 rows ⇒ bulk parsing is clean.

#### 2. Provenance, from the manuscript METHODS (`refs/metastasis_lineage_recording.pdf` pp. 41–42, 46)

⭐ **The series is gDNA.** *"For in vitro parallel samples, genomic DNA was extracted … using the Wizard Genomic DNA Purification Kit
(A1620, Promega) … Using 2 µg of genomic DNA as input, the Tape sequence was amplified with primers 'Tape_amp_fwd' and 'Tape_amp_rev'
and PrimeSTAR GXL Polymerase … 23 cycles … All amplicons were then indexed by 12 cycles of PCR and sequenced on the Illumina MiSeq
platform."* This **confirms** the guess marked "probably gDNA" in the 2026-11-18 note. Consequences:
- ✅ **No RNA lag** — the mechanism behind the prefix / one-edit rule is absent by construction.
- ✅ **No transcription-linked capture** — the capture-in-the-distance confound (§H.9; recovery odds ×8.6 per SD of log total counts)
  does not apply to this series at all.
- ⚠ **No UMIs** ⇒ `n_reads` is a read count, not a molecule count, and PCR duplicates are not collapsed (35 cycles total).
  Template complexity is large relative to reads — 2 µg of human gDNA ≈ 3.0×10⁵ cell-equivalents ≈ 5×10⁷ tape templates against ~10⁵
  reads — so uniform amplification would give almost no duplicates. **Jackpotting is therefore a risk to check, not a certainty.**
- ⚠ **PCR favours short amplicons.** A fully-edited 6-site array is ~42 nt longer than an unedited one, so length bias would deplete
  deep tapes and bias $\hat\mu$ **down**, more at late days. Same direction as the four mechanisms already listed (0-PIPE).

⚠⚠ **Batch is confounded with time: three sequencing runs, split exactly where the depth jumps.** From the FASTQ headers:

| days | instrument / flowcell | read length | depth |
|---|---|---|---|
| 17 | MiSeq `M02620` run 30, FC `LV73N` | 151 | 93,785 |
| 24, 31 | MiSeq `M02620` run 35, FC `LYF95` | 149 / 150 | 11,278 / 6,522 |
| **38, 45** | **`SH00316`, FC `BWR98012`** (not MiSeq; 8+8 dual index) | 151 | 170,836 / 181,181 |

**The two points that pin the clock's asymptote come from a different instrument and a 26× deeper run than the three that pin its
rise.** Library-prep dates cluster the same way (`20250209`, `20250304` ×2, `20250318` ×2). The METHODS say MiSeq for all of it, which
is not what the headers show. This is a candidate confound for $A$ specifically, and it was not available before the FASTQs arrived.

⭐⭐ **The bulk series is not a side check — it sets the clock's shape over days 17–45.** METHODS p. 46: *"Editing data from the
bulk-amplicon series from day 17 to day 45 were rescaled onto the single-cell scale by a single multiplicative factor fit jointly with
A and tau."* That factor is `f_rescale = 1.0839`. The single-cell anchors are days 10, 24 and 45; everything between days 17 and 45 is
bulk. ⇒ **anything that moves the bulk series moves $A$ = 4.9553 and $\tau$ = 10.7089 directly.**

#### 3. ⭐⭐ The defect: Park's bulk parser makes the same truncation error we corrected in Step 1c

In the notebook's `process_single_sequence`, after the monomer window has found `monomer_num − 1` monomers:

```python
btwn_monomers  = re.split('|'.join(...), tape)          # yields exactly monomer_num pieces
ins_site_list  = [btwn_monomers[i] if i < len(btwn_monomers) else '' for i in range(MAX_RECORD_NUM)]
```

Sites beyond `monomer_num` are filled with `''` (**empty string**), not `'NA'`. `'NA'` is emitted only when *no* monomer matched at all.
Downstream the accumulator reads

```python
if seq != "NA":  cov[idx] += n_reads          # 'reached this site'
if seq != "":    ins[idx] += n_reads          # 'wrote at this site'
```

so **a tape that physically ran out of units is scored as a tape that had room and did not use it** — exactly the hard-wall (F0)
error. In `TAPE_Amplicon_Global_Summary.csv` it is blunter still: the denominator is `core_seq_count`, i.e. every read at every site,
regardless of array length.

**Direction and precedent.** On the single-cell tables the same correction (F0 → F1, own capacity) moved $S_3$ — the median tape's
day 10–45 write speed as a fraction of its day 0–10 speed, null 1 — from 0.243 to 0.391, and raised fitted $\mu$ throughout. Here it
would raise the deep-site insertion fractions at every timepoint, by more at late days where closed-short tapes are commoner.
⇒ **$A$ (editing asymptote, edits/tape) and $\tau$ (deceleration timescale, days) are both expected to move, $A$ up and $\tau$ down.**

⚠⚠ **Two manuscript claims rest on the uncorrected reading.**
1. p. 3: *"accumulated an average of around 254 insertions per cell over 7 days of editing, with **fewer than 1.4% of 6-site arrays
   saturating**"*. "Saturating" there means all six sites filled. A closed-short tape has no capacity left either, and Step 1M measured
   closed-short at **37–57% of edited entries at day 45**. If those carry no remaining capacity, true saturation is far above 1.4%.
2. p. 4: *"insertions accumulated each week **without saturating** (Supplementary Figure 1d)"*. Under truncation the accumulation would
   be carried by a shrinking pool of still-open tapes, which is a different mechanism from the one claimed.

**Neither is yet measured on this data, and no number of ours moves.** These are untested predictions about Park's numbers.
Mark ⚠ and do not quote until Step 1B runs.

#### 4. What this series can and cannot do for Q0

**Can.** (i) Saturation: an independent truncation measurement at five timepoints with unedited tapes visible and no zero truncation.
(iv) Host vs time: a clean calendar series in vitro over exactly days 17–45, free of RNA lag and transcription-linked capture.
Per-tape rates cross-checked against `37` on the shared 165 tapes. And, because the generating code is here, the whole thing is
reproducible from FASTQ with our own scoring.

**Cannot.** Nothing before day 17 — the day 0–10 denominator still comes from the single-cell day-10 anchor, so the steepest quarter of
Park's clock remains extrapolation (0-PIPE correction (i) stands). No cells, clones or lineages ⇒ nothing for Step D, per-cell rate
variation or division counts. It is a *parallel* flask, a third population, not the culture that entered the mice. Day 31 may be too
thin to use.

#### 5. Also found in the manuscript (bears on Step D and the edit-time framing, recorded here to avoid a second read)

p. 37 (Limitations): *"Because the recorder is read out by amplicon capture that scales with transcriptional output, it cannot reach
the large transcriptionally-low, **non-proliferative** cell population that pervades every site … so the lineage reconstruction here is
**limited to the actively proliferating cells**."* p. 54 gives the non-recovered cells ~10× lower total RNA, ~5× fewer genes, and a
**cycling fraction of 34% vs 46%** (share of cells in S or G2M; no-difference value would be equal shares).
⇒ Park already concedes that the recovered population is selected for proliferation. This cuts both ways for the division-coupling
question: it means any per-cell rate spread we measure in the single-cell data is **truncated from below**, so a null result in Step D
would be weak evidence, while a positive one is conservative.

#### 6. Next

**Step 1B (own-capacity re-scoring of the bulk series) is the first thing to do here** — cheap, and it bears on $A$ and $\tau$, which
are used throughout the manuscript. It needs its own proposal under the gate.
**Two questions for Jihye Park**, both changing how Step 1B is read: (a) the passaging schedule for the parallel flask over days 17–45
(whether division rate was steady — this decides whether the series can separate time from division rate at all); (b) why days 38/45
were sequenced on a different instrument, and whether the three runs are otherwise comparable.

### PROPOSAL (2026-12-04): Step 1B — re-score the bulk in-vitro series at each tape's own capacity, and refit Park's clock constants $A$ and $\tau$

#### 1. The question

**Does reading each bulk tape at its own capacity move Park's published clock constants $A$ = 4.9553 edits/tape and
$\tau$ = 10.7089 days — and if so, does the resolution budget or any dated claim change?**

What turns on it:
- **Moves materially** ⇒ every calendar date in the manuscript is read off a mis-specified clock, and the resolution budget
  (currently: 62% of the record spent before the cells enter a mouse, 2.7% in the last quarter) is wrong. That is a correction to a
  published number, and it is constructive — we would be handing them the fix, not just the objection.
- **Barely moves** ⇒ the clock is robust to truncation; the single-cell slowdown correction (S₃ 0.24 → 0.39) stands on its own, and
  Q0's remaining weight goes entirely to Step D and the per-cell questions.

Either way it is cheap, and it is the only piece of Q0 that touches a number used throughout the manuscript.

#### 2. The math, written out

**2.0 Symbols.** $t$ day since Cre (day 0 = recording start). $N$ = 6, the designed sites per tape (house register).
$m$ = the array's **observed** unit count for one read (`monomer_num`); $m \le N$ when units have been lost, $m > N$ is a parser
artefact. $d$ = the number of **filled** sites on that read ($0 \le d \le m$). $c$ = **capacity**, the number of sites that tape could
ever fill. $\mu(t)$ = mean **write attempts** per tape by day $t$ (writes·tape⁻¹; this is $\Lambda(t)$ in §S4 notation, written $\mu$
here to match `37`). $E(t)$ = mean **filled sites** per tape (sites·tape⁻¹). $A$ = clock asymptote (edits·tape⁻¹), $\tau$ = clock
deceleration timescale (days). $\varphi$ = Park's bulk→single-cell rescale factor, dimensionless, published as `f_rescale` = 1.0839
(⚠ renamed from $f$, which the house register reserves for functions).

**2.1 What one bulk read is.** gDNA amplicon, so one read is one tape molecule from one cell. The parser reports $m$ and the six site
strings; $d$ = how many of those strings are non-empty. A read is therefore the pair $(m, d)$.

**2.2 What Park computes.** The Global Summary's `Site_i insertion(%)` is $\mathrm{ins}_i / \texttt{core\_seq\_count}$: the share of
**all** reads with something written at site $i$. Summing the six shares gives the mean number of filled sites per read, because
summing "is site $i$ filled?" over $i$ counts the filled sites one at a time:

$$E(t) \;=\; \sum_{i=1}^{6} \frac{\mathrm{ins}_i}{\texttt{core\_seq\_count}} .$$

Checked by hand on the delivered file: day 45 gives $95.77+92.24+88.47+80.76+64.35+33.30 = 454.89\% = 4.549$, exactly the bulk raw
mean in `clock_params.json`. Day 17 gives 3.641. ✓ So $E$ is reconstructed, and G1 below is a real gate.

**2.3 Where it goes wrong.** A read with $m = 3$, $d = 3$ sits in the denominator at all six sites and contributes to the numerator at
three. It is counted as *a tape that had six chances and used three*. It was a tape that had three chances and used all three. Under
Park's bookkeeping the empty sites 4–6 are indistinguishable from room left over, because the parser writes them as `''` (reached,
unwritten) rather than `NA` (not there) — §3 of the 2026-12-04 inventory note.

**2.4 The estimator.** Model the writing as a Poisson process along the tape: by day $t$ a tape has attempted
$X \sim \mathrm{Poisson}(\mu(t))$ writes, and fills sites in order until it runs out of room, so the observed depth is
$D = \min(X, c)$. Then

$$\Pr(D = d) = \begin{cases} \dfrac{\mu^{d} e^{-\mu}}{d!} & d < c \quad\text{(the tape stopped with room left ⇒ exactly } d \text{ writes)}\\[2ex] \displaystyle\sum_{j \ge c} \dfrac{\mu^{j} e^{-\mu}}{j!} & d = c \quad\text{(the tape is full ⇒ \emph{at least} } c \text{ writes)} \end{cases}$$

and $\hat\mu(t)$ is the maximum-likelihood value over the pooled reads of that timepoint. **The whole correction lives in $c$:**

| scoring | capacity $c$ | what a read with $m=3,\,d=3$ says |
|---|---|---|
| **F0** (Park's, hard wall) | $6$ for every read | "exactly 3 writes" — and at $\mu \approx 7$ that is very unlikely, so it drags $\hat\mu$ **down** |
| **F1** (own capacity) | $\min(m, 6)$ | "**at least** 3 writes" — no information claimed beyond what the tape could record |

This is `37`/`src/63`'s machinery with two changes: **capacity comes from $m$ in the data** rather than from a global constant, and
**there is no zero-truncation** — bulk gDNA sees unedited tapes ($d = 0$), which the single-cell tables never could. Removing the
zero-truncation apparatus is itself a simplification worth having.

**2.5 The clock refit — what it actually does.** Park fits

$$E(t) \;=\; A\left(1 - e^{-t/\tau}\right)$$

to **six points with three free parameters** $(A, \tau, \varphi)$: the five bulk days (17/24/31/38/45), each multiplied by $\varphi$ to
put them on the single-cell scale, plus the single-cell day-10 anchor $E(10) = 3.028$. The single-cell day-45 value 4.416 is **held
out** and used only for validation (METHODS p. 46). I verified this reconstruction by hand: at $t = 17$ the published curve gives
3.942 against $3.641 \times 1.0839 = 3.946$; at $t = 10$ it gives 3.007 against the anchor 3.028. ⇒ three residual degrees of freedom,
a thin fit, and $A$ is set almost entirely by the two latest bulk points.

Intuitively the two constants do different jobs. **$\tau$ is how fast the curve bends** — small $\tau$ means the tape does most of its
writing early. **$A$ is where the curve flattens out** — the depth a tape approaches if you waited forever. A clock reads a date by
inverting: given a depth $d$, the day is $t = -\tau \ln(1 - d/A)$. Its sensitivity is $dt/dd = \tau/(A - d)$ days per edit·tape⁻¹,
which blows up as $d$ approaches $A$ — the reason late dates are imprecise (15.4 / 51.7 / 144 days per edit·tape⁻¹ at days 21/34/45).

⚠⚠ **$A$ does not mean the same thing under the two scorings, and this must be said whenever $\Delta A$ is quoted.** Under F0 the
6-site ceiling is *outside* the model, so $A$ absorbs both genuine deceleration of writing **and** tapes running out of room. Under F1
the ceiling is *inside* the likelihood, so $A$ measures deceleration alone. The write process itself has no asymptote: if $\lambda > 0$
forever, $\mu$ grows without bound. So an $A$ that stays finite under F1 is evidence of **real** deceleration, and that is the
scientifically interesting outcome, not an inconvenience.

**2.6 Separating two changes.** Going from Park's number to ours changes two things at once — the estimator ($E$, mean filled sites →
$\hat\mu$, MLE write attempts) and the capacity ($6 \to m$). Fit the clock three times to keep them apart:

| fit | input series | isolates |
|---|---|---|
| **P** | $E(t)$, Park's own | the gate: must return $A$ = 4.9553, $\tau$ = 10.7089, $\varphi$ = 1.0839 |
| **F0** | $\hat\mu(t)$ at $c = 6$ | the **estimator** change alone |
| **F1** | $\hat\mu(t)$ at $c = \min(m,6)$ | the **truncation** correction, read as F1 − F0 |

**2.7 The day-10 anchor.** The primary fit keeps Park's anchor $E(10) = 3.028$ unchanged, so that exactly one thing differs between P
and F1. A secondary fit substitutes our own day-10 value computed on the same pooled basis from the refined Initial table under F1.
Report both; the gap between them says how much the anchor (single-cell, zero-truncated, a different assay) is carrying.

#### 3. What could make it wrong

**Defeated by the design.** The capacity mislabelling itself — we re-score from the per-read records, where $m$ is recorded, so no
inference is needed about which tapes were truncated.

**NOT defeated, in order of how much they threaten the answer.**

1. ⚠⚠ **Batch, and I want to be plain that it cannot be corrected here.** The three sequencing runs are {day 17}, {days 24, 31},
   {days 38, 45} — every timepoint sits in exactly one run, so **a batch effect is perfectly confounded with time and is not
   identifiable from these five points. No correction is possible, and none is proposed.** What *is* possible is bounding its
   leverage: refit with the day-38/45 batch dropped and see how far $A$ moves. That asks "is the asymptote a property of the data or
   of the last run?", which is answerable; "what is $A$ net of batch?" is not. If someone later wants the latter, it needs a
   re-sequenced sample, not a model.
2. ⚠ **PCR length bias.** A fully-edited 6-site array is ~42 nt longer than an unedited one, and 35 cycles of PCR favour short
   products. If truncated arrays are over-represented, the F1 correction is **too large** and our $A$ is biased **up**. Not correctable
   without a length-matched spike-in. Partial diagnostic: does the $m$ distribution differ between the two instruments at matched
   depth? Does it differ between high- and low-coverage tapes within one sample?
3. ⚠ **No UMIs.** 35 cycles without molecular barcodes; template complexity is high (~5×10⁷ tape templates against ~10⁵ reads), so
   duplicates should be rare under even amplification, but jackpotting would distort the depth histogram. Diagnostic: is the read
   count per unique $(\mathrm{TargetBC}, \text{pattern})$ consistent with multinomial sampling, or heavy-tailed?
4. ⚠ **Three inclusion choices** that Park makes implicitly, each tested as a sensitivity: the 38% of rows with a malformed TargetBC
   (`TARGETBC_LEN;`), the 2.7% with $m \ge 7$ (parser over-count), and the wholly unparsed rows. Park's `core_seq_count` includes all
   three; we reproduce that for the gate and then vary it.
5. ⚠ **Day 31 is thin** (6,522 reads). Its sampling error enters a six-point fit directly.
6. ⚠ **The parallel flask is a third population** — not the pool that entered the mice, not the subclone colonies. Unchanged by this
   analysis; restated so the result is not over-read.

**Abandon criteria, set now.**
- **G1 fails** (the Week tables do not reproduce `TAPE_Amplicon_Global_Summary.csv`) ⇒ our reading of Park's accumulator is wrong.
  Stop; do not re-score.
- **G2 fails** (the six-point fit does not return $A$ = 4.9553, $\tau$ = 10.7089, $\varphi$ = 1.0839 to 3 decimals) ⇒ we do not know
  Park's fitting procedure and cannot claim to have moved his constants. Stop, record the discrepancy, ask.
- **Batch leverage exceeds the correction** — if dropping the day-38/45 batch moves $A$ by more than the F1 − F0 difference does, then
  **abandon the claim that truncation moves $A$** and report instead that $A$ is not identified by this series. That is a different
  headline, not a reinterpretation of the same one.

#### 4. The output

**Table 1 — the three fits.** One row per fit; placeholder numbers.

```
fit                               A (edits/tape)   tau (days)   phi      held-out d45 single-cell:  resolution budget, % of record
                                                                         predicted vs obs 4.416     d0-3 / 3-10 / 10-21 / 21-34 / 34-45
P   Park's E, capacity 6 (GATE)      4.9553          10.7089    1.0839        4.88  vs 4.416         24.8 / 36.8 / 25.6 / 10.0 /  2.7
F0  MLE mu-hat, capacity 6           x.xxxx          xx.xxxx    x.xxxx        x.xx  vs 4.416         xx.x / xx.x / xx.x / xx.x / xx.x
F1  MLE mu-hat, capacity min(m,6)    x.xxxx          xx.xxxx    x.xxxx        x.xx  vs 4.416         xx.x / xx.x / xx.x / xx.x / xx.x
F1  + our own day-10 anchor          x.xxxx          xx.xxxx    x.xxxx        x.xx  vs 4.416         xx.x / xx.x / xx.x / xx.x / xx.x
F1  minus the day-38/45 batch        x.xxxx          xx.xxxx    x.xxxx           --                  xx.x / xx.x / xx.x / xx.x / xx.x
```

**Table 2 — what it does to a date.** Reading a clock requires the depth on the same scale as the clock, so each row reads its own
series. Index: the depth at the 50th and 80th percentile of that scoring's day-45 distribution.

```
fit        depth at d45 p50   implied day    depth at d45 p80   implied day
P              4.549             xx.x            x.xxx             xx.x
F0             x.xxx             xx.x            x.xxx             xx.x
F1             x.xxx             xx.x            x.xxx             xx.x
```

**Figure `q0_1B_bulk_clock.png`**, T2 style, two panels.
(a) The five bulk points and the day-10 anchor on a day axis (0–50), with the three fitted curves; $y$ = writes or filled sites per
tape (0–8); the held-out day-45 single-cell point marked as an open circle; the three sequencing batches shaded behind the $x$-axis.
(b) The resolution budget as a stacked bar per fit — the share of the day 0–45 record spent in each of the five windows.

**The reading rule.**
- **No effect:** $\Delta A = 0$, $\Delta\tau = 0$, budget unchanged at 24.8 / 36.8 / 25.6 / 10.0 / 2.7%.
- **Direction if truncation matters:** $A$ **up** and $\tau$ **down** (writing is faster and less saturating than fitted), and the
  budget shifts **later** — the day 34–45 share rises above 2.7%.
- **Decisive:** the day 34–45 share of the record rises above **10%** (from 2.7%), *or* the implied day at the day-45 median depth
  moves by more than **1.5 days**, the stated half-width of the liver-dissemination dates. Either means a manuscript number moves.
- **Marginal:** budget shifts of a few points, or date shifts under 1.5 days ⇒ record the direction, do not claim a correction.
- **Quote $\Delta A$ only with the sentence that $A$ means a different thing under F0 and F1** (§2.5). A large $\Delta A$ on its own is
  not a finding; the budget and the date shift are.

**What this does NOT deliver**, each its own later step: per-tape bulk rates against `37`'s single-cell 165 (Step 1B′); re-reading the
three liver founders' actual depths under F1 (Step 1B-D, needs single-cell work); anything about cells, clones or division.

#### 5. Cost and deliverables

`src/67_bulk_capacity.py` — reads `data/in_vitro_bulk/InVitroParallel_Week{1..5}_TAPE_counts.csv` (29 MB total), runs G1, builds the
three depth histograms per timepoint, fits $\hat\mu$, fits the three clocks, runs the sensitivities. `src/68_bulk_figs.py` — the
figure. Minutes on one core, `-p cpu`, < 4 GB; no FASTQ reprocessing. Outputs `results/bulk_clock_summary.json` (committable
aggregate), `results/bulk_pertape.tsv.gz` (gitignored: TargetBC), `figures/q0_1B_bulk_clock.png`.

**Asks owed to Jihye Park, neither blocking:** the passaging schedule for the parallel flask over days 17–45 (whether the division
rate was steady — this is what decides if the series can separate time from division rate at all); and why days 38/45 were sequenced
on a different instrument from days 17–31.

#### REVISION (2026-12-04, before any run) — Justin: "did the original fit also use the Poisson process?" It did not. Level 1 becomes the headline.

**⚠ Correction to §2 above.** I described the refit as though Park's clock already rested on a model of the writing process. It does
not. Their pipeline is: per-site insertion shares with denominator `core_seq_count` → sum to a mean depth $E(t)$ → least-squares fit
of $A(1-e^{-t/\tau})$ with the rescale $\varphi$. METHODS p. 46: *"mapping a node's cumulative edit depth d, the mean number of
insertions per recovered tape, to a day through a saturating clock."* **The saturating exponential is a descriptive shape fitted to
averages, not a model.** The Poisson-with-censoring model of §2.4 is ours (`37`), introduced in this project.

⇒ §2.4–2.6 as written change **two** things at once: the bookkeeping *and* the estimand (mean filled sites → mean write attempts).
That is more than a correction to their number, and it weakens the "constructive fix" framing that made this step attractive.

**The smaller fix, entirely inside Park's framework.** The defect is a **denominator**. At site $i$, `core_seq_count` includes reads
whose array has no site $i$. The capacity-aware denominator is the number of reads with $m \ge i$:

$$E_{\rm cap}(t) \;=\; \sum_{i=1}^{6} \frac{\mathrm{ins}_i}{\#\{\text{reads with } m \ge i\}}$$

read as *of the tapes that actually had a site $i$, the share that filled it*, summed over sites — i.e. the depth a full-length
6-site array would have reached by day $t$. No writing model, same functional form, same fit, one line of their parser changed.
Their own per-locus output is already written this way (`ins / cov` rather than `ins / core_seq_count`); `cov` is simply mis-counted,
because sites past `monomer_num` are emitted as `''` (covered) instead of `NA` (absent). Fixing that one line corrects both outputs.

**Revised fit ladder** (replaces the table in §2.6; the gate and the abandon criteria are unchanged):

| fit | input series | status | isolates |
|---|---|---|---|
| **P** | $E(t)$, denominator `core_seq_count` | GATE: must return $A$ 4.9553, $\tau$ 10.7089, $\varphi$ 1.0839 | — |
| **L1** | $E_{\rm cap}(t)$, denominator $\#\{m \ge i\}$ | ⭐ **HEADLINE** | the denominator fix alone, inside their framework |
| **L2a** | $\hat\mu(t)$, $c = 6$ | supporting | the estimator change (means → censored-Poisson MLE) |
| **L2b** | $\hat\mu(t)$, $c = \min(m,6)$ | supporting | our full model; says what the corrected curve means mechanistically |

**Why keep L2 at all.** L1 answers "what should your number have been". L2 answers "is the residual flattening real deceleration or
the last of the capacity ceiling" — §2.5's point that the write process has no asymptote of its own, so a finite $A$ under L2b is
evidence of genuine slowdown. Both are wanted; only L1 is a correction to a published value.

**Direction, unchanged.** Conditioning the denominator can only raise the deep-site fractions, by more at late days where truncated
arrays are commoner ⇒ $A$ **up**, $\tau$ **down**, budget shifts **later**. The reading rule of §4 (resolution budget; implied day at
the day-45 median depth; decisive at > 10% for the day 34–45 share or > 1.5 days) applies to **L1**, with L2 reported alongside.
Table 1 gains a row; Table 2 is read per fit as before.

**Cost unchanged** (minutes, one core). ⚠ One scope note: $E_{\rm cap}$ needs $m$ per read, which the Week tables carry, so L1 is
computable from the delivered CSVs without touching the FASTQs.

### RESULT (2026-12-04): Step 1B — both gates PASS; the defect is real and fixing it moves $A$ and $\tau$ just past Park's own CI, but the clock consequences are NOT decisive. ⭐⭐ The surprise: array length is STATIC, so short arrays are constitutive, not write-coupled.

`src/67_bulk_capacity.py` (1 job, `-p cpu`, **40 s**, 1.26 GB) → `results/bulk_clock_summary.json`, `results/bulk_pertape.tsv.gz`
(gitignored); `src/68_bulk_figs.py` → `figures/q0_1B_bulk_clock.png` (JSON only; relaid out twice, no number changed). Run as
proposed, with the REVISION's four-fit ladder.

**Gates.**
- **G1 PASS, exactly.** Our recomputed per-site insertion percentages reproduce `TAPE_Amplicon_Global_Summary.csv` with
  **max |Δ| = 0.00e+00** over all 5 days × 6 sites, and every `core_seq_count` matches. ⇒ our reading of Park's accumulator is right.
- **G2 PASS.** Re-fitting Park's own series returns $A$ = 4.9555 (Δ 0.0002), $\tau$ = 10.7082 (Δ 0.0007), $\varphi$ = 1.0840
  (Δ 0.0001) against the published 4.9553 / 10.7089 / 1.0839 — inside Park's own tolerance (0.01 / 0.01 / 0.005). ⇒ we have their
  procedure: 7 points (5 bulk × $\varphi$ + anchors day 10 Initial 3.028, day 24 Subclone 4.416), 3 parameters, unweighted TRF.
- ⭐ **A free gate also passed:** our refined single-cell tables reproduce Park's published anchors — Initial 3.0585 vs 3.028,
  Subclone 4.4391 vs 4.416 (Park's convention: per-edited-tape, censored at 6). Independent confirmation that our single-cell
  pipeline matches theirs.
- **Structural assertion** (capacity = min(`monomer_num`, 6) is the parser's own convention): **0 reads** out of 562,710 (day 17) and
  1,087,086 (day 45) have a filled site beyond `monomer_num`. ⇒ the L1 denominator is exactly right.

**The series** (per tape; ~51% of reads carry an array shorter than 6 at every timepoint):

```
day   core reads   P: E     L1: Ecap   L2a: mu(c=6)  L2b: mu(c=m)
 17       93,785   3.641     3.943       3.775         4.317
 24       11,278   4.062     4.538       4.319         5.202
 31        6,522   4.324     4.855       4.681         5.825
 38      170,836   4.406     4.899       4.761         5.995
 45      181,181   4.549     5.086       4.971         6.429
```

**The fits** (95% CI = read-level multinomial bootstrap at each timepoint's own depth, n = 500; ⚠ this is counting noise only and is
NOT comparable with Park's published residual-bootstrap CI, which also carries model misfit):

| fit | $A$ (edits/tape) | $\tau$ (days) | $\varphi$ | day 34–45 share of the record |
|---|---|---|---|---|
| **P** Park's scoring (GATE) | 4.9555 [4.9398, 4.9705] | 10.708 [10.618, 10.797] | 1.0840 | 2.72% [2.66, 2.78] |
| **L1** own capacity ⭐ headline | **5.0473** [5.0294, 5.0654] | **11.244** [11.144, 11.347] | 0.9832 | **3.09%** [3.02, 3.16] |
| L2a MLE, capacity 6 | 5.1475 | 11.819 | 1.0276 | 3.49% |
| L2b MLE, own capacity | 5.7349 [5.6879, 5.7800] | 15.130 [14.873, 15.376] | 0.8675 | 5.76% [5.59, 5.92] |
| L1 + our own anchors | 5.3861 | 11.586 | 1.0429 | 3.30% |
| L1 − the day-38/45 run | 5.0486 | 11.246 | 0.9825 | 3.09% |
| P − the day-38/45 run | 4.9257 | 10.531 | 1.0835 | 2.62% |

Park's published CI: $A$ [4.880, 5.044], $\tau$ [10.317, 11.089]. **L1's $A$ = 5.047 sits 0.003 outside their upper limit and
$\tau$ = 11.244 sits 0.16 outside theirs** — i.e. both move just past the edge of Park's own stated uncertainty.

**THE VERDICT, against the reading rule set before the run.**
- Decisive required the day 34–45 share to exceed **10%** (from 2.72%). It reaches **3.09%**. **NOT decisive.**
- Decisive required an implied-day shift > **1.5 d** at matched depth. The largest L1 shift is **+0.88 d** (ρ = 0.9: 23.30 → 24.18 d);
  at ρ = 0.6/0.7/0.8 it is +0.43 / +0.55 / +0.69 d. **NOT decisive.**
- ⇒ **MARGINAL. The defect is real, reproducible and worth reporting to them as a fix, but no dated claim in the manuscript moves.**
  Report the direction; do not claim a correction to the dates.

⚠ **PREDICTION WRONG, recorded.** I predicted "$A$ up, $\tau$ **down**". $A$ rose (+0.092) but $\tau$ rose too (+0.54 d). Reason: the
correction lifts the **late** points proportionally more than the early ones (+8.3% at day 17 vs +11.8% at day 45), so the curve bends
*less* sharply rather than more. The budget consequently shifts later, which was the predicted direction, by the opposite mechanism.

**Batch leverage — the abandon criterion is NOT triggered, contrary to the worry.** Dropping the day-38/45 run moves $A$ by
**+0.0013** under L1 and **−0.0298** under P, both far below the truncation effect (+0.092). ⇒ the truncation effect is not a batch
artefact, and we may report it. ⚠ A clear batch *signature* nonetheless exists: the malformed-TargetBC share jumps 4.6% → 18.2 /
11.5% → 37.3 / 37.7% exactly at the two run boundaries; excluding those reads moves $A$ by only −0.012 (5.0473 → 5.0350). All four
inclusion sensitivities land in $A$ ∈ [5.035, 5.101], $\tau$ ∈ [11.17, 11.55]. Jackpotting is mild (top 1% of patterns hold 3.7–7.3%
of reads).

⚠⚠ **A coherence defect in the headline fit, found after the run — disclosed, verdict unchanged.** Park defines $\varphi$ as putting
bulk (per-ALL-tape) onto the single-cell (per-EDITED-tape) scale, so it is a zero-truncation factor and **must be ≥ 1**. Under L1 with
Park's *uncorrected* anchors it comes out **0.9832 < 1**, which no zero-truncation factor can be: the corrected bulk series and the
uncorrected anchors are not mutually consistent. Correcting the anchors too restores $\varphi$ = 1.0429 > 1 (row "L1 + our own
anchors"). **I am NOT promoting that row to headline after the fact** — the pre-specified headline stays L1. It does not matter to the
verdict: that fit's day 34–45 share is 3.30% and its largest date shift +1.41 d, both still inside the "not decisive" region.
⭐ It does carry one finding: **the anchors are a ~4× bigger lever on $A$ than the bulk truncation fix** (+0.34 vs +0.09).

⭐⭐ **THE UNEXPECTED RESULT: array length is static, so short arrays are CONSTITUTIVE, not write-coupled.**

```
day  run            m=2    m=3    m=4    m=5    m=6  | mean capacity  mean depth
 17  MiSeq run30    1.3%   4.1%  14.3%  30.8%  49.1% |    5.228         3.656
 24  MiSeq run35    1.6%   5.7%  13.3%  30.0%  49.0% |    5.195         4.077
 31  MiSeq run35    1.3%   4.0%  14.2%  31.0%  48.8% |    5.227         4.350
 38  SH00316        0.2%   3.8%  14.6%  33.0%  48.4% |    5.256         4.407
 45  SH00316        0.1%   3.8%  14.5%  33.2%  48.3% |    5.258         4.550
```
(m = min(`monomer_num`, 6) = sites physically present; share of reads.)

Mean depth rises 3.656 → 4.550 sites over the window while **mean capacity does not fall at all** (5.228 → 5.258; if anything it rises
very slightly). Write-coupled unit loss predicts the length distribution shifting left with time. It does not move. The only bin that
changes is m = 2, and it changes **exactly at a run boundary** (1.3/1.6/1.3 → 0.2/0.1%) ⇒ a batch/read-quality artefact, not biology.

Consequences, in order:
1. ⚠⚠ **Step 1M's leading mechanism ("editing-tied unit loss that leaves the tape open") is not supported over days 17–45.** About
   **half of all arrays were already short before day 17 and stay that way.** Not a direct contradiction — Step 1M measured cDNA at
   days 10–45 and a *depth-conditional* short share, this is gDNA, marginal, days 17–45 — but it is strong evidence that the dominant
   source of short arrays is constitutive (synthesis / cloning / piggyBac integration), not recording.
2. ⭐ **It makes the own-capacity correction MORE defensible, not less.** The mark check failed (2026-11-17) because it tests whether
   the loss process is time-independent. A static length distribution is exactly the condition F1 needs. ⇒ the single-cell
   S₃ 0.243 → 0.391 estimate is better supported than "APPROXIMATE" implied, though the single-cell depth-conditional shift is still
   unexplained and the label stands until that is reconciled.
3. ⚠⚠ **A manuscript number is wrong, and this one is directly measured.** "166 TAPE arrays … (996 recordable sites)" assumes 6 sites
   each. Mean capacity is **5.23–5.26 sites ⇒ ≈ 870 recordable sites, 13% fewer than claimed.** Also bears on "fewer than 1.4% of
   6-site arrays saturating": about half the arrays are not 6-site arrays at all.
4. ⭐ **Capacity should be a per-TargetBC property**, fixed and heritable. Testable directly: is the m distribution tape-specific and
   stable across the five days and across the single-cell arms? `results/bulk_pertape.tsv.gz` already carries mean capacity per tape
   per day. ⇒ **Step 1B′, its own proposal.**

**Held-out validation (direction only).** Park's clock predicts $E$(45) = 4.881; our pooled day-45 mice on Park's convention give
**4.981**, i.e. the mice edited slightly *more* than the in-vitro clock predicts (+0.10 edits/tape), not less. Under L1 conventions the
mice give 5.510 against the L1 fit's 4.955. ⚠ The conventions are not matched (single-cell is zero-truncated, bulk is not), so treat
this as a direction, not a measurement. It points away from a host-specific *slowdown* (Q0 part iv, referee R1.2).

**Bears on recorded numbers.** **None of ours move.** Park's $A$ / $\tau$ move by +0.09 / +0.54 under the fix, but below our decisive
thresholds. The "996 recordable sites" claim and the saturation claims (§3 of the 2026-12-04 inventory note) are now measured and are
wrong as stated.

**⇒ NEXT, each its own proposal:** (1) **Step 1B′** — per-tape capacity: is array length a fixed property of each TargetBC, consistent
between bulk and the single-cell arms? This is the one that could reconcile Step 1M. (2) **Step D** (non-editing cells / per-cell rate
dispersion), still the gate on the edit-time framing. (3) Legs 1–2.

### PROPOSAL (2026-12-04): Step 1B′ — is array capacity a fixed property of each TargetBC, and when was it set?

#### 1. The question

Step 1B found that the array-length distribution does not move between days 17 and 45. **Is capacity therefore a fixed property of
each integration — one number $c_z$ per tape, set before recording — or does it vary molecule to molecule within a tape?**

What turns on it:
- **Fixed per tape** ⇒ capacity is a *measurable constant*, not a latent variable. The engine and the simulator take a per-tape
  capacity vector and need **no absorbing "closing" state**; the own-capacity correction (F1) becomes **exact** rather than
  approximate, which would upgrade **S₃ = 0.391** from a first estimate to an estimate; Step 1M's "editing-tied unit loss" dies; and
  "996 recordable sites" is replaced by a measured vector. ⚠ It would also leave the 2026-11-17 **mark-check failure unexplained**,
  which becomes the next thing to chase.
- **Varies within a tape** ⇒ there is a real loss or mixture process, Step 1M survives, F1 stays approximate, and the engine needs a
  loss model before any Park-calibrated run.
- The **clone level** dates it: every cell in the experiment descends from the monoclonal Founder-39 (the line was built and sorted
  *before* the ClonalBC lentivirus at day −11, METHODS p. 40), so all clones share the same 166 integrations. If $c_z$ is identical in
  every clone, length was set during construction; if it differs between clones, it changed during the day −11 → 3 expansion; if it
  differs between cells of one clone, it is still changing during recording.

#### 2. The math

**Symbols.** $z$ = tape (TargetBC), the 165 shared between bulk and single cell. $m$ = sites physically present on one molecule,
$=\min(\texttt{monomer\_num}, 6)$, units **sites**. $d$ = filled sites on that molecule, $0 \le d \le m$, units sites. $c_z$ = tape
$z$'s capacity in sites, if such a constant exists. $\bar m_z(t)$, $\bar d_z(t)$ = read-weighted means over tape $z$ at day $t$.
Levels, outermost first: tape $z$ ⊃ clone $C$ ⊃ cell $i$ ⊃ molecule.

**The model being tested.** Capacity and writing are independent: a molecule of tape $z$ has $c_z$ sites and has attempted
$X \sim \mathrm{Poisson}(\mu(t))$ writes, so $m = c_z$ and $d = \min(X, c_z)$. The alternative that must be excluded first is
**circularity**: that the parser recovers monomers only up to the last insert, so $m$ is a readout of $d$ and "capacity" is depth
wearing a different name. This is not hypothetical — Step 1N abandoned for exactly this ($m = d$ in 85% of edited Mouse3 entries).

**GATE A — the circularity gate.** Over the 165 tapes, regress the change in mean length on the change in mean depth:

$$\Delta \bar m_z \;=\; \bar m_z(45) - \bar m_z(17) \qquad\text{on}\qquad \Delta \bar d_z \;=\; \bar d_z(45) - \bar d_z(17), \qquad \text{slope } \beta .$$

Both are in sites per tape. **$\beta = 0$ is the no-effect value** (length independent of depth, capacity real); **$\beta = 1$ is full
circularity** ($m$ *is* $d$). Depth rose by ~0.9 sites over this window, so the test has leverage. CI from a tape bootstrap (×2,000).
Run the identical regression on single cell (Initial day 10 → mice day 45), where $\beta$ is expected to be **much worse** — that
number is itself worth having, because it says how far single-cell $m$ can be trusted at all.

**GATE B — cross-assay agreement.** Per-tape mean capacity from bulk gDNA against the same from the refined single-cell tables, over
the 165 shared tapes: Pearson $r$ and the regression slope. Different molecules (gDNA vs cDNA), different amplicons, different
instruments, so agreement is not automatic.

**P1 — the variance decomposition (bulk, the primary).** At each day, split the read-weighted variance of $m$:

$$\mathrm{Var}(m) \;=\; \underbrace{\mathrm{Var}_z\!\left[\bar m_z\right]}_{\text{between tapes}} \;+\; \underbrace{\mathbb{E}_z\!\left[\mathrm{Var}(m \mid z)\right]}_{\text{within tapes}}, \qquad R^2_{\rm tape} = \frac{\text{between}}{\text{total}} .$$

In words: **of all the variation in array length, how much is explained by knowing which tape you are looking at?** If every tape has
one fixed length, knowing the tape tells you everything and $R^2 \to 1$; if every tape carries the same mixture of lengths, knowing the
tape tells you nothing and $R^2 \to 0$. The population variance is $\approx 0.75$ sites², so the two cases are far apart.
$R^2$ is bounded above by measurement reliability, so report it **with its ceiling**: the split-half correlation of $\bar m_z$ (reads
split at random within each tape, ×200) and the between-day correlation of $\bar m_z$ across days 17 / 38 / 45.

**P2 — where the variance sits (single cell, the timing).** The nested decomposition of $m$ over tape ⊃ clone ⊃ cell ⊃ entry, per arm,
reported as the share of total variance at each level. Clone-level share $\approx 0$ ⇒ set before the bottleneck.

**P3 — bimodal tapes against the copy calls.** A TargetBC can label more than one physical array (1C′ Tier A, inherited from the clone
founder; K6). Two copies of different lengths give a genuinely bimodal $m$ with no acquired loss at all. **Prediction: the tapes with
bimodal $m$ are the tapes K6 already calls as carrying copies.** Score bimodality by the dip in the $m$ histogram (mass at the modal
$m$ minus mass at the second mode, with a count floor), and report the overlap and the enrichment against unimodal tapes.
Agreement validates both; a bimodal tape with no called copy is a new finding.

#### 3. What could make it wrong

**Defeated.** Circularity (Gate A, pre-set and decisive). Cross-assay incomparability (Gate B). Copies inflating within-tape variance
(P3; $R^2$ reported with and without the copy-called tapes).

**NOT defeated.**
1. ⚠ **PCR and sequencing error** add within-tape variance and so push $R^2$ **down**. Bounded, not removed, by the split-half ceiling.
2. ⚠ **Batch.** The $m = 2$ bin moved at a run boundary (1.3/1.6/1.3 → 0.2/0.1%). Report $R^2$ with and without $m \le 2$, and the
   between-day correlations **within** a run (days 38 vs 45, same flowcell) as well as across runs.
3. ⚠ **Length-biased PCR** could depress long arrays unevenly across tapes. It would have to act *differently per tape and per day* to
   fake a stable per-tape capacity, which is a strain — but it is not excluded.
4. ⚠ **Thin days.** Days 24 and 31 give ~8 reads per tape; per-tape work uses days 17, 38, 45 only.
5. ⚠ **A fixed $c_z$ is not the only way to get a high $R^2$** — a tape-specific *loss rate* that had already run to completion before
   day 17 looks identical. This design cannot separate "never lost units" from "lost them all before day 17". Only an earlier
   timepoint could, and there is none. **State this limit in any write-up.**

**Abandon criteria, set now.**
- **Gate A: $\beta \ge 0.5$ in bulk ⇒ STOP.** $m$ is largely a readout of depth, Step 1B's static-capacity conclusion is circular, and
  it must be **withdrawn** from the record — not reinterpreted. (Step 1B's clock numbers are unaffected; the L1 denominator does not
  depend on this.)
- **Gate B: $r < 0.5$ ⇒ do not run P2.** Report the disagreement and diagnose which assay is measuring something else.
- If $R^2$ lands between 0.3 and 0.7 with a reliability ceiling near 1, the answer is "partly both" ⇒ report the split and do **not**
  upgrade S₃.

#### 4. The output

**Table 1 — the gates.** Placeholder numbers.

```
gate                                            statistic                    value [95% CI]      threshold        verdict
A  circularity, bulk d17->d45                   slope b of dm_z on dd_z      0.xx [ , ]          STOP if >= 0.50   PASS/STOP
A' circularity, single cell d10->d45            slope b                      0.xx [ , ]          (diagnostic)      --
B  bulk vs single-cell per-tape capacity        Pearson r (n = 165)          0.xx                proceed if >= 0.5 PASS/STOP
```

**Table 2 — where the variance in array length sits.** Reading rule immediately above it: *of all the variation in array length, the
share explained by knowing which tape it is. 0 = tape identity tells you nothing; 1 = capacity is a fixed per-tape constant.*

```
                                      total Var(m)   R2_tape   reliability ceiling   R2 excl. copy-called tapes
bulk day 17                              0.xx          0.xx           0.xx                    0.xx
bulk day 38                              0.xx          0.xx           0.xx                    0.xx
bulk day 45                              0.xx          0.xx           0.xx                    0.xx

single cell, variance share by level:   tape      clone|tape     cell|clone      entry|cell
  Initial (day 10)                      0.xx         0.xx           0.xx            0.xx
  Mouse1 / 2 / 3 (day 45)               ...
```

**Figure `q0_1Bp_capacity_identity.png`**, four panels.
(a) Gate A: scatter of $\Delta\bar m_z$ against $\Delta\bar d_z$, one point per tape, with the fitted slope, the $\beta = 0$ line and
the $\beta = 1$ line drawn for reference.
(b) Gate B: bulk against single-cell per-tape mean capacity, 165 points, with the identity line.
(c) P1/P2: stacked bars of the variance shares by level, bulk and each single-cell arm.
(d) P3: $m$ histograms for six example tapes — three called as carrying copies, three not — on a common axis.

**The reading rule.**
- **Capacity is a fixed tape property** iff Gate A passes **and** $R^2_{\rm tape} \ge 0.7$ at a reliability ceiling $\ge 0.9$, **and**
  the single-cell clone-level share is $\le 0.05$. ⇒ adopt a per-tape capacity vector in the engine and simulator; upgrade S₃ = 0.391
  from APPROXIMATE; replace "996 recordable sites".
- **A real loss process exists** iff $R^2_{\rm tape} \le 0.3$, or the cell-within-clone share exceeds 0.2. ⇒ Step 1M survives, F1 stays
  approximate, the loss model is needed.
- **Marginal** in between: report the split, change nothing.
- Quote $R^2$ **always with its reliability ceiling and its total variance** — an $R^2$ of 0.6 against a ceiling of 0.65 and against a
  ceiling of 0.99 mean opposite things.

#### 5. Cost and deliverables

`src/69_capacity_identity.py` — per-tape $m$ histograms from the five Week CSVs (29 MB; src/67 did the same pass in 40 s) and from the
five refined single-cell tables; gates, decompositions, bootstraps. `src/70_capacity_figs.py` — the figure from the JSON.
Minutes on one core, `-p cpu`, < 24 GB. Outputs `results/capacity_identity.json` (committable aggregate),
`results/capacity_pertape.tsv.gz` (gitignored: TargetBC), `figures/q0_1Bp_capacity_identity.png`.

### RESULT (2026-12-04): Step 1B′ — Gate A passes, Gate B fails, and the answer is NO. Capacity is **not** a fixed property of the TargetBC: every tape carries the same molecule-to-molecule length mixture.

`src/69_capacity_identity.py` (19 s, `-p cpu`), `src/70_capacity_figs.py` → `figures/q0_1Bp_capacity_identity.png`,
`results/capacity_identity.json`, `results/capacity_pertape.tsv.gz` (gitignored: TargetBC). 166 tapes shared between the bulk
in-vitro gDNA series and the refined single-cell tables (not 165 — the min-reads filter at 30 reads/tape admits all 166).

#### The gates

Reading rule, set before the run: $\beta$ = slope of per-tape change in mean **length** on per-tape change in mean **depth**,
day 17 → 45, both in sites. $\beta = 0$ ⇒ length is independent of depth (capacity is a real quantity); $\beta = 1$ ⇒ $m$ *is* $d$
and the whole exercise is circular; STOP at $\beta \ge 0.5$.

```
gate                                           statistic                        value [95% CI]          threshold        verdict
A   circularity, bulk d17 -> d45               slope b of dm_z on dd_z (sites/site)  0.038 [-0.011, 0.107]  STOP if >= 0.50  PASS
A'  circularity, single cell d10 -> d45        slope b                               0.123 [ 0.005, 0.292]  (diagnostic)     --
B   bulk vs single-cell per-tape capacity      Pearson r (n = 166)                   0.421                  proceed if >= 0.5  FAIL
```

**Gate A passes decisively, and it passes with teeth.** Over days 17 → 45 the mean tape gained **+0.859 sites of depth** and
**lost 0.064 sites of length** — i.e. a 0.86-site rise in what is written moved observed array length by less than a fifteenth of a
site, in the *opposite* direction. The upper CI bound caps the coupling at 0.107 sites of length per site of depth, so over this
window edit-dependent truncation can account for at most $0.107 \times 0.859 = 0.092$ sites $\approx$ **1.8% of mean capacity**.
⇒ **Step 1B's static-capacity observation is not circular**, and the confound I flagged there (longer amplicons from more inserts
truncating preferentially) is now bounded, not merely argued.

**Gate B fails: $r = 0.421$ against a 0.50 threshold.** Per arm $r$ = 0.59 Initial / 0.44 Mouse3 / 0.27 Mouse1 / 0.23 Subclone /
0.16 Mouse2. The two assays also disagree on the *level*: bulk mean capacity **5.19** vs single cell **5.46 sites**, i.e. single cell
sees arrays 0.27 sites longer — the direction expected from read length (bulk MiSeq 2×151 vs AVITI R2 = 260). **By the pre-set
abandon criterion, P2 (the single-cell nested decomposition) is NOT admissible.** The script computed it in one pass; its numbers
are in the JSON and reproduced below **flagged as not read**.

#### P1 — the answer. Reading rule: *of all the variation in array length, the share explained by knowing which tape you are looking at. 0 = tape identity tells you nothing; 1 = capacity is a fixed per-tape constant.*

```
             n tapes  mean m   total Var(m)   R2_tape   null R2 (shuffle)   split-half r   ceiling (SB)
bulk day 17    166    5.220      0.875 sites^2   0.017    [0.0015, 0.0023]      0.815          0.898
bulk day 38    166    5.169      0.853           0.030    [0.0020, 0.0029]      0.822          0.902
bulk day 45    166    5.170      0.849           0.029    [0.0018, 0.0030]      0.826          0.905
```
Between-day correlation of per-tape mean capacity: $r$ = 0.80 (17 vs 38) / 0.74 (17 vs 45) / **0.89 (38 vs 45, same flowcell)**.
Excluding the top decile of K6 copy rate changes $R^2$ by < 0.002 everywhere.

**$R^2_{\rm tape}$ = 0.017–0.030 against a reliability ceiling of 0.90.** That is the decisive pair of numbers, and it must always be
quoted as a pair: the ceiling is high, so this is not a noise-limited null — tape identity genuinely explains ~3% of array length.
In sites: **molecules of the same tape differ in length by SD 0.91 sites; tapes differ from each other by SD 0.16 sites** — 5.8× in
SD, 34× in variance. For contrast, on the same 166 tapes mean *depth* spans 0.53–4.48 sites (8-fold) while mean *length* spans
5.01–5.70 sites (1.14-fold): **tape identity is enormously informative about writing rate and almost uninformative about capacity.**

⇒ By the pre-set reading rule ($R^2 \le 0.3$): **a real within-tape process exists.** F1 own-capacity scoring stays **APPROXIMATE**,
$S_3 = 0.391$ is **NOT** upgraded, and the engine still needs a loss/truncation model before any Park-calibrated run.

#### ⭐⭐ The shape of it, which is more specific than "varies"

**All 166 tapes have modal length $m = 6$**, holding 47.3% of reads on average (range 36.7–73.8%). **Every one of the 105 tapes
called bimodal has its second mode at exactly $m = 4$**, holding 17.7% of reads on average (max 24.1%). Not one tape has a second
mode at 3 or 5. The per-tape length distributions in panel (d) are superimposable.

A universal 6/4 mixture in every tape is not a per-tape property and is not graded loss. It is the signature of a **single
position-independent two-unit event at a fixed per-molecule rate** — which is what recombination between the identical monomer
repeats of a tandem array looks like, and also what a fixed-length molecular or read artefact looks like. **This design cannot
separate those two**, and the distinction matters for the engine (a capacity state to model vs a read-level observation process)
though not, as argued below, for $A$ and $\tau$.

#### P3 — null, and it kills the obvious explanation

Bimodality is **not** explained by tape copies: Spearman($p_{\rm second}$, K6 copy-removal rate) = 0.108 ($p$ = 0.17), Fisher
OR = 1.60 ($p$ = 0.20), 105 of 166 tapes bimodal. ⇒ the 1C′/K6 second molecules are not the source of the within-tape length spread.

#### P2 — NOT READ (Gate B failed). Recorded only.

Shares of Var($m$) by level, tape ⊃ clone|tape ⊃ cell|clone: Initial 0.005 / 0.363 / 0.632 · Subclone 0.158 / 0.556 / 0.286 ·
Mouse1 0.162 / 0.418 / 0.420 · Mouse2 0.320 / 0.413 / 0.268 · Mouse3 0.037 / 0.561 / 0.402 (clone-share label-shuffle nulls
0.0005–0.115). Large clone-level shares would date the length-setting to the day −11 → 3 expansion **if** the single-cell $m$ were
trustworthy, which Gate B says it is not; clone-specific capture depth is an untested alternative explanation for all of it.

#### ⚠⚠ Corrections to my own reading of the Step 1B RESULT (same day)

1. **Consequence 4 — "Capacity should be a per-TargetBC property, fixed and heritable" — is REFUTED.** That was the explicit purpose
   of this step and it is the headline. Do not adopt a per-tape capacity vector in the engine or the simulator. ⚠ The replacement
   for "996 recordable sites" is therefore a **distribution**, not a measured per-tape vector; the **mean figure of ≈ 870 recordable
   sites (13% below the manuscript's 996) stands unchanged**, since it is a marginal.
2. **Consequence 2 — "makes the own-capacity correction MORE defensible" — SURVIVES, on a narrower argument than I gave.** F1 scores
   each entry against *its own* observed $m$, so it never needed capacity to be constant within a tape; what it needs is that $m$ is
   set independently of writing, which is exactly what Gate A now shows ($\beta$ = 0.038 [−0.011, 0.107]). But the **APPROXIMATE
   label stands**, and I was wrong to suggest in Step 1B that it could be lifted: the 2026-11-17 mark-check failure is untouched by
   anything here, and this step adds a *new* complication (below).
3. ⚠ **New complication for F1 in single cell.** A single-cell entry is a cell × tape pooled over molecules. If length varies
   molecule-to-molecule within a tape — which is now measured — then an entry's `monomer_num` is a winner-take-all consensus over a
   heterogeneous pool, not a property of the cell. Which molecule wins is not random (it tracks UMI count). **Untested, direction
   unknown, and it bears on every single-cell own-capacity number including $S_3 = 0.391$.**

#### ⚠ Two defects in my own design, both disclosed

1. **Gate B was mis-ordered.** It tests cross-assay agreement about a between-tape signal whose size P1 then measured at SD 0.16
   sites. Observed cross-assay $r$ is bounded by $\sqrt{\rho_{\rm bulk}\rho_{\rm sc}}$; with $\rho_{\rm bulk}$ = 0.90 and an unknown
   single-cell reliability, $r$ = 0.42 is consistent with **either** real disagreement **or** pure attenuation (it needs only
   $\rho_{\rm sc} \approx 0.20$). **I did not compute the single-cell split-half reliability**, so I cannot tell them apart, and the
   Gate B verdict therefore does not support any claim about *which* assay is measuring something else. The missing number is cheap
   and is the first item below.
2. **The reliability ceiling does not do the job I claimed for it.** I wrote that PCR and sequencing error are "bounded by the
   split-half ceiling". They are not: split-half measures reproducibility of the per-tape **mean**, and a per-molecule truncation
   artefact reproduces perfectly between halves. ⇒ the ceiling of 0.90 rules out noise in $\bar m_z$; it does **not** rule out the
   artefact reading of the within-tape spread.

#### Does this move Step 1B's $A$ and $\tau$? No — and here is why

L1 scores site $i$ as $\text{ins}_i / \#\{\text{reads with } m \ge i\}$, so it estimates $\Pr(\text{filled} \mid \text{covered})$.
If length is set independently of writing then $\Pr(X \ge i \mid m \ge i) = \Pr(X \ge i)$ and $E_{\rm cap} = \mathbb{E}[\min(X, 6)]$
exactly — **whatever the cause of the short arrays, and whether or not capacity is tape-specific.** Gate A is precisely the
independence check, and it passes. ⇒ **$A$ = 5.047, $\tau$ = 11.244 and the MARGINAL verdict all stand.** Nothing in Step 1B's
clock arithmetic depended on the per-tape question.

**Bears on recorded numbers.** One claim of mine dies (Step 1B consequence 4, written the same day, never quoted elsewhere).
**No measured number moves**: $S_3$ = 0.391 / $S_2$ = 0.537 keep their values and their APPROXIMATE label; $A$ = 5.047,
$\tau$ = 11.244 stand; ≈ 870 recordable sites stands.

**⇒ NEXT, each its own proposal.** (1) **The missing reliability** — single-cell split-half of $\bar m_z$, which is the one number
that makes Gate B readable; minutes, and it decides whether "the two assays disagree" is a finding or an artefact of a tiny signal.
(2) **Step D** (non-editing cells / per-cell rate dispersion) — still the gate on the edit-time framing, and still the highest-value
open item. (3) Legs 1–2.

### PROPOSAL (2026-12-04): Step 1B″ — is the within-tape length variation GENOMIC or a per-read artefact? The within-cell test.

#### 1. The question

Step 1B′ showed array length varies molecule to molecule at the same rate on every tape, and could not say whether that variation is
**genomic** (real units lost after the monoclonal founder) or **technical** (one genomic length per cell, truncated differently in
each read). **This step separates them**, using the fact that the two assays are built differently:

- **bulk gDNA** — one template per cell per tape, so read-to-read length variation confounds across-cell variation with artefact;
- **single-cell cDNA** — many transcripts *from one genomic locus*, so **within a cell × tape, genomic length is a constant.**
  Any length disagreement among a cell's own molecules is therefore technical, by construction.

What turns on it. **Genomic** ⇒ Justin's reading holds: the day-45 single-cell capacity readout is a property of the molecule,
Fig L's "writable sites left" (2.71 → 1.10 → **0.21–0.61** at day 45, vs a 6-site model's 0.98–1.16) stands, Step 1M's closed-short
tapes are genuinely closed, ≈ 870 recordable sites stands, and the engine carries a per-molecule capacity **state**.
**Technical** ⇒ each of those four is wrong in a named direction — the sites are present and still recordable, "writable sites left"
is understated by ~2–5×, ≈ 870 goes back toward 996, and capacity belongs in the **observation model**, not the state.
⚠ **Neither outcome moves $S_3$ or the clock**: L1/F1 estimate $\Pr(\text{filled} \mid \text{covered})$, which equals $\Pr(X \ge i)$
under the independence Gate A already verified, whatever causes the short arrays. This step is about mechanism and state, not rate.

#### 2. The math

**Symbols.** $i$ cell · $z$ tape (TargetBC) · $u$ molecule (owned UMI, K2's ownership rule) · $m = \min(\texttt{monomer\_num}, 6)$
= sites physically present on one molecule, units **sites** (as in Step 1B′) · $U_{iz}$ = owned UMIs in unit $(i,z)$, units
**molecules** · $g_a(m)$ = marginal distribution of $m$ over all molecules of arm $a$. Molecules are grouped by $m$ alone, **not** by
insert sequence, so the 1-nt sequencing variants that dominate K2's minors (94–97%) agree on length and cannot manufacture
disagreement.

**The agreement rate.** For a unit with counts $n_1 \dots n_6$ over lengths and $U = \sum_j n_j \ge k$, the exact probability that a
random $k$-subset of its molecules all report the same length is $\sum_j \binom{n_j}{k} / \binom{U}{k}$ (no Monte Carlo).
$\mathcal A_k$ = the unit-weighted mean of that over all units with $U \ge k$. Dimensionless, in $[0,1]$.

**The two endpoints, both computed, neither fitted.**

$$\mathcal A_k^{\rm gen} = 1 \qquad\qquad \mathcal A_k^{\rm tech} = \sum_m g_a(m)^k \qquad\qquad
\Theta_k = \frac{\mathcal A_k^{\rm obs} - \mathcal A_k^{\rm tech}}{1 - \mathcal A_k^{\rm tech}}$$

In words: *if length is genomic every molecule in a cell must agree, so $\mathcal A_k = 1$; if it is drawn fresh per read the
molecules are independent draws from the arm's own marginal, which has no free parameters.* **$\Theta_k = 0$ means purely
technical** (capacity is a read-level property; Justin's claim fails); **$\Theta_k = 1$ means purely genomic** (claim holds).
Reported for $k = 2 \dots 6$ — agreement across $k$ is itself a check, since the technical model predicts the whole curve.

⭐ **$\Theta$ is an UPPER bound on the genomic share**, and that asymmetry is what makes the design work. Any cell-to-cell variation
in the truncation distribution raises agreement above $\mathcal A_k^{\rm tech}$ without being genomic, so a **small $\Theta$ is
decisive** and a **large $\Theta$ is ambiguous** until the cell factor is excluded — which is P2.

**P2 — the cell-factor guard.** Centre each unit mean by its tape, $e_{iz} = \bar m_{iz} - \bar m_{\cdot z}$, and take the share of
$\mathrm{Var}(e)$ sitting at the cell level, $\Psi_{\rm cell} = \mathrm{Var}_i[\bar e_{i\cdot}] / \mathrm{Var}(e)$, against a
label-shuffle null. **Reasoning:** degraded RNA or low capture truncates *all 166 tapes of that cell* coherently, whereas independent
recombination at 166 separate loci does not. $\Psi_{\rm cell} \approx$ null ⇒ no cell factor, $\Theta$ is readable as genomic.

**P3 — the level gap.** Bulk mean capacity 5.19 vs single cell 5.46 sites (Step 1B′ Gate B). Report the single-cell per-molecule
truncation rate implied by $\Theta$ against that 0.27-site gap: does measured single-cell truncation leave the gap explained by the
assays' read lengths (MiSeq 2×151 vs AVITI R2 = 260), or does it overshoot? Descriptive; no threshold attached.

**Gate (validation, pre-set).** The winner-take-all structure per $(i,z)$ in the K2 tables must reproduce the refined edit table's
`monomer_num` **exactly**, as K2 reproduced Park's parser on 15/16 captures. Any arm failing is excluded and disclosed, as Initial
was from the Step 1B fig-4 gate.

#### 3. What could make it wrong

**Defeated.** Sequencing error in inserts (grouping by $m$ alone). Second physical copies under one TargetBC — the one genuinely
genomic source of within-unit disagreement — excluded using K6's own calls, with $\Theta$ reported **with and without** them.
Doublets (two genomes, two lengths) via the existing $f' \ge 0.3$ flag. Ambient molecules from other cells via K2's $\omega \ge 0.95$.
All three push $\Theta$ **down**, i.e. against Justin's reading, so excluding them is the conservative direction.

**NOT defeated.**
1. ⚠⚠ **A cell-level truncation factor** is the one confound that pushes $\Theta$ **up**, toward the genomic answer. P2 bounds it;
   it does not remove it. If $\Psi_{\rm cell}$ is large the step returns "ambiguous", not "genomic".
2. ⚠ **RT fall-off is length-dependent** — longer transcripts truncate more, so technical truncation may correlate with depth
   (single-cell Gate A′ gave $\beta$ = 0.123 [0.005, 0.292] on a weak cross-arm design). Reported stratified by entry depth; it
   inflates disagreement in deep entries, pushing $\Theta$ down.
3. ⚠ **Phantom UMIs** from sequencing error in the barcode replicate a molecule rather than vary it, so they inflate $U$ without
   adding disagreement ⇒ $\Theta$ biased **up**. Bounded by repeating at a read-count floor per UMI.
4. ⚠ **This measures the single-cell assay's truncation**, not bulk's. It answers Justin's claim about the day-45 single-cell
   readout exactly; it reinterprets the bulk 6/4 mixture only by inference.
5. ⚠ `monomer_num` > 6 (the suspected sliding-window artefact) is capped at 6 throughout; its rate is reported as a diagnostic.

**Abandon criteria, set now.**
- **Gate fails in ≥ 3 of 5 arms** ⇒ stop; the molecule tables are not the same object as the edit table and nothing here is readable.
- **Fewer than 1,000 units at $U \ge 4$ in the mice** ⇒ report $k = 2, 3$ only and say the $k$-consistency check did not run.
- **$\Theta_k$ inconsistent across $k$ by more than 0.25** ⇒ the iid-molecule model is wrong in a way neither endpoint captures;
  report the curve, draw no conclusion, and re-propose.

#### 4. The output

**Table 1 — the agreement rate.** Placeholder numbers. Reading rule immediately above it: *of the length disagreement a cell's own
molecules could show, how much is missing — 0 = molecules are independent draws and capacity is a read-level property; 1 = every
molecule in a cell agrees and capacity is genomic.*

```
                        units U>=2   A2_obs  A2_tech  Theta2 | Theta3  Theta4  Theta6 | Theta4 excl. copies+doublets
Mouse1  (day 45)          xxx,xxx     0.xx    0.xx     0.xx      0.xx    0.xx    0.xx            0.xx
Mouse2 / Mouse3 / Subclone / Initial   ...
```

**Table 2 — the cell-factor guard.** $\Psi_{\rm cell}$ per arm with its shuffle CI; no-effect value = the null.

**Figure `q0_1Bpp_within_cell.png`**, four panels.
(a) The two stories as a cartoon: one cell, one locus, several transcripts — all agreeing vs disagreeing.
(b) $\mathcal A_k$ against $k$ = 2…6, one line per arm, with $\mathcal A_k^{\rm tech}$ and the $\mathcal A_k = 1$ ceiling drawn as
    the two bounds the data must sit between.
(c) $\Theta_k$ per arm with bootstrap CIs, with and without the copy/doublet exclusions.
(d) $\Psi_{\rm cell}$ per arm against its shuffle null.

**The reading rule.**
- **Technical** iff $\Theta_4 \le 0.3$ in the mice ⇒ Justin's claim (6) fails; the day-45 readout is not the molecule; Fig L's
  "writable sites left", Step 1M's closed-short framing and "≈ 870 recordable sites" are each wrong in the stated direction and are
  marked ⚠⚠ in the record; capacity goes in the engine's **observation model**.
- **Genomic** iff $\Theta_4 \ge 0.7$ **and** $\Psi_{\rm cell}$ is within its null ⇒ claim (6) holds, those four numbers stand, and
  capacity is a per-molecule **state** set after the founder.
- **Ambiguous** otherwise, including $\Theta_4 \ge 0.7$ with a large $\Psi_{\rm cell}$: report the split, change nothing.
- Quote $\Theta$ **always with $\mathcal A_k^{\rm tech}$** — $\Theta$ = 0.5 against a technical floor of 0.95 and against one of 0.30
  mean completely different things, because the first has almost no room to move in.

#### 5. Cost and deliverables

`src/71_capacity_within_cell.py` — streams the 16 `k2_struct_*.tsv.gz` (301 MB, already on disk from K2; **no BAM pass**), groups
owned UMIs by $m$ within each cell × tape, computes the gate, $\mathcal A_k$, $\Theta_k$, $\Psi_{\rm cell}$ and the exclusions.
`src/72_capacity_within_figs.py` — the figure from the JSON. Minutes on one core, `-p cpu`, ≤ 16 GB (per-capture streaming).
Outputs `results/capacity_within.json` (committable aggregate), `figures/q0_1Bpp_within_cell.png`. No new data, no new parameters.

#### AMENDMENT (2026-12-04, Justin, before the run): one ARRAY per unit, implemented as prefix coherence

Justin: *"a given cell × tape unit should only contain one structure. Otherwise, the analysis could be confounded by different
copies with the same TargetBC having different capacities."* The confound is real and is the main genomic source of within-unit
disagreement. ⚠ **The literal rule is self-defeating**: keeping only units with a single structure forces $\mathcal A_k = 1$ by
construction and destroys the statistic.

**Implemented instead — prefix coherence, which is what "one array" means operationally.** A truncated read of an array is a
*prefix* of it: the sites it does report carry the same inserts, and the sites past `monomer_num` are written `''` (Park's parser),
so they never conflict. A **second copy** has its own edit history and conflicts *at a shared filled site*. So: a unit is kept iff,
at every site position, all its molecules that have a value there agree on it. This is checked position-wise, not pairwise.
⭐ It is **stronger than relying on K6's calls**, because it reads the conflict off the molecules rather than inheriting K6's
sensitivity limits (K6-F: Initial removes only 39% of copy flips even at high co-detection).

Ladder, nested: **L0** all units · **L1** minus doublet cells (`dbl`) and K6-flagged units (`r_src = k6_missing`) · **L2** minus
prefix-incoherent units = **headline**. $g$ and $\mathcal A_k^{\rm tech}$ are recomputed on each level's own molecules.
⚠ Power limit, reported: the prefix check can only fire where ≥ 2 molecules assert the same site, so the **untestable share must be
quoted with the result** — a silent copy (blank array alongside a written one) is prefix-compatible and is not caught.

⚠⚠ **A defect of mine, caught in the Mouse3 smoke test and fixed before any number was read.** The first version ran the coherence
check over *all* parsed structures, including those owning **zero** UMIs — which K2 showed are 94–97% 1-nt sequencing variants.
One stray misread base then disqualified a whole unit: 58.4% of multi-molecule units came back "copy-like". Restricting coherence to
owned-UMI molecules (the same molecules the statistic counts, as §2 specified) gives **4.4%**. $\Theta$ was 0.999–1.000 either way,
so no reported number depends on it; the incoherent share does.

⚠ **Scope limit, stated now.** A UMI's structure is already a majority vote over that molecule's reads (K2's ownership rule), so
this test measures truncation at the **molecule** level, not the read level. That is the right level for the question — RT fall-off
happens once per molecule and survives Park's collapse, whereas per-read truncation is averaged out here *and* in Park's pipeline —
but it means "no technical truncation" here is a statement about what reaches the edit table, not about every read.

### RESULT (2026-12-04): Step 1B″ — unanimous. Array length is **genomic**: a cell's own molecules agree on it in 97–99.9% of units, against a technical floor of 35–44%. **Justin's reading is confirmed.**

`src/71_capacity_within_cell.py` (14 min, 64 GB, `-p cpu`) → `results/capacity_within.json`; `src/72_capacity_within_figs.py` →
`figures/q0_1Bpp_within_cell.png`. 12.4 M cell × tape units across the five arms.

**Gate PASS in all five arms:** the winner-take-all structure reproduces Park's own `p_m` with a mismatch rate of
0.13–0.39% (abandon at > 1%). The $k \ge 4$ power criterion is met everywhere (475 k – 3.6 M units).

#### The result. Reading rule: *of the length disagreement a cell's own molecules could show, how much is missing.* $\Theta = 0$ ⇒ molecules are independent draws and capacity is a read-level property; $\Theta = 1$ ⇒ every molecule in a cell agrees and capacity is genomic. **Quote $\Theta$ with its technical floor $\mathcal A_k^{\rm tech}$.**

```
arm        units (U>=4)   A_4^obs   A_4^tech   Theta_4 [95% CI]      | all molecules report ONE length
Initial      3,557,027     0.9729     0.1330    0.969 [0.969,0.969]  |  96.81% of units with U>=2
Subclone     3,675,846     0.9949     0.1082    0.994 [0.994,0.994]  |  99.44%
Mouse1         783,441     0.9993     0.1079    0.999 [0.999,0.999]  |  99.93%
Mouse2         475,261     0.9994     0.0497    0.999 [0.999,0.999]  |  99.93%
Mouse3         180,534     0.9994     0.0753    0.999 [0.999,0.999]  |  99.93%
```
At $k = 2$ the floors are 0.35–0.44 and the observed values 0.986–0.9998. The floors are **computed from each arm's own marginal,
not fitted**, and the prediction holds across $k = 2, 3, 4, 6$ (no drift beyond 0.006 in $\Theta$), so the iid-molecule model is
rejected at every subset size, not at one.

⭐ **Justin's one-array amendment changed the answer by ~0.001** (L1 → L2: Initial 0.950 → 0.969, others ≤ +0.027). It was the right
thing to require — the copy confound is the only genomic source of within-unit disagreement — and the run shows it is **not what is
carrying the result.** Copy-like (prefix-incoherent) units are **4.1–5.8%** of multi-molecule units in every arm.

⭐ **Initial is the outlier in the expected direction**: $\Theta_4$ = 0.969 (lowest), only 82.2% of its units untestable against
93.6–99.6% elsewhere — i.e. it has by far the most multi-structure units. That is K6-F's site-1 fragmentation ($F$ = 0.57 Initial vs
0.04–0.12 mice) showing up in an independent statistic. Still decisively genomic.

#### ⚠⚠ My reading rule was mis-specified, and by its letter this result is "ambiguous". It is not.

I wrote: *"Genomic iff $\Theta_4 \ge 0.7$ **and** $\Psi_{\rm cell}$ is within its null."* Measured:
$\Psi_{\rm cell}$ = 0.089 / 0.106 / 0.052 / 0.081 / 0.064 (Initial / Subclone / M1 / M2 / M3) against shuffle nulls of
0.008–0.012 — **5–13× the null, nowhere near "within" it.** So the pre-set rule returns AMBIGUOUS in 5/5 arms.

**The rule was wrong, and the defect is mine: I wrote a significance test where the quantity that matters is a magnitude.** At
$n$ in the millions any non-zero cell factor clears its shuffle null; the question was always *how big*. The corrected reading:

- $\Psi_{\rm cell}$ = 0.05–0.11 means **5–11% of the tape-centred length deviation is shared across a cell's 166 tapes**. A cell
  factor exists and is real (capture depth, RNA quality — and note §0-NOW's $\alpha_c$ is a cell state, so this is expected).
- But the confound requires the cell factor to pin **each individual cell × tape to one length**. A factor that strong would make a
  cell's tapes move together almost completely, i.e. $\Psi_{\rm cell}$ near 1. At 0.05–0.11 it is an order of magnitude too weak to
  manufacture $\mathcal A_4$ = 0.97–0.999 from a floor of 0.05–0.13.
- ⇒ **GENOMIC**, with the cell-factor contribution bounded at roughly a tenth of the deviation.

⚠ I am recording the mis-specification rather than quietly reading past it, because "re-read a pre-set rule after seeing the
numbers" is exactly the failure mode this file's ⚠⚠ corrections are full of. What rescues it here is that the corrected criterion is
a **magnitude argument in the same direction and by a 10× margin**, not a relaxed threshold.

#### ⚠⚠ This corrects my own inference of two messages earlier — I tilted toward TECHNICAL and was wrong

I argued from the flatness of the bulk length distribution (m = 6 share 49.1% → 48.3%, d17 → d45) that a constant per-division
contraction was excluded by ~10×, and concluded the technical reading was favoured. **The arithmetic stands; the inference did not.**
Flatness excludes an *ongoing constant-rate* loss over days 17–45; it does not exclude genomic loss that had already finished.
The direct test says genomic, decisively, so the flatness result is now a **constraint on timing, not evidence about mechanism**:

> **The array shortening is genomic, happened after the monoclonal founder (Step 1B′: $R^2_{\rm tape}$ = 0.03 in a one-founder line),
> was essentially complete before day 17, and is static thereafter.** That places it in the day −11 → ~17 window — transduction,
> puromycin selection, the clonal bottleneck and the early expansion.

#### What this settles, and what it unblocks

✅ **Justin's claim holds: the day-45 single-cell capacity readout is a property of the molecule.** Consequently **all four of the
numbers I had put at risk STAND, unchanged**: Fig L's writable-sites-left (2.71 → 1.10 → **0.21–0.61** at day 45, against a 6-site
model's 0.98–1.16); Step 1M's closed-short tapes are genuinely closed; **≈ 870 recordable sites** (not 996); and capacity belongs in
the engine as a **per-(cell, tape) constant drawn once before recording**, not in the observation model and not as an absorbing state.
✅ **$S_3$ = 0.391 / $S_2$ = 0.537 and $A$ = 5.047 / $\tau$ = 11.244 are unaffected** (they were robust either way, by the
conditioning argument in the 1B′ result). The APPROXIMATE label still stands on $S_3$ — the 2026-11-17 mark check is untouched.
⭐ **Gate B's failure (1B′) is now attributable.** Single-cell per-(cell, tape) capacity is internally consistent to 99.9%, so the
bulk-vs-single-cell disagreement ($r$ = 0.42, levels 5.19 vs 5.46 sites) is most likely **bulk's** extra read-level truncation
(MiSeq 2×151 vs AVITI R2 = 260), not single cell's. ⚠ Not measured — asserted from this result's direction.

**⇒ NEXT, each its own proposal.** (1) ⭐ **When was it set?** The single-cell nested decomposition tape ⊃ clone ⊃ cell, which I
declared inadmissible in 1B′ because Gate B failed — that reason is now undercut, so it should be **re-proposed on its own merits**
and *not* read out of the 1B′ JSON after the fact. It dates the shortening: a clone-level share ≈ 0 puts it before the day-3
bottleneck. (2) **Step D** (non-editing cells / per-cell rate dispersion) — unchanged as the highest-value open item and the gate on
the edit-time framing. (3) Legs 1–2.


---

## ⛔ SUPERSEDED — PROPOSAL (2026-12-05): Step D1 — is the residual slowdown a MIXTURE artefact?

> **⛔ This version is superseded and was never run as written.** Two things replaced it.
> (i) Justin objected to adjudicating a data question with the project simulator — *"it should be the
> other way around, the data should inform the simulator"* — so the parametric bootstrap and the
> simulated no-deceleration arms were removed entirely; Part A became a split-half covariance
> (run 2026-12-05) and Part B deterministic quadrature (proposed 2026-12-06, below).
> (ii) Part A then showed the mice's CV is not merely unmeasured but **unmeasurable** from day-45
> single-cell data, so Part B's "read $S_3^{\rm het}$ off a simulated arm" became "solve for the CV
> that would be required". **Kept here unedited as the record of what was proposed.**


*(Step D splits in two: **D1**, how much of the slowdown is manufactured by averaging over cells of different speed —
no tree, no relatedness, **no circularity**; and **D2**, is the rate *heritable* — Drummond's way, inside the engine,
blocked on the rate hook and a sampler. Reasoning and literature basis: `notes/sciphy_notes.md` **§G.5**, esp. §G.5.6
and §G.5.15. This proposal is D1 only.)*

### 1. The question

**Does per-cell variation in editing rate, acting through capacity censoring, manufacture the $S_3 = 0.391$ slowdown we
are quoting?** If it does, the ~2.5× deceleration is a property of our estimator applied to a heterogeneous population,
not of the recorder, and Q0's headline claim — "a ~2.5× slowdown survives truncation" — dies. If it does not, the
slowdown is real and the search moves to the remaining illusion candidates (silent dead ends, time origin, depth).
Either way the answer is also the first measurement of $\mathrm{CV}(r_c)$, which is the one number a lineage-varying
rate needs (§G.5.7) and which Justin's "a separate unit of time, with a per-lineage multiplier" framing is built on.

⭐ **The mechanism is sharper than the usual Jensen story.** $S_3$ is read off `37`/`63`'s **write-attempt** rate
$\hat\mu_z$, which already undoes saturation — so a mixture of rates would be harmless if $\hat\mu_z$ were an ordinary
mean. It is not: it is a **capacity-censored, zero-truncated** MLE fitted by **pooling cells**. Fitting one $\mu$ to a
mixture is unbiased with no censoring and biased downward with it, and the bias grows with how much of the mixture sits
at the wall. Day 10 is barely censored (67% of tapes open); day 45 is heavily censored (7–21% open). ⇒ **$\hat\mu(45)$
is pulled down more than $\hat\mu(10)$, and $S_3$ falls below 1 with no deceleration anywhere.** The size of that effect
is set by one quantity, the spread of $r_c$, and nothing about the tree.

### 2. The math

**Symbols** (house register §H.6.0; $\lambda$ stays the editing rate, $N=6$ sites/tape, $k$ tapes/cell):

| symbol | meaning | units |
|---|---|---|
| $\mu_c$ | expected **write attempts per tape** in cell $c$ over its whole record (day 0 → its arm's harvest day) | edits·tape⁻¹ |
| $\lambda_z$ | tape $z$'s own speed, as fitted by `63` per arm | edits·tape⁻¹ |
| $m_{cz}$ | capacity of the array in cell $c$, tape $z$ — a **constant of the molecule** (Step 1B″) | sites |
| $d_{cz}$ | observed depth of that entry | sites |
| $r_c=\mu_c/\bar\mu_a$ | cell $c$'s **rate multiplier**, arm mean 1 by construction | dimensionless |
| $\mathrm{CV}$ | $\mathrm{SD}_c(r_c)$ — the clocklikeness statistic (§G.5.7) | dimensionless |
| $S_3$ | $[\mu(45)-\mu(10)]/35 \;\div\; \mu(10)/10$, per tape then medianed; **null 1 = no slowdown** | dimensionless |

**Model (identical to `63`, re-indexed).** $X_{cz}\sim\mathrm{Pois}(\mu_c)$ write attempts; the entry is scored in
`37`'s 11 categories by its state (open → exact $d$; closed-short → $\Pr(X\ge d)$, i.e. **F1, own capacity**; junk →
$\Pr(X\ge d{+}1)$; etc.); every entry zero-truncated by $\Pr(X\ge1)$. **No new likelihood is written** — `63`'s
`categories()` is called with the cell as the unit instead of the tape.

**(a) The estimate.** $\hat\mu_c$ = MLE on `37`'s log grid $[0.02,20]$, pooling cell $c$'s entries.
$\hat\mu_c$ carries sampling noise, so take the variance by moments against a **parametric bootstrap under a
no-cell-effect null**:

$$\widehat{\mathrm{CV}^2}\;=\;\frac{\mathrm{Var}_c(\hat\mu_c)\;-\;\mathbb E_b\big[\mathrm{Var}_c(\hat\mu^{(b)}_c)\big]}{\bar\mu_a^{2}},
\qquad\text{null } \mathrm{CV}=0 .$$

⭐ **The null replicate is the whole design.** Replicate $b$ regenerates every entry of every cell from
$X_{cz}\sim\mathrm{Pois}(\lambda_z)$ — **tape effect only, no cell effect** — keeping each cell's **own tape set and own
capacity vector $m_{cz}$** and re-applying the same censoring and truncation. So the null already contains: the
8-fold between-tape rate spread, the fact that cells captured different tapes, each cell's capacity profile, each cell's
entry count, and the estimator's own small-sample bias. Whatever survives is cell-to-cell rate spread.
CIs by **clone-level cluster bootstrap** (equal-clone weighting, the A9 lesson), $B=200$.

**(b) The propagation — the decisive number.** Simulate complete arms with **no deceleration at all**: constant
$\lambda_0$, cells drawn with their real tape sets and capacities, $r_c\sim\mathrm{Gamma}(\text{mean }1,\text{ shape }
1/\widehat{\mathrm{CV}^2})$, Initial run to day 10 and each mouse to day 45. Push the result through **`63` unmodified**
and read $S_3^{\rm het}$. **That is the share of our slowdown that heterogeneity alone can produce.** Swept over
$\mathrm{CV}\in\{0,\;\widehat{\mathrm{CV}}_{\rm lo},\;\widehat{\mathrm{CV}},\;\widehat{\mathrm{CV}}_{\rm hi},\;0.55\}$
(the last = the back-of-envelope value that would explain everything; it is arithmetic, **not** a measurement).
Gate: at $\mathrm{CV}=0$ the pipeline must return $S_3^{\rm het}=1.00\pm0.02$, or the simulator is wrong and we stop.

### 3. What could make it wrong

**Defeated by the design.** Circularity — relatedness is never computed, no tree is built, no cell is compared to a
relative; this is the whole reason D1 comes before D2. Between-tape rate spread and tape-set composition — in the null
by construction. Capacity differences between cells — each cell keeps its own $m_{cz}$ in observed, null and simulated
data. Saturation — modelled, not assumed away.

**NOT defeated — capture depth.** A cell with few tape UMIs may under-call depth (missed inserts, unparsed sites), and
would read as slow, inflating $\mathrm{CV}$. The null cannot absorb this because it regenerates depths rather than
re-sequencing them. ⇒ **diagnostic, reported whatever it shows:** Spearman $\rho(\hat\mu_c,\;\text{cell tape-UMI
total})$, and $\widehat{\mathrm{CV}}$ re-estimated **within coverage deciles**. Doublets are excluded up front
($f'\ge0.3$, the K3-D rule) since a merged pair reads as one intermediate-depth cell.

**Abandon criteria, pre-set.**
- $\mathrm{Var}_c(\hat\mu_c)-\mathbb E_b[\cdot] < 0$ beyond its cluster-bootstrap CI in any arm ⇒ the moment estimator
  is broken; **stop and re-propose**, do not clip at zero.
- $>10\%$ of a cell's fits land on a grid boundary in any arm ⇒ **stop** (the per-cell likelihood is too flat to read).
- Within-decile $\widehat{\mathrm{CV}}$ differs from pooled by $>30\%$ relative ⇒ the estimate is coverage-contaminated;
  report it as an **upper bound only** and **do not run (b)**.
- Gate above ($\mathrm{CV}=0 \Rightarrow S_3^{\rm het}=1$) fails ⇒ stop.

⚠ **Power, stated in advance.** The information is in **open** tapes, and Fig L measured 67% open at day 10, 37% at day
24, **7–21% at day 45**. So Initial is the strong arm and the mice are the weak one — exactly backwards from where the
day-45 claim lives. Expect wide per-mouse CIs; the mice are pooled, as in `63`.

### 4. The output — a mock, with the reading rule above it

**Reading rule for Table D1-a.** $\mathrm{CV}$ null = **0**. Larger = more cell-to-cell rate spread. Calibration
(§G.5.7): a mammalian alignment sits at **0.32**, viral datasets higher. $\mathrm{CV}\ge0.55$ in the arms that anchor
$S_3$ would be enough, on the back-of-envelope, to produce the whole residual slowdown.

| arm | day | cells (post-doublet) | entries/cell, median | open entries/cell, median | $\bar\mu_a$ (edits·tape⁻¹) | $\widehat{\mathrm{CV}}$ [95% clone-boot] | $\rho(\hat\mu_c,\mathrm{UMI})$ | $\widehat{\mathrm{CV}}$ by coverage decile (min–max) |
|---|---|---|---|---|---|---|---|---|
| Initial | 10 | 00,000 | 000 | 000 | 0.00 | 0.00 [0.00, 0.00] | +0.00 | 0.00–0.00 |
| Subclone | 24 | … | | | | | | |
| Mouse1 | 45 | … | | | | | | |
| Mouse2 | 45 | … | | | | | | |
| Mouse3 | 45 | … | | | | | | |

**Reading rule for Table D1-b — this is the decisive one.** $S_3^{\rm het}$ is what our own pipeline returns on data
with **no deceleration whatsoever**. Its no-effect value is **1.00**. Our measured value is **0.391**. Explained share
$=(1-S_3^{\rm het})/(1-0.391)$. **Decisive against the slowdown: $S_3^{\rm het}\le0.50$ at the measured CV** (≥ 82% of
the gap manufactured). **Decisive for it: $S_3^{\rm het}\ge0.85$** (≤ 25% manufactured). Between = partial; quote the
share and keep the slowdown with the share attached.

| CV used | $S_3^{\rm het}$ (mice vs Initial) | $S_2^{\rm het}$ (Subclone vs Initial) | share of our gap explained |
|---|---|---|---|
| 0 (gate) | 1.00 | 1.00 | 0% |
| $\widehat{\mathrm{CV}}_{\rm lo}$ | 0.00 | 0.00 | 00% |
| $\widehat{\mathrm{CV}}$ | 0.00 | 0.00 | **00%** |
| $\widehat{\mathrm{CV}}_{\rm hi}$ | 0.00 | 0.00 | 00% |
| 0.55 (envelope, not measured) | 0.00 | 0.00 | 00% |

**Figure D1** (4 panels): (a) the two stories as a cartoon — one population vs a mixture, both hitting the same mean
depth, only the second bending $\hat\mu$; (b) the distribution of $\hat\mu_c$ per arm, observed vs the no-cell-effect
null, overlaid — **this is the whole result in one picture, shown plainly before any statistic** (the simple-illustration
rule); (c) $\widehat{\mathrm{CV}}$ per arm with clone-bootstrap CIs, the 0 null, and the 0.32 marsupial line for scale;
(d) the $S_3^{\rm het}$ sweep of Table D1-b with our 0.391 as a horizontal line.

### 5. Cost and deliverables

`src/73_percell_rate.py` (both parts; `63`'s and `37`'s code imported, not re-written) → `results/percell_rate.json`,
`results/percell_mu.tsv.gz` (**gitignored** — per-cell, carries barcodes); `src/74_percell_figs.py` →
`figures/q0_D1_percell_rate.png`. One batch job, `-p cpu`, 64 GB, ≤ 2 h expected (the per-cell MLE is a
counts × grid-loglik matrix product; the bootstrap is the cost). Gate on a **Mouse3 smoke test** before the other four
arms, as every Q0 step has done.

**⏳ Awaiting Justin's go. Nothing is written or launched until then.**

---

## RESULT (2026-12-05): Step D1 Part A — cells differ only mildly; CV ≈ 0.13 where it can be measured

`src/73_percell_rate.py` (five one-arm jobs, 42 s – 7.6 min each, ≤ 1.9 GB) → `results/percell_spread_<arm>.json`,
`results/percell_rhat_<arm>.tsv.gz` (GITIGNORED: per-cell, carries clone barcodes); `src/74_percell_figs.py` →
`figures/q0_D1a_percell_spread.png`.

### Gates

| gate | what it tests | result |
|---|---|---|
| **G0** | our extended log grid reproduces `63`'s published per-tape $\hat\mu_z$ | max rel err **1.6e-13** (tol 1e-9) ⇒ **PASS** |
| **G0b** | our per-entry bucket rule = `63.categories`' per-tape totals | **0** difference, all arms ⇒ **PASS exactly** |
| **G1** | cell-label permutation **within tape, within arm** must return $V=0$ | PASS Initial / Subclone / Mouse1; **FAIL Mouse2**; marginal Mouse3 — below |
| **A2** | $\varrho$-grid boundary pile-up | first attempt 21.8% ⇒ grid widened $r\in[0.14,7.4]\to[0.018,55]$; now 0.00–1.24% |
| **A3** | fast-vs-slow split ≡ random split (the multiplicative form $\mu_{cz}=r_c\hat\mu_z$) | **PASS 5/5**, worst gap 17% (Mouse2), ≤ 4% in the clean arms |
| **A4** | CV flat across entry-count deciles | **flat in Subclone, flat in Initial deciles 2–10, TRIGGERED in all three mice** |

### The numbers

> **Reading rule.** $\mathrm{CV}(r_c)$ null = **0** (every cell edits at the same speed); larger = more
> cell-to-cell spread. Reference: a mammalian alignment sits at **0.32** (Drummond et al. 2006, §G.5.7).
> Pre-registered bands: **< 0.15** decisively small · **0.15–0.40** real and clocklike · **> 0.40** large and
> in tension with `37`'s under-dispersion. Within-clone is primary (clone = ClonalBC, independent of the
> edit data, so it removes the shared founder prefix $\Lambda_{\rm pre}$ without circularity).

| arm | day | cells | **open** entries/cell, median | $\|\hat\varrho\|>1$ | $\widehat{\mathrm{CV}}$ within-clone [95% clone-boot] | G1 perm null | excl. edge cells | fast-vs-slow | deciles 1→10 |
|---|---|---|---|---|---|---|---|---|---|
| **Subclone** | 24 | 36,224 | 42 | **0.01%** | **0.129 [0.118, 0.142]** | 0.005 | 0.130 | 0.133 | **0.14 … 0.12 (flat)** |
| **Initial** | 10 | 32,456 | 83 | 1.65% | 0.256 [0.202, 0.307] | 0.000 | **0.129** | 0.241 | 0.50 then **0.12 … 0.09 (flat)** |
| Mouse1 | 45 | 11,943 | 18 | 2.30% | 0.300 [0.232, 0.387] | 0.032 | 0.298 | 0.289 | 0.55 → 0.14 |
| Mouse2 | 45 | 6,873 | **2** | **18.3%** | 0.359 [0.340, 0.430] | **0.162** | 0.359 | 0.298 | 0.39 → ~0.21 |
| Mouse3 | 45 | 2,898 | **5** | **14.6%** | 0.399 [0.351, 0.452] | 0.104 | 0.400 | 0.403 | 0.61 → 0.19 |

⭐⭐ **THE ANSWER, from the two arms where the measurement is admissible: $\mathrm{CV}\approx 0.13$.**
Subclone passes **every** criterion (G1 at 0.005, deciles 0.12–0.14, edge fraction 0.0000, runaway fraction
0.01%) and gives **0.129 [0.118, 0.142]**. Initial's robust core — edge cells excluded, or deciles 2–10 —
gives **0.129 / 0.09–0.12**. **Two independent arms, 14 days apart, different populations, agreeing to
±0.001 on the robust statistic.** ⇒ **cells DO differ in editing speed, but only mildly: less than half the
marsupial 0.32, i.e. MORE clocklike than a mammalian alignment, and far below the $\approx 0.55$ the
back-of-envelope says would be needed to manufacture the whole residual slowdown.**

⭐ **Independent corroboration in the one clean arm.** The Fisher route (which *does* assume the model's
Poisson noise) and the covariance route (which uses no noise model at all) agree in Subclone to 1%:
**0.196 vs 0.198** on the all-cells scale. They diverge increasingly everywhere else (Initial 0.292 vs 0.500;
Mouse3 0.245 vs 0.788) — exactly as `37`'s measured under-dispersion predicts once the fits stop being
well-determined.

⭐ **Consistency with `37`'s under-dispersion — no tension.** At day-10 scale a cell-rate CV of 0.13 raises
the dispersion index by only ≈ $2.9\times0.13^2$ = **0.05**, i.e. to ≈ 1.05, entirely compatible with the
observed 0.81–0.91 given some under-dispersing mechanism. ⚠ That factor 2.9 is my own rough arithmetic
($\mu\approx3$, $m=6$), not a fit.

### ⚠⚠ The mouse numbers are a POWER ARTEFACT, not biology — and one arm fails its gate outright

At day 45 only 7–21% of tapes are still open, so the median Mouse2 cell has **2** open entries and the median
Mouse3 cell **5**. Split in half, that is ~1–2 informative entries per fit, and the likelihood often has no
interior maximum: **18.3% (Mouse2) and 14.6% (Mouse3) of cells land at $|\hat\varrho|>1$** ($r>2.7$ or
$<0.37$), against **0.01% in Subclone**. Fig panel (a) shows them as discrete off-diagonal clusters at
$\hat\varrho\approx(0.3, 2)$, $(2, 0.3)$, $(2,2)$ — a lattice of pinned values, not a cloud.
- **Mouse2 FAILS G1 outright**: the cell-label permutation returns $V=0.0261$ [0.0173, 0.0503], excluding zero
  and carrying **21%** of its observed $V=0.1215$. By the pre-set rule its number is **recorded, not read**.
- **Mouse3 is marginal**: perm $V=0.0108$ [0.0003, 0.0206], 7% of signal, CI excluding zero by a hair.
- Mouse1 passes G1 ($V=0.0010$, CI includes 0) but **A4 is triggered** (0.55 → 0.14 across deciles).
⇒ **No mouse CV is admissible.** The arm ordering (Subclone 0.13 < Initial 0.26 < Mouse1 0.30 < Mouse2 0.36 <
Mouse3 0.40) tracks the runaway fraction, not the biology.

### ⚠⚠ Corrections, mine, both recorded rather than quietly fixed

1. **My interim reading of the smoke arm was premature and I withdraw it.** On Mouse3 alone I wrote that my
   pre-registered prediction ($\mathrm{CV}<0.3$) "was wrong". With all five arms, **the prediction holds in
   every arm where the measurement passes its gates** — Mouse3's 0.40 is the least trustworthy number in the
   set, not the most. The lesson is the one this project keeps relearning: *the smoke arm was chosen for being
   small, and small here means least informative.*
2. **My A2 edge flag did not measure what I said it would.** It flags only the extreme grid index, so after
   widening the grid it read 0.0004–0.0014 in the mice while 15–18% of their cells were pinned at *interior*
   attractors. The diagnostic that actually separates the arms is the **$|\hat\varrho|>1$ fraction**, which I
   added **after seeing the figure** — it is descriptive, post hoc, and enters no verdict.
3. **Three defects in the first version, all caught before any number was read**: a too-narrow $\varrho$ grid
   (21.8% at the boundary); a floor in the Fisher cross-check that let $1/I\to\infty$ (it returned
   $-4\times10^{10}$); and the decile diagnostic computed on the all-cells rather than the within-clone
   estimator. Fixed, re-run, gates re-read.
4. **A small positive G1 offset exists even in the passing arms** and grew when the grid was widened
   (Mouse3: $-0.0007$ at $r\le7.4$ → $+0.0108$ at $r\le55$). Shared cell-level features — entry count and
   tape set — survive the permutation. In Subclone it is 0.005 CV-equivalent against 0.129 observed (≈ 3%).

### What this does and does not settle

✅ **Settles**: cells differ, mildly, at $\mathrm{CV}\approx0.13$ in vitro; the multiplicative form
$\mu_{cz}=r_c\hat\mu_z$ holds (A3, 5/5); the founder-prefix offset is real and large (all-cells CV 0.20–0.79
vs within-clone 0.13–0.40 — **between-clone spread exceeds within-clone spread everywhere**, its own finding).
❌ **Does not settle**: the mice's own CV, which this design cannot measure at 2–18 open tapes per cell;
whether the day-10 value carries to day 45; and whether the decile gradient in the mice is capture confound,
low-information pathology, or a genuinely different slow subpopulation (three readings, not separable here).

**⇒ Part B is proposable, with one structural change forced by this result.** $S_3$ compares day 45 to day 10,
so the artefact depends on the CV in **both** arms — and only the day-10 one is measured. ⚠⚠ Part B must
therefore report $S_3^{\rm het}$ as a **sensitivity curve over the mice's assumed CV**, anchored at the in
vitro 0.13, not as a single number. Direction, as arithmetic and not as measurement: at 0.13 against the
$\approx0.55$ the envelope needs, the ~2.5× slowdown is expected to survive — which is exactly what Part B
exists to check rather than assert.

---

## ⚠⚠ DEFECT (2026-12-05, same day): the mice's four clusters are a DEGENERACY of the Part A likelihood, not a measurement

**Found by**: Justin, reading fig `q0_D1a_percell_spread.png` panel (a) — "there are 4 clusters of cells in
each of the three mice: a tilted cigar centred at $(0,0)$, a blob around $(2.5, 2.5)$, and blobs around
$(2, 0)$ and $(0, 2.5)$." Three read-only probes and one profile-likelihood evaluation follow. **No new fit
was run; no recorded number of this analysis changes.**

### What the clusters are

A cell's Part A log-likelihood is a sum of two kinds of statement, one per captured tape:

- **exact** — "this tape sits at depth $d$" (states O/P, $d\le5$): $\log \Pr(X=d\mid r\hat\mu_z)$, **peaked**
  in $r$. This is the only term that can pin a rate.
- **censored** — "this tape is at depth $\ge d$" (F, C, J, R: full, closed-short, junk, read-through):
  $\log\Pr(X\ge d\mid r\hat\mu_z)$, **monotone increasing** in $r$ and asymptoting to 0.

A cell carrying only censored statements therefore has a likelihood with **no interior maximum**. Evaluated
on `73`'s own grid and table, at the mouse median $\hat\mu_z=7.33$ (max-normalised, nats):

| cell's half, 20 entries | $\varrho=0$ | 0.5 | 1.0 | 1.5 | 2.0 | 3.0 | 4.0 | argmax |
|---|---|---|---|---|---|---|---|---|
| 20 × "tape FULL" ($\Pr X\ge6$) | −6.02 | −0.39 | −0.004 | −0.001 | 0.00 | 0.00 | 0.00 | **1.97** |
| 20 × closed-short ($\Pr X\ge4$) | −1.35 | −0.04 | −0.000 | −0.000 | 0.00 | 0.00 | 0.00 | **1.87** |
| 10 × full + 10 × ($\Pr X\ge3$) | −3.24 | −0.20 | −0.002 | −0.000 | 0.00 | 0.00 | 0.00 | **1.97** |
| 18 × full **+ 2 × exact $d=3$** | −1.11 | −2.55 | −14.9 | −37.7 | −77.4 | −257 | −757 | **0.19** |

*Reading rule: a column of zeros means the data cannot tell those values of $\varrho$ apart. The last row is
the same cell with two exact entries added.*

**The likelihood is flat to within 0.004 nats everywhere above $\varrho\approx1$.** The argmax on that plateau
is set by floating-point noise and `37`'s parabolic refinement, not by the cell — and because every mouse cell
has nearly the same tape baselines (PROBE 1 below), every such cell lands in nearly the same place. Measured
on Mouse3: half-A estimates above 1.2 are $n=689$ with **median $\varrho=2.036$, 5–95% $[1.91, 2.26]$** — a
spread of 0.35 nats where a real measurement at 2–5 entries would scatter over units. That tightness *is* the
signature of an attractor. **Two exact entries out of twenty are enough to destroy it** (last row).

**Having no exact entry is a property of the cell, not of the half**, so the four clusters follow immediately:

| cluster | which cells | what the fit means |
|---|---|---|
| tilted cigar at $(0,0)$ | exact entries in both halves | a real, correlated measurement — the signal |
| blob at $\approx(2,2)$ | **no exact entry at all** | both halves on the plateau; same constant twice |
| blobs at $\approx(2,0)$, $(0,2)$ | exact entries in one half only | one half measured, one half on the plateau |

### The decisive count (PROBE 2/3)

Cells with **zero** open (exact-depth) entries, against the runaway fraction $|\hat\varrho|>1$ already recorded:

| arm | zero-open cells | $\le2$ open | $\|\hat\varrho\|>1$ | median open entries: runaway vs rest |
|---|---|---|---|---|
| Initial (d10) | **0.00%** | 0.22% | 1.65% | 13 vs 83 |
| Subclone (d24) | **0.01%** | 0.04% | 0.01% | 0 vs 42 |
| Mouse1 (d45) | **2.38%** | 8.39% | 2.30% | 0 vs 19 |
| Mouse2 (d45) | **18.73%** | 55.38% | 18.32% | 0 vs 3 |
| Mouse3 (d45) | **15.77%** | 35.47% | 14.56% | 0 vs 6 |

*Reading rule: if the mechanism is the plateau, columns 2 and 4 should agree and column 5 should read 0.*
They agree to within 1.2 points in four of five arms, and the runaway cells' median open-entry count is
**exactly 0** in all four. This is not a loose association; it is close to an identity.

### The alternative is ruled out (PROBE 1)

My first hypothesis was that a few pathologically slow tapes act as levers — a deep entry on a tape with
$\hat\mu_z\approx0.3$ forces a huge $r$. Fitted rung-R4 baselines, in expected write attempts per tape:

| arm | min | 1st pct | median | max | $\#(\hat\mu_z<1)$ | $\#(\hat\mu_z<0.5)$ |
|---|---|---|---|---|---|---|
| Initial | 1.173 | 1.423 | 3.099 | 4.567 | 0 | 0 |
| Subclone | 1.804 | 3.151 | 5.454 | 12.809 | 0 | 0 |
| Mice | 0.689 | 1.702 | 7.328 | 10.485 | **1 of 166** | **0** |

**Dead.** And its absence is itself part of the explanation: with no slow tapes, the plateau onset is the same
for every cell, which is why the artefact is a tight blob rather than a smear.

### What this moves

**It does not move a number.** It replaces the *reason* attached to one already-recorded verdict:

- **Unchanged**: $\mathrm{CV}=0.129\,[0.118, 0.142]$ (Subclone — 0.01% affected); Initial's edge-excluded
  0.129 (0.00% zero-open); gates G0 (1.6e-13), G0b (exact), A3 (5/5); the Fisher-vs-covariance agreement to
  1% in Subclone; the between-clone > within-clone side finding. **The headline stands untouched.**
- **Re-attributed**: "no mouse number is admissible — **power artefact**" becomes "no mouse number is
  admissible — **an identified degeneracy**: 15–19% of day-45 cells carry no statement the estimator can
  read, and the fit returns a constant for them." Mouse2's G1 failure (perm $V=0.0261$, 21% of signal) and
  Mouse3's marginal 0.0108 now have a mechanism: zero-open is a cell property, preserved by a within-tape
  permutation of cell labels, so it manufactures exactly the covariance G1 was built to detect.
- **⚠ Withdrawn**: any implication that the mouse CVs (0.300 / 0.359 / 0.399) are *inflated* estimates that
  could be corrected downward. **The sign is not determined by inspection.** The on-diagonal blob adds
  positive covariance; the two off-diagonal blobs subtract it; and in Mouse2 the off-diagonal population is
  twice the on-diagonal one (37% of cells have 1–2 open entries vs 18.7% with none). This is why the right
  verdict is *inadmissible* and not *biased by $x$*.

### Why filtering cannot rescue the mice

The obvious repair — keep only cells with $\ge k$ open entries — **selects on speed in the wrong direction**.
A fast cell fills its tapes, so it has *fewer* open ones; zero-open is enriched for exactly the fast tail the
CV is trying to measure. Dropping those cells truncates the upper tail (CV biased **down**); keeping them
substitutes a constant (direction indeterminate, above). Neither arm of the choice is clean, and the gap is
not small: at day 45 the median cell has 2–5 open tapes. **The day-45 mice do not contain the information this
estimator needs, and no reweighting of them creates it.**

⭐ Stated positively, that is a Q0 finding in its own right and an independent one: **by day 45, 16–19% of
cells in Mouse2/Mouse3 have no tape left at a readable intermediate depth** — every tape either full or
closed-short. It is the saturation story (Fig L: 7–21% of tapes open at day 45) measured per *cell* rather
than per tape, and it is the concrete reason §G.5's relaxed-clock machinery does not port to late branches.

⚠ **Initial's runaways are a different, unexplained population** (1.65% of cells, median 13 open entries
against 83 — not the plateau, which needs zero). Not diagnosed here. It is why the edge-excluded 0.129 is the
Initial number quoted, and it would need its own look before Initial carried a claim alone. Part B anchors on
a value both clean arms give, so it is not blocking.

---

## PROPOSAL (2026-12-06): Step D1 Part B — how much apparent slowdown can pooling a mixture manufacture?

**Approved by Justin 2026-12-06. Deliverables `src/75_mixture_bias.py`, `src/76_mixture_figs.py`.**

### The mechanism, in words

At day 10 the tapes have room (mean capacity ≈ 5.3 sites, mean depth ≈ 3): every tape reports its actual
depth, pooling averages honestly, and the estimator recovers the mean speed. At day 45 the mean cell has
made ≈ 7.3 attempts into ≈ 5.3 sites. A **fast** cell's tapes are all full and say only "$\ge$ capacity";
a **slow** cell still has open tapes reporting exact depths. The only tapes still making a quantitative
statement belong to the slow cells, so the pooled fit lands near the slow end and the arm looks slower
than it is — **more so at day 45 than at day 10**. Spread alone, with no deceleration, produces apparent
deceleration. This is the same wall that made Part A degenerate in the mice.

Second channel: an entry with $X=0$ is invisible. At day 10 a slow cell loses a real share of its entries
that way ($e^{-3}\approx5\%$) and a fast cell almost none; by day 45 nobody does ($e^{-7.3}\approx0.07\%$).
So the visible day-10 pool is tilted toward fast cells and day 10 looks *faster* than it is — which, in a
late/early ratio, again reads as slowdown.

⚠ **Correction to the Part A write-up.** I said the two biases "compete". They compete in $\hat\mu$ at a
single timepoint; in the **ratio** $S_3$ they **reinforce**, because censoring is heaviest late and
truncation heaviest early, and both directions lower the late/early ratio. Derived, not yet verified —
B-3 is what checks it.

### The question

Does pooling cells of different speed manufacture a material part of the residual $S_3=0.391$, or is the
~2.5× slowdown real? $S_3$ and $S_2$ are quoted in the root CLAUDE.md and `writeup/q0_rate.tex`; if mixing
makes most of it, that claim is retracted. If not, my back-of-envelope "CV ≈ 0.55 would be needed" is
replaced by a number from the production estimator.

### The math

| symbol | meaning | units |
|---|---|---|
| $\hat\mu_z(a)$ | tape $z$'s fitted expected **write attempts** to arm $a$'s harvest, pooled over cells (`63` rung R4) | edits·tape⁻¹ |
| $\lambda_z$ | tape $z$'s **true** constant write rate under the counterfactual | edits·tape⁻¹·day⁻¹ |
| $r_c$ | cell $c$'s speed multiplier, $\mathbb{E}[r]=1$ | dimensionless |
| $\mathrm{CV}_a$ | $\mathrm{SD}(r)/\mathbb{E}(r)$ among arm $a$'s cells; **0 = every cell identical** | dimensionless |
| $m$ | an entry's array length (capacity), $g^{(a)}(m)$ measured | sites |
| $S_3$ | $\big([\hat\mu(45)-\hat\mu(10)]/35\big)\div\big(\hat\mu(10)/10\big)$, per tape then medianed; **null 1** | dimensionless |
| $S_3^{\rm het}$ | the same, computed on data with **no deceleration** and spread CV | dimensionless |
| $\Phi$ | $(1-S_3^{\rm het})/(1-S_3^{\rm obs})$ = **share of the observed slowdown mixing can manufacture**; 0 none, 1 all | dimensionless |

Counterfactual: $\mu_{cz}(t)=r_c\lambda_z t$. Capacity $m\sim g^{(a)}(m)$, $X\sim\mathrm{Poisson}(\mu)$,
observed by `63.categories`'s F1 rule ($X=0$ invisible; $1\le X<m$ open at depth $X$; $X\ge m$ closed at
$m$). Pooled bucket probabilities by quadrature,
$$P_j^{(a)}(z)\;\propto\;\int\sum_m g^{(a)}(m)\,\Pr\!\big[\text{bucket }j,\;X\ge1\mid r\lambda_z t_a,\,m\big]\,f_{\mathrm{CV}_a}(r)\,dr,$$
fed to **`37.fit` unmodified**, then $S$ formed exactly as `63` forms it. Three load-bearing choices:
**(1)** the $X\ge1$ event is *inside* the integral, so slow cells are down-weighted by their own chance of
being dropped — putting it outside silently deletes the truncation channel (gated, G3a); **(2)**
$\lambda_z$ is **calibrated** per tape so the day-10 forward output equals the real $\hat\mu_z(\text{Initial})$,
making this "given day 10 looks like what we see, what would day 45 look like with no deceleration";
**(3)** $g^{(a)}(m)$ is **measured**, not modelled — Step 1B′ Gate A ($\beta=0.038$) established capacity is
depth-independent and 1B″ that it is genomic and fixed per (cell, tape), which is exactly the independence
this factorisation needs. **No generator, no random draws, no seed.**

**Null, and why it is exact.** At $\mathrm{CV}=0$, $S^{\rm het}=1$ identically. Stronger: with no capacity
wall and no truncation the Poisson MLE *is* the sample mean and mixing cannot move a mean, so $S^{\rm het}=1$
at **every** CV — a gate that proves the harness does not invent the effect.

**Three runs.** **B-1** $S_3^{\rm het}$ vs $\mathrm{CV}_{45}$ on $[0,1]$, solve the threshold $\mathrm{CV}^*$
where it crosses the observed $S_3$. **B-2** the same for $S_2$ (Subclone day 24 vs Initial day 10), where
**both** CVs are measured — the only checkable case, and it calibrates trust in B-1's shape. **B-3** the
channel split, censoring vs truncation.

### What could make it wrong

**Defeated.** Circularity (no tree, no relatedness, no per-cell fit). The Part A degeneracy cannot
propagate: the only thing fitted is the *tape* parameter, pooled over 32,000–36,000 cells. No noise model
(relevant — `37` measured the depth distribution under-dispersed vs Poisson). No seed sensitivity.

**Not defeated — the headline limitation.** $\mathrm{CV}_{45}$ is **assumed**; Part A showed it is
unmeasurable from day-45 single-cell data. The result is a *requirement*, not a refutation, and the result
sentence must say so.

**Which CV is the right input — stated, not buried.** The pooled fit mixes all cells, so formally the
relevant spread is the total cross-sectional one (all-cells CV: Subclone 0.198, Initial 0.500). But that
folds in the founder prefix $\Lambda_{\rm pre}$, an **additive** offset in edits, not a **multiplicative**
rate factor. The within-clone figure (both clean arms ≈ 0.129) is a clean multiplicative spread but omits
real between-clone variation. **Both are run, as a bracket.** ⚠ Initial's all-cells 0.500 is unvetted (its
1.65% runaway population is undiagnosed) and enters as a stress test only. Pre-registered expectation: day
10 is only lightly censored (67% open), so $S_3$'s bias should be dominated by $\mathrm{CV}_{45}$ and nearly
indifferent to $\mathrm{CV}_{10}$ — swept over $[0.129, 0.500]$ to check.

**Other flanks.** Lognormal is an assumption (gamma run alongside). Capture assumed independent of $r$
beyond the modelled truncation. $S_3=0.391$ is itself APPROXIMATE (the Stage 2 mark check failed), so the
threshold inherits that unquantified model error.

**⚠ Disclosed restriction.** Only states O/P/C/F are modelled; J (junk), R (read-through) and X
(out-of-alphabet) entries are dropped from **both** the real counts and the forward model, so the two are
treated identically. For fixed $m$ the remaining buckets partition $\{X\ge1\}$, so this is conditioning on
an assumed $\mu$-independent event. The restriction keeps 85–91% of entries; **G4 measures what it does to
the observed $S_2$/$S_3$.**

**Abandon criteria.** A1: lognormal vs gamma give $\mathrm{CV}^*$ differing > 30% relative ⇒ a single CV is
not a sufficient summary ⇒ abandon the threshold framing, report curves only (do not pick a family after
seeing the answer). A2: $S^{\rm het}$ non-monotone in CV over $[0,1]$ ⇒ no $\mathrm{CV}^*$.

**Gates.** G0 $S^{\rm het}=1.000\pm0.002$ at CV = 0 · G1 calibration round-trip to $\le10^{-6}$ relative on
all 166 tapes · G2 at CV = 0 with capacity degenerate at each $m$, our bucket probabilities equal
`37.logprob_table`'s to $\le10^{-12}$ and unreachable buckets are exactly 0 · G2b our fitter reproduces
`T.fit` · G3 no wall + no truncation ⇒ $S^{\rm het}=1.000\pm0.002$ at every CV · G3a no wall + truncation
⇒ $S^{\rm het}\neq1$ · G4 restriction shift $\le0.02$ absolute · G5 capacity consistency (C: $m=d$;
F: $m\ge6$).

### The output

One figure, one panel: $S_3^{\rm het}$ (y, 1 = no slowdown) against $\mathrm{CV}_{45}$ (x, 0→1); lognormal
solid, gamma dashed; horizontal null at 1.000; horizontal band at the observed $S_3$ with its CI; vertical
marks at the measured 0.129 and at $\mathrm{CV}^*$. Plus a three-row table (CV = 0.129 measured in vitro /
0.198 all-cells / $\mathrm{CV}^*$) carrying $S_3^{\rm het}$ and $\Phi$, and two sentences each carrying one
number: B-2's $S_2^{\rm het}$ against the observed 0.537, and B-3's censoring/truncation split.

**Reading rule.** No-effect value $S_3^{\rm het}=1.000$; lower means mixing fakes slowdown. **Decisive
against the artefact** if $\Phi\le0.20$ at the measured CV **and** $\mathrm{CV}^*\ge2\times0.129$ ⇒ the
~2.5× slowdown stands, quoted with its margin. **Decisive for it** if $\Phi\ge0.60$ ⇒ $S_3=0.391$ is
largely manufactured and must be retracted or heavily qualified in the root CLAUDE.md and the write-up.
Between ⇒ **marginal**: quote $\mathrm{CV}^*$ and $\Phi$, claim nothing stronger, and say plainly that the
day-45 CV is not obtainable from this data.

---

## RESULT (2026-12-06): Step D1 Part B — mixing manufactures ~14% of the slowdown; the mice would need CV ≈ 0.8

`src/75_mixture_bias.py` (job 17219833, 10 min 43 s, 2.3 GB, `-p cpu`) → `results/mixture_bias.json`;
`src/76_mixture_figs.py` → `figures/q0_D1b_mixture_bias.png`. Deterministic quadrature: **no generator,
no random draws, no seed.**

### Gates — all pass

| gate | what it proves | reading |
|---|---|---|
| G0 | both CVs zero ⇒ the estimator is consistent | $S_3^{\rm het}=1.000004$, $S_2^{\rm het}=1.000001$ |
| G1 | the day-10 calibration round-trips | max rel. dev **1.4e-13** over 166 tapes (target 1e-6) |
| G2 | our capacity machinery reduces exactly to `37` | **1.33e-15** on live buckets, **0** on unreachable ones, all six capacities |
| G2b | our fitter is `37.fit` | **0.00e+00**, bit-identical |
| G3 | **the harness does not invent the effect** — no wall, no truncation ⇒ Poisson MLE is the sample mean | $S_3^{\rm het}=\mathbf{1.000000}$ at CV 0 / 0.129 / 0.2 / 0.3 |
| G3a | the truncation channel is actually wired in | 0.9941 $\neq$ 1 |
| G4 | the O/P/C/F restriction is immaterial | observed $S_3$ 0.391 → **0.396** (+0.005), $S_2$ 0.537 → 0.546 (+0.009); the full-count values **reproduce `63` exactly** |
| G5 | capacity consistency | C: $m=d$ in **100.00%**; F: $m\ge6$ in **100.00%**; no unknown $m$ |
| A1 | one CV is a sufficient summary | lognormal vs gamma $\mathrm{CV}^*$ differ **16%** (abandon at 30%) |
| A2 | the threshold is well defined | monotone in all 8 runs |

### The answer

*Reading rule: $S_3^{\rm het}$ is what `63`'s estimator returns when the truth has **no deceleration at all**
and cells differ only in speed. **1.000 = mixing manufactures nothing.** $\Phi$ = the share of the observed
slowdown that mixing alone explains (0 none, 1 all). Observed $S_3 = 0.396$ on the same restricted entries.*

| assumed spread of cell speed at day 45 | $S_3^{\rm het}$ | $\Phi$ |
|---|---|---|
| **0.129 — measured in vitro (Part A, within clone)** | **0.918** | **0.136** |
| 0.198 — Subclone all-cells (adds between-clone) | 0.841 | 0.264 |
| 0.300 | 0.728 | 0.450 |
| **$\mathrm{CV}^*=0.83$ — what it would take to fake all of it** | **0.396** | **1.00** |

**At the only spread we can measure, mixing manufactures 14% of the observed slowdown.** For mixing to
produce the whole of it the day-45 mice would need $\mathrm{CV}=0.83$ (lognormal) or 0.69 (gamma) —
**5.4–6.4× the 0.129 measured in vitro**, and 2.2–2.6× the marsupial clocklikeness benchmark of 0.32 (§G.5.7).
**Decisive against the artefact by the pre-set rule** ($\Phi\le0.20$ *and* $\mathrm{CV}^*\ge0.258$); the rule
is cleared even under the worst corner run (gamma, day-10 CV 0.500: $\Phi=0.184$, $\mathrm{CV}^*=0.68$).

**B-2, the checkable case.** For $S_2$ **both** arms' CVs are measured (0.129 and 0.129), so no parameter is
assumed: mixing returns $S_2^{\rm het} = \mathbf{0.959}$ against an observed $S_2 = 0.546$, i.e. it explains
**9.1%** of the day-24 slowdown. ⚠ Under the all-cells bracket (0.500 / 0.198) that rises to **20.6%**, just
over the decisive line — so the honest range across the two defensible inputs is **9–21% for $S_2$ and
14–26% for $S_3$.**

**B-3, the channels.** Of the slowdown mixing manufactures at CV 0.129, **94% is capacity censoring** and
6% zero-truncation; at CV 0.198 it is 97.5% / 2.5%; at $\mathrm{CV}^*$ 101% / −1%. ⚠ **My pre-registered
prediction was right in direction but the magnitude makes it moot** — I predicted both channels negative
with censoring larger, and at the measured CV that holds (truncation +6%, same sign), but it flips to −1%
at high CV. More to the point, **truncation contributes ≤6% of the effect**, so the "compete vs reinforce"
correction I flagged when proposing this changes nothing. ⇒ The mechanism is one thing: by day 45 the true
record is $\hat\mu\approx13.6$ write attempts into a mean capacity of **5.36 sites** (2.5× over), so a fast
cell's tapes say only "$\ge$ capacity" and the fit listens to the slow cells.

**The pre-registered expectation about the day-10 spread is confirmed, and it matters.** Day 10 is lightly
censored, so its CV barely moves anything: raising it 0.129 → 0.500 shifts $\mathrm{CV}^*$ only 0.828 → 0.823,
and day-10 spread acting *alone* (day-45 CV = 0) gives $S_3^{\rm het}$ = 0.998 / 0.996 / 0.991 at CV
0.129 / 0.198 / 0.500. ⇒ **Initial's unvetted all-cells 0.500 does not matter**, which removes the one input
I flagged as weak when proposing this.

### What it does to the recorded numbers

**Nothing moves yet, and this is not a correction to $S_3$.** First-order arithmetic (a subtraction, **not**
a refit): of the observed slowdown $1-0.396 = 0.604$, mixing accounts for 0.082 at CV 0.129, leaving 0.522
⇒ an effective $S_3\approx0.48$, i.e. a **~2.1× slowdown instead of ~2.5×**; at CV 0.198 it leaves 0.445
⇒ ~1.8×. A real correction would need the mixture inside `63`'s likelihood, not a subtraction — its own step.
⇒ **$S_3 = 0.391$ and $S_2 = 0.537$ stand as recorded**, and the Q0 headline "a ~2.5× slowdown survives"
stands, now with the mixture explanation quantified and bounded rather than waved off by my envelope.

### What it does not settle

⚠⚠ **The day-45 CV is assumed, and Part A showed it is unmeasurable from these data** (one-sided bounds
cannot locate a rate; filtering to cells with open tapes selects against the fast tail). The result is a
**requirement** — "the mice would need to be 5–6× more heterogeneous than the flask" — not a refutation.
Nothing here measures whether they are. ⚠ $S_3=0.391$ remains **APPROXIMATE** (the Stage 2 mark check
failed); that model error is untouched and the threshold inherits it. ⚠ Capture is assumed independent of
$r$ beyond the modelled zero-truncation. ⚠ 9–15% of entries (J junk / R read-through / X out-of-alphabet)
are excluded from both sides; G4 shows this moves the observed $S_3$ by +0.005, but if those states are
depth-dependent the forward model understates censoring slightly — direction would make $\Phi$ **larger**.
