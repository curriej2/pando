# The foundation questions (Q0–Q5) — the referee-response programme

**Opened 2026-11-02 (Justin's framing: "identify the set of questions that we need to answer here
that will lay the foundation for the rest of the analysis (dating/topology)").**
Companions: `notes/claim_audit.md` (Q4, complete), `notes/q0_draft.md` (Q0 draft),
`notes/pipeline_trace.md` (how the data was made), `notes/reviewer_map.md` (referee comments).

⏸ **STATUS 2026-12-07 — Q0 IS PARKED AND THE PROGRAMME'S CENTRE HAS MOVED.** Justin set a new direction:
the foundation is **heritability**, not the editing rate. See `analyses/2026-12_heritability/CLAUDE.md` (the
complete handoff) and root `CLAUDE.md` thread **0-HERIT**. Reasoning in one line: `claim_audit.md` §8.1 makes the
calendar-tier claims **four numbers the title survives without**, F5 makes **Figure 6 clock-free**, and §8.4 — written
2026-11-02, in this programme — says the two live threats *"are outside the rate/capacity programme entirely… neither
is helped by better rate estimates."* Q0 ran for five weeks anyway; its surviving product is the **observation model**
(capacity, array truncation, copies, censoring, per-cell CV ≈ 0.129), **not $S_3$**. Q1–Q5 below are unstarted and
unchanged.

**⚠ Status as of 2026-11-02: NOTHING HAS BEEN RUN.** Every question below is at the proposal or
draft stage. The approval gate applies to all of them.

---

## 0. Why this set exists

Reviewers want more support for the reconstruction algorithm, and R1.2 asks in words for *"direct
evidence that recording proceeds at the same rate in the host."* The dating and topology work rests
on a recorder clock whose assumptions have never been separated from each other. These six questions
are the separation.

---

## 1. The claim tiers — what any answer can move

From `notes/claim_audit.md`, the framework that decides how much is at stake:

| tier | meaning | survives what |
|---|---|---|
| **O** ordinal | invariant under any increasing $t(\cdot)$ | any clock change |
| **A** anchored | needs the *shape* between the day-10 and day-45 anchors | a rescaling, not a reshaping |
| **C** calendar | needs actual days | nothing |

Non-clock tags: **T** topology, **B** branch lengths in edits, **R** recovery.

⭐ **The finding that sizes the whole programme (F1–F7 in `claim_audit.md`): the manuscript's
calendar-dependent surface is only four numbers** — C2 (three dates), C4a (the half-day agreement),
L1/L3 (residence times and "about ten days"). The abstract's headline has exactly one calendar
clause and it is subordinate; **the title survives withdrawal of every date.** Both load-bearing
words in the Figure 3 heading ("late", "single-founder") are already tier O. Figure 6 has no clock
dependency at all.

⇒ **The honest widening we expect from Q1 costs little.** That is the reason to do this properly
rather than defensively.

---

## 2. The questions

### Q0 — How much of the rate fall is saturation, artefact, and real?
**Status: Step 0 ✅ RUN 2026-11-03 (`analyses/2026-11_q0-rate/README.md`): Park's curve read through our model implies S₂ = 0.48, S₃ = 0.27 vs ours 0.45 / 0.25 ⇒ same slowdown; the dispute is the saturation SHAPE (hard wall vs room-left). First read on part (iii): no host-specific slowdown beyond the in-vitro curve. ⚠ Not independent of our captures ⇒ Legs 1–2 still needed. Next: Step 1 (Initial re-admission, per-tape array length, re-estimate from the raw split).**

> Of the fall in editing rate from the pre-transplant window (days 0–10) to the in-vivo window
> (days 10–45), how much is (i) saturation of the array, (ii) measurement artefact from unmatched
> sequencing depth and filter settings, and (iii) a real fall in the per-site rate — and of (iii),
> how much is host-specific rather than simply time-dependent?

The fourth split matters because **the in-vitro arm declines too** ($S_2 = 0.45$), so a real decline
is not automatically a vivo-vs-vitro story.

Three legs: **Leg 1** bound the within-library artefact by stratifying on per-cell TAPE UMIs;
**Leg 2** downsample to match ("intervene, don't condition"); **Leg 3** reconstruct their
calibration (blocked on `0_BulkAmplicon`).

### Q1 — What is identifiable about $\Lambda(t)$, and at what tier?
**Status: not drafted.** The destination. Three tiers: *level* (a scale), *shape* (curvature between
anchors), *free* (an unconstrained $\lambda(t)$).

⚠⚠ **Sharpened 2026-11-02 by the pipeline trace:** the bulk series runs **days 17–45 only**. There
is **no measurement of any kind before day 10**, and none between 10 and 17. The day 0→10 rise in
Park's clock is constrained by one single-cell anchor plus the assumed functional form — i.e. the
steepest quarter of the record is extrapolation. This is a Q1 result that needs no new data to state.

### Q2 — What recording capacity $C(t)$ is available, in both arms?
**Status: identity derived, nothing computed.**

$$C(\mu) \equiv \frac{dE}{d\mu} = \Pr(X < N) \qquad \text{(one more write lands iff the tape is not full)}$$

⭐ Derived 2026-11-02 and it unifies Q2 with Q0's Step 0: the "saturation factor" in the Step-0
decomposition **is** the capacity ratio, so Step 0 emits the first three points of the capacity
curve as a by-product. Intended output is a surface over node age × clade size.

### Q3 — Is the slowdown a rate change, or frailty-driven saturation of heterogeneous tapes?
**Status: not drafted.** A population of constant-rate but *heterogeneous* tapes with a hard cap
produces an aggregate curve that an exponential fits well, and yields $A < N$. ⚠ Park's $A = 4.9553
< N = 6$ is already evidence that per-tape rate heterogeneity exists and is being absorbed into the
asymptote (§H.9). So Q3 is live, not hypothetical, and it is the reason a decline in the *aggregate*
is not a decline in the *per-site rate*.

### Q4 — Which claims depend on the clock, and how?
**✅ COMPLETE — `notes/claim_audit.md`**, 235 lines, claims A1–A8 / C1–C7 / M1–M5 / L1–L6 / H1–H5 /
P1–P4. Headline findings F1–F7 summarised in §1 above. Two threats sit **outside** the rate
programme: R1.17 / §H.9.11 (capture sits inside the distance that builds the tree) and R1.10.

⚠ F3: Supp Fig 4f's "day 41.1 vs 34.1" is **tier O dressed as tier C** — the axis is linearly
anchored depth, not the clock. ⚠ F7: P3's "unique patterns 75,000 → 150,000, week 1→5" is a
diversity statement doing a capacity statement's job and reads as a ~4× deceleration; candidate
**not** a finding (species-accumulation, depth-dependent).

### Q5 — Is there a within-arm depth / recovery confound?
**Status: not drafted; blocked on data we now know how to get.** The one a referee will reach for.
Needs per-entry `n_UMI`, which `Step5` stage 2 discards.

---

## 3. The estimator, in one place

Our own invention — **neither the paper nor the referees define $S_2$/$S_3$.** Source:
`analyses/2026-10_likelihood-engine/src/37_tape_clock.py`.

**Model.** Per tape $z$, arm at day $d$: $X_z \sim \mathrm{Poisson}(\mu_z(d))$ latent writes;
$D_z = \min(X_z, N)$ filled slots, $N = 6$; observed iff $D_z \ge 1$ (an unedited tape reads as
all-`None`, like a missing one).

**Likelihood**, 11 categories, all over $1-e^{-\mu}$:
$\Pr(\text{exact } d) = p_d(\mu)$, $d=1..5$; $\Pr(\text{complete}) = \Pr(X\ge6)$;
$\Pr(\text{censored at } d) = \Pr(X \ge d)$. MLE on a log grid $[0.02, 20]$.

⭐ **Why it survives saturation:** the *mean* of $D$ stops moving, but the *proportions across
categories* do not. The complete fraction reads $\Pr(X\ge6)$ directly, which is strictly increasing
in $\mu$ forever. **0 tapes hit the grid ceiling in any arm** ⇒ no anchor is bound-limited.

**Statistics.** $R_1 = \mu(10)/10$, $R_2 = [\mu(24)-\mu(10)]/14$, $R_3 = [\mu(45)-\mu(10)]/35$
(edits·tape⁻¹·day⁻¹); $S_2 = \mathrm{median}_z R_2/R_1$, $S_3 = \mathrm{median}_z R_3/R_1$,
dimensionless, **null = 1**. 1,000 bootstraps resampling clones.

**Measured:** $S_2 = 0.45\,[0.38, 0.51]$ (in vitro, days 10–24); $S_3 = 0.25\,[0.24, 0.26]$ (in vivo,
days 10–45; per mouse 0.24 / 0.24 / 0.28). $\hat\mu$ medians: Initial **2.848**, Subclone **4.601**,
Mice **5.407**.

**The three-rung ladder** (amendment of 2026-11-02, not yet folded into a re-posted proposal):

| rung | quantity | arrow into it |
|---|---|---|
| 1 | $\mu$, edits/tape | — |
| 2 | $E = \sum_{j=1}^{6}\Pr(X\ge j)$, slots/tape | **saturation** |
| 3 | $\bar E = E/(1-e^{-\mu})$, slots/tape | **depth-0 censoring** |

⚠ **Defect found in my own Step-0 draft:** $\bar E \to 1$, not 0, as $\mu \to 0$, so anchoring
$\bar E(0)=0$ is invalid. Inflation 1.0615 / 1.0101 / 1.0045 at days 10/24/45 ⇒ the early window was
lifted ~5.6% relative to the late one. **Fix: do the decomposition on rung 2, which is 0 at $\mu=0$
by construction.** Keep $\bar E$ only for comparison against Park's censored curve.

**Decomposition** (with $E(0)=\mu(0)=0$, window lengths cancelling):
$$\frac{\tilde S}{S} = \frac{\bar C_{[a,b]}}{\bar C_{[0,10]}}, \qquad
\bar C_{[a,b]} = \frac{E(b)-E(a)}{\mu(b)-\mu(a)}$$

---

## 4. Assumptions, with directions where known

| # | assumption | where | if violated |
|---|---|---|---|
| 1 | Poisson (independent) writes | $X \sim$ Pois | ⚠ measured dispersion **0.44–0.91** vs 1 ⇒ plausibly understates $\mu$ where saturation bites ⇒ **overstates the decline** |
| 2 | hard cap exactly $N=6$ | $\min(X,N)$ | $A = 4.96 < 6$; `monomer_num` to 12; site 6 anomalous ⇒ **same direction as 1** |
| 3 | alphabet threshold separates symbol from junk | read categories | ours, unswept; strict ⇒ raises $\hat\mu$ |
| 4 | one $\mu_z$ per tape per arm | pooling | ⚑ the observed **under**-dispersion argues *against* a wide cell-level rate mixture — bears on R1.10 |
| 5 | day-10 and day-45 cells exchangeable in day-10 history | $R_2, R_3$ | cross-sectional, not a followed cohort; breaks exactly if recovery is depth-dependent |
| 6 | recovery comparable across arms | visibility | ⚠⚠ **the big one. Q5 / Q0 Legs 1–2.** corr(depth, dropout) −0.33 to −0.63 |
| 7 | plug-in $\hat\mu$ in the decomposition | $E, \bar E, C$ | needs the clone bootstrap carried through |
| 8 | PCR does not favour short amplicons | wet lab | ⚑ new 2026-11-02, untested ⇒ **same direction as 1 and 2** |

⇒ **Four independent mechanisms (1, 2, 3, 8) all push toward overstating the decline.** $S_3 = 0.25$
is more likely a lower bound on the rate than an upper one. Worth knowing before quoting it.

---

## 5. Corrections made in this thread — do not re-derive the superseded versions

1. ⚠⚠ **F6, twice.** I claimed Park's $R^2=0.99$ held-out fit and $S_3 = 0.25$ were in genuine
   conflict. They are not: their $E(t)$ is a **phenomenological fit to observed depth**, not a
   mechanism, so it makes no prediction for the latent rate. A population of constant-rate
   heterogeneous tapes with a cap produces exactly such a curve with $A < N$. **No recorded number
   moves; my claim that Q0 adjudicates a contradiction dies.** (See Q3, which is the live version of
   that worry.) ⚠ Never quote $S_{\rm clock}$ and $S_3$ against each other — different quantities.
2. ⚠⚠ **The weekly bulk series does not fix the early window.** It runs days **17–45**. My earlier
   statement that it supplies the $R_1$ denominator was wrong.
3. ⚠⚠ **`monomer_num` 7–12 is probably a parser artefact**, not direct right-tail observations of
   $X$. I had called it the biggest potential gain from the raw layer; the prior has flipped. It
   survives as a **defect check** — over-splitting emits empty sites that read as unedited, biasing
   $\hat\mu$ **down**.
4. ⚠ **"Arms differ 2–6× in sequencing depth" used the wrong library.** That is the GEX block of
   `metrics_summary.csv`. Tape recovery is governed by the `Custom:` block (cols 21–34), never read.
3b. ⚠⚠ **Correction to 3, same day (teaching fig 2):** Park's parser, run unmodified on synthetic
   reads, **never over-counts on a clean 6-site array** (exhaustive over 256 symbols × 6 positions).
   ⇒ `monomer_num` on a clean read is the array's site count, and values ≠ 6 point to **real array
   variants** after all. ⚠⚠ This opens a **competing explanation for $A = 4.96 < N = 6$**: short
   arrays saturate below 6, just as heterogeneous rates do. "A < N ⇒ rate heterogeneity" (R1.1b,
   §H.9) is **not safe to quote** until per-tape array length is tabulated. Details:
   `pipeline_trace.md` §3 box. Assumption 2 (§4) gains a measurable component.
5. ⚠ **Depth-0 censoring is not a hard feature of the assay** — it is a feature of the *EditTable
   format*, reversible one file upstream (`notes/pipeline_trace.md` §4).

---

## 6. What to do first, in order

1. **Read the `Custom:` columns** of the 16 `metrics_summary.csv` files. Cheapest item in the
   programme; corrects a premise. *(Own proposal.)*
2. ✅ *(done 2026-11-03 inside fig 4: gate PASS for Mouse1/2/3 + Subclone, Initial fails)* **Reconstruct `{group}_TAPE_filtered.csv`** from `TAPE_raw` ∩ the EditTable's cell index, with
   the EditTable round-trip as the pre-specified pass/fail. Removes the depth-0 censoring problem
   outright and answers the processing-version provenance question. *(Own proposal; `pipeline_trace.md` §10.)*
3. ✅ *(closed by magnitude 2026-11-03: unparsed ≤ 0.12% of all-None entries, ordinary UMI depth)* **Quantify the high-UMI unparsed rows** — share of missing entries, concentration by TargetBC.
   Ranks high because it bears on **recorded** numbers (the tape axis, row A9). *(Own proposal.)*
4. **Step 0 of Q0**, re-posted with the rung-2 amendment. Free; runs on the edit tables alone.
5. Q0 Legs 1–2, once the UMI layer is in hand.

**Outstanding requests (sent 2026-11-02):** permission to use the `iris` directory files, and the
BAMs. **Still needed and genuinely absent: `0_BulkAmplicon/TAPE_Amplicon_{Global_Summary,Detailed_Counts}.csv`.**
Standing questions for Jihye Park: what Mouse 4 is and why excluded; the fourth Mouse2 capture
(R1-4) absent from the published group; the per-group `TBC_COUNT_THRESHOLD` actually used (code says
100 for all, paper says 20 for mice); mouse $\rho$.

> ⚠ **Update 2026-11-03 (pipeline-trace figs 4–5): the standing questions above are partly answered.**
> Read permission granted 2026-11-02 (READ-ONLY). *Answered by data:* the threshold actually used is
> **20 for the mice, 100 for Initial/Subclone** (the rebuild reproduces our tables exactly at those values);
> "Mouse 4" is the **published Mouse3**, so ask instead why **lab-Mouse3 (A7-8) and Initial channel C1** were
> excluded. The R1-4 captures (Mouse2 A11, 3 barcodes; lab-Mouse4 A15, 13 barcodes) are near-empty, so their
> exclusion needs no explanation. *Still open:* the excluded mouse and C1; mouse ρ; the bulk amplicon files
> (⇒ ask for the **GEO GSE339406 reviewer token**, which covers them and `5_TAPE/`).
