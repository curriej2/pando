# Reviewer comments → routes forward (mapping, 2026-10-30; **REFRESHED 2026-12-06**)

Source: `refs/CancerLT-Response-v1.pdf` (3 referees), read against `refs/metastasis_lineage_recording.pdf`,
`notes/sciphy_notes.md` §H.9, and the state of `analyses/2026-10_likelihood-engine` /
`analyses/2026-10_migration-benchmark`.

**Nothing here is approved and nothing has been run.** Every entry marked ⏳ needs its own proposal under the
approval gate. This file is a decision aid, not a plan of record.

---

# ⭐⭐ REFRESH (2026-12-06) — READ THIS BEFORE THE 30 OCTOBER TEXT BELOW

Everything under "Route labels used throughout" was written on **2026-10-30** and has not been touched since.
This block is the five-week update. **Nothing below has been deleted.** Where a recommendation no longer holds,
it is named here and the entry below carries a ⚠⚠ pointer back to this block. House rule: corrections are
flagged, not silently applied.

## 0. The audit — what the project did between 30 Oct and 6 Dec

**64 of the 66 commits on `main` since 2026-10-30 are prefixed `Q0`** (the editing-rate question). The other two
are the pipeline trace (2026-11-02/03). Every one of those commits is legitimately aimed at **R1.2 — "direct
evidence that recording proceeds at the same rate in the host"** — `notes/foundation_questions.md` opens by
quoting it. But the work recursed: short tapes → second molecules/copies → a refined edit table → the capacity
(F1) rule → per-cell rate spread. Each layer found a real defect that had to be fixed before the rate number was
trustworthy, and the number moved by a factor of 1.6 as a result.

**The consequence for this file: one route-(a) answer in one group got much stronger, one starred recommendation
died, and roughly 22 of the ~25 in-scope referee items stand exactly where they stood on 30 October.**

---

## 1. Items whose answer CHANGED — do not use the 30 October text for these three

### ⚠⚠ R1.1b — "the fitted asymptote $A$ sits below the 6 physical sites; report the effective capacity"
#### The starred recommendation below is **DEAD**. Replaced by something strictly better.

30 Oct text: *"⭐ Our reading is stronger than theirs: a single-rate saturating curve cannot asymptote below the
slot count, so the deficit is **per-tape rate heterogeneity** absorbed into the asymptote — which is a mechanism,
not just a smaller number, and it is the direct argument for $\lambda_z = r_z\Lambda_T\lambda_0(t)$."*

**That argument is not safe to quote.** Two independent findings killed it:

- **Pipeline trace, 2026-11-02 (teaching fig 2).** Park's own `process_chunk`, run unmodified on synthetic reads,
  never over-counts on a clean 6-site array (exhaustive, 256 symbols × 6 positions). But **short arrays saturate
  below 6 without any rate heterogeneity at all.** An array that physically ends after 4 units asymptotes at 4.
- **Q0 Step 1B, 2026-12-04 (`src/67_bulk_capacity.py`).** In the bulk amplicon series, **~51% of reads carry an
  array shorter than 6 units at every timepoint**, and ⭐⭐ the length distribution **does not move between days 17
  and 45** ⇒ short arrays are **constitutive, not write-coupled**. Structural assertion: **0 reads** out of
  562,710 (day 17) and 1,087,086 (day 45) have a filled site beyond `monomer_num`.
- **Q0 Step 1B′, 2026-12-04.** Capacity is **not** a fixed property of a TargetBC either — every tape carries the
  same molecule-to-molecule length mixture. So this is molecule-level array truncation, not a per-tape design flaw.

**What to answer instead — and it is literally what the referee asked for.** The referee asked us to *report the
effective capacity*. We can now report it as a **measured quantity** rather than inferring a mechanism from the
asymptote:

> Mean usable array capacity, measured per entry on the refined single-cell tables (`results/mixture_bias.json`):
> **Initial 5.443 · Subclone 5.470 · day-45 mice 5.357 sites** (null/no-truncation value = 6.000; smaller = more
> arrays physically ending early). Re-scoring each tape at its own capacity moves the fitted asymptote
> **$A$ = 4.9553 → 5.0473 [5.0294, 5.0654]** and the timescale **$\tau$ = 10.7089 → 11.244 [11.144, 11.347]**.

⭐ **This comes with two free credibility statements for the response letter**, both gates from Step 1B:
- our recomputed per-site insertion percentages reproduce Park's own `TAPE_Amplicon_Global_Summary.csv` with
  **max |Δ| = 0.00e+00** over all 5 days × 6 sites;
- re-fitting Park's own series returns $A$ = 4.9555, $\tau$ = 10.7082, $\varphi$ = 1.0840 against their published
  4.9553 / 10.7089 / 1.0839 ⇒ **we have reproduced their clock procedure exactly**, and our refined single-cell
  tables independently reproduce their published anchors (Initial 3.0585 vs 3.028; Subclone 4.4391 vs 4.416).

⚠ **Honest caveat that must travel with the new $A$.** L1's $A$ sits **0.003 outside** Park's published upper CI
limit and $\tau$ **0.16 outside** theirs — i.e. just past the edge of their own stated uncertainty. The pre-set
reading rule called this **MARGINAL, not decisive**: no dated claim in the manuscript moves. **Report the defect
and the direction; do not claim a correction to their dates.**

**Revised recommendation: still (a) in-pipeline, but the content is now a measurement of effective capacity plus a
reproducible defect report, not a heterogeneity argument.** Strictly stronger than the 30 Oct version. ⏳

---

### ⚠⚠ R1.2 — "direct evidence that recording proceeds at the same rate in the host"
#### The headline number below is **superseded**, and it moved in the direction that helps.

30 Oct text, route (a): *"report the per-tape in-vivo rate we already measured: **$S_3 = 0.25$ [0.24, 0.26]**…"*

That estimate was **biased down** — it scored every tape against a 6-site wall when about half of the arrays are
physically shorter. Re-scoring each tape at its own capacity (Q0 Step 1c Stage 3, `results/capacity_refit_summary.json`):

> *Reading rule: $S_3$ = (mean editing speed over days 10–45, in vivo) ÷ (speed over days 0–10, in vitro), median
> over 166 tapes. **$S_3 = 1$ means no slowdown at all**; smaller means the recorder ran slower in the second
> window. $S_2$ is the same ratio for the day-24 in-vitro colonies, so it measures a slowdown with no mouse in it.*

| quantity | 30 Oct value (hard wall) | current value (own capacity, F1) |
|---|---|---|
| $S_3$ — days 10–45 in vivo vs days 0–10 | 0.2504 [0.2378, 0.2574] | **0.3907 [0.3602, 0.4332]** |
| $S_2$ — days 10–24 in vitro vs days 0–10 | 0.4482 [0.3800, 0.5052] | **0.5368 [0.4354, 0.7075]** |

**Array truncation explains 19.5% of the $S_3$ slowdown and 17.7% of $S_2$.** The headline for the letter changes
from "a ~4× slowdown" to **"a ~2.5× slowdown survives"**.

⚠⚠ **A caveat that must be quoted with it.** The own-capacity refit is **approximate**: the pre-set mark check
FAILED on 2026-11-17 — the short-array share among open tapes at depth 3–4 falls 21–30 points between day 10 and
day 45 (and by day 24 in vitro), so the F1 loss model is not exact and **its model error is not inside those CIs**.
The per-mouse spread is also real and unexplained (0.35 / 0.51 / 0.46 under F1).

#### Three new results that strengthen route (a), none of which existed on 30 October

- **Step C1 (2026-11-17) — lineage turnover is NOT the explanation.** The worry that the "slowdown" is really a
  change in *which* lineages are sampled between day 10 and day 45 is answered. Re-measuring the day-10 speed on
  the lineages actually harvested at day 45 gives **$\Delta_{\rm comp} = -0.052$ [−0.111, −0.002]** (no-effect
  value 0; positive would mean composition creates the slowdown). It is **negative**: if anything the day-45
  lineages were slightly *fast* at day 10. Descriptively, mean day-10 depth is **+0.026 edits/tape** for clones
  that reach a mouse against **−0.018** for those that do not, and Spearman(depth, log day-45 share) = **0.01**
  ⇒ **no selection on day-10 editing speed at the lineage level.** ⭐ This is a direct, data-based answer to the
  referee's proliferation-coupling worry and it was not available on 30 October.
- **Step 6C (2026-11-18) — site 6 is not a driver.** Capping capacity at 5 sites moves $S_3$ by **−0.009**
  (no-effect value 0). The "site 6 is mechanistically different" story does not generate the slowdown.
- **Step D1 Parts A and B (2026-12-05/06) — the mixture artefact is bounded.** See §3 below.

**Revised recommendation: (a) + (a+) + (a+++) as before, but with the corrected $S_3$/$S_2$, the capacity
measurement, Step C1's composition answer, and D1's mixture bound.** The ask to Jihye Park for
`TAPE_Amplicon_Detailed_Counts.csv` stands, **plus a new and now higher-priority one: the passaging schedule for
the parallel flask over days 17–45** (it bears on per-division vs per-time editing — see §4). ⏳

---

### ⚠ R1.1 — "the recorder is at its ceiling; restrict the dating window; one combined interval per clone"
#### The supporting arithmetic is computed from **superseded clock constants**.

30 Oct text: *"(i) is already arithmetic we hold: days 34–45 carry **2.7%** of the realised record against 24.4%
of elapsed days, and $dX/dd$ = 15.4 / 51.7 / **144** days per edit·tape⁻¹ at days 21 / 34 / 45."*

Those numbers come from §H.9's budget, evaluated at Park's published $A$ = 4.9553, $\tau$ = 10.7089. Step 1B has
since refit both. The share is already re-measured:

- **day 34–45 share of the realised record: 2.72% [2.66, 2.78] → 3.09% [3.02, 3.16]** (against 24.4% of elapsed days).

⚠ **The sensitivity triple (15.4 / 51.7 / 144 days per edit·tape⁻¹) has NOT been recomputed under $A$ = 5.0473,
$\tau$ = 11.244.** It will move in the direction that slightly *helps* (a larger $A$ − $E$ gap at day 45), but it
is not recomputed here and **should not be quoted from this file until it is.** That is a one-line identity
evaluation, not a run, but it belongs in the record with its provenance.

**The substance of the recommendation is unchanged and, if anything, firmer: (d) narrow + (c) posterior, with (a)
as fallback.** The conclusion that the last quarter of the experiment gets ~3% of the record survives the refit.
⏳

---

## 2. Material the 30 October map did not have at all

### ⭐⭐ §G.5 (notes, 2026-12-05) — the relaxed-clock literature, and it changes how R1.1 should be argued

Three results from Thorne/Kishino/Painter 1998 and Drummond et al. 2006 / Drummond & Suchard 2010 bear directly
on the referees:

- **§G.5.8 — the cost of the wrong clock is wildly asymmetric.** On simulated data that is *not* clocklike,
  analysed under a **strict** clock, the true branch rate falls inside the nominal 95% HPD **only 3–11% of the
  time**. Analysed under a relaxed clock when the data *are* clocklike, coverage is ≈100%. ⇒ **"Using a relaxed
  clock when the clock is strict costs precision; using a strict clock when it is not is catastrophic."**
  ⭐⭐ **This is the published explanation for the number we measured ourselves**: on the migration benchmark,
  given the *true* clock, Park's nominal 95% intervals covered the true seeding day in only **30–90%** of
  early-seeding clones. Two independent routes to the same conclusion — one simulation of ours, one twenty-year-old
  literature result — is a much stronger paragraph for **R1.1** than either alone.
- **§G.5.6 — the non-circular test for rate heritability.** Fit a model that separates rate from time on every
  branch under a prior assuming **zero** rate inheritance, then read the parent–child rate covariance off the
  *posterior*. Shared ancestry is already in the model (it is the tree), so any surviving correlation is
  data-driven and the prior is biased against it. ⭐ This is the design that defeats the circularity objection
  which §G.5.4 shows Thorne stated explicitly — relevant to **R1.10** and **R3-major-3** below, both of which are
  heritability questions with the same confound.
- **§G.5.7 — the field's clocklikeness statistic is $\mathrm{CV}(r_b)$, the CV of branch rates**, and a mammalian
  (marsupial) alignment sits at **0.32 [0.23, 0.43]**. ⇒ our Q0 per-cell spread and the phylogenetics field's
  standard diagnostic are **the same number**, which gives every CV we quote a reference scale a referee will
  recognise.

### ⭐ Q0 Step D1 Parts A and B (2026-12-05/06) — cells differ only mildly, and mixing does not fake the slowdown

> *Reading rule: $\mathrm{CV}(r_c)$ = spread in editing speed across cells. **Null 0** = every cell edits at the
> same speed. $\Phi$ = the share of the observed slowdown that pooling a mixture of cell speeds can manufacture
> on its own. **$\Phi = 0$ means mixing explains none of it; $\Phi = 1$ means all of it is an artefact.***

- **Part A:** in the two arms where the measurement is admissible, $\mathrm{CV} \approx$ **0.129** (Subclone
  [0.118, 0.142]; Initial's robust core 0.129) — **two arms 14 days apart agreeing to ±0.001**, and **less than
  half** the marsupial 0.32, i.e. *more* clocklike than a mammalian alignment.
  ⚠⚠ **In the three mice the Part A likelihood is DEGENERATE and its CVs are inadmissible** — cells with no
  exact-depth entry have no interior maximum and pile onto a shared constant. Do not quote 0.300 / 0.359 / 0.399.
- **Part B:** at the measured spread, mixing manufactures **$\Phi = 0.136$** of the observed $S_3$ slowdown. For
  mixing to fake the whole of it the mice would need $\mathrm{CV}^* = 0.83$ (lognormal) / 0.69 (gamma) —
  **5.4–6.4× the measured value and 2.2–2.6× the marsupial benchmark**. Honest range across defensible inputs:
  **9–21% for $S_2$, 14–26% for $S_3$.** Mechanism: by day 45 the true record is ≈**13.6 write attempts into a
  mean capacity of 5.36 sites**, so a fast cell's tapes only say "≥ capacity" and the fit listens to the slow cells.
- **⚠ Not a correction to $S_3$.** First-order subtraction gives an effective $S_3 \approx 0.48$ (a ~2.1× slowdown
  instead of ~2.5×), but a real correction needs the mixture inside the likelihood. **$S_3 = 0.391$ stands as
  recorded.**

### ⭐ The copies finding (Q0 K4–K6, 2026-11-09/17) — a data-quality defect in Park's published tables

Not asked by any referee, but it bears on **R1.19 — "deposit per-cell edit tables, trees with branch lengths,
frontier/bootstrap intermediates"** and on every robustness item. A cell can carry two molecules of the same tape
in different edit states, and Park's table keeps one by UMI count. The K6 filter removes **86–97%** of copy flips
in the mice and Subclone (35% in Initial), at a cost of **0.14–1.31% of entries made missing** in the real tables.
⇒ if we deposit tables, there is a choice to make about which version, and it should be a deliberate one.

---

## 3. ⭐⭐ The sharpest open question now sits directly under the dating claim

The 30 October text already carries this as a side flag under **R1.2**:

> *"⚠ **Side flag from the same run:** the recorder is **under-dispersed** (dispersion index 0.44–0.76 in the mice
> against 1 for Poisson) — per-cell edit counts are more regular than Poisson, consistent with editing tied to
> division. The engine assumes Poisson editing per branch. Unverified; a model-misspecification flag sitting
> directly under the dating claim."*

**That flag is now sharper, not weaker.** Part A checked whether cell-to-cell rate spread explains it: a CV of
0.13 raises the dispersion index by only ≈ **0.05** (to ≈1.05), so **rate heterogeneity does not account for the
under-dispersion**. It remains unexplained, and the mechanism that would explain it — **editing tied to division
rather than to elapsed time** — is the one assumption under which calendar dating stops being well-posed, because
the clock would then measure divisions and calendar conversion would need a per-lineage growth model.

⚠⚠ **Why this cannot be settled the way Q0 has been asking things.** Per-division and per-time editing are
**exactly unidentifiable from a mean depth-versus-calendar-time curve**: $\Lambda(t) = \lambda_{\rm div}D(t)$ is
reproduced by $\lambda(s) = \lambda_{\rm div}D'(s)$ for any division trajectory $D$. ⇒ *"editing slows in vivo"*
and *"editing is per-division and tumour cells divide more slowly than flask cells"* are **the same claim written
two ways**, and the whole $S_2$/$S_3$ apparatus is degenerate with respect to it. Discriminators that are **not**
on the mean curve, in order of how much we already hold:

1. **Cross-cell depth scatter at fixed harvest time**, against the division-count scatter a growth model implies —
   per-division adds variance with no free parameter. Part A's 0.129 is the hard half, already measured.
2. **Depth versus clone size within one arm at the least-saturated timepoint** (Initial, day 10,
   $\hat\mu \approx 3.0$ against capacity ~5.4). ClonalBC is an independent barcode, so this escapes the
   circularity. Per-division predicts a positive slope; per-time predicts flat.
3. **The flask passaging schedule, days 17–45** — the ask already owed to Jihye Park. It is what makes the bulk
   series readable as a weak test.
4. **A sensitivity bound rather than an identification**: how far do dates move under the most adversarial
   per-division model? That always terminates, and if the shift is inside the posterior width the question does
   not matter for anything we would claim.

**None of these is approved.** Each needs its own proposal. ⏳

---

## 4. Items UNTOUCHED since 30 October — the state below is current for all of these

Listed by name and description so no item hides behind a group label.

**Not started, and recommended routes unchanged:**

| item | what the referee asks | 30 Oct route |
|---|---|---|
| **R1.3** — the single-founder topology comes from a search that penalises crossings | report the frontier $P(\le k)$, the penalty weight, the paired $\delta_k$ with CIs, and the unpenalised topology | (a) + (b) |
| **R1.4** — barcode non-recovery biases founder identity and dates | power to detect a minor second founder; direction and size of the late bias | (b) for both |
| **R1.6** — validation is not demanding enough; benchmark the reconstruction and compare solvers | simulation benchmark with topological accuracy *and* founder-depth error; compare against established solvers | (b) + (b+) — **the anchor; nothing since the Park half finished 2026-10-24, and the Cassiopeia/NJ/LAML arm is not started** |
| **R1.7** — homoplasy argued away rather than quantified | expected independent identical insertions given prefix-sharing, and the effect on branch lengths and founder depth | (a) now, (b) for the depth half |
| **R1.5** — the colonisation outcome may be measuring transcriptional output | refit every Fig 6d model and Fig 6e gene test with pre-TX transcriptional output as a covariate; glycolysis-vs-output correlation; bulk gDNA scoring | (a) ×2 + (x) — ⚠⚠ **flagged below as "should outrank the entire tree programme on priority"; zero work in five weeks** |
| **R1.8** — the lymph-node hub and reseeding may follow from tip imbalance | Metient after downsampling LN tips; results without the pseudo-root; weighting sweep | (a) + (d) |
| **R3-tech-5 / R3-major-4** — robustness of signatures to non-random recovery; resolve outcomes by site | re-cut or restrict the conclusions | (a) + (d) |
| **R1.9** — spatial confound in adherent colonies | dissociate-and-replate, **or** report the PATH-estimated persistence timescale vs generations spanned | (a) via PATH |
| **R1.10** — correlation of per-cell edit depth with the fitness index | within each clone and inside the pre-TX colonies | (a) — ⚠ we have independent evidence it will **not** come back null |
| **R3-major-3** — decay of expression similarity with phylogenetic distance; generations of persistence | quantify it; compare within-colony to the pre-injection pool | (a) — ⭐ structurally the variogram we already built (`73`), different readout |
| **R1.12** — human cohort support for glycolysis / ENO1 | TCGA or another LUAD cohort, association-only | (x)-ish, cheap, high rhetorical return |
| **R1.13** — are trees, dates and gene modules stable if the in-vivo cell threshold is raised | plus the fraction of cells near the minimum | (a) |
| **R1.14** — ClonalBC collision rate and cells with >1 barcode | report both | (a) — ⭐ validated fix (merge ClonalBCs whose tape consensus matches) still never applied to the mouse/Pre-TX arms |
| **R1.15** — justify the doublet rate, or show results unchanged at a higher one | — | (a), not ours, cheap |
| **R1.16** — cells removed by the cross-clone collision screen, per clone | confirm it does not use tissue of origin | (a), pure reporting |
| **R1.17** — motivate the starting-tree distance formula | — | (a) writing — ⚠⚠ leads straight into the R1.5 confound; still a co-author conversation to have deliberately |
| **R1.18** — recorder comparison normalised to a common basis | information per cell, or branch points resolved | (a) |
| **R1.19** — deposit per-cell edit tables, trees with branch lengths, intermediates | — | (x) logistics — ⚠ see the copies finding in §2 |
| **R3-tech-4** — clone-level reproducibility of the Fig 5g fitness associations | across the three clones | (a) + (d), likely ends in (d) |
| **R3-minor-6** — "single founder" versus a narrow bottleneck | reword or demonstrate | (d), concede |
| **R3-tech-2** — extract temporal information from Mouse 1 | heterochronous analysis, or state the limitation | (d) for this revision |
| **R2 / R3-major-1/2** — novelty, scale, over-claiming | framing | (x) — **the comment most likely to decide the paper's fate; no computation fixes it** |

**Partly advanced by the pipeline trace (2026-11-02/03):**

- **R3-tech-3** — *"why do TargetBC-count distributions have a low-recovery tail while edit-count distributions are
  tighter, and is processing uniform?"* The trace decomposed the `None` degeneracy into captured-unedited,
  unparsed and not-captured (**0.32–0.71%** of all-`None` entries in the mice, 2.64% in Subclone), and established
  that our tables **are** Step5 output (gate exact, 0 mismatches over 61M site entries for Mouse1/2/3 + Subclone).
  ⚠ Also found: the per-capture **`Custom:` block of `metrics_summary.csv` (cols 21–34) — which is where TAPE
  recovery depth actually lives — has never been read**, and it is on disk for all 16 captures. That read is the
  cheapest remaining input to both R3-tech-3 and R1.2. Still its own proposal.

**Posterior-route blockers (gate (c) on Park data) — all five unchanged since 30 October:** $\Lambda_{\rm pre}$
fixed at 0 in the engine against a founder carrying ≈1.21 edits/tape; the three dated clones' cell sets
unreconciled (194–249 vs 153–229 vs 153/208/229 vs Park's own Step7a 154/210/177); mouse $\rho$ unknown; the joint
editing/dropout fit; cost at $k$ = 166.

⏳ **The gate probe proposed 2026-10-29 is now partly answered by other means.** It asked for expected slots filled
per cell in days 34–45 counting only tapes with room. Step 1B supplies the record share (**3.09%**) and Part B the
mean capacity (**5.36 sites**) and the day-45 attempt count (**≈13.6**). The probe as written may no longer be the
cheapest route to that decision — worth re-reading before proposing it.

---

## 5. Priority, restated after the audit

> ⭐⭐ **SUPERSEDED IN PART, 2026-12-07 — Justin set the direction: the foundation is HERITABILITY, not the clock.**
> New analysis `analyses/2026-12_heritability/` (its CLAUDE.md is the complete handoff); root `CLAUDE.md` thread
> **0-HERIT**. The ordering below stands for the *breadth* items, but the headline investment is now **R1.5 / R1.17 /
> R1.9 / R3-major-3 / R1.10 / R3-tech-5** — the Figure 6 cluster — on the reasoning that `claim_audit.md` §8.1 makes
> the calendar claims four numbers the title survives without, while F5 makes Figure 6 **clock-free** and §8.4 (written
> 2026-11-02, then not acted on) says its threats are *"not helped by better rate estimates"*. **Q0 is parked**
> (root `CLAUDE.md` 0-RATE-PARKED); its surviving product is the observation model, not $S_3$.


The 30 October summary said **"(a) in-pipeline carries most of the response by count"**, that **R1.5 "should
outrank the entire tree programme on priority"**, and that the reporting and QC items are **"owed regardless of
method"**. Five weeks later, all of R1.5, all of the reporting and QC items, and all three heritability items are
at zero, while one route-(a) answer under R1.2 has been rebuilt three times.

**Nothing in the Q0 work was wasted** — $S_3$ moved from 0.250 to 0.391 and would otherwise have gone into the
letter wrong, and R1.1b's planned answer would have gone in indefensible. But the response is graded on breadth
across ~25 items and we currently have depth on one.

**Recommended ordering from here, each item still its own proposal:**

1. **The reporting and QC items** (R1.13 threshold stability · R1.14 ClonalBC collisions · R1.15 doublets ·
   R1.16 collision screen · R1.18 common-basis recorder comparison · R3-tech-3 recovery tails). Days each, not
   weeks, and owed whatever method the revision settles on.
2. **R1.5 — the transcriptional-output confound**, if it is ours (see §6). The 30 October note that it outranks
   the tree programme has not been revisited and I still believe it.
3. **R1.6 — the benchmark**, specifically reading out **our own 48 dating chains**, which finished 2026-10-26 and
   have never been scored against the benchmark's known truth. The report script is the "NEXT" that Q0 overtook.
4. Only then back to the rate.

---

## 6. Non-analysis blockers, none of which has moved

- **Ownership of R1.5(i) and (ii).** The 30 October text says this *"should be confirmed explicitly rather than
  assumed"*. Five weeks on it is still assumed. One email.
- **The revision deadline.** It does not appear anywhere in `notes/`, `CLAUDE.md` or this file. Everything above
  about priority is unreadable without it.
- **Standing asks to Jihye Park:** mouse $\rho$ (total viable cells or tumour mass per organ at day 45);
  `TAPE_Amplicon_Detailed_Counts.csv`; the GEO GSE339406 reviewer token for `TAPE_filtered` + bulk amplicon;
  **the flask passaging schedule days 17–45** (new, raised in priority by §3); why days 38/45 were sequenced on a
  different instrument.

---


## Route labels used throughout

| label | what it means |
|---|---|
| **(a) in-pipeline** | a fix or a reported number inside the published parsimony/consensus pipeline |
| **(b) benchmark** | measure the property on simulated data with known truth (`2026-10_migration-benchmark`) |
| **(c) posterior** | the likelihood engine + HMC-within-Gibbs (`2026-10_likelihood-engine`) |
| **(d) narrow** | concede in the text; change what is claimed rather than how it is computed |
| **(x) out of scope** | experimental, or owned by someone else on the author list |

**The single most important structural fact for the decision:** R1.6 asks for a simulation benchmark of the
reconstruction pipeline under observed dropout, insertion spectrum and saturation, reporting topological accuracy
*and* founder-depth error. That is the validation the posterior route needs anyway. The two are one deliverable,
not two — which is the main reason (c) is cheaper than it looks.

---

# GROUP A — topology, founder count, dating (the contested pile)

### R1.1 — recorder at its ceiling; restrict the dating window; one combined interval per clone

> ⚠⚠ **This entry is from 2026-10-30 and is OUT OF DATE — see the REFRESH block at the top of this file before using it.** Kept unedited as the record of what was recommended.
> *(What changed: the day 34–45 record share is re-measured at 3.09%; the $dX/dd$ sensitivity triple is
> computed from superseded clock constants and must be recomputed. The recommendation itself stands.)*

*What is really asked:* (i) state the latest day at which the recorder resolves; (ii) stop calling the two late
clones "dated"; (iii) replace the separate horizontal/vertical bars in Fig 3e with one interval that propagates
clock, tape resampling and consensus threshold together.

| route | benefit | drawback |
|---|---|---|
| **(a)** nested bootstrap over clock × tapes × threshold | literally what they asked; small code change | still excludes topology uncertainty, so it stays over-confident. Benchmark evidence: given the **true** clock, Park's nominal 95% intervals covered the true seeding day in only **30–90%** of early-seeding clones (95% = honest) |
| **(c)** posterior interval on the liver-cell MRCA | covers 50/80/95% of true node dates at 50/80/95% (3,407 nodes, painted clones) — the only calibrated interval available | honesty depends on the tree prior: under a 10× wrong ρ, coverage falls to 17/35/54% and the dates are biased. Mouse ρ is unknown ⇒ must be sampled or bracketed |
| **(d)** "bounded from below" for the two late clones | free; the referee has written the concession for you | gives up a headline number |

(i) is already arithmetic we hold: days 34–45 carry **2.7%** of the realised record against 24.4% of elapsed days,
and $dX/dd$ = 15.4 / 51.7 / 144 days per edit·tape⁻¹ at days 21 / 34 / 45.

**Recommended: (d) + (c), with (a) as the fallback if (c) cannot be Park-calibrated in time.** ⏳

### R1.1b — fitted asymptote $A$ < 6 sites; report effective capacity

> ⚠⚠ **This entry is from 2026-10-30 and is OUT OF DATE — see the REFRESH block at the top of this file before using it.** Kept unedited as the record of what was recommended.
> *(What changed: the ⭐ per-tape-rate-heterogeneity argument below is **DEAD**. ~51% of arrays are
> physically shorter than 6 units and the length distribution is static, so the asymptote deficit is
> constitutive array truncation. Report measured effective capacity instead.)*

(a) only. $A$ = 4.9553 against $N$ = 6. ⭐ Our reading is stronger than theirs: a single-rate saturating curve
*cannot* asymptote below the slot count, so the deficit is per-tape rate heterogeneity absorbed into the asymptote —
which is a mechanism, not just a smaller number, and it is the direct argument for $\lambda_z = r_z\Lambda_T\lambda_0(t)$.
Cheap and strengthens the paper. **Recommended: (a).**

### R1.3 — the single-founder topology comes from a search that penalises crossings

*What is really asked:* report the frontier $P(\le k)$ across crossing counts, the penalty weight $\lambda$, the
paired differences $\delta_k$ with CIs, and the topology with the penalty **off**; and say whether Mouse 1's trees
in Fig 4a were penalised too.

| route | benefit | drawback |
|---|---|---|
| **(a)** report the frontier values that already exist | directly answers; they are intermediate outputs of a search already run | if the unpenalised tree implies several crossings, this *creates* a problem in the Results rather than closing one |
| **(b)** false-negative rate of the frontier on simulated two-migration metastases | the single most useful number a referee could be handed here; **already measured** | favourable to parsimony in known ways (exact organ labels, one organ pair, no collision screen) |
| **(c)** posterior $P(k = j)$ over seeding counts | organ labels never enter the likelihood, so the count is read off trees that were never penalised — the cleanest possible answer to "it's a property of the objective function" | needs Park-calibrated inputs; and ⚠⚠ see the honesty note below |

Already in hand from (b): **96.0% correct counts on 1,200 clones**; errors almost all **under-counts**, which is
exactly the single-founder false negative; one failure region (several *early* seedings at ρ = 0.1, 40–45% correct).

⚠⚠ **Honesty note on (c).** In the showcase clone S0603, $P(k=3) = 0.68$ turned out to be a near-uniform split over
three orderings of lineages separated by 4.5 h (36/32/33%) — the posterior was right to be unsure, but 0.68 was not
evidence for the true count. If (c) is used here, report the orderings alongside the count or the number will be
over-read.

**Recommended: (a) for the reporting ask — it is owed regardless — plus (b) as the quantitative answer. (c) if
Park-calibrated.** ⏳

### R1.4 — barcode non-recovery biases founder identity and dates

*Two distinct asks.* (i) power to detect a second founder present as a minor fraction; (ii) direction and size of
the late bias from founders being disproportionately non-recovered.

| route | benefit | drawback |
|---|---|---|
| **(b)** power curve from simulation: detection rate vs minor-founder fraction, at the per-tissue recovery fractions in Supp Fig 3a | gives an explicit number for (i), which is what they asked for; the generator already paints/grafts multi-founder clones | the simulator's dropout is our model, not measured Park dropout — gated on the joint editing/dropout fit |
| **(b)** founder-depth error against known truth, which converts to days | (ii) directly; and it is the same quantity R1.6 asks for | same gate |
| **(c)** posterior separates the liver-cell MRCA from the seeding event natively (the seeding window is the branch above the MRCA) | the bias they describe stops being a bias and becomes part of the interval | ⚠ the window is wide where it matters: 10.5 d in the early showcase clone |

⚠ Note the two biases run **opposite**: consensus truncation makes dates too early; sample-MRCA-later-than-founder
makes them too late (§H.9.7). They do not obviously cancel, and neither has been measured on Park. (b) measures both.

**Recommended: (b) for both asks; (c) strengthens (ii) if available.** ⏳

### R1.6 — validation is not demanding enough; benchmark the reconstruction; compare solvers

The anchor comment for the whole decision.

| route | benefit | drawback |
|---|---|---|
| **(b)** simulation benchmark: topological accuracy + founder-depth error under observed dropout/spectrum/saturation | exactly what is asked; **Park half already done** (1,200 clones); doubles as the validation the posterior needs | needs the joint editing/dropout fit to be Park-calibrated rather than toy-calibrated |
| **(b+)** add Cassiopeia (and/or NJ, LAML) as a third arm on the same simulated data | answers the "compare against established solvers" half and the Cassiopeia-vs-bespoke question in one table | not built; a third pipeline to stand up and validate |
| **(c)** posterior as a fourth arm | shows the bespoke solver is not the ceiling | largest cost |

⚠ The solver-choice question (Cassiopeia in vitro, bespoke in vivo) also needs a **prose** answer — why the
difference — independent of any benchmark.

**Recommended: (b) + (b+). This is the load-bearing deliverable; I would build the revision around it.** ⏳

### R1.7 — homoplasy argued away rather than quantified

*What is asked:* given the number of cells sharing a prefix, how often are independent identical insertions expected
at the same position, and what does that do to branch lengths and founder depth?

Mostly **(a)**, from numbers already measured on Park: $q = \sum_i \xi_i^2 \approx$ **0.0170** (probability two
independent edits match; effective alphabet $1/q \approx 57$); birthday threshold $m^* = \sqrt{2/q} \approx$ **11**
independent writes per prefix clade; **96%** of prefix nodes sit below $m^*$; the top 1% of nodes carry 65% of all
homoplasy; measured recurrence **0.03–0.11 per level-0 prefix node** in the mice (0.4–1.1% of nodes with any).

**(b)** adds the second half of the ask — what it does to inferred founder depth — against known truth.
**(c)** weighs each match by how common the symbol is rather than counting matches; the A4 counterfactual shows
P(true order) running 0.98 → 0.63 as the shared symbol's share of edits goes 0.1% → 4.4%.

⚠ Relevant to the referee's framing: homoplasy matters most for the two late clones, and our measured recurrence is
**low in the mice** but concentrated — so the honest answer is "rare, and removable where it concentrates", not
"negligible everywhere". The Subclone arm is where it is not negligible.

**Recommended: (a) now; (b) for the founder-depth half.** ⏳

### R3-minor-6 — "single founder" vs a narrow bottleneck

**(d)** almost entirely, and I would concede it. Our own §H.9.4 reading reached the same conclusion independently:
the frontier supports *non-rejection* ("the extra crossing buys only $\delta$ insertions, not distinguishable from
zero"), not demonstration. ⚠ The KH test is additionally anti-conservative here because both topologies come from the
same search on the same data. Rewording to "a single resolved seeding lineage / near-monoclonal bottleneck" costs
nothing and removes an attack surface. **(b)**'s false-negative rate supports whatever wording is chosen.

### R3-tech-2 — extract temporal information from Mouse 1

| route | benefit | drawback |
|---|---|---|
| **(c) + heterochronous tips** | would unlock day-10 Pre-TX cells as a genuine time anchor and in principle date Mouse 1's events | ⚠ not built; the engine fixes all tips at $t$ = 1 and the ratio transform enforces ultrametricity. Standard in phylodynamics, so bounded work — but it is new code plus new validation, on top of everything else |
| **(d)** state the limitation and the scope of the temporal claims | the referee explicitly offers this ("If technical limitations prevent such analysis, these limitations... should be clearly discussed") | gives up the most-requested extension |

**Recommended: (d) for this revision.** This is where the capacity limit bites hardest, and attempting it would put
the newest, least-validated part of the engine on the critical path.

---

# GROUP B — the clock (R1.2, Referee 2's clock paragraph)

> ⚠⚠ **This entry is from 2026-10-30 and is OUT OF DATE — see the REFRESH block at the top of this file before using it.** Kept unedited as the record of what was recommended.
> *(What changed: $S_3$ = 0.25 below is superseded by 0.3907 [0.3602, 0.4332] and $S_2$ = 0.45 by 0.5368;
> three new supporting results exist (Step C1, Step 6C, D1 Parts A/B); the under-dispersion side flag is
> now the sharpest open question — REFRESH §3.)*

*What is asked:* direct evidence that recording proceeds at the same rate in the host; failing that, a mid-window
cohort, or the IVIS series as a consistency check.

| route | benefit | drawback |
|---|---|---|
| **(a)** report the per-tape in-vivo rate we already measured | **S₃ = 0.25 [0.24, 0.26]** (rate days 10–45 in vivo ÷ days 0–10 in vitro; 1 = unchanged), per mouse 0.24/0.24/0.28, all 166 tapes, saturation removed. This is a measurement *in the host* — more than the paper currently claims | the 0–10 baseline is in vitro, so "host slows editing" and "rate declines with time" stay conflated. One in-vivo timepoint cannot give the shape within 10–45 |
| **(a+)** per-tape rate **across tissues within Mouse 1** (lung primary vs lymph node) | ⭐ directly tests the proliferation-coupling worry the referee raises, using the paper's own observation that the lung primary proliferates least. No new experiment | ⚠ cells within a lesion share ancestry ⇒ effective unit is the clone; needs Mouse 1's polyclonal compartments and a clone bootstrap. Underpowered in the focal liver lesions |
| **(a++)** edit depth vs per-cell transcriptional output; editor transcript levels pre-TX vs in vivo | exactly the two checks the referee names; both from matrices on disk | output-dependence of recovery contaminates it — overlaps the R1.5 confound |
| **(a+++)** IVIS series in Fig 1b: does a liver signal appear at a time compatible with the early date? | independent of the recorder entirely; data already in the paper; referee suggested it themselves | coarse; a consistency check, not a rate measurement |
| **(c)** in-vitro clock as a **prior** on $\Lambda_T$, not a frozen constant | makes the flask-equals-tumour assumption testable: if the in vivo data pull away from the prior, that is a finding | ⚠ the clock *shape* is a ridge, not a thing the data pin down — the same edits fit fast-early and fast-late clocks implying different dates |
| **(x)** mid-window harvest cohort | the only thing that truly fixes it; referee calls it "the most valuable addition" | new animal experiment |

**Honest statement I would put in the letter:** the in-vitro decline continued to day 45 predicts the observed
in-vivo depth, so the mouse data do **not require** a host-specific rate change; nor do they **exclude** one. The
in-vitro arm declines too (S₂ = 0.45 [0.38, 0.51] over days 10–24), so this is a rate that falls throughout rather
than a vivo-vs-vitro story.

⚠ **Side flag from the same run:** the recorder is **under-dispersed** (dispersion index 0.44–0.76 in the mice
against 1 for Poisson) — per-cell edit counts are more regular than Poisson, consistent with editing tied to
division. The engine assumes Poisson editing per branch. Unverified; a model-misspecification flag sitting directly
under the dating claim.

**Recommended: (a) + (a+) + (a+++), and ask Jihye Park again for `TAPE_Amplicon_Detailed_Counts.csv`** (per-tape
amplicon counts would constrain the shape far better than five pooled means can). ⏳

---

# GROUP C — the recovery confound (Referee 1's stated main concern)

### R1.5 — the colonisation outcome may be measuring transcriptional output

| ask | route | note |
|---|---|---|
| (i) refit every Fig 6d model and Fig 6e gene test with per-clone pre-TX transcriptional output as a covariate | **(a)**, cheap regressions | the decisive computational work in the whole response; **no tree method touches it** |
| (ii) correlation of per-clone glycolysis score with per-clone output in the pre-TX pool | **(a)**, trivial | — |
| (iii) score colonisation from **bulk gDNA amplicon** barcode sequencing per tissue | **(x)** experimental, but the assay already exists in the paper (Fig 2d/2e) | the referee calls this the decisive one |

⚠ Their point that adjusting for pool abundance does not help — because pool abundance is itself estimated from
recovered single-cell data — is correct and is the reason (iii) carries the weight.

**This should outrank the entire tree programme on priority.** If (i)/(ii) are owned by someone else on the author
list, that should be confirmed explicitly rather than assumed.

### R1.8 — lymph-node hub / reseeding may follow from tip imbalance

**(a)** entirely: Metient after downsampling LN tips to match the primary; results without the pseudo-root; a
sensitivity sweep across weighting schemes. **(d)** for the reseeding arm — present as provisional until shown.
⚠ The mechanism they propose (parsimony labels internal nodes with the over-represented tip label) is sound and the
downsampling test is the right one. Our own compatibility work is not the right tool here.

### R3-tech-5 / R3-major-4 — robustness of signatures to non-random recovery; resolve outcomes by site

**(a)**. R3-major-4 is partly **(d)** — either resolve glycolysis-vs-site (LN dissemination vs liver metastasis) or
restrict the conclusions to the contexts analysed. Note Fig 6 pools "any secondary site" while Fig 5 is liver-only,
which is a genuine inconsistency worth fixing in the text even if the analysis is not re-cut.

---

# GROUP D — reporting and QC (owed regardless of method)

| # | ask | route | state |
|---|---|---|---|
| R1.13 | trees/dates/gene modules stable if the in-vivo cell threshold is raised; fraction of cells near the minimum | (a) | ⚠ threshold is ≥20 tapes in vivo vs ≥100 in vitro; we apply these filters ourselves already |
| R1.14 | ClonalBC collision rate; fraction of cells with >1 barcode | (a) | partly in hand: MOI 0.3 ⇒ **14.3%** multi-integrants, and puromycin selects for them; our ground truth saw 11 groups → 8 colonies ⇒ Fig 6's logistic models have effective $n$ < 1,229. ⭐ We have a validated fix never applied to the mouse/Pre-TX arms: merge ClonalBCs whose tape consensus matches |
| R1.15 | justify the doublet rate, or show results unchanged at a higher one | (a) | not ours; cheap re-run |
| R1.16 | cells removed by the cross-clone collision screen, per clone; confirm it does not use tissue of origin | (a) | pure reporting |
| R1.17 | motivate the starting-tree distance formula | (a) writing | ⚠⚠ see below |
| R1.18 | recorder comparison normalised to a common basis (information per cell, or branch points resolved) | (a) | information-per-cell is computable from $q$ and the depth distribution |
| R1.19 | deposit per-cell edit tables, trees with branch lengths, frontier/bootstrap intermediates | (x) logistics | ⚠ check what is releasable before promising |
| R3-tech-3 | why TargetBC-count distributions have a low-recovery tail but edit-count distributions are tighter; uniform processing | (a) | this is the depth-0 censoring / recovery-depth coupling we have characterised — we can answer it better than the paper currently does |
| R3-tech-4 | clone-level reproducibility of the Fig 5g fitness associations across the three clones | (a) + (d) | with $n$ = 3 clones, likely ends in (d) |

### ⚠⚠ R1.17 deserves a decision, not just an answer

The honest motivation for the $1 - \mathrm{shared}/\sqrt{L_i L_j}$ distance leads straight into §H.9.11: the
normalisation puts **per-cell capture inside the distance that builds the trees**, and recovery odds rise ~8.6× per
SD of log total counts (their own Supp Note 1). Those trees define the 349-gene heritable set on the Subclone
colonies. Direction if real: **inflation**; magnitude unknown.

Referee 1 has not connected 1.17 to 1.5 — but 1.5 is already their main concern, and answering 1.17 carefully places
the two next to each other. **This is a co-author conversation to have now, deliberately, rather than a discovery in
round two.** Their existing defences (residualisation, two statistics at ρ = 0.86 — ⚠ on the *same* tree,
out-of-sample prediction in 3 mice, OXPHOS null) are relevant but do not dispose of it.

---

# GROUP E — heritability and state persistence

| # | ask | route | note |
|---|---|---|---|
| R1.9 | spatial confound in adherent colonies; dissociate-and-replate, **or** report the PATH-estimated persistence timescale vs generations spanned | (x) for the replate; **(a)** for the PATH option | the PATH route is computational and the referee explicitly offers it as an alternative — much the cheaper path |
| R1.10 | correlation of per-cell edit depth with the fitness index, within each clone **and** inside the pre-TX colonies | (a) | ⚠ we have independent evidence this is real: measured per-tape rate heterogeneity, and corr(depth, dropout) −0.33 to −0.63 unchanged in the best-captured decile. If edit depth tracks state, the edit-scaled branch lengths in Figs 3–5 mix elapsed time with cell state. Do not assume this comes back null |
| R3-major-3 | quantify decay of expression similarity with phylogenetic distance; estimate generations of persistence; compare within-colony variation to the pre-injection pool | (a) | ⭐ this is structurally the **variogram** we already built (`73`): similarity of profiles against lineage relatedness, with the disjoint tape split that defeats the circularity. Different readout (expression, not dropout), same design |

⚠ R1.9 and R3-major-3 are the same underlying worry — "heritable" may be autocorrelation over a few generations —
and a single persistence-timescale analysis answers both.

---

# GROUP F — external validation

**R1.12** (human cohort support for glycolysis/ENO1): **(x)** in the sense that it is not our method, but it is
computational and cheap relative to its rhetorical value — TCGA/other LUAD cohorts for ENO1 or glycolytic score vs
metastasis-free survival. Referee 1 pre-concedes it will be "cruder, association-only". Low risk, high return.

---

# Out of scope here (experimental / biological)

R1.5(iii) DNA-based colonisation · R1.9 replate · R1.11 ENO1 functional test · R3-tech-1 other cell lines ·
R2 and R3-major-1/2 on novelty, scale and over-claiming (writing + experimental, and the hardest to answer).

⚠ Referee 2 and Referee 3 both question whether the technology produced insight unavailable by conventional
barcoding. That is a framing problem no computation fixes, and it is the comment most likely to decide the paper's
fate at this journal. Worth noting that the **time-resolved** claims are the paper's answer to it — which is an
argument for making the dating defensible rather than dropping it.

---

# Summary: where each route is load-bearing

- **(a) in-pipeline** carries most of the response by count: all of Group D, all of Group C's computational asks,
  Group E, R1.1b, R1.7's first half, Group B's measurements.
- **(b) benchmark** carries R1.6 (the anchor), and strengthens R1.3, R1.4, R1.7. **It is the one deliverable that
  serves the referees and validates the method at the same time.**
- **(c) posterior** is genuinely better than (a) on R1.1's calibrated interval and R1.3's penalty-free count, and
  on nothing else in the response. Everywhere else it is equal or slower.
- **(d) narrow** is the right answer, not a retreat, on R3-minor-6, R3-minor-5, R3-minor-7, R3-tech-2, and the two
  late clones in R1.1.

**Blockers that gate (c) on Park data**, unchanged: $\Lambda_{\rm pre}$ fixed at 0 in the engine (their founder
carried ≈1.21 edits/tape); the three dated clones' cell sets unreconciled (194–249 vs 153–229 vs 153/208/229 vs
Park's own Step7a 154/210/177); mouse ρ unknown (a 10× error moves liver-ancestor dates 1.5–3.2 d, beyond their
half-widths, excluding the truth in 4/4 arms); the joint editing/dropout fit; cost at $k$ = 166 (11.8 s/iteration,
warm-ups 5–34 h, four $n$ = 259 clones failed ASDSF).

**⏳ Gate probe proposed 2026-10-29, not yet approved:** expected slots filled per cell in days 34–45 counting only
tapes with room, under the fitted per-tape rates — the number that decides whether the late clones are "wide but
dated" or "bounded from below", and therefore whether (c) is worth Park-calibrating for R1.1 at all.
