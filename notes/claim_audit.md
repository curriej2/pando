# Claim audit: which published claims need the clock, and which only need monotonicity

**Question Q4 of the foundation set (2026-10-31).** No computation beyond arithmetic on the
manuscript's own fitted constants. Source: `refs/metastasis_lineage_recording.pdf` (bioRxiv
2026.08.10.744013). Companion: `notes/reviewer_map.md` (referee comment → route),
`notes/sciphy_notes.md` §H.9 (methods close read), `notes/data_inventory_labcopy.md` (what data exists).

**Why this first.** Everything we might measure about the editing rate is expensive and partly
non-identifiable. Before spending any of it we should know *which sentences in the paper actually
depend on the answer*. A claim that survives any monotone clock needs no rate work at all — it needs
only to be re-stated in the units it is already supported in.

---

## 1. The tiers

Let $d$ = observed consensus edit depth (**slots/tape**, range 0–$N$ with $N=6$), $\Lambda(t)$ =
cumulative expected writes per tape (**edits/tape**), and $E(t)$ = expected filled slots per tape.
Park fit $E(t)=A(1-e^{-t/\tau})$ with $A = 4.9553$ slots/tape, $\tau = 10.7089$ d. Write $t(\cdot)$
for its inverse — the map from depth to day that every date in the paper passes through.

Each claim is tagged by **what it needs from $t(\cdot)$**:

| tier | needs | breaks if | immune to |
|---|---|---|---|
| **O** — ordinal | only that $t(\cdot)$ is increasing | depths are wrong (homoplasy, dropout, tree error) | *every* rate question: scale, shape, in-vitro→in-vivo transfer |
| **A** — anchored | the *shape* of $t(\cdot)$ between two by-design anchors (day 10 transplant, day 45 harvest) | the shape is wrong (e.g. front-loaded vs uniform) | a uniform rescaling of the rate — the anchors absorb it |
| **C** — calendar | $t(d)$ as a number of days | scale **or** shape is wrong | nothing |

and by **what else it depends on**, which the clock cannot fix:

- **T** — tree topology only (no branch lengths).
- **B** — branch lengths in *edits*, not days.
- **R** — which cells and clones were recovered.

**Reading rule for the tables.** A claim tagged **O** or **T** is not at risk from Q0–Q2 at all.
A claim tagged **A** is at risk only from the *shape* question. Only **C** is at risk from everything,
and the last column gives the strongest version of that claim that drops to **O** or **A**.

---

## 2. Abstract and title

| # | claim | tier | attacked by | strongest clock-free restatement |
|---|---|---|---|---|
| A1 | metastatic potential is present before dissemination | — (R) | R1.5, R3-tech-5 | unchanged |
| A2 | colonization predicted by a pre-existing glycolytic state | — (R) | R1.5 | unchanged |
| A3 | ENO1 also predicts further spread | — (R) | R1.5 | unchanged |
| A4 | trees trace each liver metastasis to **a single founder** | T | R1.3, R1.4, R1.7, R3-minor-6 | unchanged (topology, not time) |
| A5 | …of **known pre-transplant state** | T + R | R1.4 | unchanged |
| A6 | **dating each dissemination event** from the primary lung | **C** | R1.1, R1.2, R2, R3-tech-2 | "ordering each dissemination event relative to the others and to transplant" |
| A7 | hypoxia did not predict colonization when scored before transplant | — (R) | R3-tech-5 | unchanged |
| A8 | potential is transmitted along the lineage rather than acquired after seeding | T + R | R1.9, R1.10, R3-major-3 | unchanged |

⭐ **F1. The headline sentence contains exactly one calendar clause, and it is subordinate.** The
main verb of A4–A6 is *trace … to a single founder*; *dating* is an appositive. The title claim —
"a pre-existing, heritable cell state underlying metastatic potential" — rests on A1/A2/A7/A8, none
of which touch the clock. **If every date in the paper were withdrawn, the title would still stand.**
That is the single most useful thing this audit establishes, and it should shape how much we are
willing to spend defending day numbers.

---

## 3. Figure 3 — "A recorder clock dates the liver metastases as late, single-founder events"

| # | claim | tier | attacked by | strongest clock-free restatement |
|---|---|---|---|---|
| C1 | each metastasis is a single lung→liver migration founded by one cell | T | R1.3, R1.7, R3-minor-6 | unchanged — but see ⚠ below on *non-rejection* |
| C2 | M3-GCATTAGCGA ≈ day 21; M3-TTTGGAAACC and M2-GCATTAGCGA ≈ day 34 | **C** | R1.1, R1.2, R2 | — (this is the irreducibly calendar claim) |
| C3 | the distance ratio reproduces the **ordering** without invoking the clock ($R$ = 0.57, 0.44, 0.13) | **O** | R1.1 (partly) | already at tier O — the model for everything else |
| C4a | the two estimators agree **to within half a day** on the early clone | **C** | R1.1 | "the two estimators agree on the ordering and on which clone is well-resolved" |
| C4b | …and agree on **a late dissemination** for the two near-saturation clones | **A** | R1.1 | "both estimators place the two near-saturation clones after the early one" |
| C5 | per-tissue lineage growth peaks later in liver than lung (day 41.1 vs 34.1, no overlap) | **O** ⚠ | R1.1 | "the liver peak is deeper on the edit axis than the lung peak in 3/3 clones, with no overlap" |
| C6 | day-10 Pre-TX cells graft **entirely basal** to the lung–liver divergence | T | R1.4 | unchanged |
| C7 | the liver lesions are genuine post-transplant seedings, not pre-existing subclones | T + O | R1.4 | unchanged |

⭐ **F2. Both load-bearing words in that section heading are already clock-free.** *Single-founder* is
C1/C6 (tier T). *Late* is carried by C3 at tier O and C6 at tier T. Only the specific day numbers
(C2, C4a) are at tier C. The section can be re-written to lead with the clock-free evidence and
present the dates as a secondary, explicitly-conditional quantification, without losing a single
qualitative conclusion.

⚠ **F3. C5's day numbers are tier O wearing tier C clothes.** Supp. Fig. 4f states the axis is
"anchored linearly from transplantation (day 10) to harvest (day 45)" — i.e. it is the edit-depth
axis relabelled by linear interpolation, **not** the fitted clock. The text concedes this ("the
order, not the absolute rate, is reported") but the figure still carries "day 34.1" and "day 41.1",
and a referee reading the figure will take them as clock-derived dates. This is a presentation
defect we can fix for free, and fixing it *removes* a target rather than defending one.

⚠ **On C1.** Per §H.9, "single founder" is a **non-rejection** under a search that penalises
additional crossings — the claim is that a second crossing buys only $\delta$ insertions, not
distinguishable from zero — and the KH test is applied to two topologies selected from the same
data, which is anti-conservative. That is a topology problem, not a clock problem, and the
benchmark already run (`analyses/2026-10_migration-benchmark`, 96.0% correct counts on 1,200
simulated clones) is the direct answer to it. **This is our strongest already-in-hand response and
it is orthogonal to Q0–Q2.**

---

## 4. Figure 4 — Mouse 1, the lymph-node hub

| # | claim | tier | attacked by | restatement |
|---|---|---|---|---|
| M1 | clones left the primary independently rather than through one dominant lineage | T | R1.8 | unchanged |
| M2 | 32 of 33 clones with an exit from the primary seeded LN; LN accounts for 76% of migrations | T | R1.8, R1.4 | unchanged |
| M3 | 41 of 75 clones show ≥1 migration back into the primary | T | R1.8 | unchanged |
| M4 | fewer migrations per clone than the A549 cohort | T | R1.18 | unchanged |
| M5 | some early regional spread may have been seeded at or shortly after injection | **C** (if quantified) | R3-tech-2 | already stated as an unresolved caveat |

**Nothing in Figure 4 is clock-dependent.** Every claim is topology plus Metient. ⚠ R3-tech-2 asks
us to *extract* temporal information for Mouse 1 — that would create new tier-C claims in the arm
with the most migrations and the least per-clone depth. I would resist it, or answer it at tier O
only.

---

## 5. Figure 5 and Supp. Fig. 6 — liver adaptation and fitness

| # | claim | tier | attacked by | restatement |
|---|---|---|---|---|
| L1 | the three disseminations span a residence-time axis (≈24 d vs ≈11 d) | **C** | R1.1, R1.2 | "the three founders differ in depth, ordering residence time M3-GCATT > the other two" |
| L2 | adaptation did **not** deepen over that window; the most recent is if anything the most adapted | **O** | R3-tech-4 | "the longest-resident clone is not the most adapted in any of the five programs" |
| L3 | the program is installed "within about ten days of dissemination" | **C** | R1.1 | drop the number; the conclusion is carried by L2 |
| L4 | per-cell program score vs that cell's editing depth, within each metastasis | **O** | — | already tier O; a good internal control |
| L5 | phylogenetic fitness (LBI) correlates with hypoxia/glycolysis/pEMT, not proliferation/OXPHOS | **B** | R1.10, R3-tech-4 | ⚠ see below — not a clock issue |
| L6 | the *ordering* among programs is more robust than the absolute correlations | **O** | R3-tech-4 | already tier O |

⭐ **F4. L2 is the scientific content, and it is tier O.** The conclusion is a *null over an ordered
covariate*: adaptation does not increase with residence time. That needs only the **ordering** of
residence times, which is the reverse ordering of founder depths — invariant to the clock entirely.
The casualties of withdrawing the dates are the numbers "24 d", "11 d" and "about ten days", not the
finding. ⇒ **Recommended restatement:** "the longest-resident metastasis is not the most adapted in
any of the five programs", with the residence ordering stated and the days given only as a
clock-conditional aside.

⚠ **L5 is the one place the recorder enters a biological conclusion through branch lengths.** LBI is
computed on edit-scaled branches. R1.10 asks whether per-cell edit depth correlates with the fitness
index — and we have independent reason to expect it does: measured per-tape rate heterogeneity, and
$\mathrm{corr}(\text{depth}, \text{dropout})$ of $-0.33$ to $-0.63$, unchanged in the best-captured
decile. If depth tracks cell state, edit-scaled branch lengths mix elapsed time with state. **This
is not a clock question and Q0–Q2 will not answer it.** It needs its own test.

---

## 6. Figure 6 — the heritable state (the paper's headline biology)

| # | claim | tier | attacked by | restatement |
|---|---|---|---|---|
| H1 | 349 genes recurrently heritable across 8 in-vitro colonies (Hotspot ∧ PATH, $\rho$ = 0.86) | T (in-vitro trees) | R1.9, R1.17, R3-major-3 | unchanged |
| H2 | glycolysis and the heritable set each predict lung colonization in all 3 mice | — (R) | R1.5, R3-tech-5 | unchanged |
| H3 | among established clones, glycolysis also predicts dissemination; heritable set borderline | — (R) | R1.5 | unchanged |
| H4 | hypoxia null before transplant despite top fitness association within metastases | — (R) + L5 | R3-tech-5 | unchanged |
| H5 | 16 genes both heritable and predictive; ENO1 alone also predicts dissemination | — (R) | R1.5 | unchanged |

⭐ **F5. Figure 6 has no clock dependency whatsoever.** It is recovery-based logistic modelling plus
in-vitro trees. The entire rate/capacity programme cannot touch it, for good or ill. What *can* is
**R1.17 / §H.9.11**: the trees behind H1 are built from the distance $1-\mathrm{shared}/\sqrt{L_iL_j}$,
which puts per-cell capture inside the metric, and recovery odds rise ~8.6× per SD of log total
counts (their Supp. Note 1). ⚑ The lab copy contains a `Seq-Self-count-corrected` distance variant
and its script, which suggests this was already noticed internally — read it before anything is
written to the referee.

---

## 7. The capacity claims themselves

These are the claims Q1/Q2 would directly measure, so they get their own treatment.

| # | claim | where | status |
|---|---|---|---|
| P1 | <1.4% of 6-site arrays saturated after 7 days of editing | Results, line engineering | in vitro, early — not in dispute |
| P2 | the recorder "continues to edit for 45 days … without saturating" | Intro, Results | **this is what R1.1 disputes** |
| P3 | recording diversity grew rather than plateaued: unique patterns ~75,000 → ~150,000, week 1 → week 5 | Supp. Fig. 1e,f | ⚠ see F7 |
| P4 | clock fit $R^2 = 0.99$ **including held-out in-vivo day-45 cells** | Supp. Fig. 4b | ⚠⚠ see F6 |

⚠⚠ **F6 — CORRECTED 2026-11-02. My first version of this finding posed the wrong null, and the
"genuine conflict" I claimed may not exist. Read the correction, not the original claim.**

*What I wrote first.* That P4 ($R^2 = 0.99$ including held-out in-vivo day-45 cells) and our
$S_3 \approx 0.25$ were in conflict, because a 4× slowdown should show as a 0.79 slots/tape deficit
at day 45 — too large for their residuals to absorb.

*The error.* I treated "$S = 1$" as meaning "agrees with their fitted curve". It does not.
$E(t)=A(1-e^{-t/\tau})$ is the solution of $dE/dt = (A-E)/\tau$: a **constant rate per remaining
site**, with the entire aggregate decline produced by saturation. So their own curve already
predicts a large fall in the *aggregate* slot-filling rate, and the null for $S_3$ depends entirely
on whether $S_3$'s saturation correction is on the same footing as their model's.

*The two readings, from their fitted $(A,\tau)$:*

| | their curve predicts | we measured |
|---|---|---|
| $S_2$-analogue, aggregate rate (10–24 d) ÷ (0–10 d), dimensionless | **0.337** | 0.45 [0.38, 0.51] |
| $S_3$-analogue, aggregate rate (10–45 d) ÷ (0–10 d), dimensionless | **0.178** | 0.25 [0.24, 0.26] |
| either ratio, with saturation removed from both sides | **1.000** | — |

- **Reading A — our ratios are not saturation-corrected on their terms.** Then the comparison is the
  first two rows: we measured a *milder* decline than their own model predicts, in both windows, by
  about the same factor (1.33× and 1.40×). **No conflict**; if anything the recorder slightly
  outlasts their fit.
- **Reading B — our ratios are saturation-corrected** (which is what `reviewer_map.md` line 154
  states: "all 166 tapes, saturation removed"). Then their model's prediction is exactly **1.000**,
  we measured 0.25, and there is a genuine 4× discrepancy — a real rate decline that their
  saturating functional form attributes to saturation and we do not.

⇒ **Which reading holds is not determined by anything currently in the notes, and it decides whether
Q0 is adjudicating a contradiction or tightening a covariate.** Settling it needs no data: it is a
matter of writing out the saturation correction used for $S_2$/$S_3$ against $dE/dt=(A-E)/\tau$ and
seeing whether the two are the same object. **That is now the first item of Q0.**

*What survives from the original.* The sensitivity calculation itself is correct, but it is about a
different quantity, which I should have named separately. Let $S_{\rm clock}$ be the factor by which
the in-vivo clock runs relative to **their fitted curve** from day 10 onward (null = 1, i.e. their
curve is right); effective clock time at harvest is $10+35S_{\rm clock}$ days. Reading rule: the
last column is how far below their $S_{\rm clock}=1$ prediction of 4.881 slots/tape the observed
day-45 depth should sit, on a 6-slot array — larger is more detectable.

| $S_{\rm clock}$ (null = 1) | effective clock time (d) | predicted $E$ (slots/tape) | deficit vs null (slots/tape) |
|---|---|---|---|
| 1.00 | 45.0 | 4.881 | 0.000 |
| 0.50 | 27.5 | 4.575 | 0.306 |
| 0.25 | 18.8 | 4.095 | **0.786** |
| 0.10 | 13.5 | 3.551 | 1.331 |

⭐ The useful corollary stands and is independent of the correction: saturation does **not** blind
the day-45 data to the rate scale. A 2× departure from their curve would show as 0.31 slots/tape and
a 4× departure as 0.79 — both large against a 6-slot array. So Q1's *level* tier is genuinely
identifiable from data we hold, even though its *shape* tier is not. ⚠ $S_{\rm clock}$ and $S_3$ are
different quantities and must never be quoted against each other without saying which is meant.

⚠ **F7. P3 is a diversity statement doing a capacity statement's job, and read as a rate it
decelerates.** Unique insertion patterns growing 75,000 → 150,000 means **~75,000 new patterns in
week 1 and ~75,000 more across weeks 2–5** — roughly a 4× fall in the rate of new-pattern discovery,
which is directionally what R1.1 alleges and what $S_3$ measures. ⚠ **Candidate, not a finding:**
unique-pattern counts are a species-accumulation quantity, strongly dependent on sequencing depth
and on how many cells were sampled each week, and the weekly bulk libraries are not obviously
matched. It should be checked before it is either used or relied on. Separately: diversity can keep
rising while per-tape capacity collapses, because new patterns can come from the shrinking set of
still-open tapes. **P3 does not establish P2** either way.

---

## 8. What the audit changes about the plan

1. **The calendar-tier claims are four numbers, not a paper.** C2 (three dates), C4a (the half-day
   agreement), L1/L3 (two residence times and "about ten days"). Everything else is O, A, T, B or R.
   That is a far smaller defence surface than the referee reports imply, and it means the honest
   widening we expect from Q1 costs us very little.
2. **Three restatements are free and should happen regardless of what Q0–Q2 return:** C5's day
   labels (F3), L2/L3's "ten days" (F4), and leading the Figure-3 section with C3/C6 rather than
   with the clock (F2).
3. **Q0's first step is free and decides Q0's own size (F6, corrected).** Writing out the
   saturation correction behind $S_2$/$S_3$ against their $dE/dt=(A-E)/\tau$ settles whether we are
   adjudicating a 4\u00d7 contradiction with their clock model or merely tightening a covariate. No data
   required. Everything else in Q0 should wait on it.
4. **Two threats are outside the rate/capacity programme entirely** and need their own answers:
   R1.17/§H.9.11 on the distance metric behind Figure 6 (H1), and R1.10 on depth-vs-state behind
   L5. Neither is helped by better rate estimates.

## 9. Open items from this audit

- ⚠ P3 (F7) needs the weekly bulk library depths before the deceleration reading can be used.
- ⚠ The fate of C2 depends on Q1's shape tier; the fate of C4a depends on whether the distance-ratio
  estimator is as rate-independent as claimed (§H.9 flags it as a posterior predictive check, not an
  independent estimator — it reuses the same distances).
- ⚑ Not audited here: Supplementary Note 1 and the recovery-population claims, which belong with
  R1.5 and are on the group's agenda separately.
