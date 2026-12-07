# Analysis: heritable cell state — can the typewriter measure it without circularity?

**Opened 2026-12-07 (Justin's direction call).** ⚠⚠ **NOTHING HERE IS APPROVED AND NOTHING HAS BEEN RUN.**
`src/` is deliberately empty. Every rung below needs its own proposal under the approval gate in the root
`CLAUDE.md`. This file is the handoff: it carries the reasoning, the inventory and the risks, not a plan of record.

---

## 1. The question, in one sentence

**Of the heritability the paper reports in its headline figure, how much is lineage and how much is a pipeline
that builds its trees out of a quantity correlated with the trait it then calls heritable?**

And, constructively: **what is the persistence timescale of a transcriptional state, in generations, measured
on a tree that does not smuggle capture into its metric?**

---

## 2. Why this directory exists — the decision, and the reasoning behind it

Justin's framing on 2026-12-06/07: *"I want to do something that will form a new foundation... I worry that I am
chasing the dating question because I see it as one of the most flawed things in the manuscript and therefore in
need of the most attention. However, it may not be the most impactful thing."*

Four findings, all already in the record, point away from the clock and towards heritability:

1. ⭐ **`notes/claim_audit.md` §8.1 — "The calendar-tier claims are four numbers, not a paper."** C2 (three dates),
   C4a (the half-day agreement), L1/L3 (residence times and "about ten days"). **The title survives withdrawal of
   every date.** Both load-bearing words in the Figure 3 heading ("late", "single-founder") are already tier **O**
   (ordinal — invariant under any increasing reparametrisation of time).
2. ⭐⭐ **`notes/claim_audit.md` F5 — "Figure 6 has no clock dependency whatsoever."** It is recovery-based logistic
   modelling plus in-vitro trees. *"The entire rate/capacity programme cannot touch it, for good or ill."*
3. ⚠⚠ **`notes/claim_audit.md` §8.4, written 2026-11-02 and then not acted on for five weeks:** *"Two threats are
   outside the rate/capacity programme entirely and need their own answers: R1.17/§H.9.11 on the distance metric
   behind Figure 6 (H1), and R1.10 on depth-vs-state behind L5. **Neither is helped by better rate estimates.**"*
   64 of the 66 commits between 2026-10-30 and 2026-12-06 were Q0 (rate). This directory is the correction.
4. **Q0 is parked, not abandoned** — see §9. Its product that matters here is the **observation model**, not $S_3$.

---

## 3. The claim under attack, mechanically

`notes/claim_audit.md` §6 titles Figure 6 **"the heritable state (the paper's headline biology)"**. Its spine:

| # | claim | tier | attacked by |
|---|---|---|---|
| **H1** | 349 genes recurrently heritable across 8 in-vitro colonies (Hotspot ∧ PATH, $\rho$ = 0.86) | **T** (in-vitro trees) | R1.9, R1.17, R3-major-3 |
| H2 | glycolysis and the heritable set each predict lung colonisation in all 3 mice | (R) | R1.5, R3-tech-5 |
| H3 | among established clones, glycolysis also predicts dissemination; heritable set borderline | (R) | R1.5 |
| H4 | hypoxia null before transplant despite top fitness association within metastases | (R) + L5 | R3-tech-5 |
| H5 | 16 genes both heritable and predictive; ENO1 alone predicts dissemination | (R) | R1.5 |

**The inference chain:**

1. Build one tree per colony from tape edits, with distance $d(i,j) = 1 - \mathrm{shared}(i,j)/\sqrt{L_iL_j}$,
   where $L_i$ = cell $i$'s **total observed edit count**.
2. Measure per-gene **phylogenetic autocorrelation** on that tree — "heritable" = close relatives resemble each
   other more than distant ones. PATH (Schiffman et al. 2024, *Nat Genet* 56:2174–2184) adapts Moran's $I$ to
   exactly this; see `notes/sciphy_notes.md` **§H.3**.
3. Intersect two statistics (Hotspot ∧ PATH) → the 349.
4. Validate out of sample: the heritable set predicts colonisation in three independent mice.

⚑ **Joshua Schiffman is a coauthor on Park et al.**, so Figure 6's heritability analysis very likely *is* PATH,
run by its author (`notes/sciphy_notes.md` §H.3).

---

## 4. The confound — transcriptional output appears three times

Source: `notes/sciphy_notes.md` **§H.9.11** ("capture sits INSIDE the distance that builds the tree"), stated
there as a hypothesis and **untested**.

$L_i$ is a property of **how well cell $i$ was captured, not of its history**. By Park's own Supplementary Note 1,
**recovery odds rise ~8.6× per SD of log total counts** — capture is a readout of transcriptional output. So:

- **(A) Output is inside the tree.** $L_i$ sits in the distance's denominator ⇒ the tree partly orders cells by
  output rather than by ancestry.
- **(B) Output can therefore masquerade as heritability.** "Heritable" = varies smoothly along that tree. If the
  tree orders by output, any output-correlated gene satisfies it by construction.
- **(C) Output is inside the outcome too — this closes the circle.** **Colonisation is *defined* as recovery**, and
  recovery scales with output. A high-output clone is better represented pre-transplant, scores higher on any
  output-correlated signature, and is more likely to be detected in a mouse. ⇒ the out-of-sample validation in
  three mice, the paper's strongest defence, **shares the confound rather than breaking it.** $\log$ pool abundance
  absorbs part of it; UCell's within-cell ranking absorbs a uniform depth effect but not a compositional one.

**Direction if real: inflation** (349 becomes an upper bound). **Magnitude: unknown, not estimable from anything
on disk.**

**Their defences, which are real and must be engaged with, not dismissed:** module scores residualised on mito
fraction and log total counts; mito/ribo signal stripped before Hotspot; two autocorrelation statistics agreeing at
$\rho$ = 0.86 (⚠ but both consume the *same* tree); out-of-sample prediction in three mice (⚠ see (C));
and the strong one — **OXPHOS is null across every outcome** despite its genes being highly expressed, which does
exclude "any abundant module predicts recovery".

⚠ **A second, OPPOSING bias exists.** PATH's own stated limitation (§H.3): *"incomplete sampling leads to a decline
in cellular relatedness... underestimating the true heritability"* — bites hard at low capture fraction. So one
mechanism inflates and one deflates. **Neither has been quantified. The net sign is not known by inspection.**

---

## 5. What we already measured that bears on it

The $\sqrt{L_iL_j}$ normalisation is defensible **if dropout is random**: then it attenuates similarity
symmetrically by $\sqrt{f_if_j}$ in a way that does not track ancestry. §H.9.11: *"under **lineage-structured**
dropout — which we have measured in 5/5 arms — the direction is not obvious and must be simulated."*

**We have measured that the premise fails.** Nested ladder (`analyses/2026-08_park-compatibility/src/77_ladder.py`),
held-out nats per cell above a technical model that already carries per-cell capture $\alpha_c$ and per-tape
propensity $\beta_z$:

> *Reading rule: nats/cell is held-out predictive gain from one added scalar, observed − null. **Null 0** = knowing
> a cell's relatives tells you nothing about which tapes it is missing. $Q$ = of everything still unexplained after
> every technical correction, the share that knowing the relatives removes.*

**Subclone +8.31 ± 0.09 nats/cell, $Q$ = 15.9%** · Pre-TX +4.59, 7.1% · Mouse2 +2.47, 4.4% · Mouse3 +2.19, 3.8% ·
Mouse1 +1.48, 2.4%. Positive **5/5 at 16–90 se**, one added parameter against 3,232–64,975.

⭐⭐ **Subclone is the strongest arm — and Figure 6's eight colonies come from Subclone.** The assumption the
normalisation needs is false in exactly the data the figure uses.

⚠ Note this does **not** settle the sign. It upgrades the confound from "probably fine" to "unmeasured, and we are
the only people who have shown the premise fails".

---

## 6. The referee items this serves

From `notes/reviewer_map.md` (refreshed 2026-12-06). Six items converge here, and one is **Referee 1's stated main
concern**.

| item | what is asked | map's route |
|---|---|---|
| **R1.5** — *the colonisation outcome may be measuring transcriptional output* ⭐ **Referee 1's main concern** | refit every Fig 6d model and Fig 6e gene test with per-clone pre-TX output as a covariate; correlate glycolysis score with output in the pre-TX pool; score colonisation from bulk gDNA instead | (a) ×2 + (x). Map: *"This should outrank the entire tree programme on priority."* |
| **R1.17** — *motivate the starting-tree distance formula* | justify $1-\mathrm{shared}/\sqrt{L_iL_j}$ | (a) writing — ⚠⚠ leads straight into §H.9.11 |
| **R1.9** — *spatial confound in adherent colonies* | dissociate-and-replate, **or** report the PATH-estimated **persistence timescale** against generations spanned | (x) for the replate; **(a)** for PATH |
| **R3-major-3** — *state persistence* | quantify decay of expression similarity with phylogenetic distance; estimate **generations of persistence**; compare within-colony variation to the pre-injection pool | (a) |
| **R1.10** — *edit depth vs the fitness index* | within each clone **and** inside the pre-TX colonies | (a) — ⚠ we have independent evidence this will **not** come back null |
| **R3-tech-5** — *robustness of signatures to non-random recovery* | — | (a) |

Two structural observations the map makes:

- ⚠⚠ **Referee 1 has not connected R1.17 to R1.5.** But R1.5 is already their main concern, and answering R1.17
  honestly places the two side by side. *"This is a co-author conversation to have now, deliberately, rather than a
  discovery in round two."*
- ⭐ **R1.9 and R3-major-3 are two referees independently asking for the same thing — a persistence timescale.**
  The map: *"a single persistence-timescale analysis answers both."*

---

## 7. Why this is the novelty argument

Bears on **R2 / R3-major-1/2** — *did the technology produce insight unavailable by conventional barcoding?* — which
`notes/reviewer_map.md` calls *"the comment most likely to decide the paper's fate at this journal"* and *"a framing
problem no computation fixes."* It is **not** a framing problem if the answer is heritability.

- **A static clonal barcode gives membership.** Cells sharing a ClonalBC share an ancestor at transduction. One
  binary contrast, no gradient, no ordering. (Already recorded in root `CLAUDE.md`: *"ClonalBC gives membership, no
  internal structure."*)
- **The typewriter adds ordered, cumulative, *within-clone* structure** — a tree inside the clone, edits
  time-ordered by array position.
- **Heritability is the canonical claim that needs exactly that.** "Do close relatives resemble each other more than
  distant ones?" With a barcode you can only ask "do clone-mates resemble each other?" — one contrast, confounded by
  everything the clone shares. With a tree you get a **decay curve**: similarity as a function of phylogenetic
  distance. That curve has a slope, and its reciprocal is a **timescale in generations** (§H.3: transition rates have
  units of inverse time, so $1/\text{rate}$ **is** a heritability timescale).

⇒ **"This transcriptional state persists for roughly $N$ generations" is a stronger, more defensible and more
interesting claim than "349 genes are heritable", and it is only measurable with a recorder that resolves
within-clone ancestry.** It is also, verbatim, what two referees asked for.

⚠⚠ **DISCIPLINE: the contribution is NOT a new heritability statistic.** `notes/sciphy_notes.md` §H.3 is explicit:
*"Do NOT propose 'quantify heritability timescale' as the contribution. It exists, it's fast, it's in Nature
Genetics."* and *"for the cell-type-driven case, USE PATH, don't rebuild it."* **Our contribution is non-circular
trees, a calibrated negative control, and uncertainty** — the three things PATH assumes it is handed.

⚑ Separately and not for this paper: **PATH cannot be applied to ENGRAM at all** (§H.3) — it requires the phenotype
observed at the tips, and CRE activity is never observed, only integrated into the tape. That is where our machinery
is genuinely irreplaceable, and it is the long-term thread this work feeds.

---

## 8. The ladder — four rungs, none approved

Each is independently useful; the response does not need all four. Each needs its own proposal.

**Rung 1 — the negative control.** §H.9.11 states the well-posed test verbatim, written before any of this was on
the table: *"simulate colonies with heritability set to **zero** and dropout at a known level, push them through
Cassiopeia-greedy + Hotspot/PATH, and read off how much heritability the pipeline manufactures from missingness
alone."* This calibrates the 349 and needs **no new method** — only the simulator, Park's own pipeline, and PATH.
⚠ Gated on the dropout model being Park-like rather than toy-like (see §9, and the joint editing/dropout fit).

**Rung 2 — a tree that does not smuggle capture in.** The engine's dropout rung 1 is
$\sigma(\alpha_c + \beta_z)$ — **$\alpha_c$ *is* the per-cell capture term.** So:

> A heuristic distance **divides capture out** of the metric and hopes it cancels.
> A likelihood **models capture as a nuisance parameter** and integrates over it.

That is the principled answer to R1.17, and it is a better use for the engine than posterior dating — where the
recorder spends 62% of its resolution before the mice and the last quarter gets 3.09% (`notes/sciphy_notes.md`
§H.9; Q0 Step 1B). **Heritability is clock-free and lives in the in-vitro colonies, the best-captured,
least-saturated arm in the dataset.**

**Rung 3 — the timescale.** Decay of expression similarity against phylogenetic distance → generations of
persistence. Answers R1.9 and R3-major-3 together.

**Rung 4 — uncertainty.** PATH takes a point tree. A posterior over trees gives heritability **with an interval**,
which no one currently reports and which is what makes the answer referee-proof.

---

## 9. Machinery inventory — what exists, and where

**The disjoint-split design** (`analyses/2026-08_park-compatibility/src/`) — ⚠⚠ the confound these were *built* to
defeat: *relatedness is read from the edit data and dropout decides which edits are readable* ⇒ **DISJOINT TAPE
SPLIT** (relatedness from half A, signal from half B).
- `73_dropout_variogram.py` — similarity of profiles against lineage relatedness. **Structurally R3-major-3's ask**;
  different readout (expression, not dropout), same design.
- `74_profile_prediction.py` — held-out predictive gain from $k$ nearest relatives, self excluded.
- `77_ladder.py` — the nested ladder. Design discipline to carry over: fit **within clone** (clone, batch, harvest and
  mouse held fixed *by construction*), hold out **entries** not cells (so a rung can lose), two-stage fit so "one
  parameter" is literal.
- ⚠⚠ Four corrections this thread already paid for, all recorded in root `CLAUDE.md` 0-PREV4: the null must exclude
  self; a cell could be its own nearest relative; **stratifying on an ESTIMATE does not hold the truth fixed**; and
  capture matching must be by **rank, not decile**. Do not re-make these.

**The simulator** (`analyses/2026-09_simulator/`) — tree layer, editing layer, dropout rung 1 (technical dropout +
two-class closed locus + depth-0 censoring) and rung 2 (heritable Dollo silencing), all built and validated.
Supplies rung 1's zero-heritability colonies. ⚠⚠ **Depth-0 censoring alone makes observed missingness heritable** —
verified in the generator; a third route beside silencing and $\alpha_c$-as-cell-state.

**The likelihood engine** (`analyses/2026-10_likelihood-engine/`) — exact, differentiable, **validated against
SciPhy's own Java likelihood to 1.4e-15 on 1,500 tapes.** Dropout layer carries $\alpha_c$ explicitly.

**Q0's observation model** (`analyses/2026-11_q0-rate/`, `notes/q0_draft.md`) — ⭐ **this is Q0's product that
matters here, not $S_3$**: effective capacity (5.44 / 5.47 / 5.36 sites for Initial / Subclone / mice against 6.000
for no truncation), constitutive array truncation (~51% of reads carry an array shorter than 6, static over days
17–45), the K6 copy filter, depth-0 censoring, per-cell rate spread CV ≈ 0.129. **This is what makes a simulated
colony Park-like rather than toy-like.**

**PATH** — `notes/sciphy_notes.md` §H.3 (close read) and the reading brief at §H.3's companion section. Use it;
do not rebuild it.

---

## 10. Risks, caveats and things that would make this wrong

- ⚠⚠ **Ownership is unconfirmed.** `notes/reviewer_map.md`: *"If (i)/(ii) are owned by someone else on the author
  list, that should be confirmed explicitly rather than assumed."* Assumed since 2026-10-30. **One email.** The
  methodological piece (non-circular trees, negative control, uncertainty) is ours either way.
- ⚠⚠ **Answering R1.17 honestly creates the R1.17 ↔ R1.5 link the referee has not made.** Strategic call for the
  co-authors, to be made deliberately and in advance.
- ⚠ **The net sign is genuinely unknown.** Capture-in-the-distance inflates; PATH's incomplete-sampling bias
  deflates. A measured *"the 349 survives"* is a good outcome and worth far more than the current "probably fine".
- ⚠ **ClonalBC multiplicity.** MOI 0.3 ⇒ 14.3% multi-integrants, puromycin selects for them, our ground truth saw
  11 groups → 8 colonies ⇒ **Figure 6's logistic models have effective $n$ < 1,229.** ⭐ A validated fix exists and
  was never applied to the mouse/Pre-TX arms: merge ClonalBCs whose tape consensus matches. (R1.14.)
- ⚠ **R1.10 will probably not come back null.** Measured per-tape rate heterogeneity and corr(depth, dropout)
  −0.33 to −0.63, unchanged in the best-captured decile. If edit depth tracks state, the edit-scaled branch lengths
  in Figs 3–5 mix elapsed time with cell state.
- ⚠ **Subclone is also where essentially all the homoplasy lives**, and where the "None" decomposition was marginal
  (2.64% vs 0.32–0.71% in the mice). It is the best arm for dynamic range and the worst for clean assumptions.

---

## 11. Why this is tractable where Q0 was not

Q0 targeted a rate in a **saturated** recorder (≈13.6 write attempts into 5.36 sites at day 45), **exactly
unidentifiable** from the mean depth-vs-time curve against per-division editing, with **no ground truth**.

Heritability has the opposite profile: **ground truth is obtainable** (simulate zero heritability);
**dynamic range exists** (in-vitro colonies, best captured, least saturated); **circularity is defeated by design,
not by argument** (disjoint split; explicit $\alpha_c$); and there is **no clock dependency**, so nothing waits on
the rate or on per-division vs per-time.

---

## 12. First actions, in order

1. ⭐ **FREE, DO THIS FIRST — read the `Seq-Self-count-corrected` distance variant and its script** in the lab copy.
   `notes/claim_audit.md` F5: *"The lab copy contains a `Seq-Self-count-corrected` distance variant and its script,
   which suggests this was already noticed internally — **read it before anything is written to the referee**."*
   ✅ Read permission for all of `/data1/choij10/jihye/Cancer_Lineage/` granted 2026-11-02. **READ-ONLY.**
   This is an exempt probe (reading a file to check, not to conclude) and it may change the whole framing.
2. **Confirm ownership of R1.5(i)/(ii)** with the author list, and **find out the revision deadline** — it appears
   nowhere in the repo, and every priority judgement is unreadable without it.
3. **Read out the migration-benchmark chains** (`analyses/2026-10_migration-benchmark`): 96 counting + 48 dating
   chains finished 2026-10-26, never scored against known truth. Closes R1.6 / R1.3 / R1.4 / R3-minor-6 on compute
   already spent. *(Separate deliverable; listed here because it is cheap and was next before Q0 overtook it.)*
4. **Then rung 1**, as its own proposal.

---

## 13. State

**Nothing run. `src/` empty.** No proposal has been written for any rung. The session that opened this directory
(2026-12-05 → 07) produced: Q0 Step D1 Parts A and B, the `notes/reviewer_map.md` refresh, two corrections to the
root `CLAUDE.md`, and this file.
