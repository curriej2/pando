# Reviewer comments → routes forward (mapping, 2026-10-30)

Source: `refs/CancerLT-Response-v1.pdf` (3 referees), read against `refs/metastasis_lineage_recording.pdf`,
`notes/sciphy_notes.md` §H.9, and the state of `analyses/2026-10_likelihood-engine` /
`analyses/2026-10_migration-benchmark`.

**Nothing here is approved and nothing has been run.** Every entry marked ⏳ needs its own proposal under the
approval gate. This file is a decision aid, not a plan of record.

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
