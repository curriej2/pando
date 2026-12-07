# SciPhy / ENGRAM signal-history project

**Reader:** Justin, MSK. Code and data on the MSK HPC; Claude Code via VS Code remote tunnel.

**The project:** extend the SciPhy Bayesian phylogenetic framework to infer **signalling history**
from ENGRAM + DNA Typewriter data. Secondary goal: make the inference scale.

## Working style — follow this

- **Derive step by step; do not summarise.** Unpack equations term by term.
- **Verify numerically before asserting.** Closed forms get checked against Monte Carlo.
- **The notes files are the running record**, not scratch. Append as work proceeds; keep the
  register consistent with what is already there.
- Flag corrections to earlier notes explicitly rather than silently editing conclusions.
- Commit at the end of each working session; the commit message summarises what changed.

### ⚠⚠ Propose before you compute — the approval gate

**Do not write an analysis script, and do not launch a job, until Justin has said go.** Brainstorming
is collaborative and welcome; execution is gated. Never put the proposal and the run in the same turn,
and never treat "that sounds interesting" as approval.

A proposal is short — aim for under ~25 lines — and has four parts:

1. **The question, in one sentence.** Specifically: *what would change about the project's
   conclusions* depending on how it comes out. If nothing changes either way, say so and drop it.
2. **The math, written out.** The estimator or test statistic in symbols, its null hypothesis, and
   the assumptions it needs to be valid. Define **every** symbol against the house register (§H.6.0)
   — including ones defined in an earlier session — and give units. If a quantity is new, name it
   and say what one unit of it means.
3. **What could make it wrong.** Name the confound the design defeats *and* the one it does not.
   In this project the recurring one is circularity: relatedness is read from the same edit data
   whose readability dropout controls.
4. **The output, structurally — a mock, not a description.** Sketch the actual table or panel with
   placeholder numbers: exact column headers with units, how many rows and what indexes them, the
   grid a curve runs over, the axes of a figure. Then state **the reading rule**: what the
   no-effect value is, which direction means the effect is present, and what magnitude would count
   as decisive versus marginal.

**Why this is a hard rule.** A result whose test Justin did not understand *before* it ran costs more
to read than the run saved, and it tends to be overturned later — the ⚠⚠ corrections littered
through this file (self left in the null, stratifying on an estimate, decile instead of rank
matching, $\Lambda_{\rm soft}$ used as a detector) are all cases where the reasoning was finished
after the numbers arrived instead of before. Approval is cheaper than retraction.

- If the design turns out to be wrong **mid-run**: stop, say what broke, and re-propose. Do not
  patch the statistic and keep going.
- **Exempt:** cheap reversible probes whose purpose is to *check* rather than to conclude — a row
  count, whether a column exists, an assertion on a table already in memory, reading a log. The gate
  applies to anything whose numbers would be quoted, plotted, or written into the notes.

### Reporting numbers — definitions travel with them

- **No large tables of bare numbers.** Every number that appears carries: what it is, its units, its
  null / no-effect value, and what a larger value would mean. A reader who has forgotten the variable
  must still be able to read the line. Loosely-defined symbols are the main way output becomes
  unusable here.
- Prefer **one number carrying the point inside a sentence** over a grid of numbers. Where a table
  really is the right shape, keep it small, label every column with units, and put the reading rule
  immediately above it — not in a paragraph further down.
- Quote a threshold-dependent number **with its threshold**, an effect **with its comparison**
  (observed − null), and a per-$k$ or per-clone number **relative to the denominator that matters**
  ($k/n_C$, not $k$). These three have each already caused a retraction in this project.

### Caveats are wanted — raise them fully

- A side analysis that surfaces a real caveat, bug, or confound is **not** noise: report it
  unprompted and at length. Say what was found, how, **which recorded numbers it affects**, and
  whether it moves a number or overturns a claim we have been quoting. Mark it ⚠ in the notes, as
  the existing record does.
- Keep those two categories distinct in the write-up. "This shifts 16.3 to 15.5 nats" and "this
  means the gradient we reported does not exist" need different headlines.

### Tuva project memory — check it before starting a task

This folder is a Tuva project; its `tuva-context` MCP tools hold model-written summaries
("episodes") of past Claude Code sessions here, plus a search index over the notes, code and PDFs.

- **At the start of a new task**, call `tool_project_state` and `tool_recall_episodes` (with the
  task's topic as `query`) for workspace `/data1/choij10/justin/pando`, and `tool_recent_decisions`
  when the task touches a design choice. Do this before re-deriving or re-planning anything.
- **Episodes are pointers, not the record.** They summarise transcripts and can carry forward a
  claim later retracted or miss a ⚠ correction. This file, `notes/`, and each analysis's
  `README.md` win on any conflict — say so when you find one. Never quote a number from an
  episode without confirming it in the files.
- Use `tool_search_workspace` to find which note or script covers something.
- **Do not call `tool_get_project_context` here**: it lists all ~2,900 `.npz` results (~364K
  characters) and overflows. `tool_assemble_context` is fine.
- If the tools error with "daemon not running", ask Justin to run `tuva start` (it idle-exits
  and is scoped to the SLURM job).

## Repository map

```
CLAUDE.md                     this file — loaded every session
notes/
  sciphy_notes.md             literature + theory record (§0–§I). Largely complete.
  analysis_log.md             running record of analyses. Active.
analyses/
  YYYY-MM_short-name/         one self-contained directory per analysis
    CLAUDE.md                 what this analysis is, its state, its inputs
    README.md                 findings — write this as you go, not at the end
    src/  figures/  results/
src/                          shared code, graduated out of analyses/ on second use
refs/                         paper PDFs — GITIGNORED, never committed
data/                         GITIGNORED, symlinks to scratch
```

**Notation (house register, §H.6.0).** $N$ sites/tape · $k$ tapes/cell · $M$ alphabet size ·
$M_{\rm obs}$ observed distinct symbols · $\xi$ insert probabilities · $q=\sum_i\xi_i^2$ ·
$\lambda$ **editing rate** · $(b,\delta)$ birth–death. **$f$ is reserved for functions**, so the
ENGRAM extension can write $\xi_i(t)$, $\xi_i(\text{signal})$. Swept through §0–§I on 2026-08-28.

**Read `notes/sciphy_notes.md` by section — it is long.** Section map: §0 DNA Typewriter molecular
background · §1a–1c SciPhy model, transition probabilities, likelihood · §2/§D/§G inference
background (**§G.4 = samplers + the complete Betancourt HMC deep dive, §G.4.1–G.4.36, 2026-10-12/20; §G.4.36 = the run dashboard**; **§G.5 = relaxed molecular clocks, Thorne 1998 / Drummond 2006 / Drummond & Suchard 2010, 2026-12-05 — the non-circular heritability test and the D1/D2 split**) · §D.4/§D.4b perfect-phylogeny route and the Park compatibility protocol · §E–§F design
notes · §H literature (§H.6 = full Mulberry & Stadler close read; §H.7 LAML/ConvexML/LAML-Pro;
**§H.8 the four likelihoods side by side + engine decisions 1–7**; **§H.9 = full Park, Chang et al.
2026 METHODS close read — prefix parsimony, the $\lambda$-frontier, the recorder clock and its
resolution budget, both dating estimators, $\Lambda_{\rm pre}$, the capture-in-the-distance
confound**) · §I experimental design (§I.6 rate heterogeneity, §I.7 ENGRAM close read) · §S3–§S6 the
simulator (§S3 tree layer, §S4 editing layer, §S5 dropout rung 1 incl. the inherited-censoring
covariance, §S6 rung 2 heritable Dollo silencing).

## Analysis index

| directory | question | status |
|---|---|---|
| `2026-08_park-compatibility` | Does Park's cross-tape character compatibility support the perfect-phylogeny route (§D.4b)? | **Diagnostics complete.** Mouse3 94.66%/63.56% (spread +31 pts), Initial 91.91%/80.60% (+11 pts) ⇒ **dropout binds, row A6**. $C=0.57$ on Mouse3. Subclone ground truth **passed**. ⚑ **Strategic pivot: skeleton is a step sideways — only 9 of 2,547 clones exceed 1,000 cells, so likelihood inference is already in range. Figure programme under way: figs 1–3 done.** ⚑ **Dropout characterised (fig 3): two axes — the tape axis is larger ($\rho_{\rm tape}=0.25$ vs $\rho_{\rm cell}=0.13$), reproducible ($r=0.997$ between libraries) and informative about edit depth, but only through a removable 15% of tapes; the cell axis is a pure QC artefact and carries no editing information, so it can be marginalised.**
⚑ **Row A9 measured (2026-09-02): tape loss IS heritable, and heritable below the clone — so it is a
Dollo character needing one absorbing state in the pruning, not a reason to reach for SBI.**
⚑ **B = 1,000 permutations launched 2026-09-03** over all three layers × five arms; clone-wide layer
already back at $p=1/1001$ in 5/5 arms. ⚠ Two orthogonal follow-ups are specified but not run: a
`--lam 4` re-run with a size-stratified null (the floor, not $B$, is what hides weaker events), and
the **symbol-depletion test** of row A9's untested *trans* limb. |

| `2026-10_likelihood-engine` | Exact, differentiable per-clone likelihood (SciPhy prefix chains + silencing + dropout + censoring) as the core of our own tree reconstruction. | **Design settled (§H.8, decisions 1–7); built 2026-10-06 (`src/01`–`04`, env `envs/pando-jax`); write-up `writeup/likelihood_engine.tex`. Validation FAIL by rule on two check-set issues (V5 FD step at a boundary point — engine gradient correct; V8 one library cell); V1–V4 exact, V7 PASS.** ✅ **2026-10-12 closeout: V8 PASS (2,000 fresh trees; the trip was chance, the old rule miscalibrated), V6 PASS — our engine = SciPhy's own Java likelihood to 1.4e-15 on 1,500 tapes (base model). Only V5′ open (re-proposed: the approved step could not resolve the boundary entry).** ⭐⭐ **DIRECTION SET 2026-10-11 (Justin): likelihood reconstruction with POSTERIOR DATING is the method to invest in** — see "THE PROGRAMME (2026-10-11)" in its CLAUDE.md and the Park methods close read `notes/sciphy_notes.md` **§H.9**. Driver: reviewers want more support for the reconstruction algorithm. ⚠⚠ **CORRECTED 2026-12-06: the comments HAVE been seen** — `refs/CancerLT-Response-v1.pdf` (3 referees), received 2026-10-29 and mapped item-by-item in `notes/reviewer_map.md` (refreshed 2026-12-06). The earlier "not yet seen" wording here was stale. Tier 1 (support values on the three dated trees — engine can do this NOW at 194–249 tips) and Tier 2 (ground-truth benchmark of *their* pipeline on the simulator) run in parallel. ⭐ **2026-10-20: sampler design + HMC deep dive complete (notes §G.4); implementation starts in a new chat — this directory's CLAUDE.md §8.** |

| `2026-10_migration-benchmark` | Park's parsimony pipeline vs our posterior on simulated Park-like metastases: seeding count (1–3 migrations, early/late, generators paint/graft, B2 clock) and dating. | **Park side COMPLETE (2026-10-23/24):** 1,200 clones, **96.0% correct counts**; only failure region = several early migrations at $\rho$=0.1 (EEE 40–45%). Dating on 280 single-founder clones with the true clock: early |error| 1.3–6.5 d, **95% coverage 30–90% (over-confident)**; late open-bounded in 90–100%. **Ours FINISHED (2026-10-26), first read only:** 136/144 chains; converged on every n ≤ 210 clone, not on the four n = 259 grafted ones; ⚠ S1341 confidently wrong (unconverged, undiagnosed). **Presentation showcase built** (README "Showcase"): ⚠⚠ an "uncertain count" (P = 0.68) was a uniform split over three orderings; a 10× ρ error moves liver-ancestor dates outside their 95% intervals. |
| `2026-11_pipeline-trace` | How the Park data was made (wet lab → libraries → Cell Ranger → `Step1a` → `Step5` → edit table), taught with figures; home of the gated pipeline probes in `notes/foundation_questions.md` §6. | **✅ Teaching figs 1–5 built (2026-11-02/03).** Fig 4 rebuild = our EditTables exactly for Mouse1/2/3 + Subclone (Initial fails 436/37.7M); "None ≈ not captured" holds in the mice (0.32–0.71%), marginal in Subclone (2.64%). Fig 5: 2 of 3 held-out mice exceed the clock asymptote. Published Mouse3 = lab Mouse4. ⚠ Corrections from Park's `steps.tsv`/`config.yaml` recorded at the top of `notes/pipeline_trace.md` (deposited EditTables at ≥100, published mouse trees rebuilt at ≥20; our tables probably not the deposited version; `TAPE_filtered` + bulk amplicon deposited under private GEO GSE339406 ⇒ ask for the reviewer token). |
| `2026-11_q0-rate` | Q0: how much of the editing-rate fall is saturation, artefact, and real (`notes/q0_draft.md`)? | ⏸ **PARKED 2026-12-07 (Justin) — see `2026-12_heritability`.** Its product that still matters is the **observation model** (effective capacity 5.44/5.47/5.36 sites; ~51% of arrays constitutively shorter than 6, static over days 17–45; the K6 copy filter; depth-0 censoring; per-cell rate CV ≈ 0.129), **not $S_3$**. **Opened 2026-11-03.** Teaching fig T1 (hard wall vs room-left saturation). ✅ **Step 0 RUN: Park's curve read through our model implies S₂ = 0.48, S₃ = 0.27 vs ours 0.45 / 0.25 ⇒ same slowdown, the dispute is the saturation shape; Park's fitted points are all in vitro ⇒ first read: no host-specific slowdown.** ⚠ Shares our captures ⇒ Legs 1–2 still needed. ⚠⚠ **2026-11-04: CLOSED SHORT TAPES (Step 1M, read-level look).** `monomer_num` = d means the tape lost its unused units (`I1 M … I_d END`) — as closed as a full tape, but the edit table shows it open. Short (m < 6) on ~40% of edited entries on every tape vs 7.5% of unedited ⇒ editing-tied unit loss, mostly leaving the tape open (p₁₀ = 0.60 → ≤ 0.11 at d45). Closed-short = 37–57% of edited entries at day 45 ⇒ **S₃ = 0.25 / S₂ = 0.45 biased DOWN (overstate slowdown); magnitude open → Step 1c refit.** Also undercuts "A < N ⇒ heterogeneity" and the 6-open-slot assumption in simulator + engine. ⭐⭐ **2026-11-10 → 17: SECOND MOLECULES / COPIES — K6 ADOPTED (ties ½, τ 0.05, w_min 2).** Keeps, at every node, the max-coverage set of sibling branches that never compete in a cell. Copy flips removed 86–97% (mice, Subclone), 35% (Initial) at 70–113 missing per 1,000 synthetic entries; real tables: 0.14–1.31% of entries made missing, every known copy caught. Figure set Acts I–IV + write-up `writeup/copies.tex`. ⭐ K6-F: Initial's shortfall = site-1 fragmentation (57% vs 4–12%). Open: copy-level assignment rule, w_min floor (parked), Subclone false conflicts (⚠ maybe not ambient). ⭐⭐ **2026-11-17: back to the rate (Step 1c on the refined table).** Refined table built (gates exact ×5); refinement moves tape states < 1 pt. ⚠⚠ **Mark check VIOLATED** — the short share among open tapes at depth 3–4 falls 21–30 pts day 10 → 45 (also by day 24 in vitro) ⇒ the own-capacity (F1) refit is not exact; stopped before Stage 3, loss model to be decided. ⭐ **First estimate (F1, approximate): S₃ 0.24 → 0.39 [0.36, 0.43], S₂ 0.44 → 0.54 — truncation explains ~20%; a ~2.5× slowdown survives;** ⚠ mice disagree under F1 (0.35 / 0.51 / 0.46). **Step C1: clone-matched S₃ 0.36 vs 0.41 (Δ −0.05) ⇒ lineage turnover does NOT create the slowdown.** **Step 6C: capping capacity at 5 moves own-capacity S₃ by −0.009 ⇒ site 6 is NOT a driver.** |
| `2026-12_heritability` | Can the typewriter measure heritable cell state **without circularity** — and what is the persistence timescale in generations? | ⭐⭐ **OPENED 2026-12-07 (Justin's direction call). THE CURRENT FOUNDATION. NOTHING RUN; `src/` deliberately empty.** Attacks Figure 6 / **H1** (349 genes, Hotspot ∧ PATH, ρ=0.86) — `claim_audit.md` §6 calls it **the paper's headline biology**. The confound (§H.9.11): the trees are built from $1-\mathrm{shared}/\sqrt{L_iL_j}$, so **per-cell capture sits inside the distance**, recovery odds rise **8.6× per SD of log counts**, and **colonisation is *defined* as recovery** ⇒ output appears **three times** and the out-of-sample validation shares the confound. ⭐ We have measured that its premise fails: dropout is lineage-structured in 5/5 arms, **strongest in Subclone (+8.31 nats/cell, Q=15.9%) — the very arm Figure 6 uses**. ⚠ Opposing bias: PATH *under*-estimates under incomplete sampling ⇒ **net sign unknown**. Serves **six referee items** incl. **R1.5, Referee 1's stated main concern**, and R1.9 + R3-major-3 (two referees independently asking for a **persistence timescale**). Four-rung ladder: negative control · engine tree with $\alpha_c$ explicit · timescale · uncertainty. ⚠⚠ **Do not rebuild PATH** (§H.3). **Read its CLAUDE.md before anything else.** |
| `2026-09_simulator` | Build the forward simulator (birth–death tree → sequential editing → dropout) for the homoplasy null and the design sweep. | **Tree layer BUILT, validated, costed; library COMPLETE (1,870 cells, 37,380 trees, zero faults).** Editing-layer theory in §S4/§S4.9. ⭐⭐ **Switch detectability MEASURED (2026-09-24, Fig S4): at $k=30$ a lineage-specific switch is callable only if long ($\ge$1–2 edits/tape), strong ($\ge$15×) and early (first ~60% of $T$), in clades of 2–5 cells; branch-level timing costs little ⇒ tree side not the bottleneck.** Figs S1 (method), S3 (pull of the present), S4 and **S5 a–d (editing layer illustrated, 2026-09-28; the collision-vs-signal-share curve deferred to the homoplasy test)** built; LaTeX write-up in `writeup/` covers **both layers** (`simulator_figures.tex` + `editing_layer.tex`, 24 pp). ⭐ $L(t)$ = independent records of time $t$ — tree shape sets which timepoints are recorded well, survivorship sets whose history is. ✅ **Editing layer BUILT and VALIDATED (2026-09-27, `src/14`/`src/15`): PASS, 219 closed-form cells, worst $|z|=2.67$, 0 of $1.9\times10^8$ hard-assertion violations; tapes empty at the clone founder ($\Lambda_{\rm pre}=0$).** ✅ **Dropout rung 1 BUILT (2026-09-30, `src/17`–`21`): validation PASS (after a disclosed FAIL traced to my check set, not the generator), library of 27,000 datasets built.** ⚠⚠ Derived + verified in the model: depth-0 censoring makes observed missingness heritable — may inflate the Pre-TX silencing numbers; unmeasured on Park. ✅ **Dropout rung 2 BUILT (2026-10-01, `src/22`/`23`): heritable silencing as complete Dollo loss, knob = target silenced fraction $\bar H$ with timing $\zeta_0$; validation PASS at the re-run seed (worst |z| 2.79, 0 hard violations, $\bar H=0$ bit-identical to rung 1); rung-2 library BUILT the same day (30 cells × 21 settings, $\bar H$ 0–0.33 × const/early/late, 134 MB, 0 violations) (§S6).** State layer not started. ⚠ Editing and dropout must be fitted jointly, which is why no Park-calibrated run has been made. |

## Already settled — do not re-derive unless asked

- DNA Typewriter mechanism at sequence level, incl. key-vs-PAM and *cis*/*trans* rate decomposition (§0).
- SciPhy's editing model, transition probabilities, likelihood, prefix/lcp structure, Felsenstein
  pruning (§1a–1c).
- Architecture decision: **point-estimate topology + full posterior on continuous parameters** (§F.3, §H.2).
  ⚠ **Under revision 2026-10-12 (Justin):** posteriors should ultimately include topology ⇒ HMC-within-Gibbs
  (NUTS for heights/parameters + MH topology moves), `notes/sciphy_notes.md` §G.4.9. Fixed topology stays the quick first step.
- **The A1–A9 table** of SciPhy assumptions vs molecular reality — the master list of extension
  points, referenced throughout as "row A*n*".
- Mulberry & Stadler 2026, every equation (§H.6), incl. three findings not in the paper.
- Chen et al. 2024 ENGRAM (§I.7), incl. the ~7× rate deficit and the shared-tape $q$ constraint.

## Key quantitative facts to keep in hand

- $q=\sum_i\xi_i^2 \ge 1/M$ is the **sole channel** by which symbol composition affects topology.
- Feasibility inequality: reconstruction needs $\lambda\ell \gg q/(1-q)$.
- A single tape's dynamic range is $\approx N$-fold ($N=5$–6 for Typewriter — small).
- ENGRAM's published editing rate is **~7× below** Mulberry-optimal.
- On a shared tape, the induced signal symbol must stay **below ~30%** of insertions (ceiling ~40–45%).
- **⚠ Two conventions answer different questions (§D.4d).** Missing-excluded compatibility is
  *pair-specific* and cannot be assembled into a skeleton; only missing-as-absent can. So the
  spread is the gap between the ideal and the achievable, not an error bar.
- **Measured on Park (2026-08-28), correcting earlier estimates:**
  - $q\approx\mathbf{0.0170}$, *not* the 0.004 the notes long assumed — effective alphabet
    $1/q\approx\mathbf{57}$. Slightly **worse** than Mulberry's $q=1/64$ "high diversity" regime.
  - The real alphabet is **~100 symbols carrying 99.95% of edits**, not the design's $M=256$;
    the other ~97 observed symbols are artifacts.
  - Homoplasy needs **one** collision at the last prefix position, not $L$ — birthday threshold
    $m^{*}=\sqrt{2/q}\approx\mathbf{11}$ independent writes per prefix clade.
  - 96% of prefix nodes fall below $m^{*}$, and the **top 1% of nodes carry 65% of all homoplasy**
    — concentrated, hence removable (§D.4b step 5).

## Live threads (priority order)

0-HERIT. **⭐⭐⭐ 2026-12-07 — DIRECTION SET (Justin): THE FOUNDATION IS HERITABILITY, NOT THE CLOCK. NO COMPUTE.**
   **Read `analyses/2026-12_heritability/CLAUDE.md` FIRST — it is the complete handoff.** Then
   `notes/reviewer_map.md` (REFRESH block at the top, 2026-12-06) and `notes/claim_audit.md` §6/§8.
   **The question:** of the heritability in the paper's headline figure, how much is lineage and how much is a
   pipeline that builds its trees out of a quantity correlated with the trait it then calls heritable? And
   constructively — **what is the persistence timescale of a transcriptional state, in generations, on a tree that
   does not smuggle capture into its metric?**
   **⭐⭐ Why this and not dating.** `claim_audit.md` §8.1: **"the calendar-tier claims are four numbers, not a
   paper"** (C2, C4a, L1/L3) and **the title survives withdrawal of every date**; "late" and "single-founder" are
   already tier **O**. F5: **"Figure 6 has no clock dependency whatsoever… the entire rate/capacity programme cannot
   touch it, for good or ill."** ⚠⚠ And §8.4, written **2026-11-02** and then not acted on: *"Two threats are
   outside the rate/capacity programme entirely… **neither is helped by better rate estimates**"* — after which
   **64 of 66 commits were Q0.** This thread is that correction.
   **The confound (§H.9.11), in three steps:** the colony trees use $d=1-\mathrm{shared}/\sqrt{L_iL_j}$ with $L_i$ =
   total observed edits, a **capture** property; recovery odds rise **8.6× per SD of log total counts** (their Supp
   Note 1) ⇒ (A) output is inside the tree; (B) "heritable" = smooth along that tree, so any output-correlated gene
   qualifies by construction; ⭐⭐ (C) **colonisation is *defined* as recovery**, which also scales with output ⇒
   **the out-of-sample validation in three mice shares the confound rather than breaking it.** Direction if real:
   **inflation**. ⚠ Opposing bias: PATH *under*-estimates under incomplete sampling (§H.3) ⇒ **net sign unknown by
   inspection** — a measured "the 349 survives" is a good outcome.
   ⭐ **We have already measured that its premise fails.** The normalisation is only defensible under *random*
   dropout; `77_ladder.py` gives lineage-structured dropout in **5/5 arms**, **strongest in Subclone (+8.31 ± 0.09
   nats/cell, $Q$ = 15.9%, 16–90 se) — the very arm Figure 6's eight colonies come from.**
   **Six referee items**, one of them Referee 1's **stated main concern**: R1.5 (colonisation may be measuring
   transcriptional output — the map says it *"should outrank the entire tree programme"*), R1.17 (the distance
   formula), R1.9 + R3-major-3 (⭐ **two referees independently asking for a persistence timescale**; one analysis
   answers both), R1.10, R3-tech-5.
   **⭐⭐ It is also the novelty answer (R2 / R3-major-1/2, "the comment most likely to decide the paper's fate").**
   A barcode gives **membership** — one binary contrast. The typewriter gives **within-clone** structure, hence a
   **decay curve** of similarity against phylogenetic distance, whose reciprocal is a **timescale in generations**.
   ⇒ *"this state persists for ~$N$ generations"* is stronger than *"349 genes are heritable"*, is what two referees
   asked for, and is **only measurable with sub-clonal resolution**.
   **The ladder (four rungs, NONE APPROVED):** (1) ⭐ the **negative control**, stated verbatim in §H.9.11 —
   simulate colonies at **zero** heritability with known dropout, push through Cassiopeia-greedy + Hotspot/PATH, read
   off what the pipeline manufactures; (2) a tree that does not smuggle capture in — **the engine's dropout layer
   already has $\alpha_c$ = per-cell capture as an explicit parameter**, so a likelihood *models* capture where a
   heuristic distance *divides it out and hopes it cancels* (⇒ **better use for the engine than posterior dating**);
   (3) the timescale; (4) uncertainty — PATH takes a point tree, a posterior gives an interval.
   ⚠⚠ **DISCIPLINE: the contribution is NOT a new heritability statistic.** §H.3: *"Do NOT propose 'quantify
   heritability timescale' as the contribution… USE PATH, don't rebuild it."* Ours = **non-circular trees + a
   calibrated negative control + uncertainty**, the three things PATH assumes it is handed. (⚑ PATH cannot be applied
   to **ENGRAM** at all — no observed leaf value — which is the long-term thread this feeds.)
   **⇒ FIRST ACTIONS, in order:** (1) ⭐ **FREE, do it first** — read the **`Seq-Self-count-corrected`** distance
   variant **and its script** in the lab copy (`claim_audit.md` F5: *"suggests this was already noticed internally —
   read it before anything is written to the referee"*; ✅ read-only permission granted 2026-11-02); (2) **confirm
   ownership of R1.5(i)/(ii)** with the author list and **find the revision deadline** — it appears nowhere in the
   repo; (3) read out the **migration-benchmark chains** (96 counting + 48 dating, finished 2026-10-26, never scored
   against truth — closes R1.6/R1.3/R1.4/R3-minor-6 on compute already spent); (4) then **rung 1**, as its own
   proposal.
   ⚠ **Open risks**: ownership unconfirmed since 2026-10-30; answering R1.17 honestly **creates** the R1.17↔R1.5
   link the referee has not made (a deliberate co-author call, not a discovery in round two); ClonalBC multiplicity
   ⇒ **Fig 6's logistic models have effective $n$ < 1,229**; R1.10 will probably **not** come back null.

0-RATE-PARKED. **⏸ 2026-12-07 — Q0 PARKED (Justin), superseded by 0-HERIT. Not abandoned, and not wasted.**
   `analyses/2026-11_q0-rate`, `notes/q0_draft.md`. **Its product that still matters is the OBSERVATION MODEL, not
   $S_3$**: effective capacity **5.44 / 5.47 / 5.36 sites** (Initial / Subclone / mice; 6.000 = no truncation),
   ⭐⭐ **~51% of reads carry an array shorter than 6 units and the distribution is STATIC over days 17–45 ⇒ short
   arrays are constitutive, not write-coupled** (Step 1B), the K6 copy filter, depth-0 censoring, and per-cell rate
   spread **CV ≈ 0.129** (two arms 14 days apart agreeing to ±0.001; less than half the marsupial 0.32). **That is
   what makes a simulated colony Park-like rather than toy-like**, so it feeds 0-HERIT rung 1 directly.
   **Where the rate itself ended:** $S_3$ **0.2504 → 0.3907 [0.3602, 0.4332]**, $S_2$ 0.4482 → 0.5368 (own-capacity
   F1; truncation explains 19.5% / 17.7%) ⇒ **a ~2.5× slowdown survives**, not ~4×. ⚠ F1 is **approximate** — the
   2026-11-17 mark check FAILED and its model error is **not** in those CIs; mice disagree (0.35/0.51/0.46).
   **Step D1 Part A (2026-12-05):** cell-rate **CV ≈ 0.129** where admissible. ⚠⚠ **In the three mice the Part A
   likelihood is DEGENERATE** — cells with no exact-depth entry have no interior maximum and pile onto a shared
   constant ⇒ **do not quote 0.300 / 0.359 / 0.399**.
   **Step D1 Part B (2026-12-06):** mixing manufactures only **Φ = 0.136** of the observed slowdown at the measured
   CV; faking all of it needs **CV\* = 0.83 (lognormal) / 0.69 (gamma)**, 5.4–6.4× measured. **Decisive against the
   artefact.** ⚠ **Not a correction** — $S_3$ = 0.391 stands as recorded.
   **Step 1B (2026-12-04)** refit Park's clock on their own bulk series: $A$ **4.9553 → 5.0473**, $\tau$ **10.7089 →
   11.244**, day 34–45 record share **2.72% → 3.09%**. ⚠ MARGINAL by the pre-set rule — report the defect, **do not
   claim a correction to their dates**. ⭐ Two free credibility statements: we reproduce their
   `TAPE_Amplicon_Global_Summary.csv` at **max |Δ| = 0.00e+00** and their published clock constants to Δ ≤ 0.0007.
   ⚠⚠ **R1.1b's planned answer is DEAD** — *"A = 4.96 < N ⇒ rate heterogeneity"* is **not safe to quote**; short
   arrays saturate below 6 with no heterogeneity. Report **measured effective capacity** instead.
   ⚠⚠ **Per-division vs per-time editing is UNRESOLVED and is the sharpest open question under any dating claim.**
   The two are **exactly unidentifiable from a mean depth-vs-calendar-time curve** ($\Lambda=\lambda_{\rm div}D(t)$ is
   matched by $\lambda(s)=\lambda_{\rm div}D'(s)$) ⇒ *"editing slows in vivo"* and *"editing is per-division and
   tumour cells divide slower"* are **the same claim**, and the whole $S_2$/$S_3$ apparatus is degenerate w.r.t. it.
   `37`'s under-dispersion (0.44–0.91 vs 1 for Poisson) is **still unexplained** — a cell-rate CV of 0.13 raises the
   index by only ≈0.05. Discriminators that are **not** on the mean curve: cross-cell depth scatter vs division-count
   scatter; **depth vs clone size at day 10** (ClonalBC is an independent barcode ⇒ no circularity); the flask
   passaging schedule (ask owed); or a **sensitivity bound** rather than an identification. None approved.
   ⚠ **Dating, the standing judgement:** not intractable, but the honest output is a **posterior, not a date**.
   Measured: Park's nominal 95% intervals cover the true seeding day in only **30–90%** of early-seeding clones, and
   §G.5.8 is the published explanation — a strict clock on non-clocklike data puts the true branch rate in the 95%
   HPD **3–11% of the time**. Prefer $\Pr(\text{event before day }t)$ to a point date.

0-PIPE. **⭐⭐ 2026-11-02 — THE REFEREE-RESPONSE PROGRAMME IS OPEN; THE PARK PIPELINE IS TRACED TO SOURCE. NO COMPUTE.**
   **Read `notes/foundation_questions.md` FIRST** (Q0–Q5, the claim tiers, the $S_2$/$S_3$ estimator, the assumption
   table, five recorded corrections, and the ordered to-do). Then **`notes/pipeline_trace.md`** (how the data was made:
   wet lab → 3 libraries → Cell Ranger → `Step1a` → `Step5` → edit table; **§8 = every decision point, §10 = the disk
   census, §11 = six figures worth drawing**). Companions: `notes/claim_audit.md` (Q4, ✅ complete), `notes/q0_draft.md`,
   `notes/reviewer_map.md`. Log: 2026-11-02. Code read at `github.com/choi-junhong/lung-xenograft-lineage`
   (Zenodo 10.5281/zenodo.21875723 = **code only, no data**).
   ⭐⭐ **The tapes are never aligned.** One cDNA pool → three libraries split **by amplicon size**; GEX + ClonalBC on
   NovaSeq (R2 = 90), **TAPE on AVITI24 at R2 = 260**, ~20,000 / 2,000 / **15,000** reads per cell. Cell Ranger v9.0.1
   adds the constructs as **custom features** (`fx:Z:TAPE_TargetBC`, corrected `CB`/`UB`); `Step1a` ignores alignment and
   **string-matches** the cassette. ⇒ **TAPE recovery is governed by the TAPE library's depth, and the cell set is a
   TRANSCRIPTOME filter applied to tape data.**
   ⭐⭐ **The "None" degeneracy is a FORMAT artefact, not an assay limit.** Raw tables separate captured-unedited
   (`Site1` empty) / unparsed (`NA`×6, `monomer_num=1`) / not-captured (no row); `Step5` stage 5's `fillna("None")`
   flattens them. **Park's own `Step7a` already uses the split**, reading `*_TAPE_filtered.csv`. ⇒ the zero-truncation
   apparatus is unnecessary one file upstream. ⚠⚠ **But unparsed rows are NOT capture failures** (`n_UMI` 19 and 37 in
   the two inspected, both the SAME TargetBC) — if parse failure is tape-specific it is manufactured near-constant
   dropout, the shape that would inflate $\rho_{\rm tape}=0.25$ and mimic heritable loss in row A9. **Two rows is not a
   measurement — quantifying it is a proposal, and it bears on RECORDED numbers.**
   ⭐⭐ **`f_rescale = 1.0839` IS our censoring arrow $\bar E = E/(1-e^{-\mu})$, fitted as a constant.** It conflates
   undetected TargetBC (capture, ~constant, most of $f$) with unedited tape ($e^{-\mu(t)}$, **not** constant; ours =
   1.0615/1.0101/1.0045 at d10/24/45). Their own `f_check` drifts **0.74%** (d24 1.0871 → d45 1.0791) against the
   **0.56%** truncation alone predicts ⇒ their constancy evidence is weak. **Constructive fix: split $f$ into
   capture × truncation from our $\hat\mu$.** ⭐ Their published fit is in the repo (`demo/tree_input/clock/clock_params.json`:
   $A$ 4.9553, $\tau$ 10.7089, CIs, fit points, held-out in-vivo) — **do not re-derive it.**
   **⚠⚠ FOUR CORRECTIONS (mine; no recorded number moves, two claims die):** (i) the bulk series is **days 17–45** — it
   does **NOT** supply the day-0–10 denominator, and **nothing measures anything before day 10**, so the steepest quarter
   of Park's clock is extrapolation (a Q1 result needing no data); (ii) `monomer_num` 7–12 is probably a **parser
   artefact** (sliding window keeps every overlapping ≤2-mismatch hit) — I had called it the biggest gain from the raw
   layer; it survives only as a defect check, and over-splitting emits empty sites that read as unedited ⇒ $\hat\mu$
   biased **down**; (iii) "arms differ 2–6× in depth" used the **GEX** block — tape recovery is the **`Custom:` block
   (cols 21–34)** of `metrics_summary.csv`, **never read**, on disk for all 16 captures; (iv) depth-0 censoring is a
   format feature, not an assay feature.
   ⚑ **New untested mechanism:** size-based library separation + PCR favouring short products ⇒ $\hat\mu$ biased down,
   more at d45 than d10. With Poisson, $N{=}6$ and the alphabet threshold that is **four independent mechanisms all
   pushing the same way ⇒ $S_3 = 0.25$ is more likely a LOWER bound on the rate than an upper one.**
   **⚠⚠ Disk census:** BAMs, `TAPE_raw` CSVs, `metrics_summary.csv`, `molecule_info.h5` and the Seurat `.rds` are all
   present. **`*_TAPE_filtered.csv` (full `/data1/choij10` scan: zero hits) and `0_BulkAmplicon/*` are absent.** The lab
   copy **does not match the published 16 captures** — Mouse3 has 2 of 3 members, Initial only A1 at the final version,
   Mouse2 carries a **fourth capture (R1-4) not in the published group**, and **Mouse4 is fully processed and excluded.** ⚠⚠ **CORRECTED same day: lab `Mouse4` IS published Mouse3 (barcode match 200/200); the EXCLUDED mouse is lab `Mouse3` (LV: 9,347 raw barcodes), plus Initial channel C1. All 16 published captures are on disk — `pipeline_trace.md` §10 box.**
   ⭐⭐ **`TAPE_filtered` is RECONSTRUCTABLE without asking anyone** — Step5's only missing input is the Seurat cell list,
   and **the EditTable's row index IS that cell set**; the round-trip (pivot and compare cell-for-cell) is a free,
   decisive pass/fail that also settles which processing version fed the published tables. Clean for Mouse1/Mouse2/Subclone.
   **⇒ NEXT, each its own proposal: (1) read the `Custom:` columns; (2) the `TAPE_filtered` reconstruction + round-trip;
   (3) quantify the high-UMI unparsed rows; (4) Q0 Step 0 with the rung-2 amendment; (5) Legs 1–2.**
   ✅ **2026-11-02: permission GRANTED to READ all of `/data1/choij10/jihye/Cancer_Lineage/`. READ-ONLY — never write, delete or edit anything there; all outputs go in this repo.**
   **Requests sent 2026-11-02:** permission for the `iris` directory + the BAMs. **Still genuinely absent: `0_BulkAmplicon/*`.**
   ⚠⚠ **2026-11-02 (teaching fig 2) — correction (ii) above is itself WRONG in mechanism.** Park's `process_chunk`, run
   unmodified on synthetic reads, never over-counts on a clean 6-site array (exhaustive, 256 symbols × 6 positions) ⇒
   `monomer_num` on a clean read = the array's site count. ⇒ **"A = 4.96 < N ⇒ rate heterogeneity" is NOT safe to quote**:
   short arrays (one raw row at `monomer_num` 4; one demo tape ending after 3 inserts) saturate below 6 too. Tabulating modal
   `monomer_num` per TargetBC is a proposal. Also found: a 1-nt array-end deletion leaves ~51 nt of constant read-through
   in the last site (frequency-only alphabet keeps it); R2 = 260 has 61 nt spare (right flank at nt 199 for 6 edits).
   See `pipeline_trace.md` §3 box; figs in `analyses/2026-11_pipeline-trace/`.
   ✅ **2026-11-03 — FIG 4 RUN (approved): gate PASS exact for Mouse1/2/3 + Subclone (0 mismatches over 61M site entries; Initial FAILS 436/37.7M, excluded). Our tables ARE Step5 output (T = 20 mice / 100 in vitro). "None" decomposition: captured-unedited + unparsed = 0.32–0.71% of all-None entries in the mice (⇒ "None ≈ not captured" HOLDS), 2.64% Subclone (marginal ⇒ re-check ρ_tape + A9 unanimity, own proposal). Unparsed ≤ 0.12%, erased calls ≤ 0.005% ⇒ to-do item 3 CLOSED by magnitude. In vivo only 29/40/50% of called cells carry any TAPE row; the edit table holds 14–38% of called cells vs 84–90% in vitro. README "Figure 4".**
   **⏸ Justin's next session is a TEACHING pass** — visualise the wet-lab library generation and the script chain to the
   edit table, with figures (`pipeline_trace.md` §11). **No compute until that is done.**

0-BENCH. **⭐⭐ 2026-10-26 — BENCHMARK CHAINS FINISHED; FIRST READ + PRESENTATION SHOWCASE (README "Ours … FIRST READ", "Showcase").** ⚠⚠ ρ×10 / ×0.1 shift liver-ancestor dates by 1.5–3.2 d, beyond their stated half-widths (1.0–1.7 d), excluding the truth in 4/4 ⇒ Park dating needs ρ sampled or bracketed. *(Earlier, 2026-10-23/24 — MIGRATION BENCHMARK RUNNING.)* `analyses/2026-10_migration-benchmark` (CLAUDE.md = run record, README = findings); design engine CLAUDE.md §12–§13. Park: 96.0% correct counts on 1,200 clones; dating over-confident on early seedings (coverage 30–90%). Ours: 96 counting + 48 dating chains (oracle tree prior + $\rho$×10 / ×0.1 bracket), k = 166, 11.8 s/iteration, end ≈ 22:50 Sun 2026-10-25. **⇒ NEXT: counting / near-optimal report script; posterior-over-trees figures (proposal); then results.** T2 (sampled r, c) to be designed separately.
0. **⭐ Figure programme for PI presentations** (`analyses/2026-08_park-compatibility`, **figs 1–3
   done**; fig 3 is five standalone panels a–e, deliberately *not* composed into a grid).
   **A9 lineage test MEASURED (2026-09-02); Fig 4 panels a/b built.** Related cells lose the same
   tapes — **~1,980 individual clones, essentially all positive**, at 31–126% of a marginal-matched
   heritable control; a **monotone gradient over subclade depth in 5/5 arms**; and a **discrete**
   loss rather than a graded rate. ⚠ Its honest null turned out to be a permutation, *not* the
   simulator — that correction unblocked the work. ⚠ Pooled $\rho$ weights clones by $n_C(n_C-1)$ and
   **hid** the signal; use equal-clone weighting.
   **Event catalogue built (2026-09-03), FDR ≈ 0 in 5/5 arms.** ✅ Mechanism verified from the
   paper: the tape is read from **cDNA**, and pegRNA+tape are **co-integrated**, so silencing an
   integration removes both the readout and that symbol from the writing pool — re-explaining Fig 3b
   ($\beta_z$ = the integration's expression level) and Fig 3d. **Zero events in clones <20 cells**
   (power, not biology); where detectable, **6.5–19%** of missing entries sit in a called loss, plus
   a **clone-wide layer of 7–33%** — the same mechanism before vs after the day-3 bottleneck.
   $\hat\pi$ median 0.99–1.00 in 4/5 arms, so most losses are complete; 8–32% partial (an upper
   bound — Subclone's 57% is clade-resolution artefact, since prefix clades stop at depth 4 while its
   clones run 200–11,000 cells).
   **`MAX_D=6` test RUN (2026-09-03): partly artefact, partly real.** At full recorder resolution
   median $\hat\pi$ reaches 1.000 in all three mice and the partial fraction falls (Mouse3
   12.7%→5.3%, Pre-TX 15.1%→6.8%, Mouse1 22.9%→19.8%, Mouse2 37.5%→26.0%, Subclone 85.2%→37.7%).
   ⚑ **The residual partial fraction is monotone in max clone size** (210→5.3% … 10,996→37.7%) — the
   recorder runs out of resolution before the tree does, and where six levels suffice it converges to
   **5–7%**. ⇒ **the graded appearance is very largely clade coarseness**, so a per-tape absorbing
   state is the right and largely sufficient extension; the lineage-varying-rate case is weaker than
   the depth-4 numbers implied.
   **✅ B = 1,000 COMPLETE 2026-09-04, all 15 configurations.** $p=1/1001$ in all twenty runs.
   ⭐ **Quote the null MAX, not the p:** the most extreme of 1,000 random labellings gave **111**
   candidates in Subclone against **279,973** real (118–2,522× across arms); the null is right-skewed
   6–100×, which $B=3$ could not have seen. Every hard-catalogue event clears $q\le1.9\times10^{-4}$.
   **Cell × tape entries inside called blocks** (lead with this, not event counts): Subclone 266,688
   / Mouse2 21,277 / Pre-TX 22,256 / Mouse1 14,770 / Mouse3 2,916. ⚠ One marginal result to disclose:
   clone-wide Mouse2, FDR 4.36%, max $q$ 0.044.
   ⚠⚠ **CORRECTION: I predicted the thresholds would fall and they did not** — Mouse3 soft 16.3→16.2
   (d4) / 15.5 (d6), everything else stayed on the 10-nat floor. The $B=3$ null was unbiased in the
   *mean*; what it missed was the *tail*. $B=1{,}000$ bought resolution on $p$ and the null's shape,
   **not one new event and not one moved threshold** — and it sharpens the `--lam 4` case, since the
   threshold now sits *on* the floor in 14 of 15 configurations.

   *(launch record)* **B = 1,000 launched 2026-09-03** across all 15 configurations (5 arms × {`40` hard, `43` soft
   d4, `43` soft d6}) at 20 array tasks each, plus 5 direct `42` runs; `47_submit_B1000.sh` →
   `46_perm_merge.py` → `48_collect_B1000.sh`. Parts store **count vectors on a fixed grid**, never
   candidate lists, and permutation $b$ is seeded from $(\text{SEED},b)$ so slices are addable in any
   order. **The five `42` clone-wide runs are in: $p=1/1001$ in every arm** — not one of 1,000
   permutations came close — with loss counts unchanged from $B=200$.
   ⚠⚠ **$B$ is NOT the detection floor.** Three knobs: $B$ (resolution of $p$), the FDR *threshold*
   (falls where a 3-permutation null pushed it up — Mouse3 soft 16.3 nats should drop toward 10), and
   the scan **floor** `--lam`, hard-fixed at 10 nats, beneath which nothing is ever collected and
   which this run's grid cannot see. ⇒ **follow-up: `--lam 4`, which subsumes the floor-10 run**,
   plus a **null stratified by clade size** and per-combo exceedance counters (both only worth it at
   the lower floor — see the analysis README; per-combo p at floor 10 censors every real event at
   $1/1001$, and $p\ge1/\binom{n_C}{m}$ regardless of $B$).
   **⭐ NEXT: (i) read the collector's FDR curves, then launch the `--lam 4` run.
   (ii) panels c (a worked example inside one large clone) and d (the catalogue).**
   **The remaining figs are still blocked on the simulator**: birth–death
   tree at Park clone sizes, sequential editing at measured $\lambda$/$\xi$, $N=6$, $k=166$, with
   **dropout as a switchable layer**. That simulator also supplies the **homoplasy null** — still the
   single biggest gap in the "dropout not homoplasy" argument.
0a. **✅ SETTLED 2026-09-07 — the defensible catalogue, and the criterion is an ABSOLUTE budget
   not a rate.** Low-floor ($\Lambda\ge2$) + clade-size-stratified + expected false $\le2$ per
   stratum: **Subclone 6,597 events / 20.07% of all missing · Pre-TX 2,019 / 2.46% · Mouse2 452 /
   7.02% · Mouse1 424 / 4.34% · Mouse3 132 / 3.15%**, $\le11$ expected false candidates per arm,
   every event $q\le2\times10^{-3}$. **Quote these.** Against floor 10 that is only 1.1–1.8×
   (0.8× for Subclone) — the 3–14× the 5% target advertised was false positives.
   ⚠⚠ **Why a rate fails at a low floor:** FDR is computed on *candidates*, the reported quantity is
   *events* after the overlap collapse. Harmless at floor 10 (2.15 expected false vs 320 events),
   fatal at 5% (5,515 vs 2,083), and count vectors cannot dedup permuted sets to fix it. Use
   `--budget`.
   ⚠⚠ **Two corrections to my own reasoning, both recorded:** (i) "the floor is conservatism not
   rigour / loose lower bounds" was right in direction, badly wrong in magnitude — I measured the
   distance to the cliff in FDR units when it lives in nats; defensible thresholds are **5.9–12.4
   nats**, essentially where the arbitrary floor sat, so floor-10 was accidentally near-right.
   (ii) I declared the 4–5 cell stratum "DEAD in all arms" from the arm-*median* $\tilde p$; it
   calls 18–635 events per arm, because called small-clade events sit at $\tilde p$ 0.05–0.13 vs
   medians 0.12–0.42. ⇒ **"a small clade is detectable only on a tape that should have been there"**
   — capture-independence, not a dead zone.
   ⚑ **`MAX_D=6` survives**: partial fraction at the budget is 8.9–46.3%, unchanged or lower than
   floor 10. The rise at 5% was mechanical — a partial loss scores lower $\Lambda$, so any threshold
   drop inflates it. **Always quote the partial fraction with its threshold.**
   ⚠ Still open: `42` (clone-wide) is unstratified, and clone sizes vary far more than clade sizes —
   its Mouse2 FDR 4.36% is the last marginal number. Full audit + results in README.

0a-old. *(superseded)* **Event calling was pinned to an ARBITRARY floor.** Two thresholds: the scan floor `LAM0 = 10` nats (hard-coded, nothing
   below it is ever collected) and an adaptive `LAM` (smallest grid point with FDR $\le5\%$).
   **The adaptive step is degenerate in 13 of 15 configurations** — FDR at the floor is 0.002–0.019%
   for the hard catalogue, **262–2,511× below target**, so `LAM` snaps to the floor. Binds only for
   Mouse3 soft (16.2 / 15.5). ⇒ event counts and the dropout share are set by the constant, and the
   **arm ranking is not stable**: Pre-TX is 2nd at $\Lambda\ge10$ (1,783) and 4th at $\ge20$ (110).
   **Never quote a single count or fraction — quote the curve.** ⚑ The floor is *conservatism*, not
   rigour (we sit hundreds of times inside the false-positive cliff), so the numbers are loose lower
   bounds and `--lam 4` is simply applying the stated criterion. ⚠ Do not inherit 5%: with $10^5$
   candidates it admits ~14,000 false events in Subclone — prefer an absolute target (expected false
   events $\le10$). Threshold-independent claims that survive: the 118–2,522× null comparison,
   $q\le1.9\times10^{-4}$ per event, $\hat\pi$ median 1.000 vs expected 0.11–0.41. Full audit in
   README "How events are actually called".
0-SAMPLING. **⭐ 2026-10-12 (session 26) — SAMPLER ROLES SETTLED IN DISCUSSION; NO COMPUTE.**
   `notes/sciphy_notes.md` **§G.4**; engine programme **§7 "Sampling"**. NUTS = workhorse for the
   continuous posterior given a topology; complements A–F (Laplace/Pathfinder, tempered SMC, bridge
   sampling, PSIS-LOO over tapes, combinatorial SMC, HMC + topology moves) have assigned roles.
   ⚠ None fixes A5/A8 overconfidence (generalised Bayes $\eta<1$ or a cell-factor model does).
   ⚠ §G.1's "~1,500×" HMC advantage is an idealisation — do not quote.
   **Justin's steer: quick results on the three dated clones first; robust pipeline in parallel.**
   Quickest route = fixed-topology NUTS, gated on a simulated ~200-tip clone. ⚠ **Blockers (not
   sampler-related):** $\Lambda_{\rm pre}$ fixed at 0 in the engine (Park's founder carried ~1.21
   edits/tape); the dated clones' cell sets are recorded inconsistently (**194–249 below vs 153–229 in
   §H.9.12 vs Justin's 153/208/229** — unreconciled); Park's trees are not on disk; parameter
   transforms/Jacobians unwritten.
   **⭐ HMC deep dive COMPLETE (2026-10-12 → 10-20), Betancourt 2017 `refs/hmc.pdf` §1–§6 (Appendix A skipped by
   design) — his notation adopted (§G.4.1; colliding house symbols get subscripts) → notes §G.4.10–G.4.36.**
   **⇒ NEXT (new chat): IMPLEMENTATION — read `analyses/2026-10_likelihood-engine/CLAUDE.md` §8 "IMPLEMENTATION
   HANDOFF" first. The first deliverable is a PROPOSAL (approval gate) for an interpretable toy: fixed-topology NUTS on
   one simulated ~200-cell clone with known truth, the §G.4.36 dashboard, failures provoked on purpose.**
   Explain to Justin in his images: a particle on the −log-posterior landscape / a swing (catch-and-relaunch,
   photo at a random moment) / carts on springs for the mass matrix — not satellites (§G.4.22). Later
   takeaways (§3.2–§6): leapfrog is exact-sampler-compatible because reversible + volume-preserving, not
   because exact (§G.4.34); NUTS picks one state ∝ $e^{-H}$ = an importance correction from leapfrog's
   shadow landscape (§G.4.33); target acceptance 0.8, ≈0.65–0.85 is the efficiency optimum (§G.4.35);
   ⚠ **3 divergences in 6,000 hid a 2.4× bias on the funnel — treat any divergence as a finding** (§G.4.36);
   ⚠ fixed trajectory length + a learned $M$ fell into the periodicity trap (§G.4.27) — never fix the length.
   Takeaways to keep: report coordinate-free summaries (clade probabilities; medians + equal-tailed
   intervals for dates; derive per draw) — §G.4.10, rules *proposed*; run rules (posterior SD ≠ MCMC-SE,
   ESS per quantity, monophyly-indicator switch counting, tail ESS, MAP start must drop ≈D/2 nats) —
   §G.4.13; candidate pinches incl. Γ_T≈0 (try sampling log Γ_T, unverified) — §G.4.14; **HMC ≈50×
   cheaper than joint random-walk MH at D=400 on an ideal target (checked), but the topology block stays
   random-walk MH and is the likely bottleneck** — §G.4.15. ⚠ My "κ vs κ^½" (§G.1 correction) holds only
   for κ a variance ratio; κ² vs κ for SD ratio. Teaching figures: engine `figures/fig_coord_*`,
   `fig_volume_*`, `fig_funnel_pathology.png`, `fig_hmc_*` (`src/07`–`22`).
   **⏸ PARKED 2026-10-25 (Justin: return after more exact-sampler work) — §G.4.55–G.4.57:** PPHMC / M-HMC judged not
   better than HwG now; topology mixing may be *proposal-limited* (⇒ a $K$-sweep, not approved); NPE / Phyloformer 2 read;
   ⭐ design for learned tree proposals corrected by the exact likelihood (clade regeneration; no-ML step 0 first).

0-NOW. **⭐⭐ 2026-10-09/11 — PARK METHODS RE-READ FRONT-TO-BACK; TIER 3 CHOSEN. NO COMPUTE.**
   Close read: `notes/sciphy_notes.md` **§H.9** (13 subsections). Programme:
   `analyses/2026-10_likelihood-engine/CLAUDE.md` "THE PROGRAMME (2026-10-11)". Log: session 24.
   Driver: **reviewers want more support for the reconstruction algorithm** — ⚠⚠ **CORRECTED
   2026-12-06: the comments HAVE been seen.** `refs/CancerLT-Response-v1.pdf` (3 referees) arrived
   2026-10-29 and is mapped item-by-item in `notes/reviewer_map.md` (written 2026-10-30, refreshed
   2026-12-06 — read the REFRESH block at its top first). The "not been seen" wording here dates from
   2026-10-11 and was never updated; three questions to put to the referees are still listed in the
   programme §6.
   **⭐⭐ Justin's decision: the destination is likelihood reconstruction with POSTERIOR DATING.**
   Tier 1 = support values on the three dated trees (the engine can do this **now** — they are
   **194–249 tips** ⚠ *(inconsistent with §H.9.12 and Justin's 153/208/229 — see 0-SAMPLING)*, 0.039 s likelihood / 0.094 s gradient at $n$=210, $k$=30); Tier 2 = ground-truth
   benchmark of *their* pipeline on the simulator; Tier 3 = the investment.
   ⭐ **The whole single-founder claim is ONE clade** — a request for reconstruction support here is
   functionally a request for support on the liver-clade node plus the few whose depth sets the date.
   **⭐⭐ The resolution budget** (arithmetic on their $A$=4.9553, $\tau$=10.7089; share of the 4.88
   edits/tape record vs share of 45 days): day 0–3 **24.8% / 6.7%** · day 3–10 **36.8% / 15.6%** ·
   day 10–21 25.6% / 24.4% · day 21–34 10.0% / 28.9% · **day 34–45 2.7% / 24.4%**. ⇒ **62% of the
   record is spent before the cells enter a mouse; the last quarter of the experiment gets 2.7% of
   it.** Sensitivity $dX/dd=\tau/(A-d)$ = **15.4 / 51.7 / 144 days per edit·tape⁻¹** at days 21/34/45,
   so 0.1 edits/tape of error moves the date **5.2 d at day 34** — why the two late clones are
   "robustly late" but not datable, matching Fig S4 independently.
   **⚠⚠ $\Lambda_{\rm pre}$ is NOT 0 — the open simulator decision, answered.** The clonal bottleneck
   is at **day 3** and recording starts day 0, so $E(3)=1.21$ edits/tape (**~25% of realised depth**)
   is a constant within-clone prefix. ⚠ No clock anchor before day 10, and "~8,000 cells" vs "~8,000
   clones" differ ⇒ treat as a **per-clone parameter with a prior on $[0,1.21]$**, not a fixed 0.
   Park adjudication only; the design sweep is unaffected.
   **⚠⚠ $A$=4.96 < $N$=6 is a finding**: a single-rate saturating curve cannot asymptote below the
   slot count, so the deficit is **per-tape rate heterogeneity absorbed into the asymptote** ⇒ direct
   argument for $\lambda_z=r_z\Lambda_T\lambda_0(t)$. ✅ Their $E(10)=3.01$ vs our zero-truncated
   Initial $\hat\Lambda\approx2.87$ agree to 5%, residual in the right direction.
   **⚠ "Single founder" is NON-REJECTION, not demonstration** — the search penalises $k$, the claim is
   "the second crossing buys only $\delta$ insertions, not distinguishable from 0". ⚠ KH applied to
   two topologies selected from the same data ⇒ anti-conservative. ⭐ Untested and testable: the
   frontier's false-negative rate on a simulated two-migration metastasis.
   **⚠ New candidate confound (untested): capture sits INSIDE the distance that builds the tree** —
   their validation distance is $1-\mathrm{shared}/\sqrt{L_iL_j}$ and recovery odds rise **8.6× per SD
   of log total counts** (Supp Note 1), so the tree partly orders cells by transcriptional output and
   any output-correlated gene can look heritable. Bears on the **349-gene set**, defined on the
   Subclone colonies — our strongest lineage-structured dropout and essentially all the homoplasy.
   Direction if real: **inflation**; magnitude unknown. Their defences: residualisation, two
   statistics at $\rho$=0.86 (⚠ same tree), out-of-sample prediction in 3 mice, OXPHOS null.
   **⚠ $\alpha_c$ is a cell state, not iid noise** — a third route to heritable observed missingness
   beside depth-0 censoring and silencing, not in the rung ladder.
   **⚠ Two construct issues:** "166 tapes" is recoverability-thresholded (⇒ $\beta_z$ left-truncated in
   badness), and **no copy-number step exists** (⇒ a duplicated tape under one TargetBC + winner-take-all
   can make a state go backwards parent→child, violating irreversibility). ⚑ Cheap untried probe:
   does Mouse3's **diffuse** conflict concentrate by TAPE rather than by character?
   ⚠ **ClonalBC multiplicity**: MOI 0.3 ⇒ 14.3% multi-integrants, puromycin selects for them, our
   ground truth saw 11 groups → 8 colonies ⇒ Fig 6's logistic models have effective $n<1{,}229$.
   ⭐ Validated fix never applied to the mouse/Pre-TX arms: merge ClonalBCs whose tape consensus matches.
   **Priors to take from their approach:** the in vitro clock as a **prior** on $\Lambda_T$ (freezing it
   assumes flask = lung tumour, which a prior makes testable); the parsimony tree as initialiser and
   the $\lambda$-frontier as a candidate ladder; the birth–death prior for the clock's *regularising*
   role. ⚠ The distance ratio is a **posterior predictive check**, not a prior (double-counts).
   ⚠ Not the dropout parameters yet (double-count), and ⚠ never anchor on $E(45)=4.88$ (per *recovered*
   tape ⇒ depth-biased up). ❌ Still unobtainable: mouse $\rho$ — standing ask to Jihye Park.
   **⇒ NEXT (each its own proposal): (1) amended V5 / V8 to close engine validation; (2) level-batched
   pruning; (3) ⭐ the first dating study, SIMULATOR ONLY — does the posterior widen or narrow at ~200
   tips with Park-like missingness and a known dissemination day; (4) tree search; (5) heterochronous
   tips (unlocks ATGATCATAT-M2); (6) the joint editing/dropout fit that gates anything Park-calibrated.**

0-PREV12. **⭐⭐ 2026-10-01 — DROPOUT RUNG 2 BUILT AND VALIDATED.** `analyses/2026-09_simulator`,
   README "Session 21"; log session 21; theory **§S6**. Complete Dollo loss, per unit time, knob =
   target silenced fraction $\bar H$ ($\Gamma_T=-\ln(1-\bar H)$, tree-independent), timing $\zeta_0$;
   no pre-founder silencing; same hazard on every tape (propensity vs recovery not knowable from Park).
   PASS at seed 3102026 after one by-rule re-run. ⭐ Relatives' co-silencing correlation → the share of
   silencing hazard they lived through together. ⚑ Silencing and depth-0 censoring are one first-event
   object, mirrored (§S6.3) — candidate discriminator for the negative control.
   ✅ **Rung-2 library BUILT** (Justin's go, $\bar H$=0.01 added: 21 settings; `src/24`/`25`). Heritable
   share at $\bar H$=0.10 runs 20–97% across $n$, $\rho$ and timing — ⚠ my "most losses are singletons
   at low $\rho$" was overstated (true only for late timing).
   **⇒ NEXT: the negative control as a dose–response (rung 1 vs rung 2 through `73`/`74`/`77`), own proposal.**
0-PREV11. **⭐⭐ 2026-09-30 — DROPOUT RUNG 1 BUILT; LIBRARY BUILT.** `analyses/2026-09_simulator`,
   README "Session 20"; log session 20; theory `notes/sciphy_notes.md` **§S5**. Technical dropout $\sigma(\alpha_c+\beta_z)$ + two-class
   closed-locus latent (closed tapes poorly read AND slow) + depth-0 censoring + Park's filters,
   exported in `23`/`44` cache formats. `18` FAILED by rule at seed 2 — two trips that were one
   (F4o ≡ F4t where censoring is rare) plus a chance excess; follow-up `21` (840 trees × 5 panels,
   pooled) **worst |z| 0.64, no defect**; re-run with Justin's amended scoring **PASS**.
   ⚠⚠ **Depth-0 censoring alone makes observed missingness heritable** (relatives share unedited
   tapes) — verified in the generator; may inflate Pre-TX's silencing numbers (variogram +0.26,
   ladder +4.59, unanimity 9.77×, 2,019 events); **unmeasured on Park**.
   **⇒ NEXT: the rung-1 negative control (censoring off vs on through `73`/`74`/`77`), own proposal.**
0-PREV10. **⭐⭐ 2026-09-27 — THE EDITING LAYER IS BUILT AND VALIDATED.** *(superseded 2026-09-30 by
   0-PREV11 — dropout rung 1 is built; its "NEXT" below is done for rung 1, the state layer remains)* `analyses/2026-09_simulator`,
   README "Session 18"; `src/14_editing.py` + `src/15_validate_editing.py`; notes §S4.9 (updated);
   log session 18. Approved with **$\Lambda_{\rm pre}=0$ — tapes empty at the clone founder; Park
   revisited later.**
   **✅ PASS against the pre-fixed rule: 219 cells, 0 excluded, worst $|z|=2.67$, none > 3; 0 of
   $1.9\times10^8$ hard-assertion violations; storage round trip identical.** 200 trees ($n=210$,
   $\rho$ 0.0005–0.25, $\theta$ 0.3/0.7) × {constant; time-varying with a zero-rate window and a
   switching signal share; spread per-tape speeds}.
   ⭐ **The order check passed with teeth** (signal share 3.2 → 20.6 → 15.6% across slots, tracked to
   ~0.001) ⇒ §S4.2's ordering holds. ⭐ **§S4.9.4 VERIFIED**: in-window collision 0.0976 vs 0.0982
   predicted — with one signal symbol at $p=0.3$, $q$ is **5.9× $q_L$** and $1/q$ falls **60 → 10**
   ($q_L=0.01664$, Park mice pooled). A property of the model, not of ENGRAM data.
   ⚠⚠ **A defect in my validation design, caught in the smoke run:** collision check E over random tip
   pairs is redundant — most pairs compare the *same two edits* — so its t-statistic was uncalibrated
   at 20 trees ($|z|=4.30$) and its count rule overstated the information ~11×. **E_u** (unique
   comparisons) was added and brought into the verdict **before** the full run; E as proposed passed
   at 200 trees too. ⚑ Lesson for every later tape statistic: *cell-level comparisons of edits are
   redundant wherever the cells share the edit* — but per-tip closed forms (check B) must not be
   deduplicated. ⚠ Half-split null SD 0.90: the yardstick is ~10% generous.
   Cost: 0.05 s/tree at $n=210$, 0.45 s at $n=1{,}976$.
   ⭐ **2026-09-28 — Fig S5 a–c built** (`src/16`, README "Session 19"): inheritance cartoon; shared
   slots vs split time (20 bins within $|z|\le1.04$ of the full expectation); a signal pulse written
   into slot order (6 slots within $|z|\le1.21$; a 30% pulse returns as ≤17% — blurred, not lost).
   ⭐ **LaTeX write-up of the editing layer: `writeup/editing_layer.tex`** (`\input` from
   `simulator_figures.tex`, now both layers, 24 pp) — model and equations, validation, Fig S5 captions.
   **S5d** (added): a programmed pause-and-burst rate — realised rate per open tape on the step, 0
   edits in the pause, $z$ SD 1.00 over 36 bins; ⚠ true edit times, so *imposed* not *recovered*
   (recovery = item 3). The collision-vs-signal-share curve is deferred to the homoplasy test.
   ⚠⚠ **My claim that shared
   slots hit the 6-slot ceiling past ~0.7 was WRONG**: the curve bends, slope 5.5 → 2.9 slots per
   unit time by harvest — saturation halves late recording, it does not stop it.
   **⇒ NEXT (Justin's call on order): the fitness-neutral state layer (Fig S4's recommendation) and
   the dropout layer (rung 1), each as its own proposal.**

0-PREV9. **⭐⭐ 2026-09-24 — SWITCH DETECTABILITY MEASURED; BACK TO BUILDING THE SIMULATOR.**
   *(superseded 2026-09-27 — the editing layer it pointed to is now built; see 0-CURRENT)*
   `analyses/2026-09_simulator`, README "Session 17 (cont.)"; `src/12`, `src/13`, Fig S4a/b; notes
   §S4.8; log session 17 (cont.). ⚠⚠ **The information-budget proposal below was reviewed and NEVER
   RUN** — its Table 2 used an unstated, inconsistent $p_1$ (0.20 vs 0.24) that moved the $k=30$, 24×
   call across the 3-nat line; per-branch evidence is not a bound; the temporal rank was called both
   lower and upper bound and was grid-dependent by construction.
   **Replacement (approved):** expected evidence for an inherited switch lasting $\Lambda_e$ edits/tape,
   $\mathcal I=k(1-d)\sum_bW_b\,\mathrm{KL}(\bar p_b\|p_0)$ nats, edits placed only to their branch;
   callable ⇔ $\ge3+\ln H$ (7.1–12.7 nats). ✅ Closed form vs simulated-tape LLR: worst $|z|=2.43$/36.
   **At $k=30$, $p_1=0.3$ (ranges over 30 $(n,
ho)$ settings), fraction of all switch locations
   callable:** 0 at 0.25 edits/tape, ≤1.4% at 0.5, 9–36% at 1 (24×), 23–63% at 2 (24×); 2-fold ≤6%.
   ⚠ **Found after the run: that metric is dominated by late switches** (43–92% of tree length in the
   last 30% of $T$). **By start time: 2-edit ≥15× switches in the first 60% are callable in ≥89% of
   locations in every setting.** $m^*$ = 2–5 cells; branch-only keeps 83–97% of timing-known at 2
   edits; half-callable needs $k$ = 88–176 at 0.5 edits/tape; $p_1$ is a ~10× lever.
   **⏳ THE EDITING LAYER IS NOW SPECIFIED AND AWAITS APPROVAL** — "PROPOSAL (2026-09-24c)" in the
   analysis CLAUDE.md, theory `notes/sciphy_notes.md` **§S4.9** (new), deliverables `src/14` +
   `src/15`; **build and validation only**, the first scientific run returns as its own proposal.
   ⭐ New in §S4.9: the **exact inverse of a piecewise-constant $\Lambda$** (one `searchsorted`, no
   root-finding; a zero-rate Dox window needs no special case); the **channel budget**
   $\sum_a p_a\lesssim0.3$, so a second recorder splits the same share rather than gaining capacity;
   and ⭐ **homoplasy with a signal channel**,
   $\langle\xi(t_1),\xi(t_2)\rangle=\sum_ap_a(t_1)p_a(t_2)q_a+(1-\sum_ap_a(t_1))(1-\sum_ap_a(t_2))q_L$
   — at one signal symbol and $p=0.3$ the instantaneous $q\approx0.098$, **~6× Park's 0.0170**
   ($1/q$: 57 → 10). ⚠ **DERIVED, NOT VERIFIED — do not quote** until check E runs.
   ⚠ The validation's depth law is **tree-blind** and the per-slot check is the **only** one that
   sees edit order, so the abandon criterion is "order check fails under time-varying $\xi$ while
   passing under constant $\xi$" ⇒ re-derive §S4.2, do not patch the sampler.
   ⚠ **One decision genuinely open: $\Lambda_{\rm pre}$** — whether Park's tapes were already
   editing before the clone founder. Not in the notes, not checked against the paper; irrelevant to
   the design sweep, material for Park adjudication.
   **⇒ NEXT: Justin's decision; then `src/14`/`src/15`, then the fitness-neutral state layer
   validated on the regime Fig S4 calls recoverable.**

0-PREV8. **⭐⭐ 2026-09-23/24 — THE TIME-VARYING RECORDER IS DERIVED; A PROPOSAL AWAITS APPROVAL.**
   *(superseded 2026-09-24 — the proposal was reviewed, replaced and answered; see 0-CURRENT)*
   Theory: `notes/sciphy_notes.md` **§S4** (new). Proposal: `analyses/2026-09_simulator/CLAUDE.md`,
   "PROPOSAL (2026-09-24)". Log: session 17. **No compute run this session.**
   ⭐⭐ **In $\Lambda$-time $\tau=\Lambda(t)=\int_0^t\lambda$, the recorder is EXACTLY SciPhy's model** —
   so epochs, cell-state transitions and branch endpoints are all just knots in $\Lambda$, a
   time-varying **composition** $\xi(t)$ is free (count and time laws unchanged), and a time-varying
   **rate** costs one extra knot. ⭐ **The likelihood survives**: an $O(N^2K)$ forward recursion over
   epochs, with the prefix/lcp structure and the Eq. 9 intersection untouched.
   ⭐ **Build route (ii)** — the first $c=N-|a|\le6$ jump times are partial sums of iid Exp(1), so the
   sampler draws exactly $c$, is sorted by construction and wastes nothing at the wall. ⚠ This
   corrects my own call of route (i) ("count → uniforms → sort → truncate") as the fast one.
   ⚠⚠ **Painting cell states onto the tree library is exact only if the state is fitness-neutral.**
   Proliferative states need a multi-type birth–death in the *tree* layer; the library then becomes a
   stepping stone. ⭐ The two-pass optimisation survives (count trajectory becomes a vector; the
   lineage an event lands on is uniform *within its type*).
   ⚠⚠ **Two confounds named for $\lambda(t)$:** (i) fixed $T$ + ultrametricity kills a *global*
   rescaling but not a *local* trade, and since both higher $\theta$ and higher $\rho$ push branchings
   later, **the early shape of $\hat\lambda_0(t)$ is confounded with $(\theta,\rho)$** — testable on
   the existing library; (ii) a state changing proliferation plausibly changes editing rate through
   the same mechanism (dNTP supply is cell-cycle linked), so $\lambda$ and $b$ may be coupled by
   biology. Underlying question: **is editing per unit time or per division?**
   ⚠⚠ **FOUR CORRECTIONS to §S3.1–S3.2 from reading BOTH repos' source** (`azwaans/SciPhy`,
   `seidels/sciphy-materials`): the **tape-loss simulation is in neither repo** (so row A6 has no
   released implementation); their simulator **cannot vary rates across branches** (no
   `branchRateModel` input — the element in their own XML is inert); one tape per simulation object;
   validation trees come from `bdmmprime` at **$\rho=3\times10^{-5}$**, 27× below the value we
   inherited. ⭐ And **skyline + OU is already in their stack**, pointed at $b,\delta$ rather than the
   clock — so moving it onto $\lambda(t)$ is precedented.
   ⭐ **Derived, NOT verified:** with $\xi$ time-varying the homoplasy quantity is
   $\langle\xi(t_1),\xi(t_2)\rangle$; for independent write times this is $\bar q$ (so pooled
   $q\approx0.0170$ is right), but collisions occur at the *same site index* and same-index writes
   happened at similar times ⇒ **the per-site $q$ is the correct input.** ⚠ Jensen needs the
   *edit-weighted* site mean; only the unweighted direction has been checked (5/5). **Do not quote.**
   ⭐⭐ **Justin's information worry — $k\approx30$, $N=6$ — splits in two.** Population $\xi(t)$ is
   over-determined ($\sim1.4\times10^6$ draws). **Per-lineage** state paths are budget-limited: a
   branch carries $k$ independent records, not $mk$. Hard ceiling: **a cell records $\le kN=180$
   symbols ever, of which $\le$30% may be signal ⇒ ~50 signal symbols per cell, total.**
   **⇒ PROPOSAL (awaiting approval): the information-budget pair**, two closed-form calculations that
   use **no simulator and no tree** — (a) *temporal rank*, the SVD of the $N\times G$ Beta/Gamma kernel
   taking the signal history in $\Lambda$-time to the $N$ observed per-site compositions; (b)
   *per-branch evidence*, the Poisson KL $m[p_1\ln(p_1/p_0)-(p_1-p_0)]$ nats at
   $m=k(1-d)\Delta U$. ⚠ Both are **upper bounds** — they never ask whether $\Lambda$-time converts to
   calendar time — so **only a negative result is decisive**. `src/12`, `src/13`; seconds, one core.
   **⇒ THEN the editing layer**, in $\Lambda$-time, route (ii), edit times carried from the start.

0-PREV7. **⭐⭐ 2026-09-22/23 — FIGURES S1/S3 AND A LATEX WRITE-UP; THE LIBRARY IS COMPLETE.**
   `analyses/2026-09_simulator`, README "Session 16"; log session 16. Both extension arrays done,
   **1,870 cells / 37,380 trees, zero faults**. Write-up `writeup/simulator_figures.tex` (pdflatex;
   Justin edits it) holds every tree-layer equation. ⭐ New verified closed form: $K\mid K\ge1$ is
   geometric, $\beta'=\rho\beta/[1-\beta(1-\rho)]$.
   **Fig S3 (illustration, not a test):** turnover bends the LTT up near harvest (tip rate 4.0 →
   7.5 → 10.2 at $\theta$ 0/0.5/0.7, $\rho$=1, $n$=63); capture reverses it (7.5 → 0.008 from
   $\rho$=1 to 0.002). ⚠ My prediction that $\theta$ lines bunch at low $\rho$ was WRONG — they
   shift later, the same direction as raising $\rho$.
   **⭐⭐ Framing agreed with Justin: turnover inference is NOT a central aim.** $L(t)$ counts
   independent records of time $t$, so the tree decides which timepoints of the signalling history
   are recorded well (precision ∝ $L(t)$, not $n$), and survivorship decides whose history is
   recorded (genuine bias if the signal affects fitness — not yet representable).
   **Declined by Justin:** S2 validation figures; closed-form and matched-pair confounding tests.
   **Deprioritised:** the Yule-differenced LTT.
   ⚠ Corrections (no scientific number moves): 72,000 validation trees not 84,000; check A never ran
   at Park scale; the attempts envelope $2.7n/(1-\alpha)$ is asymptotic and is 1.65× low at
   $\theta$=0.7 — plausibly most of defect 8.
   **⇒ NEXT: the editing layer**, then tape saturation vs $L(t)$. ⚠ Mouse $\rho$ ask to Jihye Park is
   now a PI discussion item.

0-PREV6. **⭐⭐ 2026-09-20/22 — THE SIMULATOR IS BUILT, VALIDATED, AND THE TREE LIBRARY EXISTS.
   ⭐⭐ THE BDS DENSITY IS DROPPED.** `analyses/2026-09_simulator/src/` holds `01_bdtree.py`
   (Gillespie forward + reject → genealogy → $\rho$-sample → reconstruct, plus a naive oracle),
   `02_validate_tree.py`, `03_cost_curve.py`, `04_tree_library.py`, `05_submit_library.sh`.
   **✅ VALIDATION PASSES EVERYWHERE**: 84,000 trees, **zero structure faults**, 3 turnovers × 3 $n$
   × 2 capture fractions plus structural checks at $n$ = 210/1,024/3,387. Pruning load spans
   **3.4–65.2** nodes per branch point (19×), so degree-2 suppression is tested across the regime.
   **✅ COST MEASURED ⇒ the decision quantity is the ATOMIC UNIT** (one tree of the arm's largest
   clone), **not** core-hours, which parallelise over clones and replicates. Worst case in the whole
   project is Subclone at Park-like $\rho$, **70.7 h**, inside the 7-day cap. ⇒ §S3.3.5 route (c) and
   the owed branching-time density verification are **no longer needed**. ⭐ The cost model validated
   **out of sample** (0.91× on seconds, 1.00× on peak live lineages at an $n$ not used to fit it).
   **✅ TREE LIBRARY: 29,780 trees, zero faults, 97 MB** (gitignored). Stocks the **range** of clone
   sizes, not Park's clone list — 20 log-spaced sizes pinning the five arm maxima plus every integer
   2–64 (97.1% of Park clones, median 8). Stores `parent` + **branch lengths** (not node times) and
   seed provenance; replay is **bit-identical**.
   **⭐⭐ $\rho$ DOMINATES $\theta$ BY 3–5×** on coalescent depth (+0.27…0.34 over $\rho$ vs
   +0.04…0.11 over $\theta$, monotone 20/20 and 5/5). ⇒ pinning the mouse capture fraction matters
   more than pinning turnover.
   ⚠⚠ **$\rho=8\times10^{-4}$ was SciPhy's HEK293T constant, never a Park measurement.** Corrected:
   Initial ~0.24 (upper bound), Subclone 0.1–0.3, mice **unknown** — IVIS gives relative flux, not a
   cell count. ⚠ SciPhy found a nominal sequenced/population ratio over-stated effective $\rho$ by
   **4–16×**, so treat every nominal value as an upper bound. **⇒ ASK JIHYE PARK: total viable cells
   per dissociation, or tumour mass, per organ at day 45.**
   ⚑ $\theta$ from the pool's realised doubling (8,000→160,000 in 10 d = 55.5 h) against H1299's
   intrinsic 22–30 h gives **0.46–0.60**, the only edit-independent handle; hence a grid, not a point.
   ⚠⚠ **$\theta$ cannot be fitted before the editing layer exists** — every observation of
   within-clone structure in Park is edit-mediated (ClonalBC gives membership, no internal structure).
   ⚠ **EIGHT defects this thread, every one in a test, reading rule or projection, none in the
   simulator** — see `analysis_log.md` sessions 14–15. The recurring shape: a statistic fitted or
   calibrated in one regime and applied in another.
   **⇒ NEXT:** read arrays `14228126` ($\theta=0$ Yule reference) and `14228127` ($\rho$ extended to
   0.05/0.02/0.0005), compute the **Yule-differenced LTT** to decide whether turnover survives at the
   mouse capture fraction, then **the editing layer**.

0-PREV5. **⭐⭐ 2026-09-15/17 — THE SIMULATOR THREAD IS OPEN. Tree model SETTLED, editing
   layer MEASURED, nothing built yet.** New directory `analyses/2026-09_simulator` (its CLAUDE.md is
   the full design); theory in `notes/sciphy_notes.md` **§S3**; running record `analysis_log.md`
   session 13. **`src/` is deliberately empty — no script has cleared the approval gate.**
   **Purposes I and IV lead** (Justin's call): *adjudication* — quantify the consequence of what is
   already established — and *design*, the $(p,\lambda,m,k,j,\ell)$ sweep.
   ⚠⚠ **TWO SCOPE CORRECTIONS, both narrowing.** (i) I proposed compute for a **dead question** — an
   Initial compatibility rerun and a Subclone pricing — serving the max-compatible-set route that
   died in the 2026-09-01 pivot. **Both withdrawn.** Compatibility survives only as a free end-stage
   check, since Mouse3 is complete on disk. (ii) **The homoplasy null is narrower than framed**: the
   mouse arms are already measured as near-homoplasy-free (0.03–0.11 recurrences per level-0 prefix
   node, 0.4–1.1% of nodes with any), so it is load-bearing only for **Subclone** — where the
   strongest dropout signals also live, so the two processes are entangled — and for the design
   sweep. ⇒ **fig 5 to be renamed and rescoped**; incompatibility is a perfect-phylogeny quantity and
   the likelihood route wants *reconstruction accuracy*.
   **✅ SciPhy Session 3 read** (the validation methods, queued since session 2a). They simulate 100
   birth–death trees, draw clock rate $\sim\mathrm{LogNormal}(-2,0.5)$ and $\xi\sim\mathrm{Dir}(1.5)$,
   decorate 10 tapes, and infer with the *same* distributions as priors (that is SBC — it tests the
   implementation, not realism, so **do not inherit it**: our null needs parameters *fitted* to Park).
   ⭐ **They already simulate both our dropout axes by name** — heritable silencing + sequencing
   dropout — but **filter to a complete submatrix rather than modelling it**, which is exactly the
   row-A6 gap. ⚑ Reusable: **PI distance is "particularly sensitive" to tape loss; wRF rises only
   weakly** — tells us which metric will show the effect.
   **⇒ Language: PYTHON.** Their simulator is 260 lines of Java and takes the tree as an *input*;
   all the optimisation (caching 3.5×, threading, 8× overall) is in the **likelihood**, a different
   workload. Drive BEAST externally only if SciPhy *inference* is wanted.
   **⭐⭐ TREE MODEL, both parts verified.** (a) **Shape and time factorise** — conditional on tip
   count the topology is independent of $b,\delta$ (checked at turnover 0 / 0.14 / 0.75; root splits
   match Yule–Harding to ≤2.0 se). Shape is parameter-free; $b,\delta,\rho$ act only on the branching
   *times*. ⚠⚠ "Random binary tree" is ambiguous: PDA ≠ Yule, PDA is far more imbalanced, and clade
   sizes set $m$. (b) **Clone sizes CANNOT come from one homogeneous birth–death** — its geometric
   tail predicts $2.8\times10^{-14}$ (Mouse3) to underflow (Mouse2) clones as large as the largest
   observed; one is observed in every arm. ⇒ **do not simulate clone sizes; take them from the data
   and condition the within-clone tree on observed size.** ⚠ $(b,\delta,\rho)$ are not separately
   identifiable — **fit two effective parameters, not three**; with shape free the tree contributes
   essentially **one number**, how deep the coalescences sit.
   **⭐ The BDS branching-time density is closed-form and analytically invertible**:
   $G(x)=[h(x)-\rho]/[h(t_{or})-\rho]$ with $h=1-p_0$, because $p_1=h'/K$. Both $p_0$ and $p_1$ fall
   out of the generating function at $s=1-\rho$ — no new machinery. ⇒ exact $O(n)$ sampling, which is
   what makes a 10,997-tip clone feasible. ⚠ Verified to $\sup|{\rm emp}-G|=0.0080$ over 7,867 trees;
   **not yet settled** because within-tree dependence makes the naive KS critical value inapplicable.
   **⭐ EDITING LAYER MEASURED (all five arms, cached matrices).** ⚠ **Depth 0 is censored** —
   "recovered but unedited" is indistinguishable from dropout, so fits must be zero-truncated; at
   Initial's $\hat\Lambda\approx2.82$ that is up to **a quarter of its apparent dropout**. **A single
   rate is rejected**, $\chi^2/\mathrm{df}$ = 15,836–86,154. **Per-tape rates are real** (mean depth
   1.33–5.54 sites on Mouse3; $\mathrm{corr}$ with dropout −0.33 to −0.63, **unchanged** in the
   best-captured decile, so not a capture artefact — and SciPhy fits per-tape clock rates too).
   ⭐ **Site 6 is mechanistically different and survives the per-tape fit** (obs/exp at depth 5/6 =
   2.09/0.82 on Mouse3), matching the independently-measured elevated $q$ at site 6 in 5/5 arms.
   ⚑ **Initial vs the mice is a natural two-timepoint experiment** ($\Lambda$ 2.87 vs 5.39–5.69).
   ⚠⚠ **Editing and dropout are NOT separately fittable** — missingness is informative for depth, so
   fitting $\Lambda$ on clean reads conditions on a depth-dependent selection and is biased upward.
   This **revises** the "calibrate editing first, then dropout" ordering proposed earlier the same day.
   **⇒ NEXT:** (1) self-calibrate the density check by splitting the existing 7,867 trees — no new
   forward replicates; (2) build the Option C sampler, validating density and sampler *separately*;
   (3) the joint editing/dropout fit. ⚠ Each needs a proposal under the approval gate.

0-PREV4. **⭐⭐ 2026-09-14 — ⭐ THE SILENCING EVIDENCE IS SUFFICIENT (Justin's call). FIGURE
   PROGRAMME CLOSED; THE SIMULATOR IS NEXT.** `2026-08_park-compatibility`, README and its CLAUDE.md.
   **Four figures carry it**, five arms each: `fig6a` the ladder (held-out gain vs parameters spent),
   `fig6b` $Q$ (the lineage share of what the technical model left), `fig6c` per-tape unanimity
   (missing vs present against the diagonal), `fig6d` the companion (capture matched, relatedness not).
   **Ladder:** Subclone **+8.31 nats/cell, $Q$=15.9%** · Pre-TX **+4.59, 7.1%** · Mouse2 +2.47 ·
   Mouse3 +2.19 · Mouse1 +1.48 — positive 5/5 at 16–90 se, one added parameter against 3,232–64,975.
   **Per-tape unanimity** ($k$=5, common tapes): Pre-TX **9.77× missing vs 1.22× present**, Subclone
   **3.84× vs 1.15×**, mice ~1.2× vs ~1.03×.
   ⚠⚠ **Four corrections this thread paid for, all recorded**: the null must exclude self; a cell
   could be its own nearest relative; stratifying on an ESTIMATE does not hold the truth fixed (a
   no-structure simulation still rose 14.9→28.2%); and capture matching must be by rank, not decile
   (deciles inflated folds up to 20%).
   ⇒ **NEXT: the simulator.** Target the ladder's 4-vector including the SIGN of $M_2$, the
   variogram's slope and convexity, the nats-by-$k$ inversion, and the unanimity fold. ⚠ These are
   JOINT constraints on (tree, editing, dropout) — the variogram's $x$-axis is the editing process —
   so calibrate tree and editing first, then use these to falsify rather than to fit.

0-PREV3. **⭐⭐ 2026-09-11 — THE NESTED LADDER IS BUILT (`77`), AND IT FOUND A BUG IN THE NULL
   THAT ALSO AFFECTS `74`.** `2026-08_park-compatibility`, README "The nested ladder".
   **The design, agreed with Justin over three rounds:** fit **within clone** (so clone, batch,
   harvest and mouse are held fixed *by construction*, not by trusting a $\gamma$ term), hold out
   **entries** not cells (so a rung can LOSE — the only way the comparison means anything), and fit
   $M_4$ **two-stage** on a frozen offset (so $\Delta_4$ is a conservative lower bound and "one
   parameter" is literal). Justin's simplification — fit $\alpha$ and $\beta$ inside the clone
   rather than adding $\gamma_{Cz}$ — is **exactly equivalent**, since the likelihood factorises over
   clones, and it fixed an identifiability error of mine (one constraint is needed **per clone**).
   ⚠⚠ **THE NULL MUST EXCLUDE SELF.** The $M_3$ score equation forces $\sum_{c\in C}r_{cz}=0$, so a
   self-excluding neighbour set carries $-1/(n_C-1)$ of the cell's own residual. `74`'s null permutes
   residual ROWS across fixed neighbour SLOTS — a uniform subset of ALL $n_C$ cells INCLUDING $c$,
   expectation 0 — so it carries no leak and obs−null cannot cancel it. Negligible at $n_C=3387$,
   **fatal at $n_C=31$**: Pre-TX returned a negative lineage rung until fixed. The null is now
   **$k$ random clone-mates, self excluded**. ⚠ `74`'s small-clone numbers are in question.
   **⭐ RESULTS (floor 100, $k=20$, nats/cell obs−null):** Subclone **+8.31±0.09**, $Q$=**15.9%** ·
   Pre-TX **+4.59±0.12**, 7.1% · Mouse2 +2.47, 4.4% · Mouse3 +2.19, 3.8% · Mouse1 +1.48, 2.4%.
   **Positive 5/5 at 16–90 se**, $w$ = +0.78…+1.55. $Q$ = *of everything still unexplained after
   every technical correction, the share that knowing a cell's relatives removes* — the talk number.
   **⭐ M2 (per-cell capture) is NEGATIVE on Subclone and Pre-TX** and strongly positive on the mice:
   they carry a ≥100-tape cell filter against ≥20, so where QC is strict a per-cell parameter is pure
   noise out of sample. Fig 3c's "the shelf is a QC choice" as a held-out *loss*.
   ⭐⭐ **Subclone is FLAT across the floor sweep** (+8.29/+8.31/+8.31 — its clones are all large,
   so the floor drops 21 of 38,636 cells): the control proving the rise elsewhere is about *which
   clones are retained*, not about the sweep itself. ⭐ **$k$ optimum is near 20 even at $n_C$ in the
   thousands** (Subclone +6.82/+8.31/+7.57 at $k$=5/20/50), so the fall at large $k$ has two distinct
   causes: $k/n_C$ on small clones, and reaching past the genuinely related cells on large ones.
   **⭐ Clone floor monotone 4/4** (Pre-TX +0.75→+4.59 from floor 20→100), confirming Justin's
   intuition — but **clone size makes the measurement cleaner, not the effect bigger**, and the rule
   is $k\lesssim0.2\,n_C$.
   **⇒ NEXT: the $\gamma$/$\beta_z$ skew test** (is the clone-tape coefficient right-skewed, as
   one-directional Dollo loss predicts, against a permutation null?), then the talk figures.

0-PREV2. **⭐⭐ 2026-09-11 — BOTH STATISTICS MEASURED ON ALL FIVE ARMS AT 100% COVERAGE; THE
   OWED LIST IS CLOSED AND THE SIMULATOR IS THE ONLY THING LEFT.**
   `2026-08_park-compatibility`, README "Session 10". **⚠⚠ Two defects in `73`/`74` found by reading
   the code before sizing the jobs.** (i) *A cell could be its own nearest relative*: self and
   cross-clone pairs were both $-\infty$, so they tied at $+\infty$ under `argsort` and were ordered
   by index — exposure at $k=50$ was **71.5% of Pre-TX cells**, and it does not cancel in obs − null.
   ⚑ The published Mouse2 c76 result was unaffected (0.0% exposure) and reproduces to $10^{-15}$.
   (ii) *443× of the arithmetic was discarded*: a pooled $n\times n$ matrix where only within-clone
   blocks are used. Both fixed by working **one clone at a time** — Pre-TX **68 min 53 s → 33 s**,
   and `--nsub` is gone, so coverage is 100% (Subclone 5%→100%, Mouse2 13%→100%).
   **⭐ Variogram, obs − null top bin:** Pre-TX **+0.2618** ($t=95.9$) · Subclone **+0.1406**
   ($t=31.8$, 127.0 M pairs) · Mouse2 +0.0419 · Mouse1 +0.0369 · Mouse3 +0.0190. Null flat in every
   bin of every arm; interior monotone 5/5. **Pre-TX is the strongest arm in the thread.**
   ⚠⚠ **CORRECTION: "Subclone is a cliff, not a gradient" was a 5%-subsample artefact** — at full
   coverage it is strictly monotone 13/13. `--nsub` *reshapes* the curve, it does not merely add
   noise. ⚑ Only the SLOPE is a finding: the pair-weighted mean is pinned at the all-pairs reference
   by $\sum_c r_{cz}=0$, so the negative low bins are the complement of the positive high ones.
   **⭐ Prediction task, best $k$, nats/cell (obs − null).** Largest clone: Subclone c2 **+11.29** ·
   Pre-TX c7 **+10.64** · Mouse2 c76 +4.04 · Mouse3 c110 +3.33 · Mouse1 c36 +1.73. Pooled: Subclone
   **+9.26** · Pre-TX **+2.86** · Mouse2 +2.65 · Mouse1 +0.88 · Mouse3 +0.62.
   **⭐⭐ The best $k$ INVERTS with clone size** — large clones rise with $k$, small ones collapse
   (Pre-TX pooled +2.86 → +0.18 from $k=5$ to $k=20$), same $\gamma$ constraint. **Quote $k$ relative
   to $n_C$, never absolutely.**
   ⭐ *Subclone pooled, 38,636 cells: where the model says 7%, the tape is missing in **3%** of cells
   whose relatives all have it (n=268,916) and **90%** of those whose relatives all lack it
   (n=5,715)* — the same read-off as Mouse2 c76 but on fat counts, retiring the thin-cell caveat.
   **✅ SD floor swept: it does not matter** (a 20× change moves the curve <0.5%), because the floor
   binds where the model is *right*. **✅ Fig 4e built** (`75`, three standalone PNGs).
   **⇒ NEXT: THE SIMULATOR.** Calibration target, per arm, through the identical scripts: the
   variogram's slope and convexity (not its level), the top-bin value (+0.019 to +0.262, a **14×
   spread across arms**), and the nats-by-$k$ curve including its inversion.

0-PREV. **⭐⭐ 2026-09-10 — OFF EVENT COUNTING. Two statistics that need no events.**
   `2026-08_park-compatibility`, README "Structured dropout without events". Justin's call, recorded:
   events are hard to justify and probably useless for simulator calibration, prevalence (1.3–25%) is
   a weak headline, and the collapse is a greedy heuristic that fragments 4.2× on Subclone.
   ⚠⚠ **The confound both scripts defeat:** relatedness is read from the edit data and dropout decides
   which edits are readable ⇒ **DISJOINT TAPE SPLIT** (relatedness from half A, dropout from half B).
   **`73` variogram** — similarity of Pearson-residual dropout profiles against lineage relatedness.
   **Monotone in 4/4 arms run**, null flat in every bin: Subclone −0.014→**+0.152** ($|t|$ to 39),
   Mouse1/2/3 −0.03→+0.034. Pre-TX pending.
   **`74` prediction task — the digestible one.** Predict a cell's dropout from its $k$ nearest
   relatives (found on half A, self excluded), one scalar $w$ on top of the fixed predictor
   $\eta=\alpha_c+\beta_z+\gamma_{Cz}$, evaluated on held-out cells. **Mouse2 c76: +3.04 nats per
   cell** (null −0.001). ⭐ *Where the model says 14%, the tape is missing in 9% of cells whose
   relatives all have it and **99%** of those whose relatives all lack it.*
   ⚠ Quote observed − null only ($\gamma$ forces $\sum_c r_{cz}=0$, biasing clone-mates by
   $-1/(n_C-1)$). ⚠ Quote the table, not the odds ratio. ⚠ Print entry counts — extreme cells are thin.
   ⚠⚠ **The effect is CONCENTRATED, not diffuse** — that reconciles every seemingly-inconsistent
   number in this thread. **Stratify, never average**, to convey magnitude.
   ⚠⚠ **Completeness is partly the attribution rule** ($\Lambda_{\rm hard}$ prefers complete clades):
   power-controlled, strong in 3 arms, equivocal in Mouse1/Mouse3.
   **⇒ NEXT: Pre-TX variogram, `74` on all arms, sweep the Pearson SD floor, then the SIMULATOR —
   calibrated by pushing simulated data through `73`/`74` and matching the curve.**
   **Direction 2 PARKED** (evidential, not modelling; effect on $q$ is a fraction of a percent).
0-NEWEST. **⭐⭐ THE TEST IS ANALYTIC AS OF 2026-09-10 — `67_exact_merge.py`, and the machinery is gone.**
   No calibration draws, no clade-size strata, no permutations required (kept only to validate).
   The $\gamma_{C,z}$ fit forces $\sum_{c\in C}(X_{cz}-\tilde p_{cz})=0$, so under the within-clone
   permutation a clade is a simple random sample **without replacement** from its clone's residuals,
   giving closed-form moments $\mathbb{E}_\pi[T]=m\bar r$,
   $\mathrm{Var}_\pi[T]=m\frac{n-m}{n-1}\sigma^2$ (population = the clone's cells in that BLOCK).
   Then $p=\max(p_{\rm normal},p_{\rm hypergeometric})$ and one Bonferroni cut
   $p\le\mathcal{E}/N_{\rm test}$, which bounds expected false **events** because events are unions
   of combos and the collapse only merges or drops.
   ⚠⚠ **The model variance $V$ is wrong by ~2×** (permutation SD of $z$ is 0.51–0.67, not 1); my
   Monte Carlo check simulated the model null with $\tilde p$ FIXED and so assumed its conclusion.
   Calling was unaffected; the "standard deviations" interpretation was not.
   ⚠⚠ **Edgeworth dropped before building** — at $z=6$ the correction is 37× the leading term.
   ⚑ Strata unnecessary ($\mathrm{Var}_\pi$ conditions on $m$ and $n$); testability structural
   ($\sigma^2>0$, $m<n$; 53.3% on Mouse3 — the rest have $T\equiv0$ by construction).
   **Mouse 3: 92 events / 2.97% at $\mathcal{E}=1$**; at matched stringency the three routes converge
   (128 / 127 / 132 events, 85 clone×tape pairs shared by all three). **9 s / 1.76 GB**, zero
   permutations ⇒ laptop-scale for future data. Launched on all five arms 2026-09-10.
   ⚠ Owed: normal tail validated only to $p\approx10^{-3}$ vs events at $10^{-9}$; Bonferroni over
   dependent tests over-corrects; the hypergeometric is 13× conservative.
0-NEW. **⭐⭐ THE DETECTOR WAS REBUILT (2026-09-09) — an event is defined on two axes.**
   `2026-08_park-compatibility`, README "The detector, rebuilt". **Detect** with the one-sided score
   test $z=(k-E)/\sqrt V$ — the score of a NESTED family $X_c\sim\mathrm{Bern}(\sigma(\eta_c+\delta))$
   in which $\delta=0$ *is* $H_0$; **attribute** with $\Lambda_{\rm hard}$ (maximised at the largest
   clade that is still complete — the Dollo rule, via
   $\Lambda_{\rm hard}=\Lambda_{\rm soft}-m\,\mathrm{KL}(\hat\pi\|1-\varepsilon)$); **report**
   $\hat\pi=k/m$ instead of assuming it. Mouse 3: **127 events / 3.19% of missing, $\hat\pi$ median
   1.000 against 0.376 predicted** — the first non-circular completeness claim — converging on the
   committed routes (128/3.09%, 132/3.15%).
   ⚠⚠ **$\Lambda_{\rm soft}$ is not a completeness-agnostic $\Lambda_{\rm hard}$**: non-nested against
   $H_0$, so it mixes elevation with the dispersion of $\tilde p$ inside the clade, and **72% of its
   Mouse3 calls had no rate elevation at all** ($z<0.5$). Not a calibration failure — the alternative was
   a mixture. Do not resurrect it as a detector.
   ⚠⚠ **Supersedes two recorded numbers**: partial fraction **29.9%** (not 8.9% — the hard route cannot
   see partials, so that was circular), and the **$\hat\pi$-by-depth gradient is gone**, so "graded
   losses are largely clade coarseness" (09-03, re-confirmed 09-07) was a detector artefact.
   ⚠ Calibration draws are **appended**, not held out — `62 --calib N` alone, one scan each.
   **Fig 5 a/b/c built on Mouse 3**; panel a is **faceted by clade size**, one threshold line per facet —
   that line is the rule and every event clears it. ⚠ Never pool the ceiling across clade sizes: the first
   version did and put 58 of 127 events below a line they were never tested against, because the decision
   variable is on neither axis. **⭐ NEXT: the four other arms** (`64_submit_percombo_soft.sh <arm>`).
0b. **⭐ Does the co-integrated symbol vanish when a tape is silenced?** (`2026-08_park-compatibility`,
   README "Two directions from the B = 1,000 run"). The first **orthogonal** test of the silencing
   mechanism — every result so far infers it from missingness, which is also what technical dropout
   looks like. pegRNA and tape share one cassette and pegRNAs act in **trans**, so silencing
   integration $z$ should remove symbol $s(z)$ from **every other tape** in those cells. ⚠ The
   $z\mapsto s(z)$ map is unknown (`TargetBC` 10-nt vs `NNNN` 4-nt, never linked), so **recover it
   rather than assume it** and let its structure be the evidence: five-way cross-arm concordance
   (166 TargetBCs verified identical across arms), near-injectivity at the collision rate predicted
   for 166 draws from 256 ($E=122$ distinct, 100–106 observed), $\mathrm{corr}(\beta_z,\xi_{s(z)})>0$.
   **⚠ Step 0 is a power calculation**: what fraction of (tape, site) slots is polymorphic within a
   clone / within a clade — tapes are ~4.5–5 of 6 saturated, so only post-loss insertions can show
   the depletion.
1. **Park et al. data** — matrix loaded, $\xi$/$q$ measured, homoplasy quantified (§D.4b Step 0 and
   the $m$ estimation, both done). **Next: build the cross-tape character sets per clone and run the
   compatibility check + the flat-composition negative control.**
2. Simulate the joint design space $(p,\lambda,m,k,j,\ell)$ under ENGRAM-measured parameters,
   sweeping $\lambda$ upward 5–10× from published.
3. Derive the signal-share / dilution trade-off curve (§I.7.5).
4. The corrected reconstruction bound (§H.6.14).
5. Read: PATH close read (brief in notes), then Zwaans/GABI, LAML, ConvexML, Liao et al. 2024.

## HPC notes

**Cluster.** MSK **iris**, Slurm 25.11.5. `bsub`/`lsid` exist but are Slurm shims (`lsid` prints
"Slurm 25.11.5") — write Slurm, never LSF.

### Account vs. partition

- `-p/--partition` = **which pool of nodes** the job runs on.
- `-A/--account` = **which lab's bank the job is billed to**. No money moves; it feeds Slurm's
  fairshare priority (a lab that has used a lot recently queues lower) and the accounting DB.
  Private partitions gate on it — `lesliec` has `AllowAccounts=hpcadmins,lesliec`, so `-p lesliec`
  without `-A lesliec` is rejected.

**Use `-A lesliec` for everything.** It is the only account that clears every partition wanted here:
the private `lesliec` partition allows it, and `cpu`/`cpushort`/`gpu`/`gpushort`/`interactive`/
`cpu_highmem` are open to all accounts except a deny list `lesliec` is not on. (`normantm` — not
this lab, do not use. `preemptable` is locked to the `preemptable` partition, where jobs get killed;
only for cheap restartable sweeps.)

**⚠ Correction to the first draft of this section: `choij10` has no compute.** A `choij10`
*account* does exist in the Slurm DB, but this user is not associated with it — and there is
**no `choij10` partition at all**: 0 dedicated nodes, 0 CPUs, 0 GPUs. The Choi lab's allocation is
**storage only** (28 T on `/data1/choij10`). All compute comes from `lesliec` or the general
partitions.

### Partitions worth using

| partition | nodes | CPUs | RAM/node | GPUs | walltime |
|---|---|---|---|---|---|
| `lesliec` | 4 (`iscb017–020`) | 64/node, **256 total** | ~1 TB | **4× A100 per node, 16 total** | 7 d |
| `cpu` | 239 | 14,264 total | 1 TB+ | — | 7 d |
| `cpushort` | 234 | 13,944 | 1 TB+ | — | 2 h |
| `cpu_highmem` | 7 | 400 | ~4 TB | — | 7 d |
| `gpu` | 59 | 4,176 | 1–3 TB | A100 / A40 / L40S / H100 (4–8) / H200 / H200-NVL | 7 d |
| `interactive` | 15 | 1,088 | — | — | 1 d |

### Submitting — never on a login node

```bash
# interactive session
srun  -A lesliec -p interactive -c 8 --mem 64G -t 12:00:00 --pty bash

# CPU batch — lab nodes first, general cpu as overflow
sbatch -A lesliec -p lesliec,cpu -c 16 --mem 128G -t 2-00:00:00 job.sh

# GPU batch — list both; Slurm takes whichever frees first
sbatch -A lesliec -p lesliec,gpu --gres=gpu:1 -c 8 --mem 64G -t 1-00:00:00 job.sh
```

**⚠⚠ Do not list `lesliec` for work that needs neither a GPU nor a ~1 TB node.** Measured
2026-09-03: 300 one-core 8 G array tasks submitted `-p lesliec,cpu` landed **194 CPUs on `lesliec`,
76% of the lab's four private nodes**, held by one user — while `cpu` had ~9,700 CPUs idle. The four
`lesliec` nodes are the lab's *only* GPU nodes, so pure-CPU work parked there can block a labmate's
A100 job on CPUs with the GPUs free. Resubmitting the same array `-p cpu` returned `lesliec` to
233/256 idle and cost nothing in queue time. **The `-p lesliec,cpu` pairing in the examples above is
for jobs that are few, fat, or GPU-bound; a wide array of small tasks goes to `cpu` alone.**

⚠ For GPU jobs keep the GRES **untyped** (`--gres=gpu:1`). `lesliec` is A100-only; the general
`gpu` partition is mixed. Typing it (`--gres=gpu:a100:1`) forfeits the general partition's
H100/L40S/H200 nodes and defeats the point of listing both.
Inspect with `sinfo -p lesliec,gpu -N -O NodeList,CPUs,Gres,StateLong` and `squeue -u $USER`.

### Environment

**Project env: `/data1/choij10/justin/envs/pando/bin/python`** — python 3.12 + numpy/scipy/
matplotlib, built 2026-08-28 from the **system** `miniforge3` module (`/admin/software/miniforge3`),
*not* normantm's install. Recreate with:
```bash
module load miniforge3/latest
mamba create -y --prefix /data1/choij10/justin/envs/pando python=3.12 numpy scipy matplotlib
```
Scripts that only stream CSVs use stdlib `csv` and run under any python.
`module avail`: R/4.3.0, python/3.8.0, gcc/12.2.0, cuda/12.0, gurobi/9.5.2, miniforge3/latest.

### Storage — ⚠ this corrects the repository map above

| path | size | free | use |
|---|---|---|---|
| `/data1/choij10/justin` | 28 T (lab) | 7.8 T | **everything: data, envs, outputs** |
| `/home/curriej2` | 100 G | **11 G — 90 % full** | dotfiles only; not envs, not data |
| `/scratch` | 2 T | **0 B — 100 % full** | unusable; no `/scratch/curriej2` exists |
| `/localscratch` | node-local | — | per-job temp only, not persistent |

⇒ `data/` symlinks point into **`/data1/choij10/justin/`**, *not* scratch. The repo map's
"symlinks to scratch" line at the top of this file is wrong for this cluster.
Purge/backup policy for `/data1`: **TBD**.

### Network

Outbound HTTPS works from compute nodes with no proxy variables set (checked: `ncbi.nlm.nih.gov`
200, `zenodo.org` 200) — data can be fetched on-cluster directly.

### Park data

**Uploaded 2026-08-28** — Justin's own copy from Jihye Park, at
`/data1/choij10/justin/pando/data/cancer_metastasis/` (627 MB, 6 CSVs; `data/` is gitignored).
Five `*_EditTable_filtered.csv` (cell × 166 tapes × 6 sites, wide) + `clonalbc_percell_hamming1_corrected.csv`
(clone assignment). 99,451 cells. Missing = the literal string `None`.
*(A lab copy of what appears to be the same experiment sits in `/data1/choij10/jihye/Cancer_Lineage/`
— `Mouse1–4`, `Subclones`. Not being used.)*
✅ **Clone structure resolved against the paper 2026-08-31 (§D.4c).** The "~75 clones × ~74 cells"
in the old notes was a *misreading*: it is Metient's **migration** subset — Mouse 1 only, clones with
≥10 cells that appear in ≥2 organs (93 → 76 → 75 after the collision screen; 5,551 cells). We
reproduce their 93 and 76 exactly, so our ClonalBC handling **is** their pipeline. Tree
reconstruction has no such threshold: one clone at a time, cells = clonal-barcode table ∩ group edit
table. ⚠ **Their cell filter (≥100 recovered tapes for Initial/Subclone, ≥20 for the mice) is NOT
applied in the delivered tables** — apply it ourselves; it drops 2.1% of cells. ⚠⚠ **WRONG (2026-11-03, fig 4 gate): the filter IS applied** — the rebuild reproduces Mouse1/2/3 and Subclone exactly and every cell clears T (20 mice, 100 in vitro) under Step5's key. The apparent 2.1% shortfall counted only non-`None` tapes; captured-unedited tapes count toward Step5's floor but read `None`. Our extra floor removed cells Park kept (small; no conclusion known to move). Pooled `ClonalBC`
has 3,294 barcodes, median 7 cells, max 27,537, five clones holding half the cells.

Step 0 (§D.4b) and the $m$/homoplasy quantification **done** — see `analyses/2026-08_park-compatibility`.

---

### ⚠ Right-size the request — big asks queue behind small ones

`submit.sh`'s defaults (128 G, 12 h) are a **ceiling, not a recommendation**. Oversized requests sit
in `PD` behind jobs that would have run immediately, and on a busy day that is the difference between
results tonight and results tomorrow. Two rules:

**1. Estimate before submitting.** Ask what actually drives peak memory, not what the input weighs.
For the compatibility check it is the **single largest clone**, because clones are processed one at a
time — not the table size. Measured 2026-08-31 (`sstat -j <id>.batch -o MaxRSS`):

| table | characters | largest clone | **peak RSS** | requested |
|---|---|---|---|---|
| Mouse3 | 55,875 | 2,372 chars / 210 cells | **2.1 G** | 64 G |
| Mouse1 | 157,356 | 14,640 chars / 1,607 cells | **3.4 G** | 128 G |
| Mouse2 | 75,733 | 15,533 chars / 3,387 cells | **4.2 G** | 128 G |
| Initial | **1,006,226** | 3,963 chars / 127 cells | **1.9 G** | 256 G |

⇒ Initial has **18× more characters than Mouse2 and uses less than half the memory**, because its
biggest clone is small. Sizing on table size would have been exactly wrong. Every one of these
requests was 30–134× oversized.

⚠⚠ **A mid-run `MaxRSS` is worthless when the job processes work in size order.** The table above
was read ~4 minutes into runs that sort clones by *ascending* size, so it measured the cheapest
clones and nothing else. The rule of thumb derived from it was wrong: **Mouse2 then died
`OUT_OF_MEMORY` at 128 G**, and Mouse1 climbed from 3.4 G to >20 G once it reached its large clones.
Only a **completed** job's `MaxRSS` (`sacct -j <id> -o MaxRSS`) is a size estimate; a partial reading
tells you nothing except a lower bound.

Bound script 14 analytically instead: peak is driven by `nnz(MM^T)` for the single largest clone,
`≤ Σ_cells k(k−1)/2` with k = characters containing that cell, at ~16 bytes per non-zero.

**2. If a job will not start, resubmit smaller rather than waiting.** Check why first:

```bash
squeue -u $USER -t PD -o "%.10i %.16j %.40R"      # reason: Priority / Resources / QOSMaxJob…
sinfo -p lesliec,cpu -o "%.12P %.6a %.15F %.10m"  # nodes A/I/O/T -- is anything idle?
sacct -j <id> -o JobID,MaxRSS,Elapsed,State       # what a past run of this actually used
```

- `Resources` or a long `Priority` wait with nothing idle ⇒ **cancel and resubmit at a fraction of
  the memory and walltime.** A 16 G / 2 h job backfills into gaps a 256 G / 24 h job cannot.
- Drop `-p lesliec,cpu` to just `cpu` if the four `lesliec` nodes are full — `cpu` has 239 nodes.
- For a first run on unfamiliar input, submit the **smallest input** with a small request, read
  `MaxRSS` off it, then size the rest from measurement.
- Slurm kills a job that exceeds its `--mem` (`OUT_OF_MEMORY`), so under-asking is cheap to detect
  and costs one resubmit; over-asking costs queue time silently.

- **⚠ Run every analysis as a Slurm batch job — `scripts/submit.sh <script.py> [args]`.**
  Anything long-running in the VS Code tunnel takes the tunnel *and* the Claude Code session
  down with it when it dies, losing both the computation and the transcript. This happened on
  2026-08-31 during the §D.4b step-4 run. Defaults: `-A lesliec -p lesliec,cpu -c 4 --mem 128G
  -t 12:00:00`, logs to `logs/`; override with `--mem/--time/--cpus`.
- Do not run long sessions on a login node.
- Data stays on the cluster. Never copy patient-derived or controlled-access data into notes,
  commit messages, figures, or anything that leaves the cluster.
- Paper PDFs live in `refs/` and are gitignored — do not commit publisher PDFs.
- **Derived per-node/per-cell tables are gitignored too** (`analyses/*/results/*.tsv.gz`): they
  carry clone barcodes from unpublished collaborator data. Only aggregate JSON summaries, figures,
  code and prose are committed. Reproduce the tables by rerunning `src/` on the cluster.
