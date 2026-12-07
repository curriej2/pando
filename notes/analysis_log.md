# Analysis log

Running record of analyses. One section per analysis, newest last.
Cross-reference the protocol section in `sciphy_notes.md` and the directory
under `analyses/`.

---


## 2026-08-28 — `2026-08_park-compatibility`, Step 0

Park data arrived (Justin's copy via Jihye Park), flattened out of a doubled path into
`data/cancer_metastasis/`. Six CSVs, 627 MB.

Ran §D.4b "Step 0, which precedes both" on all five edit tables
(`analyses/2026-08_park-compatibility/src/01_symbol_composition.py`).

**Structure confirms the design recorded in §1629:** 166 tapes × 6 sites = 996 columns, byte-identical
tape-barcode set across all five tables, 99,451 cells (Initial 37,810 · Mouse1 12,232 ·
Mouse2 6,899 · Mouse3 2,904 · Subclone 39,606).

**⚠⚠ Main result — $q=\sum_i \xi_i^2\approx0.0170$, not the $\approx0.004$ assumed throughout.**
Stable at 0.0169–0.0174 across all five independently sequenced tables. The old figure assumed a
flat distribution over $M=256$; only 167–244 symbols are observed and the distribution is skewed,
so the **effective alphabet is ~58**. This inverts the standing comparison to Mulberry — Park is
marginally worse than their $q=1/64$ "high diversity" regime, not better, and not "near
homoplasy-free". Correction inserted at §D.4b and flagged at §1681.

⇒ **The §D.4b homoplasy null must be recomputed at $q=0.0170$ before the predicted-vs-measured gap
is interpreted.** The residual framing survives; only the subtracted number changes.

Two handling decisions carried forward: missingness is 43–62% (encoded `None`), and ~2.3% of
observed entries are malformed non-NNNNGGA strings (1,939 distinct, largest class 6-mers) that are
neither edits nor missing — must not be silently coerced to `None`.

**Next:** recompute the null at the measured $q$; join `clonalbc_percell_hamming1_corrected.csv`
to work per clone (§D.4b step 1); then the compatibility check proper.

## 2026-08-28 (cont.) — $m$ estimation, first pass

Built the project env at `/data1/choij10/justin/envs/pando` (system `miniforge3` module, not
normantm). Extracted full $\xi$ vectors; $q$ reproduces Step 0 exactly.

**Identifiability of $m$.** $\mathbb{E}[s\mid m]=\sum_i(1-(1-\xi_i)^m)$ and its variance derived and
**verified against Monte Carlo** (agree to 3–4 s.f.). Inverting the ±1 sd band: $m$ recoverable to
better than 2× up to $m\approx1{,}199$, no upper bound above $m\approx5{,}997$.

**⚑⚑ The real alphabet is ~100 symbols, not the design's 256.** 100 symbols carry 99.95% of edits;
the other ~97 carry <0.05% and are artifacts. They nearly broke the estimator: being rare they keep
$s$ climbing, making the inversion *look* conditioned out to $m\sim10^6$ when it is not. $q$ is
untouched by them — again the robust statistic.

**⚑⚑ Main result — homoplasy is rare and concentrated.** Over 1,567,321 prefix nodes, 95.8% sit
below $m^\ast=10.8$; mean recurrences rise from 0.01 (clade 3) to 50.5 (clade >500); and the
**top 1% of nodes carry 73% of all homoplasy**. By §D.4b's step-5 rule that is the favourable
world — concentrated conflict is deletable. The metastasis mice are near homoplasy-free at their
actual clade sizes; the subclone arm (median clade 933 at level 0) carries almost all of it.

⇒ This substantially *improves* the outlook for the perfect-phylogeny route relative to the two
corrections earlier today. The $q$ correction and the one-collision mechanism both raised the
homoplasy prediction, but Park's clades are small enough that the birthday threshold is rarely
reached.

**⚠ Two data facts to resolve.** `ClonalBC` has 3,294 barcodes, median 7 cells, max 27,537 — not
the "~75 clones × ~74 cells" of §1629. And clone-barcode dropout is 45% in Mouse1 vs 1.7% in
Subclone.

**Next:** the set-dependent (Poissonised MLE) estimator — $s$ is not sufficient for $m$; then
character-set construction and the compatibility check proper.

## 2026-08-28 (cont.) — second pass: the Poissonised MLE

$s$ is not sufficient for $m$: the exact likelihood $P(A\mid m)=\sum_{B\subseteq A}(-1)^{s-|B|}W_B^m$
depends on the *mass* of the observed set, not just its size, but has $2^s$ terms. Poissonising the
draw count makes the per-symbol counts independent and the likelihood exact and factorised:
$\log L(m)=\sum_{i\in A}\log(1-e^{-m\xi_i})-m(1-W_A)$, strictly concave, unique root, and it returns
$\hat m=\infty$ exactly when $A$ is the whole alphabet. Derivation documented in full in the header
of `src/08_poisson_mle.py`.

**Validated against the true fixed-$m$ model.** Both estimators near-unbiased (Poissonisation costs
≤1.6%); the MLE's gain is variance — IQR 26.4% vs 35.0% at $m=500$, 17.6% vs 21.0% at $m=200$, and
no gain below $m\approx10$. Exactly the predicted regime split.

**On the data:** the two agree to <1% for $s\le25$ (99.5% of nodes) and diverge to a ratio of 0.799
at $s\ge81$ (411 nodes), where $\hat m\sim1/(1-W_A)$ makes the observed mass decisive.

**⚠ Correction to a check I nearly reported.** The first model check compared observed $W_A$ to
$\mathbb{E}[W_A\mid m]$ and appeared to show misspecification at large $s$. It was confounded: the
data are selected on $s$, and at fixed $m$ a large $s$ arises by hitting unusually many rare symbols,
depressing $W_A$. With the null conditioned on the realised $s$ by simulation, observed $W_A$ sits
inside the 90% band at every $s$ — **no misspecification detected.**

**Conclusions unchanged:** 96.0% of nodes below $m^\ast$ (was 95.8%), top 1% of nodes hold 65% of
homoplasy (was 73%), total recurrences 574,959 (was 629,428). MLE numbers are the ones to use.

## 2026-08-31 — clone structure resolved; junk values promoted to symbols

**§D.4c — the "~75 clones × ~74 cells" was a misreading.** Read the paper. It is Metient's
*migration* subset: Mouse 1 only, clones with ≥10 cells present in ≥2 organs (93 → 76 → 75 after
their collision screen, 5,551 cells). Tree reconstruction has no such threshold. We reproduce their
93 and 76 exactly, so our ClonalBC handling *is* their pipeline. Also recovered from the methods:
their cell filter (≥100 recovered tapes for Initial/Subclone, ≥20 for the mice) is **not** applied in
the delivered tables; applying it drops 2.1% of cells.

**Character sets built** (`src/10_build_characters.py`) with an explicit determination mask $D$
alongside each clade $S$ — $D$ is what stops dropout on one tape being read as absence on that tape.
Trailing `None` inside a *recovered* tape is a determined absence, not missing data, which is why the
determined fraction only falls 0.758 → 0.725 from $L=1$ to $L=6$ despite 24% tape absence.

**⚠⚠ CORRECTION — junk values are heritable characters.** The earlier decision to truncate prefixes
at any non-NNNNGGA value was wrong, and the reasoning ("`CACGGA` occurs 47,287 times, it would
manufacture false clades") assumed its own conclusion. Two tests, no tree needed: preceding-prefix
concordance and clone restriction against a per-table calibrated null. Junk is **more**
clone-restricted than real symbols on both Mouse1 (+0.444 vs +0.222) and Subclone (+0.436 vs +0.295),
and the library-artifact confound is excluded by the clone/sample ratio. Mechanistically expected —
pegRNA scaffold read-through physically writes scaffold sequence into the tape, irreversibly.

⇒ **Alphabet rule is now frequency alone: ≥1,000 occurrences in the table, no sequence-pattern
requirement.** Pipeline rerun. $q$ 0.0172 → 0.0166, alphabet 94–106 → 97–129, characters +4.1%,
$m$ recoverable to 2× out to 2,757 (was 1,199). **Concentration unchanged: top 1% of nodes hold
64.9% of homoplasy (was 65.0%).**

**Next:** step 4, the compatibility test itself. 19.9 B cross-tape pairs total, but 8 clones hold 95%
of them — brute-force the other 2,518 clones, tape-pair contingency for the rest.

## 2026-08-31 (cont.) — step 4 begun; session crashed mid-run

**Ran and kept:** compatibility check on **Mouse3, all 91 clones** (`results/compatibility_Mouse3.json`).
Missing-as-absent 63.56%, missing-excluded **94.66%**, **spread +31.09 points** — the last row of
§D.4b's decision rule, i.e. **dropout is the binding constraint (row A6)**. Spread widens with clone
size (+12 at 3–4 cells → +42 at 11–20).

**Two engines, both verified.** `13_compatibility.py` cross-tabs label vectors, checked against
explicit brute-force set operations on real clones under both conventions. `14_compat_sparse.py`
recasts it as two sparse products ($MM^\top$, $MN^\top$), agrees exactly, runs 5× faster and reaches
clones 13 could not.

**Lost to the crash:** the conflict-graph degree distribution — computed and printed, never
persisted. It indicated conflict is *not* concentrated (~58% of characters conflicting, top 10%
holding ~46% of edges), which is the opposite of the homoplasy result and would put us in §D.4b's
"spread thin" world. Script 14 now writes `conflict_degrees_{table}.npz`; **Mouse3 needs a rerun to
recover this.**

**Never ran:** Mouse2, Mouse1, Initial, Subclone.

⚠ **Process change:** the run was executing in the VS Code tunnel and took the tunnel and the session
down with it. All analyses now go through `scripts/submit.sh` as Slurm batch jobs. Recorded in
CLAUDE.md.

## 2026-08-31 (cont.) — step 4 run; the C route turns out to be invalid

**Engine.** `13_compatibility.py` (cross-tab, verified against brute force on real clones) and
`14_compat_sparse.py` (two sparse products, verified against 13). Script 14's first version built the
determination matrix as characters × cells, making $MN^\top$ near-dense ($C\times C$); Mouse1 and
Mouse2 both died `OUT_OF_MEMORY` at 128 G. Fixed by exploiting the fact — already used for storage —
that **$D$ depends only on (tape, level)**, so at most 166×6 = 996 distinct masks exist per clone.
Mouse3 retest: identical results at 16 G instead of 64 G.

**Mouse3, all 91 clones:** missing-as-absent **63.56%**, missing-excluded **94.66%**, spread
**+31.09 points**. Conflict graph **not** concentrated (58% of characters conflict; top 10% hold
45.9% of edges) — unlike homoplasy, whose top 1% held 65%. ⇒ most observed conflict is *not*
homoplasy; it is dropout.

**⚠⚠ Main methodological finding — see §D.4d.** Computing $C$ from the missing-excluded conflict-free
characters gave $C/(n-1)=2.107$, impossible. Missing-excluded compatibility is **pair-specific**
(laminar on $D_1\cap D_2$, which differs per pair) and does not compose into the single laminar family
a tree needs. Verified on real pairs. ⇒ $C$ must be computed against the missing-as-absent graph;
**94.66% is latent agreement, 63.56% is what a skeleton can be built from.**

**Process.** Everything now runs through `scripts/submit.sh` as Slurm jobs after the previous session
crashed the tunnel mid-run. Two sizing lessons recorded in CLAUDE.md: a mid-run `MaxRSS` is worthless
when a job processes work in ascending size order (it measures the cheapest units), and the analytic
$MM^\top$ bound missed the real driver entirely.

**Next session:** save both conventions' degrees, recompute $C$ on missing-as-absent, finish Mouse1 /
Mouse2 / Initial, and decide whether the well-determined-subset variant (§D.4d) is worth trying.

## 2026-09-01 — compatibility finished on two tables; strategic pivot; figure programme begun

**Compatibility measured.** Mouse3 (91 clones): as-absent **63.56%**, excluded **94.66%**, spread
**+31.09 pts**. Initial (1,780 clones): **80.60%** / **91.91%**, spread **+11.31 pts**. Initial's
clones are tiny (median 6), which is why its spread is smaller — the spread-scales-with-clone-size
relationship holds across tables, not just within Mouse3. Mouse1/Mouse2 never completed (5 OOMs at
128/96/48/32 G, each on its single largest clone).

**$C$ measured** on Mouse3 against the missing-as-absent graph (the only constructible one, §D.4d):
$C_{\rm greedy}=1{,}003/1{,}765 = 0.568$ via conflict graph + min-degree greedy, $783$ via near-linear
insertion with 500 restarts, $689$ without restarts.

**Near-linear skeleton built** (`17_skeleton_linear.py`): deduplicate clades, then insert
largest-first maintaining `owner[cell]`, where the whole test is "all cells of $S$ share one owner".
**0.1 s and 153 MB against script 14's 9 min and 24 GB** — the cost we fought all session was an
artifact of computing the full pairwise matrix, which a skeleton never needs.

**Ground-truth test passed, and inverted a conclusion.** Pooled subclone colonies, skeleton built
blind to barcodes. After implementing Park's collision screen (3.77% of cells pruned), median clade
purity **1.000**. The large apparent false clades were *correct*: `ClonalBC` over-splits colonies,
and collapsing the four high-similarity group pairs gives **exactly 8 colonies — the paper's number**.
Group-consensus similarity is bimodal (off-diagonal 0.048 vs 2.18–2.54).

**⚑⚑ STRATEGIC PIVOT.** The skeleton is a step sideways. (i) Its output is arbitrary — 45% spread
across three reasonable heuristics on identical data. (ii) Only **9 of 2,547 clones exceed 1,000
cells**, 7 of them in Subclone, so 382 of 384 mouse clones are already within likelihood range;
median clone size is 4. (iii) It is a hard combinatorial device on soft data, and Felsenstein pruning
handles dropout natively — a cell's ~120 observed tapes place it while the missing tape marginalises.
⇒ **The diagnostics are the deliverable**; the skeleton's residual role is soft decomposition for the
~9 large clones.

**Figure programme begun** (PI presentations, motivating the likelihood route). Fig 1 (recorder/$q$)
and Fig 2 (homoplasy, `simple` + `mle` versions) done. Fig 3 needs redesign — its panel b argues
against a strawman and is unreadable. **Figs 4–6 all depend on one simulator that does not exist
yet**, and the homoplasy null it would provide is still the single biggest gap in the argument.

**Next:** redesign Fig 3 around dropout's magnitude and structure; then build the simulator
(birth–death tree, measured $\lambda$/$\xi$, $N=6$, $k=166$, **dropout as a switchable layer** so
homoplasy-only / dropout-only / both can be separated) for Fig 4.

## 2026-09-01 (cont.) — Fig 3 rebuilt around dropout structure

Fig 3 redesigned from "how we handle `None`" to a measurement of the assay. Panel a (the old
decomposition) dropped at Justin's call — nobody disputes that trailing `None` is biology.
`src/23` caches the (cell × tape) recovery/depth matrices once; 24–31 read the cache.

**a — dropout is not a coin flip.** $R_c\sim\mathrm{Bin}(166,p)$ gives sd 6.30 tapes; observed 29.9.
**VIF 22.6**, $\rho_{\rm cell}=0.131$. $R_c$ is **bimodal**: a mode near 120 plus a shelf from the
QC cut at 20 up to ~100 holding 38% of Mouse1 cells.

**b — the tape axis is bigger, and knowable.** Per-tape rates span 0.006–0.962, sd 0.244 against a
null sd of 0.0044 (55×). **$\rho_{\rm tape}=0.250 > \rho_{\rm cell}=0.131$.** ⚠ The VIFs (3,052 vs
22.6) are *not* comparable — $\mathrm{VIF}=1+(m-1)\rho$ and $m$ is 166 vs 12,232. Counting noise is
0.033% of the between-tape variance, so the spread is real analytically; replicate libraries agree
at $r=0.9968$ (confirmatory, so not plotted).

**⚑ $\rho$ verified three ways** (`src/29`): variance identity 0.13084/0.24948, brute-force Pearson
over 3 M sampled entry pairs 0.13064/0.24727, ANOVA between/total 0.130/0.249. Spearman ≡ Pearson
exactly (ranking a 0/1 variable is affine). $P(\text{miss}\mid\text{miss})$ measured 0.4729/0.5445
against $(1-p)+\rho p$ = 0.4733/0.5452.

**c — the shelf is a QC choice.** Cut all five arms at ≥100 and $\rho_{\rm cell}$ collapses to
0.012–0.024 everywhere, mice most homogeneous. Batch ruled out first: $\rho_{\rm sample}=0.022$
pooled over 12 harvest samples, a seventh of $\rho_{\rm cell}$.

**d/e — informative on the tape axis only.** Per tape $\rho=+0.34$ (+0.28 controlled), decile means
2.92 → 4.95 sites. Per cell $\rho=+0.05$, 4.88 → 4.98 — flat. **⚑ The tape coupling is a threshold,
not a gradient:** 25 tapes below $\hat\beta_t=0.3$ average 3.58 sites, the other 141 average 4.86
with $\rho=+0.12$ among them ⇒ **the informative part of dropout sits in a removable 15%.**

⚑ Also measured: $P(\text{no ClonalBC}\mid R_c)$ falls 64%→17% in Mouse1 and is flat in Pre-TX, so
the shelf and barcode loss are one phenomenon — the analysis population is selected on capture twice.

**Palette.** Five arms now coloured from the `dataviz` reference palette, slots 1,3,4,5,7; orange
reserved for the null. The shipped JS validator cannot run (cluster node v10.24), so it was ported
to Python with identical thresholds and CVD matrices.

**Next:** assemble a–e into the 2×3 grid; decide whether the A9 lineage test (do related cells lose
the same tapes?) is a sixth panel or its own figure with the simulator's null.

**Session close.** Fig 3 delivered as **five standalone panels (a–e)**, not a composed grid —
Justin's call, recorded in the analysis `CLAUDE.md` so no assembly script gets built later.
`22_fig3_dropout.py` is kept as the record of the superseded design. **Next session: plan the A9
lineage figure before building it.**

## 2026-09-02 — row A9 measured: tape loss is heritable, and heritable below the clone

**The question** (Mulberry & Stadler's stated reason for punting on dropout, §1c.2): are DNA tapes
"simultaneously lost for groups of related cells"? Unmeasured in the literature.

**Statistic.** $r_{cf}=Y_{cf}-\hat p_{cf}$ with $\hat p=\sigma(\alpha_c+\beta_z)$ — the *surprise*,
so a clone of uniformly poor cells leaves no residual and only **tape-specific** structure survives.
Intraclass correlation of those residuals within a group, computed without enumerating pairs via
$\sum_{c\neq c'}r_cr_{c'}=(\sum r)^2-\sum r^2$: $O(nk)$ for all 166 tapes, at clone and sample level
so between-clone comes free. **T0 is a calibration curve**, not a number — the same statistic on
"tape reached site $L$", whose marginals overlap the missingness marginals.

**T1, clone level** (excess over a within-sample permutation null): Subclone **+0.263**, Mouse1
**+0.166**, Mouse3 **+0.163**, Initial **+0.161**, Mouse2 +0.009 — **heritable in every arm**, at
30–130% of a marginal-matched heritable character. ⚠ Mouse2's small value is a *power artefact*: one
clone holds 3,387 of its 5,382 cells, so the permuted group is nearly the real clone.

**T2, below the clone** — subclades defined by the depth-$d$ prefix of an anchor tape, missingness
measured on all *other* tapes. The within-clone null is **analytic** ($m(m-1)/n(n-1)$ times the
clone's own pair sum) and was **verified against explicit permutations: mean ratio 1.0000**.
⚑⚑ **Monotone rising in 5/5 arms** (Initial +0.063→+0.155, Mouse3 +0.019→+0.059, Mouse1
+0.007→+0.020, Subclone-screened +0.007→+0.012, Mouse2 +0.0004→+0.0038). A flat batch effect predicts
zero at every depth. ⇒ closer relatives agree more about which tapes they lost.

⚑ **The depth test bounded the Subclone colony≡well confound** rather than arguing about it: Subclone
has the largest clone-level signal but the flattest gradient (sub-clone structure ~5% of its
clone-level number), while Initial's sub-clone excess nearly equals its clone-level one.

⚑ **Unexpected, and recorded:** the collision screen barely moves the clone-level test but **halves**
the subclade one. A misassigned cell carries a foreign prefix *and* foreign dropout, so it
*manufactures* subclade agreement instead of diluting it — the screen matters more for the fine test,
and in the opposite direction.

**T3, capture quality itself** ($\rho_{\rm clone}$ on $R_c$, the birth–death sampling question):
Initial **+0.153**, Mouse1 **+0.090**, Subclone +0.038, Mouse3 +0.032, Mouse2 +0.004, against
between-clone values ≤+0.021. Related cells share overall capture. ⚠ Not yet callable as biological
— needs a control for co-encapsulation / sub-lane structure.

**⚠ Two corrections to earlier claims in this project.**
1. Last session I said this figure's honest null is the simulator. **Wrong** — permutation nulls are
   sufficient for detection; the simulator is only needed to quantify the *consequence*. That
   unblocked the whole analysis.
2. $\rho_{\rm between}$ is contaminated as a comparator: with no per-sample term in the fit, the
   sample-level mean residual is not zero and gets squared over group sums of thousands of cells.
   The permutation null carries the same offset and is the sound contrast.

**⇒ Modelling consequence.** Heritability *below* the clone is what makes this a Dollo character on
the tree rather than a per-clone nuisance, and the remedy is a per-tape irreversible loss process —
**one absorbing state in the pruning recursion, a constant factor**. On this evidence **A9 does not
force SBI**, contrary to the §1c.3 table; only the uniform-sampling half (clustered *cell* loss) does.

**Housekeeping.** A `--verify` run submitted with `--depths 2` overwrote the full Mouse2 depth JSON;
re-run, numbers never lost. **Next: dig further, then plan the Fig 4 panels.**

## 2026-09-03 — Dollo vs propensity, and a null that had to be replaced

The depth gradient established that dropout concordance follows the topology, but **two mechanisms
predict a gradient**: a single irreversible loss (⇒ one absorbing state per tape, cheap) or a
heritable per-lineage *rate* at that locus (⇒ a latent field over the tree, a real SBI case).
`src/36_dollo_test.py` discriminates them from the distribution of $a$ = fraction of a subclade
missing a tape, restricted to subclades whose **own clone still carries it**.

**⚠⚠ Correction made mid-analysis.** The first pass compared $a$ to Bernoulli draws from
$\sigma(\alpha_c+\beta_z)$ and produced enormous enrichments (thousands-fold). That null assumes the
additive-logit fit is right; **any** cell×tape interaction makes $a$ U-shaped against it, and the
enrichment at $a\approx0$ was itself evidence the fit is too smooth. Replaced with a **within-clone
permutation of whole cell rows** — preserves each cell's full profile and each tape's marginal,
destroys only cell↔subclade alignment. The permutation null runs ~1.7× the Bernoulli one, so much of
the first-pass signal was cell×tape structure, not lineage.

**Against the honest null.** Complete absence below the clone: **1.4–12×** in Mouse1/2/3 and
Pre-TX (4–25× on tapes recovered in ≥50% of cells), but **0.9–2.2× in Subclone**, at or below the
null at shallow depths — consistent with its clone-level signal being largely colony-≡-well batch.

**⚑⚑ The shape is the evidence, 5/5 arms.** Mass moves *out of* "nearly all missing" and *into*
"exactly all missing": $[0.85,0.90)$ 0.70–0.91×, $[0.90,0.95)$ 0.76–1.00×, $[0.95,1]$ **1.34–1.50×**,
middle 0.92–1.01×. A graded propensity fills the near-complete bins; a discrete irreversible loss
empties them into the complete bin. And the sharper the criterion the larger the excess ($a=1$
exactly gives 2–4× where $a\ge0.95$ gives 1.3–1.5×) — a discrete state, not a rate.

⇒ **Dropout is a mixture**: a technical component described by $\alpha_c\beta_z$, plus a heritable
discrete loss. Cheap remedy confirmed — a per-tape irreversible loss process, one absorbing state.
Effect sizes are modest over the honest null, so it should be modelled, not treated as dominant.

⚠ **Open, and it bears on Fig 3b:** if part of per-tape missingness is heritable locus loss rather
than per-observation failure, $\beta_z$ is not a purely technical constant. Cross-library $r=0.997$
does not settle it — all arms descend from one engineered line, so an ancestral loss is shared by
construction.

**Also this session:** the three-centring decomposition for Mouse1/Mouse3/Pre-TX, generated last
session and never read, shows $\rho_{\rm within}$ *rising* when per-cell capture is removed
(0.134→0.168, 0.140→0.185, 0.150→0.161) — the heritable signal is partly masked by capture, not
produced by it, even in Pre-TX where capture is strongly clone-clustered.

## 2026-09-02 (cont.) — per-tape nulls, and the pooled estimator turns out to be the problem

**Per-tape permutation nulls** (`src/37`, B = 5,000 / 2,000). Each tape gets its own null
distribution, z-score and permutation p-value, with BH-FDR and `depth>=6` as a known-heritable
control. ✅ **Null calibration passes cleanly**: zero significantly-*negative* tapes across five arms
and two feature families — ten chances for a bad null to manufacture anti-concordance, none taken.

⚠⚠ **But significance saturates and must not be the headline.** 77–100% of tapes significant, median
$z$ from +8 to +422, because $\rho$ pools over millions of within-clone pairs. The p-value answers
"is there *any* detectable excess", not "is it large". The per-tape null is also right-skewed
(median skew +0.14 to +1.58), so $z$ is an **ordering statistic only**. **Effect size is the
quantity.**

**⚑⚑ What the per-tape nulls did buy.** Dropout heritability is **2–2.5× more concentrated across
tapes than edit-depth heritability measured identically** (top decile 43–58% vs 16–24%, in 3 of 5
arms). Edit depth accumulates along lineages on every tape alike; dropout heritability piles into a
minority of loci — what discrete losses at particular integration sites predict and a diffuse
technical effect does not. Also links to Fig 3: Spearman(recovery, per-tape excess) is negative in
every arm (−0.11 to −0.70) — poorly recovered tapes are the heritably lost ones.

**⚑⚑ The pooled $\hat\rho$ was hiding the signal** (`src/38`, prompted by Justin asking what summing
over clones does). $\hat\rho$ is a ratio of sums, so clones enter weighted by $n_C(n_C-1)$: the
largest clone holds **98.9% of Mouse2's weight**, 84.0% of Mouse1's, 1.6% of Pre-TX's.

| arm | pooled | drop largest | **equal weight per clone** | clones ≥5 cells, % positive |
|---|---|---|---|---|
| Mouse2 | +0.009 | +0.326 | **+0.246** | 78, 99% |
| Mouse1 | +0.166 | +0.226 | **+0.222** | 137, 100% |
| Mouse3 | +0.163 | +0.148 | **+0.237** | 67, 100% |
| Pre-TX | +0.161 | +0.163 | **+0.214** | 1,685, 100% |
| Subclone | +0.263 | +0.342 | **+0.353** | 13, 100% |

⇒ **Mouse2 was never a weak arm** — its dominant clone has near-zero excess and swamped the pooled
estimate. Equal-weighted the five arms collapse to **+0.21 to +0.35**. The replication claim becomes
**~1,980 individual clones, essentially all positive**, not "5/5 arms". ⇒ **Use equal-clone weighting
from here on.**

**Panels a and b built** (`src/39`): `fig4a_heritable.png` (excess vs marginal frequency against the
`depth≥L` control curve the $\sigma^2\le p(1-p)$ bound makes necessary; missingness at 31–126% of the
matched control) and `fig4b_perclone.png` (per-clone distributions, each arm's largest clone ringed —
Mouse2's 3,387-cell clone sits *on the null line* while its 77 smaller clones sit above it).

**⭐ Direction for next session (Justin's call).** Panels **c and d may carry the figure alone**. The
effect as hypothesised is a *tree* property, not a clonal one, so the most visible and defensible
demonstration is that **it appears WITHIN large clones** — at subclade resolution inside a single
clone, where a clone-level effect cannot reach. The decisive case is already identified: Mouse2's
3,387-cell clone shows near-zero *clone-level* excess yet holds 98.9% of the arm's weight; if the
structure is real it should be there internally. Same for Subclone's 10,996-cell clone. Dissect
these next.

## 2026-09-03 — the event catalogue, and the mechanism verified from the paper

**✅ Construct and readout checked** (`refs/metastasis_lineage_recording.pdf`, Methods p39–42).
Park's recorder is one cassette, `PB-U6-pegRNA-NNNNGGA-EF1a-mRFP-TAPE-TargetBC` — **pegRNA and tape
co-integrated**, as in the other lineage configurations — and the tape is read from **cDNA** (10x 3′
v4, *"TAPE cDNA co-amplified"*). ⇒ **a tape is recovered only if its integration is transcribed**, so
silencing removes the tape from the readout *and* the co-integrated pegRNA's symbol from the writing
pool, both heritably. The mouse paper already blames low per-tape recovery on *"epigenetic silencing
of a subset of circTAPE-encoding integrations"*; what is new is that it is lineage-resolved.
⇒ **Re-explains Fig 3b** ($\beta_z$ is the integration's expression level, not primer efficiency) and
**Fig 3d** (one chromatin state suppressing transcription and editing at the same locus).

**The statistic** (`src/40`): a log-likelihood ratio for a Dollo loss on a clade's stem,
$\Lambda=\sum_{\rm miss}\log\frac{1-\varepsilon}{\tilde p}+\sum_{\rm pres}\log\frac{\varepsilon}{1-\tilde p}$.
Capture-independence is built in (a good cell missing a reliable tape earns +2.98 nats, a bad cell
+0.09) and all-or-none is enforced (a present cell costs up to −4.55, and *more* for a good cell).

**⚠⚠ The first version was useless and the fix is instructive.** Without a per-(clone,tape) margin, a
**clone-wide** loss made every subset of that clone look spectacular in real and permuted data alike;
the FDR sat at **64–73% at every threshold**. Adding $\gamma_{C,z}$ fitted to the clone's own margin
— which fixes *how many* cells lack the tape but not *which* — dropped the FDR to **≈0%**.

**Results, 5/5 arms at FDR ≈ 0:** 73–8,220 events per arm, **inside missing rate 1.00 everywhere**
against 0.11–0.41 expected, and **event cells never worse captured** ($R_c$ 113–131 vs 114–131).

**⚑⚑ Detection power is the whole story.** Stratified by clone size (`src/41`): **zero events in any
clone under 20 cells, in any arm** — $\gamma$ is fitted from that clone's cells and absorbs
everything. Share of a band's missing entries inside a called event climbs monotonically to
**6.5–19% in clones ≥200 cells**. Pooled percentages were dilution artefacts.

**Clone-wide layer** (`src/42`): **7.1–32.9% of all missing entries**, 155–4,763 (clone,tape) losses
per arm, inside rate 0.94–1.00 vs 0.17–0.34 expected. ⚑ Founder-39 was monoclonal and mRFP-sorted, so
all 166 integrations were active at cloning; ClonalBC came day −11 and the bottleneck day 3 ⇒
**clone-wide = silencing before the bottleneck, sub-clone = after. One mechanism, two epochs.**

**Soft variant** (`src/43`), fitting the clade's own rate $\hat\pi=k/m$ instead of pinning it at
$1-\varepsilon$: $\hat\pi$ median **0.989–1.000** against 0.26–0.51 expected, **~half exceed 0.99**,
and genuinely partial events ($\hat\pi<0.90$) are **8–32%**. ⇒ the hard test is strict but not badly
so; an absorbing state covers most of it, with a real minority wanting a lineage-varying rate.

**⚠ Three corrections recorded.** (1) "Fraction of missingness explained" is retired — $\gamma$
matches clone×tape totals, so excess inside an event is balanced by deficit elsewhere; the quantity
measures *concentration*, not an additive share, and the layers never partition a total. (2) Wilks
does not apply to $\Lambda_{\rm soft}$: $H_0$ is non-nested in $H_1^{\rm soft}$, so permutation is
the only calibration. (3) "Fitting $\varepsilon$" was wrong — any estimate from called events is
selected on having few present cells; a **sensitivity sweep** is honest, and shows $\varepsilon$ is
not load-bearing (10× range moves the hard/soft overlap by <7 points).

**Next:** Pre-TX and Subclone soft runs still in flight; then panels c (one worked example inside a
large clone) and d (the catalogue).

**Soft variant, final two arms.** Pre-TX 67,628 events, $\hat\pi$ median 1.000 (expected 0.254),
67.3% ≥0.99, 13.8% partial. **Subclone 516,549 events, $\hat\pi$ median 0.857, only 26.4% ≥0.99 and
57.2% partial** — inverting the other four arms.

⚠ **Subclone's inversion is most likely clade resolution, not biology.** $\hat\pi<0.90$ pools genuine
graded silencing with **a complete loss on a smaller clade than the one tested**; prefix clades stop
at depth 4, and Subclone's clones run 200–11,000 cells, so they are coarse relative to the true tree
(and its expected rate, 0.115, is the lowest of any arm). ⇒ **8–32% is an upper bound on genuine
partial silencing in the mice.**

⭐ **Cheap decisive test, not run:** rebuild the prefix cache at `MAX_D = 6` (tapes have six sites)
and re-run. If partial events resolve into complete events at depth 5–6, the graded component is an
artefact; if they persist at maximum resolution it is real — absorbing state vs lineage-varying rate,
decided event by event.

## 2026-09-03 (cont.) — the MAX_D = 6 test: partly artefact, partly real

Rebuilt prefix codes to the full six sites (`src/44`, new filename, alignment with the depth-4 cache
asserted) and reran the soft catalogue at depths 1–6 (`src/43 --maxd 6`), stratifying $\hat\pi$ by
clade depth. If "partial" events are complete losses scored on too-coarse clades, $\hat\pi$ must rise
with depth.

**It does, and not all the way.** Median $\hat\pi$ reaches **1.000 at depth 6 in all three mice**, and
the partial fraction falls: Mouse3 **12.7% → 5.3%**, Mouse2 37.5% → 26.0%, Mouse1 22.9% → 19.8%.

⇒ **Clade resolution explains much of the partial fraction but not all.** Mouse3 is essentially all
artefact; Mouse1/Mouse2 keep ~20–26% partial at **maximum recorder resolution**, so a genuine graded
component survives. ⇒ absorbing state for the majority, lineage-varying rate for a bounded minority.

⚠ Determination cost: (cell,tape) pairs determined fall 76–78% at depth 1 to 21–24% at depth 6
(Pre-TX 3.9%), so deep clades are scarcer and smaller — the trend is read within that.

**Still in flight at time of writing:** Pre-TX and Subclone `--maxd 6`
(`logs/43_soft_events_{Initial,Subclone}-1135651[89].out` → `results/soft_events_{arm}_d6.json`).
**Subclone is the decisive one** — its depth-4 partial fraction was 57.2%, and if that collapses at
depth 6 the inversion was clade resolution throughout.

**Sizing note:** the depth-4 soft runs took 35 s – 11 min against 6–16 h requests. Right-sized the
depth-6 reruns to 2 h.

⚠ **Process note.** Two commits this session lost their `notes/` and root-`CLAUDE.md` edits because
the shell was left in `analyses/2026-08_park-compatibility/` — a bare `notes/analysis_log.md` does
not exist there, and a bare `CLAUDE.md` resolves to the *analysis* file, so a `str.replace` keyed on
root-file text silently no-opped. **`cd` to the repo root before touching notes, and assert on every
replacement.**

**⚠⚠ MAX_D=6, final two arms — and they correct the reading above.** Pre-TX 15.1%→6.8% partial;
Subclone **85.2%→37.7%**, median $\hat\pi$ 0.507→0.947. The residual partial fraction at depth 6 is
**monotone in maximum clone size**: Mouse3 (210 cells) 5.3%, Pre-TX (127) 6.8%, Mouse1 (1,607) 19.8%,
Mouse2 (3,387) 26.0%, Subclone (10,996) 37.7%.

⇒ That is the recorder running out of resolution before the tree does — six sites resolve at most six
levels, which suffices only for small clones. Subclone is still steeply falling at the limit, with
clades a median of 12 cells inside clones of up to 10,996. **So the earlier "~20–26% genuine graded
residue" was wrong; extrapolating to arms where six levels suffice puts it at ~5–7%.**
⇒ **A per-tape absorbing state is the right and largely sufficient extension**; the
lineage-varying-rate case is weaker than the depth-4 numbers implied. Inference from a cross-arm
trend, not a direct measurement — a simulator with known ground truth would settle it.

**⚠⚠ Correction, and the calibration that forced it** (`src/45`). I claimed the soft statistic's
fitted-parameter advantage is "$\approx0.5$ nats, by Wilks". Both parts wrong. Wilks does not apply
($H_0$, per-cell $\tilde p_c$, is not nested in $H_1$, one shared $\pi$), and measuring
$\Lambda_{\rm soft}$ on **all 5,541,360 candidate (clade,tape) pairs** of Mouse3 with no threshold
gives a **null mean of −1.74**, not +0.5: the fitted-constant model is typically *worse*, because one
degree of freedom does not buy back the per-cell structure it discards. ⇒ **a positive
$\Lambda_{\rm soft}$ must overcome a deficit first; it is not a fitting artefact.** Enrichment over
the null: 1.8× at 2 nats, 5.6× at 10, 8.8× at 16, and 3,705 observed vs **0** null at 25.
A +1 sd fluctuation in a 20-cell clade buys 0.45 nats; the 10-nat threshold needs +4.6 sd.

**Next task specified: B = 1,000 permutations for proper p and q values.** Full spec — including the
correct statement of the permutation, measured per-scan costs, and the parallelisation design — is in
`analyses/2026-08_park-compatibility/CLAUDE.md` under "NEXT TASK".
*(Pointer updated 2026-09-03: that heading is now "B = 1,000 permutations → proper p and q values —
LAUNCHED 2026-09-03". The spec itself was followed; the one departure is the monotonisation
direction — see session 4 below.)*

⚠ **The permutation, stated correctly** (Justin asked, and the natural phrasing is wrong): we do not
shuffle *clone* labels for the sub-clone test. The rule is **permute the label being tested, blocked
by the label above it** — subclade membership within clone for the sub-clone tests, clone membership
within sample for the clone-level ones. Whole cell rows move; labels stay at their positions. The
within-clone version preserves each clone's own rate for every tape, which is why clone-wide losses
are invisible to the event catalogue and needed script `42` instead. The full scan is redone per
permutation, which is what makes $B=1{,}000$ expensive: measured per-scan costs give ~2 min for `42`
but ~11 h (`40`) and ~52 h (`43`, Subclone) serially, so `40`/`43` need ~20-way splitting over
permutation parts with a merge step.

---

## 2026-09-03, session 4 — B = 1,000 launched across everything; two new directions

**Implemented and submitted.** `40`/`43` gained `--permpart i/N`; `46_perm_merge.py`,
`47_submit_B1000.sh` and `48_collect_B1000.sh` are new. 15 permutation configurations (5 arms ×
{`40` hard sub-clone, `43` soft depth-4, `43` soft depth-6}) at 20 array tasks each, plus 5 direct
`42` runs. Design and the count-vector argument are in the analysis README under "B = 1,000
permutations — launched".

Three choices worth carrying forward:

- **Store counts, not candidates.** A part writes only `#{candidates ≥ t}` on a fixed 600-point
  grid. Subclone's soft scan yields ~876,000 candidates *per permutation*; 1,000 such lists would be
  ~7 GB and discarded. 600 integers is everything the FDR curve, the $q$'s and the global $p$ need.
- **Seed permutation $b$ from $(\text{SEED},b)$**, not from a stream advanced $b$ times. Slice
  boundaries then cannot change what any permutation *is*; parts merge in any order and a duplicate
  is detectable by index. `46` asserts the pooled set is complete and disjoint and names what is
  missing — a silently absent part would shrink the null and inflate every $q$'s denominator.
- **Keep the whole $(B\times G)$ count matrix**, not a mean: $q$ needs the mean null count, the
  global $p$ needs the distribution.

⚠ **Correction to the spec written last session.** It said the $q$ curve is monotonised "by a running
minimum from the top". It is the other way: an event at $\Lambda$ can be reported by any rejection
region $\{\Lambda'\ge t\}$ containing it, i.e. any $t\le\Lambda$, so $q=\min_{t\le\Lambda}q_{\rm raw}(t)$
— a running minimum **up** the grid, which is BH's direction and is automatically non-increasing in
$\Lambda$. Downward would invert that *and* drag the $q_{\rm raw}=1$ convention (assigned wherever the
observed count is zero, i.e. above the largest observed $\Lambda$) across the whole informative range.

**First results — the five `42` clone-wide runs, complete.** $p = 0.000999 = 1/1001$ in every arm at
both the chosen threshold and the 10-nat scan floor: **not one of 1,000 permutations came close.**
Loss counts unchanged from $B=200$ (Mouse 1 725, Mouse 2 410, Mouse 3 398). $B$ bought resolution on
$p$, not a different answer — which is the honest thing to report.

### ⚠⚠ Being a good lab citizen — a real error, caught by Justin

Submitted with the project's habitual `-p lesliec,cpu`, the 300 one-core 8 G tasks landed **194 CPUs
on `lesliec`, 76% of the lab's four private nodes**, one user holding them, while the general `cpu`
partition had ~9,700 CPUs idle. Worse than the raw share: those four nodes are the lab's **only** GPU
nodes, so pure-CPU work parked there can block a labmate's A100 job on CPUs with the GPUs free.
Cancelled and resubmitted `-p cpu`: `lesliec` back to 233/256 idle, this work 309 of 14,264 on `cpu`
(2.2%), every task `RUNNING` immediately — **no queue time lost by behaving well.** Recorded as a
standing rule in the root `CLAUDE.md`: the `lesliec,cpu` pairing is for jobs that are few, fat, or
GPU-bound; a wide array of small tasks goes to `cpu` alone.

### ⚠⚠ $B$ is not the detection floor — three knobs were being conflated

| knob | controls | what $B=1{,}000$ does |
|---|---|---|
| $B$ | resolution of $p$ | fixes it, $0.17\to0.001$ |
| FDR **threshold** | which candidates are *called* | lowers it where a 3-permutation null had pushed it up |
| scan **floor** `--lam` | which candidates are *collected at all* | **nothing — hard-fixed at 10 nats** |

The floor is a cutoff inside `scan()`; this run's grid starts at exactly 10 and can never see
beneath it. Mouse 3's soft threshold of 16.3 nats came from **three** permutations and should fall
toward 10 — but weaker events need a re-run at `--lam 4`, which *subsumes* the floor-10 run. Script
`45` already shows the terrain: 4.6× enrichment at $\ge4$ nats on Mouse 3. Deliberately not done by
restarting the live jobs — read this run's FDR curve at the floor first, then size it.

### ⚠⚠ Per-combo permutation p-values — asked, and they are the wrong tool at this floor

Justin proposed scoring each (clade, tape) combo against its own 1,000 permuted values. Well-defined
(prefix codes are never permuted, so a clade *slot* persists with its size fixed) and cheap, given an
exceedance **counter** per combo (~22 MB) rather than $B$ values per combo (~44 GB for Mouse 3 alone).
**But at the 10-nat floor it is strictly weaker than the pooled count.** Both spend $B=1{,}000$;
pooling buys $B\times N_{\rm combos}\approx10^{9}$ null draws (tail resolution $\sim10^{-7}$) against
1,000 ($10^{-3}$). Measured: **eight** permutations of Mouse 3's hard scan produced **zero** null
candidates above 10 nats across every combo, so every real event censors at $1/1001$ — the statistic
saturates exactly where the signal is strongest. Pooling's price is assuming $\Lambda$'s null is
exchangeable *between* combos, and the repair for that is stratification, not per-combo scoring.

⚠ **A second floor on $p$ that no $B$ can lift.** An $m$-cell clade in an $n_C$-cell clone has only
$\binom{n_C}{m}$ realisable permuted compositions, so $p\ge1/\binom{n_C}{m}$: a 4-cell clade in a
6-cell clone **cannot reach $p<0.05$ at any $B$** (15 compositions). ⇒ a structural mechanism for
script `41`'s "not one event in any clone under 20 cells", beyond $\gamma_{C,z}$ absorbing
everything. Worth saying aloud — it makes the power limit information-theoretic rather than a
choice of threshold.

⇒ **Folded into the `--lam 4` follow-up:** lower floor + **null stratified by clade size** (the real
repair for "weaker but real": a 500-cell clade has a far heavier $\Lambda$ tail than a 5-cell one and
one global FDR fits neither; per-stratum count vectors cost ~6× storage, i.e. nothing) + per-combo
counters, which stop being censored at $\Lambda\ge4$.

⚠ Terminology: the run already yields a per-event **$q$** (the FDR of the rejection region containing
it). It does not yield a per-event **$p$**. Different questions; $q$ is the more useful for a catalogue.

### ⭐ New direction — does the co-integrated symbol vanish when a tape is silenced?

Justin's idea, and it is the sharpest test available: every result so far infers silencing from
**missingness**, which is what technical dropout also looks like. pegRNA and TAPE share one cassette
and pegRNAs act in ***trans*** (§0), so silencing integration $z$ should remove symbol $s(z)$ from
**every other tape** in those cells — a channel transcript capture cannot reach. It measures what §0
currently asserts under "nasty coupling" and what row **A9** is built on.

⚠ Not a deduction: pegRNA is Pol III (U6), tape/mRFP Pol II (EF1α). Locus heterochromatin should take
both, but nothing forces it — which is exactly why it is worth measuring.

⚠ **The map $z\mapsto s(z)$ is unknown** (`TargetBC` 10-nt vs `NNNN` 4-nt, never linked) — the same
gap §"Open empirical question: is there a *cis*-preference" records for the Typewriter data.
**⇒ Recover the map instead of assuming it, and let its structure be the evidence.** Measured today:
all **166 TargetBCs are identical across all five arms**, so a recovered map has five independent
replicates; 166 draws from $4^4=256$ predicts **122** distinct symbols against **100–106** observed,
so near-injectivity at a *predicted* collision rate is checkable, and collisions predict partial
rather than complete drops. Also measured: $\xi$ is **smooth over a 570× range** (0.00008–0.0456),
not quantised by copy number — no cheap shortcut, but a large dynamic range for
$\mathrm{corr}(\beta_z,\xi_{s(z)})>0$ to live in.

**⚠ Step 0 is a power calculation and precedes the examples.** The tape is append-only, so symbols
written before the silencing stay; only post-loss insertions can show depletion. Tapes here are
~4.5–5 of 6 saturated — precisely the regime where most content is ancestral. Measure the fraction of
(tape, site) slots **polymorphic within a clone**, and within a called clade. That number decides
whether any of this works. It is also the same discipline §"cis-preference" already demands under
*phylogenetic non-independence*: count each edit once at the branch where it first appears, never
once per cell.

Then: 3–5 hand-inspected examples → screen the **clone-wide** layer first (strongest: 4,763 losses
over 1,188 Pre-TX clones, and the loss predates the clone founder so more of the clone's editing
postdates it) → the validation ladder → only then the sub-clone version.

**In flight at time of writing:** 80 array tasks, the depth-4 and depth-6 soft scans on Pre-TX and
Subclone (`perm43d{4,6}_{Initial,Subclone}`); `perm_collect` (11389784) pends on them and will pool
the parts and re-run each observed scan once with `--nullfile`.

### 2026-09-04 — B = 1,000 landed, all 15 configurations

`perm_collect` pooled 300 parts into 15 nulls of exactly 1,000 permutations, re-ran every observed
scan, 17 min, all completeness assertions passed. **$p=1/1001$ in all twenty runs** (hard, soft d4,
soft d6, clone-wide × five arms) at both the threshold and the scan floor.

**⭐ Quote the null maximum, not the p-value.** The most extreme of 1,000 random labellings produced
**111** candidates in Subclone where the real labelling produced **279,973** — 2,522×. Across arms
the ratio to the null *max* is 118× (Mouse 2) to 2,522× (Subclone). This answers Justin's own
framing ("where does the real labelling sit among the 1,000?") directly, makes the null explicit,
and is immune to "$1/1001$ is just the resolution floor".

⚠ The null is **right-skewed by 6–100×** (max/mean) — the same skew script `37` found for the
per-tape nulls. $B=3$ could never have seen that tail, and it is why the max rather than the mean is
the honest summary.

**Every hard-catalogue event clears $q\le1.9\times10^{-4}$**; the catalogue is significant as a
whole, with no weak tail. **Cell × tape entries inside called blocks**: Subclone 266,688 (19.09% of
all missing), Mouse 2 21,277 (6.43%), Pre-TX 22,256 (1.70%), Mouse 1 14,770 (3.64%), Mouse 3 2,916
(2.28%) — pooled shares are dilution artefacts (script `41`: nothing called below 20 cells).

⚠ **One genuinely marginal result to disclose rather than bury:** the clone-wide layer on Mouse 2,
FDR 4.36%, max $q$ **0.044**. Everything else is orders of magnitude clear.

#### ⚠⚠ CORRECTION to yesterday's prediction

I wrote that Mouse 3's soft threshold of 16.3 nats "came from three permutations and should fall
toward 10 once the null is properly estimated". **It did not** — 16.2 at depth 4, 15.5 at depth 6,
and every other configuration stayed exactly at the 10-nat floor where it already was.

⇒ **The three-permutation null was already unbiased in the mean; what it could not see was the
tail.** $B=1{,}000$ bought resolution on $p$ ($<0.17\to<0.001$) and the *shape* of the null, not any
new events and not one moved threshold. Stated plainly because the honest accounting matters: ~250
core-hours bought calibration and rhetoric.
⇒ It also sharpens the `--lam 4` case — the threshold now demonstrably sits **on** the scan floor in
14 of 15 configurations, so the floor is the only place more events can come from.

### ⚠⚠ 2026-09-04 — audit: how events are actually called (Justin asked; it matters)

Two thresholds, and **the arbitrary one is doing the work**:

- **scan floor `LAM0 = 10` nats** — hard-coded, fixed a priori. `scan()` only collects pairs with
  `L >= LAM0`; nothing below exists downstream.
- **calling threshold `LAM`** — adaptive, smallest grid point with monotonised FDR $\le5\%$.

**The adaptive step is degenerate in 13 of 15 configurations.** FDR at the floor is 0.002–0.019% for
the hard catalogue — **262× to 2,511× below the 5% target** — so `LAM` snaps to the floor. It binds
only for Mouse 3 soft (FDR at floor 10.03% d4 / 9.22% d6 ⇒ 16.2 / 15.5).
⇒ For the hard catalogue the operative threshold **is** the arbitrary 10 nats; the stated FDR rule
never bites.

**Consequence, and why the "how widespread" claim was not yet safe:** counts are set by the constant
and the *ranking between arms is not stable under it.* Pre-TX 1,783 events at $\Lambda\ge10$ but
**110** at $\ge20$ — 2nd place to 4th — because its events pile against the floor (78% within 5
nats, median 12.0, max 35, clades median 9 cells) while Subclone runs to $\Lambda=1{,}326$. The
dropout share moves likewise: Subclone 19.09% → 13.62% → 5.49% at $\ge10/20/100$; Pre-TX 1.70% →
0.20%. **⇒ report a curve or two thresholds, never a single number.**

⚑ **But the floor is conservatism, not rigour.** At FDR 0.002–0.019% the $\Lambda=10$–12 events are
almost certainly real — we are hundreds of times inside the cliff, so the counts are **loose lower
bounds**. This converts the `--lam 4` run from "fishing" into "applying the criterion we already
claim". Further structural lower-bound reasons: `MIN_CLADE=4`; clades exist only where an anchor tape
resolves them; $\gamma_{C,z}$ absorbs clone-wide by construction; nothing called under 20-cell clones.

**Checked and clean:** dedup keeps the highest-$\Lambda$ clade among overlapping ones for a given
(clone, tape), so **no cell × tape entry is double-counted**; and kept events are all-or-none —
`inside_rate` $\ge0.90$ at the 10th percentile in all five arms, median **exactly 1.000**, against an
expected 0.11–0.41.

⚠ **The 5% target is itself a choice not to inherit.** With $10^5$ candidates, 5% FDR admits ~14,000
false events in Subclone. For an inspectable catalogue an **absolute** criterion (expected false
events $\le10$) is more defensible than a rate. Decide this when setting the floor-4 threshold.

⇒ **Threshold-independent claims that should carry the talk:** the null comparison (118–2,522× beyond
the most extreme of 1,000 permutations), $q\le1.9\times10^{-4}$ for every hard-catalogue event, and
$\hat\pi$ median 1.000 against expected 0.11–0.41.

### ⭐ 2026-09-07 — the low-floor run landed, and it corrected me twice

`lf_collect` (40 min): 15 configurations, 300 parts, $B=1{,}000$ each, $p=1/1001$ throughout, all
merges complete. Then `52_collect_budget.sh` re-reported all 15 against the stored nulls under an
absolute criterion. **The criterion, not the floor, was doing almost all the work.**

**⚠⚠ The 5% target is unusable at a low floor, for a reason that did not exist at floor 10.** The
FDR is computed on *candidates*; the reported quantity is *events*, after the overlap collapse. At
floor 10 that gap was harmless (Mouse 1: 2.15 expected false candidates vs 320 events). At 5% it is
fatal — 5,515 expected false candidates vs 2,083 events — and the count-vector design cannot dedup
permuted sets to close it. **A candidate-level rate cannot bound an event-level error unless the
rate is tiny.** ⇒ added `--budget X`: per-stratum threshold = smallest $\Lambda$ with expected null
count $\le X$. An absolute budget bounds false *events* too, since dedup only reduces them.

**The defensible catalogue** (floor 2, stratified, expected false $\le2$/stratum): Subclone 6,597
events / 20.07% of missing; Pre-TX 2,019 / 2.46%; Mouse 2 452 / 7.02%; Mouse 1 424 / 4.34%;
Mouse 3 132 / 3.15%. Against floor 10 that is **1.1–1.8×, and 0.8× for Subclone** — not the 3–14×
the 5% target advertised. $\le11$ expected false candidates per arm; every event $q\le2\times10^{-3}$.

**⚠⚠ Correction 1 to 2026-09-04.** I wrote that the floor was "conservatism, not rigour" and the
counts "loose lower bounds". Direction right, **magnitude badly wrong**: I measured the distance to
the false-positive cliff in *FDR* units (262–2,511× below target) when the relevant units are
*nats*. The defensible per-stratum thresholds land at **5.9–12.4 nats** — essentially where the
arbitrary floor sat. The cliff is 0–4 nats below 10. ⇒ the floor-10 catalogue was accidentally
near-right; what this bought is a **justified** threshold rather than an inherited one, plus a
modest gain, plus knowing where the cliff is.

**⚠⚠ Correction 2, within the same session.** I computed each stratum's maximum achievable
$\Lambda=m\log((1-\varepsilon)/\bar p)$ with the **arm-median** $\bar p$, declared the 4–5 cell
stratum "DEAD in all five arms", and said so. **The budget catalogue calls 18–635 events there in
every arm.** $\tilde p$ is per (cell, tape), not per arm, and the events that clear are exactly
those where recovery was expected: called 4–5 events sit at $\tilde p$ 0.05–0.13 against arm medians
0.12–0.42, lifting their ceiling above the threshold. ⇒ the right statement is **not** "small clades
are undetectable" but "**a small clade is detectable only on a tape that should have been there**" —
capture-independence doing exactly the work it was built for. Small clades stay heavily suppressed
(34% of Mouse 1's candidates, 12% of its events) but the stratum is live.

**⚑ The `MAX_D=6` conclusion survives; my doubt about it was itself the 5% artefact.** I flagged
that the partial fraction rose at the lower floor (Mouse 3 d6 8.1%→18.0%) and that "the graded
appearance is very largely clade coarseness" needed re-reading. At the budget threshold: Mouse 1
15.9% (was 20.0%), Mouse 2 22.0% (29.6%), Mouse 3 8.9% (8.1%), Pre-TX 15.6% (13.7%), Subclone 46.3%
(50.3%) — unchanged, and *lower* in three arms. A partial loss scores lower $\Lambda$ by
construction, so **any** threshold drop inflates the partial fraction with no change in biology.
⚠ Always quote the partial fraction with its threshold.

**Still open:** `42` (clone-wide) is still unstratified, and clone sizes vary far more than clade
sizes — its Mouse 2 FDR of 4.36% is the last marginal number. An **event-level** FDR would need the
dedup run on permuted candidate sets, which count vectors cannot support; the absolute budget
sidesteps that rather than solving it.

## ⭐ 2026-09-08/09 — the detector rebuilt: nested families, the score test, $\hat\pi$ made non-circular

Justin asked to settle the "dropout is heritable" figure, and the thing never settled was **what a
silencing event is**. Two claims had been running together: **A**, dropout is non-exchangeable within
clones (established three ways, needs no event definition), and **B**, the losses are discrete and
complete — Dollo characters. Only B needs a definition, and B is what the SciPhy extension rests on.

**First: $\hat\pi$ and `inside_rate` are the same number** ($k/m$), so the completeness bar bolted onto
the per-combo route on 09-07 already was a $\hat\pi$ threshold. Hard and soft differ in exactly one
respect — whether completeness is fused into the statistic or reported separately. Made exact by
$\Lambda_{\rm hard}=\Lambda_{\rm soft}-m\,\mathrm{KL}(\hat\pi\|1-\varepsilon)$ (verified $<5\times10^{-13}$,
reproduces `43`'s docstring examples). Corollary: $\Lambda_{\rm hard}$ is maximised at the **largest
clade that is still complete** — the Dollo rule — which is why it was always the right attributor.

**⚠⚠ CORRECTION, and the Mouse 3 run caught it for 25 min of compute.** I proposed detecting on
$\Lambda_{\rm soft}$ ("$\Lambda_{\rm hard}$ without the completeness requirement") and reporting
$\hat\pi$. Wrong. It returned 340 events, median $\hat\pi$ 0.203 — of which **226 were clades of 50–199
cells with $k-E=+0.27$ cells and $z=0.08$**, i.e. no elevation whatsoever. Cause: $H_0$ (product of
*different* Bernoullis) is **not nested** in $H_1^{\rm soft}$ (product of *identical* ones), so they
differ in two respects at once — level and homogeneity — and
$\Lambda_{\rm soft}=m\mathrm{KL}(\hat\pi\|\bar e)+[\ell(\bar e\mathbf 1)-\ell(\tilde p)]$, the second term
being the dispersion of $\tilde p$ in the clade ($\mathbb{E}_{H_0}=-\sum_c\mathrm{KL}(\tilde p_c\|\bar e)$,
verified by MC). Real clades are more homogeneous in capture than random subsets of their clone, so that
term beats its own permutations with zero elevation. On the 226 artefacts the elevation term carried
**0.1%** of the median margin. ⚠ **Not a calibration failure** — the permutation null was exact; the
*alternative* was a mixture. $\Lambda_{\rm hard}$ escaped only by brute force ($-3.3m$ nats), i.e. right
by accident, and by the same term that blinds it to graded losses.

⚠⚠ **A second, earlier correction**: I first blamed the overlap collapse (63 ordered it by the detection
margin). Measured — collapsing by $\Lambda_{\rm hard}$ gives 341 events against 340. Coarse attribution
was ~15% of it, not the cause.

**The fix — a nested family.** $X_c\sim\mathrm{Bern}(\sigma(\eta_c+\delta))$ with
$\eta_c=\alpha_c+\beta_z+\gamma_{C,z}$: $\delta$ is one more additive term in the same logistic
regression, $\delta=0$ **is** $H_0$ in the interior, $\delta\to\infty$ is total loss, and the per-cell
heterogeneity is kept in both models so the misfit term cannot arise. Score and information at $\delta=0$
give $z=(k-E)/\sqrt V$ — simply (observed − expected)/(SD of the count), with $\mathbb{E}_{H_0}[S]=0$ and
$\mathrm{Var}_{H_0}[S]=V$ holding **exactly** for any $m$ and any heterogeneity. Heterogeneity enters the
scale, never the location; and by concavity of $p(1-p)$ a homogeneous clade gets the *largest* $V$, so the
artefact direction is suppressed.

⚠ Wald is unusable here (0.000 on a complete loss — complete separation), and $\hat\delta$ diverges for
complete losses, so $\hat\delta$ is the effect size for graded shifts and $\hat\pi$ for complete ones.
⚠ $\chi^2_1$ does not replace the permutation: a nominal 5% test rejects **9.07%** at $m=8$.
⚠ Score screens, exact LRT characterises the shortlist — purely cost (LRT is ~10× the scan; Pre-TX
2h → 20h per part).

**Calibration draws are now APPENDED, not held out.** Compare fresh permutations $B,B+1,\dots$ to the
stored $M=\max_{b<B}z_b$; same exchangeability, and NCAL stops being a launch-time decision (one scan
each, ~0.1% of the run). Validated on data generated under $H_0$ exactly: ties reproduced (0.0117 vs
0.0113, against 0.0053 continuous), quantiles match to 3 dp through the 99.99th percentile, LOO ratio
1.000–1.015, and **12 independent replicates** give ratios 0.998–1.218 with $t$ −0.19 to 1.75 — no
detectable anti-conservatism, bound ~20% at the smallest counts. ⚠ NCAL is the *only* source of precision
on the null count; HOLD=3 gave ±40% at the operating point.

**Mouse 3, all three detectors on the same 1,000 permutations.** $\Lambda_{\rm soft}$: 63,920 combos, of
which **45,916 are large clades with $z<0.5$** — 72% artefact. Score $z$: 19,844 combos, **zero** such.
$\Lambda_{\rm hard}$: 13,674, zero. ⇒ **127 events, 3.19% of all missing**, $\hat\pi$ median **1.000**
against $\bar e=0.376$ predicted, $\hat\pi\ge0.99$ in 60.6%, $z$ median 5.23 (min 2.26), LRT median 22.99,
$\hat\delta$ 60% diverged, smallest clade 4 cells, all beating every permutation. Converges on the
committed work from a different direction: 127/3.19% vs 128/3.09% (per-combo $\Lambda_{\rm hard}$, d4) vs
132/3.15% (floor-2 budget); 98 of 124 (clone,tape) pairs shared, 82 three-way.

⚠⚠ **Two numbers now superseded.** (i) The partial fraction is **29.9%**, not 8.9% — the hard route
cannot see partial losses, so its number was circular; this is the first honest one. (ii) **The
$\hat\pi$-by-depth gradient is gone** (1.000, 0.992, 1.000, 1.000, 0.992, 0.963 over depths 1–6). Under
$\Lambda_{\rm soft}$ it ran 0.155→1.000, so the "graded losses are largely clade coarseness" reading
recorded 09-03 and re-confirmed 09-07 **was an artefact of the detector**. Events are complete at every
depth; the partial tail sits in 6–9 cell clades where one present cell moves $\hat\pi$ a long way.

**Implementation checks.** `62` reproduces `53`'s observed $\Lambda_{\rm hard}$ **bitwise** (5,574,944
slots), before and after the score edit. Depth-6 prefix partitions **contain** depth-4 in all five arms,
so this is a superset of the committed run. Same seed ⇒ the two runs are paired permutation by
permutation. And $V\to0$ cannot blow up $z$: since $k\le m$, $z\le m(1-\bar e)/\sqrt V$, measured max
**0.06** across the 638,355 slots with $\bar e>0.999$ — the $\gamma$ margin working.

**Fig 5 built** (`66`, three standalone PNGs: the plane, the survival curves, the completeness histogram).
⚠⚠ **Panel a's orange "null ceiling" is misleading and must be replaced**: it is a maximum pooled over
clade sizes, so **58 of 127 called events sit below it**, every one clearing its *own* stratum threshold.
Root cause is structural — the decision variable (clade size) is on neither axis, so no curve in that
plane is the decision boundary. Fix by faceting on clade size, or by plotting margin − threshold(stratum).
Two other defects were caught on inspection and fixed: a filled contour drew a spurious *lower* null
boundary, and panel b was a per-bin histogram mislabelled as cumulative.

**Next:** the four other arms (same code; Pre-TX 24 G, Subclone 16 G), panel a refaceted, and `42`
(clone-wide) still unstratified.

## ⭐ 2026-09-10 — exact permutation moments, analytic p-values, and the machinery goes away

Justin pushed back: the 12 calibration draws are convoluted and hard to justify; why not p-values from
an LRT, accept that small clades have little power, and drop the bespoke apparatus? He was
substantially right, and chasing it exposed an error in the previous design.

**⚠⚠ CORRECTION — $V$ is the wrong scale, and my check of it was circular.** I asserted
$\mathrm{Var}[T]=V=\sum_{c\in S}\tilde p(1-\tilde p)$ *exactly* and verified it by Monte Carlo —
**simulating under the model null with $\tilde p$ FIXED**, i.e. assuming what was to be shown. Under
the **permutation** null with $\tilde p$ **fitted**, the SD of $z$ is 0.51–0.67, not 1 (measured from
the stored $s_1,s_2$). Calling was unaffected — the margin compares observed to permuted $z$ on the
same scale, so a constant factor cancels — but every reading of $z$ as "standard deviations" was
wrong. ⚠ The score is now written $T$; earlier notes used $S$ for both clade and score.

**The exact moments.** The $\gamma_{C,z}$ fit forces $\sum_{c\in C}(X-\tilde p)=0$ per (clone, tape)
(verified: max $2.1\times10^{-4}$), so under the within-clone permutation a clade is a simple random
sample **without replacement** from the clone's residuals. Hence $\mathbb{E}_\pi[T]=m\bar r$ and
$\mathrm{Var}_\pi[T]=m\frac{n-m}{n-1}\sigma^2$ — closed form, **no permutations required**. The factor
$(n-m)/(n-1)$ is exactly what $V$ lacked: at $m=n$ the clade is the whole population, $T\equiv0$, and
the variance correctly vanishes. ⚠ The population is block-conditional (the clone's cells reaching
that depth on that anchor), not the whole clone; the whole-clone form overstates the SD by 3–6%,
conservatively. **Verified against the stored permutations: predicted/empirical SD ratio 1.031–1.064
by stratum, 1.046 overall, correlation 0.93.**

**⚠⚠ CORRECTION 2 — Edgeworth was the wrong tool and was dropped before building.** Its skewness term
is a *central* correction: at $z=6$, skewness 1, the normal tail is $9.9\times10^{-10}$ and the
correction $3.6\times10^{-8}$ — 37× the leading term, so the expansion has diverged precisely where
decisions are made. Replaced by the **hypergeometric**, the exact permutation distribution in the
constant-$\alpha$ limit (Fisher's exact test on clade × missingness): discrete, skew-exact, no
expansion. Two p-values per combo, the conservative one used.

**Multiplicity collapses to one number.** $p\le\mathcal{E}/N_{\rm test}$ bounds expected false
*combos*; events are unions of combos and the collapse only merges or drops, so expected false
*events* $\le\mathcal{E}$ — **the candidate-vs-event mismatch that forced the absolute budget does not
arise**. ⚑ And the six clade-size strata are **gone**: $\mathrm{Var}_\pi$ depends explicitly on $m$
and $n$, so $p$ already conditions on clade size. The strata were a patch for an unstandardised
statistic.

**Testability is structural.** A combo is testable iff $\sigma^2>0$ and $m<n$ — 53.3% on Mouse3. The
other 47% are clades that *are* their whole block-conditional population, so $T\equiv0$ and no test
exists. That is the principled form of "do not call tiny clades": for many there is literally no test.

**Mouse 3.** At $\mathcal{E}=1$: 92 events, 2.97% of missing, $\hat\pi$ median 1.000 (expected 0.402),
$\ge0.99$ in 66.3%, partial 23.9%, smallest clade 6 cells. At $\mathcal{E}=12$ (matching the old
rule's ~12 expected false): 128 events, 3.79%. ⭐ **Stringency-matched the three routes converge —
128 (exact) / 127 (per-combo margin) / 132 (committed $\Lambda$ budget), with 85 (clone,tape) pairs
common to all three.** Validation on the 124,490 combos the permutations can resolve: median
$p_{\rm norm}/p_{\rm emp}=2.31$, $p_{\rm hyper}/p_{\rm emp}=13.0$, both conservative.
⚠ The hypergeometric's conservatism costs real power (normal alone clears 26,973 combos, the max
12,093); taking the max is a deliberate choice.

**Cost.** The merge runs in **9 s at 1.76 GB** against 10 min before, and needs **zero** permutations —
so the whole analysis becomes laptop-scale for future datasets. Scripts `67_exact_merge.py`,
`68_submit_exact.sh`; launched on all five arms.

⚠ Still owed: the normal tail is validated only to $p\approx10^{-3}$ while events sit near $10^{-9}$,
so beyond that it is extrapolation (the hypergeometric is the guard); Bonferroni over ~$10^6$
*dependent* tests over-corrects; and this is the **third** detector design in three days, so it is
held to the same standard — it reproduces the previous catalogues at matched stringency and both of
its approximations are checked against the stored permutations.

**Five arms landed (2026-09-10).** Cell × tape share of all missing: Subclone 25.48% · Mouse2 7.70% ·
Mouse1 6.74% · Mouse3 2.97% · Pre-TX 1.33%, against the committed $\Lambda$-budget catalogue's
20.07 / 7.02 / 4.34 / 3.15 / 2.46% — same ordering but for Mouse3/Pre-TX swapping. **(clone, tape)
membership agrees strongly** (1,240/1,382 Subclone, 774/817 Pre-TX, 154/163 Mouse2). $\hat\pi$ median
1.000 in 4/5 arms. Runtime 8 s – 12 min per arm.
⚠⚠ Two caveats recorded in full in the README: **Subclone's normal p is anti-conservative (0.46) with
no clean explanation** — the hypergeometric guard binds in 89.4% of its calls, so my earlier
suggestion to drop it for power is **withdrawn**; and **Subclone fragments at 4.2 events per (clone,
tape)**, reinforcing "quote cell × tape, never event counts".

## ⭐⭐ 2026-09-10 (cont.) — structured dropout without events: the variogram and the prediction task

Justin: events are hard to justify and probably useless for calibrating simulations; is there a
metric based on how similar related cells' dropout profiles are? Yes, and it is the best thing in the
project for that purpose. Scripts `73_dropout_variogram.py`, `74_profile_prediction.py`.

**The confound that would have invalidated it.** Lineage relatedness is read from the edit data and
dropout decides which edits are readable, so two cells that both lack tapes 1–50 look related
*because* their dropout matches. ⇒ **disjoint tape split**: relatedness from half A only, dropout
from half B only, repeated over random splits. Plus Pearson residuals (margins already removed) and
everything within clone.

**Pearson residual** $r^{*}=(X-\tilde p)/\sqrt{\tilde p(1-\tilde p)}$ — necessary because a
Bernoulli's variance depends on its mean, so a missing tape at $\tilde p=0.05$ is a 4.4 SD surprise
while at $\tilde p=0.5$ it is 1.0 SD, and raw products would be dominated by unreliable tapes.
⚠ SD floored so $|r^{*}|\le10.1$; **the floor binds on 16% of entries** and needs a sweep.

**Variogram result: monotone in 4/4 arms run.** obs − null from lowest to highest relatedness bin —
Subclone −0.0135→**+0.1523** ($|t|$ to 39), Mouse1 −0.0298→+0.0335, Mouse3 −0.0311→+0.0338, Mouse2
−0.0160→+0.0381. **The null is flat in every bin of every arm** (+0.0001 to +0.0009). Pre-TX still
running. ⚠ Pooling coverage varies a lot (Mouse3 97%, Pre-TX 88%, Mouse1 63%, Mouse2 13%,
Subclone 5%) because `--nsub` truncates the huge clones.

**⭐ The prediction task is the digestible one.** For cell $c$, take its $k$ nearest relatives *in the
same clone* from half A, **excluding itself**; form the neighbour signal over half-B tapes; fit ONE
scalar $w$ with the existing predictor as a fixed offset,
$\operatorname{logit}\Pr(X_{cz}=1)=\eta_{cz}+w\,u_{cz}$; evaluate on held-out cells.
Mouse2 c76: **+3.04 nats per cell** at $k=20$ against a null of −0.001 (sd 0.44 over 5 splits), and
the conditional table — holding the model's own prediction fixed — reads *where the model predicts
14%, the tape is missing in 9% of cells whose relatives all have it and **99%** of cells whose
relatives all lack it*.
⚠ Quote the table, not the odds ratio: $e^{w_f}=4.7$ badly understates a 9%→99% contrast because it
is a linear coefficient on a relationship that is flat then a cliff. ⚠ Extreme cells are thin
(35–345 entries); always print counts. ⚠ Quote observed − null only: the $\gamma$ fit forces
$\sum_c r_{cz}=0$, so a random clone-mate is negatively correlated with $c$ by $\approx-1/(n_C-1)$ —
~−5% in a 20-cell clone, comparable to the signal.

**⚠⚠ The organising fact: the effect is CONCENTRATED, not diffuse.** Most entries carry no lineage
signal, a minority carry an overwhelming one. That reconciles the variogram's 0.024, the event
route's $p=10^{-46}$, the 1.3–25% prevalence and the 9%→99% table — all correct, all different
questions. ⇒ **stratify, do not average**, when conveying magnitude.
⚠⚠ **Correction to my own claim**: aggregating over tapes does NOT inflate a correlation (it makes it
precise, ceiling $\sqrt{0.024}=0.155$); what aggregates is the likelihood gain.

**Also corrected today:** the completeness claim. $\hat\pi$ median 1.000 is partly the attribution
rule — the collapse is ordered by $\Lambda_{\rm hard}$, which is maximised at the largest COMPLETE
clade. Before the collapse, above-threshold combos have median $\hat\pi$ 0.88–0.98. Controlling for
detection power via slack $=(k-k_{\min})/(m-k_{\min})$: **strong in Pre-TX (0.87), Mouse2 (0.97) and
Subclone (0.93); equivocal in Mouse1 (0.57) and Mouse3 (0.56)**. Honest headline: *where there was
room not to be complete, losses are complete in three of five arms.*

**Decision recorded:** Direction 2 (the co-integrated symbol) is **parked, not discarded** — its value
is evidential, not modelling; the map is many-to-one ($\bar j\approx1.6$), depletion is partial
(6–47%), and the knock-on to $q$ is a fraction of a percent. The split-half result (87.3%, 33.9×
null) stands on its own if the biological interpretation ever needs defending.
**Also decided:** stop leading with event counts. Prevalence is a weak headline at 1.3–25% and the
collapse is a greedy heuristic that fragments 4.2× on Subclone; the excess curve (`72`) and now the
variogram/prediction pair replace it.

---

## 2026-09-11 — session 10: the owed list closed, and two defects found before running anything

Justin asked for a fuller report on the dropout-prediction results and for the outstanding
submissions. Reading `73`/`74` before sizing those jobs turned up two problems, so the sizing came
after the fixes.

**⚠⚠ Defect 1 — a cell could be its own nearest relative.** `74` marked self *and* cross-clone pairs
with $-\infty$; under `argsort(-rel)` those tie at $+\infty$ and are ordered by index, so the cell's
own row entered its top-$k$ whenever its clone held fewer than $k+1$ cells. Verified on a toy: a
4-cell clone at $k=5$ returns `[1 2 3 0 4]`. It is exactly the circularity step 2 exists to prevent,
and it does **not** cancel in observed − null, because the within-clone permutation replaces the self
term with a random clone-mate. Exposure at $k=50$: **Pre-TX 71.5%** of cells, Mouse3 29.7%, Mouse1
19.1%, Mouse2 9.3%, Subclone 0.1% — i.e. it would have bitten on the very next run in the queue.
⚑ The published Mouse2 c76 result had 0.0% exposure and reproduces to $10^{-15}$ after the fix.

**⚑ Defect 2 — 443× of the arithmetic was thrown away.** Both scripts built one $n\times n$ matrix
over all pooled cells and used only the within-clone blocks; the useful fraction is
$\sum_C n_C^2/n^2$, which is 0.22% on Pre-TX (549 clones of at most 127 cells). Blocking by clone
fixes defect 1 structurally *and* removes the waste: Pre-TX **68 min 53 s → 33 s** (per split
411 s → 2 s), and `--nsub` became unnecessary, so coverage went to 100% (Subclone 5%→100%, Mouse2
13%→100%, Mouse1 63%→100%).

**Validated, not asserted.** Both rewrites preserve the RNG draw order and pair ordering, so they
should reproduce the old numbers exactly — and do: `73` Mouse3 agrees to $7\times10^{-18}$ with
identical bin edges and counts; `73` Pre-TX reproduces all ten per-split values of the 68-minute run;
`74` Mouse2 c76 agrees to $9.8\times10^{-15}$ across 30 runs with a bit-identical conditional table.

**Results, all five arms.** Variogram top bin (obs − null): Pre-TX **+0.2618** ($t=95.9$) · Subclone
**+0.1406** ($t=31.8$, 127.0 M pairs) · Mouse2 +0.0419 · Mouse1 +0.0369 · Mouse3 +0.0190, null flat
in every bin of every arm. Prediction task, best $k$, nats/cell: largest clone Subclone c2 **+11.29**,
Pre-TX c7 **+10.64**, Mouse2 c76 +4.04, Mouse3 c110 +3.33, Mouse1 c36 +1.73; pooled Subclone
**+9.26**, Pre-TX **+2.86**, Mouse2 +2.65, Mouse1 +0.88, Mouse3 +0.62.

**⚠⚠ Correction to yesterday's reading.** "Subclone is not a gradient — it is a cliff" was an
artefact of the 5% subsample. At 100% coverage the curve is **strictly monotone across all 13 bins**
and the top bin moved +0.1523 → +0.1406. The lesson generalises: `--nsub` truncates the largest
clones hardest, so it **reshapes** the curve rather than merely adding noise.

**⭐ A new methodological finding: the best $k$ inverts with clone size.** Large clones rise with $k$
(Mouse2 c76 +1.48 → +3.41 → +4.04); small ones collapse (Pre-TX pooled +2.86 → +1.57 → +0.18). Same
$\gamma$ constraint as the null caveat: as $k\to n_C$ the neighbour mean tends to $-r_{cz}/(n_C-1)$,
an anti-signal. ⇒ **quote $k$ relative to $n_C$, never absolutely.**

**✅ The SD-floor sweep is answered: it does not matter** — a 20× change in the floor moves the top
bin by <0.5%. The reason is worth keeping: the floor binds on 3.8–23.4% of entries, but those are
entries where $\tilde p\approx0$ and the model is *right*, so $r^{*}\approx-0.001$ whatever the
floor; only the rare confident-and-wrong entries are rescaled, and they are too few to move a mean
over millions of pairs.

**✅ Fig 4e built** (`75_fig_variogram.py`, three standalone PNGs). Four label collisions were found
by rendering and inspecting; one annotation was deleted outright rather than repositioned, since
"minimal annotating text" is the standing preference and the point belongs in the README.

⇒ Owed items (1)–(4) are done, (4) superseded. **The simulator is the only one left**, and its
calibration target is now concrete: the variogram's slope and convexity, the top-bin value across
arms (+0.019 to +0.262, a 14× spread), and the nats-by-$k$ curve including its inversion — all from
the identical scripts, with no threshold, attribution or event definition anywhere in them.

---

## 2026-09-14 — session 12: the silencing evidence is called sufficient; figure programme closed

Justin's call, recorded: the four figures below are enough to demonstrate that heritable tape
silencing is real. Work now moves to the simulator.

**The four figures.** `fig6a` the ladder (held-out gain against parameters spent, per rung) ·
`fig6b` $Q$ (the lineage share of what the technical model left) · `fig6c` per-tape unanimity
(missing vs present, against the diagonal) · `fig6d` the companion (capture matched, relatedness
not). All five arms; 6c also at $k$=3.

**The numbers.** Ladder, floor 100, $k$=20, nats per held-out cell (obs − null): Subclone
**+8.31±0.09** ($Q$=**15.9%**), Pre-TX **+4.59±0.12** (7.1%), Mouse2 +2.47, Mouse3 +2.19,
Mouse1 +1.48 — **positive 5/5 at 16–90 se**, with one added parameter against 3,232–64,975 in the
technical model. Per-tape unanimity, $k$=5, common tapes, median fold relatives ÷ capture-matched:
Pre-TX **9.77× for missing against 1.22× for present**, Subclone **3.84× vs 1.15×**, mice ~1.2× vs
~1.03×.

**⚠⚠ Four corrections this thread paid for, none of them cosmetic.**
1. *The null must exclude self.* The $M_3$ score equation forces $\sum_{c\in C}r_{cz}=0$, so a
   self-excluding neighbour set carries $-1/(n_C-1)$ of the cell's own residual; `74`'s
   row-permutation null does not, so obs − null cannot cancel it. Pre-TX returned a **negative**
   lineage rung until fixed.
2. *A cell could be its own nearest relative* — self and cross-clone pairs both $-\infty$, tied
   under `argsort`, affecting 71.5% of Pre-TX cells at $k$=50.
3. *Stratifying on an estimate does not hold the truth fixed.* Simulating a world with **no** lineage
   structure, the "arbitrary clone-mates" curve still rose 14.9% → 28.2%, so the model-stratified
   figure's caption was wrong even though the underlying measurement was not.
4. *Capture matching must be by rank, not decile* — deciles inflated the mouse folds by up to 20%,
   and related sets really are worse captured (Mouse2 37.4 vs 54.5 A-tapes unmatched).

**⚑ And three framing rules.** Per tape, never pooled — the pooled unanimity figure was a mixture
dominated by near-dead tapes. Common-tape convention — all-$k$-missing needs a high rate and
all-$k$-present a low one, so the two panels otherwise sit on opposite ends of the range. And $k$=5
maximises the discriminator, with $k$=2 being the variogram in disguise.

**⇒ Next thread: the simulator**, to be discussed fresh. Calibration target per arm, through the
identical scripts: the ladder's 4-vector including the *sign* of the $M_2$ rung, the variogram's
slope and convexity, the nats-by-$k$ inversion, and the per-tape unanimity fold. These are **joint**
constraints on (tree, editing, dropout) rather than clean per-parameter ones — the variogram's
$x$-axis is the editing process — so tree and editing should be calibrated first against statistics
that do not involve dropout, and these used to falsify rather than to fit.

⚠ Parked with a known flaw: the $\beta_z$ skew test. Dispersion is hugely inflated ($z$ = 11–89 in
5/5 arms) but moment skew is not, because centring on the clone-weighted mean turns a one-directional
effect two-sided when there are few clones. Rebuild against a low quantile before concluding anything
about directionality.

---

## 2026-09-15 — session 13: scoping the simulator; SciPhy's Session 3 read; the tree model settled

**Scope corrected, twice, both times narrowing.**

⚠⚠ **Correction 1 — I proposed compute for a dead question.** I queued an Initial compatibility
rerun and a Subclone memory-pricing to serve fig 5 ("compatibility spread + homoplasy null").
Justin pushed back: max-compatible-set died in the 2026-09-01 pivot. Right. The pivot preserved
compatibility as a *diagnostic* ("the diagnostics are the deliverable"), but **that sentence is now
stale too** — the dropout diagnostic has been superseded by the ladder, $Q$, the variogram and
unanimity, all on five arms with proper nulls, and declared sufficient on 09-14. ⇒ **both runs
withdrawn.** Compatibility survives only as a free end-stage check: Mouse3 is complete on disk, so if
the finished simulator reproduces 63.56% / 94.66% / +31.09 through `src/14`, that costs nothing.

⚑ Found while checking: **Mouse3 needed no rerun** — `conflict_degrees_{as_absent,excluded}_Mouse3.npz`
have been on disk since Aug 31; the README note saying `src/14` saves only one convention is stale.
The "lost" concentration numbers, recomputed: **as-absent 91.3% of characters conflict, top 10% hold
27.1% of edges**; excluded 58.0% / 45.9% (reproducing the README exactly). The as-absent row
*strengthens* the finding — against homoplasy's top 1% carrying 65–73%, conflict is diffuse.
⚠ **Initial's compatibility run was budget-truncated and is biased**: 1,780 of 2,137 eligible clones,
**53% of characters**, and the largest clone processed had **41 cells against 127 eligible**.
`src/14` orders clones ascending and breaks on wall-clock. Its 80.60% / 91.91% / +11.31 is computed
on the small end, so the true spread is wider. Not worth fixing given the above — but do not quote it.

**⚠⚠ Correction 2 — the homoplasy null is narrower than I framed it.** For the mouse arms it is
largely unnecessary: script 06 already *measured* level-0 recurrences at 0.03–0.11 per node with
0.4–1.1% of nodes carrying any. It is load-bearing only for **Subclone** (median clade 933, 16.0
mean recurrences, 40.8% of nodes) — where the strongest dropout signals also live, so the two
processes are genuinely entangled — and for the **design sweep**, where $q$ is the sole channel from
$\xi$ to topology. And the currency should change: incompatibility is a perfect-phylogeny quantity,
while the likelihood route cares about *reconstruction accuracy*. ⇒ **fig 5 to be renamed and
rescoped** away from its skeleton-era title.

**Editing layer, measured (all five arms, from the cached `dropout_matrix_*.npz`).**
- ⚠ **Depth 0 is censored**: `10_build_characters.py` returns `ABSENT` when the prefix is empty, so
  "recovered but wholly unedited" is indistinguishable from dropout. Fits must be zero-truncated.
  At Initial's $\hat\Lambda\approx2.82$, $e^{-\Lambda}=5.9\%$ against a 25.07% `ABSENT` rate — **up
  to a quarter of Initial's apparent dropout may be unedited tape.** Negligible in Mouse3 (0.34%).
- **A single rate is decisively rejected**, $\chi^2/\mathrm{df}$ = 15,836–86,154 across arms
  ($\hat\Lambda$ = 2.87 Initial, 4.69 Subclone, 5.39/5.52/5.69 Mouse1/2/3).
- **Per-tape rates are real and large**: per-tape mean depth 1.33–5.54 (Mouse3), fitted $\Lambda_z$
  3.71–7.62. $\mathrm{corr}(\beta_z,\bar L_z)$ = −0.63/−0.59/−0.33/−0.59 (Mouse3/Mouse1/Subclone/
  Initial), **unchanged** in the best-captured decile (−0.647/−0.572/−0.331/−0.577). Not a
  cell-capture artefact. ⚑ SciPhy fits per-tape clock rates with shared $\xi$ — same decision,
  reached independently.
- ⭐ **Site 6 is mechanistically different, and it survives the per-tape fit.** obs/exp at depths
  4/5/6: Mouse3 0.99/**2.09**/**0.82**, Mouse1 1.04/1.85/0.84, Initial 1.02/1.34/0.66. A pile-up at
  five filled sites and a deficit at six, which tape heterogeneity cannot make. Independently, $q$ is
  elevated at site 6 in 5/5 arms. Two unrelated signals.
- ⚑ **The arms are a natural two-timepoint experiment**: Initial $\Lambda\approx2.87$ vs mice
  5.39–5.69, ratio $\approx1.9$. With the durations this identifies $\lambda$ and tests rate constancy.
- ⚠⚠ **Editing and dropout are not separately fittable.** Missingness is informative for depth
  ($\rho$ to −0.63), so fitting $\Lambda$ on clean reads conditions on a depth-dependent selection
  and is biased upward — visible as the per-tape fit over-predicting depths 1–3 by ~2× in Mouse3.
  This **revises** the "calibrate editing first, then dropout" ordering proposed earlier the same day.
- ⚠ Unresolvable in Park: "tape $z$ edits less" vs "tape $z$ is transcribed less and read less
  fully". The control conditions on *cell* capture, not per-tape read depth, and Park ships no
  molecule counts. dtt-mouse does (`n_loci`, `mean_dominance`).

**SciPhy Session 3 close read done — full write-up at `notes/sciphy_notes.md` §S3.**
Their recipe, the fact that they already simulate both dropout axes but filter rather than model
them, the 260-line Java simulator that takes the tree as an *input*, the language decision (Python
for simulation; BEAST only if SciPhy inference is wanted), and the birth–death sampling model derived
in full with the Riccati/pgf route. Everything verified by Monte Carlo.

**⭐⭐ Two results that settle the tree model.**
1. **Shape and time factorise.** Conditional on tip count, topology is independent of $b$ and
   $\delta$ — verified across turnover 0 → 0.75, root-split distributions agreeing with Yule–Harding
   to ≤2.0 se. ⇒ shape is parameter-free; all of $b,\delta,\rho$ act on the branching times.
   ⚠ "Random binary tree" is ambiguous — PDA ≠ Yule, and PDA is far more imbalanced. Clade sizes set $m$.
2. **A single homogeneous birth–death cannot produce Park's clone sizes.** The geometric tail
   predicts $2.8\times10^{-14}$ (Mouse3) to underflow (Mouse2) clones as large as the largest
   observed; one is observed in every arm. ⇒ **do not simulate clone sizes — take them from the data
   and condition the within-clone tree on observed size.** Removes the $(b,\delta,\rho)$ fit; with
   $\rho$ also non-identifiable, the tree contributes **one effective number**.

**⇒ NEXT:** derive and verify the conditional branching-time density (route (c) in §S3.3.5), checked
against forward+reject at small $n$; then the joint editing/dropout fit.


## 2026-09-20 — session 14: the forward tree simulator built and validated

**Scope reversal, recorded.** §S3.3.5 made direct BDS-density sampling "the one to build" with
forward+reject as validation only. On the stated priority — **purposes I and IV, IV leading** — that
is backwards: the design sweep has $n$ and $\rho$ as *design variables*, so it needs no conditioning,
no rejection and no density. The $n/\rho$ blow-up is entirely an artefact of Park's
$\rho\approx8\times10^{-4}$. ⇒ build forward, **measure** the cost, reach for the density only where
the measurement says so. Justin's call, after pushing back on why $P(\text{tree}\mid n)$ is needed at
all — the answer being that conditioning on $n$ is how we avoid modelling clone-size heterogeneity
(§S3.4), and that $T$ is not a free size knob because it is shared with the editing layer through
$\Lambda=\lambda T$.

**Built** (`analyses/2026-09_simulator/src/`): `01_bdtree.py` (Gillespie loop → genealogy →
$\rho$-sampling → reconstruction, plus a naive oracle), `02_validate_tree.py` (five checks),
`03_cost_curve.py` (cost measurement — **not yet run**).

**⭐ The two-pass design, and why it is exact.** The lineage each event lands on is uniform and
independent of everything else, so the law factorises as (count trajectory) × (lineage assignments |
trajectory), and the acceptance test reads only $N(T)$ and a $\mathrm{Binomial}(N(T),\rho)$ draw.
Pass 1 therefore gets $N(T)$ with no genealogy at all, vectorised; the $\approx2.7n$ rejected
attempts never allocate a node. Pass 2 replays the identical trajectory from the same seed.

**✅ VALIDATION PASSED at both $\rho=0.5$ and $\rho=8\times10^{-4}$** — 4,000 trees per $n\in\{4,5,8\}$,
zero structure faults in 24,000 trees, worst statistic at 0.64 / 0.71 of its own p99 critical value.
Pruning load (nodes traversed per branch point) **3.6–3.8 vs 22.0–25.4**, confirming the two runs
exercised genuinely different regimes.

**⚠⚠ THREE DEFECTS FOUND, ALL IN MY OWN TEST OR READING RULE, NONE IN THE SIMULATOR.**
1. **`clade_sizes` accumulated in the wrong order.** Descending node id is right for the full tree
   (children get larger ids) and exactly wrong for a `ReconTree` (slots are handed out from the root
   down, so a child has a *smaller* id). Parents were totalled before their children and counted
   only their direct leaf children. First run returned **FAIL at 63.25 se**. ⚑ Diagnosed by an
   internal contradiction: the labelled-history check *passed* in the same run, and root split is a
   function of the labelled history. ⚑ $n=4$ passed and masked it — the broken computation is
   coincidentally right for both 4-tip shapes. Fixed by ordering on node **time**, correct under
   either id convention. ⚠ **Check E saw nothing**, because it compares two implementations through
   the *same* measurement function, so a bug in the shared instrument cancels.
2. **The flat 3-se flag was miscalibrated.** Every check reports the MAXIMUM $|z|$ over its cells, so
   the threshold must grow with cell count. Null p99 of $\max|z|$ at $N=4000$: **2.56 ($m$=2), 3.03
   (4), 3.44 (18), 4.42 (180)**. The flat flag called `rho8e4` a FAILURE at 3.14 on a 180-cell check
   whose statistic sat at the **62nd percentile** of its own null. Now calibrated per check by
   multinomial Monte Carlo. ⚠ $\sqrt{2\ln 2m}$ is not an adequate substitute — it reads 2.04 where
   the null mean is 1.38, because cell counts at these $N$ are skewed, not normal.
3. **`03`'s cost null was turnover-blind** (caught before running). $2.7n^2/\rho$ is the $\theta=0$
   case; the turnover factor $(1+\theta)/(1-\theta)^2$ is **1.0 / 2.65 / 28.0** at $\theta$ = 0 /
   0.3 / 0.75, so the flat null would have printed a spurious VOID at high turnover. The exponent
   $\gamma$, which is the load-bearing test, was never affected — the factor is $n$-independent.

⚑ **Free check on the cost model**: analytic $P(k=n)$ gives 32.1 attempts per accepted tree at
$n=8,\rho=0.5$ against the envelope's $2.7n/(1-\alpha)=30.3$. The *rejection* half of the cost model
is confirmed; the population half is what `03` still has to measure.

**⚠ Owed:** B/C/D/E run at one turnover only (0.3) — §S3.3.3's claim is that topology is
turnover-*independent*, and one $\theta$ does not test that the simulator preserves it.
**⇒ NEXT: the `03` cost pilot**, then $R$ from the measured timing.


## 2026-09-20/21 — session 14 (cont.): validation completed, cost measured, density dropped

**✅ VALIDATION COMPLETE — PASS in every configuration.** 84,000 trees, **zero structure faults**,
across 3 turnovers × 3 $n$ × 2 capture fractions plus four large-$n$ structural points ($n$ = 210,
1,024, 3,387). Worst statistic 0.96× its own p99 critical value; all other runs 0.64–0.71×.
⭐ Pruning load spans **3.4 to 65.2** nodes per branch point (19×, monotone in turnover), so the
degree-2 suppression path is tested across the whole regime, not at one point.
⚠ Per-**check** multiplicity is still unhandled (~15 checks per job each at p99 ⇒ ~14% of correct
runs trip one); the 0.96 near-miss is exactly that rate, not evidence of a defect.

**✅ COST MEASURED ⇒ ⭐⭐ THE BDS DENSITY IS DROPPED.** Nothing in this project exceeds one Slurm
task. The decision quantity is **not** total core-hours (embarrassingly parallel over clones and
replicates) but the **atomic unit**: one tree of the arm's largest clone. Worst case in the whole
project is Subclone at Park $\rho$, **70.7 h**, inside the 7-day cap — and that is on an inflated
clone size (≈12 h on the recorded 10,997). ⇒ §S3.3.5 route (c) and the owed branching-time density
verification are **no longer needed**.
⭐ **The cost model validated OUT OF SAMPLE**: fitted on $n$ = 4, 32, 210, it predicted check F's
independent $n$=1,024 point to 0.91× (seconds) and 1.00× (peak live lineages).

**⚠⚠ FOUR MORE DEFECTS, ALL IN MY TEST / READING RULE / PROJECTION, NONE IN THE SIMULATOR.**
4. **`--f-grid` was word-split by `submit.sh`** (`$*` inside `--wrap` drops quoting) — both pass-2
   jobs died in 9 s. Separator changed to commas.
5. **Clones were grouped by ORGAN, not arm.** `clone_sizes` stripped only a trailing `_<digit>`,
   leaving M1_LL, M1_LN, M2_LV… Park clones span organs by construction (§D.4c), so this **split
   single clones and understated their size**. Fixed to `Sample.split("_")[0]`.
6. **A single mean $\tau$ was applied across the whole range.** Seconds per lineage-event ran
   $6.9\times10^{-6}$ ($n$=4) to $4.4\times10^{-8}$ ($n$=3,387) — **155×** — because at small $n$ an
   accepted tree is many cheap *attempts* (Python overhead) and at large $n$ the vectorised per-event
   cost dominates. The mean, set by the small-$n$ points, inflated the $n$=27,224 projection **~36×,
   enough to flip a verdict**. Replaced by a two-term fit, seconds = $c_1\cdot$attempts +
   $c_2\cdot$events. ⭐ The fix validates itself: $c_2$ = 3.47e-8 vs 3.83e-8 s fitted independently
   on regimes differing 625× in $\rho$.
7. **The verdict thresholds compared core-hours to a WALLTIME cap.** Total core-hours is a budget
   question; the atomic unit is the feasibility question. This is what changed the answer.

**⚑ Storage, measured.** ~**12 bytes per tip** compressed, so a full Park-scale library at $R$=100 is
~120 MB per configuration — a non-issue. Attempts are **independently seeded**, so an accepted tree
replays from (seed, attempt index) in one attempt: verified **bit-identical**, 55× cheaper at
$n$=1,024 and ~4,100× at Subclone scale. ⚠ Store **branch lengths, not node times**: float32 times
differenced give ~9% error on the shortest measured branch ($1.4\times10^{-6}T$) by cancellation,
while a branch length itself is safe in float32 to $3.6\times10^{-8}$.

**⇒ NEXT:** $R$ (now that timing exists), the tree library (proposed, unapproved), then the editing
layer. ⚠ Clone sizes still lack the paper's per-cell tape filter — quote the projection as an
over-estimate until it is applied.


## 2026-09-21/22 — session 15: the tree library built

**⭐ Design change, Justin's call: stock the RANGE of clone sizes, not Park's clone list.** Initial
alone has 2,544 clones, nearly all tiny. An arm is reassembled later by drawing, for each real clone
of size $n$, the stocked tree nearest to $n$. ⚠ Range is what we stock, **distribution is what we
draw** — the statistics this feeds are strongly clone-size dependent (best-$k$ inverts with clone
size; the clone floor was monotone 4/4), so averaging over the grid would destroy the comparison.
⚑ Refinement the instruction implied: **97.1% of Park clones are $\le$64 cells** (median 8), and
stocking every integer size there costs **1.6 core-h**, so substitution is now EXACT for 97% of
clones rather than up to 34% off.

**Built.** `04_tree_library.py` + `05_submit_library.sh`. Grid: 20 log-spaced sizes 2–11,081 pinning
the five observed arm maxima, plus every integer 2–64 · $\theta\in\{0.3\ldots0.7\}$ ·
$\rho\in\{0.25,0.10\}$ everywhere and $\{0.01,0.002\}$ capped at the mouse size range · $R$=20.
**29,640 trees, ZERO structure faults, 94 MB.** Each tree stores `parent` int32 + **branch lengths**
float32 (not node times — float32 differencing costs ~9% on the shortest branch), seed + accepting
attempt index (replay verified **bit-identical**), a hash, and edit-free summaries (tree length, B1,
LTT). ⚠ Prefix-clade-size-by-depth is deliberately NOT computed — it needs the editing layer.

**⭐⭐ THE FINDING: $\rho$ dominates $\theta$ by 3–5× on coalescent depth.** Median coalescent
depth (fraction of $T$ by which half the lineages exist; larger = shallower tree), at matched $n$:

| | span over $\rho$ 0.25→0.002 | span over $\theta$ 0.3→0.7 |
|---|---|---|
| $n$=63 | **+0.338** | +0.082 to +0.111 |
| $n$=3,387 | **+0.268** | +0.051 to +0.062 |

Monotone in the predicted direction in **20/20** $\theta$ rows and **5/5** $\rho$ comparisons — the
pull of the present, measured. ⇒ **The unknown I could not resolve from the paper (mouse $\rho$)
matters several times more than the one I derived from growth arithmetic ($\theta$).** That sharpens
the ask to Jihye Park: total viable cells per dissociation, or tumour mass, per organ at day 45.
⚑ The $\theta$ effect also SHRINKS with clone size (0.094 → 0.051 from $n$=63 to 3,387), so small
clones are the more informative ones about turnover. ⚠ On this one summary only; the real comparison
runs through prefix clades and inherits the editing layer's noise.

**⚠⚠ DEFECT 8 — the cost model was fitted at turnover 0.3 and applied to 0.7.** `03`'s `project()`
filters on `turnover == 0.3`. Measured on this run, actual/predicted rises monotonically with
turnover — **median 0.79 at $\theta$=0.3, 1.27 at 0.7, tail to 4.12×** — because total nodes
$\approx 2N(T)/(1-\theta)$ is 2.9× $N(T)$ at 0.3 but 6.7× at 0.7, and those extra nodes go through
the PYTHON genealogy loop (~1 µs/event) not the vectorised pass-1 (~38 ns/event). Aggregate was fine
(396 core-h actual vs 339 predicted, 1.17×); the **tail** hit the 12 h walltime on **4 of 120 tasks**,
losing 12 of 1,490 cells. Backfilled via a new `--only` flag at 17× walltime margin. ⇒ size
high-turnover work generously; the caveat is recorded at the top of `04`.

**⇒ NEXT:** the editing layer, then fit $\theta$ (and $\rho$) jointly against clade-size-by-depth.


## 2026-09-22 — session 15 (cont.): library complete, TreeSim read, grid extended

**✅ Base library COMPLETE**: 1,490/1,490 cells, **29,780 trees, ZERO structure faults**, 97 MB
(gitignored). ⚠ Three cells under-filled at the most expensive corners — (3387, 0.002, 0.7) 18/20,
(3387, 0.01, 0.6) 8/20, (6237, 0.1, 0.7) 14/20 — costing 20 trees of 29,800 (0.07%). All three sit
at **high turnover, where the $\theta$ signal is largest**, so at $R$=8 the se on that cell is ~1.6×
wider. Top-up is ~30 core-h and needs a `--rep-offset` to resume without duplicating.

**⭐ TreeSim source read** — full write-up at `notes/sciphy_notes.md` **§S3.5**. It is route (c)
exactly (iid times from the inverse CDF + uniform leaf joining); it uses the $\rho$-rescaling
§S3.3.4 called unsimulable and lets $\mu_1$ go negative, which **vindicates that note's reasoning
while correcting its caution**; and its *default* sampling path is a deterministic $n/\rho$
approximation rather than true $\rho$-sampling.

**⇒ GRID EXTENDED, two arrays in flight (launched 2026-09-22):**
- `14228126` — **$\theta=0$** across the existing $\rho$ grid, 1,480 trees, 8.8 core-h. This is the
  **Yule reference** that makes the differenced LTT computable.
- `14228127` — $\rho$ extended downward to **{0.05, 0.02, 0.0005}**, all six $\theta$, 6,120 trees,
  212 core-h. Motivated by SciPhy's own finding (§S3.5 / paper p.4) that a nominal
  sequenced/population ratio **over-stated the effective sampling proportion by 4–16×** when tested
  against data. ⇒ **treat every nominal $\rho$ as an upper bound**, including Park Initial's 0.24.

⚠ **I trimmed job B rather than submit what I proposed.** The full version was **1,303 core-h**,
~4× the whole library. Capping $\rho$=0.0005 at $n\le1{,}112$ and $\rho$=0.02 at $n\le3{,}387$ gives
212 core-h, a 5× saving, justified by measurement not convenience: the $\theta$ effect **shrinks**
with clone size (+0.094 at $n$=63 vs +0.051 at $n$=3,387), so the large-$n$/tiny-$\rho$ corner costs
$n^2/\rho$ and buys the weakest signal.

**Why the Yule difference.** Our LTT cannot show the pull of the present directly: conditioning pins
$L(T)=n$, so the curve saturates and the tip slope reads 4.94 against a true $b$ of 13.59 (the deep
slope recovers $r$ to 3%, so the theory's other half is confirmed). Differencing
$\Delta(t)=\log L_\theta(t)-\log L_0(t)$ at matched $n$ and $\rho$ cancels the saturation, because
both curves are pinned at the same endpoints. ⭐ Held at fixed $\rho$ it isolates $\theta$, so
comparing $\Delta$ across $\rho$ answers the question that gates the editing layer: **does turnover
survive at the mouse arms' capture fraction, or must $\theta$ be imported rather than fitted?**
At $\rho$=0.002 the tip slope already collapses to ~0.1, so the provisional answer is "barely".

**⇒ NEXT:** (1) read the two arrays; (2) compute the Yule-differenced LTT across all $\rho$;
(3) the editing layer. ⚠ Still owed to Jihye Park: **total viable cells per dissociation, or tumour
mass, per organ at day 45** — the only thing that collapses the mouse $\rho$ axis to a number.


## 2026-09-22/23 — session 16: figures, a LaTeX write-up, and what the trees record

**Both extension arrays COMPLETE, zero structure faults:** `14228126` ($\theta=0$ reference,
24/24) and `14228127` ($\rho\in\{0.05,0.02,0.0005\}$, 140/140; tail tasks 1.4–2.6× over
prediction). Library now **1,870 cells / 37,380 trees**, only the three known high-turnover
under-fills.

**Built:** `src/10_fig_method.py` (Fig S1 — one tree through full process → capture →
reconstruction; conditioning by rejection; library inventory) and `src/11_fig_pull_present.py`
(Fig S3 — the pull of the present). **Write-up** `analyses/2026-09_simulator/writeup/simulator_figures.tex`
holds every defining equation of the tree layer, one section per figure; Justin edits it directly.
⭐ **New closed form, verified against 40,000 attempts:** given $K\ge1$ the capture count is
geometric with $\beta'=\rho\beta/[1-\beta(1-\rho)]$ (worst of 59 cells 2.6 se; reproduces the
recorded 32.1 attempts/tree).

**Scope decisions (Justin's):** validation figures (S2) not needed. A closed-form-vs-library test
and a matched-pair test of $\theta$–$\rho$ confounding (16 matched cell pairs exist in the library)
were proposed and **declined** in favour of a plain illustration. The Yule-differenced LTT (S5)
is **deprioritised**: turnover inference is not a central aim.

**Fig S3, descriptive only** ($n$=63, 20 trees/line; tip rate = $d\ln L/dt$ over the last 10% of
$T$, per lineage per unit $T$, baseline 4.0 at $\theta$=0, $\rho$=1): turnover raises it to 7.5
($\theta$=0.5) and 10.2 (0.7) at complete capture — the pull of the present; capture reverses it,
7.5 → 3.2 → 0.49 → 0.008 at $\rho$ = 1 / 0.25 / 0.02 / 0.002 ($\theta$=0.5).
⚠ **My reading-rule prediction for panel (c) was wrong**: the $\theta$ lines do not bunch at low
$\rho$ — turnover changes the curve's *shape* at $\rho$=1 and *shifts it later* at $\rho$=0.002, the
same direction as raising $\rho$. ⚠ Fixed $n$ and $T$ mean lowering $\rho$ also raises $b$ (8.3 →
20.7), so (b) compares the same observed clone under different capture, not capture at fixed rates.

**⭐ Framing (agreed): $L(t)$ = independent records of time $t$.** The LTT curve is the recorder's
sampling depth over time. Precision of any $\xi_i(t)$ estimate follows $L(t)$ not $n$; naive
pooling weights lineages by clade size; and **survivorship** — deep time seen only through survivors
— becomes genuine bias if the signal affects fitness (not representable in the current simulator).
Hypothesis for the editing layer: tape saturation biases the recorder towards early events, so the
best-recorded window sits between the tree's thin early stretch and the tape's full late one.

**⚠ Corrections to the record (none moves a scientific number):** (1) 72,000 distinct validation
trees, not 84,000 (a seed-identical configuration counted twice); (2) check A ran only at $n$=64,
$\rho$=0.5, so the count law is untested at Park scale; (3) the attempts envelope $2.7n/(1-\alpha)$
is asymptotic — exact $\approx ne^{s}/s^2$, 1.65× higher at $\theta$=0.7, which plausibly explains
most of defect 8's turnover trend (untested); (4) my in-discussion claim that the textbook upturn is
never visible in the library was wrong for trees conditioned on $n$; (5) pruning-load range is
2.9–65.2, not 3.4–65.2. Full list in the simulator README "Session 16".

**⇒ NEXT:** the editing layer. ⚠ Still owed to Jihye Park: total viable cells or tumour mass per
organ at day 45 — now also a discussion item for the PI (Fig S3c).


## 2026-09-23/24 — session 17: the SciPhy simulator read at source; the time-varying model derived; a proposal that precedes the editing layer

**No compute. Reading, derivation, and one proposal awaiting approval.** Full theory in
`notes/sciphy_notes.md` **§S4**; the proposal itself in `analyses/2026-09_simulator/CLAUDE.md`
under "PROPOSAL (2026-09-24)".

**Both SciPhy repos cloned and read** (scratchpad, not committed): `azwaans/SciPhy` (package) and
`seidels/sciphy-materials` (analysis). Four corrections to §S3.1–S3.2, all recorded as §S4.0:
1. ⚠ **The tape-loss simulation is in NEITHER repo.** One simulation class, no loss of any kind;
   `supplemental_figures/` covers supp. figs 1–14 while the sparsity figures are 23–26. ⇒ the row-A6
   result has no released implementation and no reference for us to check against.
2. ⚠ **Their simulator cannot vary rates across branches** — no `branchRateModel` input; the
   `<branchRateModel>` element in their own simulation XML is inert. Their *likelihood* does honour
   one. Rows A1/A2/A8 are unreachable in their framework by construction.
3. ⚠ **One tape per simulation object** (`numberOfTargets = 1; //TODO`). Tape independence is
   structural in their simulator, not a relaxable assumption.
4. ⚑ Validation trees come from `bdmmprime` at $b$=0.8, $\delta$=0.2, $T$=25, **$\rho=3\times10^{-5}$**
   — 27× smaller than the $8\times10^{-4}$ we inherited from their HEK293T constant. TreeSim is only
   the comparator.
5. ⭐ **The skyline+OU machinery is already in their stack, pointed at the tree**
   (`BirthDeathSkylineModel` + `bdsky.OUPrior` on piecewise-constant $b,\delta$) while the clock stays
   13 strict per-tape clocks. Moving that prior onto $\lambda(t)$ is precedented, not novel.

**⭐⭐ The time-varying model derived and recorded (§S4.1–S4.6).** In $\Lambda$-time
$\tau=\Lambda(t)$ the recorder is *exactly* SciPhy's model, so epochs, cell-state transitions and
branch endpoints are all just knots in $\Lambda$. The conditional-uniformity theorem derived from
scratch ($\lambda$ cancels under a constant rate; under $\lambda(t)$ it survives as the normalised
intensity, so times are order statistics of draws from $\lambda(u)/\mu$). ⭐ The likelihood survives:
with piecewise-constant $(\lambda,\xi)$ an observed suffix is cut into contiguous per-epoch blocks
and the transition probability is an $O(N^2K)$ forward recursion, with the prefix/lcp structure and
the Eq. 9 intersection untouched. Lost: time-homogeneity, so caching must rekey on the interval.

**⭐ Route (ii) beats route (i), correcting my own recommendation of the previous day.** The first
$c=N-|a|\le6$ jump times are partial sums of iid Exp(1), so the sampler draws **exactly $c$**
variates, comes out sorted by construction, wastes nothing at the saturation wall, and still
vectorises over tapes. Route (i) (Poisson count → uniforms → sort → truncate) has an unbounded draw
count. Keep (i) only as the independent cross-check. ⚠ I had called (i) "the fast one".

**⚠⚠ Painting states onto the tree library is exact only if the state is fitness-neutral.** If a
state changes $b$ or $\delta$, the reconstructed tree is conditioned on survival and capture and its
lineages are enriched for winners, so a forward-drawn state path on a single-type tree is wrong.
Proliferative states — Justin's actual case — need a multi-type birth–death in the *tree* layer.
⭐ The two-pass optimisation survives: the count trajectory becomes a vector and the lineage an event
lands on is uniform *within its type*.

**⭐ Derived but NOT verified: the homoplasy quantity under time-varying $\xi$** is
$\langle\xi(t_1),\xi(t_2)\rangle$, not $q$. For independent write times this averages to $\bar q$, the
$q$ of the time-averaged composition — i.e. **the pooled $q\approx0.0170$ is the right input** — while
$\mathbb E[q(t)]\ge\bar q$ by Jensen, so averaging instantaneous skew over-states homoplasy. But
collisions happen at the *same site index*, and same-index writes happened at similar times, pushing
the quantity up toward $\mathbb E[q(t)]$ ⇒ **the per-site $q$ is correct, not the pooled $q$**, which
derives the README's existing recommendation instead of asserting it. ⚠ Jensen needs the
**edit-weighted** mean over sites; the direction holds 5/5 on an *unweighted* mean of the recorded
per-site table (gaps 0.9–13.0% of pooled $q$) but the weighted version has not been computed. **Do
not quote.**

**⚠⚠ Two confounds named for $\lambda(t)$ inference (§S4.7).** (i) §2a.3's fixed-$T$ + ultrametricity
argument kills a *global* rescaling but not a *local* trade: "few edits early" reads equally as
"$\lambda_0$ low early" or "coalescences later than assumed", and Fig S3 showed both higher $\theta$
and higher $\rho$ push branchings later ⇒ **the early shape of $\hat\lambda_0(t)$ is confounded with
$(\theta,\rho)$**, and mouse $\rho$ is the number we lack. Testable on the existing library.
(ii) A state that changes proliferation plausibly changes editing rate through the same mechanism
(SAMHD1/dNTP supply is cell-cycle linked), so $\lambda$ and $b$ may be coupled by **biology**. The
underlying empirical question: **is editing per unit time or per division?**

**⭐⭐ Justin raised the information worry — ~30 tapes, 6 sites — and it splits in two.**
(A) *Population* $\xi(t)$ is over-determined: every edit in every cell is an independent draw,
$\approx1.4\times10^6$ draws at $n_{\rm cells}=10^4$, $k=30$, mean fill 4.5/6. (B) *Per-lineage* state
paths are budget-limited: a branch carries $k$ independent records, not $mk$, so
$m=k(1-d)\Delta U$ edits, and evidence is the Poisson KL
$m[p_1\ln(p_1/p_0)-(p_1-p_0)]$ nats. **The worry is entirely about (B).**
⭐ Hard ceiling for the design sweep: a cell records at most $kN$ symbols ever — 180 at $k$=30, $N$=6 —
of which $\le$30% may go to signal without swamping lineage. **~50 signal symbols per cell, total.**

**⇒ PROPOSAL, awaiting approval (Justin asked for it written up before building).** Two closed-form
calculations, no simulator, no tree: **(a) temporal rank** — SVD of the $N\times G$ Beta/Gamma kernel
mapping the signal history in $\Lambda$-time to the $N$ observed per-site compositions, giving the
number of independent temporal features the recorder can carry; **(b) per-branch evidence** — the
Poisson KL above, over a grid of $k$, $\Delta$, dropout and fold-change. Both are **upper bounds**
(they credit the site index with $\Lambda$-time localisation and never ask whether $\Lambda$-time can
be converted to calendar time), so **only a negative result is decisive**. Scripts `src/12`, `src/13`;
seconds on one core. Tables, reading rules and the abandon criterion are in the analysis CLAUDE.md.

**⇒ NEXT:** Justin's decision on the proposal; then the editing layer, built on route (ii) in
$\Lambda$-time with edit times carried from the start. ⚠ Still owed to Jihye Park: total viable cells
or tumour mass per organ at day 45.

## 2026-09-24 — session 17 (cont.): the information-budget proposal reviewed and replaced; switch detectability measured

`analyses/2026-09_simulator`, README "Session 17 (cont.)"; `src/12_switch_evidence.py` (job
14592174, 6 min 21 s, 0.37 GB), `src/13_fig_switch_evidence.py`, Fig S4a/b.

**⚠⚠ The 2026-09-24 information-budget proposal was reviewed at Justin's request and NEVER RUN.**
Four defects: (b)'s mock never stated $p_0,p_1$ and back-solves to $p_1=0.20$ in two columns but
0.24 in the third, which moves the $k=30$, 24× call across the 3-nat line (3.36 vs 2.80 nats);
(b) scored a branch in isolation, which is not a bound, so "only a negative is decisive" failed for
it; (a) was called a lower bound in one section and an upper bound in the next; and (a)'s
row-normalised kernel gives $\sigma_i\propto1/\sqrt G$, so $R$ would move with the grid by
construction. Two slips of mine in the review, corrected on the record: the on-direction KL, not the
lower of the two, governs detection; and a single-lineage short switch is well below the *searched*
bar, not "on the line".

**Replacement, approved (Justin added a $p_1$ scan, $n=8$, and $\rho$ to 0.8):** a switch turns on at
a point on the tree, is inherited, lasts $\Lambda_e$ edits/tape; expected evidence
$\mathcal I=k(1-d)\sum_bW_b\,\mathrm{KL}(\bar p_b\|p_0)$ nats with edits placed only to their branch
(timing-known as the upper bound); callable ⇔ $\mathcal I\ge3+\ln H$ (7.1–12.7 nats). 30 $(n,\rho)$
settings × 20 trees × 1,000 switch locations. ✅ Closed form matches the realised LLR on simulated
tapes, worst $|z|=2.43$ over 36 comparisons.

**Result (k = 30, p₁ = 0.3, branch-only; ranges over the 30 settings).** Fraction of all switch
locations callable: **0** at 0.25 edits/tape; **≤1.4%** at 0.5; **9–36%** (24×) at 1; **23–63%** (24×)
and 20–58% (15×) at 2; **≤6%** for 2-fold at any duration. Decisive negative not triggered; positive
bar (50%) met only for 2-edit switches in some settings. ⇒ **marginal, duration-driven.**
⚠ **Found after the run:** the metric weights switch locations by tree length, and 43–92% of that
length sits in the last 30% of the experiment, where almost nothing is callable. Read by start time,
2-edit ≥15× switches starting in the **first 60%** are callable in **≥89% of locations in every
setting**; those in the last 20% in ≤22–31%. Both readings recorded; the statistic was not changed.
Also: $m^*$ = **2–5 descendant cells**; branch-only keeps **83–97%** of timing-known at 2 edits (tree
side not the bottleneck); $k$ for half callable is **88–176** at 0.5 edits/tape; $p_1$ 0.05→0.3 is a
~10× lever; knowing the clade in advance (3 nats, no search) lifts 1-edit 24× from 9–36% to 51–77%.

**⇒ NEXT (Justin, 2026-09-24): back to building the simulator** — the editing layer (route ii,
$\Lambda$-time, edit times carried), then a fitness-neutral state layer validated on the regime Fig S4
calls recoverable.

## 2026-09-24 — session 17 (cont. 2): the editing layer specified; a proposal awaits approval

`analyses/2026-09_simulator/CLAUDE.md`, "PROPOSAL (2026-09-24c)"; theory `notes/sciphy_notes.md`
**§S4.9** (new). **No compute run in this part of the session; `src/14` and `src/15` do not exist.**
Written after Justin asked for the mathematics of each piece to be explained — intuition first, then
the equations — before any code, so that the remaining design decisions could be made with the
reasoning finished rather than after the numbers arrived.

**What the proposal covers.** The generator only: decorate library trees with sequential edits in
$\Lambda$-time by route (ii), with a time-varying composition $\xi(t)$ and rate $\lambda_0(t)$ in
from the start, plus its validation against four closed forms. The first scientific run off it
(rung 0's homoplasy floor, or the state layer) returns as a separate proposal. Cost is seconds to
minutes on one core, 4 G.

**⭐ New in §S4.9, derived this session.**
1. **The exact inverse of a piecewise-constant $\Lambda$.** With knots $\kappa_g$, levels $\omega_g$
   and cumulative weights $W_g$, $\Lambda_z$ is a line inside each epoch, so
   $\Lambda_z^{-1}(\tau)=\kappa_{g-1}+(\tau-r_z\Lambda_TW_{g-1})/(r_z\Lambda_T\omega_g)$ after one
   `searchsorted` — no root-finding. ⚑ A zero-rate window ($\omega_g=0$, e.g. a Dox-gated pause)
   needs **no special case**: it occupies an empty interval in $\Lambda$-time and the lookup can
   never land inside it.
2. **The channel construction and its budget.** Each symbol belongs to exactly one channel; sampling
   factorises as channel-then-symbol; $\sum_ap_a(t)\lesssim0.3$ is the coupling, so **a second
   recorder does not get its own capacity** — it splits the same share or eats the lineage channel.
3. ⭐ **Homoplasy with a signal channel — DERIVED, NOT VERIFIED, do not quote.** With $\xi^{(a)}$ and
   $\xi^L$ fixed and only the shares moving,
   $\langle\xi(t_1),\xi(t_2)\rangle=\sum_ap_a(t_1)p_a(t_2)q_a+(1-\sum_ap_a(t_1))(1-\sum_ap_a(t_2))q_L$.
   With one signal symbol ($q_a=1$) at $p=0.3$ against Park's $q_L\approx0.0170$ the instantaneous
   $q$ is $\approx0.098$ — **~6× Park's measured $q$**, effective alphabet $1/q$ falling ~57 → ~10.
   Check E of the proposal is what would verify it, on the realised $(t_1,t_2)$ pairs.
4. **What the validation can and cannot see.** ⚠ The depth law is **tree-blind** (it depends only on
   elapsed $\Lambda$), so it cannot detect an edit assigned to the wrong lineage; the per-slot
   composition check is **the only one that sees edit order**, and only has teeth under a
   time-varying $\xi$; the inherited prefix and the collision rate are the only checks on the joint.
   ⇒ the abandon criterion is *B fails under time-varying $\xi$ while passing under constant $\xi$*,
   which would mean §S4.2's queue-vs-bag ordering result is wrong and needs re-deriving, not patching.
5. ⚠⚠ **Piecewise-constant $\lambda_0$ and an eventual posterior** (§S4.9.6): each $\omega_g$ is an
   epoch *average*, so resolution is set by knot placement, not by the data; many epochs give weak,
   anti-correlated estimates that need a smoothing prior, so a sharp change returns as a ramp; and
   **validation can flatter us if the generator's knots match the inference's** — carry that into the
   state layer's validation design.

**⚠ One decision is genuinely open: $\Lambda_{\rm pre}$**, editing that happened before the clone
founder. It is exposed with default 0 (tapes empty at founding). Whether Park's tapes were already
editing before clone founding is **not settled in these notes and has not been checked against the
paper**; it is irrelevant to the design sweep, where the start of recording defines the simulated
experiment, but not to Park adjudication, where a pre-clone prefix consumes slots while carrying no
within-clone lineage information.

**⇒ NEXT:** Justin's decision on the proposal; then `src/14` + `src/15`, then the fitness-neutral
state layer targeted at the regime Fig S4 calls recoverable.

## 2026-09-27 — session 18: the editing layer built and validated

`analyses/2026-09_simulator`, README "Session 18"; `src/14_editing.py` (generator),
`src/15_validate_editing.py` (validation, job 15236481, 1 min 56 s, 0.11 GB),
`results/validate_editing.json`. Approved by Justin ("PROPOSAL (2026-09-24c)") with
**$\Lambda_{\rm pre}=0$ — tapes empty at the clone founder; Park revisited later.**

**Built.** Route (ii) on library trees in $\Lambda$-time, parents before children, vectorised over
tapes; route (i) as the second implementation; the exact inverse of a piecewise-constant
$\lambda_0$; the channel partition, channel-then-symbol; per-tape speeds; edits stored per branch
and tapes assembled from that record alone. $\xi^L$ = Park's three mouse arms pooled by edit count,
113 symbols, $q_L=0.01664$ (values only, never sequences).

**✅ PASS against the reading rule fixed in the proposal** (worst $|z|\le3$ over every tested cell,
zero hard-assertion violations): **219 cells, 0 excluded, worst $|z|=2.67$, none above 3** (0.59
expected by chance), **0 violations in $1.9\times10^8$ hard-assertion comparisons**, storage round
trip identical. 200 trees at $n=210$ across $\rho$ 0.0005–0.25 and $\theta$ 0.3/0.7; three
configurations (constant; time-varying with a zero-rate window and a switching signal share;
spread per-tape speeds).
⭐ **The order check had teeth and passed**: under the time-varying setting depth-6 tapes carry the
signal symbol in 3.2 → 20.6 → 15.6% of slots, tracked to ~0.001 ⇒ §S4.2's ordering holds and the
abandon criterion was not triggered.
⭐ **§S4.9.4 is VERIFIED**: two writes in the on-window ($p=0.30$, one signal symbol) collide at
**0.0976 vs 0.0982 predicted** — $q$ 5.9× $q_L$, effective alphabet 60 → 10. A property of the model,
not of ENGRAM data.

**⚠⚠ A defect in my own validation design, caught in the 20-tree smoke run and disclosed.** Check
E over random tip pairs tripped at $|z|=4.30$. Cause: most tip pairs compare the *same two edits*
(a slot written below the LCA is shared by every tip beneath it), so per tree E rests on a handful of
independent rare events and its t-statistic is uncalibrated; its minimum-count rule overstated the
information ~11× (115,828 vs 10,111). Fix: **E_u**, the same statistic over unique comparisons keyed
by (origin branch of each edit, tape), added **with the verdict's scope widened to include it
before the 200-tree run**. Both are unbiased; **E as proposed also passed at 200 trees** (worst
1.58), so the trip was small-sample, not a generator defect. ⚑ General lesson recorded in §S4.9.5:
*a cell-level comparison of edits is redundant wherever the cells share the edit* — but B must NOT be
deduplicated, since its closed form is per tip. Also added: **A_r**, exercising per-tape speeds that
the $r\equiv1$ runs never touch.
⚠ The yardstick is ~10% generous: the half-split null has SD 0.90 over 219 cells (worst 2.25), so the
$|z|$ values are if anything ~10% small.

**Cost.** 0.05 s/tree at $n=210$, $k=30$; 0.45 s at $n=1{,}976$ (+0.09 s assembly); 0.11 GB. Editing is
not the expensive layer.

**⇒ NEXT (order is Justin's call):** the fitness-neutral state layer — Fig S4's recommendation — and
the dropout layer (rung 1); each returns as its own proposal. No scientific run has been made off the
editing layer yet.

## 2026-09-28 — session 19: Fig S5, the editing layer illustrated

`analyses/2026-09_simulator`, README "Session 19"; `src/16_fig_editing.py`, `figures/figS5{a,b,c}`,
`results/figS5_numbers.json`. Justin chose panels a–c; **d (collision probability against signal
share) is deferred to a fuller homoplasy test.** Illustrations with the closed form drawn over the
simulated points, not tests; 200 library trees of 210 cells, 30 tapes, $\Lambda_T=5.5$.

- **S5a** — one 8-cell tree, 3 tapes per cell, each edit shaded by how many cells share it: the
  stem's edits fill slots 1–2 in every cell, later branches add private suffixes.
- **S5b** — shared slots against split time, one comparison per (internal node, tape). All 20 bins
  within $|z|\le1.04$ of the full expectation (inherited depth plus chance matches, the latter at
  most 0.017 slots). ⚠ **Corrected after the first render:** the inherited depth alone, drawn at
  bin centres, sat below the points in 19 of 20 bins (by ~0.01–0.03 slots) — late-skewed splits
  within a bin plus the omitted chance matches; a drawing fix, not a generator defect.
- **S5c** — a pulse (0.02 → 0.30 → 0.02, on 0.4–0.7) at constant rate, read from full tapes (47%):
  signal share by slot 2.8 → 16.8 → 11.8%, within $|z|\le1.21$ of the prediction. Each slot averages
  the signal over a wide write window, so a 30% pulse returns as at most ~17% — blurred, not lost.

⚠⚠ **A prediction of mine was WRONG and is recorded:** I said the shared-slot curve hits the 6-slot
ceiling past ~0.7 of the experiment. It does not — cells splitting at harvest share 4.8 slots; the
curve's slope $\Lambda_T P(\mathrm{Poisson}(\Lambda_Tt)\le5)$ falls from 5.5 to 2.9 slots per unit time
by harvest. Saturation halves the late recording rate; it does not stop it. How much of Fig S4b's
late collapse it accounts for, against truncation and terminal branches, remains unapportioned.

**⇒ NEXT (Justin's call on order):** the fitness-neutral state layer and the dropout layer, each as
its own proposal; panel d with the homoplasy test.

**Session 19, cont. — S5d added at Justin's request: the editing rate programmed over time.** The
validation's pause-and-burst schedule (6.47 / 0 / 8.63 / 4.31 edits per tape per experiment on
0–0.25 / 0.25–0.35 / 0.35–0.6 / 0.6–1). The realised rate — edits per bin divided by tape-time spent
*open* — sits on the programmed step: 0 edits in the pause; over the 36 bins with editing $z$ has
mean 0.17, SD 1.00, worst 2.83 (chance ~16% for a maximum that large). Divided by *all* tape-time it
sags as tapes fill though the rate holds (8.48 → 7.17 in the burst, 3.48 → 2.31 late). Filled slots
along lineages stay within $|z|\le1.1$ of $\mathbb E[\min(\mathrm{Poisson}(\Lambda(t)),6)]$, flat at
1.62 through the pause. ⚠ True edit times are used: the panel shows the rate can be *imposed*, not
*recovered* from sequenced tapes — that is item 3, with §S4.7's $(\theta,\rho)$ confound. The
collision-vs-signal-share curve keeps its deferral to the homoplasy figure.

**Session 19, cont. 2 — the editing layer written up.** `writeup/editing_layer.tex`, `\input` from
`simulator_figures.tex` (now "The tree and editing layers…", 24 pages, clean `pdflatex` ×2). Model and
equations (recorder; the three-factor rate and $\Lambda$-time; the exact inverse of a
piecewise-constant $\lambda_0$, with a zero-rate pause needing no special case; the route-(ii) sampler
step by step, including why $c\le6$ draws suffice and why $\mu$ is an expectation and not a ceiling;
channels and the $\sum_a p_a\lesssim0.3$ budget; eq. for the collision probability; storage; the four
closed forms A/B/D/E with their blind spots), then validation, then Fig S5 a–d with full captions.
⚠ Kept modular so the tree-layer document is untouched apart from three preamble lines and the
`\input`. ⚠ An earlier attempt at this write-up was interrupted mid-edit and the file was reverted to
its committed state first, so nothing from that attempt survives.

**Session 19, cont. 3 — write-up clarifications (Justin's questions).** Two confusions worth
recording because both are easy to repeat. (i) "$\lambda_0$ averages to 1" and "$\lambda_0$
integrates to 1" are the same condition **only because time runs over $[0,1]$**; at $T\ne1$ they
differ by a factor $T$ and the integral is the binding one. (ii) **$\lambda_0$ is not bounded by 1** —
it is a relative rate, and the normalisation fixes the area, not the height: the Fig S5d burst runs at
$\lambda_0=1.57$ (fast but short) against a final phase at $0.78$ (slow but long). The quantity that
does run 0 → 1 is $W(t)$, the fraction of total editing spent by time $t$. Also stated explicitly:
**$\Lambda_T$ is an input**, fixed before a run at 5.5 from the mouse arms' measured 5.39–5.69 edits
per tape, and never inferred by the simulator; $\Lambda_T$ sets how much editing happens, $\lambda_0$
sets when, $r_z$ sets how one tape compares with the average.
⚠ `figures/figA_method.png` is left UNTRACKED: it is the output of the never-committed first draft of
`src/10` (README Session 16 — unconnected panel 3, wrong capture rule), superseded by
`figS1a_forward.png` and referenced by nothing.

## 2026-09-29 — session 20: the dropout layer, rung 1, proposed (no compute)

Justin chose **rung 1 before the state layer**. Proposal: `analyses/2026-09_simulator/CLAUDE.md`,
"PROPOSAL (2026-09-29)" — build (`src/17_dropout.py`) and validation (`src/18`) only, all dropout
parameters synthetic. Rung 1 = logit-additive technical missingness $\sigma(\alpha_c+\beta_z)$,
independent of the tree given the tape; a **two-class shared-locus latent** coupling recovery to
editing speed (the Fig 3d threshold: 15% of Mouse1 tapes, depth 3.58 vs 4.86); depth 0 folded into
missing by `23`'s `ABSENT` rule; Park's QC and ClonalBC filters; caches written in `23`/`44`'s formats
so `73`/`74`/`77` run on simulated data unchanged.

⚠⚠ **A confound found while writing it — derived, NOT measured on Park.** Depth-0 censoring alone
makes *observed* missingness heritable: an unedited tape is inherited, so for two tips splitting at
$t_a$, $\mathrm{Cov}(O,O'\mid t_a)=(1-\bar p_z)^2[e^{-\mu_z(2-W(t_a))}-e^{-2\mu_z}]$, $\mu_z$ = the
tape's total expected edits. Closed form checked by Monte Carlo on a two-tip toy ($|z|\le0.87$, 4
settings). The session-13 note ("up to a quarter of Initial's apparent dropout may be unedited tape")
treated censoring as a **marginal** bias for fitting; this is its **joint** consequence, and the
disjoint tape split does not defeat it. Hand arithmetic (illustration, do not quote): sister
covariance ≤0.004 at the mice's $\mu\approx5.5$, ≈0.035 at Initial's 2.87, more on slow tapes.
**Bears on the Pre-TX heritable-silencing numbers** (variogram +0.2618, ladder +4.59 / $Q$ 7.1%,
unanimity 9.77×, 2,019 events); direction = inflation only; magnitude unknown and conditional on
$\Lambda_{\rm pre}$. Whether it moves or overturns anything is what the first run off rung 1 — the
negative control, censoring off vs on — is for. Mice essentially unaffected except their slowest
tapes.

**Session 20, cont. (2026-09-30) — rung 1 built; validation failed by rule; follow-up says chance.**
Approved with amendments (T3 dropped; `.npz` export; two-class latent with the AVERAGE tape's speed
held at 1; $\bar p$ solved per panel; fixtures ≠ science grid; library gated on PASS). `src/17`–`21`.
`18` at 200 trees: seed 1 one trip (RERUN), seed 2 two trips (**FAIL**); 0 hard violations both.
⚠⚠ Defect in my check set, not the generator: F4o duplicates F4t where censoring is rare (z corr
0.98–1.00), so the two trips were one; one unexplained excess (F4o SLOW 10/10 bins +). Follow-up
`21` (approved): pooled cells, new F4d (both relatives unedited vs $e^{-\mu(2-W)}$), 840 trees × 5
panels — **worst pooled |z| 0.64, NO DEFECT**; seed 2's panel replayed: z +1.29, excess 3× smaller ⇒
chance. ⭐ The inherited-censoring covariance is now verified in the generator at pooled precision
(SLOW F4d −0.00016 ± 0.00024 against 0.0986). NEXT: `18` at a third seed with F4o counted only in
SLOW/CIS — Justin's call — then the library.
`18` re-run at seed 2102026 with Justin's amended scoring (pooled F4 cells; F4o only in SLOW/CIS;
validation code only): **PASS**, 216 cells, worst |z| 2.98, 0 hard violations; one secondary F4t
CIS bin at 3.10 disclosed. Library array 15683089 launched.
Library array 15683089 **complete**: 30/30 tasks, 180 files, 27,000 datasets, 1.9 GB (gitignored),
0 assertion violations; realised − target technical missingness mean ≈ 0 at every $n$ (SD 0.0046 at
$n$=25 → 0.0005 at 1,976). `73`/`74`/`77` run on an exported simulated arm via `--resdir`/`--thr`
(smoke only, no numbers kept; ⚠ caches must live on `/data1`, `/tmp` is login-node-local).
Theory written up as `notes/sciphy_notes.md` **§S5**. Committed `348d0ce`.

## 2026-10-01 — session 21: dropout rung 2 (heritable silencing) proposed, revised, built, validated

Proposal written (all math with intuitions), then revised by Justin: knob = **target silenced
fraction $\bar H$** (solved $\Gamma_T=-\ln(1-\bar H)$, tree- and shape-independent); per-unit-time
hazard with a timing shape $\zeta_0$; no pre-founder silencing; same hazard on every tape (Justin asked
whether poorly read tapes are more silencing-prone — **not knowable from the record**: Fig 3b's low
recovery fits both readings, the README lists $\beta_z$'s content as Open, and a naive per-tape event
count is biased by power). Approved; `src/22_silencing.py`, `src/23_validate_silencing.py`; theory
`notes/sciphy_notes.md` **§S6**.
Validation: 20-tree smoke 6 trips (worst G1 EARLY 6.61; means on target, z spread tracking the
heavy tail — uncalibrated t at 20 trees, as in session 18; checks unchanged). 200 trees seed 1102026:
one trip (G1 CONST 3.66) ⇒ re-run by rule. **Seed 3102026: PASS**, 172 cells, worst |z| 2.79, 0 hard
violations (OFF bit-identical to rung 1; Dollo monotone; nesting across $\bar H$). Teeth: independence
misses by z 34, CONST's prediction on EARLY by z 46. ⚠ Per-tape z SD 1.28/1.35 at seed 1, 0.91/1.18 at
seed 3 — per-tape cells sit near the edge of calibration (few clone-wide events). ⚑ Derived: silencing
and depth-0 censoring are the same first-event object mirrored (§S6.3). Library awaits Justin's go.
Library (Justin's go, $\bar H$=0.01 added): `src/24`/`25`, array 15859189, 30/30 tasks, 21 settings ×
20 trees × 5 replicates per cell, 134 MB (gitignored), **0 assertion violations**; realised − target
$\bar H$ mean +0.0002…+0.0010 by $n$. ⚠ Correction to my proposal §3: singletons are the majority of
silenced entries only under late timing (66–80% at $\rho$=0.002); constant timing gives 34–50%. Next:
dose–response negative control, own proposal.

## 2026-10-02/06 — session 22: the likelihood engine designed, specified, built, validated (FAIL by rule)

Design decisions 1–7 settled with Justin (notes §H.8.6–H.8.9 + decision records): depth slots; node
times + ratio coordinates; rate-segment modules with a guardrail, closed-form kernels; lineage hooks
only; JAX + NumPy twin; one clone per evaluation with a per-tape log-likelihood array (posterior mode
deferred); large clones first, blank founder. Literature: LAML, LAML-Pro, ConvexML read in full (§H.7),
likelihoods compared (§H.8; LAML's kernel = SciPhy N=1 × silencing survival, verified 2.7e-15).
Checks along the way (all scratch, all passed): depth-slot lumping vs full state space (3.2e-15);
ratio transform validity + Jacobian (2e-8); slot-chain generator vs closed form (3e-15, 5e-15);
same-composition segments collapse to one (2e-16). ⚠ Corrections recorded: the "garbage mixture keeps
the slot structure" claim was WRONG (it needs the descendant trie); hidden-division rate along a
sampled lineage is 2b·p0, not b·p0 (first rung-2 draft; in no file). Write-up
`analyses/2026-10_likelihood-engine/writeup/likelihood_engine.tex`.
Built `src/01`–`04` in a new conda-forge env `envs/pando-jax`. **Full validation: V1–V4 exact to
≤ 2e-14, V7 PASS (|z| ≤ 1.96); FAIL by rule on V5 (one of 360 gradients, 2.5e-4 at Γ_T = 0 —
diagnosed as finite-difference step error: 100× smaller per 10× smaller step, converging to autodiff)
and V8 (one deterministic library cell, two adjacent deciles at |z| 3.0).** Timing: forward linear in n;
CPU gradient ≈ n^2.3 at large n (121 s at 11,081 cells) — scan design; level batching proposed.

## 2026-10-06 — session 23: the dropout layer (rungs 1 and 2) written up in LaTeX

`analyses/2026-09_simulator/writeup/dropout_layer.tex` (new), `\input` after `editing_layer.tex` from
`simulator_figures.tex` (now "The tree, editing and dropout layers…", 40 pages, clean `pdflatex` ×2: no
errors, overfull boxes or undefined references). Same register as the editing-layer sections — the idea
first, then the equation, then what it means. Four sections: **rung 1 model** (ladder table; mask;
closed-locus latent and why each piece; $\bar p$ solve; ⭐ the inherited-censoring derivation step by
step, with the Pre-TX numbers it bears on; the cache export; F0–F5); **rung 1 validation** (fixtures,
pre-fixed rule, check table, the FAIL → diagnosis → `21` follow-up table → amended scoring → PASS
history in full, teeth, lessons, library); **rung 2 model** (hazard and $W_\zeta$; the $\bar H$ solve with
a $\Gamma_T$ table; realised-fraction variance; one-slot sampler and nesting; Dollo; three-factor
observation; G1–G5 and the heritable share with its small-$\bar H$ limit derived; censoring/silencing
mirrored, marked derived and not run); **rung 2 validation** (fixtures, rule, table, smoke/trip/PASS,
teeth with their numbers, library with the heritable-share table and the singleton-share correction,
what the rungs do not represent). No figures — none exist for either rung. Every validation number was
read from `validate_dropout.json` / `validate_silencing.json` (the PASS seeds), not from the proposals'
mocks. Preamble gained `\pbar`, `\Hbar`, `\GamT`; editing-layer forward mentions of dropout now `\ref`
the new sections. Letters reused across layers are disambiguated in the notation tables ($c$, $\alpha,\beta$,
$R$, $L$); the pair's ancestor is written $A$, $t_A$ to match the editing layer, where §S5/§S6 write $x$, $t_x$.
⚠ **Three descriptive numbers in README sessions 20/21 disagree with the JSONs; no scientific number
moves.** (i) F4t CIS pooled cell at seed 2102026 is **−0.54**, README says +0.54. (ii) Hard-assertion
comparisons are **2.7×10⁷** (rung 1, README "~2×10⁷") and **3.1×10⁷** (rung 2, README "~4×10⁷").
The write-up uses the JSON values.
**Session 23, cont. — §7.1–7.3 of the write-up rewritten at Justin's request** (more on the equations,
the notation and the scatter parameters). Added: generation order; a logit primer and the odds form
$e^{\alpha_c}e^{\beta_z}$; why $\alpha_c=s_\alpha a_c$ (common random numbers; mean 0 for
identifiability); the uniform-threshold mask draw; a 2×2 table of the censoring rule; $R_c$ and $\psi$
written out; a draws-vs-parameters table for the panel; recovery and $\ln r$ each as level + class +
scatter; the derivation of $\mathbb E[r]=1$ and of the $-s_r^2/2$ term; the covariance derived and the
correlation it implies — the scatter terms dilute the class coupling from −1 to **−0.30 at CIS values**
(closed form −0.3019, Monte Carlo −0.3020, 4×10⁶ tapes); and §7.3 with the integral, why the $\alpha$
spread must be averaged over ($\sigma(\mathrm{logit}\,0.3)$ averaged at $s_\alpha=0.7$ is 0.317), and
the solve's consequence that at fixed $\bar p$ the latent redistributes missingness rather than adding it.
⚠ Two small corrections to the earlier text: the Jensen example is **0.075** in expectation at
$\Lambda_T=2.9$, $s_r=0.3$ (0.079 is the library's five realised panels); and the recovery-0.3 step is
matched by choosing $(\phi,\Delta_\beta,s_\beta)$ — §S5.2 says $(\phi,r_{\rm cl})$, but $r_{\rm cl}$ sets depth,
not recovery. No scientific number moves. Doc now 44 pp, clean.

## 2026-10-09/11 — session 24: Park paper re-read front-to-back; Tier 3 chosen. NO COMPUTE

Justin re-read `refs/metastasis_lineage_recording.pdf` with me, front-to-back, pulling Methods in
where each figure needed them, driven by reviewer comments asking for **more support for the
reconstruction algorithm** (⚠ the comments themselves have **not been seen**). Full close read written
up as `notes/sciphy_notes.md` **§H.9** (13 subsections); the programme it licenses is
`analyses/2026-10_likelihood-engine/CLAUDE.md` "THE PROGRAMME (2026-10-11)". **No script was written
and no job was launched.** Tuva episodes checked at the start (14 episodes, rolling state not yet
synthesised, nothing conflicting with the files).

**⭐⭐ Decision (Justin, 2026-10-11): the destination is Tier 3 — likelihood reconstruction with
posterior dating.** Tier 1 (support values on the three dated trees, which the engine can do now at
194–249 tips: 0.039 s likelihood / 0.094 s gradient at $n$=210, $k$=30) and Tier 2 (ground-truth
benchmark of *their* pipeline on the simulator) are useful and can run in parallel, but are not the
investment.

**⚠⚠ $\Lambda_{\rm pre}$ is NOT 0 — an open simulator decision, answered from the paper (§H.9.6).**
The clonal bottleneck is at **day 3**, recording starts day 0, so edits written in days 0–3 are a
constant within-clone prefix. Their own clock gives $E(3)=1.21$ edits/tape against $E(45)=4.88$ ⇒
**~25% of realised depth is burned as an uninformative prefix.** ⚠ Two caveats: the clock has **no
anchor before day 10** so $E(3)$ is extrapolation; and "~8,000 cells" (Methods) vs "~8,000 clones"
(Fig 1a legend) differ — a clone with several day-3 founders coalescing before day 0 has
$\Lambda_{\rm pre}=0$. ⇒ treat it as a per-clone parameter with a prior on $[0,1.21]$, not a fixed 0.
**This supersedes the editing layer's "$\Lambda_{\rm pre}=0$, Park revisited later" for Park
adjudication only** — the design sweep is unaffected, since there the start of recording defines the
experiment.

**⭐⭐ The resolution budget (§H.9.5), arithmetic on their two fitted constants $A$=4.9553,
$\tau$=10.7089.** Share of the 4.88 edits/tape record against share of the 45 days:
day 0–3 **24.8% / 6.7%** · day 3–10 **36.8% / 15.6%** · day 10–21 25.6% / 24.4% · day 21–34 10.0% /
28.9% · **day 34–45 2.7% / 24.4%**. ⇒ **62% of the record is spent before the cells enter a mouse;
the last quarter of the experiment is recorded in 2.7% of it.** Date sensitivity
$dX/dd=\tau/(A-d)$ = 15.4 / 51.7 / 144 days per edit·tape⁻¹ at days 21 / 34 / 45, so 0.1 edits/tape of
error moves the date 1.5 d at day 21 and **5.2 d at day 34**. This is why the two late clones are
"robustly late" but not resolvable to a day, and it matches Fig S4's independent finding that events
in the last 20–30% are not callable.

**⚠⚠ $A$=4.96 < $N$=6 is a finding, not a detail.** A single-rate saturating curve cannot asymptote
below the slot count; the deficit is **per-tape rate heterogeneity absorbed into the asymptote**. ⇒
direct argument for $\lambda_z(t)=r_z\Lambda_T\lambda_0(t)$: ceiling stays at 6, slowness lives in
$r_z$, same heterogeneity that gives the measured recovery–depth coupling (−0.33 to −0.63).

**✅ Consistency check:** their $E(10)=3.01$ edits/tape at transplant vs our zero-truncated Initial fit
$\hat\Lambda\approx2.87$ — 5% apart, residual in the right direction (theirs is per *recovered* tape,
depth-biased up; ours corrects for censoring).

**⚠ "Single founder" is non-rejection, not demonstration (§H.9.4).** The transition-constrained search
**penalises the quantity it reports** ($k$). The defensible claim is "the second crossing buys only
$\delta$ insertions and $\delta$ is not distinguishable from 0 under a tape bootstrap". ⚠ KH is applied
to two topologies both selected from the same data (SH/AU territory), so anti-conservative.
⭐ **Testable and untested**: simulate a two-migration metastasis, run the frontier, measure the
false-negative rate on $k_{\min}=1$.

**⚠ New candidate confound, untested (§H.9.11): capture sits INSIDE the distance that builds the
tree.** Their subclone-validation distance is $1-\mathrm{shared}/\sqrt{L_iL_j}$ with $L_i$ = cell $i$'s
observed edit count, i.e. a capture quantity; Supp Note 1 measures recovery odds rising **8.6× per SD
of log total counts**. So the tree partly orders cells by transcriptional output, and "heritable"
(varies smoothly along the tree) can be satisfied by any output-correlated gene. Bears on the **349-gene
set**, which is defined on the Subclone colonies — the arm with our strongest lineage-structured
dropout (+8.31 nats/cell, $Q$=15.9%) and essentially all the homoplasy. Their defences: residualising
on log counts, two statistics agreeing at $\rho$=0.86 (⚠ both consume the same tree), out-of-sample
prediction in 3 mice, and OXPHOS null across every outcome. Direction if real: **inflation** — 349 is
an upper bound. Magnitude unknown. ⇒ well-posed simulator test (heritability set to zero + known
dropout through Cassiopeia-greedy + Hotspot/PATH).

**⚠ $\alpha_c$ is a cell state, not iid noise (§H.9.10).** The ≥2-UMI rule plus recovery OR 8.6 per SD
of log total counts means the per-cell capture offset tracks transcriptional output, which is a
coherent program (cell-cycle module NES −3.0 in non-recovered cells). If that state is partly
heritable, $\alpha_c$ is lineage-correlated — a **third** route to heritable observed missingness
beside depth-0 censoring (§S5.3) and silencing (§S6). Not in the rung ladder; no recorded number is
known to depend on it; sits where the negative control is pointed.

**⚠ Two construct-level issues (§H.9.1):** (i) "166 tapes" is a **recoverability-thresholded** set, so
$\beta_z$ is estimated on a sample left-truncated in badness; (ii) **no copy-number step exists**, and
a tandem-duplicated tape under one TargetBC plus winner-take-all can make a tape's state **go backwards
parent→child**, violating irreversibility. ⚑ Candidate fingerprint for the latter: Mouse3's conflict is
**diffuse** (91.3% of characters conflict; top 1% carry 4.3% of edges), the opposite of homoplasy's.
Cheap untried probe — does conflict concentrate by **tape** rather than by character?
`conflict_degrees_*_Mouse3.npz` already on disk.

**⚠ ClonalBC multiplicity (§H.9.13 flag 8):** MOI 0.3 ⇒ $P(\ge2\mid\ge1)$=14.3%, and 10 d of puromycin
**positively selects** multi-integrants; our ground truth saw 11 ClonalBC groups collapse to 8 colonies.
⇒ pseudo-clones are not independent rows in the Fig 6 logistic models and the reshuffling null does not
reproduce the pairing ⇒ **anti-conservative, effective $n<1{,}229$**. ⭐ The fix is validated and never
applied to the mouse/Pre-TX arms: merge ClonalBCs whose **tape consensus** matches (off-diagonal median
0.048 vs 2.18–2.54 for split pairs).

**ATGATCATAT-M2, the undateable fourth clone (§H.9.12).** Mouse 2's largest (3,387 cells = 62.9% of the
arm) but liver-only. Excluded for want of a **lung reference**, not for want of power — ironically it is
the clone where an MRCA would be best estimated. Rule of three on the lung: $f<0.6\%$ at 500 recovered
lung cells, $<0.3\%$ at 1,000. Within-mouse size arithmetic against GCATTAGCGA-M2 (seeded ~day 34)
gives a head start of $\ln(3387/100)/r$ ⇒ **~day 22–27, not day 11** (⚠ assumes equal growth, guesses
the lung/liver split). Four explanations — lung regression, **anatomical under-sampling (Mouse 2's
survey is LV/LL1/LL2 only)**, direct seeding at injection, or below-detection presence — separated by
**one measurable number, the liver-only consensus depth of its MRCA**. ⭐ And a third anchor the paper
did not use: Pre-TX cells are sampled at **day 10**, so
$d(\text{PreTX},\text{liver})=[E(10)-E(t)]+[E(45)-E(t)]$ is asymmetric and gives $T_f$ with no lung
cells — a small generalisation of their own estimator to mixed sampling times.

**⇒ NEXT (each its own proposal):** (1) Justin's call on the amended V5 / V8 follow-up to close the
engine validation *(done 2026-10-12 except V5′ — session 25)*; (2) level-batched pruning; (3) ⭐ **the first dating study, simulator only** — what
the dating posterior looks like at ~200 tips with Park-like missingness and a known dissemination day,
i.e. do the intervals widen or narrow; (4) tree search; (5) heterochronous tips; (6) the joint
editing/dropout fit that gates everything Park-calibrated.

## 2026-10-12 — session 25: engine validation closeout (V8, V6 PASS; V5′ re-proposed); SciPhy assessed

Started from the files + Tuva (16 episodes, nothing newer than session 24, no conflicts). Proposal for the
closeout approved by Justin; full record `analyses/2026-10_likelihood-engine/README.md` "Session 25".
**V8a PASS** — the engine's prior density, integrated, reproduces the simulator's `bds_G` to 1.3e-15 (360
points), closing the link V8 had left implicit. **V8⁺ PASS** — 2,000 fresh trees at the cell that tripped
(n 64, ρ 0.25, turnover 0.3) give deciles 0/1 at **+0.53/+0.35** vs −3.00/−3.03 at the library's 20 trees;
worst |z| 2.55 over 55 statistics in 5 cells ⇒ chance. ⚠⚠ The old V8 rule was miscalibrated: at 20 trees
$z\sim t_{19}$, so 1.46 chance trips were expected over 198 cells, not 0.53; observed SD of $z$ 1.058 vs
$t_{19}$'s 1.057. Third instance of the 20-tree t-calibration defect (sessions 18, 21). **V6 PASS** — our
engine equals SciPhy's own `SciPhyTreeLikelihood` (commit 2a49194, unmodified, BEAST 2.7.7, Java harness)
to **1.4e-15 on 1,500 tape comparisons** with dropout/silencing/censoring off, blank tapes coded as observed
blanks AND as missing; $\Lambda_T$ 1–8 edits/tape (full tapes up to 79%, blanks up to 47%); negative control
(rates × 1.0001) detected at 1.6e-5. ⇒ our likelihood contains SciPhy's exactly.
**⚠ V5′ NOT run**: the approved fixed step $h=10^{-4}$ cannot resolve the failing entry — from the recorded
diagnosis it curves on a scale ≈3.7e-4 in $\Gamma_T$; probe: one-sided Richardson error 2.6e-3 at 1e-4,
3.9e-11 at 1e-7, converging on autodiff. Gradient correct; my reference was wrong. Re-proposed (step ladder
selected by adjacent-step agreement, never by agreement with autodiff).
**SciPhy assessed for Justin** (no run on Park): its lacks, in order — no missing-data model (deletion to a
complete submatrix), no depth-0 censoring (⇒ clock biased up after filtering), constant rate and
composition, no gradients; its strengths we lack — topology search and a full tree posterior. Worth it as
V6 (done) and as a simulator baseline later; low value on Park itself.
⚠ Correction flagged in `sciphy_notes.md` "Comparison … Recommended sequence": "run SciPhy as-is on Park"
is superseded. Then: optimisation vs sampling discussed at a high level (no compute).

## 2026-10-12 — session 26: HMC overview; sampler alternatives assigned roles. NO COMPUTE

Discussion with Justin (a deep dive of HMC is planned; only the overview given so far). Full record
`notes/sciphy_notes.md` **§G.4**; engine programme **§7 "Sampling"**. Tuva: no HMC episodes.
**HMC's place:** of three jobs — continuous posterior given topology, comparing discrete alternatives,
topology uncertainty reaching the date — HMC does only the first. **Roles assigned** (Justin liked all):
A Laplace + Pathfinder as HMC's front end (dense mass matrix for the rate–time ridge); B tempered SMC
(evidence, multimodality, GPU via particle batching — unmeasured); C bridge sampling (model averaging
over a finite topology candidate set, e.g. the $\lambda$-frontier); D PSIS-LOO over tapes from the
per-tape $\ell_z$ array; E combinatorial SMC (exact prior proposals via the coalescent-point-process
view of the BD prior); F HMC-within-Gibbs + MH topology moves. Rejected: SG-MCMC, ABC, nested
sampling, Gibbs, Riemannian HMC, MALA.
⚠ **Corrections flagged:** (i) §G.1's "~1,500×" HMC advantage assumes a well-conditioned target; on
ours the condition number governs — idealisation, do not quote; the qualitative claim stands.
(ii) My first answer said discrete comparisons need a marginal likelihood; most do not — one vs two
founders is liver-clade monophyly under any topology-moving sampler, and rung choice / $\Lambda_{\rm pre}$
are nested continuous parameters. (iii) §G.1's HMC symbols clash with the house register; replacements
proposed (§G.4.1), awaiting Justin.
⚠ No sampler fixes A5/A8 overconfidence — needs generalised Bayes or a cell-factor model.
**Justin's question — does anything give more than plain MCMC besides speed?** For the posterior, no.
In kind: marginal likelihoods (rarely needed, per (ii)); failure detection (divergences, $\hat k$) that
random-walk MH lacks; and — the one thing plain MCMC *with topology moves* has over fixed-topology HMC
— **clade support**. Fixed-topology NUTS is less code than random-walk MH here (engine is already a JAX
log-density). **Justin's steer: quick results on the three dated clones while building the robust
pipeline.** ⚠ Blockers found, none sampler-related: $\Lambda_{\rm pre}=0$ in the engine vs ~1.21
edits/tape on Park; dated-clone cell sets recorded inconsistently (194–249 / 153–229 / Justin's
153, 208, 229; barcoded cells in the delivered table, all samples, pre-filter: GCATTAGCGA-M2 221,
GCATTAGCGA-M3 373, TTTGGAAACC-M3 240); Park's trees not on disk; parameter transforms unwritten.
**(cont., same session)** Reference for the deep dive: Betancourt 2017, *A Conceptual Introduction to
HMC* (`refs/hmc.pdf`), read in full; **its notation adopted** (Justin), house collisions subscripted
(§G.4.1). Justin: posteriors should ultimately include topology ⇒ **HMC-within-Gibbs** explained and
recorded (§G.4.9) — revises the settled "point-estimate topology" architecture (flagged in root
CLAUDE.md, not yet replaced). ⚠ Correction flagged in the engine programme §3.1: the dissemination
founder sits on the branch above the liver MRCA, not at it; with topology sampled the estimand is the
liver-cell MRCA time. Justin wants the Gibbs mechanics revisited later.
**(cont., 2026-10-13)** Betancourt §1.1 discussed (expectations invariant, densities not); principle
recorded as **§G.4.10** with reporting rules (proposed). ⚠ Self-correction recorded: "optimising
depends on shape" sharpened to "maximising a *density* does; maximising a *function* (MLE) does not —
and the optimiser's coordinates never matter". Teaching figures `fig_coord_A_exp1.png` /
`fig_coord_B_node.png` (engine analysis, `src/07`). Illustrative late node: MAP date 36.0 / 40.9 /
42.6 d by ruler vs median 37.2 d in all; "average depth then invert Park's clock" 2.1 d early vs the
mean date — ⚠ not checked against Park's procedure, no recorded number moves.
**(cont., 2026-10-13)** Betancourt §1.2 (density × volume) explained three ways and recorded as
**§G.4.11**; teaching figures `fig_volume_1_rings2d.png` (2-D rings: probability peaks at 0.5–1.5 SD,
innermost ring 12%) and `fig_volume_2_shellsD.png` (peak at $\sqrt{D-1}$), `src/08`. Numbers checked
against Monte Carlo.
**(cont.)** Third §1.2 teaching figure `fig_volume_3_allcoords.png` (`src/09`): $p_c^D$ collapse (below
1% at $D$=12/99/~1,700 for ±1/2/3 SD), one ordinary-looking $D$=400 draw 19.5 SD from the mode. Recorded
in §G.4.11 with a reading caveat on the ±3 SD line.
**(cont.)** Betancourt §1.3 judged covered by §G.4.11; §1.4 and the meaning of $dq$ recorded as
**§G.4.12**, incl. a practical check for our runs (draws should sit ≈$D/2\pm\sqrt{D/2}$ nats below the
MAP's log-posterior; hugging it = stuck at the mode).
**(cont.)** Betancourt §2.2 discussed; six practical rules for our runs recorded as **§G.4.13** (posterior
SD vs MCMC-SE; ESS per quantity; clade-probability MCMC-SE and switch counting; tail ESS for interval
endpoints; MAP start must show the ≈$D/2$ drop; run length set by the slowest quantity, likely topology).
**(cont.)** Betancourt §2.3 discussed; five candidate pinches in our posterior recorded as **§G.4.14**
(Γ_T≈0 boundary curvature from V5 — candidate fix: sample log Γ_T, unverified; funnels; the rate–time
ridge; short branches; the topology block's mode-hopping).
**(cont.)** §2.3 funnel figure `fig_funnel_pathology.png` (`src/10`): healthy-looking RWM (37% acceptance)
gives P(v<−3) 0.05–0.34 vs truth 0.159, split R̂ 1.08/1.16; non-centred with the same sampler 0.14–0.16,
R̂ 1.00. Recorded in §G.4.14.
**(cont.)** Betancourt §2.4 + scaling probes (scratch, Gaussian targets): RWM ≈2.5×D evaluations per
independent draw vs HMC 3–18 gradients (D 10–1,000) ⇒ ≈117× fewer evaluations, ≈50× wall-clock at D=400
given our gradient/likelihood cost ratio 2.4; elongation: RWM ∝ k², HMC ∝ k (k = SD ratio). Recorded as
**§G.4.15** with what it does NOT justify (BEAST is not isotropic RWM; topology block unaffected).
⚠ Flagged my earlier "κ vs κ^{1/2}" (§G.1 correction) as true only for κ a variance ratio — κ² vs κ for SD ratio.
**(cont.)** Betancourt §3.1 recorded as **§G.4.16**: gradient alone = the engine's MAP fit (dissipative);
HMC = the same gradient, frictionless; why N(0,I) momentum is nearly tangential with orbit-matching energy.
**(2026-10-14)** Betancourt §3.2 (phase space, H = K + V, Hamilton's equations) built from the 1-D Gaussian
example, recorded as **§G.4.17**; orbit/invariance claims checked by Monte Carlo.
**(cont.)** Betancourt §3.3 worked by hand on the 1-D Gaussian (update-rule trace, six transitions, a
tail start, flow-time sweep incl. the T = π periodicity trap), recorded as **§G.4.18**.
**(2026-10-19)** Second pass on Betancourt §3.2–3.3: Hamilton's equations derived as "move along the
contours of H in phase space" (the rotated gradient: density kept, no crowding), with the energy-budget
reading of why momentum is needed; recorded as **§G.4.19**.
**(cont.)** Phase-plane teaching figure `fig_hmc_phase_plane.png` (`src/16`) for §3.2–3.3; recorded in §G.4.19.
**(cont.)** Justin's checks on §3.2–3.3 answered (budget set by the draw; one trajectory of many steps per
draw; one point kept per trajectory) and the "fastest at the mode" puzzle resolved as head-count × dwell
time — fraction of orbits reaching q is e^{-q²/2}, average dwell among them constant; figure
`fig_hmc_why_posterior.png` (`src/17`); recorded as **§G.4.20**.
**(2026-10-20)** Justin's follow-ups on §3.2–3.3: momentum draw is position-independent (budget grows
far out through V(q), the "pull-back"); R = √(2H); no circularity (starting points are the previous
sample; chains from q0 = 4 fall in within 1–2 transitions); advantage over RWM = consecutive-sample
independence (lag-1 0.993 vs 0.295 at D=100, equal cost). Swing figure `fig_hmc_swings.png` (`src/18`);
recorded as **§G.4.21**.
**(cont.)** §3.2–3.3 equations re-derived in swing language with every equality classified (definition /
algebra / choice / design); friction = optimiser (damped swing → MAP); many dimensions = unsynchronised
swings (distance from mode varies 3% over a swing at D=400). Recorded as **§G.4.22**.
**(cont.)** Clarified for Justin: the draw sets p(0) (catch-and-relaunch, not an added push — analogy corrected); speed along the path depends on position via energy conservation; ∂K/∂q = 0 is about K's formula. **§G.4.23**.
**(cont.)** Justin's proposal (topology as a continuous distance matrix + clustering → all-HMC) assessed, no compute: exact equivalence for ultrametric matrices, but n(n−1)/2 vs n−1 dimensions (flat directions), unknown pushforward prior, creases/cliffs at topology switches; node count is constant so the identity worry is mild; the keepable version is boundary-crossing HMC on node heights (PPHMC-style). **§G.4.24**.
**(cont.)** HMC-within-Gibbs revisited in landscape terms (rooms = topologies, roll within / step between at the same spot), why 'Gibbs', SciPhy = random-scan MH-within-Gibbs; design knobs. **§G.4.25**.
**(cont.)** Betancourt §4.1 summarised (two jobs per transition; relaunch changes energy by ≈ spread of K; E-BFMI); probe: Gaussian E-BFMI ≈1.0, Student-t ν=5/2 → 0.72/0.51. **§G.4.26**.
**(cont.)** Betancourt §4.2.1 (mass matrix) recorded as **§G.4.27**: same-rhythm swing picture; probe — widths 20:1 identity 46.7 → diagonal 1.3 grads/indep; ridge corr 0.995 diagonal 39.4 (no help) → dense 1.0.
**(cont.)** Mass-matrix figure fig_hmc_mass_matrix.png (src/19); ⚠ found while building it: fixed trajectory length + learned M → each trajectory ≈ one full swing → no progress (SD 1.91 vs 6) until jittered; recorded in §G.4.27.
**(cont.)** M as normalisation (whitening) confirmed for Justin; physics corrected — HMC force doesn't scale with mass (spring, not pendulum), relaunch gives equal energy per coordinate, mass changes speed not reach (s=20: reach 23.5 either way, crossing time 31 vs 1.6). In §G.4.27.
**(cont.)** Betancourt §4.3 recorded as **§G.4.28**: too short/too long, energy-dependent swing time (spring 6.28 vs constant-slope 4→32), U-turn stop at ¼ swing (median 1.57) on a spring, tree-depth diagnostic.
**(cont.)** One trajectory clock for all coordinates; shared U-turn stop: without M wide 0.14 swing / narrow 1.38 swings, with diagonal M both 0.33. In §G.4.28.
**(2026-10-20)** Betancourt §5.1 recorded as **§G.4.29**: the ODE system stated explicitly (Newton's law with the posterior gradient as force); Euler drift (0.5→114 in 3 swings) vs leapfrog (error 0.011→0.0012, ∝ε²), reversibility exact, stability limit εω<2 (1.9 ok, 2.1 explodes) = divergences.
**(cont.)** Leapfrog teaching figure fig_hmc_leapfrog.png (src/20): where ε is applied, Euler vs leapfrog, stability limit, divergence on entering a stiff region. In §G.4.29.
**(cont.)** Betancourt §5.2 recorded as **§G.4.30**: uncorrected leapfrog biased (SD 1.248 vs 1), corrected 1.008; momentum flip + reversibility ⇒ a = min(1, e^{−ΔH}); acceptance vs ε (100-D: 0.998→0.851 for ε 0.05→0.4); ΔH spread ∝ √D (0.027/0.085/0.271).
**(cont.)** e^{-ΔH} explained as MH bookkeeping (two-state check 0.607), not a preference; NUTS doubling + multinomial pick from the whole trajectory with a worked 8-state example (pick probs 0.119–0.131 vs 0.125). **§G.4.31**.
**(cont.)** NUTS-selection figure (src/21): crowd test SD 1.002 (e^{-H}) / 1.131 (uniform) / 1.209 (uncorrected endpoint); robustness to length honest version; ⚠ corrected my claim that re-picking the start is rare (≈1/number of states). **§G.4.32**.
**(cont.)** Decisive explanation for Justin: on a spring leapfrog conserves a shadow energy (wider valley); energy error = ε²(q²−q0²)/8, a function of position (checked to 4 dp); uniform pick samples the shadow posterior (SD 1.045/1.253 = 1/√(1−ε²/4)), e^{-H} pick corrects to 0.996/0.992. **§G.4.33**.
**(cont.)** Shadow figure fig_hmc_shadow.png (src/22) and 'why not integrate exactly?' recorded as §G.4.33–34.
**(cont.)** Betancourt §5.3 recorded as **§G.4.35**: step-size trade-off; probe — efficiency peaks at acceptance ≈0.65–0.85 (≈10× better than at 0.998); dual-averaging warm-up; target 0.8, raise to 0.9–0.95 only for mild divergences.
**(cont.)** Betancourt §6 recorded as **§G.4.36**; HMC funnel probe: 3 divergences in 6,000 (0.05%) yet P(v<−3) 0.066 vs 0.159 — non-centred 0 divergences, 0.152. Dashboard + what diagnostics cannot see.
**(2026-10-20, session close)** HMC deep dive COMPLETE (Betancourt §1–§6; Appendix A skipped by design), notes
§G.4.10–G.4.36; teaching figures `src/07`–`22`. Justin's later questions resolved in his images (swing,
landscape, springs): the ODE system as Newton's law with the posterior gradient as force; where ε enters;
why NUTS picks ∝ e^{-H} (importance correction from leapfrog's shadow landscape — energy error is a function
of position); why not integrate exactly. ⚠ Corrections this stretch, all flagged in the notes: re-picking the
start is not rare (≈1/number of states); the whole-trajectory pick is not better at every length; the fixed-
length periodicity trap with a learned M. **Implementation starts in a new chat — engine CLAUDE.md §8
"IMPLEMENTATION HANDOFF"; first deliverable is a proposal for an interpretable simulated-clone toy.**

## 2026-10-20 — session 27: sampler implementation begins — library choices; environment built

**Decided (Justin):** BlackJAX for the NUTS transition, our own Gibbs loop, ArviZ for $\hat R$/ESS/MCSE/E-BFMI;
topology moves ported to numpy and cross-checked against BEAST 2's operators via JPype (test harness only).
Stan and NumPyro rejected, reasons in **§G.4.37**. Checked in `tools/sciphy_src`: SciPhy has no topology code —
its moves are BEAST 2 core `Exchange`/`SubtreeSlide`/`WilsonBalding`. ⚠ Found by reading `02_engine.py`: the
engine assumes child id < parent id (`internal = arange(n, nn)`) and root = `nn − 1`; narrow exchange can break
the first silently ⇒ pass a per-topology post-order in `data.internal` (§G.4.37 item 2).
**Environment** `envs/pando-hmc` (clone of `pando-jax` + blackjax 1.7.1, arviz 1.3.0, jax/numpy/scipy pinned);
engine output bitwise identical to `pando-jax` on an $n$=25 probe. Toy proposal: discussing the idea and math first.
**(2026-10-21)** Toy target $\log\pi(q)$ taken apart term by term for Justin (**§G.4.38**): likelihood (no Jacobian —
not a density over parameters), tree prior (density over heights), the $x$ Jacobian (triangular ⇒ product of
$h_{\rm pa}\sigma(1-\sigma)$; acts as a pull toward $x=0$ cancelling the squashing), priors. Grid check: dropping the
log-scale Jacobian on a LogNormal(log 5.5, 1) prior moves the median $\Lambda_T$ 5.500 → 2.023 (exactly $\mathcal N(\mu-s^2,s)$).
⚠ Corrected my own sketch: "$+\sum\tilde\theta$" double-counts if priors are stated on the log scale ⇒ rule: state
priors on the sampled coordinate, no parameter Jacobians. Prior families for $\Lambda_T$, $\Gamma_T$ open.
**(cont.)** Tree prior explained (**§G.4.39**): one shared curve for all $n-1$ heights (iid, ordered onto $\tau$), CDF from
$s(h)$ = P(lineage leaves a sampled descendant); V8a/V8⁺ are its checks. Closed-form medians at $n$=210: 0.099 ($\rho$=1,
$\theta$=0.3) → 0.542 ($\rho$=0.0008); sparse sampling clusters nodes at $h^*$ where the population was ≈ $n/(1-\theta)$ cells
(≤0.002 from the median). Data used: $n$ only (plus design $T$); no edits. Choice of $(b,\delta,\rho)$ for Park open.
**(cont.)** Teaching figure `fig_tree_prior.png` (`src/23`, 6 panels) + **§G.4.40**: $1/s(h)$ decays from $1/\rho$ to
$1/(1-\theta)$ as $e^{-rh}$; three fates of a family; $m(h)=1+\rho(e^{rh}-1)/(1-\theta)$; the comb ⇒ $P(\text{node older than }h)=1/m(h)$,
so the prior is the normalised expected LTT. Checks: closed forms vs simulator to 1e-15, MC worst |z| 2.62, library deciles
0.090–0.109. ⚑ $m(1)=n/(1-\theta)$ at every $\rho$ is the library rule $r=\ln(n/\rho)$, not a law.
**(cont.)** Justin's reading of the tree prior recorded in §G.4.40 at his request (the side conversation he opened is not
in the session transcript — checked — so his own summary is what is recorded), with a gloss: low $\rho$ does not stop recent
divisions, it makes them invisible to the sampled tree. **§G.4.41 (PROPOSED, not approved): parameter priors for the toy.**
$u_\Lambda\sim\mathcal N(\log4,0.5)$ (95% 1.50–10.7 edits/tape; centre = geometric mean of the library's 2.9/5.5),
$u_\Gamma\sim\mathcal N(\log0.06,1.0)$ (95% $\bar H$ 0.008–0.35). Key point: in log coordinates the likelihood has a flat shelf
as $\Gamma_T\to0$, so the $\Gamma_T$ prior is load-bearing when silencing is weak; $\Lambda_T$ is walled by the data on both sides.
⚠ Retracted-in-advance: my predicted "broad prior ⇒ E-BFMI < 0.3" fingerprint is a guess and may not fire for a Gaussian on $u$.
**(cont.)** **§G.4.42 (discussion, nothing approved): which editing/silencing parameters get priors.** $\Lambda_T$, $r_z$, $W$ enter as one
product, so $\Lambda_T$ = "average tape" only by a convention on $r$; $r_z$ → hierarchical non-centred prior. ⭐ **Verified in the
engine (scratch probe):** a rate burst with node times remapped by $W^{-1}$ gives the identical log-likelihood (diff 0.0) — the
reads never see calendar time, so a sampled shape $W$ is set by its prior + the tree prior, and every date moves with it ⇒
recommend fixing $W$ with a sensitivity analysis. $\Gamma_T$ prior from the event catalogue rejected: double count, different
quantity, and zero power (no events in clones < 20 cells) exactly where the prior is load-bearing ⇒ hierarchical across
clones; the event tests / `73` / `77` become posterior predictive checks.
**(cont.)** **§G.4.43: why a prior is needed even when not meant to inform.** Stylised shelf (data exclude $\Gamma_T>0.02$ only):
posterior median $\Gamma_T$ 0.018 → $3.5\times10^{-5}$ as the log-prior SD goes 0.5 → 10 — vague is not neutral on a flat direction.
Rule: weakly informative, physically scaled, sensitivity-checked.
**(cont.)** **§G.4.44: every likelihood parameter classified** (pinned / shelf / exact symmetry / soft trade / many weak /
second-level / discrete plateau / fixed). ⭐ A shelf in $\log$ coordinates = a boundary maximum in linear ones. ⭐ The tree prior
depends on $(b,\delta,\rho)$ only through $r$ and $\rho/(1-\theta)$ — exact one-dimensional ridge, read off $m(h)$.
**(cont.)** Proposal written (engine CLAUDE.md §9, awaiting go): profile + slice likelihood curves for $\Lambda_T$, $\Gamma_T$, 3 $r_z$,
2 $\alpha_c$, 2 $\beta_z$ and three symmetry directions, on one $n$=210 library tree × {Λ 2.9, 5.5} × {H̄ 0, 0.10}, to confirm §G.4.44's
classes before priors are fixed. ⚠ Profile ≠ marginal (Neyman–Scott over 210 $\alpha_c$): classes survive, widths do not.
**(cont.)** **Profile/slice run DONE** (array `1577097`, 48/48; engine README "Session 27"; `src/24`/`25`). Run stands (3.9% of
points found by one start only; truth check 48/48); 8 of 48 curves trip the per-curve rule, 5 of them in ($\Lambda_T$ 2.9, $\bar H$
0.10). §G.4.44 confirmed for $\Lambda_T$ (pinned, prior weight ≤ 1%), $\Gamma_T$ (shelf at $\bar H$=0: data exclude only $\bar H$ > 2.1% /
0.47%; pinned at 0.10), $r_z$/$\beta_z$ pinned, $\alpha_c$ many-weak, three symmetries exact ($W$ broken ≤ 4.3 nats by silencing).
⚠ Corrected: late-node flatness not seen. ⚠⚠ New: a never-read tape (silenced on the stem) re-opens $\Lambda_T$ × $r$ through
the mean constraint (verified) ⇒ hierarchical $r_z$ prior required; Park's clone-wide layer makes this common.
⚠ $\Lambda_T$ ML 8% above truth at 5.5, outside its half-width. ⚠ My reading rule compared a 95% width with one prior SD (~4×
conservative); shrinkage weights given alongside. Optimiser change after the smoke test (start C) disclosed in CLAUDE.md §9.
**(cont., 2026-10-22)** Prior decisions recorded: drop the $-\sigma_r^2/2$ ($\Lambda_T$ = median tape); $\log\sigma_r\sim\mathcal N(\log0.35,0.5)$; one
tree at a time (sharing across clones kept open). §G.4.47: silencing prior options; recommendation exponential (mean 0.1) on
$\Gamma_T$ with the $+u$ Jacobian — checked (integrates to 1; without it the target's integral grows ∝ window). Teaching figure
`fig_jacobian.png` (`src/26`): shelf median 0.0066 with vs 2.3e-8 without the Jacobian; E roughly halves silencing
attribution vs log-normal on a no-silencing clone, but in data-silent clones attribution is set by the prior's mean, not its
shape. ⚠ The real over-attribution risk (correlated technical dropout) is misspecification — untested.
**(cont.)** Decided: toy includes a no-silencing clone. ⚠ Corrected my "E and F nearly the same": exponential(mean $m$) on $\Gamma_T$
IS Beta(1, 1/$m$) on $\bar H$ exactly (change of variables; pdf diff 8.9e-15). Choice = statement + generalisation, and $m$.
**(cont.)** Silencing prior decided (Beta(1,10) ≡ Exp(mean 0.1) on $\Gamma_T$). §G.4.48 dropout: D1 decided. Why a log-normal on
$\sigma_\alpha$ cannot reach 0 even though $\eta\to0$ would zero offsets: samplers visit the typical set; and near 0 there is a shelf.
Stand-in check (210 cells): true $\sigma_\alpha$=0 → posterior median 0.148 (log-normal, 95% excludes 0) vs 0.047 (exponential).
**(cont.)** Dropout priors decided. §G.4.49: rate shape fixed constant for the toy ("not forever"); for Park sample $W$ with a
prior tightened by in-vitro clock + Pre-TX (ideally Pre-TX as heterochronous tips). ⚠ Nothing anchors days 10–45 in vivo —
where dissemination dates sit — so the in-vivo shape stays prior-set; report sensitivity. Idea (untested): sample nodes in
editing time $\tau=W(t)$ so $W$ leaves the likelihood.
**(cont.)** Editing-time plan recorded (§G.4.50), revisit after the toy. §G.4.51 composition: SciPhy uses Dirichlet(1.5) on 13 edit
probabilities. One toy clone has 2,854–4,461 distinct writes over 113 symbols (14 with ≤ 2); a symmetric Dirichlet(1.5) moves $q$
only −6 to −7% but inflates the rarest symbol 3–7×. Recommendation: fix $\xi$ (toy: truth; Park: leave-clone-out pooled + pseudo-count).
**(cont.)** Teaching figure `fig_dirichlet.png` (`src/27`): Dirichlet on 3 symbols at α = 1 / 1.5 / 10 / 0.4 / (6,3,1), the count
update, one-symbol marginals (Beta), and the rare-symbol case at the toy clone's scale (113 symbols, 2,854 writes, one write):
posterior mean 8.3e-4 under Dirichlet(1.5) vs 3.7e-4 under α=0.05, truth 1.2e-4 (arithmetic, no fit).
**(cont.)** $\xi$ decided (toy truth; Park pooled) — Justin flags composition as a core functionality to revisit. §G.4.52: tree-prior
parameters. Curve depends on $r$ and $c=\rho/(1-\theta)$ only (hump location $h^*=\ln(1/c)/r$, sharpness $r$). ⭐ With $W$ and $(r,c)$ both
free, nothing in one clone anchors calendar time. Clone size reinstated via its geometric likelihood: $\log m(1)=\log n-\log V$,
$V\sim$Exp(1) (median +0.37, SD 1.28). Options T1–T4; recommendation pending.
**(cont.)** ⚠⚠ §G.4.53 — Justin's concern recorded: Bernoulli-at-harvest sampling ($\rho$) may not hold (spatial collection,
passaging, transplant, organs). Matters most for late, prior-dominated dates (the dissemination dates). T2 with $c$ as an
*effective*, estimated quantity absorbs hump-location shifts, not shape changes (bottleneck kinks). Options: known-bottleneck
BD-with-sampling-events (CPP likely survives — citation unverified), multi-type/structured models, checks. Proposed (not
approved): simulator robustness study of collection schemes, fit with T2. Toy unaffected.
**(cont.)** T2 restated; toy truth $r$=7.65, $c$=0.143, $h^*$=0.254. $c$ vs $\rho$: $c$ = sampled descendants per unit growth among
surviving lineages; the tree cannot tell unsampled from extinct. Readable form: $h^*\approx1-\ln n/\ln N_{\rm eff}$ (within 0.03–0.05 of
exact medians) ⇒ outside knowledge = the clone's (effectively sampled) population at harvest, then turnover; 10³→10⁶ cells moves the
hump ~0.39 of the experiment. Sampling-model concern deferred until toy results (Justin).
**(cont.)** **Toy proposal written** (engine CLAUDE.md §10, awaiting go): fixed true topology, stages A (heights) → B (+$\Lambda_T$,
tape speeds) → C (+$\Gamma_T$) → D (+dropout, 485 dims), clones $\bar H$ 0.10 and 0 at $\Lambda_T$ 5.5; checks C1 exact prior, C2
dashboard, C3 truth, C4 shelf; three provoked failures; ~90–350 core-h on `-p cpu`.
**(cont.)** Toy approved and launched (array `1957049`, 56 chains, `-p cpu`); sampler code `src/28`–`31`. **C1 PASS**: NUTS with the
likelihood off reproduces the exact prior (worst |z| 2.83 / 436 tests, 0 divergences) — transform, Jacobians, priors and BlackJAX
wiring confirmed.
**(cont.)** C1 with the node Jacobian dropped FAILS as required (worst |z| 609; 207/436 tests > 3.5) — and, against my
prediction, shows 54 divergences (the un-Jacobianed density runs off toward |x|→∞), so the dashboard is not fully green.
**(cont., 2026-10-23)** Toy main runs in (A–C complete; D 600–1,000 draws). **0 divergences in 44 chains**; heights 96–98% covered;
every scalar truth covered. By rule: stage A PASS; B, C PASS except the D/2 drop (+1.5–1.75 SD); stage D FAILS ESS/$\hat R$ on $\mu$
only (308 / 1.013) and D/2 by +8 SD. ⚠⚠ Diagnosed (§G.4.54): the non-centred joint mode is the un-pooled fit ($\sigma_\alpha$ 4.4 at the
mode vs 0.63), so the D/2 premise fails in hierarchical blocks; slow directions are the hyper-levels of the pinned tape blocks
($\mu$, $\Lambda_T$, $\sigma_\beta$), identified quantities ESS 2,500–9,700. ⚠ Wrong prediction: centred cells gave 0 divergences (no
funnel at $\sigma_\alpha\approx0.63$). ⚠ C4 log-SD contraction is the wrong shelf metric; shelf bound 0.85% vs prior 25.9%. Figures `src/32`.
Proposed, awaiting Justin: centre the tape blocks; amend the D/2 check; a provoked funnel at $\sigma_\alpha$=0.
**(cont., 2026-10-23)** Park's pipeline is public (Justin): `github.com/choi-junhong/lung-xenograft-lineage`, MIT, Python/R —
`Step7b` lcp distance, `7c` NJ start, `7d` NNI under sequential parsimony, `7e` collision screen, `7f` λ-frontier, `7g` seeding
bootstrap, `7h` topology robustness, `8a` clock, `8b` consensus timetree. ⚠ `Step7d`'s header says the public rebuild (TargetBC
count ≥ 20) recovers cells the published run did not have — a candidate explanation for our unreconciled dated-clone cell counts
(194–249 vs 153–229); unverified. Next agreed order (Justin): topology toy → parsimony-vs-posterior on simulated one/two-migration
metastases → dating (T2, editing time). Timing concern raised; topology mixing cost unmeasured.
**(cont., 2026-10-23)** SciPhy's tree prior checked (§G.4.52 addendum): BDSKY, $\rho$ fixed, origin fixed, $b,\delta$ LogNormal,
strict clock LogNormal(−2, 0.5) — same family as ours. Topology toy (k = 30 only; k = 166 on hold, Justin) built and launched:
`src/34`/`35`, arrays `2126242` (T-C1) and `2126243` (T-D). Relabelling check exact (0.00 nats); ⚠ smoke random start diverged
15/60 (watching).
**(cont., 2026-10-23)** Migration-benchmark proposal written (engine CLAUDE.md §12). ⚠⚠ Justin queried "62% of edits before day 10":
verified as $E(10)/E(45)$ on Park's clock, but it includes pre-founder days 0–3. Post-founder: Park 49.0% in days 3–10 and 3.6% in
days 34–45 vs 20.4% / 17.8% under §12's constant clock ⇒ the constant clock would give late migrations ~5× Park's record. Proposed: a
piecewise-constant editing rate matched to Park's window increments (awaiting decision). Also found: published dated-clone cell
counts 154/210/177 (Park `Step7a`, TargetBC ≥ 20).
**(cont., 2026-10-23)** Per-tape editing clock (engine §13; design amended before running — the day-10 eligibility rule admitted
0 tapes). Per-tape capped, zero-truncated Poisson fits across Pre-TX (day 10), Subclone (day 24), mice (day 45): **rate in days
10–24 in vitro = 0.45 [0.38, 0.51] of days 0–10; in vivo days 10–45 = 0.25 [0.24, 0.26]** (per mouse 0.24–0.28). ⇒ Park's
front-loading is a real rate decline, not only saturation; not array contraction. ⚠ Side finding: depth per tape is
UNDER-dispersed vs Poisson (index 0.44–0.91) — editing more regular than Poisson (division-coupled?), bears on the engine. B2
variants for the benchmark: flat 0.25 from day 10, or 0.45 then 0.12.
**(cont., 2026-10-23)** Benchmark steps 1–3 under way (`analyses/2026-10_migration-benchmark`): Park's pipeline runs unmodified on
simulated clones; 1,200 clones simulated (240 infeasible (a)-ρ0.002-late cells dropped — neutral painting cannot make a ≥ 5-cell
late clade at sparse capture); Park grid and near-optimal arm launched. T-C1 for sampler v2 PASS (worst |z| 2.70). Step 4 launch
delegated under a pre-agreed rule.

### 2026-10-24 — benchmark step 4 launched (v1); Park dating table; k = 166 cost probe
- k = 166 smoke timed out (1.5 h, no output); stage probe: gradient 0.34 s/eval, compile seconds — the stall was long NUTS
  trajectories in young adaptation (10 warm-up steps 1,101 s, step size 0.012), not compilation. Projection (unmeasured):
  ≈ 10 h warm-up, ≈ 3,500 iterations in the 46 h cap. Stop rule: < 2,000 projected post-warm-up iterations ⇒ ask Justin.
- Park dating on 280 single-founder clones with the true clock in Park's form (`06`, `07`): early migrations — bias vs the true
  seeding day +0.8 to +6.5 d, median |error| 1.3–6.5 d, 95% CI coverage 30–90% (over-confident in most cells; 10–20 clones per
  cell ⇒ ±10–20 points); late — open upper bound in 90–100%, |error| 4.4–9.0 d. Estimate lies between seeding and liver MRCA.
  ⚠ Step8b's open-bound flag was 100% because we give no clock bootstrap; recomputed from its other limbs (CI unaffected).
- Step-4 rule at matched 4 h: v1 22.2 ESS(RF)/h, v2a 24.9 but 7 second-half divergences in one chain (disqualified), v2b 16.4 ⇒
  v1. Launched 96 counting + 48 dating chains (benchmark CLAUDE.md).
- 2026-10-24 09:20 cost check (24 of 144 chains past warm-up): warm-up 5.3–8.3 h, 11.8 s/iteration ⇒ 7,300–12,000 post-warm-up
  iterations projected (stop line 2,000); 0 divergences. ⚠ Corrects my end-time statement: chains stop at the 46 h cap counted
  from launch (≈ 22:50 Sun 10-25), not at the 48 h Slurm limit.
- 2026-10-24 posterior-over-trees prototypes (engine `src/38`, engine CLAUDE.md §14): consensus / DensiTree / tree space / MRCA
  matrix on the k = 30 toy, and the same plus "the answer" (P(k), seeding window) on benchmark chains at 350–1,050 iterations
  (watermarked). ⚠ Fixed before reporting: toy truth-start chains shared the label of the true tree (wrong star, wrong RF
  histogram). ⚠ MDS of RF is weak on the toy (8% variance in 2 axes). ⚠ S0921 (generator b) dating interval excluded the truth on
  unconverged chains — watch.
- 2026-10-24 resolution views (engine `src/39`, §14 cont.): 174/208 true clades at p > 0.95; unresolved = short mid-to-late
  branches; 3-group polytomies split ~1/3 each (no information on order); support vs expected branch edits Spearman 0.68,
  ≈1 from ~11 edits. ⚠ My rogue score did not detect missingness-driven wandering (unrelated to missing fraction); it measures
  local order uncertainty.
- 2026-10-24 resolvability figure (engine `src/40`): toy MCC clades 85% at p > 0.95; support independent of clade size
  (Spearman −0.03), driven by stem-branch edits (0.74). E_C used true rates (per-tape rates not stored per draw) — disclosed.

### 2026-10-25 — sampler/priors write-up; benchmark cost stop-rule caught late
- Write-up `analyses/2026-10_likelihood-engine/writeup/sampler_and_priors.tex` (18 pp, builds clean): why HMC-within-Gibbs,
  one iteration and its moves, implementation choices, prior principles, every prior (tree prior T1/T2 and the ρ bracket,
  Λ_T, tape speeds, Γ_T, dropout, W, ξ, fixed structure) with a summary table, the toy and topology-toy results, open items.
- ⚠⚠ Benchmark: 18 chains project < 2,000 post-warm-up iterations, 8 never left warm-up (n = 259 graft clones, ρ×0.1 arm);
  the stop rule was not applied in time because the waiter died with a session. Early projection biased low (first chains to
  finish warm-up are the cheapest). Run record updated; follow-up is Justin's call.
- 2026-10-25 (later) — three papers read, design discussion only (`notes/sciphy_notes.md` §G.4.55–G.4.57). **PPHMC** (Dinh et al.
  2017) and **M-HMC** (Zhou 2020) vs HwG: neither now — PPHMC is unrooted/non-clock only and static; M-HMC assumes discrete updates
  cheap vs gradients (ours 0.41 of a gradient at k = 30) and reports ESS per draw, not per compute. Hypothesis from recorded numbers:
  topology mixing is proposal-limited (a node proposed ≈ once per 15–20 iterations vs autocorrelation 50–100) ⇒ $K$-sweep proposed,
  not approved. ⚠ Correction flagged in §G.4.24 (PPHMC has no ultrametric version). **Phyloformer 2** (Blassel et al. 2025): NPE
  explained (training needs only the forward simulator); posterior calibration unshown (one alignment); their §2.2 KL direction is
  reversed relative to the loss. ⭐ Design: learned tree proposals corrected by the exact likelihood; independence-MH acceptance
  $2\Phi(-\sigma/\sqrt2)$ checked by simulation (e.g. 0.481 vs 0.480 at σ = 1); clade regeneration with size as tuning knob; no-ML
  step 0. Parked by Justin until the exact sampler is further along.

### Session — 2026-10-26: benchmark chains finished; first read; presentation showcase

136 of 144 benchmark chains returned draws (S1041/S1401, n = 322 grafted, never left warm-up). First read (probes, not Table B):
ASDSF < 0.05 in every n ≤ 210 configuration (0.007–0.025), > 0.05 in all four n = 259 grafted clones; 0 second-half divergences.
On 18 converged counting clones our $P(k=m^F)\ge0.94$ in 17. ⚠ S1341 (unconverged): $P(k=3)=1.00$ vs $m^F=2$, undiagnosed.
Parameter gate: μ (dropout hyper-level) fails R̂/ESS in 17/22 converged clones — the toy's known slow direction; gate amended by
Justin (before drawing) to the reported quantities + log posterior. Showcase (`analyses/2026-10_migration-benchmark/src/09_showcase.py`,
README "Showcase"), truth only, no Park: A (S0603 count), B (S0363/S0403 dating), C (ρ bracket), D (S0363 DensiTree).
⚠⚠ **S0603's P(3 seedings) = 0.68 is a uniform posterior over the three orderings of lineages that split 4.5 h apart** (36/32/33%;
~3.2 expected edits over 166 tapes could record the order) — honest uncertainty, but not evidence for the true count.
⚠ My B prediction (early tight, late wide) was wrong in emphasis: ancestor widths 2.0 vs 3.4 d; the seeding window (branch above
the ancestor) is the wide one, 10.5 d early. ⚠⚠ **C: a 10× ρ error shifts the liver-ancestor date 1.5–3.2 d, more than the
half-width, and every wrong-ρ interval excludes the true ancestor day** (2 clones). Bugs caught before reporting: A3's group
definition (nested liver cells), an O(draws²) npz access pattern.
Showcase revised the same day after Justin's reading: S0603 consensus dropped (its by-size layout of a three-way polytomy read
as one seeding); orders figure first with every seeding marked. **A3 (new, general):** shared defining edits per split vs posterior.
The low-confidence split had 0 edits written on its 4.5 h inner branch (≈3.2 expected) and 0 visible → posterior ≈⅓ each; a typical
confident split had 30 written / 29 visible → 100%. Over all 208 branches of S0603, posterior clade probability vs visible defining
edits: Spearman 0.71; 0 edits ⇒ 0.03–0.58, ≥2 ⇒ ≈1. Illustration on true-tree groups, not the posterior's computation.
A3 extended: an intermediate example (S0901 node 380: 2 edits written, 1 visible on a 1.9 h branch ⇒ true order 0.63) and the
edits marked on the order cartoons (● written once, ○ hidden, red ✕ = a coincidence the order would need). ⚠ Selection rule
amended after seeing candidates (the first rule picked a 0-edit split at 0.65 — disclosed as a caveat). ⚠ "~50:1 per shared
symbol" holds only for an average symbol; common symbols (4.4%) give ~1 in 23.
A4 symbol-frequency counterfactual (S0901 node 380): P(true order) 0.98 / 0.95 / 0.90 / 0.78 / 0.69 / 0.68 / 0.63 at symbol shares
0.1 / 0.3 / 0.6 / 1.8 / 3.1 / 3.4 / 4.4% (4.4% = symbol 1, the commonest). ⚠⚠ With the edit not seen: 0.67 — so the 0.63 is not
the edit's doing; the common shared symbol is ~neutral and the order preference comes from non-edit information. A3's intermediate
caption misattributed it. Low example's 36% vs ⅓: 1.1 MCSE — noise (cheap check).
Silencing counterfactual (Proposal 3): no split informed only by silencing exists (1 of 746, and it failed the filter); on the 10
usable candidates removing or restoring the inner-branch-silenced tapes moves P(true order) by < 0.02 — redundant with the 16–71
visible shared edits those long branches carry, not shown to be ignored.
A5 added-silencing what-if on the low split: P(true order) 0.36 → 0.54 (1 tape co-silenced) → 0.75 (2) → ≈0.86 (3, 2/20 choices
estimable); 5 not estimable by re-weighting. Shared silencing is used as evidence; ⚠ predicted "near 1 at j=1" was wrong (~2:1).
A4b branch-length closed form (one tape, one slot) vs engine: within 0.40 nats for 1–10 h inner branches; 0.74 at 19 h. Supports
Justin's reading (a shared edit on a short branch is weak). ⚠ At true heights the edit gives ~3:1 per alternative ≈ P 0.6 — my
A4 "correction" (0.63 not the edit's doing) now looks wrong; pending the "edit not shared" counterfactual.
Dating views (D1–D4, clock shape known): D2 calibration — painted clones 50/80/95% intervals cover 50/80/96% of true node dates
(3,407 nodes): honest; grafted 40/65/83% (over-confident); wrong ρ ×10 / ×0.1: 17/35/54% and 11/25/44%, biased late / early.
⚠⚠ Interval honesty depends on the tree prior; ρ must be sampled or bracketed for real data. ⚠⚠ D1/D3/D4 failed their rules:
date width does NOT track total edits on adjacent branches (Spearman +0.15) — hypothesis wrong, figures withdrawn, re-proposal owed.

## 2026-11-02 — the capture and analysis pipeline traced to source. NO COMPUTE

Justin's ask: understand what the raw reads would add before requesting them. Answer required
reading the pipeline, so the session became a full trace. **New notes: `notes/pipeline_trace.md`
(the trace, 11 sections, with the decision-point table §8 and the figure list §11) and
`notes/foundation_questions.md` (Q0–Q5 in one place — they had existed only in conversation).**
Sources: `github.com/choi-junhong/lung-xenograft-lineage` (Zenodo 10.5281/zenodo.21875723 — **code
only**, no data), Jihye's `/data1/choij10/jihye/Cancer_Lineage/`, the paper Methods.

⭐⭐ **The tapes are never aligned.** One cDNA pool → three libraries **split by amplicon size** →
GEX + ClonalBC on NovaSeq (R2 = 90), **TAPE on AVITI24 at R2 = 260**, median ~20,000 / 2,000 /
**15,000** reads per cell. Cell Ranger v9.0.1 adds the constructs as **custom features**, so recorder
reads carry `fx:Z:TAPE_TargetBC` with corrected `CB`/`UB`; `Step1a` then ignores alignment entirely
and parses `read.query_sequence` by **string matching** (flanks, `CATGCCCAAA`+10 nt TargetBC,
≤2-mismatch copies of the 14-nt monomer, inserts = what lies between). **The BAM is a tagged read
container; the biology comes out of a regex.**

⭐⭐ **The "None" degeneracy is a format artefact, not an assay limit.** The raw tables separate
three cases — row present with `Site1` empty (**captured, unedited**), row present with six `NA`
and `monomer_num=1` (**TargetBC seen, array unparsed**), and **no row** (not captured) — and
`Step5` stage 5's `fillna("None")` flattens all three. **Park's own `Step7a` already uses the split**
(docstring: `""` = detected but unedited, `NaN` = not detected), reading `*_TAPE_filtered.csv`, not
the edit table. ⇒ our zero-truncation apparatus is unnecessary one file upstream.
⚠⚠ **But the unparsed rows are NOT capture failures** — the two inspected carry `n_UMI` 19 and 37,
far above the floor, and both carried the **same** TargetBC. If parse failure is tape-specific it is
a manufactured near-constant dropout column — the exact shape that would inflate $\rho_{\rm tape}=0.25$
and could masquerade as heritable loss in row A9. **Two rows is not a measurement; quantifying it is
a proposal and it bears on recorded numbers.**

⭐ **The filter stack, fully reconstructed** (`pipeline_trace.md` §5, §8): stage 0 cell set =
**transcriptome** QC + Scrublet applied to tape data; stage 1 = 166 curated TargetBCs (hard-coded);
stage 2 = **winner-take-all on `n_UMI`** (where `n_UMI` and allele structure die); stage 3 **inert**
(both thresholds 0); stage 4 `TBC_COUNT_THRESHOLD = 100`; stage 5 pivot + `fillna`.
⚠⚠ Stage 4 is hard-coded **100 for every group** but the paper says **≥100 Initial/Subclone, ≥20
mice** — the deposited code does not reproduce the published mouse tables as written.

⭐⭐ **`f_rescale = 1.0839` is our censoring arrow $\bar E = E/(1-e^{-\mu})$, fitted as a constant.**
Park state the cold-tape fraction is "time-invariant over this window". It conflates **undetected
TargetBC** (capture, ~constant, and must be most of $f$ since $1.084\gg1.01$) with **unedited tape**
($e^{-\mu(t)}$, *not* constant). [DERIVED, from our $\hat\mu$] $1/(1-e^{-\mu})$ = 1.0615 / 1.0101 /
1.0045 at days 10/24/45. Their own `f_check`: day-24 1.0871 vs day-45 1.0791, a **0.74%** drift
against the **0.56%** the truncation term alone predicts — same order, same direction ⇒ "close
agreement is the evidence for constancy" is weaker than it reads. **Constructive fix available:
split $f$ into capture × truncation using our per-tape $\hat\mu$.**
⭐ Free cross-validation: their convention ("mean depth over tapes with ≥1 edit, censored at 6") is
**identical to our zero-truncated rung 3**, so their $E(10)=3.028$ and our $\hat\mu=2.848$ are
directly comparable. Their full published fit is in the repo at `demo/tree_input/clock/clock_params.json`
($A$ 4.9553, $\tau$ 10.7089, CIs, fit points, held-out in-vivo) — **we need not re-derive it.**

**FOUR CORRECTIONS, all mine, none moving a recorded number but two killing a claim I had made:**
(i) ⚠⚠ the bulk amplicon series is **days 17/24/31/38/45** — it does **not** supply the day-0–10
denominator, as I had said; **there is no measurement of any kind before day 10**, so the steepest
quarter of Park's clock is extrapolation from the functional form (a Q1 result needing no data).
(ii) ⚠⚠ `monomer_num` 7–12 is probably a **parser artefact** — `find_mutated_monomer` slides over
*every* offset and keeps *every* ≤2-mismatch hit, so overlapping hits both count. I had called it the
biggest gain from the raw layer; the prior has flipped. It survives as a defect check, and a sharper
one: `re.split` on overlapping matches emits empty sites that read as **unedited**, biasing $\hat\mu$
**down**. (iii) ⚠ "arms differ 2–6× in sequencing depth" used the **GEX** block of
`metrics_summary.csv`; tape recovery is governed by the **`Custom:` block (cols 21–34)**, never read,
on disk for all 16 captures. (iv) ⚠ depth-0 censoring is a **format** feature, not an assay feature.

⚑ **New untested mechanism:** libraries are separated **by amplicon size** and PCR favours short
products, so shallow tapes may amplify better ⇒ $\hat\mu$ biased **down**, more at day 45 than day 10
⇒ **overstates the decline**. With Poisson, $N{=}6$ and the alphabet threshold, that is **four
independent mechanisms all pushing the same way**: $S_3 = 0.25$ is more likely a lower bound on the
rate than an upper one.

**Disk census** (`pipeline_trace.md` §10). Present: BAMs + `.bai` every capture, `TAPE_raw` CSVs,
`metrics_summary.csv`, `molecule_info.h5`, the integrated Seurat `.rds`. **Absent everywhere under
`/data1/choij10`: `*_TAPE_filtered.csv` (full scan, zero hits) and `0_BulkAmplicon/*`** (also not in
the Zenodo deposit). ⚠⚠ **The lab copy does not match the published 16 captures** — Mouse3 has 2 of
3 members, Initial has 3 channels with only A1 at the final processing version, Mouse2 carries a
**fourth capture (R1-4) absent from the published group**, and **Mouse4 is fully processed and
excluded**.
⭐⭐ **`TAPE_filtered` is reconstructable without asking anyone**: Step5's only missing input is the
Seurat cell list, and **the EditTable's row index *is* that cell set** (stage 0 ∩ stage 4). Take
`TAPE_raw`, build `CellID`, intersect, restrict to the 166, take max-`n_UMI` per (cell, tape).
**Pass/fail is free and decisive — pivot and compare cell-for-cell against the EditTable we hold; an
exact match also confirms which processing version fed the published tables.** Clean for Mouse1,
Mouse2, Subclone; uncertain for Mouse3 and Initial. *(Proposal owed.)*

**⇒ NEXT, each its own proposal:** (1) read the `Custom:` columns; (2) the `TAPE_filtered`
reconstruction with the round-trip check; (3) quantify the high-UMI unparsed rows; (4) Q0 Step 0
re-posted with the rung-2 amendment; (5) Legs 1–2 once the UMI layer is in hand.
**Requests sent 2026-11-02:** permission for the `iris` directory + the BAMs. **Still genuinely
absent: `0_BulkAmplicon/*`.**
**⭐ Justin's next session is a TEACHING pass** — visualise the wet-lab library generation and the
script chain to the edit table, with figures; `pipeline_trace.md` §11 lists the six figures worth
drawing. No compute until that is done.

## 2026-11-03 — pipeline trace: teaching figs 1–4; the Step5 rebuild passes; "None" decomposed

`analyses/2026-11_pipeline-trace` (README per figure). Read permission for Jihye Park's directory granted
2026-11-02 (READ-ONLY). Teaching figs 1–3 (library generation; one read through `Step1a`; the "None"
collapse) built from design facts and Park's own code run on synthetic input.
⚠⚠ **Corrections recorded in `pipeline_trace.md`:** (i) `monomer_num` over-splitting does not occur on
clean arrays (exhaustive) ⇒ `monomer_num` = array site count ⇒ short arrays are a competing explanation for
$A = 4.96 < 6$; (ii) the "None" collapse happens twice (bare `pd.read_csv` merges `""`/`"NA"` on load);
(iii) **published Mouse3 = lab `Mouse4`**; the excluded mouse is lab `Mouse3`, plus Initial C1;
(iv) Step5/Step7a merge cross-capture barcodes.
✅ **Fig 4 (approved, run 2026-11-03):** rebuild = our EditTable exactly for Mouse1/2/3 + Subclone; Initial
fails (436 / 37.7M) and is excluded. Captured-but-"None" share 0.32–0.71% (mice), 2.64% (Subclone,
marginal). Unparsed ≤ 0.12% ⇒ to-do item 3 closed. In vivo, 14–38% of called cells reach the edit table.
⚠⚠ "Their cell filter is not applied in the delivered tables" (CLAUDE.md, Park data) was WRONG — an
artefact of the "None" degeneracy.
**Fig 5 (2026-11-03, approved):** Park's published clock plotted with its data. Resolution budget
reproduced exactly. ⚠ Mouse2/Mouse3 day-45 means exceed the asymptote $A$ (no defined date); the
tape-weighted pooled validation point dates to 50.0 d; late fit points invert 35.6 / 56.9 d for true 38 / 45.
**Q0 Step 0 (2026-11-03, approved):** new `analyses/2026-11_q0-rate`. Teaching fig T1 (hard wall vs room-left
saturation). Park's curve read through our model implies S₂ = 0.48, S₃ = 0.27 vs ours 0.45 / 0.25 ⇒ same
slowdown, dispute is the saturation shape; Park's fitted points are all in vitro ⇒ first read: no host-specific
slowdown. ⚠ Not independent of our captures; Legs 1–2 still needed.

## 2026-11-04/05 — Q0: tapes lose sites; closed-short tapes are read as open

`analyses/2026-11_q0-rate` (README sections "Step 1N" to "Fig L"); `notes/q0_draft.md` holds the full record.
- **Earlier the same day (2026-11-04):** T2 relabelled ("manuscript's"; per-tape diamonds removed). Write-up
  `writeup/q0_rate.tex`. ⚠ The argument "Park's 0.27 vs our 0.25 ⇒ no heterogeneity" is withdrawn (0.27 is a
  one-rate reading).
- **Step 1N (approved):** abandoned by its pre-set rule. ⚠⚠ `monomer_num` tracks depth on edited reads ⇒
  correction to `pipeline_trace.md` §3.
- **Read-level look:** m = d tapes have physically lost their unused units (`I1 M … I_d END`).
- **Step 1M (approved):**
  - short arrays fill over time (p = 0.60 → ≤ 0.11);
  - short on ~40% of edited entries on every tape vs 7.5% of unedited ⇒ editing-tied unit loss, mostly leaving
    the tape open (my two-hypothesis framing was not exhaustive).
  - ⚠⚠ **Moves S₃ = 0.25 / S₂ = 0.45 (overstated slowdown); magnitude via the Step 1c refit.**
- **Teaching reads** (gitignored): Park's parser reproduces 500 / 500 picks. ⚠⚠ More than one molecule per
  cell × tape barcode in 5–23 of ~165 picks per arm (copies or doublets) ⇒ winner-take-all may drive part of the
  short share.
- **Fig L (2026-11-05):** writable sites left at day 45 are over-counted 1.9–4.9× by a 6-site model.
  ⚠ Excluded entries are 7–13%, not ~2–3%.
- **Next (Justin, on hold):** quantify multi-molecule entries; within-clone heritability of length, timed against
  edits (disjoint-tape relatedness); then Step 1c.

## 2026-11-05 — Q0: second molecules per cell × tape (Steps 1D → 1C′)

`analyses/2026-11_q0-rate` (README "Step 1D" to "Step 1C′"); full proposals, abandons and numbers in `notes/q0_draft.md`.
- **Step 1D (approved): ABANDONED by rule** — "other clone" ≠ contamination (ClonalBC multi-integrants, separately
  labelled relatives). Kept: Δ_S < 0.6 pts in every arm ⇒ winner-take-all does not drive the short share.
- **Step 1D′ (approved): ABANDONED on Mouse3** — κ (first-two-insert identity on the other tapes) is cleanly bimodal, but a
  random-pair threshold fails in clone-dominated captures.
- **Step 1D″ (approved): ABANDONED by the gap rule** (Subclone_2 6.4% > 5%). ⚠ My p₂ estimator kept self-pairs (biased up).
  Recorded, not interpreted: unrelated ≤ 11% (upper bound); κ-free partner-clone excess +44 to +64 pts in Initial/Subclone/Mouse1.
- **Step 1C (approved, B = 20,000 disclosed): ABANDONED on Mouse3** (R_z > 0 in 72% < 80%).
- ⭐⭐ **Step 1C′ (approved, Tier A rule amended before the run), mice only:** clone-wide second copies are **inherited from the
  clone founder** — copy-prefix ratio ≥ 2 in 98 / 89 / 79% of 60 / 146 / 53 Tier A pairs (Mouse3/1/2), δ = 0 ⇒ the copy predates the
  tape's first edit; ≈ 1.5% of clone × tape combinations (≥ 20-cell clones; lower bound). Subclade gains: present-not-dominant in
  Mouse3 (9/26), not shown in Mouse2 (7/98) or Mouse1 (14/790, B-resolution-limited). Doublets called 0.3 / 2.1 / 0%.
- **Next (Justin):** two-array likelihood for multi-copy tapes; first a defensible per-cell tape-copy caller (proposal).

## 2026-11-06 — Q0 Step 1K: second molecules are real molecules, not chimeras or PCR derivatives

- **K1:** cross-tape spliced copies are immaterial. |excess| ≤ 0.11 pts in all 5 arms × classes (rule ≤ 5 pts); Tier A 0–3
  matches per 2–8 k molecules. Fig `q0_step1K1_chimeras.png`.
- **K2:** BAM re-parse with Park's Step1a reproduces 15/16 captures exactly (Initial_2 off by 0.009%). Tier A UMI ownership
  ω median 1.0 in all three mice (≥ 90% at ≥ 0.95) ⇒ separate molecules; abandon rule not hit. ⇒ **the 1C′ caveat is closed and
  its headline survives.**
- ⭐ ω is bimodal ⇒ the threshold-free molecule criterion Justin asked for. Park's n_UMI ≥ 2 rows are mostly derivatives.
- ⚠ The UMI flag (`src/11`: ≥ 3 UMIs, ≥ 20%) misses separate molecules (Initial 890 k vs 484 k flagged), so the 1D–1C′
  prevalences are lower bounds. The Tier A conclusions do not move. Origin is not decided by ω ⇒ K3.
- Proposed (not run): Step 1c(a), the observed-capacity refit of `37` (does truncation account for S₂/S₃?).
- **K2 follow-up (`src/25`, Justin's go):** mouse minors at ω ≈ 0 are 1-nt variants (94–97%).
  - Own-UMI different histories discarded by winner-take-all: 3.3–11.5% of entries; the old flag missed 19–31% of them.
  - ⚠⚠ Corrects "890 k vs 484 k" / panel d's 67–38%, which were mostly prefix molecules.
  - ⚠⚠ New: prefix molecules own their UMIs (Initial 75% of minors → mice ~2%) ⇒ RNA lag / stalled copy / unit loss. Possible
    day-10 depth bias; direction check owed.
- **Prefix-direction check (`src/26`, Justin's go):** own-UMI prefix molecules in 19.5% / 7.1% / 0.5–1.2% of entries (d10 / d24 / d45).
  - Direction ≈ 50/50; one edit apart; fits RNA lag.
  - Δ̄ = 0.143 / 0.047 / ≤ 0.008 edits/tape ⇒ material; the lag correction strengthens the slowdown (opposite to truncation).
  - ⇒ F2 proposed as an amendment to Step 1c(a).
- ⭐ **Decision (Justin): one-edit rule** (two qualifying molecules one edit apart ⇒ keep the deeper).
  - Fig `q0_prefix_lag.png`: the call changes in 10.15% / 3.52% / 0.17–0.54% of entries (d10 / d24 / d45).
  - ⚠ Under this rule Δ̄(d10) − Δ̄(d45) ≈ 0.096 ⇒ just below material, correcting "material".
- **Step K3 proposed** (lineage copy caller); Justin wants it settled before Step 1c(a).
- ⭐ **Decision (Justin): prefix rule** (any prefix ⇒ keep the deeper).
  - Genuine seconds remain in 3.5–12.3% of entries (median 4–6 UMIs, δ = 0 in 64–87%), so not ~0.
  - 22–35% of those entries carry ≥ 3 molecules ⇒ foreign share likely substantial ⇒ K3 Stages 1–2 decide.

## 2026-11-09 — Q0 K3-D: descriptive doublet and fork carrier-share distributions
- D1: in-vitro doublet mode (f ≈ 0.5–0.6; 14.4% / 11.2% of cells at f ≥ 0.3, ~¾ of in-vitro Y = 1 entries); mice few.
  - ⚠ Re-reads `src/30`'s in-vitro "genuine seconds" as mostly doublets.
- D2: high-share (s ≥ 0.5), low-Q pairs: 0.5–0.7% of testable pairs in vitro, 2.6–4.6% in mice; shuffled max 0.18–0.62.
- D3: the high band levels toward ~0.8 in the mice. The middle band is flat (subclade-like, M2/M3) or rising (weak copy, M1 /
  Subclone); Subclone shows leakage (Q ≈ 0.3).
- Calling method left to Justin; doublet-removed rerun of D2/D3 offered.
- **K3-D doublet follow-up (`src/31`, `src/32`):** high-f′ cells (f′ excludes the clone's modal fork) carry 1.85–2.75× tape UMIs
  ⇒ doublets, 14.2 / 8.5 / 2.4 / 0.4 / 0.2% of cells at f′ ≥ 0.3.
  - Copy pairs are robust to the cut (0.2–0.4).
  - ⚠ Mouse1's middle band was partly doublets.
  - `src/28` refactored with output unchanged.
- **K4 (`src/33`, `src/34`):** high-share copy pairs flip in 36–45% of clone-mates (median, all arms).
  - Copies are co-expressed 1:1; in the mice r ≈ r̂ and D ≈ 1–1.6 ⇒ sampling noise.
  - 0.03–0.30% of entries flipped, concentrated.
  - Middle band: Q separates copies from leakage.
  - ⇒ selection rule next.
- **K5a stopped and re-proposed; K5a′ run:** ψ_large separates contamination from copies (mice bimodal); K4 forks at 0.50–1.0.
  - ⚠ Shuffled tail to 0.60–0.79 ⇒ no clean gap by the pre-set guide.
  - Initial is a continuum (uninterpreted).
  - K5b cut pending Justin.
- **K5c stopped (Mouse3):** negative control 41 calls (> 3).
  - Diagnosed: the carrier-restricted shuffle is not a contamination null; copies' molecules return to their own clone.
  - ⚠⚠ The same flaw sits in K3-D's and K5a′'s shuffled references, so the K5a′ "no clean gap" verdict is withdrawn.
  - K5c′ re-proposed with uniform reassignment.
- **K5c′ abandoned by rule** (shuffled calls 4 / 31 / 34; Mouse1 positive control 76%).
  - Cause: asymmetric null.
  - The K5a′ shuffle redrawn with the uniform reference: null max ψ_large 0.27–0.46, none ≥ 0.5, vs K4 copy forks ≥ 0.50 ⇒ a clean
    gap in all arms.
- **2026-11-10: K5d proposed.** ψ_large cut set by the uniform contamination null (≤ 1 expected false pair per arm, B = 20). Awaiting go.
- **K5d mice run (2026-11-10):** cut 0.50 / 0.55 / 0.45; the eyeballed 0.5 survives (calls 0 / −8 / +1); K4 100%; Initial/Subclone running.
- ⚠⚠ **K5d stopped (2026-11-10):** the null was diluted (only analysed cells' molecules moved; strength 0.43–0.99). Mouse cuts and K5a′ 'clean gap' suspended; K5d′ proposed. Method schematic built (`src/40`).

## 2026-11-10 → 11-17 — Q0 copies: the K6 rule, its semi-synthetic tests, and the copies figure set (Acts I–IV)
Full record: `notes/q0_draft.md` (K5d → K6-F); write-up `analyses/2026-11_q0-rate/writeup/copies.tex`.
- **K6 replaces K5 (design Justin, 2026-11-10/12):** at every node (clone × tape × shared prefix) sibling branches conflict if one is at
  least as strong as the other in > τ of its cells with ≥ w_min such cells; keep the maximum-coverage mutually exclusive set, drop the
  rest with their subtrees, recurse. Exact solver = clique enumeration = brute force on 20,532 real node problems.
- **Synthetic truth (K6-S, 11-13/14):** Copy Test (a second tape of the same cells transplanted in) and Contamination Test (two unrelated
  clones pooled with their real traffic). Realism PASS in all arms. ⚠ Subclone false conflicts 4.6–12.6% in large units.
- **K6-T stopped by its own check (11-14):** "< 2 co-held cells" does not scale with unit size.
- **K6-E error budget (11-14):** Justin's flip definition (report from the copy winning fewer cells, majority recomputed);
  ⭐ adopted ties ½, τ 0.05, w_min 2. Copy flips removed 86–97% (mice, Subclone), 35% (Initial); contamination flips do not move.
- **K6-M dropped (Justin, 11-14):** the copy signature is real but the gain is marginal (ΔE −8.9 … +3.1 per 1,000).
- **Copies figure set, Acts I–IV (11-15/16), all gates exact.** I problem (≥ 2 histories in 3.3–12.3% of entries; copies flip coin-like);
  II how K6 decides (toy, gallery, decision map: 88–91% of directions untested ⇒ w_min governs); III the tests (renamed Copy /
  Contamination Test); IV budget, real-table cost (missing 0.14–1.31% of entries), residuals.
  - ⚠ Corrections, all mine: wrong claim that the Copy Test has no small copies; Contamination Test report colouring (no number moved);
    IV-3b "caught" definition met before K6 (the K6-T defect) ⇒ stopped, re-proposed as share of flips removed by co-detection;
    K6-S "genuine dominant dropped" is an upper bound.
  - ⚠⚠ The Subclone false-conflict example looks unlike ambient contamination (other clone's history at up to 30 UMIs in 18/143 cells).
- **w_min floor question PARKED (Justin, 11-16):** removing it adds ≥ 3.8–5.4 conflicting pairs per current one.
- **K6-F (11-16):** site-1 fragmentation F = 0.57 in Initial vs 0.04–0.12 in the mice (DECISIVE); it carries 95% of Initial's remaining
  copy flips, but Initial's clone-wide units still remove only 0.70 (MARGINAL; 0.91 at hosts ≥ 20 cells). Remaining flips 67–82%
  wrong-copy cells in every arm ⇒ a copy-level assignment rule, not w_min. ⚠ F ≈ 2× the rough prediction ⇒ possible handle on Λ_pre.

## 2026-11-17 — Q0 back to the rate: Step 1c redesigned on the refined table; Stages 1–2 run; the mark check fails
`analyses/2026-11_q0-rate` (README "Step 1c, Stages 1–2"); full record `notes/q0_draft.md` "DISCUSSION + DECISIONS (2026-11-17)" →
"RESULT (2026-11-17)".
- **Discussion (no compute):**
  - ⭐ Derived that F1 is exact for μ under write-tied loss whose marks are independent of time and of the cell.
  - Decisions (Justin): junk censored at Pr(X ≥ d+1); read-through at Pr(X ≥ d); junk entries added back after K6 only where they
    agree with it; unedited tapes stay dropped.
  - ⏸ Parked: junk molecules voting in K6 at clean depths; unedited as a copy category.
- **Stages 1–2 (approved):** refined table built, gates exact ×5. Refinement moves tape states < 1 pt.
- ⚠⚠ The mark check (condition (b)) is VIOLATED: −21 / −30 pts at j = 3 / 4, day 10 → 45, and also day 10 → 24 in vitro.
  - ⚠ My lag explanation, offered the same day, is wrong.
  - ⚠ The "construct-type" junk-tape label is confounded with inheritance.
  - Stopped before Stage 3 by the pre-set rule.
- **Stage 3 first estimate (Justin's go, after the expanded math), `src/63`:** R1 gate PASS.
  - Own capacity lifts S₃ 0.24 → 0.39 [0.36, 0.43] and S₂ 0.44 → 0.54 [0.44, 0.71]. Truncation explains ~20%; a ~2.5× slowdown
    survives. APPROXIMATE (mark check failed).
  - Order check, flagged junk and fit check all fine.
  - ⚠⚠ The mice disagree under F1 (Mouse1 0.35 vs 0.51 / 0.46).
- **Step C1 clone-matched S (Justin's go), `src/64`:** reweighting day 10 to the day-45 lineages gives S₃ 0.36 vs 0.41 (Δ_comp −0.05 [−0.11, −0.00]).
  - ⇒ Lineage turnover does not create the slowdown.
  - Per mouse and Subclone are uninformative (ESS).
  - ⚠ Two re-render identity checks had run early (wait-loop bug). Re-verified: identical.

## 2026-11-18 — Q0 Step 6C: capacity capped at 5
- `src/66` (Justin's go): own-capacity S₃ 0.391 → 0.382 (Δ₆ −0.009 [−0.015, −0.002]; null −0.002) ⇒ site 6 is not a driver.
- Under the hard wall, the cap raises S₃ by +0.054. That is the 5-site closed-short tapes re-scored, not site 6.
- The site-6 rate check is not triggered. ⚠ The mice bootstrap is stratified per mouse here (disclosed).

## 2026-12-04/05 — Q0 Step 1B / 1B′ (bulk clock) and Step D1 Part A (per-cell rate spread)
- **Step 1B** (`src/67`, `src/68`): re-scored Park's own bulk amplicon series at each tape's own capacity.
  Gates: our per-site percentages reproduce their `TAPE_Amplicon_Global_Summary.csv` at **max |Δ| = 0.00e+00**;
  re-fitting their series returns $A$ = 4.9555, $\tau$ = 10.7082, $\varphi$ = 1.0840 vs published 4.9553 / 10.7089 /
  1.0839 ⇒ **we have their clock procedure**. Free gate: our refined tables reproduce their published anchors.
- Own-capacity refit: $A$ **4.9553 → 5.0473** [5.0294, 5.0654], $\tau$ **10.7089 → 11.244**, day 34–45 record share
  **2.72% → 3.09%**. Both sit just outside Park's own published CI. **MARGINAL by the pre-set rule** (decisive needed
  >10% share or >1.5 d implied shift; got 3.09% and +0.88 d max) ⇒ report the defect, **do not claim a date correction**.
- ⭐⭐ **The surprise: array length is STATIC** across days 17–45 (~51% of reads shorter than 6 units at every
  timepoint) ⇒ short arrays are **constitutive, not write-coupled**. **Step 1B′** then showed capacity is *not* a
  fixed property of a TargetBC either — every tape carries the same molecule-to-molecule length mixture.
- ⚠⚠ **This kills the planned R1.1b answer**: *"A = 4.96 < N = 6 ⇒ per-tape rate heterogeneity absorbed into the
  asymptote"* is **not safe to quote**. Report **measured effective capacity** instead.
- ⚠ **Prediction wrong, recorded:** I predicted $A$ up, $\tau$ **down**. Both rose — the correction lifts late points
  proportionally more (+8.3% at day 17 vs +11.8% at day 45), so the curve bends *less*.
- **Step D1 Part A** (`src/73`, `src/74`): per-cell editing-rate spread. **CV ≈ 0.129** in the two arms where the
  measurement is admissible (Subclone 0.129 [0.118, 0.142]; Initial's robust core 0.129) — **two arms 14 days apart
  agreeing to ±0.001**, and less than half the marsupial $\mathrm{CV}(r_b)$ = 0.32 benchmark (§G.5.7).
- ⚠⚠ **DEFECT found the same day:** in the three mice the Part A likelihood is **DEGENERATE**. A cell with no
  exact-depth entry has no interior maximum — its profile is flat to 0.004 nats — so the argmax is set by float noise
  plus parabolic refinement and lands on a shared constant. Zero-open is a **cell** property ⇒ the same constant in
  both halves ⇒ manufactured covariance surviving the within-tape permutation (explains the four clusters Justin spotted
  and the G1 failures). ⇒ **the mouse CVs (0.300 / 0.359 / 0.399) are inadmissible — do not quote.** Net sign of the
  bias is **not** determined by inspection, so the verdict is *inadmissible*, not *biased by x*. No headline number moves.

## 2026-12-06 — Q0 Step D1 Part B: mixing manufactures ~14% of the slowdown
- `src/75`, `src/76` (job 17219833, 10 min 43 s, 2.28 GB, `-p cpu`). **Deterministic quadrature — no generator, no
  seed** (Justin's standing objection: the data should inform the simulator, not adjudicate it).
- All gates pass: G0 $S_3^{\rm het}$ = 1.000004 · G1 calibration 1.4e-13 over 166 tapes · G2 reduces to `37` at
  1.33e-15 live / 0 unreachable · G2b fitter bit-identical to `37.fit` · **G3 $S_3^{\rm het}$ = 1.000000 exactly at
  every CV** (the harness cannot invent the effect) · G4 restriction shifts observed $S_3$ 0.391 → 0.396 · G5 100.00%.
- **Answer:** at the measured CV 0.129, mixing manufactures **$\Phi$ = 0.136** of the observed slowdown; faking all of
  it needs **CV\* = 0.83 (lognormal) / 0.69 (gamma)**, 5.4–6.4× measured and 2.2–2.6× the marsupial 0.32.
  **Decisive against the artefact** by the pre-set rule, cleared even in the worst corner.
- Honest range across defensible inputs: **9–21% for $S_2$, 14–26% for $S_3$.** Mechanism: by day 45 the true record
  is ≈**13.6 write attempts into a mean capacity of 5.36 sites**, so a fast cell's tapes only say "≥ capacity".
- ⚠ **Not a correction.** First-order subtraction gives effective $S_3 \approx 0.48$ (~2.1× instead of ~2.5×), but a
  real correction needs the mixture inside `63`'s likelihood. **$S_3$ = 0.391 stands as recorded.**

## 2026-12-06 — the reviewer map refreshed; two stale CLAUDE.md lines corrected. NO COMPUTE
- ⚠⚠ Root `CLAUDE.md` claimed in **two** places that the referee comments had **not been seen**. They had:
  `refs/CancerLT-Response-v1.pdf` (3 referees) arrived **2026-10-29** and was mapped **2026-10-30**. The wording dated
  from 2026-10-11 and was never updated. Both corrected in place, flagged not silently overwritten.
- **`notes/reviewer_map.md` refreshed** (287 → 623 lines), nothing deleted; a dated REFRESH block prepended and ⚠⚠
  stale-entry pointers added to the three entries whose content moved.
- **The audit that prompted it: 64 of the 66 commits since 2026-10-30 are Q0.** Against ~25 in-scope referee items,
  one (R1.2) was substantially advanced, one (R1.1b) had its planned answer killed, one (R3-tech-3) partly advanced.
  **All of R1.5, all nine reporting/QC items, all three heritability items and R1.6's remaining half are at zero.**
- Recorded in the refresh: the §G.5 relaxed-clock results (⭐⭐ **§G.5.8 — a strict clock on non-clocklike data puts
  the true branch rate in the 95% HPD only 3–11% of the time**, which is the published explanation for our benchmark's
  measured 30–90% coverage of Park's intervals); Step C1 (lineage turnover does **not** create the slowdown,
  $\Delta_{\rm comp}$ = −0.052); Step 6C; D1 A/B; and the copies finding as it bears on R1.19.
- ⚠⚠ **Per-division vs per-time editing named as the sharpest open question under any dating claim**, with the
  identifiability result: the two are **exactly unidentifiable from a mean depth-vs-calendar-time curve**, so
  *"editing slows in vivo"* and *"editing is per-division and tumour cells divide slower"* are the same claim and the
  whole $S_2$/$S_3$ apparatus is degenerate with respect to it. `37`'s under-dispersion (0.44–0.91 vs 1) remains
  unexplained — a cell-rate CV of 0.13 raises the index by only ≈0.05.

## 2026-12-07 — ⭐⭐⭐ DIRECTION SET (Justin): the foundation is HERITABILITY, not the clock. NO COMPUTE
- Justin's question: are the comments so critical of the computational approach that we need a new foundation, and is
  dating the wrong chase? **My answer: a new foundation yes, a new framework no** — the critique is *evidence*, not
  architecture. And **dating is the wrong chase**, which our own `claim_audit.md` had already established.
- Three findings from the record decided it, all written **2026-11-02** and then not acted on for five weeks:
  §8.1 *"the calendar-tier claims are four numbers, not a paper"* and **the title survives withdrawal of every date**;
  F5 *"Figure 6 has no clock dependency whatsoever… the entire rate/capacity programme cannot touch it"*; and §8.4
  *"two threats are outside the rate/capacity programme entirely… **neither is helped by better rate estimates**."*
- **New analysis opened: `analyses/2026-12_heritability/`.** Its CLAUDE.md (297 lines) is the complete handoff —
  the claim under attack (Figure 6 / H1), the confound in three steps, what we already measured, the six referee
  items, the novelty argument, a four-rung ladder, the machinery inventory with paths, risks, and first actions.
  **`src/` is deliberately empty; nothing is approved.**
- **The confound, stated:** the colony trees use $d = 1-\mathrm{shared}/\sqrt{L_iL_j}$ with $L_i$ = total observed
  edits (a **capture** property); recovery odds rise **8.6× per SD of log total counts** ⇒ (A) output is inside the
  tree, (B) any output-correlated gene is "heritable" by construction, and ⭐⭐ (C) **colonisation is *defined* as
  recovery**, so the out-of-sample validation in three mice **shares the confound rather than breaking it**.
- ⭐ **We have already measured that its premise fails:** the normalisation needs *random* dropout, and `77_ladder.py`
  found lineage-structured dropout in **5/5 arms, strongest in Subclone (+8.31 nats/cell, $Q$ = 15.9%)** — the arm the
  349-gene set is defined on. ⚠ Net sign still unknown: PATH's incomplete-sampling bias runs the other way.
- ⭐⭐ **Why it is the novelty answer:** a barcode gives *membership* (one binary contrast); the typewriter gives
  *within-clone* structure, hence a **decay curve** of similarity against phylogenetic distance whose reciprocal is a
  **timescale in generations**. *"This state persists for ~N generations"* is what **two referees independently asked
  for** (R1.9, R3-major-3) and is only measurable with sub-clonal resolution.
- ⚠⚠ **Discipline recorded: do not rebuild PATH** (§H.3 — *"it exists, it's fast, it's in Nature Genetics"*). Ours is
  non-circular trees + a calibrated negative control + uncertainty.
- **Q0 parked** (root `CLAUDE.md` 0-RATE-PARKED). Its surviving product is the **observation model**, not $S_3$ —
  which is precisely what makes the heritability negative control Park-like rather than toy-like.
- **First actions recorded, none started:** (1) read the **`Seq-Self-count-corrected`** distance variant and its script
  in the lab copy (free, read-only permission already granted; `claim_audit.md` F5 suggests Park noticed this
  internally); (2) confirm ownership of R1.5(i)/(ii) and **find the revision deadline, which appears nowhere in the
  repo**; (3) read out the 96 counting + 48 dating benchmark chains, finished 2026-10-26 and never scored against
  truth; (4) then rung 1.
