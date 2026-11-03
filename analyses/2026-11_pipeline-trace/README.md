# The Park pipeline, traced — findings and figures

Companion to `notes/pipeline_trace.md` (the trace) and `notes/foundation_questions.md` (why).

## Teaching figure 1 — one cell, one cDNA pool, three libraries (2026-11-02)

`figures/p1_library_generation.png`, from `src/01_fig_library_generation.py`. A cartoon: every
label is a design fact from the Methods ("Plasmid design and cloning", "Single-cell library
preparation and sequencing") or from `Step1a`; items marked † are inferred.

**What it shows.** The three read-outs come from three kinds of transcript in the same cell:
endogenous mRNA, the mRFP transcript carrying each tape's six-site array and TargetBC, and the
Puro–Luc transcript carrying the ClonalBC. Both barcode transcripts are built with a Read2N
primer site on one side and a capture sequence (CS1) on the other. Inside one droplet they all
receive the same 16-nt cell barcode, and each molecule gets its own 12-nt UMI. The pooled cDNA is
amplified with Feature cDNA Primer 3 so that the Read2N-carrying barcode cDNA co-amplifies. A size
selection then separates long transcriptome cDNA from the short barcode amplicons. The transcriptome
library is fragmented; the barcode libraries are built by PCR on whole amplicons†. The TAPE library
is read on an AVITI24 with R2 = 260, long enough for one read to span both of `Step1a`'s flanks.
The three libraries are rejoined only afterwards, by cell barcode, in Cell Ranger, and cells are
called and QC'd on the transcriptome.

**Three consequences** (from `pipeline_trace.md` §2; figure markers ①–③):
1. Tape recovery is set by the TAPE library's depth (~15,000 reads/cell median), not the
   transcriptome's (~20,000).
2. The cell set is chosen on the transcriptome, then applied to tape data.
3. ⚑ Untested: each insert adds 7 nt (≤42 nt per array), so a short-product PCR bias would
   under-read deep tapes and bias $\hat\mu$ down.

**Open points marked on the figure.**
- † The pegRNA is expressed from U6 (Pol III, no poly(A)) and carries no capture sequence in the
  described construct ⇒ inferred not captured. Consistent with the tape → symbol map being
  unknown (live thread 0b).
- ? The Methods say the purification "separate[s] three libraries by amplicon size", but the
  standard 10x step 2.3 is a two-way split (long cDNA vs short feature products)†. Whether TAPE
  and ClonalBC part by size or only through their different construction PCRs is not stated.
- † Capture route of the tape transcript: the construct carries CS1 *and* (as an EF1a-driven
  mRFP transcript) presumably a poly(A) tail. Which route dominates is not stated. Not pursued.

## Teaching figure 2 — one TAPE read, and what Step1a makes of it (2026-11-02)

`figures/p2_one_read.png`, from `src/02_fig_one_read.py`. Panel A: a synthetic R2 for a 3-edit
tape, to scale, built from `Step1a`'s constants plus the array-end spacer `AAGAGCTCGCTGTA` seen in
the repo's public demo. Panel B: the parse as code. Panel C: **Park's own `process_chunk`, imported
unmodified** (pysam stubbed; no BAM opened), on five synthetic reads. No data from Jihye Park's
directory was read.

**Read anatomy.** `G` · `CGGCCGC` · key `GGA` · monomer 1 (the left flank ends here) · six sites,
each `NNNN·GGA` or empty, separated by monomers 2–6 · array end `TGATGGTGACTACATCTA` (a truncated
monomer whose `TGG` is site 6's PAM) · spacer · `CATGCCCAAA` · TargetBC · `GCTTTAAGGC`. The right
flank sits at nt 157 (unedited) to 199 (6 edits), so **R2 = 260 has 61 nt to spare**.

**What the parser returns** (panel C):

| read | Site1…Site6 | `monomer_num` | becomes |
|---|---|---|---|
| unedited, 6-site | six `""` | 6 | captured, unedited |
| 3 edits | 3 symbols + three `""` | 6 | normal |
| 3 edits, array end missing 1 nt | 3 symbols, `""`, `""`, 51-nt junk | 6 | Site6 = constant junk; note `MONOMER_END` |
| unedited, 4-site (hypothetical) | six `""` | **4** | indistinguishable from a 6-site unedited tape except by `monomer_num` |
| 1 edit, 1-site (hypothetical) | `NA`×6 | **1** | the "unparsed" row |

**⚠⚠ Checked (exhaustive for clean reads): the sliding window never over-counts on the designed
array.** All 256 symbols × 6 positions return `monomer_num` = 6 with the site intact. This reverses
this morning's "monomer_num 7–12 is probably a parser artefact". `monomer_num` on a clean read is
the array's site count, and it opens a competing explanation for $A = 4.96 < 6$ (short arrays).
See the ⚠⚠ box in `notes/pipeline_trace.md` §3.

## Teaching figure 3 — five situations, one token (2026-11-02)

`figures/p3_none_collapse.png`, from `src/03_fig_none_collapse.py`, run under Park's env
(pandas 2.3.3). One cell, five tapes, pushed through the same pandas calls `Step5` makes; every grid
is drawn from the resulting data frames.

| tape | raw (`TAPE_raw`) | after load + stage 2 (`TAPE_filtered`) | EditTable | Step7a reads it as |
|---|---|---|---|---|
| A | 2 symbols + four `""` | 2 symbols + NaN×4 | 2 symbols + `None`×4 | depth 2 |
| B | six `""`, mon# 6 | NaN×6, mon# 6 | `None`×6 | depth 0 (unedited) |
| C | `NA`×6, mon# 1, 37 UMI | NaN×6, **mon# 1** | `None`×6 | dropout |
| D | no row | no row | `None`×6 | dropout |
| E | parsed (4 UMI) + `NA`×6 (9 UMI) | parsed row **dropped**; NaN×6, mon# 1 | `None`×6 | dropout |

⚠ **The collapse happens twice:** the bare `pd.read_csv` merges `""` and `"NA"` on load, and stage 5
merges captured with not-captured. Stage 2 can additionally erase a parsed call in favour of a
higher-UMI unparsed row. See the ⚠ box in `notes/pipeline_trace.md` §4.

## Figure 4 — the Step5 funnel and the decomposition of "None" (2026-11-03, RUN)

`src/04_funnel.py` (Slurm, Park's env, pandas 2.3.3; Jihye's directory read-only) →
`results/funnel_<group>.json`; `src/05_fig_funnel.py` → `figures/p4_funnel.png`. Proposal: analysis
CLAUDE.md, approved 2026-11-03. Jobs 6624199 (Mouse3, 2.9 GB, 28 s), 6624237–40 (≤ 20.4 GB, ≤ 4 min).

**Gate (pre-set): rebuild with Step5's own logic and key (`cBC`), compare with our EditTable entry by entry.**
PASS with **0 mismatches** for Mouse1 (12,183,072 site entries), Mouse2 (6,871,404), Mouse3 (2,892,384),
Subclone (39,447,576). **Initial FAILS: 436 of 37,658,760** ⇒ excluded from the decomposition by rule
(Initial_2 could only be rebuilt from the pre-`fx-filter` file). Under the CellID key every group differs a
little (481 / 1,300 / 2,492 / 55,722 site entries): that is the cross-capture barcode merge, see below.
⇒ **Our four passing tables ARE Step5's output** at T = 20 tapes (mice) and T = 100 (Subclone); every cell
in them clears its group's floor under Step5's key.

**Decomposition of all-`None` cell × tape entries** (CellID key; the cBC key agrees to 0.002 points).
Reading rule (set before the run): $\pi_U+\pi_P$ < 2% ⇒ "None ≈ not captured" holds; 2–10% marginal; > 10% decisive.

| group | all-None entries | $\pi_U$ captured-unedited | $\pi_P$ unparsed | $\pi_U+\pi_P$ | $\pi_{P^*}$ call erased |
|---|---|---|---|---|---|
| Mouse2 | 457,191 | 0.28% | 0.05% | **0.32%** | 0.002% |
| Mouse1 | 799,621 | 0.62% | 0.02% | **0.64%** | 0.004% |
| Mouse3 | 212,706 | 0.58% | 0.12% | **0.71%** | 0.003% |
| Subclone | 1,439,935 | 2.62% | 0.02% | **2.64%** — marginal | 0.005% |

- **Mice: holds.** **Subclone: marginal**, almost entirely captured-unedited tapes. Per the rule, re-check
  the two most exposed numbers (ρ_tape; A9 per-tape unanimity). That is its own proposal.
- **Unparsed rows are negligible** (≤ 0.12% of None entries), and an unparsed row beats a real call at
  stage 2 in ≤ 0.005%. ⇒ The worry that tape-specific parse failure manufactures dropout (to-do item 3) is
  **closed by magnitude**.
- **Unparsed rows carry ordinary UMI depth**: median 4–9 UMIs against 5–8 for edited calls (IQRs overlap).
  The two rows inspected on 2026-11-02 (19 and 37 UMIs) were atypical. "Unparsed ≫ parsed" (the reading
  rule's confirmation) is **not** met; they look like ordinary captured molecules that failed to parse.
- **Model check, from data the clock fits never saw:** the unedited share of captured tapes vs the
  Poisson-clock prediction $e^{-\hat\mu}$ at the arm's median $\hat\mu$: Mouse3 0.46% vs 0.45%, Mouse1 0.40% vs 0.45%,
  Mouse2 0.18% vs 0.45%, Subclone 0.73% vs 1.00%. Same order everywhere. ⚠ Median-tape plug-in, not
  averaged over tapes: heterogeneity would push the prediction *up*, so these are not a precision test.

**Funnel (cells; % kept vs the step above).** Biggest loss in the mice is before Step5 starts:

| group | called cells | with ≥1 TAPE row | stage 4 floor | edit table | kept overall |
|---|---|---|---|---|---|
| Initial | 42,044 | 41,967 (100%) | 37,801 (90%, T=100) | 37,810 | 90% |
| Subclone | 47,160 | 46,629 (99%) | 39,579 (85%, T=100) | 39,606 | 84% |
| Mouse1 | 32,436 | 16,093 (**50%**) | 12,585 (79%, T=20) | 12,232 (97%) | 38% |
| Mouse2 | 27,563 | 11,117 (**40%**) | 7,464 (68%, T=20) | 6,899 (92%) | 25% |
| Mouse3 | 21,006 | 6,060 (**29%**) | 3,811 (64%, T=20) | 2,904 (76%) | **14%** |

(Stage 1, the 166 tapes, keeps 98–100% of cells. The last step is stage 0, the transcriptome QC, computed as
$|C\cap S_4|-|F\cap C\cap S_4|$: 907 / 566 / 355 cells in Mouse3 / 2 / 1; 5–6 cells in vitro. ⚠ Under the
CellID key a few merged-barcode cells sit in F but not in $S_4$ (1–32 per group), which is why the in-vitro
edit table slightly exceeds the stage-4 count; the subset holds exactly under Step5's cBC key. The Initial
row uses the pre-`fx-filter` file for Initial_2 and failed the gate: indicative only.)
⇒ **In vivo, the edit table holds 14–38% of Cell Ranger's cells; in vitro 84–90%.** That is the
recovered-vs-non-recovered selection referees raise (R1.5), quantified per mouse.

**Found along the way (not in the proposal; recorded, not pursued):**
- ⚠ **Cross-capture barcode merge is real**: 2 / 8 / 18 / 264 / 212 edit-table cells (Mouse3 / 2 / 1 /
  Subclone / Initial) share a barcode with a cell from another capture of the same group, and Step5 and Step7a
  merge them at stage 2. Small, but it reaches Park's trees.
- ⚑ **Stage 2 discards most raw rows**: e.g. Mouse3 1,409,520 rows on the 166 tapes → 346,164 winners, so
  about 4 distinct site patterns (each ≥ 2 UMIs) per cell × tape. How much of an entry's UMIs the winner
  holds ("winner purity") is unmeasured. It bears on copy number (§H.9) and on call reliability.
- ⚑ The first rows of the raw Mouse3-LV table show fully edited tapes with `monomer_num` = 5 (five
  inserts, no empty sixth site), i.e. 5-site arrays. Consistent with the short-array point (fig 2); untabulated.

## Figure 5 — Park's recorder clock and where its data sit (2026-11-03)

`src/06_fig_clock.py` → `figures/p5_clock.png`, `results/clock_arithmetic.json`. Plots Park's **published**
fit (`demo/tree_input/clock/`); nothing refitted. Proposal approved 2026-11-03 (analysis CLAUDE.md).

- **Resolution budget reproduced exactly** from $A,\tau$ alone (record share / time share): day 0–3
  24.8% / 6.7% · 3–10 36.8% / 15.6% · 10–21 25.6% / 24.4% · 21–34 10.0% / 28.9% · 34–45 2.7% / 24.4%. The
  notes' numbers (CLAUDE.md 0-NOW) stand.
- **The shape before day 17 rests on one point.** Nothing is measured before day 10; between 10 and 17
  there is only the day-10 single-cell anchor. The day 0–10 window holds **61.6%** of the day-45 record, and
  its shape is the functional form.
- ⚠ **Two of the three held-out mice sit above the asymptote.** Mouse2 4.999 and Mouse3 5.038 sites/tape
  vs $A$ = 4.955 ⇒ the inverse clock $t(E)=-\tau\ln(1-E/A)$ is **undefined** for their day-45 mean. Mouse1
  (4.830) dates to **39.3 d**; the tape-weighted pool (4.909) that Park report as the validation dates to
  **50.0 d**. The pooled residual of +0.027 hides per-mouse residuals of −0.05 / +0.12 / +0.16 sites/tape.
  ⚠ E is a mean over *recovered, edited* tapes, which the notes already flag as depth-biased upward, so
  this is a tension to review, not a refutation of the clock.
- **Late dates are fragile even on the clock's own fit points.** The rescaled bulk day-38 and day-45 points
  (residuals −0.037 / +0.049 sites/tape; fit RMSE 0.027) invert to **35.6 d and 56.9 d**. This is the
  $dX/dd$ sensitivity of the resolution budget in its rawest form.
