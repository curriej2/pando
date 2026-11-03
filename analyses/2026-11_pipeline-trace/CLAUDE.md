# Analysis: the Park capture and analysis pipeline, traced and taught

**What this is.** The working directory for the referee-response programme's pipeline work
(`notes/foundation_questions.md`, `notes/pipeline_trace.md`). Opened 2026-11-02 for the TEACHING
pass: figures that show how the data was made, wet lab → libraries → Cell Ranger → `Step1a` →
`Step5` → edit table. The gated computations queued in `foundation_questions.md` §6 (the `Custom:`
columns, the `TAPE_filtered` round-trip, the high-UMI unparsed rows) will live here too, each
behind its own proposal.

**Inputs.** Park's code, cloned unmodified at `/data1/choij10/justin/tools/lung-xenograft-lineage`
(@01b7629); the manuscript `refs/metastasis_lineage_recording.pdf`. Since 2026-11-03 `src/04` reads Jihye's raw TAPE tables and Cell Ranger
cell lists READ-ONLY (`/data1/choij10/jihye/Cancer_Lineage/`, permission granted 2026-11-02).

**State (2026-11-02).**
- ✅ `src/01_fig_library_generation.py` → `figures/p1_library_generation.png` — teaching figure 1
  (one cell → one cDNA pool → three libraries). Cartoon; design facts only; † marks inferences.
- ✅ `src/02_fig_one_read.py` → `figures/p2_one_read.png` — teaching figure 2; runs Park's `process_chunk` unmodified on synthetic reads. ⚠⚠ found: clean arrays never over-count ⇒ `monomer_num` = array length; competing explanation for A < 6.
- ✅ `src/03_fig_none_collapse.py` → `figures/p3_none_collapse.png` — teaching figure 3 (run with `envs/park-cass` python). ⚠ found: `Step5`'s bare `pd.read_csv` merges `""` and `"NA"` on load; stage 2 can let an unparsed row erase a parsed call.
- ✅ `src/04_funnel.py` + `src/05_fig_funnel.py` → `figures/p4_funnel.png` (2026-11-03). Gate PASS exact 4/5 (Initial fails: 436 / 37.7M). π_U+π_P: mice 0.32–0.71% (holds), Subclone 2.64% (marginal). README "Figure 4".
- ✅ `src/06_fig_clock.py` → `figures/p5_clock.png` (2026-11-03): budget reproduced; ⚠ 2 of 3 held-out mice exceed A. README "Figure 5".

---

## PROPOSAL (2026-11-02): figure 4, the filter funnel + the "None" decomposition — ✅ APPROVED 2026-11-03, RUN (results: README "Figure 4")

**Question.** For each group, (a) how many cells and cell × tape entries does each Step5 filter remove,
and (b) of the entries the EditTable shows as all-`None`, what share is not captured, captured-unedited,
unparsed, or a real call erased at stage 2? *What changes:* every missingness number we hold (ρ_tape = 0.25,
the row-A9 events, the zero-truncated fits) assumes `None` = not captured. If unedited + unparsed are a
material share, those numbers measure a mixture and must be re-examined.

**Inputs (read-only, `/data1/choij10/jihye/Cancer_Lineage/`).** The 16 `TAPE-from-BAM` files mapped by barcode
(`notes/pipeline_trace.md` §10 box; published Mouse3 = lab Mouse4; Initial_2 = B1 `6th-ins_trimmed`); Cell
Ranger `filtered_feature_bc_matrix/barcodes.tsv.gz` per capture; our EditTables; the 166-tape list from Step5.

**Math.** Group $g$; cell $c$; tape $z$ ∈ the 166. Sets of cells:
$R$ = barcodes with ≥1 raw row (barcodes, not cells); $C = R\,\cap$ Cell Ranger called cells;
$S_4(T) = \{c : n_z(c) \ge T\}$ with $n_z(c)$ = number of distinct tapes carrying a stage-2 winner;
$F$ = EditTable rows. Stages 0 and 4 are per-cell predicates, so $F = C \cap S_0 \cap S_4$ and the stage-0
removal inside $C \cap S_4$ is exactly $|C\cap S_4| - |F|$, **provided $F \subseteq C \cap S_4$** (checked;
$\min_{c\in F} n_z(c)$ identifies the $T$ actually used, 100 vs 20).
Entries $e=(c,z)$, $c\in F$: $166\,|F|$ of them. Each all-`None` entry is classed by its stage-2 winner in a
rebuild read with `keep_default_na=False`: **N** no raw row after stage 1; **U** winner sites all `""`;
**P** winner `NA`×6 (`monomer_num` 1); **P\*** ⊂ P, a parsed row existed and lost on `n_UMI`.
Shares $\pi_N,\pi_U,\pi_P$ (dimensionless, sum to 1, denominator = all-`None` entries of $g$); $\pi_{P^*}$ same
denominator. Also median `n_UMI` (UMIs/entry) of P winners vs parsed winners. Model cross-check: under our
Poisson clock the expected unedited share of *captured* tapes is $e^{-\hat\mu}$ (≈5.8% Initial at
$\hat\mu$ = 2.848; ≈0.45% mice at 5.407), compared against $U/(U + \text{parsed entries})$.
Grouping key: (CellID, TargetBC) primary; (cBC, TargetBC) as Step5 does, reported alongside to size the
barcode merge.

**Gate (pre-specified).** Round-trip: pivot the rebuild exactly as stage 5 does and compare with our EditTable
entry by entry (string equality). PASS = 100% identical in a group; otherwise that group is reported as a
version mismatch and excluded from the decomposition. **Abandon** if it fails in all three clean groups
(Mouse1, Mouse2, Subclone): we do not understand the pipeline ⇒ stop and re-propose.

**Confounds.** *Defeated:* version ambiguity (gate); stage 0 vs 4 inseparability (commutation identity).
*Not defeated:* (i) the classes trust Step1a's parse — P mixes construct defects (1-site arrays, per tape)
with degraded reads, and U includes short arrays' unedited reads; the split says *how much*, not *why*
(that is the per-TargetBC follow-up, to-do item 3). (ii) Initial_2 comes from the pre-`fx-filter` version —
a round-trip failure there is a provenance answer, not a bug. (iii) Not a depth/recovery test (Q5): stage 4
is depth-selective by construction and this only counts what it removes.

**Output.** *Table 1 per group* (5): rows R / C / stage 1 / stage 2 / $S_4(T)$ / F; columns *cells*, *entries
(cell × tape)*, *removed vs previous row (%)*. *Figure 4:* five small-multiple horizontal funnels, cells on a
log axis, threshold labelled per bar, plus one stacked bar per group splitting all-`None` entries into
N / U / P (P\* hatched). *Table 2:* group · all-None entries · $\pi_N$ · $\pi_U$ · $\pi_P$ · $\pi_{P^*}$ ·
median n_UMI P / parsed · $e^{-\hat\mu}$.
**Reading rule.** $\pi_N = 1$ is the assumption in force. $\pi_U+\pi_P < 0.02$ ⇒ assumption holds, one line in
the notes. 0.02–0.10 ⇒ marginal: re-check the two most exposed numbers (ρ_tape; A9 per-tape unanimity).
> 0.10 ⇒ decisive: missingness analyses re-run on the split. Median n_UMI(P) ≫ median n_UMI(parsed)
⇒ "unparsed ≠ capture failure" confirmed.

**Cost.** One Slurm job per group, `-p cpu` (never `lesliec`), Mouse3 first to measure MaxRSS; ~5 GB of raw CSV
in total. Aggregate JSON committed; per-entry tables gitignored (they carry barcodes).

---

## PROPOSAL (2026-11-03): figure 5, Park's recorder clock and where its data sit — ✅ APPROVED 2026-11-03

Posted in chat; summary. **Question:** which days of the clock are pinned by measurements and which are
form-only; does the held-out day-45 validation hold? **Math:** $E(t)=A(1-e^{-t/\tau})$, $A$ = 4.9553 sites/tape,
$\tau$ = 10.7089 d, $f$ = 1.0839; record rate $dE/dt=(A/\tau)e^{-t/\tau}$; window share $[E(b)-E(a)]/E(45)$; inverse
$t(E)=-\tau\ln(1-E/A)$, defined only for $E<A$; band = Park's own sensitivity fits (single-cell-only $A$ 4.9052,
$\tau$ 10.4112; bulk-raw-only $A$ 4.5843, $\tau$ 10.8697). Nothing fitted. **Inputs:** Park repo
`demo/tree_input/clock/clock_params.json` + `clock_fit_points.csv` (public). **Caveats:** joint bootstrap not
deposited (marginals only), so no invented band; residual bootstrap holds anchors fixed; ⚠ Mouse2/Mouse3 day-45
means exceed $A$. **Output:** panel a (curve, band, anchors, bulk raw→rescaled, mice, shaded 0–10 / 10–17 d, inset
zoom at day 45); panel b (record share vs time share, five windows). Reading rule: depths dated into 0–10 d are
extrapolation; $E\ge A$ has no date; record share > time share ⇒ window well resolved.
