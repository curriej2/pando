# The Park capture and analysis pipeline, traced to source

**Written 2026-11-02. No compute.** Everything below was read from one of four sources, and each
claim is tagged with which:

- **[CODE]** `github.com/choi-junhong/lung-xenograft-lineage` (Zenodo DOI 10.5281/zenodo.21875723;
  the deposit is **code only** — one 1.2 MB zip, no data).
- **[DISK]** `/data1/choij10/jihye/Cancer_Lineage/` — Jihye Park's working directory.
  ✅ Permission to read granted 2026-11-02. READ-ONLY: never write, delete or edit there.
- **[MS]** `refs/metastasis_lineage_recording.pdf`, Methods.
- **[DERIVED]** our own arithmetic, marked where it has not been verified against their numbers.

Purpose: a reader should be able to follow one read from the flow cell to a cell in the edit table,
and see every point where a threshold or a definition was chosen. §8 lists the decision points in
one table; §9 lists what each stage destroys.

> ### ⚠ CORRECTIONS 2026-11-02 (later the same day), from Park's `steps.tsv`, `config.yaml` and the `Step7a` header
>
> Read from the local clone `/data1/choij10/justin/tools/lung-xenograft-lineage` (@01b7629). No
> recorded number moves. One planned proposal is reframed; one blocker is partly settled.
>
> 1. **§5 stage 4 / §8 D12 is not "unreconciled".** Park's own `Step7a` header says the deposited
>    `Step5` wrote every EditTable at `tbc_count ≥ 100`. The published analysis used **20 for the
>    mice** (`config.yaml` `tbc_count_threshold_by_group`: Initial/Subclone 100, else 20), and
>    `Step7a` **rebuilds** the edit table from `*_TAPE_raw.csv` at that threshold instead of reading
>    the EditTable. Their stated reason: at ≥100 the three dated clones keep 89/153/136 cells instead
>    of the published 154/210/177. ⇒ The published trees do not come from the deposited EditTables.
> 2. **§5 stage 3 / §8 D11 "inert" holds for the deposited code only.** `config.yaml`: entropy
>    threshold 0 "*published run used 2*", cell-count threshold 0 "*published run used 10*",
>    matching the lab filenames `Ent2-CBC10-TBC20`. Whether it removes anything in practice is
>    unmeasured (our tables keep all 166 tapes).
> 3. **Our held EditTables are probably not the deposited ones.** Check probe on
>    `data/cancer_metastasis/Mouse3_EditTable_filtered.csv` (2,904 cells): the fewest tapes with an
>    edited Site1 in any cell is **1** and the 5th percentile is **25**. That counts *edited* tapes, a
>    lower bound on recovered ones because "None" also covers captured-unedited tapes. But at
>    ~5.4 edits/tape a captured tape is almost never unedited, so such cells could not have passed
>    a ≥100-recovered filter. The §10 round-trip is still decisive, because it keys on our row
>    index rather than on any threshold. "Which version?" now has several candidate answers.
> 4. **§6/§10 "absent" ⇒ "deposited, not yet public".** The repo README lists `0_BulkAmplicon/` and
>    `5_TAPE/` (incl. per-group long `TAPE_filtered` tables) under **GEO GSE339406**, which is
>    private under review (engine CLAUDE.md, line ~1024). ⇒ **Ask for the GEO reviewer token**: one
>    request instead of several file requests, and it unblocks Q0 Leg 3.
> 5. **Dated-clone cell counts** (blocker in CLAUDE.md 0-SAMPLING): `config.yaml` `dated_clones`
>    gives Mouse2 GCATTAGCGA 154 (153 after the collision screen), Mouse3 GCATTAGCGA 210 (208),
>    Mouse3 TTTGGAAACC 177 (176). This matches two of Justin's 153/208/229; the third does not match.
>    Unreconciled against the paper.

---

## 1. The experiment, in time

[MS, CODE/README]

| day | event |
|---|---|
| 0 | Cre switches on the prime editor (LSL-PEmax-P2A-mClover3). **Recording starts.** |
| 3 | clonal bottleneck |
| 10 | orthotopic transplant into left lung, 3 mice. **Pre-TX pool ("Initial") captured here.** A parallel in vitro culture continues. |
| 17, 24, 31, 38, 45 | **bulk amplicon** profiling of the parallel culture |
| 24 | single-cell capture of the monoclonal colonies ("Subclone") |
| 45 | harvest; every organ with visible metastasis dissociated, FACS-purified mRFP+ |

Cell line NCI-H1299, clone **Founder-39**, carrying **166 TAPE arrays × 6 recordable sites = 996
sites**, plus a static ClonalBC on the luciferase transcript. 105,260 cells over 16 captures.

⚠⚠ **Recording starts at day 0 but the first single-cell measurement is day 10.** Nothing observes
the interval that carries the steepest part of the record. See `notes/foundation_questions.md` Q1.

---

## 2. Wet lab: one cDNA pool, three libraries

[MS, "Single-cell library preparation and sequencing"] — **this is the part to draw first.**

Sorted mRFP+ cells → **GEM-X Single Cell 3' v4** (10x). Then the key deviation:

> Feature cDNA Primer 3 replaced the standard cDNA primers so that the Read 2N primer was included
> and **TAPE cDNA co-amplified**, and the v3.1 purification was used to **separate three libraries
> by amplicon size**.

So the tape is **not** a separate assay on separate material. It is transcribed, captured in the
same GEM, reverse-transcribed into the same cDNA, and then **split out by size** at purification:

| library | what it reads | construction | index kit | instrument | read geometry | median depth |
|---|---|---|---|---|---|---|
| whole transcriptome | cell state | standard | Dual Index TT | NovaSeq 6000 / X Plus | 28/10/10/**90** | ~20,000 reads/cell |
| **TAPE recorder + TargetBC** | lineage | Cell Multiplexing Library Construction, PrimeSTAR GXL in place of Amp Mix | NT | **AVITI24** (Element) | 10/10/28/**260** | **~15,000 reads/cell** |
| ClonalBC | clonality | CRISPR Screening Library Construction | NN | NovaSeq | 28/10/10/90 | ~2,000 reads/cell |

⭐ **R2 = 260 bp on the TAPE library** is the design constraint that matters: the read must span the
whole array (TargetBC + six monomers + whatever was inserted between them) in one piece. That is why
the tape goes on a different instrument from everything else.

**The constructs, as captured** [MS, "Plasmid design and cloning"; added 2026-11-02]:

| transcript | promoter | barcode flanks | captured? |
|---|---|---|---|
| endogenous mRNA | — | — | poly(A) |
| `PB-U6-pegRNA-NNNNGGA-EF1a-mRFP-TAPE-TargetBC` → **mRFP–TAPE** | EF1a (Pol II) | array + 10-nt TargetBC between **Read2N** and **CS1** | yes (CS1 and/or poly(A) — route not stated†) |
| same plasmid → **pegRNA** | **U6 (Pol III)** | none described | **inferred no**† (no poly(A), no capture sequence) ⇒ consistent with the TargetBC→symbol map being unknown (thread 0b) |
| `pLenti-EF1a-Puro-P2A-Luciferase-ClonalBC-WPRE` → **Puro–Luc–ClonalBC** | EF1a | 10-nt ClonalBC between **Read2N** and **CS1** | yes |

In R2's reading direction the TAPE read is: `CGGCCGCGGA`+first monomer (flank) → array (sites
between monomer copies) → `TGATGGTGACTACATCTA` (array end) → `CATGCCCAAA` → **TargetBC** →
`GCTTTAAGGC` [CODE `Step1a`]. Both flanks must be in one read, so the amplicon cannot have been
fragmented. That is the reason for R2 = 260.

⚑ The Methods' "separate three libraries by amplicon size" is stronger than the standard 10x step
2.3, which is a two-way split (long cDNA vs short feature products)†. How TAPE and ClonalBC part is
not stated: by size, or only by their different construction PCRs.

**Teaching figure 1 built:** `analyses/2026-11_pipeline-trace/figures/p1_library_generation.png`.

**⇒ Three consequences we had not been carrying.**

1. **TAPE recovery is governed by the TAPE library's depth, not the transcriptome's.** They are
   different libraries, different instruments, different depths.
2. **The cell set is defined by the transcriptome** (Seurat QC + Scrublet, §5 stage 0) and then
   applied to the tape data. A cell can be GEX-deep and TAPE-shallow.
3. ⚑ **Untested hypothesis [DERIVED]:** inserts lengthen the amplicon (~7 nt each, up to ~42 nt on a
   ~150–200 nt array), and PCR favours short products. If so, shallow tapes amplify better, $\hat\mu$
   is biased **down**, and more so at day 45 than day 10 ⇒ **overstates the rate decline**. Same
   direction as the Poisson and $N{=}6$ assumptions. Cheap test: reads-per-UMI vs insert content
   within a cell, from columns we already have.

---

## 3. Alignment: there isn't any

[MS; CODE `Step1a_tape_from_BAM_pipeline.py`; DISK the same script in each `TAPE-from-BAM/`]

Cell Ranger **v9.0.1** against human **GRCh38**, *with the recording constructs added as custom
reference features*. Feature definitions [DISK `feature_reference.csv`]:

```
id,name,read,pattern,sequence,feature_type
Luc_ClonalBC,Luc_ClonalBC,R2,5PAAGCAGTGGTATCA(BC),ACGCAG,Custom
TAPE_TargetBC,clone39_TargetBC,R2,5PGCGGCCGCGGATGA(BC),TGGTGA,Custom
```

Recorder reads therefore arrive in `possorted_genome_bam.bam` carrying `fx:Z:TAPE_TargetBC`, with
`CB` (corrected cell barcode) and `UB` (corrected UMI).

**The BAM is a tagged read container.** Cell Ranger supplies barcode and UMI correction; the
alignment coordinates are never used. `Step1a` filters on the `fx` tag and then parses
`read.query_sequence` as a **string**:

```
cassette  = seq.split("CGGCCGCGGATGATGGTGAGCACG")[1].split("GCTTTAAGGC")[0]
TargetBC  = the 10 nt immediately after "CATGCCCAAA"      (else note B4_TARGETBC / TARGETBC_LEN)
truncate cassette at "TGATGGTGACTACATCTA"                  (else note MONOMER_END)
monomers  = every substring within 2 mismatches of "TGATGGTGAGCACG"   (sliding, EVERY offset)
monomer_num = len(monomers) + 1
Site1..6  = re.split(monomers, cassette)[:6], right-padded with ""
   ... unless NO monomer was found: Sites = ["NA"]*6, monomer_num = 1
count distinct UMIs per (cBC, TargetBC, site tuple, monomer_num); emit if n_UMI >= UMI_threshold (default 2)
```

Output `{sample}_TAPE_raw.csv`:
`cBC, TargetBC, Site1..Site6, n_reads, n_UMI, monomer_num, note`

> ### ⚠⚠ CORRECTION 2026-11-04 (Q0 Step 1N) — the box below holds only for UNEDITED real reads
>
> On real Mouse3 reads, `monomer_num` equals called depth in 85.3% of junk-free entries. On edited entries
> at depth 1–5 it equals the depth in 78.9% and 6 in only 17.0%; on unedited entries it is 6 in 94.1%. So
> after the last insert, Step1a usually finds no downstream monomer copies. The synthetic reads below
> assumed intact downstream copies. ⇒ `monomer_num` is an array length only on unedited entries. No
> depth number moves. See `q0_draft.md` Step 1N RESULT.

> ### ⚠⚠ CORRECTION 2026-11-02 (teaching fig 2) — the paragraph below is WRONG in its mechanism
>
> Checked by importing Park's `Step1a.process_chunk` unmodified and running it on synthetic reads
> built from its own constants (`analyses/2026-11_pipeline-trace/src/02_fig_one_read.py`). On a
> **clean 6-site array** the sliding window **never** over-counts. Unedited → six `""`,
> `monomer_num` = 6. All 256 symbols × 6 site positions → `monomer_num` = 6 and the site returned
> intact. A 14-nt window can touch at most one 7-nt insert, so this is exhaustive for clean reads:
> the monomer has no ≤2-mismatch self-overlap and no insert creates one. ⇒ **`monomer_num` on a
> clean read IS the array's site count.** Values ≠ 6 need an array that is not the 6-site design
> (contracted / extended integrations, a monomer carrying ≥3 errors) or a damaged read. The
> "over-split → empty site → $\hat\mu$ biased down" mechanism **does not fire** on designed reads.
> This reverses correction (iii) of `foundation_questions.md` §5 (item 3) back toward "real array
> variants".
>
> Two consequences, neither measured:
> - ⚠⚠ **A competing explanation for $A = 4.96 < N = 6$.** We have argued (§H.9, `reviewer_map.md`
>   R1.1b) that the deficit *must* be per-tape rate heterogeneity. **Short arrays do the same
>   thing**: a 4-site tape saturates at 4, and the edit table shows its Sites 5–6 as `None`
>   forever. Evidence that short arrays exist: the raw row in §4 with all sites empty and
>   `monomer_num` = 4, and one demo tape (`CGTGTTCGGG`) whose parse ends after 3 inserts in
>   read-through. **The claim "A < N ⇒ rate heterogeneity" is not safe to quote until per-tape
>   array length is tabulated** (modal `monomer_num` per TargetBC on clean reads: a proposal).
>   Direction for our $\hat\mu$: a short array read as $N = 6$ biases that tape's $\hat\mu$ **down**.
> - ⚑ **Read-through.** If the array-end anchor `TGATGGTGACTACATCTA` is not found exactly (e.g. a
>   1-nt deletion, seen in the public demo on `GGGTAGCCAC` and `TATCTTCGGT` in 113–119 of 154
>   cells, i.e. a property of the integration), the cassette is not trimmed. The **last site**
>   then carries ~51 nt of constant sequence (array end + spacer `AAGAGCTCGCTGTA` + anchor +
>   TargetBC), even when the sites before it are empty. Our alphabet is frequency-only (script
>   `04`, "junk values ARE heritable characters"), so such strings count as symbols once frequent.
>   A prefix reader stops at the first empty site, so a hole-then-junk Site 6 is ignored. But on a
>   short array the junk fills the slot after the last real insert ⇒ **+1 filled slot**, biasing
>   $\hat\mu$ **up**. Unquantified.
>
> **Why `monomer_num` < 6: two signatures, three origins** (same probe, Park's parser, synthetic
> reads). A copy goes uncounted either because it is **absent** (whole 14-nt units deleted ⇒ all
> sites stay clean, e.g. unedited ⇒ six `""` and `monomer_num` 4), or because it is **present but
> unrecognisable** (≥3 substitutions, or *any* 1-nt indel, since matching is Hamming-only ⇒
> `monomer_num` 5 and a 13–21-nt junk string in one site). Origins and what each predicts across
> cells: **(1) construct contraction** (repeat recombination in cloning / *E. coli*; the TargetBC
> was cloned onto a backbone already carrying the array) ⇒ constant per TargetBC, clean sites, true
> $N_z < 6$; **(2) editing side product** (an aberrant edit cuts into the next monomer, killing the
> key/PAM) ⇒ heritable, lineage-clustered, junk site, an absorbing "blocked" state; **(3) technical**
> (PCR stutter on repeats mimics 1; polymerase/sequencing errors mimic 2) ⇒ per molecule, largely
> removed by `n_UMI ≥ 2` and Step5's winner-take-all, survives only if systematic. The §4 row
> (all `""`, `monomer_num` 4, `n_UMI` 2) has the **absent-copy** signature ⇒ origin 1 or PCR stutter;
> one row cannot tell them apart.
>
> Also: R2 = 260 is **not** tight. A fully edited 6-site read reaches the right flank at nt
> **199** (unedited: 157), leaving 61 nt. Cell Ranger's custom feature only checks that R2 *starts*
> with `GCGGCCGCGGATGA`+`TGGTGA` (key + the head of monomer 1). So `fx:Z:TAPE_TargetBC` is one
> feature shared by all 166 tapes, and Cell Ranger's per-cell `TAPE_TargetBC` count is **total
> tape molecules per cell**: Q0 Leg 2's second matching variable, already in the filtered matrix.

⚠⚠ *(superseded by the box above)* **`monomer_num` is an upper bound, not an array length.** `find_mutated_monomer` slides a 14-nt
window over *every* offset and keeps *every* ≤2-mismatch hit, so overlapping offsets both count.
Observed range on disk is **1–12** against a 6-slot array. ⇒ values > 6 are more likely parser
artefacts than long arrays. ⚑ And `re.split` on overlapping matches emits **empty strings**, which
become `""` → `"None"` downstream — **so an over-split read can masquerade as an unedited site**,
biasing $\hat\mu$ down. Untested.

---

## 4. The three row categories — where the "None" degeneracy is born

[DISK, verified by inspection of `Mouse2-LV` raw table, 2026-11-02]

All three exist in the raw tables and are distinguishable there:

| raw row | meaning | `n_UMI` seen | becomes |
|---|---|---|---|
| `...,TGGGGGGTCT,,,,,,,2,2,4,` — row present, `Site1` empty | **captured, genuinely unedited** (depth 0) | 2 | `None` |
| `...,TCGGGGGTAT,NA,NA,NA,NA,NA,NA,100,37,1,` — row present, six `NA`, `monomer_num=1` | TargetBC seen, **array did not parse** | 19, 37 | `None` |
| no row for that (cell, tape) | **not captured** | — | `None` |

> ### ⚠ CORRECTION 2026-11-02 (teaching fig 3) — the collapse happens in TWO places, not one
>
> Verified with pandas 2.3.3 (Park's `park-cass` env) on a toy table
> (`analyses/2026-11_pipeline-trace/src/03_fig_none_collapse.py`):
> 1. **On load.** `Step5` reads each raw table with a bare `pd.read_csv(tape_path)`. Pandas'
>    default missing-value list contains both `""` and `"NA"`, so **captured-unedited and unparsed
>    become the same NaN before any stage runs**. Written back out as `{group}_TAPE_filtered.csv`, an
>    unparsed row has six empty sites, exactly like an unedited one. **The two are separable there only
>    by `monomer_num` = 1** (and `note`). ⇒ The claims below and in §5/§9 that `TAPE_filtered` "keeps"
>    the three-way split are only partly true. It keeps captured vs not-captured; it keeps
>    unedited vs unparsed only implicitly.
> 2. **Stage 2 can erase a real call.** Winner-take-all on `n_UMI` lets an unparsed row beat a
>    parsed one in the same cell × tape (toy: parsed 4 UMIs loses to `NA`×6 with 9). The
>    information is gone even for `Step7a`, which replays stage 2.
> 3. **On pivot** (stage 5): absent (cell, tape) and every NaN → `"None"`, as recorded.
>
> `Step7a` is unaffected by 1: it reads raw with `keep_default_na=False` and maps all-`NA` → dropout.
> ⇒ **Our planned `TAPE_filtered` rebuild (§10) must read `TAPE_raw` with `keep_default_na=False`**,
> or use `monomer_num` = 1 on the deposited file. The round-trip against the EditTable is unaffected,
> since both routes end in `"None"`.

⭐ Park's own `Step7a_subset_clone.py` already reasons on this split:

> `""` = tape detected but unedited (a real unedited Site1 terminates the prefix at length 0);
> `NaN` = tape not detected in this cell (dropout).

and it reads `*_TAPE_filtered.csv`, **not** the edit table. **So the degeneracy is an artefact of the
EditTable format we were handed, not of the assay.** Their config says so explicitly:

> Token written for BOTH "site present but unedited" AND "TargetBC never detected" (allele dropout).
> ~38.9% of cells. Any method that treats those two cases differently must recover the distinction
> from `*_TAPE_filtered.csv`.

⚠⚠ **A concern found while checking, not yet quantified.** The unparsed rows are **not capture
failures** — the two inspected carry `n_UMI` 19 and 37, far above the floor. Park class them as
dropout (defensible for tree-building; wrong for us). Both carried the *same* TargetBC
(`TCGGGGGTAT`). If parse failure is **tape-specific** rather than random it is a near-constant
column of manufactured "dropout" — the exact shape that would inflate the tape axis
($\rho_{\rm tape}=0.25$) and could masquerade as heritable loss in the row-A9 work. **Two rows is
not a measurement.** Quantifying it (what share of missing entries are high-UMI unparsed; do they
concentrate by TargetBC) is a small proposal and ranks high, because it bears on recorded numbers.

---

## 5. `Step5_tape_edit_table.py` — the filter stack

[CODE] Per group (`Initial`, `Subclone`, `Mouse1`, `Mouse2`, `Mouse3`); members are cell-filtered
individually then **pooled before stages 1–4**, so entropy and cell-count thresholds are computed on
the pooled group.

| stage | what it does | threshold | notes |
|---|---|---|---|
| 0 | keep cells passing **Seurat QC + Scrublet** | the integrated object's cell names | ⚠ a **transcriptome** filter applied to tape data |
| 1 | keep only the **166 curated TargetBCs** | hard-coded list in the script | "detected above a coverage threshold in the engineered clone screen and validated by amplicon sequencing" [MS] |
| 2 | per `(cBC, TargetBC)` keep the **single highest-`n_UMI`** row | — | ⚠⚠ winner-take-all; **this is where `n_UMI` dies** and where the copy-number worry (§H.9) bites |
| 3 | per-TargetBC insertion-pattern entropy + distinct-cell count | `ENTROPY_THRESHOLD = 0`, `CBC_COUNT_THRESHOLD = 0` | **both zero ⇒ stage 3 is inert as deposited** |
| 4 | keep cells carrying enough valid TargetBCs | `TBC_COUNT_THRESHOLD = 100` | ⚠⚠ **hard-coded 100 for every group**, but [MS] says ≥100 for Initial/Subclone and **≥20 for the mice**. The deposited code does not reproduce the published mouse tables as written. |
| 5 | pivot to wide, one row per cell, one column per `TargetBC.Site`, `fillna("None")` | — | ⚠⚠ **this single line destroys the §4 three-way split** |

Outputs: `{group}_TAPE_filtered.csv` (long, **keeps `n_UMI`/`n_reads`/`monomer_num`/`note`**) at
stage 4, and `{group}_EditTable_filtered.csv` (wide) at stage 5.

**We hold only the stage-5 output.** A full scan of `/data1/choij10` (2026-11-02) returned **zero**
hits for `*TAPE_filtered*` — the intermediate was never kept.

---

## 6. The chain, end to end

```
FASTQ x3 libraries  (GEX / TAPE / ClonalBC; different instruments, different depths)
  └─ Cell Ranger v9.0.1, GRCh38 + custom features
       └─ possorted_genome_bam.bam            [DISK: present for every capture]
            └─ Step1a  pysam + regex, n_UMI >= 2
                 └─ {sample}_TAPE_raw.csv     [DISK: the TAPE-from-BAM CSVs]
                      └─ Step5 stage 0  ∩ Seurat/Scrublet passing cells
                         Step5 stage 1  166 curated TargetBCs
                         Step5 stage 2  winner-take-all on n_UMI
                         Step5 stage 3  (inert)
                         Step5 stage 4  cells with >= TBC_COUNT_THRESHOLD tapes
                              └─ {group}_TAPE_filtered.csv    [NOT ON DISK ANYWHERE]
                         Step5 stage 5  pivot + fillna("None")
                              └─ {group}_EditTable_filtered.csv   [what we have]
                                   └─ our 23_dropout_matrix.py -> depth/term/recovered/clone
                                        └─ our 37_tape_clock.py -> per-tape mu-hat -> S2 / S3

bulk amplicon FASTQ (days 17/24/31/38/45, in vitro)
  └─ 0_BulkAmplicon/TAPE_Amplicon_Global_Summary.csv   (per-site insertion %)
     0_BulkAmplicon/TAPE_Amplicon_Detailed_Counts.csv  (per-TargetBC record)
          └─ Step8a joint fit with the single-cell day-10/day-24 anchors
               └─ clock_params.json : A = 4.9553, tau = 10.7089, f_rescale = 1.0839
```

---

## 7. The clock, and what `f_rescale` really is

[CODE `Step8a_calibrate_clock.py`; `demo/tree_input/clock/clock_params.json`, which carries the
**published fit in full** — we do not need to re-derive it.]

$E(t) = A(1-e^{-t/\tau})$ fitted jointly to:

- **(i) the bulk series, days 17/24/31/38/45**, a mean over **all** tapes, raw means
  3.641 / 4.062 / 4.324 / 4.406 / 4.549, multiplied by one free factor $f_{\rm rescale}$. *Carries
  the shape* ⇒ $\tau$.
- **(ii) two single-cell anchors**, day 10 (Initial) **3.028** and day 24 (Subclone) **4.416**, each a
  mean over tapes with ≥1 edit. *Set the absolute scale* ⇒ $A$.
- **held out:** the in-vivo day-45 captures (4.830 / 4.999 / 5.038; predicted 4.881).

Result $A = 4.9553$, $\tau = 10.7089$, $f_{\rm rescale} = 1.0839$; bootstrap CIs $A$ [4.880, 5.044],
$\tau$ [10.317, 11.089].

⚠⚠ **The bulk series starts at day 17 — after transplantation.** There is no bulk measurement
before day 17 anywhere. **The day 0→10 rise in their clock is constrained by one single-cell point
plus the assumed functional form.** This corrects an earlier expectation of mine that the weekly
series would supply the early-window denominator; it will not.

⭐⭐ **`f_rescale` is our censoring arrow (E9), fitted as a constant instead of computed.** Their
comment:

> The bulk assay has no such censoring and averages over ALL tapes. The gap between the two
> denominators is the cold-tape fraction, **which is time-invariant over this window**, so a single
> constant f absorbs it.

That is $\bar E = E/(1-e^{-\mu})$. But $f$ is conflating two things that behave differently in time:

- **undetected TargetBC** — capture, plausibly time-invariant, and must be most of $f$ since
  $1.084 \gg 1.01$;
- **unedited tape** — a *clock* property, equal to $e^{-\mu(t)}$, and **not** time-invariant.

[DERIVED, from our own $\hat\mu$ = 2.848 / 4.601 / 5.407] $1/(1-e^{-\mu})$ = **1.0615 / 1.0101 /
1.0045** at days 10/24/45 — it falls 5.7% across the window. Their own `f_check` at the two days
they could measure it: day-24 **1.0871**, day-45 **1.0791**, a **0.74%** drift; the truncation term
alone predicts 1.0101/1.0045 = **0.56%**. Same order, same direction. ⇒ *"close agreement is the
evidence for constancy"* is weaker than it reads. **Constructive contribution available:** split $f$
into capture × truncation, computing the truncation limb from our per-tape $\hat\mu$.

⭐ **Free cross-validation, no new data.** Their stated convention — *"mean insertion depth over
tapes with ≥1 edit, censored at 6 sites"* — is **identical to our zero-truncated rung 3**. So their
$E(10) = 3.028$ and our $\hat\mu(\text{Initial}) = 2.848$ are directly comparable through
$E \to \bar E$.

---

## 8. Every decision point, in one table

The thing to look at when asking "could this have been otherwise?"

| # | stage | decision | value | who chose it |
|---|---|---|---|---|
| D1 | wet lab | libraries split **by amplicon size** from one cDNA | — | design |
| D2 | wet lab | TAPE on AVITI24 at R2 = 260 | ~15,000 reads/cell | design |
| D3 | Cell Ranger | constructs as **custom features**, not reference sequence | — | design |
| D4 | Step1a | monomer mismatch tolerance | **≤ 2** | arbitrary |
| D5 | Step1a | max sites recorded | **6** (`MAX_RECORD_NUM`) | construct |
| D6 | Step1a | UMI floor | **`n_UMI >= 2`** | arbitrary |
| D7 | Step1a | no-monomer read → `NA`×6, not discarded | — | convention |
| D8 | Step5 s0 | cell set = **transcriptome** QC + Scrublet | — | ⚠ cross-modal |
| D9 | Step5 s1 | **166** curated TargetBCs | hard-coded list | screen + amplicon validation |
| D10 | Step5 s2 | **winner-take-all** on `n_UMI` per (cell, tape) | — | ⚠⚠ discards allele structure *and* `n_UMI` |
| D11 | Step5 s3 | entropy / cell-count filters | **0 / 0 — inert** | — |
| D12 | Step5 s4 | tapes per cell | **100** in code; **100 / 20** in the paper | ⚠⚠ unreconciled |
| D13 | Step5 s5 | `fillna("None")` | — | ⚠⚠ destroys §4 |
| D14 | Step8a | bulk series rescaled by **one constant** $f$ | 1.0839 | ⚠ see §7 |
| D15 | Step8a | clock form $A(1-e^{-t/\tau})$, single rate per remaining site | — | ⚠ assumes all decline is saturation |
| D16 | ours | alphabet = frequency rule, symbol iff ≥ `MIN_COUNT` in its own table | `xi_vectors.json` | **ours**, unswept |

---

## 9. What each stage destroys

| stage | irreversibly lost |
|---|---|
| Step1a `n_UMI >= 2` | tapes seen exactly once — the stratum nearest the detection boundary, most informative for the capture curve |
| Step1a monomer regex | reads that fail to parse are kept but flagged, **not** separated from true dropout downstream |
| Step5 s1 | every TargetBC outside the 166 |
| Step5 s2 | second and lower alleles per (cell, tape); **`n_UMI` as a per-entry covariate** |
| Step5 s4 | cells below the tape-count floor — and the floor is **depth-correlated** |
| **Step5 s5** | **the unedited / unparsed / uncaptured distinction** |

---

## 10. What is on disk, what is not

[DISK, scanned 2026-11-02]

**Present:** `possorted_genome_bam.bam` + `.bai` for every capture; `TAPE-from-BAM/{sample}_TAPE_raw.csv`;
`metrics_summary.csv`, `molecule_info.h5`, `raw_`/`filtered_feature_bc_matrix` per capture; the
integrated Seurat `.rds`; the `Step1a` script itself in several versions.

**Absent everywhere under `/data1/choij10`:** `*_TAPE_filtered.csv`; `0_BulkAmplicon/*`
(⚠ also **not** in the Zenodo deposit, which is code only).

> ### ⚠⚠ CORRECTION 2026-11-02 (after read permission) — the table below is WRONG; every published capture is on disk
>
> Check: 200 random cell barcodes per published sample label (from our EditTables) were looked up in
> every lab `TAPE-from-BAM` file. Every label matched one file at 200/200 (or n/n where fewer than
> 200 cells), and every other file at 0–2/200, the expected background of barcodes reused across
> captures.
>
> | published group / label | lab file | note |
> |---|---|---|
> | Mouse1 M1_LL / LLL / R / LN / TH / IP | `Mouse1` A1 (LLU) / A2 / A3 (R1-4) / A4 / A5 / A6 | all `fx-filter` |
> | Mouse2 M2_LL1 / LL2 / LV | `Mouse2` A9 / A10 / A12 | A11 (R1-4, 3 barcodes) unused |
> | ⚠⚠ **Mouse3** M3_LL1 / LL2 / LV | **lab `Mouse4`** A13 / A14 / A16 | A15 (R1-4, 13 barcodes) unused |
> | Subclone_1 / _2 | `Subclones` A1 / A2 | non-`interrupted`, non-`high-mem` copies used for the check |
> | Initial_1 / _2 | `initial` A1 / **B1** | B1 exists only at `6th-ins_trimmed` (one step before `fx-filter`) |
>
> ⇒ **The mouse NOT in the paper is the lab's `Mouse3`** (CL250506A7-8: LL with 64 barcodes, LV
> with **9,347 barcodes** in its raw table; barcodes ≠ called cells). The lab's `Mouse4` *is*
> published Mouse3. Also unused: **Initial channel C1** (73,386 barcodes raw). The standing question
> to Jihye becomes "why were lab-Mouse3 and Initial C1 excluded?", not "why Mouse4?".
>
> ⚠ **Found reading the code (unmeasured): Step5 stage 2 and stage 4, and Step7a's replay (line 227),
> group on `cBC`, not `CellID`, after pooling captures.** Two different cells from two captures of the
> same group that share a barcode are merged: winner-take-all runs across them, and the tape count is
> pooled. Step5's own comment acknowledges it. The background above (≈1% of sampled barcodes in another
> capture) suggests order 1% of cells per multi-capture group are affected.

⚠⚠ *(superseded by the box above)* **The lab copy does not match the published 16 captures.**

| group | Step5 expects | on disk | reconstructable? |
|---|---|---|---|
| Mouse1 | LL, LLL, R, LN, TH, IP | all 6, `fx-filter` | **yes** |
| Mouse2 | LL1, LL2, LV | those 3 **+ an R1-4 not in the published group** | **yes** |
| Subclone | Subclone1, Subclone2 | both, final versions | **yes** |
| Mouse3 | LL1, LL2, LV | only **LL** and **LV** | ⚠ one member short |
| Initial | Initial_1, Initial_2 | A1, B1, C1 — only **A1** at `fx-filter` | ⚠ version + member mismatch |

*(superseded — see box above)* Mouse4 is fully processed on disk (4 captures) and excluded from the paper — **standing question**.

⭐⭐ **`TAPE_filtered` is reconstructable without asking anyone.** Step5's only input we lack is the
Seurat cell list — and we do not need it, because **the EditTable's row index *is* the stage-0 ∩
stage-4 cell set**. So: take `TAPE_raw`, build `CellID = cBC.split('-')[0] + '-1_' + label`, keep
CellIDs present in our EditTable, restrict to the 166 TargetBCs, take max-`n_UMI` per (cell, tape).
**Validation is free and decisive: pivot the reconstruction and compare cell-for-cell against the
EditTable we hold.** An exact match simultaneously confirms which processing version fed the
published tables — answering the provenance question without an email. *(Proposal owed; gated.)*

⚠⚠ **The depth numbers in `notes/data_inventory_labcopy.md` §2 are the WRONG LIBRARY.** They are the
GEX block (`Mean Reads per Cell`, `Median Genes per Cell`, `Sequencing Saturation`). Tape recovery is
governed by the **`Custom:` block, columns 21–34** of the same `metrics_summary.csv` —
`Custom: Mean Reads per Cell`, `Custom: Sequencing Saturation`, `Custom: Feature Reads Usable per
Cell`, `Custom: Median UMIs per Cell`. **Those columns have never been read.** On disk for all 16
captures; the cheapest item in the whole programme.

---

## 11. Figures worth drawing (for the teaching pass)

1. **One cell → one cDNA pool → three libraries**, split by amplicon size, onto two instruments at
   three depths. The single most clarifying picture; §2.
2. **One read, annotated** — flanks, `CATGCCCAAA`, TargetBC, six monomers, inserts between them, and
   the 260 bp R2 drawn to scale over it. Shows why the read length is what it is; §3.
3. **The three row categories** of §4 as three cartoon reads, with the `fillna("None")` step
   collapsing them into one column. The "where the information goes" picture.
4. **The filter cascade**, cells and (cell,tape) entries surviving each of stages 0–5, as a funnel
   with the thresholds labelled; §5 and §8.
5. **The clock**, with its actual fit points plotted: two single-cell anchors, five bulk points
   (raw and rescaled), the held-out in-vivo triple — and the **day 0–17 region shaded as
   unmeasured**; §7.
6. **The three rungs** ($\mu \to E \to \bar E$) against $\mu$, with the day 10/24/45 anchors marked,
   so saturation and censoring read as vertical distances. *(Offered earlier, not yet built.)*
