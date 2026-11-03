# Inventory: `/data1/choij10/jihye/Cancer_Lineage/` (read-only survey, 2026-10-31)

Surveyed for the editing-rate / recording-capacity question. **Nothing was moved, copied or modified.**
✅ **2026-11-02: read permission granted (READ-ONLY; never write/delete/edit there).** ⚠ This is Jihye Park's working directory. Read access is not permission to use — clear it with her and
Junhong before anything here enters an analysis.

Companion: `notes/reviewer_map.md` (which referee comment each item serves).

---

## 1. What experiments are here

| directory | arm | samples | tissues |
|---|---|---|---|
| `20250225_CL250213_initial` | **Initial / Pre-TX** (day 10, in vitro) | A1, B1, C1 | — |
| `20250531_CL250515A_Subclones` | **Subclone** (day 24, in vitro) | A1, A2 | — |
| `20250531_CL250506A1-6_Mouse1` | **Mouse 1** (day 45) | A1–A6 | LLU, LLL, R1-4, LN, TH, IP |
| `20250616_CL250506A9-12_Mouse2` | **Mouse 2** (day 45) | A9–A12 | LL1, LL2, R1-4, LV |
| `20250616_CL250506A7-8_Mouse3` | **Mouse 3** (day 45) | A7, A8 | LL, LV |
| `20250616_CL250506A13-16_Mouse4` | ⭐ **Mouse 4** — *not in the paper* | A13–A16 | LL1, LL2, R1-4, **LV** |
| `20250331_JY250107_293T_cAMP` | 293T cAMP signal experiment | many | — |
| `20250914_Seurat_R-server` | transcriptome integration | — | — |

⭐ **Mouse 4 is complete**: 4 libraries, including a liver sample (A16, 760 cells), with TAPE-from-BAM,
ClonalBC, distance matrices and edit tables all present. Referees 2 and 3 both object to the study
resting on three mice and effectively two clones. **Why Mouse 4 was excluded is the first thing to ask.** ⚠⚠ *Corrected 2026-11-02: lab "Mouse4" is the PUBLISHED Mouse3 (barcode match); the excluded mouse is lab "Mouse3" (A7-8). See `pipeline_trace.md` §10.*

---

## 2. ⚠⚠ The finding that bears directly on $S_3$ = 0.25

> ### ⚠⚠ CORRECTION 2026-11-02 — THIS SECTION READS THE WRONG LIBRARY
>
> The reads/cell, saturation and genes/cell figures below come from the **GEX** block of
> `metrics_summary.csv` (`Mean Reads per Cell`, `Median Genes per Cell`, `Sequencing Saturation`).
> The pipeline trace (`notes/pipeline_trace.md` §2) establishes that **the tape is a separate
> library on a separate instrument**: one cDNA pool is split by amplicon size into GEX (NovaSeq,
> R2 = 90, ~20,000 reads/cell), **TAPE (AVITI24, R2 = 260, ~15,000 reads/cell)** and ClonalBC
> (~2,000). **TAPE recovery is governed by the TAPE library's depth, not the transcriptome's.**
>
> The right numbers are in the **`Custom:` block, columns 21–34** of the same files —
> `Custom: Mean Reads per Cell`, `Custom: Sequencing Saturation`, `Custom: Feature Reads Usable
> per Cell`, `Custom: Median UMIs per Cell`. **They have never been read.** On disk for all 16
> captures; reading them is the cheapest item in the programme and is item 1 of
> `notes/foundation_questions.md` §6.
>
> ⇒ **Any bias-direction argument built on the table below is unsupported until those columns are
> read.** The ⚠ already recorded (2026-10-29, that my earlier "mice are the low-capture arm"
> reasoning was not safe) stands, for a second and independent reason.



Every sample has `outs/metrics_summary.csv`. Across the arms our rate ratio compares:

Reading rule: these are per-library sequencing effort and per-cell complexity. Higher reads/cell means
more thorough tape recovery, hence deeper *observed* prefixes at the same true editing depth.

| arm | mean reads/cell | sequencing saturation | median genes/cell |
|---|---|---|---|
| Initial (day 10) | 7,569 – 15,500 | 43.8 – 50.0% | 1,048 – 2,741 |
| Subclone (day 24) | 14,475 – 21,255 | 25.9 – 31.2% | 2,919 – 3,820 |
| Mice (day 45) | 29,273 – 140,638 | 19.9 – 51.6% | 222 – 5,516 |

**The in-vivo libraries were sequenced 2–6× deeper per cell than the Initial arm**, and neither $S_2$ nor
$S_3$ controls for it.

⚠⚠ **This corrects my own hypothesis of 2026-10-29.** I argued the mice were the *low*-capture arm
(from their ≥20-tape cell filter against ≥100 in vitro) and therefore that $S_3$ = 0.25 was biased
**downward** — i.e. that the true in-vivo rate was faster and late capacity better than we thought. The
depth table makes the opposite at least as likely: deeper sequencing in vivo inflates observed depth,
which would bias $S_3$ **upward** and make the in-vivo slowdown *less* severe than 0.25 suggests.
Two effects, opposite signs, neither measured. **The direction is unknown and `S_3` should not be built
on until this is settled.** The ≥20-vs-≥100 filter reflects per-cell complexity, which is low in several
in-vivo samples *despite* the deeper sequencing — so both effects are genuinely present.

**The fix exists:** `molecule_info.h5` is present for every sample, so libraries can be downsampled to
matched reads/cell before the rate comparison.

⚑ Outliers to handle explicitly: `CL250506A6` (Mouse1-IP) — 128 cells, 140,638 reads/cell, 222 genes/cell.

---

## 3. TAPE-from-BAM — the per-entry capture layer

`*/TAPE-from-BAM/*.csv`, long format, one row per (cell, tape):
`cBC, TargetBC, Site1..Site6, n_reads, n_UMI, monomer_num, note`

This is the layer beneath the edit tables. What the wide edit table discards:

- **`n_UMI`** — per-entry capture depth (Mouse3-LV: median 3, q75 5, max 220). The variable the whole
  circularity problem turns on; currently treated as binary.
- **`n_reads`** — sequencing depth per entry.
- **`monomer_num`** — ⚠ runs to 12. ~3.7% of Mouse3-LV rows have 7–12 monomers against the 6-site array.
  The edit table must truncate or drop these, and they sit exactly where the saturation question lives.
- **`note`** — QC flags absent from the edit table: `B4_TARGETBC` (**17%** of rows), `MONOMER_END`,
  `TARGETBC_LEN`, and combinations.

⚠ No `monomer_num = 0` rows, so depth-0 remains censored at this layer as filtered.

⭐ **Four pipeline stages are preserved for the Initial arm only** (A1/B1/C1), with the generating script
for each: base `UMI2` → `6th-ins` → `6th-ins_trimmed` → `6th-ins_trimmed_fx-filter`. Sizes 350 → 514 →
330 → 330 MB. So **what each filter removes is directly measurable** — on Initial. Mice, Subclone and
Mouse 4 retain only the final `fx-filter` stage.

Scripts: `TAPE_10X_read2fromBAM_v3_YJY_multiprocess_checkpoint_*_PJH.py` (4 versions).

---

## 4. DM_Calculation — edit tables at many thresholds, and the distance code

⭐ **A threshold sweep already exists on disk**, which is R1.13's ask pre-computed. Edit tables are saved
under several filter settings (`Ent` = entropy, `CBC` = clonal-barcode UMI cut, `TBC` = TargetBC cut):

`Ent4-TBC100-CBC100` · `Ent4-CBC1000-TBC80` · `Ent4-CBC100-TBC80` · `Ent2-CBC10-TBC20` ·
`Ent0-CBC10-TBC20` · `Ent0-CBC1-TBC0` · `Ent1-CBC100-TBC0` · `Ent0-CBC0-TBC100`

⚠ The filter settings differ *by arm* (Initial at `Ent4-TBC100-CBC100`, mice at `Ent2-CBC10-TBC20` or
looser). Any cross-arm quantity inherits this unless it is redone on a common setting.

**Distance matrices in four flavours**, with code:
- plain, `Seq` (sequential prefix), `LCP`, and **`Seq-Self-count-corrected`**
- `Step2_DM-calculation_20250714_PJH.py` and
  `Step2_DM-calculation_Sequential-Prefix_self-count-corrected_20251010_PJH.py`
- plus `*_self-counts_histogram_*.pdf` and one `*_self-counts_LCP_*.csv`

⭐ **"Self-count-corrected" is the $\sqrt{L_i L_j}$ normalisation R1.17 asks about** — and the existence
of a *corrected* variant suggests the issue was already recognised internally. ⚠ This is also the
§H.9.11 confound (capture inside the distance that builds the tree). Reading this script properly should
come before anything is said to the referee about R1.17.

Note: `Mouse4/DM_Calculation` also holds `Mouse3_EditTable_filtered.csv` and a 2026-07 Mouse3 distance
matrix — files are not strictly partitioned by directory.

---

## 5. CellRanger outputs — complete for every sample

`*/count_*/outs/` contains, for all ~28 libraries: `metrics_summary.csv`, `molecule_info.h5`,
`filtered_feature_bc_matrix{,.h5}`, `raw_feature_bc_matrix{,.h5}`, `possorted_genome_bam.bam` (+ `.bai`,
~3.8 GB each), `analysis/`, `web_summary.html`, `cloupe.cloupe`.

⭐ **The custom features are here**: `features.tsv.gz` includes `TAPE_TargetBC` (clone39_TargetBC) and
`Luc_ClonalBC` as `Custom` feature types, alongside 38,608 genes. **Both were dropped from the Dropbox
Seurat matrices.** Per-cell recorder transcript abundance — R1.2's "editor transcript levels" ask — is
obtainable here and nowhere else we hold.

`raw_feature_bc_matrix` additionally covers barcodes below the cell-calling threshold, relevant to the
non-recovered population in R1.5 / R3-tech-5.

Each GEX library has a paired dedicated `count_*_lucBC` ClonalBC amplicon library.

---

## 6. ClonalBC

`*/ClonalBC/*LucBC-from-BAM_UMI2*.csv` per sample, two generations (June and July 2025), plus
`LucBC_10X_read2fromBAM_20250415_PJH.py`. Filtered variants (`filtered-0.5drop`,
`filtered-LEN-0.5drop`) appear in the Seurat inputs. Relevant to R1.14 (collision and multi-integration
rates) and to the ClonalBC-merging fix we validated but never applied to the mouse/Pre-TX arms.

---

## 7. Transcriptome integration (`20250914_Seurat_R-server/`)

Only **Initial + Mouse 2** is integrated (`output_Initial-Mouse2_Integrated_SCT_20kCap{,_withRNA}.rds`;
the `withRNA` object retains the RNA assay, so counts are available). Supporting tables:
`table1_qc_summary_per_parent`, ⭐ `table2_downsampling_ledger` (they already downsample — the ledger
says how), `table3_cell_counts_finalGroups`, `table4_barcodes_kept_*` per sample, markers (`table5`–`8`)
and DE tables (`table9`–`12`: M2_LL / M2_LV / M2_R vs Initial). Pipeline scripts:
`run_seurat_pipeline_initial_Conv-SCT_20250914_PJH.R`, `Plot_ClonalBC_onUMAP_20250917_PJH.R`.

⚠ No integration covering Mouse 1, Mouse 3, Subclone or Mouse 4.

---

## 8. Hotspot

Nearly empty — one file, `20260128_Tree_DM-to-UPGMA_conversion_Newick-format_PJH.R`. ⚑ Suggests a
tree-from-distance route (UPGMA → Newick) that may differ from the NJ+NNI pipeline in the Methods.
Worth a look given R1.6's solver question.

---

## 9. The 293T cAMP experiment — not for this revision

`20250331_JY250107_293T_cAMP/` is a separate line of work: **antibody-capture `TAPE` feature plus CMO
multiplexing** (`CMO301`–`CMO310`), with a D0 / D14 / D21 time course in `bg` / `R1` / `R2` arms
(`TAPE_analysis/20250806_output_JH250722A1-D*-*`), and its own Seurat pipelines including a
partial-correlation variant.

⭐ This looks like signal-responsive recording with a time course — i.e. directly relevant to the
project's ENGRAM aim, and a future-work thread rather than revision material. Flagging it so it is not
rediscovered later.

---

## 10. What this changes about the plan

**Now the first question, ahead of the rate estimate itself:** redo $S_2$ / $S_3$ with libraries
downsampled to matched reads/cell and with a common edit-table filter setting, and report how far the
ratio moves. Until that is done, 0.25 is a number with an uncontrolled 2–6× covariate and an unknown
error direction.

**Available without any new request:**
1. Depth matching via `molecule_info.h5` (§2) — gates the rate number.
2. Per-entry `n_UMI` from TAPE-from-BAM (§3) — the capture covariate.
3. The filter-stage ladder on Initial (§3) — what each processing step removes.
4. Per-cell `TAPE_TargetBC` abundance (§5) — R1.2's mechanism ask.
5. The pre-computed threshold sweep (§4) — R1.13.
6. The self-count-corrected distance code (§4) — R1.17, and the §H.9.11 confound.

**To ask Jihye Park:**
- Permission to use this tree at all, and which copy is canonical (this vs. the Dropbox).
- ⭐ What Mouse 4 is and why it is not in the paper. ⚠ *Corrected: ask why lab-Mouse3 (A7-8) and Initial C1 were excluded.*
- The per-arm edit-table filter settings actually used for the published analysis.
- Whether `TAPE_Amplicon_Detailed_Counts.csv` (the bulk per-tape clock series) can be released — still
  the one thing that would constrain the clock *shape*, and still absent here.
