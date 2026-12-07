# SciPhy Study Notes

> **ORIENTATION FOR A FRESH SESSION — read this block first.**
>
> Working notes from a slow, equation-by-equation read of the SciPhy paper, plus surrounding
> literature, plus design notes for a planned extension. The reader is **Justin, a student at
> Memorial Sloan Kettering Cancer Center.**
>
> **The project:** extend the SciPhy framework to infer **signalling history** from
> ENGRAM + DNA Typewriter data; secondary goal of making the inference scale.
>
> **Preferred working style (established at the outset):** derive step by step rather than
> summarize; unpack equations term by term; maintain this document as the running record.
>
> **Already settled here — do not re-derive unless asked:**
> - DNA Typewriter mechanism at the sequence level (§0), incl. key-vs-PAM and the *cis*/*trans*
>   decomposition of rate variation.
> - SciPhy's editing model, transition probabilities, likelihood (§1a–1c), incl. the
>   prefix-set / longest-common-prefix structure of Eqs. 8–9 and Felsenstein pruning.
> - Inference background: MCMC, tree space, MAP vs ML, HMC, OU fields, PCM (§2a, §D, §G).
>   **§G.4 (2026-10-12): sampler roles — HMC's complements (Laplace/Pathfinder, tempered SMC, bridge
>   sampling, PSIS-LOO over tapes, combinatorial SMC, HMC + topology moves) and what none of them fixes.**
>   **§G.4.9** HMC-within-Gibbs (topology in the posterior) · **§G.4.10** reporting: coordinate-free vs
>   coordinate-dependent summaries (6 proposed rules) · **§G.4.11–G.4.16 Betancourt 2017 deep dive**
>   (`refs/hmc.pdf`; his notation adopted, §G.4.1): density × volume, the typical set and $dq$, chain
>   phases + run rules, pathologies + where our posterior could pinch, why random walks scale badly
>   (≈50× at $D$=400, checked), gradient vs momentum · **§G.4.17–G.4.36 (2026-10-14/20)**: phase space and
>   Hamilton's equations in swing/spring language (§G.4.17–23, every equality classified §G.4.22), topology
>   as continuous (§G.4.24), HMC-within-Gibbs revisited (§G.4.25), energy levels/E-BFMI (§G.4.26), mass matrix
>   (§G.4.27), NUTS trajectory length (§G.4.28), the ODE system + leapfrog (§G.4.29), accept/reject and the
>   $e^{-H}$ pick incl. the shadow-landscape explanation (§G.4.30–34), step-size tuning (§G.4.35), diagnostics
>   and **the run dashboard (§G.4.36)**. Teaching figures in `analyses/2026-10_likelihood-engine/figures/` (`src/07`–`22`).
  **§G.4.55–G.4.57 (2026-10-25, read + design, no compute):** PPHMC and M-HMC vs HwG — neither now; topology may be
  proposal-limited, $K$-sweep proposed (§G.4.55) · NPE explained + Phyloformer 2 read (§G.4.56) · ⭐ learned tree proposals
  corrected by the exact likelihood — independence acceptance $2\Phi(-\sigma/\sqrt2)$ checked, clade regeneration, network-in-CSMC,
  no-ML step 0 (§G.4.57). Parked until the exact sampler is further along.
> - Architecture decision: **point-estimate topology + full posterior on continuous parameters** —
>   defensible, and already published in this literature (§F.3, §H.2).
> - **The A1–A9 table** of SciPhy assumptions vs. molecular reality — the master list of extension
>   points, referenced throughout as "row A_n_."
>
> - **Mulberry & Stadler 2026, full close read (§H.6)** — every equation, numerically verified.
>   Three findings not in the paper: the ignored $\mathrm{Cov}(X_\text{in},X_\text{out})$, the
>   CLT-for-a-tail error, and the suboptimal multi-rate tape allocation.
>
> **Live threads, priority order (revised after the Mulberry close read):**
> 1. ⚑⚑ **Read Chen et al. 2024 ENGRAM in full — plus the 2025 *Nature Protocols* "Multichannel
>    genomic recording with ENGRAM."** **This is now the immediate next task** and it displaces
>    Schiffman. Every design conclusion from §H.6 is blocked on molecular facts only ENGRAM
>    supplies. Confirmed already: **ENGRAM as published writes all channels to a *shared* DNA
>    Tape** ⇒ the $q$ problem is unmitigated in the published architecture (§I.6).
> 2. Cheap and decisive, run in parallel: cross-tape character-compatibility fraction on Park et
>    al.'s data (§D.4) — one afternoon, decides whether the perfect-phylogeny route is live.
> 3. **NEW — the corrected reconstruction bound** (§H.6.14): keep the covariance, use exact
>    convolution, add a tape-frailty term, optimise the multi-rate allocation jointly. Now a
>    well-specified, self-contained methods contribution.
> 4. Then **Schiffman (PATH)** and **Zwaans (GABI)**; then **LAML** and **ConvexML**. *(Downstream
>    of the tree — not blocking the design.)*
> 5. Verify the $H_m$ quadrature recursion for time-varying $f$ (§1c.7) numerically.
> 6. Identifiability: can $\xi(t)$ be recovered from $N=6$ ordered positions?
> 7. Experimental design (§I) — three tiers; cancer/HPCS application most developed.
>
> **Also worth adding to the list:** *Liao et al. 2024* (Mulberry's citation for "$k$ is hard to
> increase in practice" — $k$ is the biggest lever, so this is the paper that says why we can't
> pull it); *Loveless et al. 2025, PeChyron* (the other sequential recorder Mulberry models).
>
> **Open lead not yet worked out:** §I.5 (Rudensky / Treg / TGF-β).

Running notes for a slow read of **Seidel et al., "SciPhy: A Bayesian phylogenetic
framework using sequential genetic lineage tracing data"** (*Nat Commun* 2026,
doi:10.1038/s41467-026-73377-6).

**Papers covered in this document:**

*Recorder technology*
- **Choi et al. 2022**, "A time-resolved, multi-symbol molecular recorder via sequential genome
  editing" (*Nature* 608:98–107) — DNA Typewriter.
- **Chen et al. 2024**, ENGRAM (*Nature* 632:1073–1081) — symbolic recording of signalling and
  cis-regulatory activity to DNA. *(cited throughout; not yet read in full — worth doing early)*

*Applications of sequential recorders*
- **Yang, Kim, Seidel et al. 2026**, mouse embryo lineage tracing (bioRxiv 2026.07.29.741625) —
  1.34M-cell E13.5 phylogeny.
- **Park, Chang et al. 2026**, metastasis lineage recording (bioRxiv 2026.08.10.744013) —
  NCI-H1299 xenograft, 166 tapes × 6 sites, 105k cells.

*Inference methods*
- **Pilarski, Stadler & Seidel 2026** (*PLOS Comput Biol* 22:e1014370) — simulation benchmark of
  TiDeTree and SciPhy.
- **Mulberry & Stadler 2026** (*Theor Popul Biol* 168:32–43) — analytic reconstruction bounds for
  sequential recorders.
- **Zwaans, Seidel, Manceau & Stadler 2025** (*Phil Trans R Soc B* 380:20230318) — GABI.
- **Schiffman et al. 2024** (*Nat Genet* 56:2174–2184) — PATH / PATHpro.

*Biology for planned applications*
- **Hamazaki et al. 2024** (*Nat Cell Biol* 26:1790) — RA-gastruloids.
- **Marjanovic et al. 2020** (*Cancer Cell* 38:229) — HPCS discovery.
- **Chan et al. 2026** (*Nature* 651:231) — HPCS lineage tracing and ablation.

**Goal:** understand SciPhy well enough to (a) extend it to inference of *signalling
history* with ENGRAM, and (b) evaluate a move to simulation-based inference for
scalability.

---

## Session 0 — Background: how DNA Typewriter actually works

### 0.1 The division of labor: prime editor = machine, pegRNA = symbol

The **prime editor** is a single generic protein — Cas9 **H840A nickase** fused to an
M-MLV **reverse transcriptase**. PE2 in the original Typewriter work; **PEmax +
hMLH1dn** (dominant-negative MLH1 to suppress mismatch repair reversion) in later work
and in the mouse embryo. On its own it has no address and no message.

All specificity and all *content* come from the **pegRNA**:

| Part of pegRNA | Function |
|---|---|
| 20-nt **spacer** (5′) | base-pairs the protospacer → specifies *where* Cas9n nicks |
| scaffold | binds Cas9 |
| 3′ ext: **PBS** (primer binding site) | anneals the nicked 3′ DNA end |
| 3′ ext: **RTT** (RT template) | encodes *what sequence gets written* |

**Write cycle** (Typewriter Fig. 1b):

1. Cas9n nicks the **PAM-containing strand**, 3 bp 5′ of the PAM.
2. The liberated 3′ DNA end anneals to the pegRNA **PBS**.
3. RT extends that 3′ end, reverse-transcribing the **RTT** into the genome as a
   **3′ flap**.
4. Flap equilibration; 5′ flap excised (FEN1/EXO1); ligation.
5. Mismatch repair resolves the heteroduplex. (hMLH1dn biases this toward *keeping*
   the edit — hence the ~3-fold boost from PEmax+hMLH1dn.)

**Key consequence:** the information written lives in the *pegRNA*, not in the target.
Every DNA Typewriter pegRNA shares the **same 20-nt spacer** and differs only in its
RTT. This is why thousands of concurrent symbols can be written to a **single** target
site — the symbol is a property of the writer, not of the address. It is also why
"epistasis" between symbols is minimal and why symbol identity and target position are
orthogonal degrees of freedom.

Also note: **nickase, not nuclease.** No double-strand break ⇒ no NHEJ, no inter-target
deletion, no wholesale excision of consecutive target sites. This is the single biggest
molecular advantage over GESTALT/scGESTALT/CARLIN-style recorders, and it is why the
"information loss" failure mode is largely absent *within* a tape.

### 0.2 Why sequential editing works — at the level of actual bases

**TAPE-1 architecture:** a 3-bp **key** `GGA`, followed by a tandem array of a 14-bp
**monomer** `TGATGGTGAGCACG` whose positions 4–6 are `TGG` — i.e. **each monomer carries
a PAM**.

```
GGA TGATGGTGAGCACG TGATGGTGAGCACG TGATGGTGAGCACG ...
key      monomer1        monomer2        monomer3
```

A functional target = 20 bp protospacer immediately 5′ of a PAM.

**At monomer2's PAM** (the only intact site):

```
  GGA   +  TGATGGTGAGCACG  +  TGA        PAM = TGG (m2 positions 4-6)
  key         monomer1        m2[1-3]
  = GGATGATGGTGAGCACGTGA   (20 bp)   ✓ ACTIVE
```

**At monomer3's PAM** (and every PAM further downstream):

```
  ACG   +  TGATGGTGAGCACG  +  TGA        PAM = TGG (m3 positions 4-6)
 m1[12-14]    monomer2        m3[1-3]
  = ACGTGATGGTGAGCACGTGA   (20 bp)   ✗ INACTIVE
      ^^^ 3 mismatches vs. spacer, PAM-distal
```

The key `GGA` has been replaced by the tail of the preceding monomer, `ACG`. **This is
what "partial CRISPR–Cas9 target sites, all but the first truncated at their 5′ ends and
therefore inactive" means.** A 3-bp PAM-distal mismatch is empirically sufficient to
block prime editing: only **0.6%** of 2×TAPE-1 reads had site 2 edited without site 1
(Fig. 1d).

**The write, and the carriage return.** Cas9n nicks 3 bp from the PAM, which lands
*exactly at the monomer1/monomer2 junction*. The 5-bp insertion is `NN` (2-bp symbol
barcode, unique per pegRNA) + `GGA` (the constant key):

```
GGA TGATGGTGAGCACG NN GGA TGATGGTGAGCACG TGATGGTGAGCACG ...
key     monomer1   BC key      monomer2        monomer3
```

Two things happen at once:

1. **The old site dies.** Its protospacer becomes `ATGGTGAGCACGNNGGATGA` — the
   PAM-proximal **seed** is destroyed. It can never be re-edited. ⇒ **irreversibility**,
   and it is *structural*, not probabilistic.
2. **A new site is born one monomer downstream.** The inserted `GGA` now sits
   immediately 5′ of monomer2, regenerating `GGA + monomer2 + m3[1-3]` with monomer3's
   `TGG` as PAM — **byte-for-byte the identical 20-bp protospacer.** The same pegRNA
   spacer works again, at position 2.

The insertion carries its own carriage return. The "type guide" (write-head) advances
exactly one monomer per write; the array fills strictly 5′→3′.

#### Key vs. PAM — do not conflate

|  | **PAM** (`TGG`) | **Key** (`GGA`) |
|---|---|---|
| What it is | motif read **directly by the Cas9 protein** (PAM-interacting domain) | 3 bases of the **protospacer** — positions 1–3, the PAM-distal end |
| Position | immediately **3′** of the 20-bp protospacer | immediately **5′** of a monomer; 17–20 bp *upstream* of the PAM |
| Recognized by | protein–DNA contact. **Not present in the pegRNA at all** | **Watson–Crick pairing with nt 1–3 of the pegRNA spacer** |
| Constraint | must be `NGG` — hard SpCas9 requirement | arbitrary; free design choice. TAPE-6 uses a **4-bp** key and has a *lower* sequential error rate |
| Belongs to | **the monomer** (positions 4–6 of `TGATGGTGAGCACG`) | not part of any monomer — it is the separate, transferable token |

The design arithmetic is the whole trick:

$$\underbrace{3}_{\text{key}} \;+\; \underbrace{14}_{\text{monomer}_n} \;+\; \underbrace{3}_{\text{monomer}_{n+1}[1..3]} \;=\; 20\ \text{bp protospacer},\qquad \text{PAM}=\text{monomer}_{n+1}[4..6]$$

A monomer is 14 bp — **exactly 3 bp short** of completing a protospacer for the next
monomer's PAM. The key supplies those 3 bp. Anywhere without a key presents `ACG`
(monomer positions 12–14) in place of `GGA`: a full 3/3 mismatch at protospacer
positions 1–3.

And **the key is written by the edit** — every insert is `[symbol][GGA]`, landing at the
monomer$_n$/monomer$_{n+1}$ junction, so the new `GGA` ends up immediately 5′ of
monomer$_{n+1}$. The key is a token handed one position down the array per write. Same
pegRNA spacer works at every position.

*Why the 3-bp discrimination works so well:* prime editing has a **higher fidelity bar
than nuclease Cas9**, because a productive edit needs not only R-loop formation and
nicking but also stable capture of the nicked 3′ end by the PBS and successful RT
extension. Nuclease Cas9 often tolerates PAM-distal mismatches; prime editing much less
so. The architecture leans on this.

### 0.2b Construct architecture — what is integrated where

**This differs by experiment and it matters.** The three components are *not* three
separate integrations.

| Experiment | TAPE | pegRNA | Prime editor |
|---|---|---|---|
| Typewriter Figs. 1–3 (HEK293T) | piggyBac, stable | **transient plasmid**, re-transfected per "epoch" | **transient plasmid** (PE2, later PEmax + hMLH1dn) |
| Typewriter Figs. 4–5 (lineage tracing) | **lentiviral, co-integrated with its pegRNA**, MOI ≈ 19 | **same cassette as the TAPE** (U6-pegRNA-InsertBC) | Dox-inducible PE2, separately integrated (monoclonal iPE2(+) line) |
| Mouse embryo | **piggyBac, co-integrated with its epegRNA** (`epegRNA::TAPE-BC::circTAPE`) | **same cassette as the TAPE** | PEmax-P2A-dTomato, separate piggyBac construct |

⇒ In both lineage-tracing configurations: **PE separate; pegRNA + TAPE together.**
Choi et al. state the consequence directly: *"pegRNAs expressed by TargetBC-defined
integrants **compete** to mediate insertions at the TAPE-1 arrays **within the same
cell**."*

**Copy numbers, measured:**

- *Prime editor.* Mouse ddPCR: embryo #3 ≈ **7 copies** → extensive editing; embryo #2 ≈
  **2 copies** → modest; embryo #6 → **no detectable PEmax** → editing low-to-absent
  *despite carrying 5 TAPE barcodes*. A clean dose–response, n = 3.
- *TAPE/pegRNA integrations.* Embryo #3: 11, all single-copy. Embryo #2: 17 distinct
  barcodes but **~35 actual integrations** — some barcodes multi-copy from piggyBac
  excision/re-integration. Also seen in high-MOI culture; handled by
  `tape/copynumber.py`.

#### *cis* vs *trans*: which perturbations hit which parameter

**A pegRNA is diffusible and acts in *trans*.** Its copy number and chromatin context
affect the cell-wide pegRNA pool — every tape in that cell equally. This is the key
identifiability boundary.

| Perturbation | Acts in | Data signature | Where it lives in SciPhy |
|---|---|---|---|
| pegRNA cassette copy number | **trans** | changes **which symbol** is written → shifts $\xi_i$, **not** $\lambda$ | insert probabilities $\xi$ ✓ |
| pegRNA cassette chromatin / silencing | **trans** | same — shifts $\xi_i$ for that symbol | $f$ ✓ |
| PE copy number / PE silencing | **trans** | scales **all** tapes in that cell by a common factor | ✗ **not modeled** — would need a per-lineage rate multiplier |
| TAPE locus chromatin / accessibility | ***cis*** | changes that **one** tape's rate | per-tape clock rate $r_z$ ✓ |
| TAPE array length / contraction | ***cis*** | changes that tape's saturation point | $N$ per tape ✓ |

⇒ Differing pegRNA copy number is a **composition** effect, not a rate effect. And the
mouse hematopoietic slowdown is a ***trans*** effect (PEmax silencing / SAMHD1-limited
dNTP supply hitting all 11 tapes in those cells simultaneously) that per-tape $r_z$
structurally **cannot** express. See row A2/A8.

**Nasty coupling:** because pegRNA and TAPE are on the *same* construct, silencing an
integration removes both its symbol from the pool **and** that tape from the readout.
The mouse paper attributes the 20% and 3% recovery of 2 of 11 TAPEs to "epigenetic
silencing of a subset of circTAPE-encoding integrations." **Dropout and rate are
correlated through a shared latent cause** — easy to simulate, awful to write a
likelihood for. (Chromatin dependence of prime editing is directly measured, not
hypothesized: Li et al. 2024, *Cell* 187:2411, "Chromatin context-dependent regulation
and epigenetic manipulation of prime editing" — mouse ref 45.)

#### RNP assembly, mechanistically

PE is translated in the cytoplasm and imported via NLS; pegRNAs are Pol III (U6)
transcripts made in the nucleus and never exported. Loading is competitive and
essentially stoichiometric — any pegRNA can load any PE — so

$$[\text{writer for symbol } i] \;\approx\; [\text{PE}] \times \frac{\text{pegRNA}_i}{\sum_j \text{pegRNA}_j}$$

which is exactly why insertion frequency tracks *relative* pegRNA abundance at
$r = 0.87$–$0.94$. Cas9 is generally limiting relative to guides; apo-Cas9 is unstable
while guide-bound Cas9 is stable. **Two cleanly separated knobs: PE dosage sets the
global rate, guide composition sets the symbol distribution.** Convenient for modeling —
and it is precisely the second knob that ENGRAM hijacks.

### 0.3 Consequences that matter for the phylogenetics

| Property | Why it holds | Why it matters downstream |
|---|---|---|
| **Order is *read*, not inferred** | position in the array = rank order of writing | SciPhy's state space is *ordered tuples*; a huge information gain over unordered scar sets |
| **Irreversible** | edit destroys its own seed region | makes the CTMC upper-triangular; enables the ancestral-state-**intersection** trick in the likelihood |
| **One active site at a time** | only the 5′-most monomer has a key | edits are *serialized* — the process is a walk along a line, not N independent processes |
| **Saturation** | array has finite monomers (5, 6, 12, 20…) | absorbing boundary; the Poisson step in SciPhy needs the "≥ remaining sites" tail mass piled on the last state |
| **Thousands of symbols, one target** | symbol in pegRNA RTT, all spacers identical | rich per-edit information; also the hook for ENGRAM (symbol ↔ signal) |
| **No DSB** | Cas9 H840A nickase | no inter-site deletion within a tape; dropout is a *readout* problem, not a *recording* problem |

### 0.4 Rates — three distinct levels, do not conflate

#### Level 1: symbol-to-symbol (which barcode is inserted)

Two separable components. The paper's `edit score` = log₂(insertion frequency /
pegRNA abundance) is designed exactly to separate them.

- **pegRNA abundance.** Site-1 barcode frequency vs. pegRNA abundance in the plasmid
  pool: **Pearson r = 0.87** (ED Fig. 1d); improves to **r = 0.94** when corrected with
  post-cloning pool abundances. So yes — differential pegRNA supply is a first-order
  driver of *which symbol* gets written. Deliberately exploited: programmes 4 and 5
  encode "signal strength" by mixing pegRNA pairs at 1:3 vs. 1:1 / 1:2 / 1:4 / 1:8 and
  the ratios are recovered from the data (Fig. 2h, ED Fig. 4e,f). **This is the
  conceptual seed of ENGRAM.**
- **Intrinsic sequence bias**, *after* normalizing for abundance. Best `CCGGA` = +0.98,
  worst `TGGGA` = −2.38 → spread of 3.36 log₂ ≈ **10-fold**. Highly reproducible across
  replicates (r = 0.97–0.99) and across positions in the array (r = 0.99), so it is a
  property of the *symbol*, not the site. Mechanism: RTT sequence affects RT
  processivity and 3′-flap stability/annealing; flap sequence affects 5′-flap excision
  and MMR resolution; 3′ extension affects pegRNA folding/stability. epegRNAs
  (structured 3′ motif) narrow the spread: 14/16 NNGGA and 59/64 NNNGGA barcodes within
  a 2-fold range; 1,509/1,908 6N+GGA barcodes within a 4-fold range.

> **Note for SciPhy:** these map onto SciPhy's insert-probability vector
> $f = (f_1, \dots, f_n)$, which the model treats as **shared across all tapes and all
> sites, and constant in time**. Both assumptions are testable and both are things
> ENGRAM would break on purpose.

#### Level 2: tape-to-tape (this is SciPhy's per-tape clock rate)

**Differential pegRNA expression cannot explain this level.** pegRNAs are diffusible and
act in *trans*, so every tape in a given cell sees the same pegRNA pool. Tape-to-tape
rate variation must be *cis*:

- **Chromatin context / integration site.** piggyBac integrates semi-randomly; the
  Typewriter paper attributes uneven TAPE recovery to "site-of-integration effects on
  expression," citing Schep et al. on chromatin context shaping Cas9-induced repair
  outcomes.
- **Copy number.** piggyBac integrations are sometimes duplicated. The mouse paper has a
  dedicated module (`tape/copynumber.py`) inferring integer copy number from read
  abundance.
- **Tape sequence**, if orthogonal tapes are used. In the 48-TAPE screen, efficiency and
  sequential error rate varied substantially by basal spacer / key / monomer. TAPE-27
  had >50% greater efficiency than TAPE-1 but 2× the sequential error rate; TAPE-6
  (same basal spacer as TAPE-1, 4-bp key instead of 3-bp) had a *lower* error rate — a
  longer key buys specificity. *Not a factor in the mouse embryo: all 11 integrations
  are TAPE-1, differing only in integration barcode and genomic locus.*
- **Array length / saturation.** Arrays contract in vivo; observed mouse TargetBCs had
  3, 4, or 5 monomers, and long synthetic arrays (12×, 20×) recovered only 8.4 ± 3.3 and
  12.5 ± 4.3 repeats respectively. Shorter tapes reach the absorbing state sooner.

#### Level 3: cell-to-cell — the messy one

**"Pseudo-processivity."** Unconditional site-1 editing ≈ 6%, but site-2 and site-3
editing *conditional on the preceding site already being edited* ≈ 20% — a ~14% excess of
elongation over initiation, reproduced with episomal tapes and across serial
transfections. Candidate explanations offered: heterogeneous transfection
susceptibility, chromatin context, cell cycle phase. The authors state "the primary
reason remains unclear."

Whatever the cause, the statistical shape is a **latent per-cell (or per-cell × per-tape)
frailty that induces positive correlation between successive edits.** Separately, a
modest 1–10% *decrease* after site 2, possibly because each successive site is "active"
for less time than its predecessor.

**Also observed in vivo (mouse paper), and worse:**
- Editing is **not clock-like in time**: a burst at the 2-cell stage coincident with
  major ZGA (marking the first cleavage unambiguously — a genuine gift for rooting),
  then **quiescence for several divisions**, then resumption around E6 and relative
  stability thereafter.
- Editing rate depends on **cell type**: hematopoietic lineages progressively slow as
  they differentiate. Confounded between PEmax silencing and known dNTP-supply limits on
  prime editing (SAMHD1 / dNTP bottleneck literature, mouse refs 58–60).
- **Missingness is severe**: only ~50% of the full 1.75M cell × 11 TAPE matrix was
  confidently genotyped.

### 0.5 Empirical rate/saturation numbers worth remembering

From the 25-day monoclonal HEK293T expansion (Typewriter Fig. 4):

- 3,257 cells, 13 TargetBC-associated TAPE arrays, **59 editable sites** per cell.
- **39.4 ± 6.3 edits per cell** accumulated over 25 days / ~20 doublings.
- Distribution is **Poisson-like: mean 39.4, variance 40.0.** ⇒ ~2 edits per cell
  division. This is the direct empirical warrant for SciPhy's Poisson step.
- Active type guides declined **13 → 8.6 per cell** over 25 days as tapes saturated ⇒
  the absorbing boundary is *not* a rare corner case; it bites within the experiment.
- Site-specific saturation is strongly graded: site 1 mean 96.8% edited, site 5 mean
  19.7% (Fig. 4c). Note this is a *consequence* of serialization, not of site-specific
  rates.
- Mean pairwise difference between cells: 41.9 ± 5.3 edits; to nearest neighbour
  22.2 ± 6.7.

---

## Running list: DNA Typewriter reality vs. SciPhy model assumptions

Populate as we work through the methods. Each row is a candidate extension point.

| # | SciPhy assumption | Reality (source) | Bearing on ENGRAM / SBI |
|---|---|---|---|
| A1 | Constant editing rate $r_z$ per tape, constant **in time** (strict clock) | ZGA burst → quiescence → resumption (mouse paper, Discussion) | ENGRAM *requires* time-varying rates; this assumption must go |
| A2 | Rate does not depend on cell state | Hematopoietic slowdown (mouse paper) | Rate becomes a function of lineage/state — same machinery as signal-dependence |
| A3 | Insert probabilities $\xi_i$ shared across tapes, sites, and **time** | Symbol frequency ∝ pegRNA abundance × intrinsic bias; abundance is manipulable and, in ENGRAM, signal-driven | **This is the single most important hook.** ENGRAM ⇒ $f_i = \xi_i(t, \text{signal})$ |
| A4 | Equal editing rate across sites within a tape | ~14% elongation-over-initiation excess; 1–10% decline after site 2 | Site-indexed rates, or an explicit latent frailty |
| A5 | Independence across tapes given the tree | Shared per-cell PE/pegRNA supply, shared cell-cycle phase ⇒ frailty couples tapes within a cell | Breaks likelihood factorization over tapes → strong argument for SBI |
| A6 | No dropout / missing-data model (stated limitation) | ~50% of the mouse cell × TAPE matrix missing; circTAPE recovery from nuclei poor | Needs an observation model; easy to *simulate*, hard to write down |
| A7 | No sequential error (edits only ever at the type guide) | 0.6% out-of-order editing in TAPE-1; higher for other TAPEs (TAPE-27 2× worse) | Small, but it is the term that makes exact likelihoods ugly |
| A8 | Rate variation is **per-tape** (*cis*) only | PE copy number / silencing is a ***trans*** effect scaling **all** tapes in a cell at once (embryo #6: no PEmax ⇒ no editing despite 5 TAPEs) | Needs a **per-lineage** rate multiplier orthogonal to $r_z$; also the natural place to put ENGRAM's time-varying rate |
| A9 | Dropout (if added) independent of rate | pegRNA and TAPE are **co-integrated** ⇒ silencing removes the symbol from the pool *and* the tape from the readout — shared latent cause | Correlated missingness; a strong SBI argument since the joint is trivial to simulate, intractable to write down |

⚠ **A9's second limb has never been measured.** Row A9 asserts *both* that the tape leaves the
readout and that the symbol leaves the writing pool. Only the first has been observed (Park,
2026-09-02/03: tape loss is heritable, discrete, and heritable below the clone). The second — the
**trans** consequence, symbol $s(z)$ vanishing from *other* tapes in the same cells — is a
prediction of the co-integration story that no dataset has yet been asked. It is also the only
**orthogonal** check on the whole silencing interpretation, since everything measured so far is
missingness, which is what technical dropout looks like too. ⚠ It is a hypothesis, not a deduction:
the pegRNA is Pol III (U6) and the tape/mRFP Pol II (EF1α), and locus heterochromatin taking both is
likely but not forced. Design, blockers and the validation ladder: §"Open empirical question: is
there a *cis*-preference", "Testability — Park", and
`analyses/2026-08_park-compatibility/README.md` §"Two directions from the B = 1,000 run".

---

# Session 1a — The editing model (pp. 10, Definitions 1–3, Eqs. 1–2)

## 1a.1 Notation inventory

| Symbol | Meaning | HEK293T | Mouse |
|---|---|---|---|
| $k$ | **tapes** per cell | 13 | 11 |
| $N$ | **sites** per tape | 5 (three tapes have 4) | 6 |
| $M$ | **alphabet** size | 19 | 8–13 |
| $\Gamma=\{\gamma_1,\dots,\gamma_M\}$ | the alphabet | 19 trinucleotides | 3-nt symbols (+1 4-nt) |
| $\lambda$ | **editing / clock rate**, per tape | inferred | inferred |
| $\xi=(\xi_1,\dots,\xi_M)$ | insert probabilities, $\sum \xi_i = 1$ | inferred (Dirichlet(1.5)) | inferred |

## 1a.2 Definition 1 — sequential susceptibility

> *"Initially, only a tape's first site is susceptible to editing. Subsequent sites are
> edited sequentially: editing at site $i$ is only possible if site $i-1$ is already
> edited."*

Session 0's molecular story as an axiom: only monomer 1 has a `GGA` key 5′ of it; the
edit installs a new key licensing monomer 2 and nothing else.

**Consequence bigger than it looks:** at any instant a tape has **exactly one** editable
site. A tape is not $N$ parallel processes — it is a **single pointer walking a line**.
This is why the state is an ordered *sequence* rather than an $N$-vector, and why the
per-tape rate does not decay as sites fill.

## 1a.3 CTMC primer

### The object

A CTMC is (i) a state space $\Omega$, (ii) a **generator** $Q$ with off-diagonal
$q_{ab}\ge 0$ = rate of $a\to b$ and $q_{aa}=-\sum_{b\ne a}q_{ab}$, (iii) a start state.

**Dynamics:** in state $a$, wait $\text{Exp}(\lambda_a)$ with $\lambda_a=-q_{aa}$, then
jump to $b$ w.p. $q_{ab}/\lambda_a$. Repeat.

Two separable pieces — a **clock** (when) and a **jump chain** (where). SciPhy's entire
factorization follows from this split.

### Why exponential holding times are *forced*

Markov property ⇒ given the present, the future is independent of the past. In
continuous time this **requires** memorylessness,
$P(T>s+t\mid T>s)=P(T>t)$, and the exponential is the unique continuous distribution
with that property. With (say) Gamma holding times, elapsed waiting time would predict
residual waiting time, the state alone would no longer summarise history, and the chain
would not be Markov on $\Omega$.

*Physically reasonable here?* Largely — a well-mixed steady-state RNP pool doing 3D
search with small constant success probability per unit time. No aging, no maturation,
no ratchet; each instant is a fresh independent trial.

*Known failures:* pseudo-processivity (site-2 rate ≈20% conditional on site 1 edited vs.
≈6% unconditional) and the mouse's three-phase burst/quiescence/resumption. Rows **A1**,
**A4**.

### The generator for *this* chain (not written down in the paper)

Write $a\oplus\gamma_i$ for "$a$ with $\gamma_i$ appended". Then

$$q_{a,\,a\oplus\gamma_i} = \lambda \xi_i \quad (|a|<N), \qquad q_{ab}=0 \ \text{otherwise}$$

Total exit rate from any non-absorbing state:
$\lambda_a=\sum_i \lambda \xi_i = \lambda\sum_i \xi_i = \lambda$.
Jump chain picks $\gamma_i$ w.p. $\lambda\xi_i/\lambda=\xi_i$ — a Categorical($\xi$) draw **independent
of the clock**.

> **The whole editing model is: an $\text{Exp}(r)$ clock plus an independent
> Categorical($\xi$) symbol draw, repeated until the tape is full.** The two-step
> factorization of the transition probability is then inevitable, not clever.

Toy chain, $N=2$, $M=2$:

```
                           ┌── rf₁ ──→ (γ₁,γ₁)  ▣
            ┌── rf₁ ──→ (γ₁)
            │              └── rf₂ ──→ (γ₁,γ₂)  ▣
   ∅ ───────┤
            │              ┌── rf₁ ──→ (γ₂,γ₁)  ▣
            └── rf₂ ──→ (γ₂)
                           └── rf₂ ──→ (γ₂,γ₂)  ▣

   exit rate = rf₁ + rf₂ = r   from ∅, (γ₁), (γ₂)
   exit rate = 0               from any ▣  (absorbing)
```

The transition graph is an **$M$-ary tree of depth $N$** rooted at $\varnothing$: one
parent (own prefix), $M$ children, no cycles, no back-edges.

### Why continuous time, not discrete

- **Branch lengths are real numbers** — need $P(a\to b\mid t)$ for arbitrary $t>0$.
- **Editing isn't synchronised to division** — Typewriter notes prime editing continues
  in non-mitotic cells; accumulation is "primarily a function of time."
- **Composability** — $P(t)=e^{Qt}$ gives Chapman–Kolmogorov $P(s+t)=P(s)P(t)$, which is
  what lets you multiply along a root-to-tip path. This is *the* reason phylogenetics
  uses CTMCs.

### How this chain differs from a standard substitution model

SciPhy is deliberately *shaped* like one (so `SciPhySubstitutionModel` can slot in where
Jukes–Cantor goes), but violates the usual assumptions:

| Standard (JC69, GTR…) | SciPhy editing model |
|---|---|
| $|\Omega|=4$ | $|\Omega|\sim10^5$–$10^6$ |
| **Reversible**: $\pi_a q_{ab}=\pi_b q_{ba}$ | **Not reversible**: $q_{ba}=0$ whenever $q_{ab}>0$ |
| Ergodic, stationary $\pi$ | **Absorbing**; all mass ends at length-$N$ states |
| Equilibrium frequencies meaningful | Meaningless — only equilibrium is saturation |
| Root placement irrelevant (pulley principle) | **Root placement matters** ⇒ Eq. 10 pins origin at $\varnothing$ |
| Homoplasy via back-substitution | No back-mutation; only convergent forward edits |

## 1a.4 Definition 2 and the "bounded Poisson process"

$$X(t) = \min\big(N(t),\,N\big), \qquad N(t)\sim\text{Poisson}(\lambda t)$$

**View A — truncated count.** Ordinary Poisson body, piled-up tail:

$$P(X(t)=j)=e^{-\lambda t}\frac{(\lambda t)^j}{j!}\ (j<N),\qquad P(X(t)=N)=1-\sum_{j=0}^{N-1}e^{-\lambda t}\frac{(\lambda t)^j}{j!}$$

All mass that "would have been" at $N,N{+}1,\dots$ collapses onto $N$. → Eq. 5.

**View B — absorbed CTMC.** Pure-birth on $\{0,\dots,N\}$, rate $\lambda$ for $j<N$, rate 0 at
$N$. Same object; A is how to compute, B is what it is.

### Why the count is *exactly* Poisson

**Every non-absorbing state has the identical exit rate $\lambda$.** That is what makes jump
times a genuine Poisson process. A rate depending on tape fullness would give a general
pure-birth process and none of the clean formulas.

What guarantees constant exit rate? **The sequential architecture** — exactly one active
site at all times.

*Contrast, non-sequential recorder:* $N$ independent sites at per-site rate $\rho$ ⇒
total rate $\propto$ (unedited sites remaining), which **declines**. Measured in mouse
Fig. 3D: idealized non-sequential $1\times66$ (red) falls **~6-fold**, 8.8 → 1.5
edits/day; sequential (blue) holds flat at ~4.1/day.

> **"Bounded Poisson" = constant rate $\lambda$ until a hard wall, then zero.**
> Constant-until-saturation is the design goal of DNA Typewriter and the reason the maths
> is this clean.

### Why per-cell totals need not look Poisson

1. **Truncation breaks additivity.** Independent Poissons sum to Poisson; independent
   *truncated* Poissons do not.
2. **Tapes are heterogeneous** — different $r_z$, different $N_z$ (three HEK293T tapes
   have $N=4$).
3. **Cells share ancestry** — a sample of cells is not i.i.d.; sister cells share nearly
   all edit history. Empirical histogram can be multimodal though each marginal is not.

Empirically it often does look Poisson anyway: Typewriter Fig. 4d mean 39.4 / var 40.0
over 3,257 cells; mouse Fig. 2C unimodal at 56/66. **Relevant if you want a Poisson-based
summary statistic for SBI.**

## 1a.5 Why $k \ne M$

|  | HEK293T | Mouse |
|---|---|---|
| $k$ (tapes) | 13 | 11 |
| $M$ (symbols) | **19** | **13** at ≥0.5% (8 at sites 3–6) |

The premise to drop: co-integration of pegRNA and TAPE does **not** pair tapes with
symbols, because **pegRNAs act in *trans***. The alphabet at any tape is the union of all
pegRNAs in the cell. Co-integration is a delivery convenience, not a functional coupling.

- **HEK293T ($M>k$):** MOI ≈19 → ~19 integrations, ~19 InsertBCs; SciPhy retained only
  the **13 most frequent** TargetBCs. Tapes filtered, symbols not.
- **Mouse ($M>k$), lovely reason:** complex library injected, only 11 integrated, yet 12
  symbols at site-1, 9 at site-2, 8 at sites 3–6. *"the additional symbols at sites 1-2
  were likely mediated by epegRNAs transiently expressed shortly after PNI, and are thus
  restricted to the 5′-most sites."* ⇒ **$M$ was larger early and shrank** — a
  time-varying alphabet the model assumes away.

**Different structural roles:**
- $k$ = **replicate recording channels**. Likelihood *factorizes* over $k$ ("embarrassingly
  parallel").
- $M$ = **alphabet size**. Enters only *inside* a single transition probability, via $\xi$.

Capacity: $M^N$ per tape, $M^{kN}$ per cell. Mouse $8^6\approx2.6\times10^5$ per tape,
$8^{66}\approx10^{59}$ per cell — the number the mouse paper quotes.

> **For ENGRAM the decoupling is by design:** $M$ becomes the *signal* axis
> (signal-responsive promoters driving $M$ reporter pegRNAs), $k$ stays the *replication*
> axis (passive substrates). $M$ then has nothing to do with $k$.

## 1a.6 Definition 3 — irreversibility

Molecular basis: the 5-bp insertion lands 3 bp from the PAM and destroys the
PAM-proximal seed. **Structural**, not a low-probability event.

Formally: $q_{ab}=0$ unless $a\sqsubseteq b$ ($a$ a **prefix** of $b$). $Q$ is "upper
triangular" w.r.t. the prefix partial order.

1. **Absorbing state.** $|a|=N \Rightarrow \lambda_a=0$. The "wall".
2. **No back-mutation.** Convergence still possible (two lineages independently writing
   $\gamma_3$ at site 1); reversion is not. Homoplasy is one-directional.
3. **The intersection trick.** Children with ancestor sets $A_k,A_j$ ⇒ parent lies in
   $A_k\cap A_j$, because an edit in one child but not the other *cannot* have been in
   the parent. **Eq. 9 — the load-bearing beam of the likelihood.** → Session 1c.

## 1a.7 The state space (Eq. 2)

$$\Omega=\Big\{(s_i)_{i\le n} : s_i\in\Gamma,\ 0\le n\le N\Big\}$$

$\varnothing$ = unedited start for all $k$ tapes; every length-$N$ tuple absorbing.

**Ordered sequences, not sets or multisets.** $(\gamma_3,\gamma_7)\ne(\gamma_7,\gamma_3)$.
That inequality *is* the information gain over GESTALT-style unordered recorders.

$$|\Omega|=\sum_{n=0}^{N}M^n=\frac{M^{N+1}-1}{M-1}$$

| Dataset | $M$ | $N$ | $\vert\Omega\vert$ |
|---|---|---|---|
| HEK293T | 19 | 5 | **2,613,660** |
| Mouse-like | 8 | 6 | **299,593** |

A naive $e^{Qt}$ on 2.6M states, per branch, per tape, inside MCMC — hopeless.
Tractability comes entirely from (a) prefix structure (never build $Q$) and (b)
intersection pruning (never enumerate $\Omega$).

## 1a.8 The $a$, $b$, $c$ notation

$Y_t=a$, $Y_{t+\Delta t}=b$, $c=b\setminus a$.

**Not ordinary set difference.** Irreversibility forces $a\sqsubseteq b$, so $c$ is the
**suffix** of $b$ beyond position $|a|$. E.g. $a=(\gamma_2)$, $b=(\gamma_2,\gamma_1,\gamma_3)$
⇒ $c=(\gamma_1,\gamma_3)$, $|c|=2$ (Fig. 6b).

Why bother: $(a,b)$ carries the same information as $(a,c)$, and $c$ splits cleanly into
"how many" ($|c|$, the clock) and "which ones in what order" ($c$, the jump chain) —
**independent by construction of the generator**:

$$P_{a,b}(\Delta t;\xi,\lambda)=\underbrace{P(|c|\mid\Delta t,\lambda)}_{\text{bounded Poisson}}\times\underbrace{P(c\mid |c|,\xi)}_{\text{product of }\xi_i}$$

→ Session 1b.

## 1a.9 ⚑ The ENGRAM hook is inside Definition 2b

> *"We additionally assume that insertions operate independently — an insertion at a
> previous site does not influence the insertion probability at the currently active
> site."*

In generator terms: **$\xi_i$ does not depend on $a$.** Symbol draws are i.i.d.
Categorical($\xi$) at every step.

**This is exactly the assumption ENGRAM must break, and the way it breaks *is* the
signal.** If $\xi_i(t)$ varies in time, symbols at successive sites become *marginally*
dependent, because consecutive sites are written at nearby times and $f$ varies smoothly.
**The dependence structure between adjacent positions is the temporal signal trajectory.**

DNA Typewriter already demonstrates this in reverse: **bigram frequency matrices**
(Fig. 2c–g) are strongly non-uniform precisely because the pegRNA pool was changed
between epochs, and off-diagonal asymmetry recovers the true epoch ordering (ED Fig. 4c;
robust down to 2,500 reads). Proof-of-concept that temporal $f$ variation is real and
decodable. ENGRAM swaps the pipette for a biological signal.

### ⚠ Do not assume intractability prematurely

Conditional on $n$ events in $[0,T]$, Poisson event times are distributed as order
statistics of $n$ i.i.d. Uniform$[0,T]$. So

$$P(\text{symbols}\mid n,T)=\int_{0<t_1<\cdots<t_n<T}\prod_{j=1}^{n}f_{s_j}(t_j)\,\frac{n!}{T^n}\,dt_1\cdots dt_n$$

— an $n$-dimensional ordered-simplex integral with $n\le N=6$. **May well admit a
recursion or quadrature.** The likelihood-based route may survive the ENGRAM extension
further than expected. Hold SBI in reserve for what genuinely resists it: correlated
dropout (**A9**), per-lineage rate multipliers (**A8**), cell-state-dependent rates
(**A2**).

---

# Session 1b — Transition probabilities (Eqs. 3–7)

## 1b.1 Step 1 — how many

$$P(|c| = j;\, r, \Delta t) = \begin{cases} \dfrac{(r\Delta t)^j}{j!}e^{-r\Delta t} & |b| < N \quad \text{(Eq. 3)}\\[2ex] 1 - \displaystyle\sum_{m=0}^{j-1}\dfrac{(r\Delta t)^m}{m!}e^{-r\Delta t} & |b| = N \quad \text{(Eq. 4)}\end{cases}$$

Eq. 4 is just $P(N(\Delta t)\ge j)$ — the upper tail piled onto the last state.

**It is a proper pmf** over $j\in\{0,\dots,N-|a|\}$, despite looking like two glued-together
formulas: body terms sum to $\sum_{m=0}^{N-|a|-1}\text{Pois}(m)$, saturating term is
$1-\sum_{m=0}^{N-|a|-1}\text{Pois}(m)$, total exactly 1.

## 1b.2 Step 2 — which ones

$$P(c;\,|c|=j,\xi)=\prod_{m=|a|+1}^{|a|+j}\prod_{l=1}^{M} f_l^{\,\mathbf{1}(\gamma_l,\,s_m)}\quad\text{(Eq. 6)}$$

The inner product over $l$ is **cosmetic** — the one-hot indicator kills all but one factor,
so this is just $\prod_m f_{s_m}$. Written this way for implementation and because
$\partial/\partial f_l$ is then clean for MCMC. **Definition 2b (independence) is what lets
it factorize.**

## 1b.3 Step 3 — the product

$$P_{a,b}(\Delta t;\xi,\lambda)=P(|c|;\Delta t,\lambda)\times P(c;|c|,\xi)\quad\text{(Eq. 7)}$$

and implicitly $P_{a,b}=0$ whenever $a\not\sqsubseteq b$.

**Two observations:**
1. $P_{a,b}$ depends on $a,b$ **only through $|a|$, $|b|$, and the suffix $c$** — never on
   *which* symbols are already in $a$. The generator's homogeneity, surfacing.
2. This factorization *is* the clock/jump-chain split from §1a.3. Nothing new assumed.

---

# Session 1c — The likelihood (Eqs. 8–12)

## 1c.1 The tree

### Why exactly $n-1$ internal nodes

**Edge counting.** Every node but the root has one parent edge ⇒ $n+I-1$ edges. If every
internal node has exactly 2 children, counting the same edges from above gives $2I$. So
$2I = n+I-1 \Rightarrow I = n-1$.

**Coalescence counting (better intuition).** Backward in time you start with $n$ lineages and
end with 1. A **binary** merge reduces the count by exactly **1**. Going $n \to 1$ therefore
needs exactly $n-1$ merges.

⚠ **This depends entirely on the tree being rooted and fully bifurcating.** The paper states
it as if definitional; it is a modeling assumption. With polytomies, a node with $d$ children
reduces the count by $d-1$, so

$$\sum_{i\,\in\,\text{internal}} (d_i - 1) = n-1$$

Any $d_i>2$ forces $I<n-1$ (star tree: $I=1$). Every count in the complexity analysis becomes
an **upper bound** rather than an equality.

### Will the tree be binary? Four different answers

1. **True cell lineage — yes, exactly.** Mitosis gives exactly two daughters. Binary by
   biology, not assumption. Nicer than macroevolution/epidemiology where bifurcation is a
   convenient fiction.
2. **Sampled tree — yes, almost surely.** Internal nodes are divisions where two *sampled*
   sublineages diverge. One division can't yield three daughters, and two divisions at the
   *identical* instant has probability 0 in continuous time. Binarity survives subsampling
   w.p. 1.
3. **Inside BEAST — yes, by construction.** `Tree` is strictly bifurcating; operators
   (subtree slide, Wilson–Balding, narrow/wide exchange) preserve it; the birth–death prior
   is a density on binary ranked trees.
4. **In practice for data like this — NO.** Binary is identifiable *in principle* but not
   *resolvable from the data*. Mouse: query cells share a mean of **0.6 (A) / 1.2 (B)**
   private edits with their anchor; most are **genotype-identical at every recovered site**.
   Hence: *"Query cells with identical genotypes are represented as a single polytomy rather
   than being arranged into an arbitrary ladder."* 65,879 terminal polytomies, **max fan-out
   168**; LSD2 run with *"near-zero input branches collapsed to polytomies at `-l 0.01`."*

> **SciPhy assumes binary; the mouse tree explicitly is not.** Real friction point for
> applying SciPhy machinery to that dataset or benchmarking against it.

### Aside: what a polytomy is, and what "collapsing" means

**Polytomy** (= multifurcation): an internal node with **≥3 children**.

- **Hard polytomy** — a genuine simultaneous multi-way split.
- **Soft polytomy** — a binary split really happened; the data can't order it. An admission
  of ignorance, not a claim about biology.

> **In a cell lineage tree every polytomy is soft by construction**, since mitosis yields
> exactly two daughters. There is always a true binary answer; the polytomy declines to guess.

**Mechanically, collapsing = edge contraction.** Four cells with identical genotypes; a binary
tree is forced to commit:

```
        ┌── A                              ┌── A
     ┌──┤                                  ├── B
  ┌──┤  └── B      ──contract──▶           ├── C
  │  └───── C      zero-length             └── D
  └──────── D      internal edges
                                        degree-4 polytomy
  arbitrary ladder:
  all 15 rooted binary topologies on 4 tips fit equally well;
  internal branches carry ZERO edits
```

Contracting an edge deletes it and merges its endpoints, promoting the child's children to the
parent. Same information, no invented structure.

**Mouse paper does this at two stages:**
1. **Placement** — *"Query cells with identical genotypes are represented as a single polytomy
   rather than being arranged into an arbitrary ladder."*
2. **Dating** — LSD2 with `-l 0.01`: *"near-zero input branches collapsed to polytomies."*

**Scale:** 361,162 cherries vs. **65,879 polytomies (up to 168 tips)**. Since a polytomy of $m$
tips contributes $\binom{m}{2}$ sibling pairs, polytomies generate **598,053** pairs — more
than all cherries combined.

**Why it matters for SciPhy:** BEAST cannot represent a polytomy (strictly binary tree object).
SciPhy encodes the identical ignorance as a **posterior spread over many binary resolutions
with near-zero branch lengths** — more principled, since it quantifies rather than erases the
uncertainty, but exactly what makes MCMC crawl. The 15 equally-good topologies on 4 identical
cells become $10^{2860}$ near-equally-good topologies on 1,000 mostly-identical cells, with no
gradient to follow.

> Same biological fact, two encodings: **collapse it** (cheap, honest, lossy) or **integrate
> over it** (expensive, honest, complete).

### How the two frameworks handle unresolvability

| | Mouse (NJ + LSD2) | SciPhy (Bayesian) |
|---|---|---|
| Unresolved region | **Collapsed** to explicit polytomy | Kept binary; uncertainty in the **posterior** |
| Reported | Polytomous point estimate | Distribution over binary topologies, summarized by CCD0 |
| Honesty | Explicit about the unknown | Also honest, and quantitative |
| Cost | Cheap | **Enormous** — MCMC must explore a plateau of near-equiprobable topologies |

> ⚑ **This is the real scalability bottleneck.** $(2n-3)!!$ rooted binary trees on $n$ labeled
> leaves ≈ $10^{2860}$ at $n=1000$. When many cells are genotype-identical, vast regions have
> *nearly identical* posterior density and the chain has nothing to climb. SciPhy caps out
> ~1,000 cells at $10^9$ iterations. **The bottleneck is topology mixing, not likelihood
> evaluation** (which is already linear in $n$). "Make the likelihood faster" attacks the
> wrong thing.

### Node numbering

Paper says $n-1$ internal nodes but numbers them $n{+}1,\dots,2n$ — $n$ labels. Resolves as:

$$\underbrace{n}_{\text{tips }1..n}+\underbrace{(n-1)}_{\text{internal }n+1..2n-1}+\underbrace{1}_{\text{origin }2n}=2n$$

Consistent with the equations: Eq. 11 sums $a_{n+1},\dots,a_{2n-1}$ (the $n-1$ genuine internal
nodes); node $2n$ is fixed at $\varnothing$ by Eq. 10; the product $\prod_{i=1}^{2n-1}$ runs
over every node that *has* a parent edge (the origin has none).

*Hidden implementation detail:* ordering internal nodes by **increasing age** guarantees every
node's children have smaller indices. So iterating $i=n{+}1,n{+}2,\dots$ **is** a valid
post-order traversal — no recursion or sort needed for the pruning pass.

### Origin vs. root

```
   ORIGIN  (node 2n)     t = 0    experiment starts; state = ∅ by definition
     │                            NOT a branching event — a boundary condition
     │
     │  stem branch (τ_stem)      edits accumulate here
     │                            → shared by EVERY sampled cell
     │
   ROOT  (node 2n−1)     t = t_MRCA    first split among SAMPLED lineages
    ╱ ╲                                IS a branching event (a real cell division)
   ╱   ╲
  ⋯     ⋯
  │ │   │ │
 tips (1..n)            t = T     all sampled simultaneously → ultrametric
```

**Root** = MRCA of the *sampled* cells; an actual cell division; its time is a random variable
inferred jointly with everything else.
**Origin** = start of the *process*; one founding lineage (monoclonal founder / zygote) with an
unedited tape; not a division — it's where the CTMC is initialized.

**Why both are needed:**

1. **Different times.** The founder predates the first divergence *among sampled cells*.
   Sparse sampling, lineage extinction, and the waiting time to the first informative split
   all push $t_\text{MRCA}$ later than $t_\text{origin}$.
2. **The stem carries the shared edits.** The root is **not** unedited; whatever accrued on
   the stem is in every sampled cell. $P_{\varnothing,\,a_\text{root}}(\tau_\text{stem})$ is
   exactly that term. *Mouse illustration:* the ZGA burst wrote ~20 edits per blastomere
   shared by all descendants; they date A/B subtree roots at **E1.5** and *"joined [them] onto
   a shared day-0 zygote root by a 1.5-day stem."* That stem **is** the origin→root branch.
3. **The tree prior conditions on one or the other, and the densities differ.** Origin ⇒
   process began with **one** lineage at $t_\text{or}$; root ⇒ began with **two** at
   $t_\text{MRCA}$. SciPhy conditions on the origin — and then **fixes** it: Tables 3–4 list
   *"Origin or experiment duration: 25 [fixed]"* (HEK293T), *"11 [fixed]"* (gastruloid).
4. **Fixing the origin is what makes $\lambda$ identifiable in absolute units.** Rate and time enter
   the likelihood almost entirely through their product; classical phylogenetics breaks this
   with fossil calibrations or serially sampled tips. Here you break it by *knowing the
   experiment ran 25 days*. That converts the clock rate into **edits per day** and is why the
   prior reads *"between one and ten edits per tape over 25 days."*

> Structural advantage of lineage recording over epidemiology/macroevolution: **the origin is
> normally a diffuse nuisance parameter; in a designed experiment it is a known constant.**

**Ultrametricity.** All cells harvested at one time point (day 25, E13.5) ⇒ all tips
contemporaneous ⇒ **ultrametric tree**. In the birth–death prior this is $\rho$-sampling at the
present, sampling proportion fixed (0.0008 HEK293T, 0.0195 gastruloid). No serial sampling, no
tip dates to infer — another simplification the experimental design buys, inherited by any
ENGRAM extension.

### Factorization over tapes

Tapes independent given the tree (**A5**) ⇒ likelihood = product of $k$ per-tape densities.
Everything below is for one tape.

## 1c.2 Eqs. 8–9 — the state-set reduction

### What problem they solve

Eq. 11 sums over every joint assignment of states to internal nodes: $|\Omega|^{n-1}$ terms
with $|\Omega|=2{,}613{,}660$. Eqs. 8–9 shrink the per-node candidate set to $\le N+1$.

Character of the step, worth noting up front:
- **Purely combinatorial** — no $\lambda$, no $\xi$, no branch lengths. Depends only on tip data
  and topology.
- Therefore a **preprocessing pass**, once per (tape, topology).
- ⇒ **MCMC moves on $\lambda$, $\xi$, branch lengths leave all $A_i$ untouched; only topology moves
  force recomputation.** A meaningful caching boundary.

### Eq. 8 — the leaf sets

$$A_m=\big\{\varnothing,\ (s_1),\ (s_1,s_2),\ \dots,\ (s_1,\dots,s_{|v^m|})\big\}$$

**Necessity (nothing else belongs).** If $a$ with $|a|=p$ was an ancestor of $v^m$: Def. 1
says edits only *append* at the single active site; Def. 3 says they are never removed or
overwritten. So positions $1..p$ of $v^m$ still hold exactly what $a$ held, and $p{+}1..L$
were appended after. Hence $a=(s_1,\dots,s_p)$. Non-prefixes are **impossible**, not unlikely.

**Sufficiency (nothing can be dropped).** For every $p$, $P_{(s_1..s_p),v^m}(\Delta t)>0$ for
any $\Delta t>0$ (positive Poisson term × $\prod f$, all strictly positive). $|A_m|=L+1$.

⚠ **"Power set" is loose wording.** A literal power set of the edit multiset has $2^L$
elements (32 vs. 6 prefixes at $L=5$), and most members — e.g. $\{s_2,s_4\}$ — aren't valid
chain states at all. **The equation is correct and unambiguous; read the equation.**

**Concrete ($N=6$):** $v^m=(\text{AAG},\text{CAC},\text{GCC},\text{CTG})$, sites 5–6 unwritten:

$$A_m=\{\varnothing,\ (\text{AAG}),\ (\text{AAG},\text{CAC}),\ (\text{AAG},\text{CAC},\text{GCC}),\ (\text{AAG},\text{CAC},\text{GCC},\text{CTG})\}$$

The leaf's **own state is included** — its parent may have been identical, probability
$e^{-r\tau}$ of no edits on the branch.

> **⚠ Partial editing is NOT missing data.** 4 of 6 sites written means sites 5–6 are
> *observed to be unwritten* — a positive datum contributing likelihood. Categorically
> different from a tape that failed to sequence. SciPhy handles the first natively, the second
> not at all (**A6**). Easy way to misread the model.

> **The whole ballgame:** $|\Omega|=2{,}613{,}660$; each leaf collapses its ancestors to
> **≤ 6 states**. Five orders of magnitude, bought entirely with Definitions 1 and 3.

### Eq. 9 — the intersection

$$A_i = A_k \cap A_j$$

**Forward.** If $a$ is the state at $i$, the state at child $k$ is some $b\sqsupseteq a$ with
$b\in A_k$. Since $A_k$ is **prefix-closed**, $a\sqsubseteq b\in A_k \Rightarrow a\in A_k$.
Same for $j$. (Prefix-closure does real work — the argument fails for arbitrary candidate sets.)

**Reverse.** If $a\in A_k\cap A_j$, then $a$ is a consistent ancestor of everything below both
children, hence a possible state at $i$. Equality.

**The two verbal clauses:**
- *Pruning direction* — an edit in $k$ but not $j$ cannot have been in the parent;
  irreversibility would have forced $j$ to inherit it.
- *Anti-pruning direction* (**more important**) — shared edits do **not** license concluding
  the parent had them. Convergent independent writes give the same pattern.

> **Convergence is common, not a corner case.** P(two independent lineages write the same
> symbol at a site) $=\sum_i \xi_i^2 \ge 1/M$ (Cauchy–Schwarz, equality iff uniform $\xi$). Mouse
> $M=8$ ⇒ **≥12.5% per site**, and higher since $f$ is measurably non-uniform (10-fold edit-score
> spread). Homoplasy at the first shared site is routine.

**Parsimony vs. likelihood.** The mouse branch-support statistic takes the *maximum* element of
$A_i$: *"If two descendant lineages differ at a site, that site and all downstream sites are
inferred to be unedited in their common ancestor."* SciPhy keeps the whole set and lets the
likelihood weight every member. **Parsimony picks the top of the set; likelihood integrates
over it.** At a 12.5% collision rate this is not cosmetic.

```
child k:  (AAG, CAC, GCC, CTG)   A_k = {∅, (AAG), (AAG CAC), (AAG CAC GCC), (AAG CAC GCC CTG)}
child j:  (AAG, CAC, CCC)        A_j = {∅, (AAG), (AAG CAC), (AAG CAC CCC)}
          ───────────
   lcp =  (AAG, CAC)             A_i = {∅, (AAG), (AAG CAC)}        |A_i| = 3
```

Diverged at site 3 (GCC vs CCC) ⇒ parent certainly had not written site 3. Whether it wrote
0, 1, or 2 sites is genuinely undetermined — AAG and CAC could each be inherited *or* written
twice independently.

### The lcp reformulation (not in the paper)

Every $A$ is $\text{pre}(u)$ for a single string $u$, and

$$\text{pre}(u)\cap\text{pre}(w)=\text{pre}\big(\mathrm{lcp}(u,w)\big)$$

By induction, $u_i=\mathrm{lcp}(u_k,u_j)$. **The entire Eq. 8/9 computation is: compute the
longest common prefix of descendant leaves at every internal node.** One post-order pass.

**Representational payoff:** never materialize a set of tuples. Store **one integer per node**
(the lcp length) plus a pointer to any descendant leaf, since $u_i$ is a prefix of that leaf's
tape. $O(1)$ memory/node, $O(N)$ time/intersection.

**Two properties:**
1. **The restriction is EXACT, not an approximation.** States outside $A_i$ contribute *exactly
   zero* — some $P_{a,b}$ in the product is 0 by irreversibility. Not truncating a sum;
   skipping proven-vanishing terms.
2. **Monotone rootward.** lcp lengths non-increasing. $u_\text{root}$ = lcp of **all** sampled
   cells. *Mouse:* founder signatures of **23 edits (A) / 19 (B)** across 11 tapes ≈ 2 per tape
   ⇒ $|A_\text{root}|\approx 3$ per tape. That shared prefix is what let them partition A from B
   directly instead of trusting a distance method with the first split.

$\varnothing$ is in every prefix set, so Eq. 10's $A_{2n}=\{\varnothing\}$ is always consistent
with $A_\text{root}$. It is a genuine modeling claim, though — **it asserts the founder was
unedited.** True for a zygote; verify before assuming it for a founder isolated mid-experiment.

Cost: $n-1$ intersections × $O(N)$, per tape → $O(knN)$.

### ⚠ Two failure modes

**1. A single site-1 error is catastrophic and propagates to the root.** One miscalled symbol
at position 1 in leaf $x$ ⇒ $\mathrm{lcp}(x,\text{anything})=\varnothing$ ⇒ since lcp lengths
are non-increasing and $\varnothing$ is absorbing, **$u=\varnothing$ at every node on the path
from $x$ to the root.** The whole ancestral-state structure along that path collapses.

The likelihood doesn't go to zero — it goes *confidently wrong*. A cell sharing no edits with
anyone looks early-diverging, gets attached near the root, and drags topology and node dates
with it. **The worst place for an error is site 1, and it produces a spurious deep branch** —
the most damaging error type in a rooted tree.

Hence the mouse pipeline's paranoia: chimera removal, cross-barcode swap filter, ≥2 molecules
per UMI, ≥3 molecules per locus call, ≥0.9 dominance. 0.6% sequential error enters through a
**hard constraint**, not a soft weight.

**2. Missing tapes break the representation, not the mathematics.** Correct handling is
$A_m=\Omega$ with uninformative tip likelihood $L_m(a)=1$ — standard phylogenetic
marginalization; the intersection passes through ($A_k\cap\Omega=A_k$). But $\Omega$ is
prefix-closed *without* being the prefix set of any single string, so the one-integer
representation needs a wildcard extension. Nuisance, not barrier.

The real reason they punt: **dropout is non-random.** *"Ignoring such sources of loss may still
bias tree or population parameter inference by violating a common assumption of birth-death
sampling models regarding uniform sampling of the population of interest, e.g., if DNA Tapes
are simultaneously lost for groups of related cells."* Correlated loss (**A9**, heritable
silencing) breaks the **tree prior**, not the pruning. Naive marginalization would be worse
than dropping cells, because it would look correct.

### ⚑ Implications for the extensions

**Eqs. 8–9 are invariant under the ENGRAM extension.** They invoke only Definitions 1 and 3 and
never touch $\lambda$ or $\xi$. Time-varying $\xi(t)$ leaves the state sets, the lcp recursion, the
$O(1)$ representation, and the $O(knN^2)$ bound entirely alone. **Third independent
confirmation** that the signal-history extension changes exactly one function, $P_{a,b}$.

**But a probabilistic error model directly conflicts with this machinery.** If out-of-order
editing has probability $\varepsilon>0$, non-prefix states acquire positive probability, $A_m$
inflates toward $\Omega$, and the five-orders-of-magnitude reduction evaporates. **Efficiency
here rests on a *hard* combinatorial constraint; softening it destroys it.**

| Extension | Compatible with the Eq. 8/9 reduction? |
|---|---|
| Time-varying $\xi(t)$ (ENGRAM) | **Yes** — untouched |
| Time-varying $r(t)$ (non-clock recording) | **Yes** — untouched |
| Per-lineage rate multipliers (**A8**) | **Yes** — untouched |
| Missing-tape marginalization (**A6**) | Yes, with a wildcard representation |
| Sequential error $\varepsilon>0$ (**A7**) | **No** — reduction collapses |
| Correlated dropout (**A9**) | Reduction survives; the **tree prior** breaks |

⇒ The likelihood route survives everything in the top half. **SBI earns its keep specifically
on the bottom two rows** — where simulation is indifferent to exactly the constraints that make
the exact likelihood tractable.

## 1c.3½ Refresher — likelihood vs. probability

**One function, $p(D\mid\theta)$, read two ways:**

| Fix | Vary | Called | Normalizes? |
|---|---|---|---|
| $\theta$ | $D$ | **probability (density)** | Yes — sums/integrates to 1 over $D$ |
| $D$ | $\theta$ | **likelihood** $L(\theta)$ | **No** — nothing forces $\int L(\theta)d\theta=1$ |

Probability asks *"if $\theta$ were true, how often would I see each dataset?"*; likelihood asks
*"given the one dataset I have, how well does each $\theta$ account for it?"*

1. **Likelihood is not a distribution over $\theta$.** Probability statements about parameters
   require Bayes.
2. **Only ratios matter** — defined up to a multiplicative constant.
3. **Notation is routinely abused**, including here.

### Applied to SciPhy

$D$ = observed tape states at the tips (cell × tape × site matrix).
$\theta$ = $T$ (tree: topology **and** node times), $\lambda$ (per-tape clock rate), $\xi$ (insert
probabilities).

> **The tree is a parameter** — high-dimensional, discrete *and* continuous at once. This is
> why the bottleneck is topology mixing, not likelihood evaluation.

Eq. 10 is itself an instance of the ambiguity:

$$\underbrace{\text{Lik}(T,\xi\mid D)}_{\text{likelihood reading: fn of }T,\xi}=\underbrace{P(D\mid T,\lambda,\xi,A_{2n})}_{\text{probability reading: fn of }D}$$

The `|` on the left is borrowed notation — $T,\xi$ are not random variables being conditioned.
Cleaner: $L(T,\xi\,;D)$.

### Where it sits in the full model

$$p(T,\lambda,\xi,b,\delta\mid D)\ \propto\ \underbrace{P(D\mid T,\lambda,\xi)}_{\textbf{Eqs. 10–12}}\times\underbrace{p(T\mid b,\delta,\rho)}_{\text{tree prior}}\times\underbrace{p(\lambda)p(\xi)p(b)p(\delta)}_{\text{Tables 2–4}}$$

- **Editing model → the likelihood.** Says nothing about how likely a *tree shape* is.
- **Birth–death-sampling → the prior on trees.** Its parameters are biologically meaningful
  (birth = division rate, death = death rate, $\rho$ = sampling proportion), so inferring
  $b,\delta$ **is** the phylodynamic result. In ordinary phylogenetics the tree prior is a
  nuisance; here it is half the point.

**Marginalized vs. inferred:** ancestral tape states $a_{n+1},\dots,a_{2n-1}$ are **summed out**
(latent nuisance variables). Tree, $\lambda$, $\xi$ are **inferred**. This distinction becomes
load-bearing in §1c.5.

## 1c.4 Eqs. 10–12 — Felsenstein pruning

### Eq. 10 — the statement

$$\text{Lik}(T,\xi\mid D)=P(D\mid T,\lambda,\xi,A_{2n}),\qquad A_{2n}=\{\varnothing\}$$

Everything conditional on the origin being unedited. **Imposed, not derived.**

### Eq. 11 — the honest, unusable form

$$\text{Lik}=\sum_{a_{2n-1}\in A_{2n-1}}\!\!\cdots\!\!\sum_{a_{n+1}\in A_{n+1}}\ \prod_{i=1}^{2n-1}P_{a_{\pi_i},\,a_i}(\tau_i,\xi)$$

- **Sums** range over internal nodes $n{+}1..2n{-}1$ ($n-1$ of them). Tips fixed at observed
  states; node $2n$ fixed at $\varnothing$.
- **Product index $i=1..2n-1$** covers every node that *has* a parent = every branch. $2n$ nodes
  ⇒ $2n-1$ edges; only the origin lacks an incoming branch. Branches indexed by their child.
- $\pi_i$ = parent of $i$; $\tau_i$ = branch length above $i$; $P_{a_{\pi_i},a_i}$ = Eq. 7.

**Why a product?** For a fixed complete assignment,

$$P(\text{all states})=\underbrace{P(a_{2n})}_{=1,\ \text{fixed}}\prod_{i=1}^{2n-1}P(a_i\mid a_{\pi_i})$$

by the Markov property on the tree. **Each term of Eq. 11 is the probability of one complete
evolutionary history**; the sum is over all histories consistent with the data.

**Unusable:** $\prod_i|A_i|\le(N+1)^{n-1}$. At $N=5,n=1000$: $6^{999}\approx10^{777}$.

### Eq. 12 — pruning

**Key observation:** in that product, an internal node's state $a_j$ appears in **exactly three
factors** — once as a child ($P_{a_{\pi_j},a_j}$), twice as a parent ($P_{a_j,a_{c_1}}$,
$P_{a_j,a_{c_2}}$). Everything else is constant w.r.t. $a_j$. By the distributive law,
$\sum_{a_j}$ pushes inside to act on those three alone. Bottom-up, each node's sum is a small
local computation on numbers already available below it.

> **This is the sum-product algorithm.** Felsenstein pruning (1973/1981), the HMM forward
> algorithm, and variable elimination in graphical models are the same algorithm, discovered
> three times. If HMMs are familiar: **the forward algorithm generalized from a chain to a tree.**

**Partial likelihood** — a vector of length $|A_i|\le N+1$ per node:

$$L_i(a)=P\big(\text{data at all tips below } i \mid \text{node } i \text{ in state } a\big)$$

$$\textbf{base (tips):}\quad L_m(a)=\mathbf{1}[a=v^m]$$

> ⚑ This is an **emission probability** — $P(\text{observation}\mid\text{true state})$ —
> degenerate (0/1) because observation is assumed perfect. **Replace this single indicator with
> a proper $P(\text{observed}\mid\text{true})$ and you have a dropout/error model. That line is
> where A6 and A7 enter.**

$$\textbf{recursion:}\quad L_i(a)=\underbrace{\Bigg[\sum_{b\in A_k}P_{a,b}(\tau_k)L_k(b)\Bigg]}_{\text{left subtree}}\times\underbrace{\Bigg[\sum_{b\in A_j}P_{a,b}(\tau_j)L_j(b)\Bigg]}_{\text{right subtree}}$$

*Product of brackets* = conditional independence of subtrees given $i$'s state. *Sum inside each
bracket* = marginalize the child's unknown state.

$$\textbf{termination:}\quad \text{Lik}=\sum_{a\in A_\text{root}}P_{\varnothing,a}(\tau_\text{stem})\,L_\text{root}(a)$$

One post-order traversal — and per §1c.1 the node numbering **is** a valid post-order, so it's a
plain loop.

### Worked example

$N=2$, $M=2$ ($\alpha,\beta$), $f_\alpha=f_\beta=0.5$, $r=1$, all branches length 1.
Tips: $v^1=(\alpha)$, $v^2=(\alpha,\beta)$.

$A_1=\{\varnothing,(\alpha)\}$, $A_2=\{\varnothing,(\alpha),(\alpha\beta)\}$,
$A_\text{root}=A_1\cap A_2=\{\varnothing,(\alpha)\}$.

| Transition | Form | Value |
|---|---|---|
| $P_{\varnothing,\varnothing}$ | $e^{-1}$ | 0.3679 |
| $P_{\varnothing,(\alpha)}$ | $1\cdot e^{-1}\cdot f_\alpha$ | 0.1839 |
| $P_{(\alpha),(\alpha)}$ | $e^{-1}$ | 0.3679 |
| $P_{(\alpha),(\alpha\beta)}$ | $[1-e^{-1}]\cdot f_\beta$ | 0.3161 |
| $P_{\varnothing,(\alpha\beta)}$ | $[1-e^{-1}(1+1)]\cdot f_\alpha f_\beta$ | 0.0661 |

($|b|=2=N$ triggers the saturating branch of Eq. 5.)

$L_\text{root}(\varnothing)=0.1839\times0.0661=0.01215$
$L_\text{root}((\alpha))=0.3679\times0.3161=0.11627$

$$\text{Lik}=0.3679\times0.01215+0.1839\times0.11627=0.00447+0.02139=\mathbf{0.02586}$$

Brute-force Eq. 11 cross-check: $a_\text{root}=\varnothing$ gives
$0.3679\times0.1839\times0.0661=0.00447$; $a_\text{root}=(\alpha)$ gives
$0.1839\times0.3679\times0.3161=0.02139$. **Identical ✓**

Posterior weight on the root state is already visible: $0.02139/0.02586=83\%$ on $(\alpha)$ —
sensible, since both tips share $\alpha$ at site 1.

*(At $n=2$ pruning saves nothing — one internal node. The saving is
$(N+1)^{n-1}\to n(N+1)^2$, so it only bites as $n$ grows.)*

## 1c.5 Complexity and practicalities

$\le(N+1)^2$ transition probabilities per node per tape ⇒

$$O(\underbrace{knN}_{\text{Eqs. 8–9}}+\underbrace{knN^2}_{\text{pruning}})=O(knN^2)$$

**Pruning converts exponential in $n$ into linear in $n$.** That is the entire content of Eq. 12.

*Structural caveat:* this works because the phylogeny is a **tree**. On a network with
reticulation, variable elimination gains a treewidth-dependent cost. Cell lineages are genuine
trees (no recombination, no cell fusion), so unlike viral/bacterial phylogenetics this is free
here.

**Two practicalities the paper skips:**

- **Underflow.** $L_i(a)$ is a product of many small probabilities; at $n=1000$ it underflows
  double precision well before the root. Needs per-node scaling factors or log-space arithmetic
  — inherited from BEAST 2's `GenericTreeLikelihood`.
- **Caching.** *"the likelihoods for subtrees are saved at each internal node."* Combined with
  §1c.2 ($A_i$ is topology-only), the caching boundary is clean: **moves on $\lambda$, $\xi$, branch
  lengths reuse $A_i$; topology moves invalidate both $A_i$ and $L_i$ above the change.**
  3.5× on a laptop, 8× overall with tape-level parallelism.

## 1c.5½ ⚑ What pruning does NOT give you — and why it matters for ENGRAM

Pruning returns $P(D\mid\theta)$ with ancestral states **marginalized out**. It does not tell you
what those states *were*. Recovering them needs a second root-to-tip pass — the backward half of
forward–backward, or stochastic mapping.

**"Inference of signalling history" is an ancestral-state problem**, and which kind determines
how much machinery you must build:

| | Global signal trajectory | Lineage-specific signal |
|---|---|---|
| Model | one shared $\xi(t)$, a few knots | each branch has its own signal exposure |
| Latent dimension | $O(1)$ parameters | $O(n)$ latent variables |
| Pruning suffices? | **Yes** — $\xi(t)$ is just a parameter; Eqs. 8–12 unchanged | **No** — needs per-branch latents + reconstruction pass |
| Biological question | *"when did the embryo experience Wnt?"* | *"which lineages experienced Wnt?"* |

The first drops straight in via the $H_m$ recursion (§1c.7). The second is what you probably want
biologically, and is substantially harder.

> **Structural analogue already solved in this literature: branch-specific $\xi$ is to SciPhy
> what a relaxed clock is to standard phylogenetics** — branch-specific rates drawn from a shared
> distribution, sampled by MCMC alongside the tree. SciPhy already cites the uncorrelated relaxed
> clock (Drummond et al. 2006, ref. 23) and **random local clocks** (Drummond & Suchard, ref. 24).
> Borrow rather than invent — the random-local-clock formulation (signal switches on at a node and
> persists through a clade) maps unusually well onto how developmental signalling behaves.

## 1c.6 ⚠ What this costs — three liabilities

1. **The intersection is brittle.** $A_i$ is a **hard** constraint from exact sequence
   identity. One miscalled symbol at site 1 in one cell forces $\text{lcp}=\varnothing$ for
   every node above it, annihilating all ancestral information in that clade. Distance methods
   degrade gracefully; this does not. Sequential error (**A7**) is ~0.6% for TAPE-1 but enters
   **multiplicatively across nodes**. This is why the mouse de-noising is so elaborate.
2. **Missing data handled by deletion, not modeling.** Validation *"generate[s] input
   alignments by constructing the largest complete set of tapes without missing data that
   includes at least a third of all cells."* Subset to a complete submatrix, discard the rest.
   With ~50% of the mouse matrix missing this is **the binding constraint** on applying SciPhy
   there. Row **A6**; acknowledged: *"Follow-up work should integrate a dropout model."*
3. **Root placement is load-bearing.** No reversibility ⇒ no pulley principle ⇒
   $A_{2n}=\{\varnothing\}$ is what makes the likelihood well-defined, not a convenience.

## 1c.7 ⚑ ENGRAM: the extension appears to stay analytically tractable

**Felsenstein pruning does not require time-homogeneity** — only the Markov property and
conditional independence of subtrees given the node state. So with time-varying $f$, the
*entire algorithm above survives unchanged*: state sets, intersection, recursion, $O(knN^2)$.
**Only $P_{a,b}$ changes**, from a function of $\Delta t$ to a function of $(t,t+\Delta t)$.
The tree is time-calibrated, so every node already carries an absolute date.

Write the joint density over event times and symbols directly ($j=|c|$, $T=t+\Delta t$):

$$P_{a,b}(t,T)=\int_{t<u_1<\cdots<u_j<T} w(u_j)\; r^j\prod_{m=1}^{j}f_{c_m}(u_m)\;du_1\cdots du_j$$

$$w(u_j)=\begin{cases}e^{-r(T-t)} & \text{non-saturating } (|b|<N)\\ e^{-r(u_j-t)} & \text{saturating } (|b|=N)\end{cases}$$

The saturating weight drops $e^{-r(T-u_j)}$ because once the tape is full, further Cas9
activity is irrelevant.

**Sanity check — constant $f$:**
- *Non-saturating:* simplex volume $=(\Delta t)^j/j!$ ⇒ $\frac{(r\Delta t)^j}{j!}e^{-r\Delta t}\prod_m f_{c_m}$ = **Eq. 3 × Eq. 6** ✓
- *Saturating:* integral $=P(T_j\le\Delta t)=1-\sum_{m<j}\text{Pois}(m;r\Delta t)$ ⇒ **Eq. 4 × Eq. 6** ✓

**Computes by nested 1-D quadratures:**

$$H_0(u)=1,\qquad H_m(u)=\int_t^u f_{c_m}(s)\,H_{m-1}(s)\,ds$$

$$P_{a,b}=\begin{cases} r^j e^{-r\Delta t}\,H_j(T) & \text{non-saturating}\\[1ex] r^j\displaystyle\int_t^T f_{c_j}(u)\,e^{-r(u-t)}\,H_{j-1}(u)\,du & \text{saturating}\end{cases}$$

At most $N=6$ nested 1-D integrals, each cheap; tabulable once per $(t,T)$ grid rather than
per branch.

> **Cost of the ENGRAM extension: $O(knN^2\cdot Q)$ — still linear in the number of cells.**
> The scalability argument for abandoning likelihood-based inference does **not** obviously
> apply to time-varying $f$.

**⇒ Sharpens the SBI case.** Reserve SBI for what genuinely resists a written-down
likelihood — correlated dropout (**A9**), per-lineage rate multipliers from PE silencing
(**A8**), cell-state-dependent rates (**A2**), within-cell frailty coupling tapes (**A5**).
Those are where the likelihood does not factorize at all. The signal-history part looks like
it stays in reach.

*To verify:* (i) numerical check of the recursion against simulation; (ii) identifiability —
can $\xi(t)$ actually be recovered, given only $N=6$ ordered positions per tape? (iii) does
$\lambda$ also need to vary, and does the factorization survive if it does?

---

## Open empirical question: is there a *cis*-preference of a pegRNA for its own tape?

**Question.** Since pegRNA and TAPE are co-integrated on one construct, does a pegRNA
preferentially edit the tape it sits next to, by proximity?

**Status: not reported in either paper.** Closest panel is Typewriter **ED Fig. 6c**
("Read counts of InsertBCs observed in TAPE-1 arrays") — a rank-abundance plot of 19
InsertBCs *pooled across all tapes*, i.e. a **marginal**, not the TargetBC × InsertBC
contingency table. No such analysis in main text, extended data, or methods of either
paper. *(Not checked: the ENGRAM paper, mouse supplementary tables.)*

**Testability differs by dataset:**

- **Typewriter lineage data — not testable.** They identify 19 TargetBCs and 19
  InsertBCs but **never link which InsertBC is encoded on which integration** (would
  require sequencing the intact provirus). The diagonal is undefined.
- **Mouse data — testable.** *"we performed amplicon sequencing of the full
  `epegRNA::TAPE-BC::circTAPE` integrations, which recovered **10 of the 11** TAPE
  integrations and showed them to collectively encode all 8 insertions present at ≥0.5%
  at each of the six sites."* Pairing known for 10/11. Data public: GEO **GSE341627**,
  `github.com/seidels/dtt-mouse-analysis`.
- **⭐ Park cancer-metastasis data — testable *only* by recovering the pairing first, and there is a
  route.** 166 integrations, cassette `PB-U6-pegRNA-NNNNGGA-EF1a-mRFP-TAPE-TargetBC`. `TargetBC` is
  a 10-nt tape label and `NNNN` a 4-nt symbol; **nothing in the delivered tables links them**, and we
  have no sequencing of intact integrations. So the diagonal is undefined here as in Typewriter —
  *unless* it is recovered indirectly. **The route: silencing.** Because the two are co-integrated,
  the cells that lost tape $z$ should be depleted of symbol $s(z)$ at *other* tapes; asking **which**
  symbol is depleted names $s(z)$ without any sequencing. The map becomes the output and its internal
  structure becomes the test — see below.

### Prior: expect essentially zero, on four grounds

1. **Timescale separation.** Cas9 RNP nucleoplasmic $D \sim 0.1$–$3\ \mu\text{m}^2\,
   \text{s}^{-1}$; nuclear radius ~5 µm ⇒ mixing time $t \sim L^2/6D$ = seconds to tens
   of seconds. Editing runs at ~0.8 edits/tape/day (mouse peak) or ~0.12 (Typewriter).
   **4–6 orders of magnitude** of separation ⇒ complete mixing.
2. **Low per-encounter efficiency.** Cas9 target search involves extensive futile PAM
   interrogation; prime editing additionally needs PBS annealing + RT extension + flap
   resolution (hence single-digit % per-site efficiency). A productive RNP has sampled
   the genome enormously many times; positional bias is washed out.
3. **Steady state, not pulse.** Constitutive U6 expression ⇒ stationary, near-uniform
   nuclear pegRNA distribution. Cis-bias would need consumption to outrun diffusion —
   the opposite of the actual regime.
4. **Decisive: the pegRNA is inert until it loads a PE, and PE is expressed from a
   *different* locus** (separate piggyBac integration; ~7 copies in mouse embryo #3).
   The pegRNA **must** diffuse away from its birthplace to meet a prime editor. By the
   time the RNP is competent to target, it has no memory of where its guide was made.
   **Locality is destroyed before targeting begins.**

*Contrast:* RNAs that genuinely act in *cis* (canonically **Xist**) require dedicated
retention machinery (A-repeat, SPEN/SHARP) precisely to resist diffusive
homogenization. Pol III sgRNAs have none. 1D sliding is short-range (tens–hundreds of
bp) while the pegRNA cassette sits kilobases from the TAPE across vector backbone.

### The shared-cause confound — and why it does *not* break the test

Integration $i$'s chromatin openness $\theta_i$ raises pegRNA$_i$ abundance (lifting
$\xi_i$ **globally**, on every tape) *and* raises tape $i$'s accessibility (lifting
$r_i$). Since the cassette and TAPE are adjacent on one construct, this coupling should
be strong. **But** under multiplicative independence,

$$\mathbb{E}[\text{edits of symbol } i \text{ on tape } j] \;\propto\; \xi_i \times \lambda_j$$

so $\mathbb{E}[\text{symbol } i \text{ on tape } i] \propto \xi_i \lambda_i$ is elevated
*exactly as independence predicts*. The shared cause inflates the **marginals**, not the
interaction. A test for **diagonal enrichment conditional on both marginals**
(quasi-independence / log-linear model with a diagonal indicator; row sums = per-tape
edit totals, column sums = per-symbol totals) absorbs it. Same for copy number. **The
test is clean.**

Two things that *do* bite:

- **Phylogenetic non-independence.** An edit inherited by a 50,000-cell clade is **one**
  event, not 50,000. A naive cell-level table is catastrophically anticonservative.
  Count each edit once at the branch where it first appears — the same reconstruction
  the mouse paper already implements for its edit-count branch-support statistic.
- **Symbol degeneracy.** 10 integrations encode 8 distinct symbols ⇒ "the diagonal" is
  the set of (tape, symbol) pairs where that tape's construct encodes that symbol.

Power: ~55 edits/cell × 1.34M cells; even collapsed to independent events on ~10⁶
internal branches, a few-percent effect should be detectable.

### ⭐ Recovering the tape→symbol map from silencing (Park route, specified 2026-09-03)

Turns the missing annotation into a measurement, and answers row **A9**'s untested limb at the same
time. Verified 2026-09-03 on the Park tables:

- **All 166 `TargetBC`s are identical across all five arms** (Pre-TX, Mouse 1–3, Subclone) — one
  engineered line, one set of integrations. A recovered map therefore has **five independent
  replicates**, and tape $z$ must name the same symbol in each. Chance agreement among ~100 symbols
  is 1%; five-way concordance is essentially unfakeable. **This is the test, not the per-event p.**
- **166 draws from $4^4=256$ predicts $256\bigl(1-(1-1/256)^{166}\bigr)=122$ distinct symbols**;
  observed are 100–106 design-conforming symbols carrying essentially all edits (103 Pre-TX, 100
  Mouse 1, 106 Subclone). So the recovered map should be near-injective *at a predicted collision
  rate* — and collisions are a prediction, not a nuisance: a symbol carried by two integrations
  should show a **partial** drop when one is silenced, and should carry $\approx2\times$ the base $\xi$.
- **$\mathrm{corr}(\beta_z,\xi_{s(z)})>0$** — tape recovery rate and symbol frequency are two
  readouts of one locus's expression. ⚠ $\xi$ was checked for copy-number quantisation and is
  **smooth over a 570× range** (0.00008–0.0456), so per-integration expression varies enormously.
  That kills quantisation as a shortcut but gives the correlation a wide dynamic range to live in.

⚠ **Power comes first, and it is the same discipline this section already demands under
*phylogenetic non-independence*.** The tape is append-only: symbols written before a silencing stay
in place, so only insertions laid down *after* it can be depleted, and Park's tapes are ~4.5–5 of 6
saturated — exactly the regime where most content is ancestral. Measure the fraction of (tape, site)
slots **polymorphic within a clone**, and within a called clade, before anything else. That is
literally "count each edit once at the branch where it first appears", and it is the power
calculation for the whole idea.

Screen the **clone-wide** layer before the sub-clone one: Pre-TX alone has 4,763 clone-wide losses
over 1,188 clones (~30 losing clones per tape), and a clone-wide loss predates the clone founder, so
a larger share of that clone's editing postdates it. A global alternative to 166 separate tests:
build $D[z,s]$ = depletion of $s$ in cells lacking $z$ and solve it as an **assignment problem**,
scored against permuted $D$ — one statistic, all 166 assignments at once.

### Why it matters for the modeling

| Outcome | Consequence |
|---|---|
| **No cis-preference** (predicted) | Clean empirical license for SciPhy's shared-$f$-across-tapes assumption — currently asserted, never tested |
| **Cis-preference exists** | $\xi$ becomes tape-indexed $\xi_i^{(z)}$ (parameter count × #tapes) and introduces **structured** diagonal enrichment any simulator must reproduce. Better to know now than to meet it as unexplained residual structure in posterior predictive checks |

*Action:* ask Sophie Seidel (author on both papers) whether this has been looked at
before spending time on it.

---

## Open methodological question: transferring SBI calibration across experiments

**The worry (correct).** SBI is markedly less robust to model misspecification than
likelihood-based inference: a density estimator trained on simulations can be
*confidently* wrong on data off the simulated support. If chromatin context differs
between the calibration dataset and a new experiment, calibrated nuisance parameters
will not transfer.

**The reframe.** Reject "calibrate on X, transfer to Y." Chromatin context is **fixed
within an experiment** — integrations happen once, in the zygote or founder cell, and
are clonally inherited by every assayed cell. So the per-tape rate is *not* a universal
biological constant to be calibrated once; it is an **experiment-specific nuisance
parameter inferred from the data at hand.** SciPhy already gets this right by inferring
$r_z$ per tape. Preserve it.

What transfers is **structure + hyperpriors**, not point estimates:

1. **Amortize over the nuisance.** Train the posterior estimator on simulations with
   $r_z$, dropout, and $f$ drawn from broad priors spanning plausible chromatin effects.
   Then you have marginalized over contexts rather than calibrated to one. The failure
   mode bites only if the real experiment falls outside the prior's support — a
   *checkable* condition, not an invisible one.
2. **Go hierarchical.** Estimate the *distribution* of per-tape rates across many
   experiments (e.g. lognormal with fitted spread) and use it as a hyperprior. That
   object genuinely transfers; individual $r_z$ values do not.
3. **Keep the validation machinery.** SciPhy already runs simulation-based calibration —
   "well-calibrated simulations," coverage of the 95% HPD, citing Dawid (1982) and
   Mendes et al. (2024). These checks port to SBI unchanged. Add prior-predictive checks
   against held-out real data to test support coverage.

**The honest tradeoff.** SBI buys model richness (dropout, frailty, cell-type-dependent
rates, non-clock recording — all trivial to simulate, all intractable to write down) at
the cost of transferability. So spend that richness on making the nuisance structure
**explicit and inferrable**, not on hard-coding calibrated constants. Hard-coding
chromatin effects yields a machine that works on exactly one dataset.

---

---

# Session 2a — Inference at the theoretical level

## 2a.1 MCMC refresher

**The problem:** $p(\theta\mid D)=p(D\mid\theta)p(\theta)/p(D)$ with
$p(D)=\int p(D\mid\theta)p(\theta)d\theta$ — an integral over every topology × every node-time
assignment × every $\lambda,\xi,b,\delta$. Hopeless.

**The escape:** never compute $p(D)$. Build a Markov chain whose stationary distribution *is*
the posterior; evaluate only ratios, in which $p(D)$ cancels.

### Metropolis–Hastings

From current $\theta$: propose $\theta'\sim q(\theta'\mid\theta)$, accept w.p.

$$\alpha=\min\left(1,\ \underbrace{\frac{p(D\mid\theta')}{p(D\mid\theta)}}_{\text{likelihood ratio}}\cdot\underbrace{\frac{p(\theta')}{p(\theta)}}_{\text{prior ratio}}\cdot\underbrace{\frac{q(\theta\mid\theta')}{q(\theta'\mid\theta)}}_{\text{Hastings ratio}}\right)$$

otherwise **stay put** (and record the current state again).

The **Hastings ratio** corrects proposal asymmetry; =1 for symmetric proposals. ⚠ Where most
implementation bugs live — a subtly wrong Jacobian gives a chain that converges *confidently to
the wrong distribution*.

**Why it works:** detailed balance $\pi(\theta)P(\theta\to\theta')=\pi(\theta')P(\theta'\to\theta)$
+ irreducibility + aperiodicity ⇒ convergence to $\pi$ from any start.

### Diagnostics, and what SciPhy's numbers tell you

| Concept | What it is | SciPhy |
|---|---|---|
| **Burn-in** | discard pre-stationary prefix | first **10%** |
| **ESS** | how many *independent* draws the correlated chain is worth | threshold **200**, every parameter |
| **$\hat R$** | Gelman–Rubin: do independent chains agree? ≈1 | **3 chains**, LogCombiner |
| **Chain length** | | **$10^9$ iterations** |

> ⚑ Typical BEAST analyses run $10^7$–$10^8$. **Ten to a hundred times that, for ~1,000 cells, is
> a direct measurement of how badly this posterior mixes.** They even *extrapolate* runtime to
> convergence from achieved ESS — what you do when reaching ESS 200 is impractical.

## 2a.2 What "a distribution over trees" means

### A tree is a pair

$$T=(\underbrace{\tau}_{\text{topology}},\ \underbrace{\mathbf t}_{\text{node times}})$$

- **Topology** — discrete, from a finite set of size $(2n-3)!!$.
- **Node times** — continuous, $\mathbb R^{n-1}_+$, constrained so every parent is older than its
  children.

⇒ The parameter space is **a finite stack of continuous spaces**. A book where each *page* is one
topology and the page's surface is the space of compatible node-time assignments.

```
   page 1: ((A,B),C)     page 2: ((A,C),B)     page 3: ((B,C),A)
   ┌───────────────┐     ┌───────────────┐     ┌───────────────┐
   │   ·  ·   ·    │     │        ·      │     │   ·           │
   │ ·   ···  ·    │     │    ·  ·       │     │        ·      │
   │  ·  ·· ·      │     │      ·        │     │   ·           │
   └───────────────┘     └───────────────┘     └───────────────┘
   each dot = one (topology, node-times) state visited by the chain

   WITHIN a page  = change node times   (continuous move)
   BETWEEN pages  = change topology     (discrete jump)
```

Page counts: $n=4\to15$; $n=10\to34{,}459{,}425$; $n=1000\to\sim10^{2860}$.

### Operationally, it's a bag of trees

You never write the distribution down. MCMC hands you a **sample**; you answer questions by
**counting**. With $n=3$ and 1,000 samples:

| Topology | Count | Posterior probability |
|---|---|---|
| `((A,B),C)` | 700 | **0.70** |
| `((A,C),B)` | 200 | 0.20 |
| `((B,C),A)` | 100 | 0.10 |

"Posterior probability that A and B are sisters = 0.70" is literally the fraction of sampled
trees containing that clade — the Bayesian counterpart of a bootstrap value. **Exactly the
quantity the mouse paper could not compute** (*"resampling-based bootstrap support is
computationally infeasible at this scale"*), hence their edit-count support statistic.

Within those 700, the A–B ancestor's age varies sample to sample; that spread **is** the posterior
for that node's date. Every marginal is a histogram over the bag.

**Summary trees.** MCC (maximum clade credibility) picks the best *sampled* tree — but when tree
space dwarfs the sample, no sampled tree may be good. SciPhy uses the **conditional clade
distribution, CCD0 parameterization** (Berling et al., ref. 19), which builds a distribution from
conditional clade frequencies and can therefore score and select trees that **never appeared in
the sample**. Right tool when the sample is sparse relative to the space.

### ⚠ What the tree prior actually contributes

**Under a constant-rate birth–death-sampling process, all labeled topologies are equally
probable** — the process is exchangeable in the tips. So the tree prior is essentially
**uninformative about topology**.

It is highly informative about **timing** — the joint distribution of node ages given
$b,\delta,\rho$ and the origin. Three jobs, none of them "prefer certain shapes":

1. **Regularizes node times** toward what a branching process would produce.
2. **Makes $b,\delta$ inferrable** — the phylodynamic payoff; the prior is a *scientific model*,
   not a nuisance.
3. **Makes the posterior proper.**

> **Instructive contrast.** The mouse paper hit the same disease (implausibly early node dates) and
> treated it with a hard external constraint — *"a literature-derived embryo cell-count ceiling"*
> halved per blastomere, imposed as an order-statistic ladder. SciPhy gets equivalent
> regularization **endogenously** from the birth–death prior, with population parameters inferred
> rather than looked up. Same disease; the difference in treatment is a fair summary of what the
> Bayesian machinery buys.

## 2a.3 Branch lengths

**They are a co-equal component of the tree parameter, not an aspect of the topology.** The same
topology supports infinitely many time assignments; the tree is the pair, both halves inferred.
And the $\Delta t$ of Eqs. 3–7 **is** the $\tau_i$ of Eqs. 11–12 — same object.

| Component | Role in the likelihood |
|---|---|
| **Topology** | parent–child relations → structure of the pruning recursion, which leaves feed each $A_i$ |
| **Branch lengths** | enter *numerically* via $P_{a,b}(\tau_i)$, always as the product $r\tau_i$ |

### Parameterization is node HEIGHTS, not lengths

BEAST stores node **heights** (ages); $\tau_i=\text{height}(\pi_i)-\text{height}(i)$ is derived.

*Why:* the tree is **ultrametric** (all cells harvested at one instant). With heights that's
automatic — fix tips at 0, constrain parent older than child. With branch lengths as free
parameters you'd have to enforce that **every** root-to-tip path sums to the same total, a coupled
constraint almost no proposal would satisfy.

### Rate–time confounding, and what breaks it

The likelihood sees $\tau_i$ **only** through $r\tau_i$. Scale every branch by $c$, divide $\lambda$ by
$c$ ⇒ identical likelihood. Three things break it, and **your extension inherits all three**:

1. **The origin is fixed** at the known experiment duration (25 days; 11 days) — not inferred, not
   given a prior; *fixed*.
2. **The tree is ultrametric** ⇒ total origin-to-tip time is that same fixed number for every cell.
3. Together ⇒ **you cannot rescale**; tree height is pinned at both ends.

Hence $\lambda$ is identified in genuine edits/tape/day, and the prior reads *"between one and ten edits
per tape over 25 days."* Classical phylogenetics needs fossil calibrations or serially sampled tips
for this; a designed experiment hands it over.

*MCMC consequence:* $\lambda$ and node heights are strongly **correlated** in the posterior (only the
product is locally constrained). Remedy is an **up-down operator** scaling $\lambda$ down while scaling
heights up — moving *along* the ridge instead of across it. Without one, mixing degrades badly.

## 2a.4 What the chain moves, and why it struggles

| Kind | Operator | Effect |
|---|---|---|
| **Between pages** | Narrow exchange (NNI) | swap adjacent subtrees — local, high acceptance |
| | Wide exchange | swap random subtrees — big jump, low acceptance |
| | Subtree slide | detach/reattach nearby, adjusting heights |
| | Wilson–Balding | detach/reattach anywhere — largest move |
| **Within a page** | Uniform node height | move one node between child-max and parent height |
| | Scale / root-height scale | rescale subtree or whole tree |
| **Parameters** | Scale | $r,b,\delta$ |
| | Delta-exchange / Dirichlet | $\xi$ — must stay on the simplex |
| **Joint** | Up-down | $\lambda$ vs. heights, along the confounding ridge |

Matches the paper: *"tree operators modify the tree to explore all possible topologies that could
have produced the data. As some of these changes are local, the likelihood for subtrees that are
not modified remains unchanged. We make use of that property by implementing caching."*

**Why mixing is hard here — four compounding reasons:**

1. **The posterior is genuinely flat over huge regions.** Genotype-identical cells ⇒ thousands of
   topologies with *literally equal* likelihood. Not hill-climbing — **diffusing on a plateau**.
   Diffusion time scales quadratically in distance; the plateau is enormous.
2. **Local moves, distant targets.** NNI changes one bipartition; reaching a very different topology
   needs many consecutive accepted moves, and any intervening dip stalls you.
3. **Rate–time correlation** — a diagonal ridge that axis-aligned proposals cross rather than follow.
4. **Dimension grows with $n$** — $n-1$ heights plus topology; each sweep perturbs a vanishing
   fraction.

> ⚑⚑ **The $O(knN^2)$ likelihood is NOT the bottleneck; the random walk over tree space is.**
> Faster pruning buys more steps of a chain that needs exponentially many. Leverage is in items
> 1–3: better proposals, or a formulation that doesn't visit topologies one at a time.
>
> **This reframes the SBI question.** "Amortize the editing-model likelihood" attacks nothing.
> "Amortize over tree space" — learn a map from data directly to a posterior over trees, or to a
> distribution you can sample *independently* rather than by random walk — attacks the actual
> problem. Very different research programs; the second is far more ambitious.

---

# Comparison: three tree-building approaches on DNA Typewriter data

Third paper added: **Park, Chang et al. 2026**, *"Time-resolved lineage recording reveals a
pre-existing, heritable cell state underlying metastatic potential"* (bioRxiv
2026.08.10.744013) — NCI-H1299 lung cancer, orthotopic xenograft, 3 mice, 105,260 cells.

| | **Mouse embryo** (Yang/Seidel) | **Metastasis** (Park/Choi) | **SciPhy** |
|---|---|---|---|
| Tips | 1.34M | per-clone trees, all clones; **⚠ the "75 clones × ~74 cells" is the *migration* subset, see §D.4c**; subclone colonies 313–10,506 (8 of them) | ≲1,000 |
| Recorder | 11 tapes × 6 = 66 sites | **166 tapes × 6 = 996 sites** | 13×5 = 65 (HEK293T) |
| Tree search | NJ on typewriter distance + nearest-anchor placement | NJ start → **NNI hill climb** + guided SPR | **MCMC over topology + times** |
| Criterion | distance | **sequential (prefix) parsimony** (explicit Camin–Sokal generalization) + $\lambda\cdot$Fitch(organ) | **posterior under the mechanistic CTMC** |
| Ancestral states | most-parsimonious | *"each internal node is labeled by the longest common prefix of its non-missing descendants"* | **integrated over $A_i$** |
| Clock | strict, LSD2 | **saturating** $E(t)=A(1-e^{-t/\tau})$, calibrated externally, held fixed | strict |
| Date regularization | **external cell-count ceiling** | **external in-vitro calibration** | **birth–death prior, inferred** |
| Uncertainty | edit-count branch support (bootstrap *"computationally infeasible at this scale"*) | tape bootstrap, Kishino–Hasegawa test, $\lambda$-frontier, model-free distance-ratio | **full posterior** |
| Population params | none | per-clone $\lambda$ by OLS on in vitro frequencies | **$b,\delta$ from tree shape** |

> ⚑ **Park et al.'s ancestral reconstruction is literally SciPhy's $u_i=\mathrm{lcp}$.** They
> independently derived the same combinatorial object (§1c.2) and then took its **maximum
> element** as a point estimate rather than integrating over the set. The parsimony/likelihood
> distinction, now confirmed in two independent papers.

## What SciPhy buys — read off what the others had to bolt on

1. **Both import their clock from outside the data.** Mouse: literature-derived cell-count
   ceiling as an order-statistic ladder. Park: $A,\tau$ calibrated from *separate* in vitro time
   courses, held fixed — and the headline result (liver seeding at day 21 / day 34) rests
   entirely on it. Bayesian infers the clock from the same data and propagates uncertainty into
   the dissemination date.
2. **Both build bespoke per-analysis uncertainty machinery.** Park runs four separate devices
   (tape bootstrap, KH test, $\lambda$-ladder in three passes, distance-ratio cross-check). A
   posterior answers all uniformly.
3. **Neither handles homoplasy properly.** Park argues prefix parsimony is *"insensitive to
   homoplasy at the later sites"* — correct, since spurious lcp extension to depth $k$ needs
   matches at sites $1..k$, decaying like $(\sum \xi_i^2)^k$. **But site-1 homoplasy is untouched
   by that argument, and site-1 errors corrupt deep structure** (§1c.2 failure mode 1).
4. **The signalling extension has no parsimony analogue.** Inferring $\xi(t)$ is a latent-variable
   problem; there is no parsimony criterion for it.

## The scale question — sharpened

**The target "scale Bayesian inference to 1.3M cells" is wrong, for three reasons.**

**1. The plateau does not yield to compute.** 0.6 private edits/cell ⇒ the posterior genuinely
*is* flat over enormous regions. Scaling MCMC there spends vast compute characterizing a
distribution whose honest content is "I don't know." An **information** problem, not a compute
problem.

**2. ⚑ The complementary lever is recording capacity — and Park et al. just demonstrated it.**
996 sites vs. 66. ~254 edits/cell by day 7, several hundred by harvest, ~150,000 unique
insertion patterns, ~15 bits entropy, *"recording diversity grew rather than plateaued."* With
NNNNGGA, $M\approx256$ ⇒ $\sum \xi_i^2\sim0.4\%$ — **near homoplasy-free**.  ⚠ **Wrong — measured $q=0.0170$, $1/q\approx58$; see the correction in §D.4b.**

> **Better recorders don't just give better trees — they make Bayesian inference tractable by
> removing the flatness.** Sharp posterior ⇒ MCMC has a gradient to climb instead of a plateau to
> diffuse across. Note large $M$ is **free** in SciPhy: $|\Omega|$ never enters the computation,
> only $|A_i|\le N+1$.

**3. Subsampling is statistically principled and underused.** The birth–death-sampling prior
models $\rho$-sampling explicitly; SciPhy fixes $\rho=0.0008$ for HEK293T — i.e. it *already*
correctly accounts for analysing 1,000 of 1.2M cells.

| Question | Cells needed |
|---|---|
| Population dynamics ($b,\delta$, growth phases) | correct **random subsample** — $\rho$ handles it |
| **Global signal trajectory $\xi(t)$** | same — **the tree is a nuisance parameter** |
| Editing-model parameters ($\lambda,\xi$, dropout) | same |
| *Which* lineage founded this metastasis | **that specific cell** — no subsampling |
| Fine-grained coupling between rare cell types | the rare cells, at minimum |

⇒ **For the ENGRAM goal, most value sits in the top three rows, where the scale problem
substantially dissolves.**

## Where SBI actually helps — three distinct programs

**Program A — marginalize the tree, infer the parameters. Achievable, high value.**
Simulate birth–death tree → editing → dropout → cell×tape×site matrix. *Learn* summaries via a
permutation-invariant embedding over cells. Train NPE for
$(b,\delta,r,\xi,\xi(t)\text{-knots})$. The tree is never inferred — marginalized by
simulation. **Handles exactly the A-table rows where the exact likelihood fails: A9, A8, A2,
A7.** Well-posed; startable now.

**Program B — amortize over tree space itself. Hard research program.**
Relevant prior art: variational Bayesian phylogenetic inference with **subsplit Bayesian
networks** (Zhang & Matsen). ⚑ **SBNs and the conditional clade distributions SciPhy already uses
for CCD0 are the same family of object** — both factorize a topology distribution via conditional
clade probabilities. SciPhy uses it post hoc for summarization; VBPI uses it as the variational
family. Shorter bridge than it looks.

**Program C — ML tree search under the SciPhy likelihood. The missing rung; nobody has taken it.**
The mouse authors' own wish was *"an eventual transition to **maximum likelihood** methods that
integrate our prior understanding of the molecular biology of sequential genome editing"* — ML,
not Bayesian. ML tree search scales to $10^5$–$10^6$ tips routinely.

> **Park et al. have already built 90% of the machinery** — NJ start, NNI hill climb, guided SPR,
> penalized objective, bootstrap for comparing adjacent solutions. **Swapping
> `sequential_parsimony(T)` for `−log Lik(T)` from the pruning recursion is close to a drop-in.**
> The likelihood is $O(knN^2)$ — cheap. You get the mechanistic model, correct homoplasy
> treatment, jointly estimated $\lambda$, at ~100× the scale.
>
> The field currently jumps from parsimony straight to full Bayesian MCMC, skipping the rung that
> would work today.

## Recommended sequence

> ⚠⚠ **SUPERSEDED 2026-10-12 (session 25) — item 1 below is no longer the recommendation.** It predates
> the missingness work: SciPhy has no missing-data model and would analyse Park only after filtering to a
> complete tape × cell submatrix — a non-random, well-captured subset — and, because Park codes blank tapes
> as missing, the filter keeps only edited tapes, biasing the clock upward (§S5.3, §H.9.1). Disagreement
> with Park's dates would then not separate model from filtering. SciPhy's role now: (i) the external
> base-model check of our engine — **done, V6, agreement 1.4e-15** (`analyses/2026-10_likelihood-engine`
> README Session 25); (ii) a baseline on the simulator against known truth, later. Items 2–3 stand.

1. **Immediate — run SciPhy as-is on Park et al.'s per-clone trees.** ⚠ *not* 74×75 — see §D.4c;
   $k=166$, $N=6$, $M\approx256$, near-zero homoplasy, tapes far from saturating. Squarely in
   range, embarrassingly parallel across clones. Replaces *"day 21/34 with a bootstrap CI
   conditional on a fixed external clock"* with genuine posterior dissemination dates + jointly
   inferred editing rates. Cleanest possible test of whether the Bayesian treatment changes
   conclusions — or doesn't, which is itself worth knowing.
2. **Then — Program C** (ML tree search under the SciPhy likelihood): the scalability answer for
   topology.
3. **In parallel — Program A** for the ENGRAM extension, where the tree is a nuisance and the
   misspecification terms are the whole difficulty.

> **Framing to resist:** "Bayesian inference is more precise, so scale it to everything."
> **Sharper:** Bayesian inference is worth its cost **specifically where uncertainty propagates
> into the scientific claim** — dating, migration counts, signal trajectories, population
> parameters — and those questions mostly *don't* need 1.3M cells. Where you need every cell,
> you're usually asking a question a point estimate answers adequately.

---

# Design notes: MAP tree search, and the tape-independence question

## D.1 MAP vs. ML — definitions

$$\hat\theta_{\text{ML}}=\arg\max_\theta p(D\mid\theta)\qquad\qquad \hat\theta_{\text{MAP}}=\arg\max_\theta \underbrace{p(D\mid\theta)p(\theta)}_{\propto\,p(\theta\mid D)}$$

**MAP = Maximum A Posteriori = the *mode* of the posterior.** ⚠ **Not the posterior mean** — the
mean is a different estimator (Bayes estimator under squared-error loss; MAP is under 0–1 loss).
They coincide only for symmetric unimodal posteriors.

> **The useful framing: MAP = penalized maximum likelihood.** $\log p(\theta)$ *is* the penalty.
> Gaussian prior ↔ L2; Laplace prior ↔ L1. Here the "penalty" is $\log p(T\mid b,\delta,\rho)$ —
> the birth–death density on node times, which is what keeps node ages plausible. Pure ML has no
> such term and drifts into the mouse paper's pathology.

⚠ **Parameterization invariance.** The MLE **is** invariant under bijective reparameterization;
**the MAP is not**, because densities pick up a Jacobian that shifts the mode. This bites directly
— the node-height ratio transform is exactly such a reparameterization, so the MAP in ratio space
≠ image of the MAP in height space. Optimize in the unconstrained space, add $\log|J|$ if you want
the mode in original coordinates, and state which you report.

**Gradients:** yes for **continuous** parameters (node heights, $\lambda$, $\xi$, $b$, $\delta$,
$\xi(t)$ knots) — autodiff through pruning, then L-BFGS/Adam. **No** for topology — discrete,
searched combinatorially. Hybrid: discrete search outside, gradient ascent inside.

## D.2 Assessment of the direction

**Why it's promising.** Rigorous + scalable + extensible-to-signalling are jointly served by
MAP-under-a-mechanistic-likelihood and by nothing else on offer. Parsimony: scalable, not rigorous,
**no parsimony criterion exists for $\xi(t)$**. MCMC: rigorous and extensible, not scalable. And the
no-matrix-exponential gradient advantage is real and unusual.

**Caveat 1 — the plateau changes character, it doesn't vanish.** Where topologies are near-equally
likely, MCMC diffuses forever; hill climbing stops arbitrarily **and reports it confidently** —
arguably worse. Build bootstrap/SH-aLRT support in from the start, not as an afterthought.

**Caveat 2 — framing.** "MAP instead of MCMC" is incremental. "Signalling history inferred from
lineage recordings at scale, which required a new inference framework" is new. **Let the ENGRAM
application drive the project; MAP is the enabling technique, not the goal.**

## D.3 The tape-independence question

All three papers assume **conditional independence of tapes given the tree**:
SciPhy multiplies per-tape densities; Park sums prefix-parsimony *"over tapes"*; the mouse pools
shared edits into one distance.

### ⚑ Key correction: factorization is NOT information loss

$$P(D\mid T,\theta)=\prod_{z=1}^{k}P(D_z\mid T,\theta)$$

If tapes are conditionally independent given the tree, this **is the exact joint likelihood** — not
an approximation. Every symbol on every tape enters; the likelihood is a sufficient statistic for
the parameters. **There is no extra information in "tapes considered jointly" that the product
misses, because the product *is* the joint distribution.** Any other combination rule could only
lose information.

### ⚠ What the assumption actually costs: overconfidence

Tapes in one cell share the PE pool, pegRNA pool, cell-cycle phase, dNTP supply, global chromatin
state (**A5**, **A8**). Multiplying likelihoods of *correlated* observations as if independent
doesn't lose information — **it overstates the evidence.** Classic pseudo-replication: intervals
shrink too fast, clade support looks stronger than it is. With $k=166$, treating 166 correlated
observations as independent could inflate confidence a lot.

**The fix is a shared latent, not a different combination rule:**

$$P(D\mid T,\theta)=\int\Big[\prod_{z=1}^{k}P(D_z\mid T,\theta,\epsilon)\Big]p(\epsilon)\,d\epsilon$$

Conditionally independent given $\epsilon$; marginally dependent after integration. That is row A8
done properly.

### Where joint treatment genuinely adds

**1. ⚑ Cross-tape correlation IS the signal for per-lineage rate variation.** An independence model
literally cannot see it: a cell whose tapes are *all* unusually far along reads as 166 separate
coincidences rather than one fast lineage. With $k=166$ this is **strongly powered** (166
near-replicate observations of one per-cell rate); with the mouse's $k=11$ it is noisy.

> **Same structure as the ENGRAM problem.** If signalling drives $f$, then *correlated deviation in
> symbol composition across a cell's tapes* is the signal. Per-tape-independent modelling averages
> it away. **Your extension requires this machinery — build it rather than bolt it on.**

**2. Per-tape likelihood contributions are a free diagnostic.** A tape systematically disagreeing
with the consensus flags copy-number ambiguity, a silenced integration, or a genotyping artifact —
exactly the mouse's 2-of-11 tapes recovering at 20% and 3%. Free once you compute the product;
invisible to pooled distance methods.

**3. Batching.** $k$ is the GPU batch dimension. Statistically neutral, practically large.

## D.4 ⚑⚑ The idea to chase: irreversibility ⇒ near **perfect phylogeny**

Treat each edit event (tape $z$, position $i$, symbol $\gamma$) as a **character** whose clade is
the cell set carrying it. Two characters are **compatible** if their cell sets are nested or
disjoint. Classical perfect-phylogeny theory: with irreversible characters and no homoplasy, all
pairs compatible ⇒ the clades form a **laminar family**, and **that laminar family IS the tree** —
readable off in $O(kn)$ by hashing, **no search at all**.

Two DNA-Typewriter-specific features make this nearly true:

1. **Within a tape, compatibility is automatic.** The characters "has prefix $p$" are nested by
   construction (length-3 prefix ⊂ its length-2 prefix). Each tape's characters form a **trie**,
   laminar for free. ⇒ **Incompatibility can only arise BETWEEN tapes.** Large reduction in what
   must be checked. *(Specific to sequential recorders — this is the part that makes it cheap, and
   I'm not aware of anyone exploiting it.)*
2. **Cross-tape incompatibility is rare when $M$ is large.** Arises from homoplasy at rate
   $\approx\sum_i \xi_i^2$. Park: per-site Shannon entropy ~6 bits at early sites ⇒ effective alphabet
   ~64 ⇒ low-single-digit-% collisions. Mouse ($M=8$): $\ge12.5\%$ — much worse.

```
1. Build k tries (one per tape)                          O(kn)
2. Find maximal cross-tape-compatible character set      (NP-hard in general;
                                                          easy when conflicts sparse)
3. Read off the perfect-phylogeny skeleton               O(kn)   ← the tree, mostly done
4. Resolve remaining conflicts LOCALLY by likelihood     small, bounded regions
5. Optimize node heights + r + η + f(t) by gradient      differentiable, GPU
```

**Why it could matter:** the current pipelines' costs are $O(n^2)$ distance computation (NJ at
$n=10^5$ is $10^{10}$ ops — the mouse needed DecentTree precisely for this) plus generic NNI/SPR
over an unstructured space. This replaces both with a near-linear construction that **uses all tapes
jointly by construction**, reserving likelihood search for the small subset where characters
actually conflict.

> **The real answer to "can joint treatment improve search efficiency":** not by changing how the
> likelihood combines information (already optimal) — **but by exploiting the laminar structure
> irreversibility imposes, to avoid searching most of tree space at all.**

**Caveats to check first:**
- Missing data makes perfect phylogeny NP-hard in general; needs heuristics for partial characters,
  and ~50% recovery is not benign.
- **Measure the actual compatibility fraction on Park's data before betting on it** — a
  one-afternoon computation that settles whether the idea is live.
- Cassiopeia's greedy solver is a distant cousin (splits on the most frequent character) but does
  not exploit the ordered/prefix structure.

---

# Design notes II: representing conditional-CRE activity

## E.1 ⚑ ENGRAM writes COMPOSITION, not rate

From Session 0: $[\text{writer for symbol }i]\approx[\text{PE}]\times\frac{\text{pegRNA}_i}{\sum_j \text{pegRNA}_j}$.
**PE dosage sets the rate; pegRNA composition sets which symbol.** PE is almost certainly limiting
(Pol II/III transcripts abundant, Cas9-fusion protein scarce), so CRE activity moves the second
factor only:

$$\lambda(t,\ell)\approx \lambda_0 \qquad\qquad \xi_i(t,\ell)=\frac{\beta_i\,a_i(t,\ell)}{\sum_j\beta_j\,a_j(t,\ell)}$$

$a_i$ = CRE activity (the target); $\beta_i$ = intrinsic per-symbol editing efficiency (Session 0's
"edit score," 10-fold sequence bias) — **calibrate once from a constitutive experiment and fix**.

⇒ Sharpen "editing **rate** over time and lineage" to "**symbol composition** over time and
lineage." Two consequences:

1. **$f$ lives on a simplex ⇒ only *relative* activity is recoverable.** Scaling all $a_i$ by a
   constant leaves $f$ unchanged; a uniform doubling of CRE activity is invisible.
   **⚠ A constitutively-driven reference symbol is a hard requirement**, not a nicety — then
   $\xi_i/\xi_0\propto\beta_i a_i/\beta_0 a_0$ recovers $a_i$ up to a fixed constant.
2. **Experimental design lever:** run *pegRNA*-limiting instead (low CRE output, abundant PE) and
   total rate scales with total pegRNA ⇒ absolute activity via the rate **and** relative activity
   via composition. Strictly more identifiable, at the cost of a slower, noisier recorder.
   **Decide this deliberately; it determines what is estimable.**

**Three drivers are not the same problem:**

| Driver | Latent structure | Key feature |
|---|---|---|
| **Signal** (Wnt, NF-κB) | dynamic trajectory over time and lineage | fully latent |
| **Cell type** | function of cell state | **cell state is OBSERVED at the tips** (scRNA-seq) |
| **TF activity** | similar | partly inferrable from expression |

## E.2 What resolution is achievable

Each edit = **one categorical draw** from $f$ at its latent write time. The count that matters is
**independent events in the tree**, not observed edits (an edit inherited by a 50,000-cell clade is
one draw).

$$\#\text{events}\approx k\cdot r_\text{cell}\cdot\underbrace{\textstyle\int L(t)dt}_{\text{total tree length}},\qquad \text{distributed}\propto L(t)$$

Rates: **Park ≈ 12 edits/cell/day** (166 tapes, ~500–600 edits/45 d, decelerating);
**mouse ≈ 4.1 edits/cell/day**.

1. **⚠ Temporal resolution improves ~exponentially toward the present**, since $L(t)$ grows
   exponentially. Near the root the limit is the *number of events*, not observation noise.
   **Early developmental signals are the hardest case** — awkward, since that's where embryologists
   want them. Metastasis is a good match (dissemination days 21–34 of 45, many lineages alive).
2. **Per-branch estimation is marginal even at $k=166$.** A branch of duration $\tau$ carries
   ~$12\tau$ events (Park) / ~$4\tau$ (mouse). At $\tau=2$ d: 24 vs 8 events, spread over $M=8$
   symbols ⇒ ~3/symbol vs ~1/symbol. **Park: noisy but nonzero. Mouse: hopeless.**
   ⇒ **$k$ is the lever — the quantitative case for high-capacity recorders in signal recording.**
3. ⇒ **Natural resolution is per-clade / per-regime, not per-branch.** Statistical reason, not just
   computational.

## E.3 The shared latent — structure, and where it bites

$$\log a_i(t,\ell)=\underbrace{\mu_i}_{\text{baseline}}+\underbrace{g_i(t)}_{\text{global trajectory}}+\underbrace{u_i(\ell)}_{\text{lineage effect}}$$

$g_i(t)$ = spline, few knots — the "global trajectory" case (§1c.5½), needs no new machinery. The
design decision is $u_i(\ell)$:

| | Structure | Fit to biology | Fit to gradient inference |
|---|---|---|---|
| (a) Switch-point / random local clock | constant within clades, sparse switches | **good** (signalling is on/off) | poor — discrete, RJMCMC/spike-slab |
| (b) **OU / Brownian on the tree** | continuous diffusion along branches | fair (smooth, not switch-like) | **excellent** |
| (c) Discrete regime CTMC on tree | $R$ regimes, transitions along branches | **best** | poor — see below |

### ⚠ Why (c) fails — the general statement of the coupling problem

Hoped-for: expand the pruning state space to $|A_i|\times R\le 7\times5=35$, pay $9\times$. **It
doesn't factorize.** Conditional on the regime tapes are independent, but pruning must marginalize
the regime at each node, and

$$\sum_{s'}\prod_z g_z(a^{(z)},s')\ \neq\ \prod_z\sum_{s'}g_z(a^{(z)},s')$$

The sum over the **shared** regime sits *outside* the product over tapes ⇒ the partial likelihood is
not separable in $\mathbf a=(a^{(1)},\dots,a^{(k)})$. State space is genuinely $(N{+}1)^k\times R$ —
**exponential in $k$**. At $k=166$, a dead end.

> **This is the precise statement of the intuition: a shared latent couples the tapes, and coupling
> destroys the factorization that makes SciPhy cheap.**

### The fix: augment, don't marginalize

$$\log p(\text{data},u)=\underbrace{\sum_{z=1}^{k}\log P(D_z\mid T,r,\beta,u)}_{k\text{ independent prunings — unchanged, }O(knN^2)}+\underbrace{\log p(u\mid \text{tree},\theta_\text{OU})}_{\text{tree-structured Gaussian, }O(Mn)}$$

Treat the latent as something you **optimize or sample**, not integrate out inside the likelihood.
Conditional on $u$, the tape product is restored. With a Brownian/OU prior, $u$ is a multivariate
Gaussian with covariance from shared branch lengths, and its log-density is **linear-time** via
Felsenstein's independent contrasts — the same pruning trick on a continuous trait. Fully
differentiable ⇒ $u$ joins node heights, $\lambda$, and spline knots in one gradient optimization.

**Structurally identical to a relaxed clock** — latent per-branch value with a shared-distribution
prior. SciPhy already cites the uncorrelated relaxed clock (ref 23) and random local clocks (ref
24). Established machinery, applied to $\xi$ instead of $\lambda$.

**Regularization / effective resolution.** $M\times2n$ latents vs. single-digit events per latent at
Park scale ⇒ badly under-determined alone. The OU prior saves it; its **length-scale is estimable
from the data**.

> **Honest characterization: you do not get reliable per-branch estimates. You get reliable
> estimates at whatever temporal/phylogenetic scale the data support — and the fitted OU
> length-scale TELLS you what that scale is.** A feature: the model reports its own resolution.

### ⚑ Build this version first: cell-type CREs jointly with the transcriptome

If the CRE is cell-type-specific, $u(\ell)$ is a function of cell state — **and cell state is
measured at every tip.** Both papers profile transcriptome and lineage from the same cells. The
latent is *observed at the leaves*, latent only internally ⇒ unsupervised becomes semi-supervised,
with a large identifiability gain.

Joint model: latent cell-state process diffuses on the tree; tapes record its CRE-driven output
along branches; scRNA-seq anchors it at the tips. **Tapes date the tree and record history; the
transcriptome pins down what the states are.**

Both papers do a weak post-hoc version (Park: "does pre-transplant state predict colonization,"
via barcode matching across separate analyses). A joint model does it properly and propagates
uncertainty. **More tractable than fully-latent signal inference, and a real paper.**

### Uncertainty

- **Laplace** at the MAP over $(u,\text{heights},r,\text{knots})$ — Hessian free from autodiff.
- **Variational** with structured Gaussian $q(u)$ — better calibrated under skew, still gradient-based.
- **Tape bootstrap** — non-parametric, expensive, honest.
- **Full MCMC on a small subset** as calibration. ⇒ **SciPhy's lasting role: not the production
  tool, but the reference implementation you validate against.**

⚠ Laplace on an $Mn$-dimensional latent field with a hierarchical prior is exactly where variance
is commonly under-estimated. **Check against MCMC on a small case before trusting it.**

## E.4 Perfect phylogeny, explained properly

**Core idea:** each edit is a character some cells have and others don't. Irreversible + never twice
independently ⇒ **the set of cells carrying an edit is exactly a clade.** Each edit *names* a clade;
collect all edits ⇒ collect all clades ⇒ that is the tree.

```
Cells:   A  B  C  D  E
edit-1:  ✓  ✓  ✓  ✓  ✓   → {A,B,C,D,E}         ┌── A
edit-2:  ✓  ✓  ✓  ·  ·   → {A,B,C}         ┌───┤
edit-3:  ✓  ✓  ·  ·  ·   → {A,B}         ┌─┤   └── B
edit-4:  ·  ·  ·  ✓  ✓   → {D,E}         │ └────── C
                                       ──┤
  every pair nested or disjoint          │   ┌──── D
  = LAMINAR family = a tree              └───┤
                                             └──── E
```

Read off directly, **no search**, linear in (cells × characters) with hashing.

**Incompatibility** = partial overlap:
```
edit-5:  ✓  ✓  ·  ·  ·   → {A,B}
edit-6:  ·  ✓  ✓  ·  ·   → {B,C}    ← overlap, neither contains the other
```
No tree has both. One is homoplastic or erroneous.

**Two Typewriter-specific facts:**

1. ⚑ **Within a tape, characters are automatically nested.** "carries $(\gamma_3,\gamma_7,\gamma_1)$"
   $\subset$ "carries $(\gamma_3,\gamma_7)$" $\subset$ "carries $(\gamma_3)$" — **prefix containment
   IS set containment.** Each tape's characters form a **trie**, already laminar. **A single tape can
   never be internally incompatible.** *Specific to sequential recorders; unordered recorders
   (GESTALT, Cas9 arrays) get no such guarantee.*
2. ⇒ **Conflict is purely cross-tape**, from homoplasy at rate $\approx\sum_i \xi_i^2$ — low single
   digits for Park's alphabet, $\ge12.5\%$ for the mouse's.

### Why it reduces the search space

**Reframe: you have $k$ trees, one per tape, each a coarse partial view. Merge them.** Any clade
surviving the merge is **fixed** — never searched. What remains is exactly the polytomies of that
skeleton: where tapes conflict, or where no tape distinguishes the cells.

This is a **constraint tree** — standard in ML phylogenetics (RAxML, IQ-TREE both support them),
and it cuts search cost dramatically. Resolve $C$ of $n-1$ internal nodes from compatible
characters ⇒ search only $n-1-C$. With $k=166$ and a large alphabet, $C$ should be most of them.

> **Yes: using all tapes at once shrinks the search space, by converting agreement across tapes from
> something you search into something you assert.** Pleasing symmetry with Eq. 9 — SciPhy intersects
> candidate sets *across children of a node*; this intersects clade families *across tapes*. Same
> operation, orthogonal axis.

### ⚑ And it gives a clean entry point for signal inference

With a dated skeleton, each edit event is assigned to **the branch where it first appears** — which
is exactly what the character's clade tells you. Free output:

| edit event | symbol | branch | approx. time |
|---|---|---|---|
| … | $\gamma_i$ | $\ell$ | uniform on $\ell$'s interval |

**Almost literally the raw material for estimating $f(t,\ell)$.** Plug-in estimator: bin by time
window and lineage group, tabulate symbol frequencies, normalize by the constitutive reference.

Biased and noisy (write times smeared along the branch; homoplasy misassigns; dropout thins). But:
**fast** (one pass, no optimization), an **excellent initialization** for the full latent model, a
**sanity check** before committing to heavy machinery, and an **immediate read on whether the signal
is visible at all**.

> **First experiment on real data:** run exactly this on Park et al.'s per-clone trees. Build the
> compatible skeleton, assign edits to branches, plot symbol composition vs. time. **Their pegRNAs
> aren't CRE-driven, so composition SHOULD be flat — a clean negative control for the whole
> estimator.** Structure there means homoplasy, dropout, or a bug. Know that before pointing this at
> ENGRAM data.

---

# Design notes III: bootstrap, and the fixed-topology / full-posterior hybrid

## F.1 Bootstrap — what it is

One dataset $D$, statistic $\hat\theta=s(D)$; want the sampling distribution of $\hat\theta$. Efron:
**use the data as a stand-in for $F$** and resample from it. Draw $n$ observations **with
replacement** → $D^*$; compute $\hat\theta^*$; repeat $B$ times; the spread estimates the sampling
distribution.

> **Everything hinges on the resampling unit.** It must be an independent, exchangeable draw. Get
> that wrong and the intervals are meaningless.

## F.2 ⚑ Here the unit is the TAPE, not the site

Felsenstein (1985; mouse ref. 55) resamples **alignment columns**, valid because sites are ~i.i.d.
given the tree.

**Sites are the WRONG unit for DNA Typewriter** — sites within a tape are sequentially coupled
(site 3 needs sites 1–2 edited). Independent resampling shreds the prefix structure and produces
probability-zero states. **Tapes are exactly the units the likelihood already treats as
conditionally independent.**

> **The factorization assumption and the bootstrap resampling unit are the same assumption.**

| Paper | Bootstrap | Unit | Measures |
|---|---|---|---|
| Typewriter | branch support | *"resampling with replacement of the intact TAPE-1 arrays"* | finite **recording capacity** |
| Park | parsimony diff $\delta=P_{\le k}-P_{\le k+1}$, 2,000 resamples | tapes | which topology the edits support |
| Park | distance-ratio CI, 2,000 resamples | **cells** | finite **cell sampling** |
| Mouse | — | — | *"computationally infeasible at this scale"* → edit-count support |

Keep the tape/cell distinction: *"would more tapes change my answer?"* vs *"would more cells?"*

### What it does and doesn't capture

**Captures:** variability from the finite number of tapes (or cells).
**Does NOT capture:** model misspecification, dropout uncertainty, clock-calibration error, tree
search failing to find the optimum. **A bootstrap can be beautifully tight around a wrong answer.**

- ⚠ **Resolution scales with $k$.** Park ($k=166$): fine-grained. Mouse ($k=11$): resampling eleven
  things ⇒ lumpy, coarse support values.
- ⚠ **Correlated tapes make it anti-conservative** — same root cause as the product likelihood's
  overconfidence (A5/A8). With a shared-latent model, consider bootstrapping at cell or clade level.
- ⚠ **Bootstrap support ≠ posterior probability.** Different objects; in phylogenetics they disagree
  systematically (bootstrap conservative, posterior clade probabilities anti-conservative).
  **Never report one as the other.**

### Variants for the toolkit

- **UFBoot** — resample per-unit log-likelihoods and reweight instead of refitting (RELL; the same
  Kishino–Hasegawa machinery Park already uses). Here: per-**tape** log-likelihoods. Orders of
  magnitude cheaper.
- **Jackknife** — leave-one-tape-out. With $k=166$, a useful influence diagnostic.
- **Parametric bootstrap** — simulate fresh data from the fitted model, refit, measure spread.
  ⚑ **This is literally your SBI simulator. Build one, get both.**

## F.3 The hybrid: point-estimate topology, full posterior on everything else

$$\underbrace{p(\theta\mid D)}_{\text{marginal}}=\sum_\tau p(\theta\mid D,\tau)p(\tau\mid D)\quad\longrightarrow\quad\underbrace{p(\theta\mid D,\hat\tau)}_{\text{conditional}}$$

Error depends on **how much $p(\theta\mid D,\tau)$ varies with $\tau$.**

**Why it's small for the parameters that matter.** Global parameters are functions of **coarse tree
summaries**: $\lambda$ from total edits over 45 days; $\xi$ from pooled symbol frequencies; $b,\delta$
from the LTT curve; $g_i(t)$ from symbol composition binned by time. If $\theta \perp \tau \mid
S(\tau)$ for a low-dimensional $S$ stable across the high-density region, conditioning ≈
marginalizing. **The topology uncertainty that matters is uncertainty in $S(\tau)$, not in $\tau$.**

> ⚑ **Self-consistency that helps:** the topology is most uncertain exactly where cells share no
> distinguishing edits — which is also where there is least information about $f$. **Topology
> uncertainty and signal information are anti-correlated.** Ambiguity concentrates where it costs
> least. *(Not airtight — a wrong DEEP split misassigns whole clades. Local tip unresolvability,
> which is nearly all of it, is benign.)*

| Parameter | Conditioning safe? | Why |
|---|---|---|
| $r,\xi,\beta$ | ✅ very | aggregate counts over the whole tree |
| $b,\delta$ | ✅ yes | function of the LTT curve |
| **Global signal $g_i(t)$** | ✅ yes | edits binned by time; binning is coarse |
| Root height, LTT, ages of **well-supported** clades | ✅ yes | topology-robust quantities |
| **Individual** node heights | ⚠️ conditional | "node 47" isn't the same node under another topology |
| **Fine-grained $u_i(\ell)$** | ❌ no | change the topology and "lineage $\ell$" changes |
| Clade regimes on **well-supported** clades | ✅ mostly | the clade is stable |

⇒ Same split as before: **global trajectories safe; per-lineage signal at fine resolution not.**

### ⚑ Precedent: this IS phylogenetic comparative methods

PGLS, ancestral state reconstruction, OU/Brownian trait models — **essentially all of PCM conditions
on a fixed tree** and infers trait-evolution parameters with full uncertainty. **Your latent
$u_i(\ell)$ with an OU prior *is* a phylogenetic comparative method.** And that field's standard fix
for the caveat is exactly option 2 below: repeat over a sample of plausible trees and pool.

### Menu, increasing rigor

1. **Plug-in.** Fix $\hat\tau$, infer the rest. Cheapest; understates uncertainty; honest if stated.
2. **Multiple imputation over topologies.** $B$ plausible topologies (tape bootstrap / top-$B$ from
   search / CCD-SBN samples), conditional posterior on each, pool by Rubin's rules:
   $$\text{Var}_\text{total}=\overline{\text{Var}_\text{within}}+\left(1+\tfrac1B\right)\text{Var}_\text{between}$$
   ⚑ **The two variance components separate** — you can report exactly how much uncertainty comes
   from not knowing the tree.
3. **Weighted likelihood bootstrap** (Newton & Raftery 1994; cf. Rubin's Bayesian bootstrap 1981).
   Draw Dirichlet$(1,\dots,1)$ weights over the $k$ tapes, maximize the **weighted** likelihood
   (topology included), repeat. Approximates posterior sampling. Each replicate = one MAP fit ⇒
   $B=100$ gives an approximate **joint** posterior *including topology* for 100 optimizations
   instead of $10^9$ MCMC steps. **Most elegant option; look hard at it.**
4. **Full MCMC** on a small subset as the calibration reference for 1–3.

### ⚑⚑ Why this is the right architecture

**Conditional on topology, the remaining posterior is continuous, smooth, probably unimodal** — node
heights (ratio transform), $\lambda$, $\xi$, the OU field $u$, $b$, $\delta$, all with autodiff
gradients. ⇒ **HMC/NUTS, not random-walk Metropolis.** Efficiency gap is enormous: random walk needs
~$O(d)$ steps per effective sample, HMC ~$O(d^{1/4})$.

> **SciPhy's $10^9$ iterations are not about the continuous parameters — they're the
> trans-dimensional random walk over discrete topology space.**
>
> **Fixing the topology converts an intractable discrete–continuous problem into a standard smooth
> continuous one, where HMC gives honest, well-calibrated posteriors in ~$10^4$ gradient
> evaluations.**

Near-ideal for the signalling goal: the thing you most want a posterior over (the latent field $u$,
the trajectory $g(t)$) is the continuous part HMC handles well; the thing you give up (topology)
contributes least to it.

### Reporting structure

- **Topology:** point estimate + per-branch support (UFBoot / tape bootstrap).
- **Node dates:** credible intervals conditional on topology, or pooled via Rubin's rules.
- **Signal, $\lambda$, $\xi$, $b$, $\delta$:** full posteriors.

Strictly more informative than either paper — Park's dates come from a bootstrap conditional on a
**fixed externally calibrated clock**, a considerably stronger conditioning than this.

### Risks

- **Multimodality in node heights** — saturated tapes flatten the likelihood in recent times. HMC
  handles curvature, not multimodality. Check with multiple initializations.
- **Laplace/VI understating variance** on the high-dimensional $u$ field.
- **Deep topology errors** — benign case is unresolved tips; dangerous case is a misplaced deep
  split. Watch bootstrap support on deep branches; it's cheap.
- ⚑ **The validation you owe:** on ≥1 small dataset, run full MCMC and show the conditional
  posterior matches the marginal. **This is the experiment that licenses the whole architecture —
  and it's a simulation study, doable before any ENGRAM data exists.**

---

# Method primers: HMC, OU fields, PCM

> **They layer:** PCM is the *framework*, OU is the *model* inside it, HMC is the *inference engine*.

## G.1 Hamiltonian Monte Carlo

**Problem it solves.** RWM proposes $\theta'=\theta+\epsilon$; step size must shrink like $d^{-1/2}$
for decent acceptance, and being a *random walk*, covering distance 1 takes $(1/\epsilon)^2\sim d$
steps ⇒ $O(d)$ likelihood evals per effective sample. The chain diffuses; it doesn't travel.

**Construction.** Potential energy $U(\theta)=-\log p(\theta\mid D)$. Add auxiliary **momentum**
$\rho$ with $K(\rho)=\tfrac12\rho^\top M^{-1}\rho$; Hamiltonian $H=U+K$. Then

$$p(\theta,\rho)\propto e^{-H(\theta,\rho)}=e^{-U(\theta)}\cdot e^{-K(\rho)}$$

**factorizes** ⇒ $\rho$ is independent Gaussian noise; marginalizing recovers the target exactly.
Momentum costs nothing statistically — pure algorithmic scaffolding.

**Algorithm.** (1) draw $\rho\sim N(0,M)$; (2) $L$ **leapfrog** steps of size $\epsilon$:
$$\rho\leftarrow\rho-\tfrac\epsilon2\nabla U(\theta);\quad \theta\leftarrow\theta+\epsilon M^{-1}\rho;\quad \rho\leftarrow\rho-\tfrac\epsilon2\nabla U(\theta)$$
(3) accept endpoint w.p. $\min(1,e^{H(\theta,\rho)-H(\theta',\rho')})$.

**Why it works.** Hamiltonian dynamics conserve energy ⇒ perfect integrator would give acceptance 1.
Leapfrog is **symplectic**: conserves phase-space volume *exactly* (needed for detailed balance) and
energy *approximately*, with error that oscillates rather than drifting ⇒ high acceptance even for
long trajectories. The particle rolls **along** posterior contours instead of random-walking across.

| | Step size | Evals per effective sample |
|---|---|---|
| RWM | $\epsilon\sim d^{-1/2}$ | $O(d)$ |
| HMC (tuned) | $\epsilon\sim d^{-1/4}$, $L\sim d^{1/4}$ | $O(d^{1/4})$ |

Optimal acceptance: 0.234 (RWM) vs ~0.65 (HMC). **NUTS** removes tuning — extends each trajectory
until it doubles back, adapts $\epsilon$ by dual averaging in warmup. Stan / NumPyro.

**Our dimension** after fixing topology: ~999 heights + 166 rates + knots + ~16,000 OU field
$\approx d\sim1.7\times10^4$. $d^{1/4}\approx11$ vs $d\approx17{,}000$ ⇒ **~1,500×**. This is why
$10^4$ gradient evals is realistic where $10^9$ random-walk steps was not.
⚠ **Correction (2026-10-12, §G.4.6): the ~1,500× is an idealisation, not a prediction — do not quote
it.** The $O(d)$ vs $O(d^{1/4})$ scaling is proved for well-conditioned, roughly independent targets.
On a correlated posterior the cost is governed mainly by the condition number $\kappa$ (widest ÷
narrowest posterior direction): roughly $\kappa$ for RWM vs $\kappa^{1/2}$ for HMC.
⚠ **Re-stated 2026-10-13 (§G.4.15):** with $\kappa$ read as a ratio of posterior **SDs** (widths) the
costs are $\kappa^2$ (RWM) vs $\kappa$ (HMC); "$\kappa$ vs $\kappa^{1/2}$" holds only for $\kappa$ as a *variance* ratio.
Checked by Monte Carlo; the ordering and the conclusion are unchanged. Our posterior has
named sources of large $\kappa$ (§G.4.4). The qualitative conclusion — HMC beats RWM by orders of
magnitude — stands; the number does not. ⚠ §G.1 also uses $\rho$ (momentum), $M$ (mass matrix) and
$L$ (steps), which clash with the house register; §G.4.1 proposes replacements.

**Limitations:**
- ⚠ **Requires continuous, differentiable parameters. Cannot touch discrete ones.** *This is why
  topology must leave the sampler — a hard constraint, not a preference.*
- Explores one mode superbly; jumps between separated modes poorly.
- ⚠⚠ **Funnels — you WILL hit this.** Hierarchical models produce Neal's funnel: small variance
  hyperparameter ⇒ the latent field must concentrate into a narrow neck; no single step size works
  for both neck and mouth. **The OU field with estimated variance is exactly this geometry.**
  **Fix (build it in from the start): non-centered parameterization.** Sample standardized
  $z\sim N(0,I)$ and set $u=\sigma Lz$ with $LL^\top=\Sigma$. For a tree-structured OU the natural
  whitening is via **standardized independent contrasts** — the same Felsenstein recursion you
  already have.

## G.2 Ornstein–Uhlenbeck processes and OU fields

$$dX_t=\underbrace{\theta(\mu-X_t)dt}_{\text{pull toward }\mu}+\underbrace{\sigma\,dW_t}_{\text{wobble}}$$

$$X_t\mid X_0\sim N\!\left(\mu+(X_0-\mu)e^{-\theta t},\ \tfrac{\sigma^2}{2\theta}(1-e^{-2\theta t})\right)$$

Stationary: $N(\mu,\sigma^2/2\theta)$. Autocorrelation $e^{-\theta|t-s|}$.

- **Mean-reverting** — unlike BM, stays bounded. Right for log CRE activity.
- **One interpretable knob:** $1/\theta$ = **characteristic memory time**. $\theta\to0$ ⇒ Brownian
  motion (perfect heritability); $\theta\to\infty$ ⇒ white noise (branches independent). **Smoothly
  interpolates "fully heritable" ↔ "not heritable," and is estimated from data.**
- **Gaussian throughout** ⇒ tractable and differentiable.

**On a tree:** run down every branch from the root; lineages share trajectory until divergence. With
$t_{ij}$ = time since MRCA (ultrametric):

$$\text{Cov}(X_i,X_j)=\frac{\sigma^2}{2\theta}e^{-2\theta\,t_{ij}}$$

**"Field"** = a value at every branch/node rather than one scalar — a random field indexed by the
tree.

**Computation.** Naive: $2n\times2n$ covariance, $O(n^3)$ — dead. But OU on a tree is
**Gauss–Markov** ⇒ log-density in **$O(n)$** by post-order recursion (Felsenstein's independent
contrasts for BM; OU generalization).

> ⚑ **Pleasing symmetry: two pruning recursions on the same tree** — discrete CTMC for tape data
> (Eqs. 8–12), Gaussian for the latent field. Both linear time, both differentiable, both feeding
> the same HMC gradient.

### ⚑⚑ The payoff

$$\boxed{\ 1/\theta\ =\ \text{the heritability timescale of the signalling state}\ }$$

**Not a nuisance parameter — the scientific answer to Park et al.'s central question.** Their paper
argues metastatic potential is *"a pre-existing, heritable cell state,"* established via clonal
barcodes and qualitative comparison. **An OU field turns that into a number with a credible
interval:** this state persists X days of lineage time. Long relative to the experiment ⇒ heritable;
short ⇒ transient and niche-acquired.

**Extension:** **multi-regime OU** (OUCH/SURFACE family) lets $\mu$ shift at certain nodes — the
continuous bridge to the discrete-regime idea, and probably a better fit to switch-like signalling
than plain OU.

## G.3 Phylogenetic comparative methods (PCM)

**Founding problem (Felsenstein 1985).** Regress one trait on another across related taxa and the
residuals are correlated — close relatives resemble each other through **shared ancestry**, not
causation. $n$ observations are treated as $n$ independent points when the effective sample size is
far smaller. Significance wildly overstated. **Phylogenetic non-independence.**

| Method | What it does |
|---|---|
| **Independent contrasts** | transform $n$ correlated tips into $n-1$ contrasts independent under BM; $O(n)$ |
| **PGLS** | regression with tree-derived covariance; generalizes contrasts |
| **Ancestral state reconstruction** | infer trait values at internal nodes |
| **Trait-evolution models** (BM, OU, early-burst) | compare to ask *how* a trait evolves |
| **Phylogenetic signal** (Pagel's $\lambda$, Blomberg's $K$) | how much trait variance does the tree explain? |

**Four connections:**

1. **Your latent $u_i(\ell)$ with an OU prior literally IS a PCM** — ancestral state reconstruction
   of a continuous trait under OU. Mature, solved, decades of theory and software. **You are not
   inventing this part.**
2. **PCMs condition on a fixed tree — essentially universally.** The precedent for the hybrid
   architecture; and their standard remedy (repeat over a tree sample, pool) is exactly the
   multiple-imputation option (§F.3).
3. ⚑ **All three papers already do informal PCM without the framework.**
   - Mouse: *"A null distribution was generated by permuting cell-type labels across tips within
     each blastomere subtree"* — a phylogenetic permutation test, the nonparametric cousin of PCM.
   - Park: *"349 genes recurrently heritable in vitro"*; *"phylogenetic fitness ... correlated with
     a hypoxia-, glycolysis- and partial-EMT-centered axis."* **Heritability along lineage IS
     phylogenetic signal**, computed with bespoke clone-level statistics.

   ⇒ **Adopting the framework properly — model-based rather than permutation-based, parameters with
   units and credible intervals — is a clean contribution on its own.**
4. **What's genuinely novel in your version.** Standard PCM assumes the trait is **observed at the
   tips**. Here CRE activity is **never directly observed** — inferred only from its effect on a
   time-integrated recorder. **PCM with a latent trait seen through a noisy, temporally-smeared
   readout.** A real extension (related to threshold/liability and phylogenetic latent-variable
   models, but not identical). *For cell-type CREs the trait is partly observed via scRNA-seq at the
   tips — better identified, and the reason to start there.*

```
  PCM          framework:  traits evolving on a tree, non-independence handled
    │
    ├── OU     model:      mean-reverting, heritable, θ = memory timescale
    │                      log-density in O(n) by pruning
    │
    └── HMC    engine:     gradients → O(d^{1/4}) instead of O(d)
                           requires everything continuous ⇒ topology fixed
```

## G.4 Sampling: HMC's place, its complements, and the alternatives (2026-10-12)

*Discussion with Justin, session 26; no compute. Context: Tier 3 of the programme (posterior dating,
`analyses/2026-10_likelihood-engine/CLAUDE.md` "THE PROGRAMME"). Citations marked (verify) are from
memory and have not been checked against the papers.*

### G.4.1 Notation for samplers — ⚠ SUPERSEDED 2026-10-12 (Justin): use Betancourt's notation

**Justin's decision:** sampler discussion uses the notation of Betancourt 2017, *A Conceptual
Introduction to Hamiltonian Monte Carlo* (arXiv 1701.02434; `refs/hmc.pdf`): $q$ position, $p$
momentum, $\pi(q)$ target, $D$ dimension, $H=K+V$, $M$ Euclidean metric (mass matrix), $\epsilon$ step
size, $L$ leapfrog steps, $T(q,p)$ integration time, $\phi_t$ Hamiltonian flow, $E$ energy, $z=(q,p)$,
$t$ a numerical trajectory. ⚠ These collide with the house register ($q=\sum\xi_i^2$, $p_a$/$p_1$,
$M$ alphabet size, $L$ likelihood, $T$ experiment length, $t$ calendar time, $E(t)$ Park's clock,
$\rho$ capture fraction vs Betancourt's lag autocorrelation $\rho_l$). **Rule inside sampler
discussion: Betancourt's symbols win; colliding house quantities get a subscript** ($q_\xi$,
$M_{\rm alph}$, $\mathcal L$ for the likelihood, $T_{\rm exp}$, $t_{\rm cal}$, $\rho_{\rm cap}$,
$E_{\rm Park}(t)$). The table below is kept only as a record of what was proposed.

*Original proposal (not adopted):*

Textbook HMC symbols clash with the house register ($q=\sum\xi_i^2$, $\rho$ capture fraction, $M$
alphabet size, $L$ likelihood, $h$ height, $\bar H$ silenced fraction). Proposed:

| symbol | meaning | units |
|---|---|---|
| $\psi\in\mathbb R^d$ | unconstrained position: node coordinates $x$ (engine ratio transform) stacked with transformed parameters $\tilde\theta$ (e.g. $\log\Lambda_T$, $\log b$) | — |
| $U(\psi)=-J(\psi)$ | potential energy = negative log-posterior incl. all change-of-variables Jacobians | nats |
| $\omega$ | momentum (auxiliary, dimension $d$) | — |
| $\mathcal M$ | mass matrix; ideally ≈ inverse posterior covariance of $\psi$ | — |
| $\mathcal H=U+\tfrac12\omega^\top\mathcal M^{-1}\omega$ | total energy | nats |
| $\varepsilon$, $S$ | leapfrog step size ($\psi$ units), number of leapfrog steps | —, steps |
| $\eta\in[0,1]$ | likelihood power (tempering rung in SMC; generalised-Bayes learning rate) | — |

### G.4.2 Three jobs; HMC does only the first

1. **The continuous posterior given a topology** (node times, $\Lambda_T$, $r_z$, …) — HMC/NUTS.
2. **Comparing discrete alternatives** (one vs two liver founders; model variants) — HMC gives **no
   marginal likelihood**. ⚠ But see G.4.7: less of this needs an evidence than first claimed.
3. **Topology uncertainty reaching the date** (programme item 3.6) — HMC cannot move topology.
Plus an engineering gap: the engine's GPU path is slower than one CPU core (sequential per-node pruning).

### G.4.3 What HMC needs from the engine, against what exists

- log-posterior up to a constant: ✅ the objective $J$ (engine CLAUDE.md §9).
- gradient: ✅ JAX autodiff, validated (V5′ open as a check-set issue only; V6 = SciPhy to 1.4e-15).
- unconstrained coordinates: ⚠ **half done** — node times have the ratio transform; $\Lambda_T>0$,
  $\bar H\in[0,1)$, $b>\delta$, … each need a transform **and its log-Jacobian in $J$**. Not written.
- cost: 0.094 s per gradient at $n$=210, $k$=30, one CPU core (measured); ≈0.5 s at $k$=166 if cost
  is linear in $k$ (assumed, unmeasured). NUTS at ~64 gradients/iteration × 2,000 iterations ≈
  $1.3\times10^5$ gradients ≈ **~18 h per chain** — an order of magnitude, nothing measured. ⇒
  level-batched pruning (build queue item 2) is an HMC prerequisite, not a nicety.

### G.4.4 Expected geometry problems (predictions, none measured)

1. **Rate–time ridges** — $\Lambda_T$, $r_z$ and branch durations trade locally (fixed $T$ removes only
   the global trade). SciPhy needs an "up-down" operator for this. ⇒ dense $\mathcal M$ or reparameterise.
2. **Scales differ by orders of magnitude** — early node times well recorded (62% of the record by
   day 10, §H.9.5), late ones barely (days 34–45 get 2.7%). ⇒ mass-matrix adaptation.
3. **Weakly identified directions** — $(b,\delta,\rho)$ give two effective parameters, not three (§S3).
   ⇒ fix or reparameterise before sampling, else a flat valley and low ESS.
4. **Funnels** once hierarchical blocks exist ($r_z$, $\alpha_c$ with a fitted spread) ⇒ non-centred
   parameterisation (G.1).
5. **Boundary curvature** — V5 found $\partial J/\partial\Gamma_T$ at $\Gamma_T=0$ ≈ 2,679 nats per
   unit, curving over ≈ 3.7e-4 in $\Gamma_T$; near $\bar H\approx0$ this will appear as divergences.

### G.4.5 Complements and alternatives — roles assigned

Previously in the notes (not repeated): Laplace and structured-Gaussian VI (§E/§F uncertainty), tape
bootstrap / WLB and multiple imputation + Rubin (§F.3), NPE/SBI (Program A), VBPI/SBN (Program B),
SciPhy MCMC as reference.

| | method | job | what it adds | cost / caveat |
|---|---|---|---|---|
| **A** | **Laplace at the MAP + Pathfinder** (Zhang et al. 2022, verify) | front end to 1 | autodiff Hessian (cheap at $d$ of hundreds) ⇒ **dense $\mathcal M$** for the ridge, inits, a quick look; multi-start Pathfinder **detects** multimodality before HMC | an approximation if used alone (G.1 risks) — here it serves HMC |
| **B** | **Tempered SMC with HMC moves** (BlackJAX adaptive tempered SMC, verify API) | 1 + 2 | prior → posterior through $\eta$ rungs; **marginal likelihood free**; robust to multimodality; ⭐ **batched over particles ⇒ may finally use the GPU** (expectation, unmeasured) | more gradients than NUTS on an easy unimodal posterior. Many-short-chains relative: ChEES-HMC (Hoffman et al. 2021, verify) |
| **C** | **Bridge sampling from HMC draws** | 2 | marginal likelihood per topology ⇒ **Bayesian model averaging over a finite candidate set** — e.g. the $\lambda$-frontier ladder (§H.9) — a principled upgrade of equal-weight multiple imputation | needs draws per candidate |
| **D** | **PSIS-LOO over tapes** (Vehtari et al., verify) | checking / comparison | the engine's per-tape array $(\ell_1..\ell_k)$ is exactly its input; leave-one-tape-out predictive nats per model variant + per-tape $\hat k$ flags problem tapes | ⚠ rows A5/A8 (tapes not independent) ⇒ overstates separation |
| **E** | **Combinatorial (phylogenetic) SMC** (Bouchard-Côté, Sankararaman & Jordan 2012; Wang et al. 2015, verify) | 3 | builds ultrametric trees tips-up by merges; topology native; evidence estimate. ⭐ Fits our prior: under BD-sampling conditioned on $n$, node heights are iid from the V8a-verified density and the ranked topology is uniform (coalescent point process; Lambert & Stadler, verify) ⇒ exact cheap prior proposals | degenerates at ~200 tips with informative data unless merges are data-guided (e.g. long shared prefixes, as Park's parsimony) |
| **F** | **HMC-within-Gibbs + MH topology moves** (BEAST's HMC node-height work with the same ratio transform; Ji et al., verify) | 3 | the mainstream hybrid, closest prior art to our architecture; NNI moves around the liver clade | ⚠ the ratio transform sends node collisions to infinity, so gradient-guided topology crossing (PPHMC-style) would need other coordinates |

**Considered, not recommended:** SG-MCMC ($k$=166 tapes too few to gain from subsampling; loses the
exact accept); ABC (we have the likelihood); nested sampling (poor at hundreds of dimensions); Gibbs
(no conjugacy); Riemannian HMC (a dense $\mathcal M$ from A gets most of it); MALA (dominated by HMC).

### G.4.6 ⚠ What no sampler fixes — overconfidence from rows A5/A8

Every method above samples **our** posterior, which treats tapes as independent given the tree;
cells' tapes share latent factors, so **the posterior is too narrow** (engine CLAUDE.md already says
"we overstate evidence too"). Options outside the sampler: **generalised Bayes** — raise the
likelihood to $\eta<1$, $\eta$ calibrated e.g. by matching posterior spread to a cell-level bootstrap
(Lyddon, Holmes & Walker; Syring & Martin, verify) — or model the shared cell factor. ⚠ A **tape**
bootstrap does not escape it either (resampling tapes iid misses the shared cell factor).
Posterior-vs-bootstrap disagreement is itself a diagnostic. Also recorded: the G.1 "~1,500×" correction.

### G.4.7 What any of these gives beyond plain MCMC, other than speed (Justin's question)

**For the posterior itself, nothing** — every correct sampler converges to the same distribution.
What differs in kind:
1. **Marginal likelihoods** (B, C, E) — plain MCMC does not produce them. ⚠ **Correction to G.4.2,
   same day:** fewer of our questions need one than first stated. One vs two liver founders is a
   *topology* question: a sampler that moves topology reads it off directly as the posterior
   probability that the liver cells are monophyletic. Rung 1 vs rung 2 and $\Lambda_{\rm pre}$ are
   *nested continuous* parameters ($\bar H\ge0$; $\Lambda_{\rm pre}\in[0,1.21]$) — read their posteriors.
   An evidence is needed only for non-nested comparisons (e.g. different $\lambda_0$ knot structures)
   or to weight a fixed candidate set of topologies (C).
2. **Failure detection** — HMC divergences, Pareto $\hat k$, SMC ESS collapse. Random-walk MCMC on a
   ridge can show stable traces while having explored a fraction of the posterior; $\hat R$ across
   chains catches only some of this. Not speed: whether the numbers can be trusted.
3. **Per-tape predictive checks** (D) — but they run on any sampler's draws: an add-on, not an
   alternative. Likewise generalised Bayes (G.4.6).
⇒ The one thing **plain MCMC with topology moves** gives that fixed-topology HMC cannot is **clade
support** — directly the reviewers' question about the liver clade.
⚑ **Practical point:** "plain" random-walk MCMC is not less code here. The engine already exposes a
JAX log-density, so fixed-topology NUTS (NumPyro / BlackJAX) is close to off-the-shelf with automatic
tuning; random-walk MH needs hand-designed operators (BEAST's up-down, node slides) — the engineering
SciPhy/BEAST spent most effort on. Topology moves are custom code under either choice.

### G.4.8 Recommended roles (Justin liked all of the above, 2026-10-12)

**Quick route first (proposal to come): fixed-topology NUTS (+ A for inits and $\mathcal M$, + D for
free)** on the three dated clones, gated by the same code run on a simulated ~200-tip clone with a
known dissemination day (programme item 3). **Robust pipeline later:** C for the founder question on
a candidate set, B if multimodality appears or particle batching makes it cheaper, E/F when topology
uncertainty must reach the date. Blockers for the quick route are listed in the engine CLAUDE.md
"Sampling (2026-10-12)" — they are not about the sampler.

### G.4.9 Topology in the posterior: HMC-within-Gibbs (2026-10-12)

**Justin's steer (2026-10-12):** "we ultimately want our posteriors to include topologies for this
case", so MCMC over topologies (as SciPhy does) is probably necessary. ⚠ **This revises the settled
architecture** "point-estimate topology + full posterior on continuous parameters" (§F.3; root
CLAUDE.md "Already settled") and G.1's "topology must leave the sampler — a hard constraint" (true for
HMC alone, not for the hybrid below). Recorded as the **direction**, not yet as a replacement decision —
the fixed-topology route (G.4.7/G.4.8) remains the quick first step and the hybrid's continuous block.
Justin has asked to revisit the Gibbs mechanics later; the account below is the reference.

**Gibbs, refresher (Betancourt notation, §G.4.1).** A transition $\mathcal T(q'\mid q)$ preserves $\pi$ if
$\pi(q')=\int dq\,\pi(q)\,\mathcal T(q'\mid q)$ (Betancourt §2.1). Split $q=(q_A,q_B)$; Gibbs alternates
$q_A'\sim\pi(q_A\mid q_B)$ and $q_B'\sim\pi(q_B\mid q_A')$. Each step preserves $\pi$ (if $(q_A,q_B)\sim\pi$
then $q_B\sim\pi(q_B)$, and redrawing $q_A$ from its conditional returns $\pi(q_A'\mid q_B)\pi(q_B)=\pi$);
a composition of $\pi$-preserving transitions preserves $\pi$:
$\iint\pi(q)\mathcal T_1(q'\mid q)\mathcal T_2(q''\mid q')=\int\pi(q')\mathcal T_2(q''\mid q')=\pi(q'')$.
Invariance is per step; reaching everything (irreducibility) needs the steps together.
**Weakness — correlated blocks.** Bivariate Gaussian, unit variances, correlation $r$: conditionals
$\mathcal N(r\,q_B,1-r^2)$; the $q_A$ chain is AR(1) with lag-1 autocorrelation $r^2$, so
$\mathrm{ESS}/N=(1-r^2)/(1+r^2)$ (1 = independent draws). At $r=0.99$: **0.010**, ~100 iterations per
independent draw. ⇒ **strongly correlated quantities go in the same block.**

**Metropolis-within-Gibbs.** Replace the exact conditional draw with any transition preserving
$\pi(q_A\mid q_B)$; the proof is unchanged. Since $\pi(q_A\mid q_B)\propto\pi(q_A,q_B)$ in $q_A$, the MH
ratio for a block is a ratio of **joint** densities with the other block held fixed ⇒ **the engine's
joint objective $J$ is all any block needs.**
**HMC-within-Gibbs.** HMC preserves its target (Betancourt §5, A.2.3), so it can be the step for a
continuous block: $V(q_A)=-\log\pi(q_A,q_B)$ with $q_B$ a constant; momentum only for $q_A$; gradient
only w.r.t. $q_A$. Discrete blocks use MH moves (no gradient).

**Our blocks and one iteration.** Unknowns: topology $\tau$, node heights $\mathbf h$, parameters $\theta$.
Target $\pi(\tau,\mathbf h,\theta\mid D)\propto\mathcal L(D\mid\tau,\mathbf h,\theta)\,p(\tau,\mathbf h\mid b,\delta,\rho_{\rm cap})\,p(\theta)$.
1. **Block $(\mathbf h,\theta)$ given $\tau$ — one NUTS transition** in ratio coordinates $x$ (a
   reparameterisation inside this conditional, Jacobian included).
2. **Block $\tau$ given $(\mathbf h,\theta)$ — $K$ MH moves** (BEAST's narrow exchange: at node $g$ with
   children $p$, $u$, $h_p>h_u$, swap a child of $p$ with $u$; heights stay valid; symmetric proposal).
   Subtree slide / Wilson–Balding update $(\tau,h_v)$ together and need the proposal density in the
   ratio. Overlapping blocks, fixed or random sweep order — all valid.
BEAST's own MCMC is already Metropolis-within-Gibbs over many operator blocks; the hybrid swaps its
continuous operators for one NUTS transition and keeps its topology operators. Closest prior art:
BEAST's HMC node-height work with the same ratio transform (Ji et al., verify).

**Make-or-break points.**
1. **Topology moves in height space, not in $x$.** $x_v$ = fraction of the way up to $v$'s parent;
   change the parent and the same $x$ encodes different heights. Convert $x\to\mathbf h$, move, evaluate
   the density **in $\mathbf h$**, convert back. A density in $x$ without its Jacobian samples the wrong
   posterior, silently.
2. **The tree prior's normalising constant must not depend on $\tau$.** Under BD-sampling, ranked labelled
   histories are equally likely given heights, so it should not — but V8 checked heights, not this.
   **A check to run, not an assumption.**
3. **Node labels must persist** through topology moves (narrow exchange keeps them), and NUTS's $\epsilon$,
   $M$ must be **frozen after warm-up** — the conditional it targets changes whenever $\tau$ does; a fixed
   $M$ stays valid, just less efficient.
4. **Not valid:** "propose $\tau$, re-optimise heights, then accept" — unless the optimisation is part of
   the proposal density.

**Where the Gibbs weakness bites.** $\tau$ and $\mathbf h$ are strongly correlated: narrow exchange
proposes a new $\tau$ with heights tuned to the old one, so better topologies can be rejected for the
wrong heights. Topology mixing stays a random walk — SciPhy's $10^9$ iterations are spent there; the
hybrid moves the bottleneck, it does not remove it. Mitigations: joint $(\tau$, local $\mathbf h)$ moves
with correct Hastings ratios; proposals concentrated near the liver clade (legal with the Hastings
ratio); **several chains started from one-founder AND two-founder trees, split $\hat R$ on the
liver-monophyly indicator** — disagreement ⇒ the clade probability is not yet usable.
**Cost (arithmetic, nothing timed, assumes cost linear in $k$):** ≈0.2 s per likelihood and ≈0.5 s per
gradient at $k$=166 ⇒ one ~64-gradient NUTS step ≈ ~150 topology moves. Partial re-pruning (only the
changed root-ward path, BEAST's trick) would cut each topology move by roughly $n$/depth — a new
engineering item. Topology is passed to the engine as data at fixed array shape ⇒ no recompile;
lcps rebuilt per move, $O(nN)$ per tape.

**⚠ Correction to the engine programme §3.1 (flagged, not silently edited).** It says "the metastatic
founder is a node, so the dissemination day is $t_v\times T$". The founder is a cell on the branch
**above** the MRCA of the sampled liver cells; that MRCA is later (§H.9.7's "date too LATE" bias). With
no location model the posterior **brackets** dissemination between the liver MRCA's parent and the
MRCA. And with topology sampled, the estimand must exist in every tree: "time of the MRCA of the liver
cells" always does; "the liver-clade node" exists only when the liver cells are monophyletic.

### G.4.10 Reporting: summaries that depend on the coordinates and summaries that do not (2026-10-12/13)

*From the Betancourt §1.1 discussion (expectations are invariant to parameterisation; densities are
not). Figures: `analyses/2026-10_likelihood-engine/figures/fig_coord_A_exp1.png`,
`fig_coord_B_node.png` (script `src/07_fig_coordinates.py`, teaching figures, Justin's request).*

**Principle.** Probability belongs to regions; a density is probability **per unit volume**, and the
unit depends on the coordinates ("the ruler"). Anything defined by adding probability over regions is
coordinate-free; anything defined by comparing densities at points is not.
- **Coordinate-free:** probabilities of events (clade probabilities), $\mathbb E_\pi[f]$ of a *stated*
  quantity, medians/quantiles of a scalar, **equal-tailed** intervals, posterior draws (transform each),
  the likelihood function, the **MLE**, likelihood ratios.
- **Coordinate-dependent:** density values, **mode / MAP**, **HPD intervals**, Laplace and Gaussian-VI
  approximations, "flat" priors.
- **Sharpened (corrects my own looser "optimising depends on shape"):** maximising a *function* is
  coordinate-free; maximising a *density* is not. The MLE is invariant (the likelihood is a probability
  of the data, not a density in $q$); the MAP is not (the prior density carries a Jacobian). The
  optimiser's coordinates never matter — **the engine's point estimate is the mode of the density per
  unit calendar height, whatever coordinates the optimiser uses**; engine option F (recorder time) would
  give a different MAP tree from the identical posterior.
- Loss-function view: mean ↔ squared error on the stated scale; median ↔ absolute error (survives any
  monotone relabelling); MAP ↔ "within $\epsilon$" as $\epsilon\to0$, with $\epsilon$ measured by the ruler.
- **When it matters:** when the Jacobian varies over the posterior's bulk — wide posteriors, boundaries,
  skew, high $D$. Late, weakly recorded nodes (days 34–45 carry 2.7% of the record, §H.9.5) are in all four.

**Fig A, $\lambda\sim$ Exp(1), $u=\log\lambda$** (grid computation; 2×10⁶-draw Monte Carlo agrees):
mode 0 (in $\lambda$) vs 1.00 (in $u$); 90% HPD [0, 2.30] vs [0.084, 3.93]; median 0.693 and 90%
equal-tailed [0.051, 3.00] in both; $\mathbb E[\lambda]=1$ in both; "average $u$, then exponentiate"
gives 0.56.
**Fig B, illustrative late node** — height $h\sim$ Beta(1.5, 6) as a fraction of 45 d before harvest,
**not fitted to any data**; three rulers: calendar $h$, ratio coordinate $x=\mathrm{logit}\,h$ (parent at
$h=1$), recorder depth under Park's clock. Same posterior, reported as calendar day:
MAP **36.0 / 40.9 / 42.6** (ratio / calendar / recorder) — a 6.6-day spread from the ruler alone;
90% HPD [22.2, 43.5] / [27.2, 44.9] / [27.3, 45.0]; median **37.2** and 90% equal-tailed [24.0, 43.8]
in all three (Monte Carlo 37.24, [24.03, 43.75]); mean 36.0.
⚠ **"Average the depth, then invert the clock" gives day 33.9 against a mean day of 36.0** — 2.1 d
early, because $E^{-1}$ is convex. Earlier Monte Carlo (2026-10-12, depth normal around $E(34)$):
mean day exceeds day-at-mean-depth by 0.3 d at depth SD 0.05 and 1.3 d at SD 0.10 edits/tape; the
median is unaffected. ⚠ **Not checked against Park's procedure** — whether their point dates invert a
mean or a median is unknown; a question to ask, not a known error. No recorded number moves.

**Reporting rules adopted for the engine's outputs (proposed, for Justin's confirmation):**
(1) clade probabilities for topology; (2) posterior **medians and equal-tailed** intervals for dates;
(3) every derived quantity computed **per draw**, then summarised — never summarise depth then convert;
(4) BEAST/SciPhy default **HPD** node-age intervals are ruler-dependent — prefer equal-tailed or state
the coordinates; (5) a point tree is labelled "mode per unit calendar height" and annotated with
posterior-median dates; (6) a large MAP-vs-median gap is reported as a diagnostic of weak
information / skew.

### G.4.11 Betancourt §1.2: density × volume (2026-10-13)

**Claim.** The probability in a region is density × volume; near the mode the density is highest but
the volume is tiny, so in more than a few dimensions the mode's neighbourhood holds almost no
probability. Betancourt calls "focus near the mode" (the MLE / MAP / Laplace intuition) *fatally
naive* for computing expectations. Assumption behind the framing: $f$ varies mildly (we want many
expectations), so where $\pi$ puts its mass decides where to look; a single rare-event $f$ (e.g.
$P$(dissemination before day 10)) would deserve a targeted method instead.
**Three views (all checked numerically, 2026-10-13):**
1. *2-D rings* (Fig 1): standard Gaussian, rings of width 0.5 SD; probability per ring
   12 / 28 / 28 / 19 / 9 / 3 / 0.9 % (rings 1–7; 2×10⁶ draws agree to 3 decimals) — density falls
   outward, ring area grows ∝ $(2k-1)$, the product peaks at $r$ = 0.5–1.5 SD, not at the mode.
2. *Shells in $D$ dimensions* (Fig 2): mass at distance $r$ ∝ $e^{-r^2/2}\,r^{D-1}$, peak at
   $r^*=\sqrt{D-1}$ = 0 / 1 / 3 / 9.95 SD for $D$ = 1 / 2 / 10 / 100 (draws: peaks 0.10 / 1.02 / 3.00 /
   9.96).
3. *All coordinates near the centre at once*: each N(0,1) coordinate is within ±1 SD w.p. 0.683; all
   $D$ at once w.p. $0.683^D$ = 68% / 2.2% / 3×10⁻¹⁷ / 5×10⁻⁶⁷ at $D$ = 1 / 10 / 100 / 400. A typical
   draw is unremarkable in every coordinate yet far from the mode jointly.
**For us:** a few hundred node dates + parameters ⇒ no posterior draw looks like the MAP tree (every
node jittered at once); nested-node correlation lowers the effective $D$, so the effect is weaker than
the independent-Gaussian numbers, but large. Interpretation (mine, not Betancourt's): ConvexML's
collapsed-subtree MLE is a mode on a boundary (like Exp(1)'s mode at 0) where the posterior mass is not.
Figures: `analyses/2026-10_likelihood-engine/figures/fig_volume_1_rings2d.png`,
`fig_volume_2_shellsD.png` (`src/08_fig_density_volume.py`).
**View 3 as a figure** (Justin's favourite framing; `fig_volume_3_allcoords.png`, `src/09_fig_all_coordinates.py`):
(a) $P$(all $D$ coordinates within ±$c$ SD) $=p_c^D$ — below 1% at $D$ = 12 (±1 SD), 99 (±2 SD), ~1,700
(±3 SD); at $D$=400: 5×10⁻⁶⁷ / 8×10⁻⁹ / 0.34. Monte Carlo (2×10⁶ draws) matches for ±1 SD up to $D$=25.
⚠ Reading note: the ±3 SD line staying high does **not** mean draws are near the mode — a ±3 SD box in
400-D has corners 60 SD away; it only says that draws rarely have any extreme coordinate.
(b) one seeded draw at $D$=400: 107 of 400 coordinates outside ±1 SD (expected 127 ± 9), largest
$|q_i|$ = 3.19 — ordinary coordinate by coordinate, yet outside even the ±3 SD box. (c) the same draw's
distance $r(k)=\sqrt{\sum_{i\le k}q_i^2}$ tracks $\sqrt k$, ending 19.5 SD from the mode.

### G.4.12 Betancourt §1.4 (the typical set) and what $dq$ means (2026-10-13)

**$dq$.** In $\int dq\,\pi(q)f(q)$, $dq=dq_1\cdots dq_D$ is the volume of an infinitesimal box at $q$
(product of tiny widths, one per coordinate). $\pi(q)$ is probability **per unit volume**, so
$\pi(q)\,dq$ = **probability in that box**, and the integral is "sum over boxes of (probability of the
box) × $f$". Units make it concrete: for a node date, $\pi$ is per day and $dq$ is in days; switch to
hours and $\pi$ is 24× smaller, $dq$ 24× larger, $\pi\,dq$ unchanged. A nonlinear change of coordinates
does the same with a factor that varies from place to place — the Jacobian,
$dq=|\partial q/\partial q'|\,dq'$, so $\pi(q)\,dq=\pi'(q')\,dq'$ — which is exactly why densities and
modes move (§G.4.10) while probabilities do not. In Betancourt's Fig 3 the "$dq$" curve is the volume at
distance $|q-q_{\rm mode}|$ (the shell size of Fig 2 in §G.4.11), and "$\pi(q)\,dq$" is their product.
**§1.4 in brief.** The typical set is the region where $\pi(q)\,dq$ is non-negligible — between the
high-density/low-volume neighbourhood of the mode and the high-volume/low-density far field. As $D$
grows it becomes thin relative to its size ("concentration of measure"): for a standard Gaussian the
draws sit at $r\approx\sqrt D$ with spread ≈0.71 SD, i.e. ±3.5% of the radius at $D$=400. Only it
matters for expectations; evaluations elsewhere are wasted ⇒ grids fail ($N^D$ points, e.g. $10^{400}$
at 10 per axis, $D$=400, almost none in the typical set). MCMC's job is to find and explore it.
⚠ Reading note: Betancourt's "the typical set is invariant" is informal — *where draws land* is
coordinate-free (draws transform with the coordinates), but any set defined by a density threshold
(e.g. HPD) is not (§G.4.10).
**Practical check for our runs (near-Gaussian posterior, $D$ effective parameters):** draws should sit
$V(q)-V(q_{\rm MAP})\approx D/2\pm\sqrt{D/2}$ nats above the minimum of $V=-\log\pi$ — ≈200 ± 14 nats at
$D$=400 (Monte Carlo-checked 2026-10-12). Log-posterior values of draws hugging the MAP's value mean
the chain is stuck near the mode, not exploring; a MAP initialisation must visibly move away during
warm-up (Betancourt §2.2 phase 1). ⚠ The $D/2$ is for a Gaussian; skew and boundaries shift it.
⚠⚠ **2026-10-23 correction (§G.4.54): the rule fails by construction in non-centred hierarchical blocks** — the
joint mode there is the un-pooled fit ($\eta\to0$, $\sigma$ inflated), not the centre of the typical set; measured drop +8 SD at $D$=485.

### G.4.13 Betancourt §2.2 (ideal behaviour of a chain): practical rules for our runs (2026-10-13)

**Three phases:** (1) converge from the start to the typical set — estimates biased by the start;
(2) first sojourn across the typical set — bias falls fast; (3) refinement — error falls only as
$1/\sqrt{\rm ESS}$ (halving it costs 4× the run). Phase 1 (and any tuning) is discarded as warm-up.
**CLT:** $\hat f_N\sim\mathcal N(\mathbb E_\pi[f],\ \text{MCMC-SE})$, $\text{MCMC-SE}=\sqrt{\mathrm{Var}_\pi[f]/\mathrm{ESS}}$,
$\mathrm{ESS}=N/(1+2\sum_{l\ge1}\rho_l)$; $\tau=1+2\sum\rho_l$ = iterations per independent draw (AR(1):
$\tau=(1+r)/(1-r)$ — 19 at $r$=0.9, 199 at $r$=0.99). ESS ≈ number of sojourns across the typical set.
**Rules for our runs:**
1. **Two uncertainties, never confused:** posterior SD (scientific; does not shrink with run length) vs
   MCMC-SE (computational; does). E.g. a date posterior SD of 5 d with ESS 400 ⇒ MCMC-SE 0.25 d. Target
   MCMC-SE ≲ 10% of the posterior SD ⇒ ESS ≳ 100 per reported quantity.
2. **ESS is per quantity.** Early, well-recorded node dates will mix fastest; late dates, $\Lambda_T$ and
   $r_z$ (rate–time ridge) slower; the **liver-monophyly indicator slowest** (topology moves are a random
   walk). The lowest ESS among reported quantities sets the run length.
3. **Clade probabilities:** MCMC-SE $=\sqrt{p(1-p)/\mathrm{ESS}}$ — $p$=0.8 needs ESS ≈ 100 for ±0.04.
   And **count the switches**: if the monophyly indicator flips only a handful of times, the run holds a
   handful of independent looks at it, whatever $N$ is.
4. **Interval endpoints need more than means:** the CLT above is for means; 2.5%/97.5% quantiles depend
   on tail visits and need their own (tail) ESS (Vehtari et al. 2021, verify).
5. **Starting at the MAP** (or Park's tree + optimised times) is fine but is *outside* the typical set
   (§G.4.12): phase 1 must show the log-posterior falling ≈$D/2$ nats; several chains from dispersed
   starts (one- AND two-founder trees) must reach the same band before anything is kept.
6. **Run length** = target ESS × $\tau$ for the slowest reported quantity, times the cost per iteration
   (≈64 gradients × ≈0.5 s at $k$=166, unmeasured) — so $\tau$ of the topology indicator, not of the
   continuous block, is likely what decides wall-clock.

### G.4.14 Betancourt §2.3 (pathological behaviour): where our posterior could pinch (2026-10-13)

**Claim.** Where the typical set pinches into a region of high curvature (scale changes sharply over
short distances), a transition tuned to the bulk cannot enter it; the chain skips it (bias), then sticks
at its edge, then escapes — estimates **oscillate** around the truth and are biased at any finite stop.
A single chain can look stable while missing it. Formal guarantee: geometric ergodicity (⇒ CLT); not
checkable in practice ⇒ **split $\hat R$** over several chains from dispersed starts (variance between
chains and chain halves vs within; ≈1 if they agree; modern threshold 1.01, Vehtari et al. 2021, verify).
Whether a feature is pathological depends on the transition × the target.
**Candidate pinches in our posterior (predictions, none measured):**
1. **Silencing near zero.** V5 found $\partial J/\partial\Gamma_T\approx2{,}679$ at $\Gamma_T=0$, curving over
   ≈3.7×10⁻⁴ in $\Gamma_T$ — behaves like $\log(a+b\Gamma_T)$, $b/a\approx2.7\times10^3$. A clone with little
   silencing puts mass exactly there. Candidate fix (unverified): sample $\log\Gamma_T$, which turns the
   curvature scale $a/b$ into an $O(1)$ shift.
2. **Funnels** once spreads are fitted ($r_z$, $\alpha_c$ with free SD) ⇒ non-centred parameterisation.
3. **Rate–time ridge** — a long thin valley; if its curvature varies along its length (banana), a pinch.
4. **Short branches / identical reads** — nodes pressed against parent or children; flat in some
   directions, sharply bounded in others.
5. **Topology block** — the discrete analogue: topology modes separated by low-probability intermediate
   trees ⇒ the monophyly estimate oscillates exactly as Betancourt's Fig 9. No divergence alarm exists
   for this block; only split $\hat R$ on the indicator, chains started from one- AND two-founder trees,
   and switch counting (§G.4.13).
**Policy:** a pathology found ⇒ reparameterise or re-model, not tune-and-continue (Betancourt §6;
matches the house rule "abandon rather than patch").
**Teaching figure** (`analyses/2026-10_likelihood-engine/figures/fig_funnel_pathology.png`,
`src/10_fig_funnel.py`): Neal's funnel ($v\sim N(0,3^2)$, $x_i\mid v\sim N(0,e^v)$, $D$=10; truth known,
$P(v<-3)$ = 0.159). Random-walk Metropolis, step 0.5, acceptance 37% (looks healthy), 4 chains started
from exact draws, 300,000 iterations, 30,000 warm-up: post-warm-up estimates of $P(v<-3)$ =
**0.054 / 0.152 / 0.337 / 0.049**; deepest $v$ reached −4.6 (true mass below it 6.1%); split $\hat R$
**1.08** on $v$, **1.16** on the indicator. Chain 2 ends near the truth only because it stuck at the neck's
edge just before the stop — "right by when you stop". Same sampler, same step on the **non-centred**
version ($x_i=e^{v/2}z_i$): 0.139–0.160, deepest $v$ −12.7, split $\hat R$ 1.00 on both. ⇒ reparameterise,
don't tune.

### G.4.15 Betancourt §2.4 (Metropolis–Hastings) and what it does and does not justify (2026-10-13)

**MH:** propose $q'\sim Q(q'\mid q)$, accept w.p. $a=\min\!\big(1,\frac{Q(q\mid q')\pi(q')}{Q(q'\mid q)\pi(q)}\big)$; RWM,
$Q=\mathcal N(q,\Sigma)$, symmetric ⇒ $a=\min(1,\pi(q')/\pi(q))$. Proposals lean toward volume (outward), the
correction rejects low density; together they concentrate on the typical set.
**Why it scales badly — derivation.** From a point on the shell, an isotropic step $\delta\sim\mathcal N(0,s^2I)$
gives $\|q+\delta\|^2-\|q\|^2=2q\cdot\delta+\|\delta\|^2$, whose mean is $Ds^2>0$: every step pushes outward,
off the shell. Keeping acceptance needs $Ds^2=O(1)$, i.e. $s\propto D^{-1/2}$ (optimum $2.38/\sqrt D$,
acceptance 0.234 — Roberts, Gelman & Gilks 1997, verify). Each coordinate then moves $\sim D^{-1/2}$ per
step, and a random walk needs $\sim D$ steps to cross one SD ⇒ $O(D)$ evaluations per independent draw.
**Monte Carlo check (2026-10-13, scratch probe; standard Gaussian, ESS of $q_1$ by batch means):**
RWM at the optimal step needs ≈**2.5 × D** likelihood evaluations per independent draw (25 / 253 / 1,136 /
2,388 at $D$ = 10 / 100 / 400 / 1,000; acceptance 0.23–0.26). A simple static HMC (identity mass matrix,
$\epsilon\propto D^{-1/4}$, acceptance ≈0.90) needs 3 / 8 / 10 / 18 gradients per independent draw —
growing slowly, consistent with $D^{1/4}$ (Beskos et al. 2013, verify). At $D$=400: ≈**117× fewer
evaluations**; our gradient costs ≈2.4× a likelihood (0.094 vs 0.039 s, $n$=210, $k$=30) ⇒ ≈**50× in
wall-clock**, on an ideal target. (Supersedes, for our scale, the "~1,500×" of G.1, already flagged.)
**Elongation (unpreconditioned 2-D Gaussian, SD ratio $k$):** RWM cost ∝ $k^2$ (6 / 17 / 599 / 2,280
evaluations at $k$ = 1 / 5 / 20 / 50), HMC ∝ $k$ (1.4 / 10 / 50 / 121 gradients). A mass matrix (or an
adapted RWM covariance) removes a *global* elongation for both; the HMC edge then rests on the $D$-scaling
and on curvature that varies from place to place (§2.3), which no single preconditioner removes.
**What §2.4 justifies for us — and what it does not.**
✅ For the continuous block (node heights + parameters, $D$≈200–800): joint random-walk proposals are the
wrong tool by roughly 50× at an ideal target, more on the rate–time ridge (∝ $k^2$ vs $k$); HMC also brings
the divergence alarm (§2.3) that a random walk lacks.
⚠ BEAST/SciPhy do **not** use isotropic joint RWM: they use one-node-at-a-time operators with cheap
partial likelihood recomputation, plus ridge-aware moves (up-down). Their bottleneck is correlation
between coordinates (the Gibbs zig-zag, §G.4.9), not $D$ per se — so "HMC is 50× faster than BEAST" is
**not** what the probe shows. The fair claim: HMC handles correlated, high-dimensional continuous blocks
without hand-built operators, and with diagnostics.
⚠ **The topology block stays random-walk MH under HMC-within-Gibbs.** §2.4's argument does not reach it,
and it is the likely bottleneck (§G.4.13). HMC is necessary for the continuous block, not sufficient for
the whole problem.

### G.4.16 Betancourt §3.1 (informing transitions): gradient ≠ exploration; momentum turns it into an orbit (2026-10-13)

**Claim.** Efficient moves follow a vector field *aligned with* (tangent to) the typical set. The gradient
$\nabla\log\pi(q)$ is the natural information to build it from, but on its own it points *across* the shells,
toward the mode, and its direction depends on the coordinates (like the mode, §G.4.10). Physics analogy:
mode = planet, gradient = gravity, typical set = orbit; at rest a satellite falls in; too little transverse
momentum → falls in, too much → escapes, the right amount → stable orbit (conservative dynamics). Adding
auxiliary momentum with the right probabilistic structure is HMC.
**Links to us.** (i) Following the gradient alone **is the engine's MAP fit** — gradient ascent ends at the
mode, outside the typical set (§G.4.12). Same JAX gradient, different use: an optimiser has *friction*
(dissipative; loses energy and settles), HMC is *frictionless* (conserves energy, so falling inward builds
speed that carries it past). Momentum optimisers sit in between. (ii) Gradient + noise (Langevin/MALA) is
still a drifting random walk.
**Why a momentum drawn from $\mathcal N(0,I)$ is automatically "the right amount" (my addition, standard
Gaussian, not in Betancourt §3.1):** its component along the direction to the mode is exactly $\mathcal N(0,1)$,
while its total size is ≈$\sqrt D$ ⇒ in high $D$ it is almost entirely **tangential**. And its kinetic energy
$\tfrac12\|p\|^2\approx D/2$ equals the typical set's height above the mode in potential energy,
$V-V_{\rm mode}\approx D/2$ (§G.4.12) — exactly the speed of a circular orbit at radius $\sqrt D$ in a
quadratic potential. So random momentum lands near-circular orbits along the shell without tuning.

### G.4.17 Betancourt §3.2 (phase space, $H=K+V$, Hamilton's equations), built from a 1-D example (2026-10-14)

*Betancourt notation; his $t$ is the fictitious integration time, not calendar time $t_{\rm cal}$.*
**Pieces.** (1) Phase space: each $q_n$ gets a momentum $p_n$ ($D\to2D$). (2) Canonical density
$\pi(q,p)=\pi(p\mid q)\,\pi(q)$ — integrating out $p$ returns $\pi(q)$ exactly, so momentum is scaffolding.
(3) Energy $H(q,p)=-\log\pi(q,p)=K(p,q)+V(q)$ in nats: $V=-\log\pi(q)$ is fixed by the model (for us
$V=-J$, Jacobian included); $K=-\log\pi(p\mid q)$ is ours to choose (Gaussian: $K=\tfrac12p^\top M^{-1}p$).
(4) Hamilton's equations $\dot q=\partial H/\partial p=\partial K/\partial p$, $\dot p=-\partial H/\partial q=-\partial K/\partial q-\partial V/\partial q$.
**Worked example** ($\pi(q)\propto e^{-q^2/2}$, $K=p^2/2$): $\dot q=p$, $\dot p=-q$ ⇒
$q(t)=q_0\cos t+p_0\sin t$, $p(t)=p_0\cos t-q_0\sin t$ — circles of radius $\sqrt{2H}$ in the $(q,p)$ plane.
**Readings.** (a) *The gradient changes velocity, not position* — $\dot p=\nabla\log\pi(q)$ is a force; position
follows momentum. Gradient ascent ($\dot q=\nabla\log\pi$) stops at the mode; Hamiltonian flow passes
through it because the force is 0 there but the velocity is not. (b) *Energy is conserved*:
$\dot H=\frac{\partial H}{\partial q}\frac{\partial H}{\partial p}-\frac{\partial H}{\partial p}\frac{\partial H}{\partial q}=0$ — $V$ and $K$ trade; lower in the
potential ⇔ faster. (c) *Volume is preserved* (Liouville): divergence of the flow
$\frac{\partial\dot q}{\partial q}+\frac{\partial\dot p}{\partial p}=\frac{\partial^2H}{\partial q\partial p}-\frac{\partial^2H}{\partial p\partial q}=0$; gradient ascent has
divergence $\nabla^2\log\pi<0$ near the mode and compresses (a unit-width blob of the 1-D Gaussian
shrinks to $e^{-t}$: 0.135 at $t$=2). (b)+(c) ⇒ the flow carries the density $e^{-H}$ unchanged, so draws
of $\pi(q,p)$ stay draws of $\pi(q,p)$ — the §2.1 invariance condition, which is why HMC can be exact.
(d) *Momentum is dual*: under $q'=cq$, $p'=p/c$, so $dq\,dp$ is unchanged — the canonical density and
the flow's *validity* do not depend on the parameterisation. ⚠ Its *efficiency* does (fixed $K$/$M$ in
chosen coordinates) — hence the funnel's non-centred fix (§G.4.14).
**Checks (2026-10-14, Monte Carlo):** one orbit spends 1/3 of its time with $|q|<R/2$ (0.3326; arcsine
law); start $q_0\sim\pi$, draw $p_0\sim N(0,1)$, flow a random time ⇒ $q$ mean −0.0006, SD 0.9985 (target
0, 1); energy drift $7\times10^{-15}$; flow area factor exactly 1. Each orbit visits $q$ non-uniformly,
but averaging over energies chosen by the momentum draw recovers $\pi$ exactly.
**For us:** $q=(x,\tilde\theta)$; $V(q)=-J(q)$ and $\partial V/\partial q=-\nabla J$ (JAX, validated) are the
*only* model-specific inputs; topology is not in phase space (HMC-within-Gibbs). Not yet covered: exact
trajectories are unavailable for our $V$ (leapfrog, §5), how long to flow (§4.3), choice of $M$ (§4.2).

### G.4.18 Betancourt §3.3 (the idealised Hamiltonian transition), worked by hand (2026-10-14)

**One transition = lift, flow, project:** draw $p\sim\pi(p\mid q)$; follow Hamilton's equations for time
$T$, $(q,p)\to\phi_T(q,p)$; drop $p$. (Justin found §3.2 hard to see in the equations; these traces were
built for that. 1-D standard Gaussian, $V=q^2/2$, $K=p^2/2$.)
**(A) the equations as an update rule** — kick $p\leftarrow p-\delta t\,\partial V/\partial q$, drift $q\leftarrow q+\delta t\,p$,
$\delta t$=0.3, from $(q,p)=(1.2,-0.8)$: $q$ 1.200 → 0.852 → 0.427 → −0.036 (passes the mode at full
speed, $p$=−1.54) → … → −1.555 (turns round, $p$≈0) → −1.505; $H$ wobbles 1.04–1.39 because the steps are
finite (exact flow keeps it fixed; §5).
**(B) six transitions, exact flow, $T$=1** (seed 3): $q$ = 1.200 → 2.366 → −0.872 → −0.119 → −0.542 → −0.674
→ −0.546; energies 2.80 / 6.06 / 0.47 / 0.17 / 0.25 / 0.25 — each momentum draw picks a new level.
**(C) start in the tail** ($q_0$=10, $T=\pi/2$): $H$=50.2 → flow ends at $q$=−0.65 with $K$=50.0, which the
momentum redraw throws away ⇒ the chain is in the bulk after one transition. *Resampling momentum is
friction between trajectories; there is none within one.* This is Betancourt's "rapidly fall in toward the
typical set".
**(D) flow time matters** (exact: $q_{\rm new}=q\cos T+p\sin T$ ⇒ lag-1 correlation $=\cos T$; Monte Carlo
agrees to 0.003): $T$=0.3 → 0.955, ≈44 transitions per independent draw (a random walk again); $T$=1 → 0.54,
3.4; $T=\pi/2$ → 0, **one transition = one independent draw**; $T$=2.5 → −0.80 (antithetic); ⚠ $T=\pi$ → −1:
$q\to-q$ whatever $p$, the chain only ever visits $\pm q_0$ (chain SD 0.35 vs target 1) — **valid
transition, broken exploration**. ⇒ why $T$ is tuned and jittered (§4.3).
**For us:** $q$ ≈ 200–800 numbers; one transition = draw that many momenta, ~tens of leapfrog steps (one
engine gradient each), drop $p$, then (HMC-within-Gibbs) the topology moves.

### G.4.19 Why Hamilton's equations: "walk along the contours of $H$" (2026-10-19)

*Second pass on §3.2–3.3 for Justin, deriving the equations as the answer to a design problem rather
than quoting physics.*
**Design problem.** Find a deterministic motion of $(q,p)$ that maps draws of $\pi(q,p)\propto e^{-H}$ to
draws of $\pi(q,p)$. Two requirements: (R1) the density is unchanged along each path ⇔ $H$ constant ⇔
$\dot H=\frac{\partial H}{\partial q}\dot q+\frac{\partial H}{\partial p}\dot p=0$ ⇔ the velocity in phase space is perpendicular to
$\nabla H$; (R2) no crowding ⇔ zero divergence, $\partial\dot q/\partial q+\partial\dot p/\partial p=0$.
**Answer:** rotate the phase-space gradient $(\partial H/\partial q,\ \partial H/\partial p)$ by 90°:
$(\dot q,\dot p)=(\partial H/\partial p,\ -\partial H/\partial q)$ — satisfies R1 and R2 identically. That *is* Hamilton's
equations: **move along the contour lines of $H$ in phase space.** Its $q$-component $\partial K/\partial p=p$ is the
*drift*; its $p$-component $-\partial V/\partial q$ is the *kick*.
**Why the extra dimension is needed.** "Keep the density constant" in $q$ alone means staying on one
contour of $\pi(q)$ — in 1-D impossible to move at all; in $D$-D stuck at one probability level forever.
In phase space the constant is $V+K$: $V$ may change if $K$ pays for it. Budget reading: $H$ is a fixed
budget for the trajectory, $V(q)$ the cost of being at $q$, $K\ge0$ the change left over ⇒ the particle can
go only where $V(q)\le H$ and turns round where $V(q)=H$ ($K=0$). The momentum draw sets a fresh budget
each transition, from the right distribution.
**Time** is just the distance walked along the contour; $T$ = how far. Speed = $|\nabla H|$ in phase space.
**1-D Gaussian check ($H=\tfrac12(q^2+p^2)$, contours are circles, motion clockwise):** at $(0,1)$ velocity
$(1,0)$ — at the mode, fastest, no force; at $(1,0)$ velocity $(0,-1)$ — turning point, pushed back; etc.
**In $D$ dimensions** each pair obeys $\dot q_n=p_n$, $\dot p_n=-\partial V/\partial q_n$; the forces couple the
coordinates through $V$. With typical momentum nearly tangential (§G.4.16) and the budget capped, the
$q$-path circulates around the shell rather than diving to the mode or escaping.
**Figure** (`analyses/2026-10_likelihood-engine/figures/fig_hmc_phase_plane.png`, `src/16_fig_phase_plane.py`):
(a) Gaussian phase plane, contours of $H$ + rotated-gradient arrows; (b) the §G.4.18 kick/drift trace as a
staircase (kicks vertical, drifts horizontal) hugging the $H$=1.04 circle; (c) lopsided posterior
$V=e^q-q$ ($q=\log\lambda$, $\lambda\sim$Exp(1)): egg-shaped contours, one trajectory at $H$=2.62 swinging from
−2.54 (gentle side, weak force) to +1.39 (steep side, sharp turn); (d) $q$ against fictitious time over 9
transitions, momentum redraws marked; (e) 19,500 kept positions vs the target — mean −0.572 (truth
−0.577), SD 1.260 (truth 1.283; ≈2% low, of the order of the Monte Carlo error).

### G.4.20 Why the kept positions follow the posterior although the particle is fastest at the mode (2026-10-19)

*Justin's checks, answered:* (1) the momentum draw sets the budget, $H=V(q_{\rm now})+K(p_{\rm drawn})$;
(2) one draw → one deterministic trajectory of many kick/drift steps (tens in practice, one gradient each);
(3) **only one point per trajectory is kept** (the endpoint here; NUTS picks one point along the
trajectory with probability ∝ $e^{-H}$, Betancourt §5.2/App A). Intermediate points are not recorded: they
are strongly correlated with each other and, with approximate steps, only the kept state is corrected (§5).
**The puzzle and its resolution (1-D Gaussian, exact orbits of radius $R$):**
(a) *one* orbit lingers at its edges — arcsine law, U-shaped dwell, fastest at the mode (Justin's
intuition is right per orbit); (b) but orbit sizes vary and most are small — $R$ is Rayleigh, median 1.18,
39% never swing past ±1 (2×10⁶ draws: 0.3934 vs 0.3935 exact); (c) stacking every orbit, weighted by how
often its size is drawn, the U's sum to the bell (max abs error 0.004, histogram); (d) equivalently
**head-count × dwell time**: the fraction of orbits that reach $|q|$ is exactly $e^{-q^2/2}$ (1.00 / 0.61 /
0.135 / 0.011 at 0/1/2/3), and among those orbits the average time spent at $q$ is **the same at every
$q$**, $1/\sqrt{2\pi}$ = 0.399 (numerical integration, constant to 5 decimals) — the speed effect cancels
in aggregate, so the bell is entirely head-count; (e) one endpoint per trajectory, random flow time:
mean −0.008, SD 1.002 over 50,000 transitions. Picture: a playground of swings photographed at a random
moment — each swing lingers at its extremes, but most pushes are gentle, so most extremes sit low.
⚠ In high $D$ the same bookkeeping produces the typical-set *shell*: trajectories rarely pass near the
mode at all (§G.4.11–12); the 1-D picture is the mechanism, not the geometry.
Figure: `analyses/2026-10_likelihood-engine/figures/fig_hmc_why_posterior.png` (`src/17_fig_why_posterior.py`).

### G.4.21 The swing picture; the momentum draw is position-independent; no circularity (2026-10-20)

*Justin's follow-ups, with the misreadings corrected.* (1) **The momentum draw does not depend on $q$**
(Euclidean-Gaussian $K$: $\pi(p\mid q)=\mathcal N(0,M)$ everywhere; checked — push SD 0.999 near the mode
and far out). The budget $H=V(q)+K(p)$ is larger far out because of the **pull-back** $V(q)$, not a bigger
push. (2) Starting near the mode gives a small swing because $V(q)$ is small, not because $p$ is smaller.
Median swing size: 0.73 when the chain sits at $|q|<0.5$, 2.08 when at $|q|>1.5$; a swing always reaches at
least as far as its start ($R\ge|q_0|$; min 1.500 for $|q_0|>1.5$). (3) $R$ vs $H$: for $V=q^2/2$,
$H=\tfrac12(q^2+p^2)=\tfrac12R^2$, so $R=\sqrt{2H}$ — the same information, expressed as how far $q$ reaches;
in general the reach is where $V(q)=H$ (asymmetric for a lopsided $V$, §G.4.19 Fig c).
(4) **No circularity.** "Starting points near the mode" are not supplied — they are the previous sample.
If the current $q$ follows the posterior, so does the next (invariance; the fixed point every MCMC uses),
and from a bad start the chain gets there itself: 3 chains from $q_0=4$ are inside within one or two
transitions. (5) **The advantage over a random walk is not where samples land (both target the
posterior) but how far apart consecutive samples are.** 100-D Gaussian, equal cost of 3,000 evaluations:
random-walk Metropolis lag-1 correlation **0.993** (it creeps); HMC (≈4 gradients per sample, 706 samples)
**0.295** (it jumps across). Cf. §G.4.15 (≈117× fewer evaluations per independent draw at $D$=400).
**Swing analogy:** current $q$ = where the child is when you walk up (pull-back); momentum = a push of
random strength given without looking; Hamilton's equations = the swing's arc (gravity = the
posterior's gradient; a lopsided posterior = a lopsided arc); random flow time = photograph a random
moment later; the photo is the sample and the next push starts from it; no friction during a swing,
"catch and re-push" between photos. Random walk = nudge the child a few cm and keep it if plausible.
Figure: `analyses/2026-10_likelihood-engine/figures/fig_hmc_swings.png` (`src/18_fig_swings.py`).

### G.4.22 §3.2–3.3 equations in swing language, with the reason for every equality (2026-10-20)

*Justin prefers the swing to Betancourt's satellite (which implies circling the mode; HMC goes back and
forth across it). Each equality classified: definition / algebra / modelling choice / design.*
- $q_n\to(q_n,p_n)$ — **choice**: a swing's state is position + velocity.
- $\pi(q,p)=\pi(p\mid q)\,\pi(q)$ — **algebra** (joint = conditional × marginal); $\int\pi(q,p)\,dp=\pi(q)$ because
  $\pi(p\mid q)$ integrates to 1 ⇒ photos that ignore velocity are posterior draws.
- $\pi(q,p)=e^{-H}$, $H\equiv-\log\pi(q,p)$ — **definition** (relabelling, not physics).
- $H=K+V$ — **algebra** (log of a product); $V\equiv-\log\pi(q)$ = height of the arc (mode = bottom);
  $K\equiv-\log\pi(p\mid q)$ = energy of motion; Gaussian push ⇒ $K=\tfrac12p^2+$const (**choice**), and $K$ does
  not depend on $q$ (the push ignores position, §G.4.21).
- $\dot q=\partial H/\partial p=\partial K/\partial p=p$ — second equality **algebra** ($\partial V/\partial p=0$: height does not
  depend on speed); first equality **design**.
- $\dot p=-\partial H/\partial q=-\partial V/\partial q$ — second equality **algebra** ($\partial K/\partial q=0$); $-\partial V/\partial q$ =
  slope of the arc pulling toward the bottom $=+\nabla\log\pi$ (the posterior gradient).
- **Why the pair, and why the minus sign (design):** height lost per unit time $=\frac{\partial V}{\partial q}\dot q$ =
  slope × speed; motion energy gained $=\frac{\partial K}{\partial p}\dot p$ = speed × $(-$slope$)$ — the same number with
  opposite sign ⇒ $\dot H=0$. A $+$ sign would pump the swing higher every pass (escape).
- **No crowding, in swing words:** $\partial\dot q/\partial q=\partial p/\partial q=0$ (the speed does not depend on position
  except through $p$) and $\partial\dot p/\partial p=-\partial^2V/\partial q\,\partial p=0$ (**no air resistance**: the force does not
  depend on speed). Adding friction, $\dot p=-\partial V/\partial q-\gamma p$, makes the divergence $-\gamma<0$: a damped
  swing comes to rest at the bottom (checked: from $q$=2, $\gamma$=0.5, $q$=0.013 at $t$=20) — **that is an
  optimiser finding the MAP.** HMC = the same arc without friction.
- §3.3: lift (push without looking) keeps the joint correct by construction; flow keeps it (energy + no
  crowding); project = take the marginal = $\pi(q)$ ⇒ each transition preserves $\pi$.
**Many dimensions without the satellite:** each coordinate swings back and forth through its own centre,
out of phase with the others; the distance from the mode stays nearly fixed (one full swing, relative
spread 1.57 / 0.41 / 0.23 / **0.03** at $D$ = 1 / 10 / 100 / 400; ≈8% of coordinate-moments within 0.1 of
centre at any time). "Staying on the typical-set shell" = many unsynchronised swings.

### G.4.23 The momentum draw sets the initial velocity; speed then depends on position — and $\partial K/\partial q=0$ still holds (2026-10-20)

⚠ **Correction to the swing analogy (§G.4.21):** the draw does not *add* a push to existing motion — the
seat is **caught and relaunched** from where it is with velocity exactly $p_0$; the old velocity is
discarded (project, then lift). So yes, $p(0)=p_0$ is the draw.
After relaunch the speed depends on position, by energy conservation:
$|p|=\sqrt{p_0^2+2[V(q_0)-V(q)]}$ — relaunch speed² + 2 × drop since relaunch. Gaussian arc, same draw
$p_0$=0.5: from $q_0$=0.2, budget 0.145, speed 0.54 at the bottom, reach ±0.54; from $q_0$=2.0, budget 2.125,
speed 2.06 at the bottom, reach ±2.06.
**"$K$ doesn't depend on position" is about the formula** $K=\tfrac12p^2$ (no $q$ in it — given the velocity,
the motion energy needs no position), i.e. $\partial K/\partial q=0$ with $p$ held fixed. Along a path $p(t)$ changes
through $\dot p=-\partial V/\partial q$, so the *value* of $K$ rises near the bottom and falls near the top — the
height-for-speed exchange. Car analogy: ½mv² has no position in it, yet a coasting car speeds up downhill.
$q$ and $p$ are independent axes of the *state*; the dynamics, not $K$'s formula, link them along a path.
(Riemannian HMC, Betancourt §4.2.2, is the case where $K$'s formula does contain $q$.)

### G.4.24 Justin's idea: make topology continuous (pairwise distance matrix → hierarchical clustering) so HMC samples everything (2026-10-20; brainstorm, no compute)

**What is exactly true and useful.** An ultrametric (time) tree on $n$ tips is *equivalent* to its matrix
of pairwise MRCA times $d_{ij}$, which satisfies the three-point condition (for every triple, the two
largest of $d_{ij},d_{ik},d_{jk}$ are equal); clustering an ultrametric matrix recovers the tree exactly.
A binary tree has only $n-1$ distinct values in that matrix (one per internal node, repeated for every
pair whose MRCA it is) — Justin's "a branching time per pair" is this representation.
**Why it does not, as stated, give an exact all-HMC sampler.**
1. *Dimension / flat directions:* a free matrix has $n(n-1)/2$ entries (≈20,000 at $n$=200) against $n-1$
   that the likelihood can see. The decoder is many-to-one; most directions leave the decoded tree
   unchanged ⇒ zero gradient, the particle drifts freely in directions the data ignore.
2. *The prior:* the target is the birth–death prior on trees; a prior on matrices pushes forward to some
   other, generally unknown, prior on trees, and a many-to-one map has no Jacobian to correct it.
3. *Differentiability (Justin's worry, correct):* topology is discrete, so any parameterisation reaching
   every topology must switch topology somewhere. Best case the landscape is **continuous with creases**
   (at a switch the separating branch has length 0 — both sides are the same polytomy — so $-\log\pi$ is
   continuous but its slope jumps); worst case (decoder output jumps) it has **cliffs**. Leapfrog assumes
   a smooth landscape; creases cost energy error, cliffs break it. Soft (differentiable) clustering changes
   the model (a "soft tree" is not a tree) ⇒ not exact.
**The "nodes change identity" worry is milder than feared:** every binary ultrametric topology on $n$
tips has exactly $n-1$ internal nodes ⇒ the continuous dimension is constant (no trans-dimensional
problem); only which tips sit under which node changes. Narrow exchange keeps heights and relabels
children (§G.4.9); ranking nodes by coalescence order makes "the $k$-th node's height" meaningful in
every topology.
**The version of the idea worth keeping:** HMC on node *heights* that is allowed to cross into a
neighbouring topology when two adjacent node heights collide (a branch length reaches 0), choosing among
the neighbouring resolutions and reflecting/refracting the momentum at the crease — probabilistic-path
HMC (Dinh, Bilge, Zhang & Matsen 2017, verify) in the space of ultrametric/ranked trees (Gavryushkin &
Drummond 2016, verify). Then one trajectory can pass through several topologies with no separate MH step.
⚠ Our ratio coordinates put those boundaries at infinity (§G.4.9), so this needs height coordinates with
walls at finite distance.
⚠ **Correction (2026-10-25, after reading the paper, §G.4.55):** PPHMC as published is defined only for *unrooted,
non-clock* trees in BHV space (branch-length orthants). There is no ultrametric/ranked version; Gavryushkin & Drummond
supply the space, not a sampler, so "PPHMC in the space of ultrametric trees" would be new work. Citation verified: Dinh,
Bilge, Zhang & Matsen, ICML 2017. Related continuous-embedding work (mostly variational, with non-differentiable
decoders handled by gradient estimators): GeoPhy (Mimori & Hamada 2023), Dodonaphy / hyperbolic
embeddings (Macaulay, Darling & Fourment 2023) — all verify.
**Recommendation:** keep HMC-within-Gibbs as the baseline (exact, simple); measure topology mixing
first (switch counts, §G.4.13); if it is the bottleneck, the crossing-HMC route is the one to prototype;
the distance-matrix decoder is better suited to initialisation, proposals or variational inference than to
exact sampling.

### G.4.25 HMC-within-Gibbs revisited (after the HMC deep dive); why "Gibbs"; SciPhy = random-scan MH-within-Gibbs (2026-10-20)

**Why "Gibbs".** Gibbs sampling = update the unknowns in blocks, each from its distribution *given the
others*. "X-within-Gibbs" = keep the block structure but replace each exact conditional draw with any
MCMC move X that preserves that conditional (§G.4.9 proof). No block here is an exact Gibbs draw; the
name records the block-by-block structure.
**Landscape picture.** Each topology $\tau$ is a separate *room* (the notes' §2a.4 calls them "pages");
inside a room the floor is a smooth landscape over node heights + parameters ($-\log\pi$ given $\tau$).
Rooms meet at walls where a branch length is zero (§G.4.24). One iteration: (A) **roll inside the
room** — one HMC/NUTS transition on $(\mathbf h,\theta)$ given $\tau$ (relaunch with fresh momentum, leapfrog
on the engine gradient, accept/reject); (B) **try to step into a neighbouring room at the same spot** —
$K$ MH topology moves with heights and parameters frozen, no momentum, accepted with
$\min(1,\pi(\tau',\mathbf h,\theta)/\pi(\tau,\mathbf h,\theta))$ in height space (× Hastings ratio if asymmetric).
**Where the moves succeed:** a room-change is judged by the neighbour's floor *at the current spot*,
not at its lowest point ⇒ accepted mainly when the heights suit both rooms — near a wall (a short
internal branch). That is the Gibbs zig-zag (§G.4.9) in this picture; PPHMC rolls through walls instead.
**SciPhy/BEAST** is MH-within-Gibbs, *random-scan*: each iteration picks one operator by weight and
applies one MH accept/reject; operators act on overlapping blocks (one node height; all heights scaled;
$r,b,\delta$; $\xi$; up-down = $\lambda$ with heights; narrow/wide exchange, subtree slide, Wilson–Balding =
topology, some jointly with a height) — table in §2a.4. Its ~$10^9$ iterations are many tiny moves. The
hybrid replaces every continuous operator with one joint NUTS transition and keeps the topology ones.
**Design knobs:** $K$ (topology moves per HMC step) balances cost — an HMC step ≈ tens of gradients
(≈0.5 s each at $k$=166, unmeasured) vs a topology move ≈ one likelihood (≈0.2 s; far less with partial
re-pruning of the root-ward path); which topology operators (narrow exchange local, subtree slide,
Wilson–Balding for big jumps; proposals focused near the liver clade are legal with Hastings); joint
topology + local-height moves to soften the zig-zag; adaptation frozen after warm-up; node labels
persistent; diagnostics as §G.4.13 (split $\hat R$ on the monophyly indicator, switch counts, chains from
one- and two-founder starts).

### G.4.26 Betancourt §4.1 (energy levels) — the two takeaways (2026-10-20)

(1) **Each transition has two jobs that can fail separately:** explore *within* an energy level (the
swing; efficiency depends on how round the level sets are and how long you swing — §4.2/§4.3) and move
*between* levels (the relaunch). Formally $\pi(q,p)=\pi(\theta_E\mid E)\,\pi(E)$: microcanonical × marginal energy.
(2) **The relaunch changes the energy by a limited amount** — at relaunch $V(q)$ is fixed and only the
kinetic part is redrawn, so the budget takes random-walk steps of size ≈ spread of $K$ ($\sqrt{D/2}$ for a
$D$-dim Gaussian momentum). If the posterior needs a much wider range of budgets (heavy tails), many
transitions are needed to reach them and the tails are under-explored. Diagnostic: **E-BFMI** = energy
change between successive transitions vs the spread of energies, $\sum(E_n-E_{n-1})^2/\sum(E_n-\bar E)^2$;
Betancourt: below ≈0.3 is a problem.
**Probe (2026-10-20, scratch, leapfrog + accept/reject):** Gaussian $D$=10 / 100 → E-BFMI 1.02 / 1.03
(healthy); Student-t, $D$=10, $\nu$=5 → 0.72, $\nu$=2 → 0.51 — falls as tails get heavier. For us, candidates
for heavy tails: weakly identified parameters ($b,\delta$ with broad priors; spreads of $r_z$ or $\alpha_c$).

### G.4.27 Betancourt §4.2.1 — the mass matrix $M$ (Euclidean–Gaussian kinetic energy) (2026-10-20)

**Formulae.** $\pi(p\mid q)=\mathcal N(0,M)$, $K=\tfrac12p^\top M^{-1}p$ (+const); Hamilton then gives $\dot q=M^{-1}p$,
$\dot p=-\partial V/\partial q$. Equivalent to identity-mass HMC on rescaled/rotated coordinates $q'=\sqrt M\,q$,
$p'=\sqrt{M^{-1}}\,p$. Best choice: $M^{-1}$ = posterior covariance; estimated in warm-up windows, then frozen.
**Swing picture — "tune every swing to the same rhythm".** A seat on an arc of width $s$
($V=q^2/2s^2$) with mass $m$ swings with period $2\pi s\sqrt m$. With unit mass a narrow arc ($s$=1) swings
in 6.3 and a wide one ($s$=20) in 126 time units: the step size must be small enough for the fastest
swing and the trajectory long enough for the slowest ⇒ cost ∝ width ratio. Mass $m=1/s^2$ (i.e.
$M^{-1}=s^2$) gives every arc period $2\pi$ ⇒ one step size and one trajectory length fit all.
Equivalently: rescale each coordinate by its posterior SD so the valley is round.
**Diagonal vs dense.** Diagonal $M$ rescales axes (fixes different widths); a *tilted* ridge needs
rotation ⇒ dense $M$ (full covariance), $D(D+1)/2$ entries (≈80,000 at $D$=400) to estimate in warm-up.
**Probe (2026-10-20, scratch, 2-D Gaussians, gradients per independent draw):** widths 20 vs 1 —
identity 46.7, diagonal $M^{-1}$=variances **1.3**; ridge (correlation 0.995) — identity 37.3, diagonal
39.4 (no help), dense $M^{-1}$=covariance **1.0**.
**Limits:** one global $M$ cannot fix curvature that changes from place to place (funnel, §G.4.14) ⇒
reparameterise (or Riemannian HMC, §4.2.2, not planned).
**For us.** Node coordinates have very different widths (early, well-recorded vs late, weak) ⇒ at least
diagonal; the rate–time ridge ($\Lambda_T$, $r_z$ vs node times) is a tilted ridge ⇒ dense, or dense in a
block, or a reparameterisation along the ridge. Initial $M$ from the Laplace Hessian at the MAP (method A,
§G.4.5; autodiff Hessian is cheap at $D$≈400), refined in warm-up, frozen before sampling (and kept fixed
across topology moves, §G.4.25). **Readout:** the adapted $M^{-1}$ diagonal is each coordinate's
estimated posterior variance — a direct look at which node dates/parameters the data pin down.
**Figure** (`analyses/2026-10_likelihood-engine/figures/fig_hmc_mass_matrix.png`, `src/19_fig_mass_matrix.py`):
(a–c) elongated valley, 20 steps each — $M=I$ step 0.90 travels 8.5 along the wide axis; diagonal $M$ step
0.90 travels 33.3 (sweeps the valley); (c) same run in units of SD = a round valley. (d–f) ridge
(correlation 0.98) — diagonal $M$ step 0.13 travels 2.1 along the ridge; dense $M$ step 0.90 travels 4.9;
(f) whitened = round. (g–h) warm-up on an 8-D posterior (widths 0.25–6): five windows (25/50/100/200/400),
$M^{-1}\leftarrow$ regularised window variance, step size 0.23 → 0.85; adapted widths within ≈10% of truth.
⚠ **Trap found while building it (teaching-relevant):** with $M$ learned, every coordinate swings at the
same rhythm, so a *fixed* trajectory of 10 steps came to almost exactly one full swing and returned near
its start — the widest coordinate's sampling SD was 1.91 against a true 6. Jittering the length (4–15
steps) fixed it (5.97). Same periodicity trap as $T=\pi$ in §G.4.18; it is why NUTS chooses the length per
trajectory (§4.3) — and a good $M$ makes the trap *more* likely, not less.
**Justin's questions, answered (2026-10-20).** (1) *Is $M$ a normalisation?* Yes — it is equivalent to measuring
every coordinate in units of its posterior SD (diagonal) and also decorrelating (dense): z-scoring /
whitening, as one standardises predictors before a regression. (2) *How does mass fit the physics?* Two
corrections to everyday intuition: (a) **in HMC the slope's pull does not scale with mass** (real gravity
does, which is why a real pendulum's period ignores mass); the force is $-\partial V/\partial q$, fixed by the
posterior, so mass is pure inertia: lighter ⇒ accelerates *more* on the same slope. Better picture:
**a cart on a spring** — a wide posterior is a soft spring (stiffness $1/s^2$), a narrow one a stiff spring;
period $2\pi s\sqrt m$. (b) **The relaunch gives every coordinate the same typical energy whatever its
mass** ($p\sim\mathcal N(0,m)$ ⇒ $K=p^2/2m\sim\tfrac12\chi^2_1$, mean ½); lighter ⇒ that energy buys more speed.
(c) **Mass does not change how far a coordinate swings** (reach ≈ $s\sqrt{2H}$, set by energy and posterior
width) — only how fast. Check ($s$=20, 10⁶ draws): mass 1 → mean $K$ 0.500, launch speed 0.67, reach 23.5,
period 126, time to cross 31; mass $1/s^2$ → $K$ 0.501, speed 13.5, reach 23.6, period 6.3, time to cross 1.6.
So making the wide coordinate light does not let it go *further* — it lets it get *across* its range within a
trajectory whose length (steps × step size) is dictated by the fastest coordinate.

### G.4.28 Betancourt §4.3 — how long to swing; No-U-Turn; tree depth (2026-10-20)

**Claim.** Too short a trajectory wastes HMC's coherent motion (a random walk again: $T$=0.3 → ≈44
transitions per independent draw, §G.4.18); too long returns toward explored ground (half swing → mirror
image, full swing → back to the start: the §G.4.18 $T=\pi$ trap and the §G.4.27 fixed-length trap) and
wastes gradients. Optimum ≈ the first pass across the level set, "until it starts coming back".
**No single length works,** because the swing time depends on the energy unless the landscape is a
perfect spring: $\pi_\beta\propto e^{-|q|^\beta}$ gives $T_{\rm opt}\propto H^{(2-\beta)/2\beta}$ — constant only for the Gaussian
($\beta$=2); heavier tails ⇒ high-energy swings into the tails take longer. Check: swing period at energy
0.5 / 2 / 8 / 32 — spring 6.28 throughout; constant slope ($V=|q|$, $\beta$=1) 4 / 8 / 16 / 32. In many
dimensions, imperfect $M$ adds further variation across directions.
**No-U-Turn criterion (Hoffman & Gelman 2014):** grow the trajectory (doubling, forwards or backwards at
random) until the momentum at each end points back toward the other end,
$p_+\cdot(q_+-q_-)<0$ and $p_-\cdot(q_--q_+)<0$ — the swing has stopped spreading out and started folding
back. Check (1-D spring, forward-only exact flow, 20,000 starts): stops at median **1.57 = ¼ of a full
swing** (10–90%: 0.31–2.83) — exactly the flow time that gives independent Gaussian draws (§G.4.18). One
point is then drawn from along the trajectory (weights ∝ $e^{-H}$), not necessarily the endpoint; the
doubling + subtree checks keep it reversible (Appendix A; the library's job).
**Diagnostic — tree depth.** Depth $j$ ⇒ up to $2^j$ leapfrog steps (gradients) per iteration; libraries cap
it (typically 10 ⇒ 1,023). *Hitting the cap* = the trajectory never U-turned within budget: a very
elongated or poorly scaled direction (bad $M$, the rate–time ridge, a flat weakly identified parameter).
Average steps per iteration is the cost line in every run estimate (the "≈64 gradients" assumed in
§G.4.3 ≈ depth 6). For us: trajectories starting at high energy (tails, late nodes) will run longer — NUTS
adapts per trajectory.
**One clock for all coordinates (Justin's question).** A trajectory is one path in the joint space: one
step size, one number of steps, one stopping decision — the U-turn test is a dot product over *all*
coordinates. Directions cannot stop separately (that would no longer be Hamiltonian motion, and
reversibility would break). Check, posterior SDs 10 and 1, 5,000 starts: **without $M$** the shared stop
(median 8.7) caught the wide coordinate after only 0.14 of its swing while the narrow one had done 1.38
full swings — right for neither; **with diagonal $M$** (shared stop median 2.10) both were at 0.33 of a
swing. ⇒ $M$ is what makes one shared stopping time suit every direction. (Splitting the continuous block
into separately-run HMC blocks is legal — Gibbs again — but loses joint moves along correlations.)

### G.4.29 Betancourt §5.1 — the ODE system we integrate, and the leapfrog integrator (2026-10-20)

**The ODE system (what "following the trajectory" means).** State $(q,p)\in\mathbb R^{2D}$; $2D$ coupled
first-order ODEs
$$\frac{dq}{dt}=M^{-1}p,\qquad \frac{dp}{dt}=-\nabla V(q)=\nabla\log\pi(q),$$
initial condition $q(0)$ = current sample, $p(0)\sim\mathcal N(0,M)$ (the relaunch), integrated from $t=0$ to $T$
(chosen by NUTS). Equivalently $D$ second-order ODEs, **Newton's law**: $M\,\ddot q=\nabla\log\pi(q)$ — mass ×
acceleration = force, the force being the gradient of the log posterior. 1-D Gaussian: $\ddot q=-q$ ⇒
circles (closed form). Ours: $\ddot q=M^{-1}\nabla J(q)$ with $\nabla J$ from the engine (Jacobian included) —
≈800 coupled ODEs, no closed form ⇒ numerical integration.
**Why not a generic solver.** Euler (update $q$ and $p$ simultaneously from old values) spirals out:
spring, start energy 0.5, three swings — energy 114 at $\epsilon$=0.3, 3.2 at $\epsilon$=0.1. Errors add coherently.
**Leapfrog** (one gradient per step): $p\leftarrow p-\tfrac\epsilon2\nabla V(q)$; $q\leftarrow q+\epsilon M^{-1}p$; $p\leftarrow p-\tfrac\epsilon2\nabla V(q)$.
Each sub-step changes only one of $q$, $p$, by an amount depending only on the other ⇒ a *shear* ⇒ area
(volume) preserved exactly ⇒ the error cannot accumulate; it follows a slightly different "shadow"
energy contour and wobbles. Checks: worst energy error over three swings 0.011 ($\epsilon$=0.3) / 0.0012
($\epsilon$=0.1) — ∝ $\epsilon^2$; kick-then-drift (no half steps) 0.088 / 0.026 — ∝ $\epsilon$. **Exactly reversible**
(20 steps, flip $p$, 20 steps → back to (1.0, 0.3) to 12 decimals) — needed for §5.2.
**Stability limit and divergences.** On a spring of frequency $\omega$ leapfrog is stable only for $\epsilon\omega<2$
(checked: $\epsilon$=1.9 bounded, worst error 0.45; $\epsilon$=2.1 → energy error $2\times10^{12}$ in 24 steps). In a posterior
whose stiffness varies, a step fine in the bulk can exceed the limit in a sharply curved region (funnel
neck, the $\Gamma_T\approx0$ edge) ⇒ the numerical trajectory explodes = a **divergence**; easy to detect, and a
sign the region is not being explored.
**Figure** (`analyses/2026-10_likelihood-engine/figures/fig_hmc_leapfrog.png`, `src/20_fig_leapfrog.py`) — built because
Justin asked *where* $\epsilon$ is applied: (a) one step at $\epsilon$=0.6 from (1.2, −0.8): half kick $\Delta p=(\epsilon/2)\cdot$force$(q)$
= 0.3 × (−1.20) = −0.36; drift $\Delta q=\epsilon\cdot$velocity = 0.6 × (−1.16) = −0.70; half kick at the new $q$ = 0.3 ×
(−0.50) = −0.15 ⇒ end (0.504, −1.311) vs exact (0.539, −1.338); (b) the same time $T$=1.8 as 3 steps of 0.6 vs 9
of 0.2 (steps = $T/\epsilon$, one gradient each); (c–d) Euler spiral vs leapfrog loop, energy 0.5→114 vs a band
(zoom inset); (e) $\epsilon$=1.9 bounded vs 2.1 exploding; (f) one $\epsilon$=0.5 tuned for a gentle side (frequency 1)
diverges on entering a stiff side (frequency 5, limit 0.4): energy 1.9 → 15.6 → 38.7 at the first entry.
**Where $\epsilon$ appears:** it multiplies every update — half of it scales each kick, all of it scales the drift — so
it is the *duration* of one step; the number of steps for a trajectory of time $T$ is $T/\epsilon$.

### G.4.30 Betancourt §5.2 — correcting the integrator's error exactly (accept/reject with a momentum flip) (2026-10-20)

**Problem.** Leapfrog ends on a slightly wrong energy ($H_1\ne H_0$), so its endpoints are not exactly
distributed as $e^{-H}$. Check (1-D standard normal, $\epsilon$=1.2, 1–3 steps, 2×10⁵ transitions): sample SD
**1.248** without correction, **1.008** with it (truth 1).
**Fix = treat the trajectory as an MH proposal on phase space.** Target $\pi(q,p)\propto e^{-H}$, so the target
ratio is $e^{H_0-H_1}$. MH also needs "how likely the reverse proposal is": a forward-only deterministic
map can never propose going back ⇒ acceptance 0. Flipping the momentum at the end makes the proposal
its own inverse — by leapfrog's exact reversibility (§G.4.29), integrating from $(q_L,-p_L)$ returns
$(q_0,-p_0)$ — so forward and reverse proposals are equally certain and cancel; volume preservation
removes any Jacobian. Result:
$$a=\min\big(1,\ e^{H(q_0,p_0)-H(q_L,-p_L)}\big)=\min(1,\ e^{-\Delta H}),$$
($K(-p)=K(p)$). The flip is bookkeeping — the momentum is discarded anyway. Swing picture: a film of a
leapfrog swing played backwards is another leapfrog swing ⇒ A→B as likely as B→A.
**Why acceptance stays high:** the energy error is a bounded wobble (shadow energy), ∝ $\epsilon^2$ per unit
time and growing like $\sqrt D$ across dimensions. Checks (100-D Gaussian, ~1 time unit): $\epsilon$ 0.05 / 0.1 / 0.2
/ 0.3 / 0.4 → acceptance 0.998 / 0.991 / 0.966 / 0.916 / 0.851, typical |ΔH| 0.004 / 0.014 / 0.057 / 0.148 /
0.253; at $\epsilon$=0.2, SD of ΔH 0.027 / 0.085 / 0.271 for $D$ = 10 / 100 / 1,000. Keeping acceptance fixed
therefore needs $\epsilon\propto D^{-1/4}$ — the origin of HMC's $D^{1/4}$ scaling (§G.4.15).
**Better: use the whole trajectory.** Choose one point from all points of the trajectory (built forwards and
backwards) with probability ∝ $e^{-H}$ (multinomial; Appendix A) — automatically favours points with
small energy error; this is what NUTS/Stan do ("one point per trajectory, not necessarily the end").
**Dashboard:** the *acceptance statistic* = average of $\min(1,e^{-\Delta H})$ (over the trajectory, for NUTS);
low ⇒ $\epsilon$ too large; ≈1 ⇒ $\epsilon$ needlessly small (wasted gradients); a divergence = an enormous ΔH (Stan
flags ΔH > 1000). A rejection repeats the current sample. **For us:** ΔH needs $J$ at the endpoint, which
the engine's value-and-gradient call returns at no extra cost.

### G.4.31 Why $e^{-\Delta H}$ is not a preference for low energy; how NUTS picks one point from the trajectory (2026-10-20)

**$e^{-H}$ is the target density of a phase-space state** (§3.2), so $e^{-\Delta H}$ is just the target's ratio
new/old. The accept rule is MH's standard *bookkeeping*, not a preference: it makes the long-run time spent
in each state proportional to its target probability. Two-state check: A ($H$=1) and B ($H$=1.5), target
time ratio B/A = $e^{-0.5}$ = 0.607; with symmetric proposals, accept A→B w.p. 0.607 and B→A w.p. 1 ⇒ flows
balance exactly at that ratio. Two cautions: (i) "lower $H$" means a more probable *(position, momentum)*
pair — it can be lower $K$ (slower), not a better $q$; it is not a push toward the MAP. (ii) In exact dynamics
every state on a trajectory has the same $H$ ⇒ ratio 1 ⇒ always accept; the rule only bites on leapfrog's
small errors, which it un-does on average.
**NUTS's selection.** (1) Relaunch at $z_0=(q_0,p_0)$. (2) Build the trajectory by doubling: each round pick
forwards or backwards in time at random and extend by as many leapfrog steps as already built (1, 2, 4,
8…); stop at a U-turn, a divergence or the depth cap; if any sub-piece of the new half U-turned on its own,
throw the new half away (keeps the construction symmetric — the same trajectory would have been built
from any of its points). (3) **Pick one state $z$ from the whole list with probability $e^{-H(z)}/\sum_{z'}e^{-H(z')}$**
(multinomial; Stan's variant favours the newer half — "biased progressive sampling", A.3.2 — to push
away from the start). (4) Keep its $q$, drop $p$. Valid because the list does not depend on where in it you
started and the pick is proportional to the target on the list ⇒ sampling the target restricted to the
list (Betancourt A.2.3). The current state is in the list, so "rejection" = re-picking $z_0$ — graceful, not
all-or-nothing. In practice the candidate is updated as halves are added (switch to the new half's
candidate w.p. $w_{\rm new}/(w_{\rm old}+w_{\rm new})$), so the trajectory is never stored.
**Worked example** (1-D spring, $\epsilon$=0.6, 3 steps back + start + 4 forward from (1.2, −0.8), $H_0$=1.040):
energy errors −0.059 … +0.032 ⇒ pick probabilities 0.119–0.131 against uniform 0.125; acceptance statistic
0.992. Swing picture: film the swing forwards and backwards from the relaunch and choose a frame almost
uniformly — the "photo at a random moment", which also avoids the periodicity traps.

### G.4.32 Why the pick is ∝ $e^{-H}$ — the crowd test; what the whole-trajectory pick does and does not buy (2026-10-20)

**Intuition (the crowd test).** Imagine many chains already correctly spread ($q,p$ drawn from the
target). Group each chain with the states of its trajectory; within that list the target says each state
holds probability ∝ $e^{-H}$. A rule that re-picks within the list in proportion to $e^{-H}$ leaves the crowd
exactly as spread as before — so a correct crowd stays correct (that *is* the §2.1 condition). Picking
uniformly over-represents states where leapfrog's energy went up (less probable than they look).
Check (1-D standard normal, 4×10⁵ chains starting exactly at the target, one transition, coarse $\epsilon$=1.2,
4 steps): SD after one transition — pick ∝ $e^{-H}$ **1.002**; uniform pick **1.131**; endpoint with no
correction **1.209** (truth 1). With exact dynamics all $e^{-H}$ are equal ⇒ the pick is uniform ⇒ the
"photo at a random moment".
**Robustness, honestly** (ε = 0.3, one full swing ≈ 21 steps; correlation of successive samples):
endpoint + accept/reject is best at exactly a quarter swing (≈5 steps, ≈0.06) and fails at half / full
swings (−0.99 at 10 steps, +0.999 at 21); the whole-trajectory pick needs ≈¾ swing to decorrelate (0.36
at 10 steps, 0.004 at 21) and then stays near 0 at every longer length. Its value is robustness to not
knowing the right length — which NUTS never knows in advance.
⚠ **Correction to §G.4.31 / my message of the same day:** I said re-picking the current state is
"rarely the outcome" with many candidates. Its chance is roughly 1/(number of states): measured, the
whole-trajectory pick stayed put in 11–64% of transitions vs 0.4–39% rejections for endpoint+MH
(ε 0.2–1.8, quarter-swing trajectories). "Fewer wasted transitions" was overstated; the gains are
exactness and robustness to length (Stan's biased progressive sampling, A.3.2, pushes picks away from
the start to recover efficiency — not shown). Figure:
`analyses/2026-10_likelihood-engine/figures/fig_hmc_nuts_selection.png` (`src/21_fig_nuts_selection.py`).
**"More likely" — in the joint, not in $q$ (Justin's check).** Lower-$H$ states are more probable in the joint
$(q,p)$ distribution by definition, but the pick weights do not track the posterior of $q$: in the 8-state
example the state near the mode ($q$=−0.37, $V$=0.07) has 2.7× the posterior density of the turning point
($q$=1.46, $V$=1.07), yet their pick probabilities differ by only 1.10× (0.131 vs 0.119) — the weights see only
leapfrog's ±0.06 energy *errors*, because along a trajectory $K$ rises exactly where $V$ falls. With exact
dynamics they would be equal. The posterior's preference for $q$ near the mode enters elsewhere: time
along the swing + the mix of budgets from relaunching (head-count × dwell, §G.4.20).
**Second explanation of the $e^{-H}$ pick (2026-10-20, for Justin; no physics).** (1) Toy: target A/B/C =
0.5/0.3/0.2, a correct crowd of 100 (50/30/20), every chain given the list {A,B,C}: pick ∝ target ⇒ 50/30/20
again (each chain simply draws from the target); pick uniformly ⇒ 33/33/33. Restricting to a shorter list
works the same way: draw from *the target restricted to the list*. (2) NUTS: list = the trajectory's states,
target probability of each = $e^{-H}$ ⇒ weights $e^{-H}/\sum e^{-H}$. Exact dynamics ⇒ equal weights ⇒ uniform
(the photo). (3) Importance-sampling view (approximate): leapfrog follows a shadow energy almost exactly;
a uniform pick samples ≈ the shadow target; weight true/shadow ∝ $e^{-H}$ along one trajectory. (4) The
condition: the list must be the same whichever of its states you started from (random-direction doubling
+ discarding halves that U-turn internally) — otherwise the crowd within a list is not spread ∝ target.

### G.4.33 The decisive explanation: the energy error is a function of POSITION, and $e^{-H}$ corrects the $q$-distribution (2026-10-20)

*Justin's objection: whether leapfrog raised or lowered the energy at a state seems unrelated to how
probable its $q$ is — so why prefer lower energy? Answer: it is not unrelated.*
**Spring ($V=q^2/2$, unit mass):** leapfrog exactly conserves a *shadow* energy
$\tilde H=\tfrac12p^2+\tfrac12q^2(1-\epsilon^2/4)$ — the true swing of a slightly **wider, shallower valley**. Hence along
one trajectory $H-H_0=\epsilon^2(q^2-q_0^2)/8$: **purely a function of position.** Checked on the 8-state
trajectory to 4 decimals (e.g. $q$=−0.373: −0.0585 both; $q$=1.464: +0.0316 both). Leapfrog's swing overshoots
in $q$ (turning point 1.464 vs the true 1.442) and passes the mode more slowly — positive error = "further
out than the true swing allows", negative = "nearer the middle".
**So the pick weight is a correction on $q$:** with $\tilde H$ constant along the trajectory,
$e^{-H}\propto e^{-\epsilon^2q^2/8}=\dfrac{\text{true density of }q\ (e^{-q^2/2})}{\text{leapfrog's effective density }(e^{-(1-\epsilon^2/4)q^2/2})}$ —
an importance weight from leapfrog's wider landscape back to the true one. Long-run check (4-step
trajectories, random placement, 6×10⁴ transitions): SD of $q$ — uniform pick **1.045** (ε=0.6) / **1.253**
(ε=1.2), matching the shadow-landscape SD $1/\sqrt{1-\epsilon^2/4}$ = 1.048 / 1.250; $e^{-H}$ pick **0.996 / 0.992**
(truth 1). **No error type is "preferred"; the sign of the error says which way leapfrog's landscape
misrepresents that position.** General posteriors: the shadow energy differs from $H$ by terms in the
gradient and curvature of $V$ (approximate, not exact), same logic — and since $q$ is obtained by dropping $p$
from the $(q,p)$ draws, a correct joint is what makes the $q$-marginal correct.
**Figure** (`analyses/2026-10_likelihood-engine/figures/fig_hmc_shadow.png`, `src/22_fig_shadow.py`, ε = 0.9 for
visibility): leapfrog points lie exactly on the shadow ellipse (shadow energy conserved to 1.7×10⁻¹⁵ over 60
steps) — wider in $q$ (turning point 1.442 → 1.498), lower in $p$ through the middle; the shallower shadow
valley drawn against the true one; $e^{-H}$ at every point equal to $e^{-\epsilon^2(q^2-q_0^2)/8}$ to 2×10⁻¹⁵; long runs: uniform
pick SD 1.117 (shadow SD 1.120), $e^{-H}$ pick 0.996 (truth 1).

### G.4.34 Why not integrate exactly? (2026-10-20)

(1) **For our posterior it is impossible in closed form** — the force is the engine gradient through tree
pruning; nonlinear ODEs like this have no formula (the Gaussian spring is a rare exception; "exact HMC"
exists for Gaussian / truncated-Gaussian targets — Pakman & Paninski 2014, verify). (2) **A very accurate
generic solver (e.g. adaptive Runge–Kutta) is the wrong tool:** many more gradient evaluations per unit
time, and it is neither exactly reversible nor exactly volume-preserving — so $\min(1,e^{-\Delta H})$ would no
longer be the correct MH ratio (it would need the trajectory map's Jacobian determinant, impractical at
$D$≈400), and its error drifts. (3) **Exactness of the sampler does not need exactness of the integrator** —
it needs a reversible, volume-preserving map plus the $e^{-H}$ correction. Leapfrog gives both at one gradient
per step; its inaccuracy shows up only as a slightly lower acceptance, never as bias.

### G.4.35 Betancourt §5.3 — choosing the step size (and why the target acceptance is ≈0.6–0.8) (2026-10-20)

**Trade-off.** For a trajectory of time $T$, cost = $T/\epsilon$ gradients; accuracy falls as $\epsilon$ grows (energy
error ∝ $\epsilon^2$, ∝ $\sqrt D$), so acceptance falls. Too small ⇒ near-perfect acceptance bought with many
gradients; too large ⇒ cheap trajectories that get rejected; near the stability limit the shadow
landscape stops being a closed valley (level sets "open up") ⇒ divergences (§G.4.29).
**Probe (100-D standard normal, trajectory time ~U(0.8,1.6), identity mass, ESS of 5 coordinates;
noisy):** $\epsilon$ 0.05 / 0.1 / 0.2 / 0.3 / 0.4 / 0.5 / 0.6 / 0.7 → mean acceptance 0.998 / 0.991 / 0.963 / 0.915 /
0.843 / 0.765 / 0.651 / 0.541 → effective draws per 100 gradients 2.1 / 5.0 / 8.7 / 12.7 / 18.7 / 15.3 / 21.8 /
16.5. Peak at acceptance ≈0.65–0.85, roughly 10× better than at 0.998. Theory (Gaussian, $D\to\infty$): optimum
≈0.65 (Beskos et al. 2013, verify); Betancourt, Byrne & Girolami 2014 give cost–acceptance bounds ⇒
target 0.6–0.8.
**How it is tuned:** during warm-up, *dual averaging* (Hoffman & Gelman 2014) nudges $\log\epsilon$ up when
recent acceptance is above the target and down when below, converging on the target; frozen for
sampling. Stan's warm-up interleaves this with the mass-matrix windows (§G.4.27): a fast $\epsilon$-only phase,
slow windows that update $M$ (re-tuning $\epsilon$ after each), a final fast $\epsilon$ phase. Defaults: target 0.8
(Stan `adapt_delta`, NumPyro `target_accept_prob`). Higher-order integrators exist but add tuning; leapfrog
is the universal default.
**For us / dashboard:** start at target 0.8. Divergences in a stiff region (Γ_T≈0, funnels) ⇒ raising the
target to 0.9–0.95 shrinks $\epsilon$ (more gradients per trajectory) — acceptable if mild, but persistent
divergences ⇒ reparameterise (§6). An adapted $\epsilon$ that collapses toward 0 = the sampler fighting a stiff
region; read it with the adapted $M$ (§G.4.27) and tree depth (§G.4.28).

### G.4.36 Betancourt §6 — robustness and diagnostics; our dashboard (2026-10-20)

**Claim.** HMC is geometrically ergodic for a wider class of targets than random walks (Livingstone et al.
2016, verify), and the pathologies that break it leave visible fingerprints. **6.1 Heavy tails / poor
kinetic energy → E-BFMI** = $\sum(E_n-E_{n-1})^2/\sum(E_n-\bar E)^2$ (energy change per relaunch vs spread of
energies needed), plus the plot of the two energy histograms; < ≈0.3 problematic (probe §G.4.26: Gaussian
≈1.0, Student-t ν=2 0.51). **6.2 High curvature → divergences**: the integrator explodes where the
landscape is too stiff for $\epsilon$; *any* divergence ⇒ suspicion; mild ⇒ smaller $\epsilon$ (higher target
acceptance), persistent ⇒ change the target (stronger priors) or its representation (non-centred).
**6.3 Limits:** necessary, not sufficient — combine with split $\hat R$ over dispersed chains.
**Probe (2026-10-20, HMC on Neal's funnel, $D$=10, $\epsilon$=0.2, 5–29 steps, 6,000 transitions; divergence =
ΔH > 1000 or blow-up):** centred — acceptance 0.93, **only 3 divergences (0.05%)**, yet P(v<−3) **0.066 vs
0.159** truth (deepest v −4.40); all three started deep in the neck (median v −3.26). Non-centred — 0
divergences, P(v<−3) 0.152, deepest v −10.4. ⇒ **a handful of divergences can mark a large bias**: the
chain mostly avoids the region it cannot integrate, so it rarely gets the chance to diverge there.
**What none of the diagnostics see:** multimodality reached by no chain; slow topology mixing (outside
HMC — use switch counts and $\hat R$ on the monophyly indicator, §G.4.13); model misspecification and A5/A8
overconfidence (§G.4.6); a posterior that is wrong because the model is.

### G.4.37 Implementation decisions: BlackJAX for the continuous block; topology moves ported from BEAST 2 (2026-10-20, session 27)

**Decided (Justin, 2026-10-20).** (1) **BlackJAX** runs the NUTS transition; **our own loop** does the
Gibbs alternation; **ArviZ** computes split $\hat R$, bulk/tail ESS, MCMC-SE and E-BFMI on (chain, draw)
arrays. (2) Topology moves are **ported to numpy on our parent arrays, cross-checked against BEAST 2's
own operators** (called through JPype as a test harness only, the V6 pattern) — narrow exchange first.
**Why not Stan.** Our likelihood would have to be rewritten in Stan and re-validated (V1–V8), and Stan
has no discrete parameters or external Gibbs step, so it could only ever do the fixed-topology toy.
**Why not NumPyro.** Its `HMCGibbs` needs the topology step entirely in JAX; `prepare`'s lcp construction
is numpy. BlackJAX exposes the transition as a function, `kernel(key, state, logdensity_fn, step_size,
inverse_mass_matrix)`, so the hybrid's continuous block is the toy's code unchanged.
**Why not a hand-written NUTS.** U-turn rule, multinomial pick (§G.4.31–33), divergence flag and
windowed adaptation can each fail silently; a widely used implementation is the safer base.
**Where SciPhy's topology moves come from (checked in `tools/sciphy_src`).** SciPhy has none of its own:
its template (`fxtemplates/SciPhy.xml:231–250`) uses BEAST 2 core operators — `Exchange` narrow (weight 15)
and wide (3), `SubtreeSlide` (15), `WilsonBalding` (3) for topology; `Uniform` node height (30), tree
scalers, `UpDownOperator`, rate scalers and `DeltaExchange` on $\xi$ for the rest (these NUTS replaces).
⚠ Reusing them reuses SciPhy's mixing bottleneck (§2a.4): a correct baseline, not a fast one.
**Glue that can fail silently (any library).**
1. After an accepted topology move, BlackJAX's cached log-density and gradient belong to the old $\tau$
   ⇒ re-initialise the state (one gradient), and recompute $x$ from $\mathbf h$ under the new $\tau$.
2. The engine processes internal nodes in `data.internal` order, which `prepare` sets to
   `arange(n, nn)` — assumes child id < parent id. Narrow exchange can make $u$ a child of $p$ with
   ${\rm id}(u)>{\rm id}(p)$ ⇒ wrong likelihood, no error. Fix: compute a post-order per topology and pass it
   in `data.internal` (already data — no recompile); `prepare`'s numpy loop needs the same order.
   The root is hard-coded at `nn - 1` — fine for narrow exchange, not for SubtreeSlide/Wilson–Balding.
3. BlackJAX's stock `window_adaptation` runs NUTS steps only; for the hybrid, tune on the start tree and
   freeze, or build the interleaved warm-up from its dual-averaging and Welford pieces.
4. BEAST auto-tunes operator sizes throughout a run — switch off after warm-up, as for $\epsilon$ and $M$.
**Dashboard sources (§G.4.36).** BlackJAX `NUTSInfo` (checked, v1.7.1): `is_divergent`,
`num_trajectory_expansions` (tree depth), `num_integration_steps`, `acceptance_rate`, `energy`;
`window_adaptation` returns the adapted $\epsilon$ and $M$, per-step warm-up info (`return_all_adapt_info`,
for the $D/2$ drop), and accepts `initial_inverse_mass_matrix` (the Laplace start, method A). ArviZ
(`arviz_stats`): `rhat`, `ess`, `mcse`, `bfmi`. Ours: per-draw derived quantities, monophyly-indicator
switch counts, per-operator acceptance, truth-vs-posterior.
**Environment.** `/data1/choij10/justin/envs/pando-hmc` = clone of `pando-jax` + blackjax 1.7.1 + arviz 1.3.0,
jax 0.11.2 / numpy 2.5.3 / scipy 1.18.1 pinned (`envs/pando-hmc-constraints.txt`). Engine output **bitwise
identical** to `pando-jax` on a probe ($n$=25, $k$=30: 30 per-tape log-likelihoods + 49 time-gradient entries).
`pando-jax` is untouched.

### G.4.38 The sampled density $\log\pi(q)$ for the toy, term by term; what a Jacobian does (2026-10-21, session 27)

**Skeleton.** Bayes in the model's own coordinates: $p(t,\theta\mid D)\propto p(D\mid t,\theta)\,p(t\mid b,\delta,\rho)\,p(\theta)$.
NUTS needs a density over its own unconstrained position $q=(x,\mathbf u)$, $x\in\mathbb R^{n-1}$ (ratio coordinates),
$\mathbf u$ = log-scale parameters; only $\log\pi$ up to an additive constant and its gradient are used (force =
gradient, acceptance = energy *differences*), so $\log p(D)$ and every prior normaliser are dropped. ⚠ They are
needed again for bridge sampling / evidence (method C).
**Likelihood** $\sum_z\ell_z$: tapes conditionally independent given $(t,\theta)$ (⚠ that is the A5/A8 assumption,
§G.4.6). A function of $(t,\theta)$, not a density over them ⇒ **never takes a Jacobian**; evaluated at $t(x)$, $\theta(\mathbf u)$.
**Tree prior** $\sum_v\log p_1(h_v)-(n-1)\log\!\int_0^1p_1$: given $n$ and the founder at height 1, internal heights are iid
from $p_1$ normalised on $(0,1)$, placed on the nodes consistently with $\tau$ (the $x$ coordinates enforce consistency).
A density over **heights**. Matters most where tapes say least (late nodes, §H.9.12's 2.7% of the record).
**Why a Jacobian.** Density = probability per unit length (§G.4.11). If $\theta=g(u)$, the $u$-interval $du$ covers
$|g'(u)|du$ of $\theta$, so $p_u(u)=p_\theta(g(u))\,|g'(u)|$. For $u=\log\Lambda_T$: $|g'|=e^u$, log-Jacobian $=u$.
It attaches **once, to the density being changed** — conventionally written beside the prior, because the likelihood
is not a density over $\theta$.
⭐ **Checked (grid, 2·10⁵ points):** prior $\Lambda_T\sim\mathrm{LogNormal}(\log5.5,1)$ sampled as $u=\log\Lambda_T$. With
the Jacobian, $u$ has mean 1.7047 = $\log5.5$, median $\Lambda_T$ 5.500. **Without it the target is exactly
$\mathcal N(\mu-s^2,s)$**: mean 0.7047, median $\Lambda_T$ **2.023** — a 2.7× ($e^{s^2}$) shift toward small $\Lambda_T$, and the
dashboard cannot see it (the chain samples the wrong density perfectly well).
⚠ **Correction to my own toy sketch (2026-10-20, chat only):** I wrote the parameter part as
$\log p(\theta)+\sum\tilde\theta$. That is right **only** if the prior is stated as a density over $\theta$. If it is stated on the
sampled scale ($\log\Lambda_T\sim\mathcal N$), it is already a density over $u$ and adding $u$ **double-counts** — the
mirror-image error ($+s^2$ bias). ⇒ **Rule: state each prior on the coordinate NUTS samples; then no parameter
Jacobian appears.** The $x$ Jacobian stays, because the tree prior is fixed by the model as a density over heights.
**The $x$ Jacobian** (engine §9). Order internal nodes root-first; $h_v=\sigma(x_v)h_{{\rm pa}(v)}$ depends on $x_v$ and ancestors
only ⇒ $\partial h/\partial x$ triangular ⇒ determinant = product of diagonal $\partial h_v/\partial x_v=h_{{\rm pa}(v)}\,\sigma(x_v)(1-\sigma(x_v))$.
Two factors: $\sigma(1-\sigma)$ = how fast the fraction moves per unit $x$ (0.25 at $x=0$, $\approx e^{-|x|}$ in the tails —
the squashing); $h_{{\rm pa}}$ = the fraction is of the parent's height, so a unit of fraction is $h_{{\rm pa}}$ units of height.
Two-node check: $\det\begin{pmatrix}\sigma'(x_r)&0\\ \sigma'(x_r)\sigma(x_v)&\sigma'(x_v)h_r\end{pmatrix}=\sigma'(x_r)\sigma'(x_v)h_r$. (General case verified on 200 trees, §H.8.7.)
**What it does to the particle:** $\partial_{x_v}[\log\sigma+\log(1-\sigma)]=1-2\sigma(x_v)$ — a pull toward $x_v=0$ that
cancels the squashing: without it, a uniform fraction becomes flat (improper) in $x$ and the particle drifts to
$|x|\to\infty$ (node jammed against its parent or the present). With it, uniform fraction ↔ logistic $x$
(checked: $P(|x|<3)=0.9051$). Each $\log h_{{\rm pa}(v)}$ term pushes parents up (more room below them). ⇒ The landscape
in $x$ is reshaped so time spent in each $x$-region matches the probability of the heights it stands for.
**The toy's target (stage C), priors stated on the sampled scale:**
$$\log\pi(x,u_\Lambda,u_\Gamma)=\sum_z\ell_z\big(t(x),e^{u_\Lambda},e^{u_\Gamma}\big)+\sum_v\log\tilde p_1(h_v)+\sum_v\big[\log h_{{\rm pa}(v)}+\log\sigma(x_v)+\log(1-\sigma(x_v))\big]+\log p(u_\Lambda)+\log p(u_\Gamma)+{\rm const},$$
$\tilde p_1=p_1/\!\int_0^1p_1$. Prior families for $u_\Lambda$, $u_\Gamma$: **open** (Justin).

### G.4.39 The tree prior on node heights: one shared curve, where it comes from, what sets it (2026-10-21, session 27)

**No per-node prior is chosen.** $h_v\in(0,1)$ (fraction of the experiment remaining; founder 1, harvest 0), child below
parent. Under constant-rate birth–death with sampling $\rho$ at harvest, conditioned on $n$ sampled cells and the
founder at height 1, the $n-1$ internal heights are iid from **one** curve, ordered onto the tree uniformly among
orderings consistent with $\tau$ (coalescent point process; Lambert & Stadler — verify). Its CDF is
$G(h)=[s(h)-\rho]/[s(1)-\rho]$, with $s(h)=\rho r/(b\rho+Ke^{-rh})$ = P(a lineage alive at height $h$ leaves ≥1 sampled
descendant), $r=b-\delta$, $K=b(1-\rho)-\delta$; density $\tilde p_1=G'$. Verified in our code: V8a (engine density integrates
to the simulator's `bds_G`, 1.3e-15) and V8⁺ (2,000 fresh forward-simulated trees per cell, worst |z| 2.55).
**Closed-form evaluation (2026-10-21), $n$=210, $b,\delta$ from the library rule $r=\ln(n/\rho)$, $\delta=\theta b$.** Median branching
height: $\rho$=1 → 0.099 / 0.063 ($\theta$=0.3 / 0.6) · $\rho$=0.25 → 0.198 / 0.142 · $\rho$=0.01 → 0.428 / 0.373 · $\rho$=0.0008 →
0.542 / 0.498 (interquartile widths 0.12–0.22). ⭐ **Sparse sampling: nodes cluster near $h^*=\ln((1-\theta)/\rho)/\ln(n/\rho)$**
(matches the median to ≤0.002 at $\rho\le0.01$) — the height at which the whole population was $\approx n/(1-\theta)$ cells: sampled
ancestries stay apart until the population was about the sample's size, then merge fast. Full sampling: heaped near
harvest (most divisions happen when most cells exist). $\rho$ moves the median by 0.34 of the experiment over
0.25→0.0008 ($\approx$15 d at 45 d); $\theta$ by ≤0.06 at fixed $\rho$ — §S3's "$\rho$ dominates $\theta$" seen in the prior itself.
**What data enter.** $n$ — yes (conditioned on; justified by §S3.4). $T$/origin — design. $\tau$ — truth in the toy. $(b,\delta,\rho)$ —
truth in the toy, ⚠ but the simulator set $r=\ln(n/\rho)$, so even "truth" uses $n$. **No edit data** ⇒ no double counting.
For Park: fix from outside information, or hyperprior + joint sampling (edits then inform them through the heights; ≈ one
effective number, §S3.3.4), never a plug-in estimate from the same edits. ⚠ Park's founder is the day-3 bottleneck cell (§H.9.6).

### G.4.40 Why the curve has its shape: $s(h)$, $m(h)$ and the comb (2026-10-21, session 27; figure `fig_tree_prior.png`, `src/23`)

**$s(h)$ rewritten so it can be read.** With $\theta=\delta/b$ (so $b/r=1/(1-\theta)$) the formula of §G.4.39 is
$$\frac1{s(h)}=\frac1{1-\theta}+\Big(\frac1\rho-\frac1{1-\theta}\Big)e^{-rh}.$$
At $h=0$, $1/s=1/\rho$ (a cell at harvest is caught or not). Far back, $1/s\to1/(1-\theta)$ (the family is certain to be
caught if it survives; it survives w.p. $1-\theta$). In between, the excess decays as $e^{-rh}$: each unit of time further
back multiplies the family by $e^{r}$, so the chance capture misses all of it shrinks by that factor. On a log axis $s$ is
a sigmoid from $\rho$ to $1-\theta$, midpoint $h^*$. Fates (fig b): died out $\alpha(h)$ / alive but none caught
$F(1-\rho,h)-\alpha(h)$ / ≥1 sequenced $s(h)=1-F(1-\rho,h)$ (pgf of §S3.3.2; identity checked to $2\times10^{-13}$).
**$m(h)$, the sampled family size given it exists:** $m(h)=\rho e^{rh}/s(h)=1+\frac{\rho}{1-\theta}\big(e^{rh}-1\big)$.
**The comb (fig d).** Draw the tree with tips in order; each internal node sits over the gap between the two neighbouring
tips it joins, so the $n-1$ node heights are $n-1$ "teeth". Cutting at $h$, the teeth taller than $h$ are the boundaries
between height-$h$ families. CPP theorem: teeth are iid. Then a family is a run of tips ended by the first tooth
$>h$ ⇒ run length geometric with mean $1/P(\text{tooth}>h)$; that mean is $m(h)$ ⇒
$$P(\text{tooth}>h)=\frac1{m(h)},\qquad P(\text{tooth}\le h)=1-\frac1{m(h)},\qquad G(h)=\frac{1-1/m(h)}{1-1/m(1)}.$$
(The geometric family-size law of §S3.3.2 is the same geometric — consistency, not a proof of independence.)
Median of the unconditioned tooth: $m=2$ ⇔ $\rho(e^{rh}-1)/(1-\theta)=1$ ⇒ $h\approx h^*$ — why $h^*$ tracks the median.
**Reading the density:** $(n-1)\tilde p_1(h)\,dh$ = expected branch points in $[h,h+dh]$ = rate at which families merge going
back; $1-G(h)=(L(h)-1)/(n-1)$ in expectation, so **the prior is the expected lineages-through-time curve, normalised.**
**Checks in `src/23` (`results/fig_tree_prior_numbers.json`), $n$=210, $\theta$=0.5, $\rho\in\{0.25,0.01,0.0005\}$:** $G$ = simulator
`bds_G` to $6\times10^{-16}$; $\int\tilde p_1=1$ to $5\times10^{-10}$; Monte Carlo $s(h)$ (200,000 families × 11 heights) worst |z| 2.62;
library node heights (20 forward-simulated trees, 4,180 nodes per $\rho$) decile occupancy 0.090–0.109 vs 0.100; medians
curve/library 0.163/0.167, 0.395/0.393, 0.533/0.531. ⚑ $m(1)\approx421=n/(1-\theta)$ for every $\rho$ — an artefact of the
library rule $r=\ln(n/\rho)$, not a law.
**Use as a prior (fig f):** every internal node is scored on the same landscape $\log\tilde p_1(h_v)$; the tree prior is the sum
(87 nats for one $\rho$=0.01 tree, up to the dropped constant); its slope is a pull toward the hump. Where the tapes are
silent the pull wins. The curve does not encode child-below-parent — the topology (the $x$ coordinates) does.
**Justin's reading (2026-10-21, recorded at his request; partly developed in a side conversation that is not in the
session transcript, so this is his summary of it, not a transcript).** (i) At harvest the chance a cell is represented is
just $\rho$; far back, $s(h)$ tends to the lineage's survival probability $1-\theta$; $e^{-rh}$ sets the hand-off between the
two. (ii) $m(h)=\rho e^{rh}/s(h)$ is the clearest form: expected sequenced descendants ($\rho e^{rh}$) divided by the chance
there are any. (iii) The comb: whether each tooth exceeds $h$ is an independent coin with $P=1/m(h)$, so the number of
tips up to and including the first tooth $>h$ is geometric — that run is a height-$h$ family — and the density is
$\tilde p_1=dG/dh$. (iv) Panel e shows how strongly $\rho$ acts: lowering it drives the prior density of branch points near
harvest toward 0 and moves them further back in time (larger $h$). ⚑ Gloss on (iv): recent divisions still happen at the same rate. They join cells that were not sampled, so the sampled tree cannot see them. The prior puts few
branch points near harvest because two *sampled* cells rarely share a recent ancestor when $\rho$ is small. ⇒ On Park,
where mouse $\rho$ is unknown, the late-node dates lean on exactly this term (§G.4.39: $\rho$ moves the median by 0.34 of the
experiment, ≈15 d).

### G.4.41 Parameter priors for the toy: $u_\Lambda=\log\Lambda_T$, $u_\Gamma=\log\Gamma_T$ (2026-10-21, session 27; PROPOSED, not approved)

**What the two parameters are, in the engine.** Expected edits on branch $c$, tape $z$, over $[t_0,t_1]$:
$\mu=r_z\,\Lambda_T\,m_c\,[W(t_1)-W(t_0)]$, $W$ the normalised cumulative rate shape ($W(1)=1$). With $r_z=m_c=1$, $\Lambda_T$ =
**expected edits per tape over the whole experiment, before the $N$=6 cap** (edits/tape). Silencing: survival of a tape
along a root-to-tip path is $e^{-\Gamma_T}$, so $\bar H=1-e^{-\Gamma_T}$ = expected fraction of tip×tape entries silenced at
harvest; $\Gamma_T$ is dimensionless (cumulative hazard), $\Gamma_T\approx\bar H$ for small $\bar H$.
**What the prior must do — the likelihood's shape in $u$.** $\partial\ell/\partial u_\Gamma=\Gamma_T\,\partial\ell/\partial\Gamma_T\to0$ as
$u_\Gamma\to-\infty$: in log coordinates the likelihood flattens to a **shelf** at the zero-silencing value. If the data are
compatible with no silencing, the posterior's left tail in $u_\Gamma$ **is** the prior's left tail — the prior alone stops the
drift (§G.4.38, term 3). $\Lambda_T$ is walled on both sides by the data, not the prior: too small leaves tapes
empty; too large saturates every tip, which unsaturated tip reads contradict (every tip's path has length 1).
Its weak direction is the partial rate–time trade with internal heights (a shared prefix measures $\Lambda_T t_v$), broken by
the tips. ⇒ For $\Lambda_T$ the prior is a backstop (expected, not measured); for $\Gamma_T$ it is load-bearing
whenever silencing is weak.
**Family: Normal on the sampled coordinate** — no Jacobian (§G.4.38 rule); a quadratic bowl in $u$ is the easiest wall for
HMC (the mass matrix fits it); uncertainty about a positive rate is naturally "within a factor of".
**Proposed centres and widths — chosen to cover the library's truths, because SBC will draw truths from this prior:**
$u_\Lambda\sim\mathcal N(\log4,\,0.5)$: centre = geometric mean of the library's $\Lambda_T\in\{2.9,5.5\}$ (both at $|z|=0.64$);
95% interval 1.50–10.7 edits/tape. $u_\Gamma\sim\mathcal N(\log0.06,\,1.0)$: centre ≈ geometric mean of the library's
$\Gamma_T$ range 0.010–0.40 ($\bar H$ 0.01–0.33, ends at $z=-1.79/+1.90$); 95% interval $\bar H$ 0.008–0.35; $P(\bar H>0.5)=0.7\%$.
Readable consequences of the $\Lambda_T$ interval (one tape, $r=1$, Poisson capped at $N$=6): at $\Lambda_T$=1.5 / 4 / 10.7,
saturated at harvest 0.4% / 21% / 96% of tapes, empty 22% / 1.8% / 0.002%, mean realised depth 1.50 / 3.80 / 5.93 sites.
⚠ **Open, for Justin:** (a) the $\bar H=0$ clone has no finite truth in $u_\Gamma$ ⇒ truth-in-interval is undefined there;
use $\bar H\ge0.05$ for the toy and treat $\bar H=0$ as a separate boundary probe. (b) My predicted fingerprint "very broad
prior ⇒ E-BFMI < 0.3" is a guess: a Gaussian on $u$ is a well-conditioned direction and may not trigger it; a
heavy-tailed prior (Cauchy on $u$) is the likelier provocation. (c) The library has only two $\Lambda_T$ values, so SBC needs
fresh decorations at prior draws (editing decoration is 0.05 s/tree at $n$=210, §S4.9). (d) For Park: $\Lambda_T$ may take the
in-vitro clock as an informed prior (§H.9), ⚠ never anchored on $E(45)$=4.88 (per recovered tape, depth-biased); $\Gamma_T$
must not be informed by Park's own missingness (double count).

### G.4.42 Which editing and silencing parameters get priors, and where those priors may come from (2026-10-21, session 27; DISCUSSION, nothing approved)

**The three editing quantities are one product.** $\mu=r_z\,\Lambda_T\,m_c\,\Delta W$: $\Lambda_T$ = level, $r_z$ = per-tape speed,
$W$ = time shape ($W(1)=1$). Multiplying every $r_z$ by $c$ and $\Lambda_T$ by $1/c$ changes nothing ⇒ $\Lambda_T$ means "the average
tape" only through a convention on $r$ (the simulator's $E[r]=1$, §S5). Fixing $\Lambda_T$ and freeing unconstrained $r_z$ is a
legitimate re-parameterisation — the overall level then lives in the $r_z$, and still needs a prior there. ⚠ In a sampler
nothing is "optimised": a quantity is fixed (an assumption), sampled (needs a prior), or plugged in from the same data
(empirical Bayes — understates uncertainty, must be flagged).
**$\Lambda_T$ centred on the average observed edits per tape — two problems.** (i) Not the same quantity: observed depth is capped
at $N$ and averaged over heterogeneous $r_z$, so it sits below $\Lambda_T$ (one tape at $\Lambda_T$=5.5: mean realised 4.79); depth-0
censoring and depth-dependent dropout push the other way (§S3, §S5). (ii) Same data twice. For $\Lambda_T$ this costs little — the
likelihood walls it on both sides (§G.4.41), so a centre from the data is ~one pseudo-observation against $nk$ reads — but it
breaks SBC, which needs the prior fixed before the data. ⇒ Toy: the fixed §G.4.41 prior. Park: an independent centre (the
in-vitro clock, §H.9) or a data-informed centre with a wide $s$ **plus a prior-sensitivity check** (shift the centre by one
prior SD; the posterior should move by a small fraction of its own SD). Width: choose $s$ as a factor ($e^{1.96s}$ either way at
95%) and read it through the prior predictive (fraction of tapes saturated / empty).
**$r_z$: a hierarchical prior, non-centred.** $\log r_z=-\sigma_r^2/2+\sigma_r\eta_z$, $\eta_z\sim\mathcal N(0,1)$ (the simulator's own form,
$E[r]=1$), $\sigma_r$ with a half-normal prior. Needed: a tape saturated (or empty) in every cell has a flat likelihood in $r_z$ ⇒
improper without a prior. Not double counting: the spread across $k$ tapes is learned from the $k$ tapes (partial pooling).
Non-centred because $(\sigma_r,r_z)$ in centred form is Neal's funnel (§G.4.36). Later: a joint prior with $\beta_z$
(corr($r_z$, dropout) −0.33 to −0.63 on Park, §S3) and the closed-locus mixture (§S5).
**The time shape $W$: the editing data cannot see it at all.** ⭐ **Verified (2026-10-21, scratch probe, 12 tips, 5 tapes):**
replacing a constant rate by a burst (levels 3:1 over the two halves) and remapping every node time by $g=W^{-1}$ gives the
**identical** log-likelihood (−507.8042828675 both, difference 0.0e+00); the burst at the original times differs by 52.5 nats
(control). This is §S4's result ($\Lambda$-time is SciPhy's model) seen in the engine: the reads constrain $\Lambda(t_v)$, never $t_v$.
Only calendar-time information breaks the tie — the tree prior (log prior −13.77 vs −11.44 at the two time sets, 2.3 nats on
11 nodes), silencing with an assumed shape (0.30 nats at $\Gamma_T$=0.3), composition epochs, known anchors (day-3 bottleneck,
harvest, Dox windows). ⇒ **A sampled $W$ is decided by its prior and the tree prior, and every date moves with it.** Recommendation:
fix $W$ as an explicit assumption (constant; or the shape implied by the in-vitro clock after a saturation + heterogeneity
fit — ⚠ $A<N$, §H.9) and report dates under both as a sensitivity analysis, rather than sample it. Toy: fixed at truth.
**$\Gamma_T$ from the silencing-event tests — why not as a prior.** (i) Same Park data ⇒ double count. (ii) Different quantity: the
catalogue (§0a) counts heritable losses detectable in clades of ≥4–5 cells, as a share of *missing* entries, at a threshold;
terminal-branch silencing looks like dropout and is invisible to it ⇒ a threshold-dependent lower bound, not $\bar H$. (iii) ⭐ **It
has no power exactly where the prior is load-bearing**: the prior matters on the shelf (§G.4.41) — weak silencing, small
clones — and the catalogue finds **zero events in clones < 20 cells**. It informs large clones, whose likelihood needs no help.
Inflating the variance does not repair this: on the shelf the prior *is* the posterior. ⚠ Also: in a single-clone fit with
$\beta_z$ free, silencing on the clone's stem (a tape lost in every cell — the "clone-wide layer") trades against $\beta_z$.
**Recommended route:** a hierarchical prior across clones, $\log\Gamma_{T,C}=\mu_\Gamma+\sigma_\Gamma\eta_C$ — large clones teach $(\mu_\Gamma,\sigma_\Gamma)$,
small clones borrow — either jointly, or two-stage on *disjoint* clones (fit large clones, their posterior becomes the prior
for the rest). Another arm (Subclone/Initial: different cells, same construct) is an independent source but in vitro, on
a different time scale. **The event tests, variogram (`73`) and ladder (`77`) become posterior predictive checks:** simulate from
the fitted posterior, run the same scripts, compare — their information enters without being counted twice.

### G.4.43 Why MCMC needs a prior even when it is not meant to inform; how weak is safe (2026-10-21, session 27)

**(1) A sampler needs a distribution.** $L(\theta)=p(D\mid\theta)$ is a density over data, not over $\theta$; it need not integrate
to anything finite over $\theta$. The prior makes $L\,p$ a density. "No prior" is a **flat prior in whatever coordinate the
code uses** — still a choice, and coordinate-dependent (§G.4.38: flat in $\Gamma_T$ ≠ flat in $\log\Gamma_T$).
**(2) Properness.** On a likelihood shelf (§G.4.41) a flat prior in $u$ gives infinite mass ⇒ improper posterior. MCMC on an
improper target still prints numbers; chains just never agree (R̂, ESS). With flat-in-$\Gamma_T$ the same shelf is proper
(mass ∝ shelf length in $\Gamma_T$) — the coordinate decides.
**(3) Where the data are strong the prior washes out — computably.** Gaussian likelihood in $u$ with SD $\sigma_L$, prior SD $s$:
posterior mean $=w\,\mu_{\rm prior}+(1-w)\,\hat u$, $w=\sigma_L^2/(\sigma_L^2+s^2)$; posterior SD $=(\sigma_L^{-2}+s^{-2})^{-1/2}$. "Weak" means
$s\gg\sigma_L$, relative to the likelihood, not absolute.
**(4) Where the data are flat the prior IS the answer.** Stylised check (exact arithmetic, step likelihood: flat for $\Gamma_T<0.02$,
zero above — i.e. "data rule out more than ~2% silencing"), prior $u_\Gamma\sim\mathcal N(\log0.06,s)$: posterior median $\Gamma_T$ =
0.018 / 0.013 / 0.0038 / $3.5\times10^{-5}$ at $s$ = 0.5 / 1 / 3 / 10; $P(\bar H<0.001)$ = 0.000 / 0.000 / 0.24 / 0.75. Same data;
a "vaguer" prior reports less silencing, because it puts more mass far out on the shelf. Vague ≠ neutral.
**(5) HMC costs of very wide priors.** Long walks along flat directions (deep trees, many gradients); warm-up starts and
adapts in absurd regions; $e^{u}$ underflow far out; wide hyperpriors (e.g. on $\sigma_r$) make funnels.
**(6) Evidence (bridge sampling, method C).** The marginal likelihood averages $L$ over the prior; widening a prior on a
parameter the data pin lowers the evidence by ≈ log(prior width / posterior width) — arbitrarily (Lindley). Vague priors make
model comparison meaningless.
**(7) SBC** draws truths from the prior: a very wide prior tests calibration on absurd datasets (all tapes full, all silenced).
⇒ **Rule: weakly informative** — exclude only the physically absurd, with the scale stated in readable units; then check
sensitivity. Strongly identified ($\Lambda_T$): weak is fine and checkable. Flat directions ($\Gamma_T$ shelf, all-saturated $r_z$, $W$,
hyperparameters): no setting is neutral, so the choice must be stated and reported.

### G.4.44 The likelihood's situation, parameter by parameter (2026-10-21, session 27; derived from the kernel, one item verified)

**Principle (Justin's quote, agreed with three refinements):** the prior does real work (a) where the data are silent, (b)
**along exact symmetries** — the data constrain a combination, the prior/constraint fixes the coordinate along it, and
(c) for **many individually weak parameters** (pooling). Width still matters for evidence (§G.4.43 (6)) and SBC (7).
**Situations.** *Pinned*: likelihood falls on both sides — weak prior, checkable. *Shelf*: in the sampled coordinate the
likelihood goes level toward one end because the effect becomes invisible (0 silencing; a tape already full) — the prior
sets that tail. ⭐ **A shelf and a boundary maximum are the same thing in two coordinates**: in $\Gamma_T$ the likelihood peaks
against the wall at 0 with finite slope; in $\log\Gamma_T$ that wall is pushed to $-\infty$ and the approach becomes a shelf.
*Exact symmetry (ridge)*: a direction of exactly constant likelihood — fix by constraint or reparameterisation, not by
leaning on a prior. *Soft trade*: correlated, separable with enough data. *Many weak*: per-cell/tape/branch — hierarchical.
*Second-level*: not in the likelihood at all, informed only through the heights. *Discrete plateau*. *Fixed assumption*.
**The parameters** (engine `prm` + tree):
- Node heights $h_v$ ($n-1$): bounded $(0,h_{\rm pa})$; boundary-finite (a zero-length branch is allowed if no edit is needed
  on it); early nodes pinned, **late nodes near-flat** once tapes are full (only the Poisson "no edits here" slope) ⇒ tree prior.
  Exact symmetry with $W$ (verified §G.4.42); soft trade with $\Lambda_T$.
- Topology $\tau$: discrete; **exact plateaus** among genotype-identical cells; prior = BD ranked-tree prior; MH.
- $\Lambda_T$: $(0,\infty)$; pinned both sides by tips (empty / all full). Exact symmetry with the mean of $r$ (convention).
  ⚠ Missing parameter: $\Lambda_{\rm pre}$ fixed 0 (Park ≈1.21 edits/tape) — absorbed into $\Lambda_T$/root height if real.
- $r_z$ ($k$): $(0,\infty)$; usually pinned; **right shelf** for a tape identical-and-full in every cell, **left shelf** for a tape
  missing in every cell (depth-0 censoring explains it); soft trade with $\beta_z$ (slow tape ⇒ more depth-0 ⇒ more missing).
  Many weak ⇒ hierarchical.
- $W$ rate shape ($G-1$ free on a simplex): **exact symmetry with node times** — the reads never see it; only tree prior,
  silencing shape, composition epochs, anchors. ⇒ fixed assumption + sensitivity.
- $\xi$ ($E\times M$, simplex per epoch): frequent symbols pinned (huge counts); **unobserved symbols: boundary maximum at
  $\xi_a=0$ = shelf in $\log\xi_a$**. Over-determined at the population level ⇒ plug-in costs little; Dirichlet otherwise. In
  ENGRAM a time-varying $\xi$ is the science, not a nuisance.
- $\Gamma_T$: $[0,\infty)$; right side falls; **left: boundary maximum / shelf** when silencing is weak. Soft trades: with
  $\alpha,\beta$ (only heritability separates silencing from dropout) and with $r_z\Lambda_T$ (depth-0 censoring is also heritable,
  §S5); stem silencing vs $\beta_z$ in single-clone fits.
- Silencing shape ($\zeta_0$ levels): like $W$ but weaker — identified only through which clade depths lose tapes. Fix.
- $\alpha_c$ ($n$), $\beta_z$ ($k$): logits on $\mathbb R$. **Exact symmetry**: $\alpha+c$, $\beta-c$. Upper side falls steeply (observed
  reads have weight $1-\pi\to0$); lower side approaches a constant (missing entries left to censoring/silencing) — a shelf
  only if that constant is not tiny. $\alpha_c$: $k$ entries each ⇒ many weak ⇒ hierarchical; $\beta_z$: pinned in large
  clones, shared across clones. ⚠ $\alpha_c$ is a cell state, not iid (§H.9).
- $m_c$ (per branch, fixed 1): if freed, exact trade with branch length per branch ⇒ only the tree prior + a relaxed-clock
  hierarchy separate them.
- $b,\delta,\rho$: **not in the likelihood**; second-level, through the heights. ⭐ **Exact ridge, from §G.4.40:**
  $m(h)=1+\frac{\rho b}{r}(e^{rh}-1)$ and $G=[1-1/m(h)]/[1-1/m(1)]$ ⇒ the tree prior depends only on $r=b-\delta$ and
  $\rho b/r=\rho/(1-\theta)$ — three parameters, two combinations (the §S3 "two effective parameters", now as a formula).
- Fixed structure: $N$, $M$, knot positions, $T$, founder at height 1, all tips at harvest.
**⭐ MEASURED 2026-10-21 (profile/slice run, engine README "Session 27"; one simulated clone, $n$=210, $k$=30).** Confirmed:
$\Lambda_T$ pinned (95% width 0.07–0.18 log units; prior shrinkage ≤ 1%); $\Gamma_T$ left shelf at $\bar H$=0 (data exclude $\bar H$ above
2.1% / 0.47% at $\Lambda_T$ 2.9 / 5.5) and pinned at $\bar H$=0.10 (width 0.70 log units); $r_z$, $\beta_z$ pinned for read tapes; $\alpha_c$
"many weak" (width 1.7–2.5 logit units); $\alpha/\beta$ and $\Lambda_T/r$ symmetries exact; **$W$ vs heights exact at $\bar H$=0 and
broken by only ≤ 4.3 nats at $\bar H$=0.10**. ⚠ **Corrections to the list above:** (i) "late nodes near-flat once tapes are
full" — **not seen** at $\Lambda_T\le5.5$ (the late node was better constrained at 5.5); (ii) **new:** a tape never read
(silenced on the founder's stem) leaves its $r_z$ and $\beta_z$ completely free and, under a mean-log-$r$ constraint, its $r_z$
absorbs the overall level — $\Lambda_T$ flat over 1.2–3.5 — so the hierarchical prior on $\log r_z$ is **required**, not optional.
⚠ At $\Lambda_T$=5.5 the profile maximum is 8% above the truth, outside its ±4% half-width (maximisation over 481 nuisance
parameters, or one dataset — untested).

### G.4.45 Prior options for the editing amount $\Lambda_T$ (2026-10-21, session 27; DISCUSSION, nothing chosen)

**What the run says the prior must handle** (§G.4.44 measured): $\Lambda_T$ pinned (95% profile width 0.07–0.18 log units);
the profile is ~2.5–3× wider than the slice (curvature estimate on the 0.15 grid: 0.14–0.20 vs 0.06) ⇒ heights, speeds and
dropout absorb part of a change in $\Lambda_T$, so fixing $\Lambda_T$ would understate their uncertainty; the level is exactly
interchangeable with the mean tape speed, and a never-read tape re-opens that symmetry under a mean constraint.
**Options.** (A) $\log\Lambda_T\sim\mathcal N(\log4,0.5)$ fixed, weakly informative — prior weight ≤ 1% (Gaussian
$w=\sigma_L^2/(\sigma_L^2+s^2)$ with $\sigma_L$ = width/3.92); covers the library; prior predictive 0.4–96% of tapes saturated.
(B) very wide / log-uniform — equally irrelevant for estimation (same evidence), but SBC draws absurd clones and the
evidence (method C) is penalised ≈ log of the extra width. (C) informative from the in-vitro clock — the only option that
would matter when $\Lambda_{\rm pre}$ is added (both put edits on the stem); ⚠ conversion problems (capped, per *recovered*
tape, $A<N$, flask ≠ lung). (D) data-informed centre — unnecessary (A already negligible) and breaks SBC. (E) fix
$\Lambda_T$ — understates height uncertainty (the 2.5–3× above). **Where the level lives:** (F1) $\Lambda_T$ plus a non-centred
hierarchical $\log r_z=-\sigma_r^2/2+\sigma_r\eta_z$ — the prior holds an unread tape; (F2) hard mean-log-$r$ constraint —
**shown to leak** (flat $\Lambda_T$ 1.2–3.5 with one unread tape); (F3) no $\Lambda_T$: $\log(\Lambda_Tr_z)\sim\mathcal N(\mu,\sigma_r)$ with a
hyperprior on $\mu$ — the same model as F1 written as a hierarchical mean.
**F1 + A in practice (2026-10-21).** Sampled: $u_\Lambda=\log\Lambda_T$, $\eta_z$ ($k$), $u_\sigma=\log\sigma_r$; derived $r_z=\exp(-\sigma_r^2/2+\sigma_r\eta_z)$.
Log prior $=-\frac{(u_\Lambda-\log4)^2}{2\cdot0.5^2}-\frac12\sum_z\eta_z^2+\log p(u_\sigma)$, all on sampled coordinates ⇒ no Jacobian. The likelihood
sees only the absolute rates $a_z=\log\Lambda_T+\log r_z$; the split into level and speeds is the prior's. ⇒ $\Lambda_T$ means "the
average tape" and inherits the uncertainty of an average over $k$ tapes, $\approx\sigma_r/\sqrt k$: Park-like panel SD of $\log r$
**0.352** (200,000 simulated tapes; this clone's 30: 0.281) ⇒ **0.064 at $k$=30, 0.027 at $k$=166**, against the profile's
$\sigma_L$ 0.018–0.047 (which had the split fixed by the mean constraint). ⇒ Prediction: under F1 the posterior of $\Lambda_T$ is
wider than the profile suggested — correct, not a defect; dates depend on the $a_z$, not on the split. Non-centred is the safe
default (an unread tape is a weakly-informed group); per-tape widths 0.14–0.47 log units vs $\sigma_r\approx0.35$ say most tapes
are moderately informed, so centred might also work — a geometry choice, same model; decide from divergences/E-BFMI.
Interaction: prior predictive check; contraction (posterior SD / prior SD) per parameter; sensitivity by importance
reweighting the posterior draws with $p'/p$ (PSIS, check $\hat k$) instead of re-running; SBC draws truths from the same prior.
Under F1 the level's prior pull is still small: $w=0.064^2/(0.064^2+0.5^2)=1.6\%$ at $k$=30. **Why $\sigma_r$ and $\eta_z$:** a fixed
$\log r_z\sim\mathcal N(0,1)$ asserts the tape spread (×/÷7 at 95%) instead of learning it; learning $\sigma_r$ from the read tapes
is what informs unread/weakly-read ones (partial pooling). $\eta$ is only a change of coordinates for HMC (non-centred ⇒ no
funnel); centred and non-centred are the same model. Option: drop the $-\sigma_r^2/2$ ⇒ $\Lambda_T$ = the *median* (geometric-mean)
tape and no $\Lambda_T$–$\sigma_r$ coupling; simulator truth then converts as $\Lambda_T\,e^{-\sigma_r^2/2}$. Open (Justin).
⭐ **DECIDED (Justin, 2026-10-21): drop the constant** — $\log r_z=\sigma_r\eta_z$, $\Lambda_T$ = the median tape's expected edits.
(Why the constant gave mean 1: $E[e^X]=e^{m+\sigma^2/2}$ for $X\sim\mathcal N(m,\sigma^2)$, by completing the square; checked by
2·10⁶ draws: mean 1.000 / 1.002 with it at $\sigma$ = 0.35 / 1, 1.063 / 1.651 without.)

### G.4.46 Prior options for the tape-speed spread $\sigma_r$ (2026-10-21, session 27; DISCUSSION)

**Evidence.** Simulator Park-like panel: SD of $\log r$ 0.352 (this clone's 30 tapes 0.281); its truth is a two-class
mixture (closed loci ×0.6, 15%) × lognormal ($s_r$=0.3), so a single lognormal is already an approximation. Profile run:
read tapes pinned to $\sigma_L$ ≈ 0.036–0.12 (widths 0.14–0.47/3.92) ≪ $\sigma_r$ ⇒ tapes individually well measured ⇒ $\sigma_r$ is
learned from the $k$ tapes with relative SE ≈ $1/\sqrt{2(k-1)}$ = 0.13 at $k$=30, 0.055 at 166 (derived approximation; per-tape
noise inflates it slightly) ⇒ a log-scale prior of SD 0.5 pulls by ≈ 6%, SD 1 by ≈ 2%. Boundary: $\sigma_r\to0$ = all tapes
identical; Park clearly is not (per-tape depth 1.33–5.54 on Mouse3; $A<N$).
**Options.** (A) half-normal on $\sigma_r$ — standard weakly informative, allows "no spread", needs the $+\log\sigma_r$ Jacobian
when sampled in log. (B) $\log\sigma_r\sim\mathcal N(\mu,s)$ — no Jacobian, density → 0 at $\sigma_r$=0 (keeps SBC draws and the
sampler away from the zero-spread neck), but excludes "identical tapes" a priori. (C) PC prior: exponential on $\sigma_r$ set by
$P(\sigma_r>U)=\alpha$ — shrinks toward identical tapes unless the data object; Jacobian; mass at 0. (D) half-Cauchy — heavy
tail admits absurd spreads (SBC, E-BFMI). (E) fix $\sigma_r$ — asserts; plug-in double counts (small, the data pin it).
(F) Park: the 166 integrations are **shared by every clone and arm**, so $r_z$ can be one parameter per tape across clones
(pooling across clones), or an independent arm (Initial/Subclone) can supply a per-tape prior — ⚠ in vitro ≠ in vivo.
(G) extensions: a two-class mixture (closed/open loci), or a joint prior on $(\log r_z,\beta_z)$ with a correlation (Park:
corr(rate, dropout) −0.33 to −0.63).
⭐ **DECIDED (Justin, 2026-10-21):** toy uses **(B) $\log\sigma_r\sim\mathcal N(\log0.35,\,0.5)$** (95% 0.13–0.93), non-centred
$\log r_z=\sigma_r\eta_z$. ⚠ SBC must draw tapes from this lognormal, not the simulator's closed-locus mixture (that is a separate
misspecification test). **Scope: one tree at a time** for now — no parameters shared across clones; (F) kept as a possible
later direction, not ruled out.

### G.4.47 Prior options for the silencing exposure $\Gamma_T$ (2026-10-21, session 27; DISCUSSION)

**Evidence (§G.4.44 measured).** $\bar H$=0: left shelf; data exclude $\Gamma_T$ > 0.021 / 0.0048 ($\Lambda_T$ 2.9 / 5.5) and say nothing
below. $\bar H$=0.10: pinned, width 0.70 log units (prior pull ≈ 3% at SD 1). One tree at a time (decided) ⇒ no pooling across
clones, so in a clone with weak or no silencing — and Park's median clone is ~7–8 cells — **the prior alone sets the answer
below the data's edge.** Soft trades: dropout $\alpha,\beta$ (only heritability separates them), depth-0 censoring, unread tapes.
**The decisive property is the prior's density near $\Gamma_T=0$, not its width.** Treating the data edge $w$ as a hard wall:
a prior whose density vanishes at 0 (lognormal) and rises up to $w$ piles the posterior against the wall ("silencing ≈ $w$");
a prior with nonzero density at 0 gives ≈ uniform on $(0,w)$ (median ≈ $w/2$, "silencing below $w$"). Derived, not run.
**Candidates, prior properties only (exact):**
| prior | median $\Gamma_T$ | $P(\Gamma_T<0.0048)$ | $P(\Gamma_T<0.021)$ | 95% upper $\bar H$ | $P(\bar H>0.33)$ | density at 0 |
| (A) $\log\Gamma_T\sim\mathcal N(\log0.06,1)$ | 0.060 | 0.006 | 0.147 | 0.267 | 0.029 | 0 |
| (A2) $\mathcal N(\log0.03,1.5)$ | 0.030 | 0.111 | 0.406 | 0.298 | 0.042 | 0 |
| (B) half-normal on $\Gamma_T$, scale 0.15 | 0.101 | 0.026 | 0.111 | 0.255 | 0.008 | > 0 |
| (E) exponential on $\Gamma_T$, mean 0.1 | 0.069 | 0.047 | 0.189 | 0.259 | 0.018 | > 0 |
| (F) Beta(1,10) on $\bar H$ | ($\bar H$) 0.067 | 0.046 | 0.190 | 0.259 | 0.018 | > 0 |
(E) and (F) are nearly the same prior (Beta(1,$b$) ≈ exponential at small $\bar H$). B/E/F are stated on $\Gamma_T$ or $\bar H$ ⇒ sampled
in $\log\Gamma_T$ they need the Jacobian $+u_\Gamma$; their left tail in $u$ then decays like $e^{u}$ — proper, HMC-friendly.
Also: (C) a natural-scale/softplus coordinate (boundary at 0 ⇒ the V5-type divergences); (D) spike-and-slab or a
$\Gamma_T=0$ vs $>0$ model comparison — answers "is there silencing?" but discrete / slab-width-sensitive (Lindley);
(G) external informative prior (another arm in vitro; or two-stage: large clones' posterior → prior for small ones, which
keeps single-tree fits); (H) fix $\Gamma_T=0$ — misattributes heritable loss to dropout; a sensitivity run only.
**Jacobian for (E), checked.** $p_u(u)=p_\Gamma(e^u)\,e^u$ ⇒ $\log p_u=-e^u/m-\log m+u$. Numerically: integrates to 1.000000; mean $u$
−2.8798 vs −2.8774 from 2·10⁶ exact draws; $P(\Gamma<0.0048)$ 0.0469 vs 0.0464. **Without the $+u$ the target is improper**: its
integral over $u\in(-L,5)$ is 7.1 / 27.1 / 97.1 at $L$ = 10 / 30 / 100 (grows ∝ $L$) — on the silencing shelf the particle would
drift to $-\infty$. With it the left tail decays as $e^u$.
**Over-attribution to silencing (Justin's concern).** The model does not assign events; pruning sums both explanations and
the posterior weighs them. Rough arithmetic (equal technical dropout $\pi$=0.3, silencing only on the clade's stem, median
stem lengths of the run's tree): P(silencing | all $m$ cells of a clade missing) ≈ $s/(s+(1-s)\pi^m)$, $s=1-e^{-\Gamma_T\ell}$ —
at $\Gamma_T$=0.1: **0.05 (single cell, stem 0.16), 0.09 (2), 0.32 (3), 0.64 (5)**; at $\Gamma_T$=0.0048: 0.003 / 0.005 / 0.02 / 0.08.
⇒ a lone missing entry among relatives that have the tape is ~95% dropout *because $\pi\gg s$*; the prior acts only through
$\Gamma_T$, which the data pin wherever silencing is substantive. ⚠ **The real over-attribution risk is misspecification, which
no prior fixes:** heritable *technical* missingness — related cells sharing low expression ($\alpha_c$ is a cell state, §H.9) —
can only be explained by this model as silencing. Defences: a cell-factor / heritable-$\alpha$ model; posterior predictive checks
(`73`/`77`); per-entry P(silenced | data) from the pruning (gradients w.r.t. tip emissions) checked for calibration in
simulation; a negative control fitted to correlated-but-non-heritable dropout. ✓ Partial evidence: in the profile run's
$\bar H$=0 clones (iid dropout + heritable depth-0 censoring) the likelihood's maximum sat at the grid floor $\Gamma_T=10^{-5}$ —
no silencing invented. Not tested: correlated technical dropout.
**Teaching figure `fig_jacobian.png` (`src/26`, numbers `results/fig_jacobian_numbers.json`; 2026-10-22).** Likelihoods are the
profile curves of the 10-21 run (illustrative; profile ≠ marginal). Shelf clone ($\Lambda_T$ 2.9, $\bar H$=0): posterior median $\Gamma_T$
**0.0066 with the Jacobian, 2.3e-8 without** (cut at $u=-30$; keeps falling as the cut moves). Pinned clone ($\Lambda_T$ 5.5,
$\bar H$=0.10): **0.0798 vs 0.0773** — the Jacobian matters where the data are silent. **Shelf, E vs A:** median 0.0066 vs 0.0128,
95% upper 0.023 vs 0.028; E's posterior is highest at 0, A's is 0 at 0. Rough attribution P(silencing | m cells missing
together), m = 1/3/5: shelf **E 0.005/0.037/0.12, A 0.007/0.060/0.19**; data-silent (posterior = prior) **E 0.049/0.27/0.52, A
0.048/0.26/0.52** ⇒ ⭐ the density near 0 matters only where the data cap $\Gamma_T$ from above; where the data say nothing,
attribution is set by the prior's **scale** (means: E 0.1, A 0.099), not its shape. ⇒ the mean $m$ is the real knob for
data-poor clones; smaller $m$ = fewer silencing calls but under-calls real heritable loss. Not a substitute for the
misspecification defences above.
⭐ **DECIDED (Justin, 2026-10-22): the toy includes a no-silencing clone** ($\bar H$=0) as the shelf test.
⚠ **CORRECTION to the table above ("E and F are nearly the same prior"): they are EXACTLY the same prior.** With
$\bar H=1-e^{-\Gamma_T}$, $d\Gamma_T/d\bar H=1/(1-\bar H)$, an exponential of mean $m$ on $\Gamma_T$ becomes
$p(\bar H)=\frac1m(1-\bar H)^{1/m-1}$ = **Beta(1, 1/m)** on $\bar H$ (checked: pdf difference 8.9e-15; quantiles of 2·10⁶ draws match
Beta(1,10) to ≤6e-5). In $u=\log\Gamma_T$ both reduce to $\log p(u)=-\Gamma_T/m+u-\log m$. The table's small differences were
$\Gamma_T$-vs-$\bar H$ thresholds (0.0048 vs 0.0047), not different priors. ⇒ The choice is only of **how to state it** (Beta(1,$b$)
on the readable fraction $\bar H$; exponential on the engine's hazard $\Gamma_T$) and of **how it generalises**: Beta($a$,$b$) with
$a>1$ moves the mode off 0 (silencing "probably present", without the log-normal's zero at 0), $a<1$ spikes at 0; the
exponential's generalisation is Gamma($k$) on $\Gamma_T$. They differ only once $a\ne1$ / $k\ne1$. The remaining real choice is $m$ ($=1/b$).
⭐ **DECIDED (Justin, 2026-10-22): silencing prior for the toy = Beta(1,10) on $\bar H$ ≡ exponential (mean 0.1) on $\Gamma_T$**,
sampled as $\log\Gamma_T$ with the $+u$ Jacobian; revisit after the toy has been run.

### G.4.48 Prior options for cell and tape dropout $\alpha_c$, $\beta_z$ (2026-10-22, session 27; DISCUSSION)

**Model:** $\pi_{cz}=\sigma(\alpha_c+\beta_z)$, $n$ cell offsets + $k$ tape offsets. **Evidence.** Profile run: shift $\alpha+c$/$\beta-c$ exactly
flat; $\alpha_c$ widths 1.7–2.5 logit units ($\sigma_L$ 0.43–0.64, 30 entries/cell) against the simulated spread 0.70 ⇒ a
hierarchical prior shrinks a cell 28–45% toward the mean (Gaussian weight); $\beta_z$ widths 0.66–1.7 ($\sigma_L$ 0.17–0.43, 210
entries/tape) against the simulated spread **1.23** (panel: $s_\beta$=1 plus the closed-locus shift 2 on 15% of tapes; 2·10⁵
tapes) ⇒ shrinkage 2–11%; a never-read tape's $\beta_z$ is flat. Simulated corr($\log r_z$, $\beta_z$) = **−0.30** (closed loci are
slow and poorly read); Park −0.33 to −0.63. Simulated clone: 35% of entries missing, typical tape dropout $\sigma(\bar\beta)$=0.24.
Park: the ladder's per-cell rung (M2) was **negative out of sample on Subclone and Pre-TX** (strict ≥100-tape QC) and
positive on the mice ⇒ per-cell offsets can be pure noise where QC is strict; the cell axis is a QC artefact carrying no
editing information (fig 3); $\alpha_c$ behaves as a heritable cell state (§H.9).
**Where the level lives:** (D1) $\pi=\sigma(\mu+\sigma_\alpha\eta_c+\sigma_\beta\zeta_z)$, non-centred, both offsets mean-zero by prior —
mirrors the tape-speed decision; (D2) hard mean-zero constraint on $\alpha$ — safe here (every cell passes QC, so every $\alpha_c$ is
pinned; the leak needs an unidentified member) but $\beta$ of an unread tape still needs a prior; (D3) drop $\alpha_c$ —
misspecified for the toy (simulator $s_\alpha$=0.7), possibly right for strict-QC arms.
**Spreads:** $\sigma_\beta$ — tapes clearly differ ⇒ log-normal like $\sigma_r$; $\sigma_\alpha$ — "no per-cell variation" is plausible
(M2) ⇒ a prior with mass near 0 (half-normal / exponential on $\sigma_\alpha$, with the Jacobian) lets the model switch the cell
term off. **Level $\mu$:** pinned by $nk$ entries; weak $\mathcal N(0,1.5)$ (typical dropout 5–95%).
**Extensions:** joint prior on $(\log r_z,\beta_z)$ with a correlation; a closed/open mixture for $\beta$; ⭐ a **tree-structured
(OU/Brownian) prior on $\alpha_c$** — gives the model a third explanation for correlated missingness among relatives, the
over-attribution risk of §G.4.47. Identifiable in principle: silencing removes ONE tape in a clade; a heritable $\alpha$ raises
missingness on ALL tapes in a clade.
⭐ **DECIDED (Justin, 2026-10-22): D1** — $\pi_{cz}=\sigma(\mu+\sigma_\alpha\eta_c+\sigma_\beta\zeta_z)$, non-centred; allow $\sigma_\alpha$ near 0.
**Why a log-normal on $\sigma_\alpha$ does not allow it, even though $\eta_c\to0$ would zero the offsets (Justin's question).** (i) A
sampler visits the typical set, not the mode: 210 draws of $\eta_c\sim\mathcal N(0,1)$ sit at radius ≈ $\sqrt{210}$, so every cell
carries an offset of order $\sigma_\alpha$; "all $\eta_c\approx0$" is the mode but has negligible volume. (An *optimiser* would
collapse $\eta\to0$ — the known degeneracy of MAP in hierarchical models.) ⇒ offsets vanish only if $\sigma_\alpha$ does. (ii) Near 0 the
data cannot tell $\sigma_\alpha$=0 from ≈0.2 (each cell is measured to SD ≈0.5 from 30 entries) ⇒ a shelf in $\log\sigma_\alpha$, where the
prior's density at 0 decides — the silencing lesson again. **Checked (normal–normal stand-in, 210 cells, per-cell noise SD
0.5, exact 1-D posterior):** true $\sigma_\alpha$=0 → log-normal $\mathcal N(\log0.5,0.5)$: median **0.148**, 95% [0.082, 0.232] (excludes 0);
exponential (mean 0.5, with Jacobian): median **0.047**, [0.002, 0.156]. True 0.15: 0.194 vs 0.089. True 0.7: **0.627 vs 0.629**
(identical). Prior $P(\sigma_\alpha<0.2)$: 0.033 vs 0.33.
⭐ **DECIDED (Justin, 2026-10-22), dropout priors for the toy:** $\mu\sim\mathcal N(0,1.5)$; $\log\sigma_\beta\sim\mathcal N(\log1,0.5)$; $\sigma_\alpha\sim$
Exponential(mean 0.5), sampled as $\log\sigma_\alpha$ with the $+u$ Jacobian; no ($r,\beta$) correlation, no tree prior on $\alpha$ yet.

### G.4.49 The rate shape $W$ (and the other piecewise shapes) (2026-10-22, session 27; DISCUSSION)

**Structure (engine `make_loglik`/`_cumulative`).** $\lambda_0(t)$ is piecewise constant; the **knot positions are fixed by us**
(passed to `make_loglik`, so changing them recompiles); the **levels** (`rate_levels`, $G$ of them) are inputs, normalised inside
the engine so $W(1)=\int_0^1\lambda_0=1$ ⇒ $G-1$ free shape numbers, the overall scale being $\Lambda_T$. Same structure for the
silencing shape $\zeta_0$ (`sil_knots`, `sil_levels`) and for composition epochs (`comp_knots`).
**Identification (§G.4.42, §G.4.44 measured):** the reads see only $\Lambda(t_v)$ ⇒ $W$ and the node times are exactly
interchangeable (profile flat to 4.6e-7 at $\bar H$=0); broken only by calendar-time information: the tree prior, an assumed
silencing shape (≤4.3 nats over a 20-fold early/late ratio at $\bar H$=0.10), composition knots, and **tips sampled at
different known times** (⭐ heterochronous tips — e.g. Park's Pre-TX cells at day 10 — pin $\Lambda$ at their sampling day; the
standard way serially-sampled phylodynamics identifies rate variation).
**Options.** (W1) fix constant — SciPhy's clock; the toy's truth. (W2) fix an external shape (in-vitro clock, after a
saturation + heterogeneity fit). (W3) a few pieces at design knots with free levels and a prior (e.g. knot at day 10:
flask vs lung) — identified only by the tree prior unless heterochronous tips are present; ⚠ then absorbs any error in
$(b,\delta,\rho)$ (§S4 confound: early shape ↔ $\theta,\rho$). (W4) many pieces + smoothing prior (skyline/GMRF/OU) — prior-dominated.
⭐ **DECIDED (Justin, 2026-10-22): fix $W$ constant for the toy — "for now, not forever".** Justin's view, agreed: the
posterior is *meant* to carry every explanation the data allow, so for Park $W$ should be **sampled** with a prior tightened by
independent calendar data (Pre-TX, in-vitro clock); fixing it hides clock-shape uncertainty and makes date intervals too
narrow if the shape is wrong. Points recorded with it: (i) along an exact symmetry the posterior of $W$ — and the part of
every date's interval it drives — is prior × tree prior, so the W prior must come from real data (a vague one makes the date
interval width arbitrary, §G.4.43) and errors in $(b,\delta,\rho)$ flow into $W$. (ii) ⭐ **Data sources:** in-vitro clock (bulk days
17–45 + single-cell day 10/24) → the in-vitro shape, but only after fitting it through our capped-Poisson + tape-speed model
($A<N$); Pre-TX cells at day 10 → best as **heterochronous tips in the same trees** where they share ClonalBCs with mouse
clones (data, not prior; needs engine extension 3.8), otherwise a prior on $\Lambda(10\,\mathrm d)$. ⚠ **Neither anchors days 10–45
in vivo**, which is exactly where the dissemination dates sit (resolution budget: last quarter = 2.7% of the record) ⇒ the
in-vivo shape stays prior-set; centre it on the in-vitro rate with a stated deviation (e.g. ×/÷1.5) and report the dates'
sensitivity to that deviation. (iii) ⭐ **Sampling idea (untested):** sample node positions in editing time, $\tau_v=W(t_v)$, instead
of calendar time — the likelihood then does not depend on $W$ (exactly, when the silencing shape and composition knots are
constant), and $W$ enters only through the tree prior and its Jacobian, turning the all-nodes collective ridge into one
axis-aligned direction for HMC. (iv) Before Park: a toy stage with $W$ free under an informative prior, to see the ridge and
test (iii); SBC then draws $W$ from its prior.

### G.4.50 ⭐ Sampling node positions in editing time — the idea expanded (2026-10-22, session 27; DESIGN, untested)

**Coordinates.** Editing time $\tau=W(t)\in[0,1]$ (founder 0, harvest 1; $W(1)=1$). Sample node positions as $\tau_v$ (ratio
transform on $1-\tau$, exactly as now) plus the shape's free levels $w$; calendar times are derived per draw,
$t_v=W^{-1}(\tau_v;w)$, by §S4.9's exact two-step inverse (searchsorted + one line).
**Likelihood.** Editing on a branch is $\mu=r_z\Lambda_Tm\,(\tau_{\rm child}-\tau_{\rm parent})$ — no $W$. $W$ re-enters only through
**calendar anchors**: (a) the silencing exposure if silencing runs in calendar time, $G=\Gamma_T[W_\zeta(t_c)-W_\zeta(t_p)]$ with
$t=W^{-1}(\tau)$ (measured coupling: ≤ 4.3 nats over a 20-fold shape change at $\bar H$=0.10); (b) composition knots fixed in
calendar time ($W$ at each knot); (c) tips sampled at known earlier days ($\tau_{\rm tip}=W(t_{\rm tip})$ — e.g. Pre-TX at
day 10). ⇒ **the data inform $W$ only through $W$ evaluated at a few known calendar points**, and that is visible in the code.
(Exact at $\bar H$=0 with constant composition: follows from the verified symmetry, §G.4.42/§G.4.44.)
**Tree prior + Jacobian.** The tree prior is a density over calendar heights $h=1-t$; with $t=W^{-1}(\tau)$, $dt/d\tau=1/\lambda_0(t)$:
$$\log\pi=\ell(\tau,\theta)+\sum_v\Big[\log\tilde p_1\big(1-W^{-1}(\tau_v)\big)-\log\lambda_0\big(W^{-1}(\tau_v)\big)\Big]+\log\Big|\tfrac{\partial(1-\tau)}{\partial x}\Big|+\log p(w)+\dots$$
(the second term inside the sum is the Jacobian: where editing is fast, a unit of $\tau$ covers little calendar time, so it
holds less prior mass).
**What it buys.** (1) Geometry: in calendar coordinates a change in $w$ must be matched by all ~209 node heights at once
(a collective ridge a diagonal mass matrix cannot follow); in editing time $w$ moves alone, the $x_\tau$ are pinned by the
reads, and the two talk only through the (weak, smooth) tree prior and the anchors. (2) ⭐ Reporting: a date is
$t_v=W^{-1}(\tau_v)$, so its uncertainty splits by the law of total variance,
$\mathrm{Var}(t_v)=\underbrace{E_W[\mathrm{Var}(t_v\mid W)]}_{\text{recording}}+\underbrace{\mathrm{Var}_W(E[t_v\mid W])}_{\text{clock shape}}$ — "the tapes place the founder at
editing time $\tau$ ± (data); converting to a day needs the in-vivo clock, which adds ± (prior)". A direct answer to the frozen-clock question.
(3) Transparency: which data identify the clock is a short list of anchors.
**Costs / caveats.** Engine refactor: editing must take $\tau$ while silencing (and composition) take calendar $t$ — pass two
time arrays, or make knot positions traced inputs; re-run V3/V5. ⚠ A **zero-rate window** ($\lambda_0=0$, e.g. Dox-off in ENGRAM)
makes $W$ non-invertible: nodes inside it share one $\tau$, so their calendar position needs its own coordinate (Park's
recorder is constitutive — no such window). ⚠ $W^{-1}$ has kinks at the knots ⇒ the tree prior is non-smooth in $\tau$ there
(possible divergences; a smooth shape would remove them). ⚠ The tree prior still couples all nodes to $w$ collectively; the
claim that this is weak enough is **untested** ⇒ a toy stage comparing calendar vs editing-time coordinates (ESS per gradient
on $w$ and on dates, divergences, tree depth) before Park. $\Lambda_{\rm pre}$ (pre-founder edits) is a constant offset in $\tau$ — no conflict.
**Park sketch.** Knots at design days (day 10 transplant; possibly day 3, the clonal bottleneck = founder); in-vitro piece's
prior from the in-vitro clock fitted through our capped model; in-vivo piece centred on it with a stated deviation; Pre-TX
cells as day-10 tips where they share a ClonalBC. Days 10–45 stay prior-set — the variance split in (2) shows how much.
⭐ **Recorded at Justin's request (2026-10-22): the editing-time framing is liked, not yet fully understood — return to it
after the toy.**

### G.4.51 Prior options for the composition $\xi$ (2026-10-22, session 27; DISCUSSION)

**SciPhy** (`fxtemplates/SciPhy.xml:184–212`): `editProbabilities` estimated (13 edits in their template), prior
**Dirichlet($\alpha$=1.5 each)**, moved by a DeltaExchange operator; their validation drew $f\sim$ Dirichlet(1.5) and inferred with
the same prior (§S3 Session 3 read).
**Dirichlet in one line:** a distribution over probability vectors, density $\propto\prod_i\xi_i^{\alpha_i-1}$; mean $\xi_i=\alpha_i/\sum\alpha$;
$A=\sum\alpha$ = concentration (how many pseudo-writes the prior is worth); $\alpha_i=1$ ⇒ uniform over the simplex; $\alpha_i>1$ ⇒ pulls
toward equal; $\alpha_i<1$ ⇒ sparse. Conjugate to counts: with $n_i$ observed writes, posterior Dirichlet($\alpha_i+n_i$), mean
$(\alpha_i+n_i)/(A+\sum n)$.
**How much one clone says (simulated toy clone, $n$=210, $k$=30; distinct observed writes = distinct (tape, prefix) nodes):**
2,854 / 4,461 writes at $\Lambda_T$ 2.9 / 5.5 over **113** symbols with $\xi>0$ ($q$=0.0166, top 10 symbols carry 29%); median
19 / 32 writes per symbol; **14 symbols with ≤ 2 writes** ⇒ per clone, common symbols are pinned to ~±20%, rare ones are not.
Population level (all of Park): ~10⁶ writes ⇒ over-determined.
**Why it matters:** $\xi$ prices homoplasy — a shared *rare* symbol is strong evidence of shared ancestry. Over-estimating a rare
$\xi_i$ under-weights that evidence; under-estimating over-weights it. A symmetric Dirichlet(1.5) over ~100 symbols pulls rare
symbols up and common ones down. **Measured on the toy clone (conjugate approximation, observed writes as counts):** $q$ 0.0166 →
0.0156 / 0.0154 (−6 to −7%; the limit $1/M$=0.0089 is never approached at these counts) but the **rarest symbol's $\xi$ is inflated
7.1× / 2.8×** (1.16e-4 → 8.3e-4 / 3.2e-4) ⇒ a shared rare symbol is treated as 3–7× more likely to be homoplasy than it is.
⚠ Not conjugate in our likelihood: histories that write a shared symbol twice (once in each child lineage) carry $\xi_s^2$ —
the homoplasy channel — so $\xi$ does not factor out of the pruning exactly.
**Options.** (C1) fix at an external estimate — **leave-this-clone-out pooled counts** (no double counting; ~10⁶ writes ⇒ effectively
exact), with a small pseudo-count so artefact/unseen symbols are not $\xi=0$ (the engine floors $\log\xi$ at log 1e-300 ≈ −691
nats — a read with such a symbol would dominate the likelihood). (C2) sample per clone under a symmetric Dirichlet (SciPhy) —
~100 weakly-informed dimensions, biases $q$ down. (C3) sample per clone under Dirichlet($\kappa\hat\xi$) centred on the pooled
estimate, $\kappa$ = pseudo-writes the pool is worth — allows clone-specific composition. (C4) mechanics for C2/C3 in HMC:
softmax / stick-breaking coordinates + Jacobian, or a logistic-normal stated on the logits.
⚠ ENGRAM: a time-varying signal composition $p_a(t)$ is the *science*, not a nuisance — its prior is a separate discussion.
⭐ **DECIDED (Justin, 2026-10-22):** toy fixes $\xi$ at truth; Park C1 (leave-clone-out pooled + pseudo-count). ⚠ **Justin: the
composition will be one of the method's core functionalities (ENGRAM signal) — revisit in depth later.**

### G.4.52 The tree-prior parameters $b,\delta,\rho$ — in light of the clock-shape and branching-time discussions (2026-10-22; DISCUSSION)

**What they do.** They do not enter the likelihood; they set the branching-time curve $\tilde p_1$ that every node height is
scored on (§G.4.39–40). By the exact ridge (§G.4.44), the curve depends on two combinations only: the net growth
$r=b-\delta$ (per experiment) and $c=\rho b/r=\rho/(1-\theta)$, via $m(h)=1+c(e^{rh}-1)$, $G(h)=[1-1/m(h)]/[1-1/m(1)]$. Readable
re-coordinates: **$h^*=\ln(1/c)/r$ = where the hump sits** (≈ the median branching height; where the population was about the
sample's size) and **$r$ = how sharp it is** (width ∝ 1/r). Putting priors on $(b,\delta,\rho)$ = being unsure where the hump is
⇒ the branching-time prior becomes a mixture of humps ⇒ wider prior support for late nodes, which the tapes barely inform.
**⭐ Link to the clock shape (§G.4.42, §G.4.49–50).** The reads fix editing times $\tau_v$; the tree prior is the only thing that
places them in calendar time (besides anchors). If $W$ AND $(r,c)$ are both free, nothing in one clone ties calendar time
down: a different clock plus a different hump explains the same $\tau$'s. ⇒ **calendar time must be anchored by one of:** a
fixed/informed $W$; informed $(r,c)$; or data anchors (day-10 tips). One clone's reads cannot learn both $W$ and $(r,c)$.
**What informs $(r,c)$ besides priors.** (i) The heights (second-level): mainly the hump's location $h^*$ — §S3.4's "one effective
number"; its width $1/r$ more weakly (expected, not measured). (ii) ⭐ **The clone size $n$**: the tree prior *conditions* on $n$,
discarding what $n$ says about growth. For a single founder, $n\mid(\ge1$ sampled$)$ is **geometric with mean $m(1)$** (§S3.3.2,
verified closed form) ⇒ $L(m)\approx m^{-1}e^{-n/m}$; under a flat prior on $\log m$ this is exactly $\log m(1)=\log n-\log V$, $V\sim$ Exp(1)
⇒ **median $\log n+0.37$, SD $\pi/\sqrt6=1.28$** (derived; Laplace's ±1 understates it), i.e. $r+\log c\approx\log n$ to about ±1.3 —
the clone's size says its population was within a factor ~$e^{1.3}\approx3.6$ of $n/c$. Adding $p(n\mid r,c)$ reinstates that information without double counting. ⚠ §S3.4: clone
sizes ACROSS clones are not one homogeneous BD (heavy tails) — fine here, since each clone gets its own $(r,c)$ (one tree at a time).
**External facts (Park).** $\rho$: Initial ≤ 0.24, Subclone 0.1–0.3, mice unknown (standing ask: viable cells per organ); nominal
values overstate effective $\rho$ 4–16× (SciPhy). $\theta$: 0.46–0.60 from the in-vitro pool's realised doubling (55.5 h) vs H1299's
intrinsic 22–30 h; in vivo unknown. Founder = the day-3 bottleneck cell ⇒ the clone's experiment is days 3–45 (§H.9.6).
**Options.** (T1) fix at point values (toy: truth) — ⚠ wrong $\rho$ moves late dates (median shifts 0.34 of the experiment
≈ 15 d over $\rho$ 0.25→0.0008) and, with $W$ free, flows into $W$. (T2) ⭐ sample the identifiable pair ($\log r$, $\log c$) or
($h^*$, $\log r$), with priors from external $\rho$/$\theta$ and the clone-size term — no flat direction. (T3) sample all three
(BEAST-style) — one exact ridge set only by the priors; HMC wastes effort on it and the individual values are prior-driven.
(T4) pool across clones — out of scope (one tree at a time).
⭐ **Justin leans T2 (2026-10-22).**
⚑ **How SciPhy does it (checked 2026-10-23 in `tools/sciphy_src`).** Node times are sampled jointly with the topology in BEAST 2
(a timed tree; heights are state variables). Tree prior in the shipped multi-tape analysis
(`examples/multiple_bcodes/analysis/typewriter_model_multiple_alignments.xml:6100–6190`): `BirthDeathSkylineModel`, `contemp=true`,
sampling only at the present with proportion $\rho$ **fixed** (0.0004 there), **origin fixed** at the experiment length (25), conditioned
on survival; $b\sim$ LogNormal($M$=−0.6, $S$=1) (median 0.55/day), $\delta\sim$ LogNormal(−2, 1) (median 0.14/day), strict clock rate
$\sim$ LogNormal(−2, 0.5) (median 0.135 edits/tape/day), edit probabilities Dirichlet(1.5). Height operators: `Uniform` (one node between
its oldest child and parent), tree `Scale`, `SubtreeSlide`, `WilsonBalding`, narrow `Exchange`, and an `UpDownOperator` (clock rate up,
heights down) for the rate × time ridge. The paper's Fig 3 analysis replaces constant $b,\delta$ by a skyline with an OU prior (§S4.0).
The BEAUti template default (`fxtemplates/SciPhy.xml`) is different and not what they publish: Yule prior, improper Uniform(0,∞) on the
birth rate, clock rate and an *estimated* origin. ⇒ **Same family as ours** (birth–death, $\rho$-sampling at harvest, fixed origin ⇒ same
density as our $\tilde p_1$ CPP form, up to conditioning: ours conditions on $n$, theirs on survival, so in theirs $n$ informs $b,\delta$ —
our clone-size term). Differences: they free $b,\delta$ with $\rho$ fixed (≈ our T2 with $\rho$ known); calendar time under a **constant
clock** (no time-varying editing rate — the skyline is on $b,\delta$, not $\lambda$); random-walk operators, not HMC.

### G.4.53 ⚠⚠ Justin's concern: the sampling model behind $\rho$ may not describe how cells were collected (2026-10-22; DISCUSSION)

**The assumption.** The tree prior assumes **Bernoulli sampling at harvest**: every cell alive at $t=1$ that descends from the
founder is sequenced independently with the same probability $\rho$, and nothing else thinned the population. Violations
Justin named: (a) **spatially structured collection** — one piece of a tumour holds a local, closely related subclone, so the
sample's MRCAs are more recent than a uniform $\rho$ implies; (b) **passaging / bottlenecks** — repeated subsampling during
growth. Park adds (c) the **day-10 transplant** (a subsample of the pool), (d) **organs as separate subpopulations**
(metastasis is itself a one-cell bottleneck — the event we date), (e) the **day-3 clonal bottleneck** (already the founder).
**Why it matters most where we care most.** The tapes pin early nodes; late nodes lean on the tree prior (last quarter of the
experiment = 2.7% of the record, §H.9.12) ⇒ a misspecified sampling model biases exactly the late, prior-dominated dates —
the dissemination dates (days 21–34).
**What T2 already absorbs.** The curve depends only on $(r,c)$; a sampling scheme whose net effect is to move the hump (more
recent coalescences = hump nearer the present = a larger *effective* $c$) is absorbed if $c$ is **free and estimated from the
heights**, not plugged in from cell counts. ⇒ treat $\rho$ (via $c$) as an **effective** quantity with a wide prior; measured
counts become weak information at most. (Direction note: SciPhy found nominal $\rho$ *over*-states effective $\rho$ 4–16× — i.e.
deeper coalescences than counts imply — the opposite direction to (a); both happen, so do not fix the sign a priori.)
**What T2 cannot absorb: changes of SHAPE.** A bottleneck at a known time (transplant, passage) adds a burst of coalescences
there — a kinked or two-humped branching-time density that the two-parameter curve cannot represent; spatial sampling of
an expanding tumour may also distort the shape, not only its location (unknown — needs simulation).
**Options.** (1) T2 with a wide prior on effective $c$ — cheap, absorbs location shifts. (2) **Known bottlenecks in the
prior**: time-inhomogeneous BD with sampling ("mass-extinction") events at known times — I believe it stays a coalescent
point process with a modified curve (Lambert & Stadler 2013 — **citation unverified; derivation owed**), so the iid-heights
machinery survives. (3) **Structured models**: organs as types (multi-type BD / structured coalescent, as in BEAST's bdmm) —
the principled metastasis model; dissemination = a migration event; heavy. (4) Flexible tree prior (skyline on $b,\delta$) —
⚠ trades against a flexible clock $W$ (§G.4.52: both flexible ⇒ no calendar anchor). (5) **Checks:** compare inferred node
heights against the prior curve (a V8-style decile test on posterior heights, early well-informed nodes especially);
posterior predictive LTT.
**Proposed next step (not approved): a robustness study on the SIMULATOR** — simulate collection schemes that break Bernoulli
sampling (spatial patch on a structured growth model; a passage/transplant bottleneck at a known day; organ-structured
collection), fit with T2, and measure the bias and coverage of late node dates vs the uniform-$\rho$ control. Tells us how
much to worry before Park, and which of (2)/(3) is worth building. ⚠ The simulator has no spatial structure yet; a bottleneck
at a known time is easy (thin the population), spatial sampling is not. The toy is unaffected (its data obey the model).
⭐ **Justin (2026-10-22): return to the sampling-model concern once toy results exist; get a feel for the method first.**
**T2 for the toy clone, concretely** (library tree $n$=210, $\rho$=0.1, $\theta$=0.3): $b$=10.93, $\delta$=3.28 ⇒ $r$=7.65 per experiment,
$c$=0.143, hump at $h^*$=0.254, $m(1)$=300.9 (= $n/(1-\theta)$, the library rule). The engine's `log_tree_prior` depends on
$(b,\delta,\rho)$ only through $r$ and $b\rho=cr$ (the $\log\rho$ cancels against the normaliser) ⇒ a version taking $(r,c)$ directly is a
two-line change.
**$c$ vs $\rho$ (Justin's question, 2026-10-22).** $\rho$ = chance a cell alive at harvest is sequenced. $c=\rho/(1-\theta)$ = expected sampled
descendants per unit of growth **among lineages that survive** ($m(h)\approx c\,e^{rh}$ for old lineages: $\rho e^{rh}$ expected,
divided by the survival chance $1-\theta$). Functionally: the reconstructed tree cannot tell "not sampled" from "died out" —
both are lineages that left no sampled descendant — so only the combination matters: e.g. ($\rho$=0.1, $\theta$=0.3) and
($\rho$=0.0714, $\theta$=0.5) both give $c$=0.143 and the same prior (at the same $r$). $c$ can exceed 1 (not a probability).
**The readable version for priors.** With deterministic growth from one founder, the effective final population is
$N_{\rm eff}=N_C(1-\theta)\approx e^{r}$ and $c\,e^r\approx n$ ⇒ **$h^*\approx1-\ln n/\ln N_{\rm eff}$: the hump sits where the growing clone
passed the sample's size on a log-time scale.** Approximate: vs the exact medians of §G.4.39 ($n$=210, $\theta$=0.5) 0.115/0.423/0.564 vs
0.163/0.395/0.533 at $\rho$ = 0.25/0.01/0.0005 (within 0.03–0.05). Sensitivity ($n$=210): $N_{\rm eff}$ = 10³/10⁴/10⁵/10⁶ ⇒ $h^*$ ≈
0.23/0.42/0.54/0.61 — 1,000 → 10⁶ cells moves the hump ~0.39 of the experiment (~17 d at 45 d); each 10× matters less as $N$ grows.
⇒ **Outside knowledge enters as (i) the clone's population at harvest, $N_C$** = cells in the sampled tissue × the clone's share
(its share of sequenced cells estimates that, if collection is uniform) — the standing ask to Jihye Park — and, per Justin's
§G.4.53 concern, really the **population actually sampled from** (a patch, not the whole tumour); **(ii) turnover $\theta$** —
in vitro 0.46–0.60; it moves $c$ by at most ×2.5 ($1-\theta$ from 1 to 0.4) while $N_C$ is uncertain by orders of magnitude, so
$N_C$ dominates (= "$\rho$ dominates $\theta$"); **(iii) $n$** via the clone-size term. ⚠ In this approximation $r\approx\ln N_{\rm eff}$ and $c\approx n/N_{\rm eff}$ — both
follow from $N_{\rm eff}$ once $n$ is known; the exact model keeps them separate, tied only in expectation ($c\,e^r\approx n$, ±1.28 in
log, the clone-size term). ⇒ outside knowledge of $N_{\rm eff}$ is a prior on $r$; the clone-size term then ties $c$ to it; the heights
refine both — consistent with §S3.4's "one effective number".

### G.4.54 ⚠⚠ What the toy taught about the geometry (2026-10-23; MEASURED, engine CLAUDE.md §10)
**(1) The joint mode of a non-centred hierarchical model is not where the posterior lives.** Write a block as
$\alpha_c=\sigma_\alpha\eta_c$, $\eta_c\sim N(0,1)$. Each $\eta_c$'s prior term $-\eta_c^2/2$ is largest at $\eta_c=0$, and the likelihood sees
only the product $\sigma_\alpha\eta_c$. So the density can always rise by shrinking every $\eta_c$ and inflating $\sigma_\alpha$ to keep
the products fixed; only the prior on $\sigma_\alpha$ stops it. The joint mode is therefore the **un-pooled fit**. Measured (toy, $n$=210,
$k$=30): at the mode $\sigma_\alpha$=4.40, $\sigma_\beta$=3.50, $\sigma_r$=1.13 against posterior medians 0.63 / 1.36 / 0.32, and
$\sum_c\eta_c^2$=7.8 where the typical value is ≈210. Consequences: (i) the $D/2$ drop rule (§G.4.12) does not hold — measured
+0.6 SD with no hierarchical block, +1.7 SD with the 30-tape speed block, **+8 SD** with the 240-entry dropout block; (ii) **the
joint MAP is useless as a point estimate here and as a Laplace centre** (complement A of §G.4.9 must use a marginal/Pathfinder
approximation, not the joint mode); (iii) a mode start is still a fine *start* — the chain left it within ~10 warm-up iterations.
(The centred version has the mirror problem: its density diverges as $\sigma\to0$. No parameterisation makes the joint mode meaningful.)
**(2) The slow direction is the hyper-level of a block the data pin.** If every $\beta_z$ is pinned, $\mu$ can only move if all 30
$\zeta_z=(\beta_z-\mu)/\sigma_\beta$ move together: one direction spread over 31 coordinates, which a diagonal mass matrix (one cart
per coordinate on its own spring, §G.4.22) cannot follow. Measured bulk ESS per 5,000 draws: $\mu$ 308, $\Lambda_T$ 649, $\sigma_\beta$
748, against 2,500–9,700 for every data-identified quantity. **Rule of thumb, standard (Betancourt & Girolami 2013) and now seen here:
centre a block when its members are individually pinned (our tapes: ~210 cells each), non-centre it when they are weak (our
cells: 30 tapes each).** Proposed, not tested.
**(3) On a shelf, measure contraction by the bound, not the log-SD.** Below the data edge the posterior keeps the prior's left-tail
shape in $\log\Gamma_T$, so the SD barely changes (0.95–0.96 of the prior's) while the 95% bound falls 29×.

### G.4.55 Two papers on removing the topology random walk: PPHMC and M-HMC (2026-10-25; READ, no compute)

*Papers (both read in full): `refs/PPHMC.pdf` = Dinh, Bilge, Zhang & Matsen, "Probabilistic Path Hamiltonian Monte Carlo",
ICML 2017 · `refs/M-HMC.pdf` = Zhou, "Mixed Hamiltonian Monte Carlo for Mixed Discrete and Continuous Variables", NeurIPS
2020 (arXiv 1909.04852). Justin's question: could either be more effective than HMC-within-Gibbs (§G.4.9, §G.4.25)?*

**Verdict: neither, not now.** Both target the right weakness — the topology block is still random-walk MH, which §G.4.15
predicted would bind — but both were built for differently shaped problems, neither reports a gain *per unit of compute*,
and our own runs suggest a cheaper fix inside the current design (below).

**PPHMC, in the rooms picture (§G.4.25).** HwG rolls inside a room, then tries blind steps through a wall at a frozen spot.
PPHMC lets the particle **roll through the wall**. Its space is BHV tree space: one orthant $\mathbb R^{2N-3}_{\ge0}$ of branch
lengths per unrooted topology, glued along faces; a wall is an internal branch length reaching 0, where the three NNI
resolutions coincide. Dynamics (Eq. 2.1): ordinary Hamiltonian flow while every coordinate is positive; when coordinate $i$ hits
0, the new topology is drawn **uniformly** from the neighbouring set $N(\tau,q)$ (current one included) and $p_i\to-p_i$. The
"leap-prog" integrator (Alg. 1) splits each step at these events; static HMC with fixed $\epsilon$ and $T$ steps, accepted with
$\min(1,e^{H(s)-H(s^*)})$. Proved: probabilistic reversibility, a generalised volume preservation (Eq. 3.1, a sum over the
countably many end points), $k$-accessibility ($k$ = diameter of the NNI graph, $O(N\log N)$), ergodicity.
*Surrogate.* $U$ is continuous across a wall but its slope jumps, so leapfrog's local error at a crossing is $\Omega(\epsilon)$
(Prop. 3.1) and the global error $O(C\epsilon+T\epsilon^3)$ with $C$ crossings. Fix: run the dynamics on $\tilde U(\tau,q)=U(\tau,G(q))$
with $g_\delta(x)=x$ for $x\ge\delta$, $(x^2+\delta^2)/2\delta$ below (zero slope at 0), refract or reflect at the now
discontinuous walls (Alg. 2), and accept on the **true** $H$.
*Evidence.* $N$=50 simulated taxa, 1,000 sites ($\epsilon$=0.0015, $\delta$=0.003, $T$=200, acceptance ≈0.68): top-10 tree
frequencies match a $10^7$-iteration MrBayes run. DS4 (41 taxa): acceptance best at $\delta\approx2\epsilon$, and the surrogate
allows an $\approx10\times$ larger $\epsilon$ at acceptance 0.65. **No ESS-per-compute comparison against MrBayes anywhere.**

**Why PPHMC does not transfer.**
1. **Unrooted, non-clock trees only.** Our trees are rooted and ultrametric; moving one node height changes three branch lengths,
   so a room is the polytope $h_{\rm child}<h_{\rm parent}$, not an orthant. Assumption 2.1 (consistent coordinates across shared
   faces) and Lemma 3.2 would need re-deriving for time trees — a research project, not a port.
2. **Our ratio coordinates put the walls at infinity** ($h_v\to h_{{\rm pa}(v)}$ is $x_v\to+\infty$; already noted in §G.4.5 row F
   and §G.4.24). PPHMC needs walls at finite distance ⇒ re-parameterise the continuous block in heights with reflection, redo C1.
3. **Static HMC**: fixed $\epsilon$, fixed $T$=200, no adaptation (adaptive path length is listed as future work) — the
   fixed-length periodicity trap (§G.4.27) — and a hand-written event-detecting integrator, which BlackJAX cannot host and which
   §G.4.37 decided against.
4. **Exactness of the smoothed version is not proved** ("beyond the scope of the paper"); without smoothing each crossing costs
   $\Omega(\epsilon)$ error.
5. **Thin evidence** (correctness at 50 taxa; acceptance rates on DS4).
6. **Moves only through NNI walls.** A cell misplaced deep in the wrong clade — the liver-monophyly question — still needs many
   crossings through low-probability walls.

⚠ **Correction to §G.4.24** (flagged there too): §G.4.24 describes PPHMC "in the space of ultrametric/ranked trees". The paper
has no ultrametric version — Gavryushkin & Drummond supply the *space*, not a sampler on it.

**M-HMC.** Generic for discrete $\times$ continuous. Each discrete variable $x_j$ gets an auxiliary position on a flat torus and
a momentum — a **clock** — and fires an MH proposal $\tilde x\sim Q_j(\cdot\mid x)$ *inside* the trajectory each time its clock
wraps. With Laplace momentum (Alg. 1) the clock's kinetic energy is $k_j\sim{\rm Exp}(1)$ and a discrete step with
$\Delta E=\log\frac{\pi(x,q)Q_j(\tilde x|x)}{\pi(\tilde x,q)Q_j(x|\tilde x)}$ is taken iff $k_j>\Delta E$, then $k_j\leftarrow k_j-\Delta E$; one MH
correction on $E-E^{(0)}-\Delta U_D$ closes the trajectory. (Since $P({\rm Exp}(1)>\Delta E)=e^{-\Delta E}$, each discrete step accepts
at the MH rate; the difference is that energy is carried between steps and the continuous variables keep moving.) For us:
one discrete variable, the topology, with our narrow exchange / subtree slide as $Q$.
*Evidence.* 24-D Gaussian mixture: MRESS $1.91\times10^{-3}$ vs NUTS-within-Gibbs $3.32\times10^{-4}$ (5.8×) and HMC-within-Gibbs
$4.24\times10^{-4}$ (4.5×); NUTS on the marginal $1.06\times10^{-3}$ (at target acceptance 0.6). Variable selection, 20 binary
indicators: M-HMC and DHMC beat Gibbs/HwG/NwG; performance oscillates in $T$ and $L$ (a U-turn effect). Correlated topic model:
MRESS 8.76× NwG and 8.65× HwG, averaged over 17 documents. ⚠ **MRESS = minimum ESS ÷ number of draws — per draw, not per
gradient or per second**; and discrete updates there use exact Gibbs conditionals, which a topology does not have.

**Why M-HMC's gains are unlikely to carry over.**
1. **Its premise is that discrete updates are cheap relative to gradients.** Ours cost one likelihood: 0.039 s vs 0.094 s for a
   gradient at $k$=30, $n$=210 (ratio 0.41; the likelihood alone is not timed at $k$=166). The paper's gains used $L$=200–1,000
   discrete updates per trajectory; $L$=200 would add the cost of ≈80 gradients per transition, against our 15–36 leapfrog steps.
2. **Gains are per draw** (above).
3. **A mid-trajectory topology change needs a shared continuous position.** Our MH moves are stated in heights for exactly this
   reason (§G.4.9). In ratio coordinates the move is valid (target $\pi(\mathcal T,h_{\mathcal T}(x))\,|J_{\mathcal T}(x)|$ integrates to
   $\pi(\mathcal T)$) but it is a different, probably worse, proposal than a move at fixed $h$.
4. **Static**: fixed $T$ and $L$; NUTS-like tuning is future work. A final rejection discards every topology change along the
   trajectory.
5. **Its warning does not apply to us.** "Naive MH within HMC" is biased when the MH steps sit *inside* a trajectory; ours sit
   *between* NUTS transitions (plain Gibbs), and T-C1 confirmed the combined sampler targets the prior exactly (worst $|z|$ 3.07
   of 438).

**What our runs suggest the bottleneck is — a HYPOTHESIS from arithmetic on recorded numbers, not measured.** k = 30 topology
toy (engine CLAUDE.md §11): topology autocorrelation ≈ **50–100 Gibbs iterations** (ESS of RF 25–56 per chain-half); 10 narrow
exchanges per iteration at 10–11% acceptance, spread over ≈150 eligible nodes ⇒ a given node is proposed about **once per 15–20
iterations**. The unresolved part is short branches (§14: stem-branch edits predict support, Spearman 0.74; 3-group polytomies
split ≈1/3 each), and near a wall a fixed-height swap is accepted almost free. If decorrelation needs a few swaps to land on
each short branch, 50–100 iterations is what proposal frequency alone predicts ⇒ **the limit would be "how often a short branch
is proposed", not the height–topology zig-zag.** Fixes inside HwG: (1) partial re-pruning (an NNI changes only the root-ward
path); (2) more moves per iteration (topology moves are ≈25% of the 3.0–3.4 s/iteration at $k$=30); (3) proposals targeted at
short internal branches, Hastings-corrected. The zig-zag clearly costs us only in burn-in from far starts (800–1,100
iterations), which parsimony / Park-tree starts already address.

**Proposed test (NOT approved; returns as a proposal):** a **$K$-sweep** on the k = 30 toy at matched wall-clock ($K$ = topology
moves per iteration, e.g. 20 / 100 / 200). ESS(RF) per hour rising with $K$ until move cost dominates ⇒ proposal-limited ⇒ fixes
1–3. Flat ⇒ zig-zag-limited ⇒ M-HMC is the one to prototype (it reuses our moves as $Q$); PPHMC stays research in time-tree
space. Neither paper touches the cost side (warm-up 5–34 h, gradient 0.34 s at $k$=166) — level-batched pruning remains the lever.

### G.4.56 Neural posterior estimation, and Phyloformer 2 (2026-10-25; READ, no compute)

*Paper: `refs/phyloformer2.pdf` = Blassel, Boussau, Lartillot & Jacob, "Likelihood-free inference of phylogenetic tree
posterior distributions", arXiv 2510.12976 (Oct 2025). Earlier SBI material in these notes: the A-table's SBI column (§1a),
"Open methodological question: transferring SBI calibration across experiments", §2a.4 (the random walk over tree space, not
the likelihood, is the bottleneck), and "Where SBI actually helps — three distinct programs" (Programs A/B/C). Context
(Justin): a long-term interest, behind the exact sampler; his advisor (Christina Leslie) is an ML expert; leaves may gain
multi-modal profiling that makes full likelihoods hard to write.*

**How NPE works.** (1) Draw $\theta_i$ from the prior (tree, $\Lambda_T$, silencing, dropout, …). (2) Run the forward simulator:
$D_i\sim p(D\mid\theta_i)$. (3) Repeat $\sim10^6$ times. (4) Train a network that maps $D$ to a distribution $q_\phi(\theta\mid D)$
by minimising $-\sum_i\log q_\phi(\theta_i\mid D_i)$. Why this is the posterior: averaged over simulated pairs,
$$\mathbb E_{p(\theta,D)}[\log q_\phi(\theta\mid D)]=-\mathbb E_D\big[{\rm KL}\big(p(\theta\mid D)\,\|\,q_\phi(\theta\mid D)\big)\big]-\mathbb E_D\big[H(p(\theta\mid D))\big],$$
so the best network in a flexible enough family *is* the posterior. **"Likelihood-free" = $p(D\mid\theta)$ is never evaluated,
only sampled.** ⇒ **The training set comes from the forward simulator alone** (`2026-09_simulator` `src/01`, `14`, `17`, `22`) —
no MCMC. Data cost: editing decoration 0.05 s/tree at $n$=210 (§S4.9) ⇒ $10^6$ clones ≈ tens of core-hours by arithmetic (full
rung-2 pipeline at this volume unmeasured). Training dominates: PF2's base models took 62 h (topology only) / 80 h (full) on 4
H100s (Table S.1) ≈ 250–320 GPU-hours, plus 2–42 h per fine-tune; the lab's 16 A100s (`lesliec`) make that reachable. **The
exact sampler's role is grading**: a learned posterior must be checked against a gold-standard posterior (PF2 uses RevBayes)
and by SBC.

**What the paper does.** *EvoPF*: an AlphaFold-EvoFormer-style encoder keeping one embedding per (sequence, site) and one per
sequence *pair*, 12 blocks. *BayesNJ*: a distribution over trees as a sequence of merges — at each step a softmax(min) over
bilinear pair scores picks the pair to join; branch lengths via their sum (Gamma shifted by an order constraint) and ratio
(Beta), with the $1/s$ Jacobian. Many merge orders give one tree, so they impose a **canonical order** (closest pair first) that
sampling always obeys and evaluation always recovers ⇒ $q(\mathcal T,\text{lengths}\mid D)$ is **exactly computable** for any given
tree. Training: 1,295,604 simulated 50-taxon tree/alignment pairs (birth–death, LG+G8, indels); fine-tuned on ≈155,000 pairs of
10–170 taxa.

**What it shows, and what it does not.**
- *Point estimates*: greedy-MAP normalised RF beats IQ-TREE and FastTree at 10–175 tips on test data drawn from the training prior.
  They credit the correct prior ⇒ this is a Bayes estimator beating ML, not NPE beating likelihood inference (a likelihood MCMC
  with the same prior would get the same advantage).
- *Speed*: 10–100× faster than ML at inference, once trained (training cost above).
- *Posterior*: **one** 50-sequence alignment against RevBayes (Fig. S.3). Splits in every RevBayes tree get PF2 frequency > 0.6;
  absent splits mostly < 0.3 ⇒ PF2 is more diffuse; the authors say calibration "will require further investigation". No
  coverage, no SBC.
- ⚠ **KL direction in their §2.2**: they write the objective as $\mathbb E_D[{\rm KL}(q\|p)]$; the loss they minimise is
  $\mathbb E_D[{\rm KL}(p\|q)]$ (identity above), which is **mass-covering**. With their stated restrictions (embeddings not updated
  during merging; Gamma/Beta shapes) it predicts exactly the over-dispersion of Fig. S.3.
- *Scale*: ≤ ≈200 sequences of length 500 on a 16 GB V100 (> 300 at length 250); pair embeddings grow as $n^2$. Our dated clones
  (153–249 cells, set still unreconciled) fit; Park's largest clone (≈11,000 cells, ≈$6\times10^7$ pairs) does not.
- *Out of distribution*: "would currently produce poor estimates with no warning" — the misspecification worry of the SBI
  calibration section above, stated by the authors.
- *Tree type*: unrooted, lengths in substitutions — not dated time trees.

**Application here.**
- ⭐ **The merge family fits time trees better than theirs** (my reasoning, untested). For an ultrametric tree "closest pair first"
  = "merge in order of node height, youngest first": every ranked tree has exactly one such sequence, so the canonical-order
  device becomes trivial, and branch lengths collapse to one height per merge constrained above its children's — the same $n-1$
  heights our sampler moves, and the same picture as our tree prior (iid heights on one curve placed on a uniform ranked
  topology, §G.4.39).
- **Encoder** must be redesigned: per-tape embeddings with missingness channels; a pairwise feature from the shared prefix of two
  cells' reads per tape (the analogue of their pair embedding); cell-permutation symmetry.
- **Three uses, easiest first:** (1) NPE straight onto the target quantity — dissemination day, seeding count, $\xi(t)$ knots —
  with the tree marginalised by simulation (Program A extended); (2) **amortised proposals for the exact sampler** (§G.4.57);
  (3) full amortised tree posteriors (Program B; PF2 is one), only if calibration is shown on our problem.
- **Amortisation pays across many clones**: Park's pooled table has 3,294 ClonalBC clones; one benchmark chain on a 210–260-cell
  clone needs up to 46 h at $k$=166, a trained network seconds per clone (most clones are tiny, median 7 cells).
- **Multi-modal leaves**: SBI removes the need for the model's *density*, **not for the model** — expression along the tree still
  needs a generative simulator, and an unrealistic one makes NPE confidently wrong, more so than a likelihood (simulated scRNA
  and sequence evolution are notoriously unrealistic; PF2 cites Trost et al. 2024). Likely design: keep the exact tape likelihood,
  learn only the modality without a tractable model (e.g. a learned emission for expression given a latent cell state).

**Why exact first (agreed with Justin, 2026-10-25).** (1) NPE must be graded against a gold-standard posterior — the exact
sampler is it. (2) The simulator built to validate the engine *is* the NPE training generator; nothing is wasted. (3) The most
useful hybrid (network proposes, likelihood corrects, §G.4.57) needs the exact likelihood. (4) For the reviewer question a
likelihood posterior is far easier to defend than a neural one with open calibration — as the paper itself concedes.

### G.4.57 ⭐ Learned tree proposals corrected by the exact likelihood (2026-10-25; DESIGN, untested; one closed form checked)

*Parked by Justin until the exact sampler is further along. Nothing here is approved.*

**Picture.** Our topology moves are short blind steps through one wall (§G.4.25). A network trained on simulated clones is **a
map of the building**: given this clone's reads it suggests rooms likely to be good, including distant ones. **The map proposes;
it never decides** — each proposed tree is accepted or rejected by MH with our exact likelihood, so the chain stays exact however
bad the map is; the map sets only the speed.

**Exactness.** Network density $q_\phi(\mathcal T,h\mid D)$, exactly computable (BayesNJ-style, §G.4.56). Independence move: draw
$(\mathcal T',h')\sim q_\phi(\cdot\mid D)$, accept with
$$a=\min\Big(1,\frac{w'}{w}\Big),\qquad w=\frac{\pi(\mathcal T,h\mid\theta,D)}{q_\phi(\mathcal T,h\mid D)} .$$
$w$ = how much the network **under-rates** a tree relative to the posterior; you move to a tree more under-rated than the
current one (if $q$ were the posterior every $w$ would be equal and everything accepted). Conditions: (i) $q$ computable both
ways; (ii) $q>0$ wherever $\pi>0$ (a softmax is never 0); (iii) $q$ may depend on $D$ but not on the chain's history — a trained
network is a fixed function of $D$. As a Gibbs block it slots in beside narrow exchange and subtree slide (mixtures of
$\pi$-preserving kernels preserve $\pi$).

**The catch: dimension (closed form checked).** Let $\sigma$ = SD of $\log w$. If $\log w$ is normal: under $q$,
$\log w\sim N(\mu,\sigma^2)$; under $\pi$ (current state at stationarity) it is tilted to $N(\mu+\sigma^2,\sigma^2)$; so
$Z=\log(w'/w)\sim N(-\sigma^2,2\sigma^2)$ and
$$\mathbb E[\min(1,e^Z)]=P(Z>0)+\mathbb E[e^Z;Z<0]=\Phi(-\sigma/\sqrt2)+\Phi(-\sigma/\sqrt2)=2\,\Phi(-\sigma/\sqrt2).$$
✅ Checked 2026-10-25 by running independence-MH chains (400,000 iterations; target $N(\sigma,1)$, proposal $N(0,1)$, so $\log w$ is
exactly normal with SD $\sigma$): simulated / closed form = 0.724 / 0.724 ($\sigma$=0.5), 0.481 / 0.480 (1), 0.158 / 0.157 (2),
0.029 / 0.034 (3), 0.0016 / 0.0024 (4.3), 0.0009 / 0.0004 (5) — agreement to Monte Carlo noise, which grows at small acceptance
because the chain sticks. Errors in $\log q$ add across the 209 internal nodes of a 210-cell tree: *illustratively*, an
independent 0.3 nats per node gives $\sigma=0.3\sqrt{209}\approx4.3$ ⇒ fewer than 1 in 400 whole-tree proposals accepted.
⇒ **one-shot whole-tree proposals need a near-perfect network; useful designs keep each proposal small.**

**Designs that dodge the catch (least to most ambitious).**
1. **Network-guided local moves.** Keep narrow exchange; the network chooses *where* (which node) and *which* alternative, from its
   pair/merge scores; Hastings-corrected. The cheap version of §G.4.55 fix 3 (today a node is proposed ≈ once per 15–20 iterations).
2. **Re-rank at fixed heights.** Keep the height multiset; redraw the ranked topology: at each height, youngest first, the network
   picks which two current lineages merge (softmax over pair scores); $q$ = product of the softmaxes. Under the BD prior the ranked
   topology is uniform given the heights (§G.4.39), so **the tree prior cancels** (as for narrow exchange) and $a$ = likelihood ratio
   × $q$ ratio. Needs only a topology network (the cheaper PF2topo analogue).
3. ⭐ **Clade regeneration.** Pick node $v$ (clade of $m$ cells) by a rule depending only on what the move leaves unchanged (the
   clade's cell set and $h_v$), so selection is symmetric; redraw the clade's interior from the network conditioned on those cells
   and that height; accept with $\min\big(1,\frac{\pi({\rm new})\,q({\rm old\ interior})}{\pi({\rm old})\,q({\rm new\ interior})}\big)$.
   Proposal dimension ≈ $m-2$ ⇒ $\sigma\propto\sqrt m$ roughly ⇒ **$m$ is a tuning knob like a step size** (aim ≈ 20–50%
   acceptance). Only the clade's partials and its root-ward path change ⇒ with partial re-pruning, a fraction of a full likelihood.
4. **Network inside combinatorial SMC** (method E, §G.4.5): build trees from the tips by merges, youngest first, many particles; each
   merge proposed by the network and weighted by its incremental $\pi/q$; resample on weight degeneracy, which stops errors
   compounding over 209 steps. Intermediate targets are free choices (only the final one must be exact); natural choice for a forest
   of partial subtrees: each subtree's likelihood with its root state from "founder blank, edited up to that height" = the stem
   kernel $K_{\rm stem}[0,\cdot]$ (needs checking). Gives $\hat p(D\mid\theta)$; particle Gibbs / PMMH make it an exact MCMC move.

**Two properties in its favour.** (i) **What hurts PF2 as a posterior helps it as a proposal**: the forward-KL loss errs wide, and
$q$ approximates $p(\mathcal T,h\mid D)$ marginal over $\theta$, wider than the conditional $\pi(\mathcal T,h\mid\theta,D)$ the Gibbs block needs.
For proposals, too wide only costs acceptance; too narrow misses regions and gives wild weights. (ii) **The encoder runs once per
clone** (the data do not change during MCMC); each proposal costs only the merge head + one (partial) likelihood.

**What it buys and does not.** + A free per-clone diagnostic: network-move acceptance measures how well the trained map fits this
clone; on out-of-distribution or misspecified data the moves are rejected and the chain falls back on local moves — the safety net
plain NPE lacks. − No speed-up of the continuous block (warm-up, gradient; level-batched pruning is the lever). − Exact only for
**our model** (misspecification, A5/A8 overconfidence remain). − Big jumps land where the frozen mass matrix fits poorly (cf. v2a's
post-move divergences) ⇒ expect re-tuning or local steps after a jump.

**Staging (each step its own proposal).**
- **Step 0 — no ML.** Hand-built $q$: stochastic agglomeration with pair score = shared-prefix similarity and a softmax temperature;
  density exact, so it plugs into designs 1–3 unchanged. Tests the machinery (T-C1 likelihood-off must still pass; Hastings bugs
  show there) and asks the real question on the k = 30 toy: **do data-informed proposals raise ESS(RF) per hour over sampler v1?**
  Pairs naturally with the $K$-sweep of §G.4.55 (is topology proposal-limited at all?).
- **Step 1.** Train a small topology network on the simulator ($n\le256$, $k$=30; `lesliec` A100s); swap it in for step 0's $q$. The
  gain over step 0 = the value of *learning*, separated from the value of being *data-informed*.
- **Step 2.** Combinatorial SMC with the learned proposal, if steps 0–1 show the network carries real information.

**Prior art (from memory, verify):** combinatorial SMC for phylogenies, Bouchard-Côté, Sankararaman & Jordan 2012 (in PF2's
reference list); learned CSMC proposals, "variational combinatorial SMC" (Moretti et al., ~2021, verify); variational tree
distributions as importance-sampling proposals for marginal likelihoods, Zhang & Matsen's VBPI line (verify); learned MCMC proposals
generally (e.g. meta-learned proposals, Wang et al., ~2018, verify). The specific combination — BayesNJ-style learned proposal +
exact recorder likelihood + Hastings-corrected clade regeneration — not seen.

---

# Pilarski, Stadler & Seidel 2026 (PLOS Comp Biol 22:e1014370)

*"Assessing the inference of single-cell phylogenies and population dynamics from CRISPR lineage
recordings."* A systematic simulation benchmark of the exact framework we plan to extend, **by the
group that built it.**

**Design.** 100 time-scaled phylogenies (20–200 tips, $T=40$) under five tree-generating processes,
from **fully synchronous divisions** (early embryogenesis) to **stochastic birth–death**. Barcodes
simulated under both recorders — **TiDeTree** (non-sequential Cas9 scarring) and **SciPhy**
(sequential tapes). Joint inference in BEAST 2; compared to truth. $10^8$ steps or ESS>200, 10%
burn-in. Tree priors: BDSKY (homogeneous), BDMM-Prime (multi-type).

## ⚠⚠ Two setup details that matter enormously

> **They FIXED the insert probabilities $\xi$ to their true values.** *"We inferred the editing rate
> and fixed the scarring and insert probabilities to true values, because we reasoned that the
> occurrence and relative frequency of each editing outcome can be quantified in real experiments
> using sequencing data."*

**Every performance number assumes $\xi$ is known.** Our entire ENGRAM extension is about inferring
a *time- and lineage-varying* $\xi$. This study says **nothing** about whether that is feasible —
simultaneously the opportunity and a caution against reading its optimism across.

Also: **$\rho$ fixed to truth** *"due to identifiability reasons"* ⇒ sampling proportion and
birth/death rates are confounded. Origin fixed at 40 (consistent with §2a.3).

## Headline results

**1. Barcode diversity is the master variable.** Kendall's $\tau=-0.68$ between proportion of unique
barcodes and wRF distance. wRF **halved** from 5→20 targets, improved further at 40 (matches the
$\sqrt n$ expectation).

**2. ⚠ But it saturates hard.** *"Once nearly all cells acquired unique barcodes, the lineage
relationships could be resolved almost perfectly. Further accumulation of edits resulted in only
minimal improvements."* Sequential at $r=0.05$ → 40% of sites filled, wRF 0.10; at $r=0.15$ → 90%
filled (2× informative sites), wRF 0.09. **Steep diminishing returns — there is a capacity target,
and exceeding it buys almost nothing.**

**3. ⚑⚑ Sequential editing improves TOPOLOGY but NOT TIMING.** Matched comparison: 20 independent
sites vs. **one 20-site tape**, editing rate tuned to 0.45 so barcode diversity and edits/cell match.

| Metric | Sequential vs. non-sequential |
|---|---|
| wRF distance | **significantly better** (Wilcoxon, $p<0.001$) |
| Topological RF, Shared PI | **significantly better** |
| Branch-length distributions (Wasserstein) | slightly better ($p<0.01$); **KS not significant** |
| Division / death / growth rate **bias** | **not significant** |
| HPD widths | **not significant** (except death rate, $p<0.05$) |

*"Sequential editing primarily improved the reconstruction of lineage relationships, while the
temporal aspect of the trees remained largely unaffected. Consequently, sequential editing did not
consistently increase the accuracy nor reduce the uncertainty in the estimated cell division and
death rates."*

> **Order information buys topology, not dates.** The specific advantage of DNA Typewriter over Cas9
> recorders is narrower than the field's rhetoric. **If the scientific question is a rate or a
> timing, the sequential architecture is not where the gain comes from.**

**4. Division rates robustly inferrable; death rates essentially not.** Division: high coverage, low
bias, HPD shrinking >90% vs prior across all scenarios. Death: **coverage 0%** in several scenarios,
relative bias up to +1. Principled reason — death signs only via the LTT curve, very noisy in small
populations, worse under partial sampling.

**5. Misspecification is real and hits timing.** Memoryless birth–death fitted to synchronous
divisions ⇒ overdispersed branch lengths, death rate under-estimated (with death) / over-estimated
(without). But: *"the inferred branch length distributions matched the truth better for sequential
recordings, indicating that more informative data yielded estimates of cell division timings that
were more robust to model misspecification."* ⇒ **More information buys robustness to a wrong prior.**

**6. The $\ln 2$ correction.** Synchronous growth is exponential base 2; birth–death assumes base $e$
⇒ per-lineage and population-level rates differ by exactly $\ln2$. *"Birth rates inferred under the
birth-death model can be divided by $\ln 2$ to estimate the doubling time of cell populations growing
by synchronous and regular cell divisions."* Directly actionable for early embryonic dating.

## ✅ Three results validating our plan

**Filtering to a complete submatrix works — for parameters.** Simulated silencing (0.01) + dropout
(0.2) → 40–60% missing; filtered exactly as SciPhy does (→ subsets of 35–250 cells, ~5 of 20
targets/tapes retained). **Division rate, editing rate, tree height and length recovered in ≥90% of
simulations while retaining only ~2.5% of the data** — *"albeit at the cost of reconstructing lineage
trees for only a small subset of cells."*

> **Direct simulation evidence for the hybrid architecture: population-level and editing parameters
> survive drastic subsetting; only the fine-grained tree is lost.** The "which questions need which
> cells" table (§ comparison) now has empirical backing.

**Latent discrete states on trees already work.** Multi-type analysis (4 types, BDMM-Prime, terminal
vs chain-like transitions): type-specific division/death and transition rates recovered with >80%
coverage; **ancestral cell types correct at a median 97.8% (terminal) / 87.4% (chain-like) of
internal nodes.** Workflow: infer **tip-typed** trees, then **stochastic mapping** for ancestral
states — exactly the two-pass structure of §1c.5½.

> ⚑ **But read the difference — it sharpens our novelty claim.** In BDMM-Prime the type affects the
> **tree prior** (per-type birth/death/transition rates), **not the editing model**. Types never
> enter the tape likelihood ⇒ tapes stay independent ⇒ **the coupling problem of §E.3 never arises.**
> Our ENGRAM model puts the latent state *inside* the editing likelihood, shared across tapes.
> **The field has solved the uncoupled version; the coupled version is genuinely ours.**

**They name our problem as the open one.** *"It remains an open question how many cells are needed to
get accurate estimates of cell division, differentiation, and death rates, and thus, to what number
of cells the methods need to scale."*

## ⚠ Two results that complicate it

**Runtime is worse than we thought.** *"Each MCMC chain required at least a few hours... Inference
with the multi-type phylodynamic model lasted up to three weeks."* On trees of **20–200 tips** — not
1,000, a couple of hundred. **Adding a latent state on the tree explodes the cost.** Direct warning
about the latent-field plan under MCMC; strongest argument yet for the gradient route.

**More data does not fix misspecification.** *"If the model fails to capture the true dynamics, more
data may lead to over-confident but biased posteriors."* Their own biases from synchronous-division
misspecification **persisted and became more evident at increased sample size.**

⚠ **Cautionary subtlety:** filtering *improved* branch-length recovery on synchronous trees, because
*"filtering effectively induced non-uniform sampling of lineages, making branches in the synchronous
trees more irregular and more compatible with the birth-death model used for inference."*
**Two errors partially cancelling** — exactly what makes a pipeline look validated when it isn't.

## ⚠ Corrections to earlier claims in these notes

**1. "Nobody has done ML tree search on lineage recordings" was too strong.** Their ref. 46 is
**Chu, Mai, Schmidt & Raphael, "Maximum likelihood inference of time-scaled cell lineage trees with
mixed-type missing data using LAML," Genome Biology 2025** — cited precisely for the point about
explicit error models: *"Explicitly incorporating error processes into the mechanistic, inferential
models of CRISPR editing (as demonstrated in [46]) would circumvent the need for extensive
filtering."*

> **Accurate version: LAML handles Cas9-style *unordered* recorders with mixed-type missing data.
> Nobody has done it for *sequential* recorders under the SciPhy likelihood.**
> **⇒ Read LAML before building anything — it may be the right thing to extend rather than
> reimplement.**

**2. The authors' own scalability bet is not ours.** Their *"recent computational advancements"* are
refs 53–54: **Bouckaert et al., "Improving the scalability of Bayesian phylodynamic inference through
efficient MCMC proposals"** (bioRxiv 2025) and **Delphy, "scalable, near-real-time Bayesian
phylogenetics for outbreaks"** (bioRxiv 2025). **Better proposals + faster engineering, staying
inside MCMC.** Not VI, not ML, not SBI. An unoccupied niche for us — *and* a reason to understand why
they didn't go there before assuming they overlooked it.

## Reading list this surfaces

- ⚑ **Schiffman et al., "Defining heritability, plasticity, and transition dynamics of cellular
  phenotypes in somatic evolution," Nat Genet 2024** (ref. 33). Title suggests the closest existing
  work to the **OU heritability-timescale idea** (§G.2). **Joshua Schiffman is a coauthor on Park et
  al.** ⇒ the metastasis paper's heritability analysis very likely uses this framework.
  **Read before proposing our own version.**
- **Zwaans, Seidel, Manceau & Stadler, "A Bayesian phylodynamic inference framework for single-cell
  CRISPR/Cas9 lineage tracing barcode data with *dependent target sites*," Phil Trans R Soc B 2025**
  (ref. 24). **Dependent target sites = the coupling problem (§D.3, §E.3).**
- **Mulberry & Stadler, "Strategies for resolving cellular phylogenies from sequential lineage
  tracing data," Theor Popul Biol 2026** (ref. 22). Theory specific to sequential recorders.
- **Wang, Zhang, Khodaverdian & Yosef, "Theoretical guarantees for phylogeny inference from
  single-cell lineage tracing," PNAS 2023** (ref. 21). Identifiability theory.
- **Chadly et al., "Regenerative base editing enables deep lineage recording," bioRxiv 2026**
  (ref. 47) — the "hypercascade" recorder; sequential-adjacent, higher capacity.

---

# §G.5 Relaxed molecular clocks — close read (2026-12-05)

**Why this section exists.** Q0 forced the question of whether the editing rate varies from lineage
to lineage, and Justin's framing — *each lineage carries a multiplier relative to the population
mean, so we measure the experiment in a time unit that is neither calendar time nor edit time* — is
the relaxed molecular clock, exactly. Three papers read front to back from `refs/`:
`thorne_kishino_painter_1998.pdf` (MBE 15:1647–1657), `drummond_2006.pdf` (PLoS Biol 4:e88),
`drummond_and_suchard_2010.pdf` (BMC Biol 8:114). These are SciPhy's own refs 23 and 24 plus the
paper both of them build on. Companion: §G.4 (HMC), §1c.5½ and §H.8.9 (where lineage latents go).

## §G.5.0 Register — colliding symbols get subscripts (as §G.4.1 did for Betancourt)

| paper | meaning | written here |
|---|---|---|
| $R_i$, $r_k$ | rate on a branch | $r_b$ — **house $r_z$ stays the per-TAPE multiplier**, $\lambda$ stays the editing rate |
| $\nu$ | variance of $\log$ rate per unit time ("rate of evolution of the rate") | $\nu$ — no house collision |
| $K$ | number of rate changes on the tree | $K_{\rm rlc}$ — **house $k$ is tapes/cell** |
| $\phi_k$ | branch rate multiplier (RLC) | $\psi_b$ — **house $\varphi$ is Q0's bulk rescale** |
| $\delta_k$ | 0/1 indicator of a rate change | $\chi_b$ — **house $\delta$ is the death rate** |
| $\tau$ | the tree | $\mathcal T$ — **house $\tau$ is Park's clock timescale / $\Lambda$-time** |
| $\sigma^2$ | lognormal variance of branch rates | $\sigma_b^2$ — **house $\sigma_r$ is the tape-speed spread** |

Model acronyms, used throughout: **CLOC** strict clock · **ACLN/ACED** autocorrelated lognormal /
exponential · **UCLN/UCED** uncorrelated lognormal / exponential · **UF** unrooted Felsenstein ·
**RLC** random local clocks.

## §G.5.1 Thorne, Kishino & Painter 1998 — the model, and what $\nu$ is

Rate is constant *on* a branch and changes *between* branches:

$$\log r_b \;\sim\; \mathcal N\!\left(\log r_{{\rm pa}(b)},\; \nu \,\Delta t_b\right)$$

with $\Delta t_b$ the time between the **midpoints** of the ancestral and descendant branches.
$\nu$ has units of log-rate variance per unit time — a diffusion coefficient on $\log$ rate.
**$\nu = 0$ is the strict clock; large $\nu$ is no inheritance at all.** So the whole "is the rate
heritable, and on what timescale" question is one number, and it is estimable: they put an
exponential hyperprior on it and sample it.

⚠ The process is **geometric Brownian motion, hence non-stationary** — they say so and flag it as
possibly a defect. Their Fig. 4 lays out the three regimes: (A) no autocorrelation, (B) stationary
autocorrelation (OU-like), (C) non-stationary Brownian — theirs. Choosing among them is left open as
a Bayesian model comparison. **This is the same menu as §1c.5½'s table (a)/(b)/(c)**, reached
independently.

## §G.5.2 ⭐⭐ The identifiability result — and why our experiment escapes it

They hit our exact computational wall in 1998:

> *"When it is necessary to integrate over rate trajectories that are shared by all sites, the
> pruning algorithm in its usual form is no longer sufficient... because **the likelihood becomes an
> integral of a product.**"*

That is verbatim §1c.5½ — a shared lineage latent couples the tapes and destroys the factorisation.
Their fix is the one §H.8.9 chose: **augment, do not marginalise.**

Their headline numerical result (Tables 1–2), under two priors on root depth $2T_0$:

| quantity | prior $E(2T_0)=6$ | prior $E(2T_0)=18$ |
|---|---|---|
| root depth $2T_0$ (replacements/100 sites) | **4.98** | **14.14** |
| conifer node, as a **fraction** of root depth | 0.39 | 0.39 |
| eudicot node, as a **fraction** of root depth | 0.37 | 0.37 |

**Absolute times follow the prior almost exactly; relative times are completely robust.** Their own
words: *"there is some ability to separately estimate rates of molecular evolution and node times,
but our experience is that this ability is rather limited if the prior distribution for node times is
relatively diffuse."*

⭐ **This is the central reason our problem is easier than theirs, and it should be said out loud in
any referee response.** Their failure mode is an unknown root depth under a diffuse prior. Ours is
**known by construction**: every tip is at day 45, the root is at day 0–3, and the in vitro series
calibrates the mean rate externally. They note that fossil *constraints* "may greatly reduce the
sensitivity of the posterior distributions of $2T_0$ and $\nu$ to their priors" — we have the densest
constraint set such a design can have. ⚠ The flip side: our dating inherits whatever is wrong with
that calibration, which is exactly the $A$/$\tau$ work of Step 1B.

## §G.5.3 ⭐ The rate–time rescaling proposal — steal this for the sampler

Appendix. When proposing a new time for internal node $i$, they rescale the rates on every incident
branch so that all branch **lengths** are unchanged:

$$r'_i = \frac{r_i\,(T_i - T_p)}{T'_i - T'_p},\qquad
r'_e = \frac{r_e\,(T_e - T_i)}{T'_e - T'_i},\qquad
r'_y = \frac{r_y\,(T_y - T_i)}{T'_y - T'_i}$$

Then $p(X \mid B') = p(X \mid B)$ exactly, the likelihood never needs recomputing, and the acceptance
ratio involves only priors and the Jacobian. ⭐ **That move travels along the exact ridge of the
rate–time confound** — the pinch §G.4.14 was looking for candidates on. It drops into our
HMC-within-Gibbs design as a cheap Gibbs block costing no likelihood evaluations. Untested here.

⚠ They also replace $p(X\mid B)$ with a multivariate normal fitted around the ML branch lengths
(Taylor expansion, covariance from the inverse information matrix) purely for speed. **We skip
this** — our engine has the exact likelihood and its gradient.

## §G.5.4 ⭐⭐ Thorne states our circularity confound explicitly

> *"Even in the absence of rate autocorrelation, branch lengths will be correlated due to this time
> structure. For instance... the branch with rate $R_4$ and the branch with rate $R_5$ evolved for
> identical amounts of time. If the rates experienced by these branches were independent, the branch
> lengths would be correlated due to their existence for a common amount of time."*

This is Justin's objection of 2026-12-05 — *two closely related cells will be found to have similar
editing rates almost by construction* — stated in 1998 as a known property. ⇒ **It is real, it is
standard, and it is not something a cleverer descriptive statistic fixes.** See §G.5.6.

## §G.5.5 Drummond, Ho, Phillips & Rambaut 2006 — the uncorrelated clock

Drop the inheritance entirely: each branch's rate is drawn iid,

$$r_b \sim \mathrm{LogNormal}(\mu_b, \sigma_b^2) \quad (\text{UCLN}) \qquad\text{or}\qquad
r_b \sim \mathrm{Exp}(\kappa) \quad (\text{UCED}).$$

⚠ In UCED the hyperparameter $\kappa$ is **fixed, not estimated**, and sets mean and variance
together; UCLN's $\sigma_b^2$ is free, which is why UCLN "can better accommodate data that are close
to being clocklike". They also co-estimate the topology, unlike Thorne who fixes it — and warn that
*"the best tree under a relaxed-clock model may differ from the best tree under an unrooted or strict
molecular clock model"*, which is the same warning §H.8.9 gives about fixing topology before a latent.

## §G.5.6 ⭐⭐ THE NON-CIRCULAR TEST FOR RATE HERITABILITY — use the prior, not a statistic

> *"Notice that the posterior distribution of rates among branches need not be the same as the prior
> in this setup and that **autocorrelation may exist in the posterior, even though it is not
> specified in the prior.**"*

**The design.** Fit a model that explicitly separates rate from time on every branch, under a prior
that assumes **zero** rate inheritance (UCLN). Then read the **parent–child rate covariance off the
posterior**. Shared ancestry is already in the model — it is the tree — so any parent–child rate
correlation that survives is data-driven, and the prior is biased *against* the hypothesis.

Their measurements, all including zero:

| dataset | cov($r_{\rm parent}$, $r_{\rm child}$), 95% HPD |
|---|---|
| influenza A (69 seq) | $[-0.17,\,0.15]$ lognormal; $[-0.20,\,0.13]$ exponential |
| dengue-4 (69 seq) | $[-0.18,\,0.15]$ lognormal; $[-0.19,\,0.13]$ exponential |
| marsupials (24 seq) | mean 0.07, $[-0.256,\,0.40]$ |

⇒ **no significant rate autocorrelation in any of the three.** They expect it only for *"diverse
organisms that vary considerably in life-history traits or proofreading mechanisms."*
⚠ Their own intuition cuts against finding it at short timescales: *"As one looks over smaller and
smaller timescales, the differences in such inherited factors become smaller relative to the variance
caused by stochastic and uninherited factors."* Our whole experiment is 45 days and ~20–30 divisions.

## §G.5.7 ⭐ The clocklikeness statistic is the CV of branch rates — and it calibrates our Q0 target

Their summary of "how relaxed is this clock" is $\mathrm{CV}(r_b)$. Marsupials:
**CV $=0.32$ [0.23, 0.43]**, described as *more* clocklike than either virus dataset.

⭐ Our Q0 arithmetic (q0_draft, 2026-12-04) says a per-cell CV of **≈ 0.55** would generate the entire
residual $S_3 = 0.391$ slowdown with no real deceleration anywhere. Against this scale that is
**above a mammalian dataset and in the viral range** — a real, observed regime, neither negligible
nor fantastical. **The field's standard diagnostic and our Q0 quantity are the same number.**

## §G.5.8 ⭐⭐ The cost of the wrong clock is wildly asymmetric

50 simulated alignments under each of five generating models; coverage of the true branch rate by the
95% HPD:

- data clocklike, analysed UCLN ⇒ fine (≈100%);
- data **not** clocklike, analysed CLOC ⇒ true rate inside the 95% HPD **3%–11% of the time**.

UCLN beat UCED everywhere: comparable coverage, HPDs **half the size**. Across 871 real alignments
UCLN was the most accurate of CLOC/UCLN/UF, though CLOC was always the most *precise*.
⇒ **Default to the relaxed clock. Using it when the clock is strict costs precision; using a strict
clock when it is not is catastrophic.**

## §G.5.9 The rate-category discretisation (implementation note)

Rather than $2n-2$ continuous rate parameters, they discretise: branch $b$ gets a category
$c \in \{1,\dots,2n-2\}$ with $r_c = D^{-1}\!\big((c-\tfrac12)/(2n-2)\big)$, $D$ the rate CDF, and the
**assignment** of branches to categories is sampled by MCMC. Same device as discrete-$\Gamma$
rates-across-sites. Worth keeping as a cheap option for our engine.
⚠ Model selection is the acknowledged weak point: they punt to "comparison of average log posterior
probabilities" because their models differ by $\le 1$ parameter. **We can do better** — bridge
sampling and PSIS-LOO are already in the §G.4 complement list.

## §G.5.10 Drummond & Suchard 2010 — random local clocks

A multiplicative hierarchy down the tree, with $r_{\rm MRCA}=1$:

$$r_b \;=\; r_{{\rm pa}(b)} \times \psi_b \times c(\boldsymbol\psi),$$

where $c(\cdot)$ normalises so that $r_b$ stays in expected substitutions per unit time, and a
spike-and-slab (BSSVS) prior puts most $\psi_b$ exactly at 1. Only $K_{\rm rlc}$ branches start a new
local clock, and that clock is then **inherited by the whole subtree below it**. A truncated-Poisson
prior on $K_{\rm rlc}$ with non-negligible mass at $K_{\rm rlc}=0$ nests the strict clock.
⚠ Their transition kernel on $\boldsymbol\chi$ is **not symmetric** in $K_{\rm rlc}$ — assuming it is
biases $K_{\rm rlc}$ upward below $\lfloor n-1\rfloor$; the Hastings ratio is
$(2n-2-K_{\rm rlc})/(K_{\rm rlc}+1)$ for an up-move. A real trap if we implement it.

## §G.5.11 ⭐⭐ Why RLC is almost certainly OUR model class

> *"Allowing all elements in $\phi$ to vary independently leads to a completely non-clock-like model
> with, even worse, **far too many free parameters for identifiability with the divergence times**."*

> *"This alternative model may be especially important for gene trees that have **dense taxon
> sampling**, in which case there are potentially **many short closely related lineages amongst which
> there is not reason a priori to assume differences** in the underlying rate."*

Park clones run to 11,000 cells with branches of a few divisions. UCLN would hand an independent rate
to every one of thousands of short branches — unidentifiable, and biologically silly. RLC says: a
handful of changes, each inherited by a clade. **That is simultaneously Justin's mental model (a
per-lineage multiplier), the biology (a cell-state switch that persists), and §1c.5½ table row (a).**
⚠ §1c.5½ rated (a) "poor" for gradient inference because it is discrete — that stands, and is the
real cost of choosing it.

## §G.5.12 The strict-clock test, done properly

They set the truncated-Poisson prior so $P(K_{\rm rlc}=0) = 50\%$, then read a Bayes factor off the
posterior mass at zero:

| data | $n$ | result |
|---|---|---|
| anthropoid primates, mtDNA | 7 | mass piles at $K_{\rm rlc}=0$; **BF 3.3 FOR** a global clock |
| mammals, 3 nuclear genes | 42 | global clock **strongly rejected** |
| influenza A, hemagglutinin, serial 1981–1998 | 69 | modal $K_{\rm rlc}=\mathbf{2}$; **BF ≈ 45 AGAINST** |

⭐ 69 taxa, 136 branches, and the answer is **two** rate changes. Their conclusion: *"large sequence
datasets may only require a small number of local molecular clocks."*
⚠ They also warn that univariate marginal CIs on branch rates covering 1 is **not** a test — "multiple
marginal assessments can lead to spurious conclusions"; the Bayes factor on $K_{\rm rlc}$ is the test.

## §G.5.13 ⭐⭐ The influenza case is structurally our Q0 question

They find an apparent **temporal** rate trend — three epochs, rate rising toward the present — and
cross-check it against an explicitly temporal fixed-epoch model, which agrees. **That is exactly the
Q0 adjudication: is an apparent rate change temporal, or lineage-structured?** RLC versus an epoch
model on the same data is a direct way to ask it, and it is the structure of our $\lambda_0(t)$ vs
$r_b$ question.
⚠ Their caution transfers too: *"the relative sharpness may be the result of the sampling pattern in
this data set"* — temporally uneven sampling manufactures apparent epochs. Ours is all at day 45 plus
the day-10 / day-24 arms, which is a different but equally structured sampling pattern.

## §G.5.14 What ports to our recorder, and what does not

**Ports cleanly.** In $\Lambda$-time the recorder is exactly SciPhy's model (§S4), so a per-lineage
multiplier is exactly a branch-rate multiplier and the entire relaxed-clock apparatus applies
unchanged. $k=166$ tapes share one lineage rate, so each branch carries far more data than a single
gene alignment gives — we are data-rich where they are data-poor.

**Does not port.** ⚠⚠ **Our process saturates.** Mean depth 4.9 against mean capacity 5.2 at day 45,
and only **7–21% of tapes are open** at day 45 versus 67% at day 10 (Fig L). In phylogenetic terms
that is extreme multiple-hit saturation: *late branches carry almost no rate information at all*.
None of these three papers faces an alignment that runs out of sites. **This is the binding
constraint on everything in this section and on Step D's power.**

⚠ Also absent from their setting: capacity varying per molecule (§1B″), dropout that is heritable
(row A9), and a hard irreversibility constraint.

## §G.5.15 ⭐⭐ Consequences for this project

1. ⭐⭐ **Step D splits in two, and only one half is blocked.** The Q0 question — how much of the
   slowdown is a mixture artefact — depends only on the **marginal** spread of rates
   ($\mathbb E_r[e^{-r\lambda t}] \ge e^{-\lambda t}$, Jensen; Gamma gives apparent rate
   $\lambda/(1+\mathrm{CV}^2\lambda t)$), **not on how rate is distributed over the tree**. So it needs
   no relatedness and has no circularity: **D1**. Whether the rate is *heritable* is the modelling
   question and should be done Drummond's way inside the engine: **D2**.
2. ⚠ **My two descriptive designs for heritability are withdrawn** (the increment correlation of
   2026-12-04 and the $\Lambda(t_s)/\Lambda(T)$ closed-form null of 2026-12-05). The first manufactures
   positive correlation by subtracting a commonly-estimated $\hat S$; the second is sound in principle
   but needs a Poisson variance identity that saturation breaks at exactly the timepoint we care about.
   **Neither should be built. §G.5.6 replaces both.**
3. ⚠ **§H.8.9's "composition latents before rate latents" deserves revisiting.** That ordering was set
   on identifiability grounds for the ENGRAM signalling goal. Q0 has since made the *rate* the blocking
   question, and §G.5.2/§G.5.3 show the rate–time confound has a known shrinkage-prior answer and a known
   sampler move. Justin's call.
4. ⭐ **Three concrete things to build when the engine's rate hook is switched on:** the Thorne
   rescaling Gibbs block (§G.5.3); an RLC prior with $P(K_{\rm rlc}=0)$ set deliberately (§G.5.12),
   with the asymmetric Hastings ratio; and the parent–child rate covariance as a standard reported
   summary (§G.5.6), alongside $\mathrm{CV}(r_b)$ (§G.5.7).
5. ⚠ **Do not quote** the CV ≈ 0.55 target as measured — it is arithmetic on Park's $A$, $\tau$ and our
   $S_3$, with the window definition not yet pinned. D1 measures it.

---

# Literature deep-dive: Mulberry, Zwaans, Schiffman

## H.1 ⚑⚑ Mulberry & Stadler 2026 (Theor Popul Biol 168:32–43) — the foundation

*"Strategies for resolving cellular phylogenies from sequential lineage tracing data."*
**Analytic bounds on P(exact tree reconstruction) for SEQUENTIAL recorders.** Built on the same
generative model as SciPhy (censored Poisson, citing Seidel et al. explicitly).

### Their parameterization — adopt it

| | Meaning |
|---|---|
| $m$ | tape copy number per cell |
| $k$ | target sites per tape |
| $j$ | number of unique characters |
| $\lambda$ | editing rate |
| $\xi_i$ | insertion probabilities |
| $q=\sum_i\xi_i^2$ | **collision probability** (two independent edits → same character) |
| $\ell$ | lower bound on minimal internal branch length = **the resolution you demand** |

$q$ is exactly the $\sum \xi_i^2$ of §1c.2. Two bounds: $B_\infty$ (assumes $q=0$),
$B_q$ (general). Regimes $q=1/64$ (high diversity) vs $q=1/4$ (low). $B_\infty$ *"significantly
overestimates the accuracy under low rates when $q=1/4$"* ⇒ **homoplasy at the mouse's alphabet
size is not a rounding error.**

**Their distance is again summed per-tape shared prefix:** $D_{a,b}=\sum_i(k-k_i')$.
⇒ **Third independent appearance** (SciPhy's lcp, Park's "prefix divergence", this).
**Clearly the canonical statistic for sequential recorders.**

Reconstruction criterion: triplet condition $D_{a,b}<\min(D_{b,c},D_{a,c})$ for all triplets
(Aho et al. 1981; Gascuel & Steel 2016). Distance methods (NJ, UPGMA) **outperform** the triplet
score ⇒ bounds are conservative.

### The four results that matter most

**⚑ (a) Multiple editing rates dramatically improve reconstruction.** §3.4 / Fig. 7: with fast
early and slow late divisions, **two** editing rates collapse RF distance from ~1,900 to ~0 at
$\alpha=0.1$. Qualitative, not marginal.

> **Reframes row A1: rate variation is not just a nuisance to model — it is a design feature that
> buys resolution.** If you can *engineer* rate diversity, do. And where it happens naturally
> (mouse ZGA burst → quiescence → resumption), a model capturing it gains a lot.

> ⚠ **CORRECTION (see §H.6.13, after the close read).** The mechanism in §3.4 is **not** a rate
> that varies *in time* on one tape. It is **two populations of tapes with different constant
> rates in the same cell** ($\lambda_1$ on $m_1$ tapes, $\lambda_2$ on $m_2$, $m_1+m_2\le m$).
> Keep these separate: **A1** = temporal, uncontrolled, shared across tapes (must be *modelled*);
> **§3.4** = across-tape, engineered, constant per tape (a *design lever*). They are different
> objects that happen to buy the same thing.

**⚑ (b) Accuracy depends on $\xi$ ONLY through $q$.** Fig. 8: skewed over 21 characters vs uniform
over 12, matched at $q=1/12$ ⇒ statistically indistinguishable accuracy. **The shape of $\xi$
carries no topological information beyond its second moment.**

⇒ **Good news: composition information and topology information are largely orthogonal.** Varying
$\xi(t)$ for signal recording does not degrade tree reconstruction *provided $q$ stays comparable*.

**⚑⚑ (c) But this implies a design tension nobody has stated.** Strong ENGRAM signal ⇒ one symbol
dominates ⇒ $f$ peaked ⇒ **$q$ rises** ⇒ homoplasy rises ⇒ tree degrades.

> **A STRONG SIGNAL DEGRADES THE PHYLOGENY.** The more informative the ENGRAM readout at a given
> moment, the less resolvable the lineage at that moment.
>
> **Mitigation:** include enough always-on background symbols / a high-diversity constitutive
> pegRNA pool to keep $q$ low even when signal symbols spike.

**Their $q$-estimator makes this checkable:** $\hat q=\sum c_{ij}/\sum n_{ij}$ (independent
co-occurrences / sites where both sequences have an edit). Validated Fig. 9. **Use this.**

**(d) Sensitivity is to resolution $\ell$, NOT sample size $n$.** For $k=5$: ~30 tapes for a
512-tip tree at $\ell\approx0.1$; ~24 for 100 tips (barely different). Halve resolution to
$\ell=0.05$ ⇒ **50** tapes for the same 100 cells. *"These results are much more sensitive to
$\ell$ rather than $n$."*

> ⇒ **Reframes the scale question: the binding constraint is not how many cells you analyze, it's
> how finely you want to resolve time.** Exactly the currency the signal-history project trades in.

**Bottom line on current tech:** Typewriter as published ($k=5$, $j=64$, $m\approx20$) is
*"generally not yet in a regime where exact reconstruction is possible for trees on the order of
1000 cells."*

**Their own stated future work:** *"a probabilistic approach to a relaxed problem"*; *"an
alternative approach [that] could take into account both the underlying cellular dynamics and the
effect of sampling on the branch length distribution."* **An open invitation.**

## H.2 Zwaans et al. 2025 (Phil Trans R Soc B 380:20230318) — GABI

GESTALT → Bayesian in BEAST 2, extending **GAPML** (Feng et al. 2021, penalized ML) by adding a
molecular clock rate $\lambda$ for **absolute** time scaling.

### ⚠ Correction 1: "dependent target sites" ≠ our coupling problem

It means GESTALT's **inter-target deletions** — one Cas9 double-cut spans and overwrites adjacent
sites, so an edit at one site destroys information at others. A *within-barcode structural*
dependence, **not** the shared-latent coupling across tapes (§E.3). Instructive as an example of
handling non-independence; different problem.

### ⚑⚑ Correction 2: the fixed-topology hybrid is ALREADY PUBLISHED, by this group

**Pipeline 3** takes a maximum-likelihood tree from GAPML, **fixes the topology**, and runs GABI for
branch lengths + all parameters. Their justification is nearly verbatim §F.3:

> *"This is consistent with many pipelines for phylodynamic inference in both fields of
> macroevolution and epidemiology, where pre-existing, or separately inferred, fixed tree
> topologies are used to infer population dynamic parameters. This is particularly relevant in the
> context of Bayesian inference, where the exploration of the exponentially growing lineage tree
> space quickly becomes intractable."*

And it works: fixed-topology division rate **2.6 h⁻¹** vs **2.2 h⁻¹** from full joint inference —
consistent, and handling 100 sequences where full inference was limited to 20.

⇒ **The architecture is de-risked and accepted practice in this exact literature.** Good (no need to
justify from first principles); cautionary (**not the novel part**).

### ⚑ A fourth advantage of sequential recorders I'd missed

GABI's stated bottleneck: *"the ancestral state pruning algorithm, which scales poorly in the
presence of large inter-target deletions."* **SciPhy's ancestral state sets are bounded by $N+1$
because editing is sequential and irreversible** — the prefix structure caps them.

> **Sequential recorders are computationally better behaved, not just more informative.** Fourth
> advantage over GESTALT, alongside no DSBs, order information, and constant hazard.

**Also:** pooling replicates by multiplying likelihoods gave **26% narrower HPDs**. Park's clones (⚠ not 75 — see §D.4c)
share editing parameters ⇒ same trick applies, 75 independent replicates of one editing process.

**Their other limitations:** hundreds of sequences max, days-to-weeks runtime; call explicitly for
relaxed/time-dependent clocks; note birth–death and coalescent both fail on synchronous divisions.

## H.3 Schiffman et al. 2024 (Nat Genet 56:2174–2184) — PATH

**PATH** = Phylogenetic Analysis of Trait Heritability. Adapts **Moran's $I$** into *phylogenetic
autocorrelation* — how much close relatives resemble each other phenotypically — as a quantitative
**heritability vs plasticity** measure. Plus *cross-correlation* between states. Critically:

> *"we revealed a direct link between phylogenetic correlations and phenotypic state transitions,
> and thus can transform phylogenetic correlations to state transition inferences with high
> precision."*

**PATHpro** adds state-specific proliferation rates (multitype branching process). Benchmarked vs
SSE-MLE: comparable accuracy, **dramatically faster** — PATHpro <40 s vs SSE-MLE >5 h; scales far
better in both #states and #cells (Fig. 2e,f). Can even **impute branch lengths** from the sampling
rate when barcodes are too short.

### ⚠⚠ Honest reassessment of the OU heritability-timescale idea (§G.2)

Transition rates have units of inverse time ⇒ $1/\text{rate}$ **is** a heritability timescale.
**PATH got there first**, with discrete states + Markov transition rates rather than a continuous
OU. And **Joshua Schiffman is a coauthor on Park et al.**, so their heritability analysis very
likely *is* PATH. Their EMT result is directly parallel: terminal states heritable, intermediate
hybrids plastic, with Simeonov's peak-metastatic EMT scores 20–22 in the **most plastic** bin.

> **Do NOT propose "quantify heritability timescale" as the contribution.** It exists, it's fast,
> it's in Nature Genetics.

### Where our version IS genuinely different — a clean line

> **PATH requires the phenotype to be OBSERVED at the tips.** Autocorrelation is computed on
> measured leaf values.
>
> **For ENGRAM, CRE activity is NEVER observed.** It is recorded in the tape, integrated over time,
> read out indirectly. **There is no leaf value to correlate.** PATH cannot be applied to ENGRAM
> data at all.

**Corollary to act on: for the cell-type-driven case, USE PATH, don't rebuild it.** "Is this
transcriptional state heritable" → 40 seconds. Reserve our machinery for what PATH structurally
cannot reach.

**Their limitations we'd inherit:** Markovian transitions; multitype branching process;
**near-equilibrium state frequencies**; and *"incomplete sampling leads to a decline in cellular
relatedness... underestimating the true heritability"* — bites hard at $\rho\sim10^{-3}$.

## H.4 ⚠ Consolidated ML-landscape correction

| Method | What it does |
|---|---|
| **GAPML** (Feng et al. 2021, AoAS) | penalized ML for GESTALT trees; relative time only |
| **ConvexML** (Prillo et al. 2023) | *"scalable and accurate inference of single-cell chronograms"* — convex optimization for dated trees |
| **LAML** (Chu et al. 2025, Genome Biol) | ML **time-scaled** trees with **mixed-type missing data** |
| **GABI Pipeline 3** (Zwaans et al. 2025) | fixed ML topology + Bayesian branch lengths/parameters |
| **PATH / PATHpro** (Schiffman et al. 2024) | fast correlation-based alternative to MLE for state dynamics |

> **The gap, stated accurately: ML and fixed-topology-Bayesian pipelines for lineage tracing exist
> and are mature. NONE handles a sequential/ordered recorder under the SciPhy likelihood, and NONE
> handles a latent, time-varying, tape-recorded covariate. Those two together are the
> contribution.** Narrower than "make Bayesian lineage tracing scale," and far more defensible.

## H.5 Reading priority

1. **Mulberry & Stadler** — foundational for our exact model. Adopt their notation; take the
   $q$-estimator; take the multi-rate result seriously (both an argument for the extension and a
   design recommendation). **§3.4 and Fig. 7 are the highest-value pages.**
2. **Schiffman et al. (PATH)** — establish what's already claimed about heritability, to position
   against it and to know when to just use PATH.
3. **Zwaans et al.** — skim the model, read §3 pipelines carefully; **Pipeline 3 is our
   architecture, already validated.**

**Then, before writing code:** **LAML** (closest existing ML implementation, with the error model we
need) and **ConvexML** (convex-optimization framing of dating — possibly directly reusable for the
node-height step).

---

# Experimental applications: what data to generate

Papers: **Marjanovic et al. 2020** (Cancer Cell 38:229) HPCS discovery; **Chan et al. 2026**
(Nature 651:231) HPCS lineage tracing + ablation; **Hamazaki et al. 2024** (Nat Cell Biol 26:1790)
RA-gastruloids (Shendure lab).

## I.1 What each tier actually tests

| Tier | Signal structure | Computational demand |
|---|---|---|
| **1. Culture, defined program** | one global $\xi(t)$, shared by all lineages | **Easiest.** Pruning suffices; no latent field; tree is a nuisance |
| **2. Gastruloid** | lineage-specific exposure, **known answer** | Latent field, but shallow tree (~6 divisions) → few latents |
| **3. Cancer** | lineage-specific, unknown, deep tree, dropout | **Everything in the A-table at once** |

### ⚠ Tier 1 as described tests only the TEMPORAL axis

A well-mixed culture ⇒ **every lineage sees the same signal**. You recover $\xi(t)$ — the global case
needing none of the lineage machinery. Necessary positive control; won't test whether you can
identify *which lineages responded*.

**Cheap fix: make the response heterogeneous.** Mix two clones of differing reporter sensitivity
(or responsive + pathway-null), pool, apply the program, ask whether the model partitions the tree
by response. **Ground truth on both axes**, repeatable ×50 — the dataset you want for
simulation-based calibration anyway.

## I.2 Tier 2 — why RA-gastruloids fit unusually well

1. **The RA protocol is discontinuous and the discontinuity is functionally essential.** RA 0–24 h,
   withdrawn, again 48–120 h. *"the first pulse of RA (0–24 h), together with Matrigel starting at
   48 h, was sufficient to induce structures resembling a neural tube flanked by somites, the
   second pulse of RA (48–120 h) was not."* ⇒ **The two pulses are not interchangeable** — a
   temporal-order question with a known, non-trivial answer.
2. **Controlled AND endogenous signals in one system.** RA/CHIR applied on a known schedule (ground
   truth) while the gastruloid generates its own gradients — *"operational signalling gradients
   along both the dorsoventral (neural crest) and mediolateral (intermediate mesoderm) axes."*
3. ⚑ **The question to build it around:**

> **Did the neural-tube vs. somite fate split occur BEFORE or AFTER the first RA pulse?**

NMPs are bipotent; RA at 0–24 h maintains bipotency; the neural/mesodermal decision follows.
ENGRAM+Typewriter gives both halves in one molecule: **divergence time** (tape position) and **RA
exposure** (symbol identity). Currently answerable only from population-level marker dynamics.

⚠ 96–120 h ≈ 5–7 divisions ⇒ shallow tree, few internal branches. Fine for divergence-ordering;
poor for deep phylogenetic structure. *SciPhy's own gastruloid analysis is precedent here.*

## I.3 Tier 3 — the cancer application

### ⚑ The gap in Chan et al. is unusually clean

Their tracing is **Cre-based**: a tamoxifen pulse marks Slc4a11⁺ cells *at that instant*; follow
descendants. A prospective fate map from **one time point**.

**Structurally cannot ask:**
- Which cells passed *through* the HPCS at any past point? (HPCS at wk 8 → AT1-like at wk 14 is
  invisible unless you pulsed at wk 8)
- How long did a lineage spend in the HPCS?
- Did it enter more than once?
- What was the signalling environment at the moment of entry?

**Their own stated open question:** *"Future work will identify specific niche-derived inducers of
the HPCS in vivo."* Plus: *"As its physiological correlate is induced by epithelial injury,
regenerative niche signals may similarly induce the HPCS in a subset of cancer cells."*

> **A continuous cell-autonomous recorder is the instrument that question is missing. Cre gives one
> timestamp per animal; the tape gives every transition, ordered, in every lineage.**

### Which pathway to record

Their HPCS-enriched gene list is the shortlist: *"Tnf, Il23, Vegf, Cxcl2, Wnt7a, Wnt7b, Wnt10a,
Areg, Ereg and Tgfb1."*

**⚑ Strongest: NF-κB / inflammatory signalling.** The HPCS's physiological correlate is the
injury-induced DATP/PATS/ADI state, and the DATP literature they cite (ref. 52, Choi et al.,
*"Inflammatory signals induce AT2 cell-derived damage-associated transient progenitors that mediate
alveolar regeneration"*) establishes **IL-1β/NF-κB as the inducer**. Mechanistic hypothesis + named
pathway + physiological precedent + (believed) existing ENGRAM NF-κB reporter. TNF/IL23/CXCL2 being
HPCS-enriched closes the loop — the state may both respond to and propagate inflammatory signalling.

**Runners-up:** TGF-β (Tgfb1 enriched; drives KRT8⁺ transitional states, EMT); WNT (three ligands
enriched; central to alveolar regeneration); hypoxia/HIF (Park's phylogenetic fitness tracked a
*"hypoxia-, glycolysis- and partial-EMT-centered axis"*).

### ⚑⚑ The two-channel design — record STATE as well as signal

**Drive an ENGRAM pegRNA off a cell-state-specific promoter — the *Slc4a11* promoter itself.**
Converts a transient state into a permanent, time-stamped record. Every HPCS episode written to the
tape, in every lineage, regardless of tamoxifen timing.

Enables: how many distinct HPCS episodes? how long each? do EMT-fated lineages differ from
alveolar-fated ones? **do ALL therapy-surviving lineages have an HPCS episode in their past?**

Pair with signal channel + constitutive reference ⇒ the question becomes an **ordering** question
*within a single tape*:

$$\underbrace{\text{NF-}\kappa\text{B symbol}}_{\text{position } i}\ \longrightarrow\ \underbrace{\textit{Slc4a11}\text{ symbol}}_{\text{position } j>i}\ ?$$

> **Was the niche signal on BEFORE the cell entered the high-plasticity state — in the same
> lineage?** As close to a causal ordering claim as a recorder can get, and it answers Chan et al.'s
> stated open question directly.

### ⚑ Highest-impact version: therapy resistance

Chan et al.: *"therapeutic responses primarily eliminate non-HPCS-derived cells, whereas
HPCS-derived cells become strongly enriched in MRD"* (cisplatin, MRTX1133).

> **Were surviving lineages already different before treatment, or did treatment induce the
> difference?** The pre-existing-vs-induced resistance question — the same one Park et al. built
> their paper on ("a pre-existing, heritable cell state"), which they could answer only with clonal
> barcodes + phylogeny, **with no access to signalling history. ENGRAM adds exactly that axis.**

### Practical: cell line, not GEMM

Chan et al. generated *"a clonal KP;Slc4a11^MCD/+ LUAD cell line with complete excision of the FSF
cassette"* in which the reporter *"faithfully marks the HPCS in subcutaneous allografts."*
Transduce with Typewriter tapes + ENGRAM cassettes; orthotopic allografts; harvest across
timepoints.

Exactly Park's proven route (NCI-H1299 xenograft); skips years of mouse engineering; and crucially
**the mScarlet reporter gives an independent ground-truth readout of HPCS identity at the tips** —
validate recorded history against directly measured state rather than going in blind. Move to the
autochthonous GEMM once the readout is trusted. ⚠ Use a **syngeneic** host, not NSG, if NF-κB /
inflammation is the signal — the immune compartment is part of the biology.

### ⚠ Three risks to design around

1. **⚠⚠ The HPCS is quiescent, and quiescence may slow editing.** *"the HPCS is highly quiescent"*
   (Ki-67 low) while derivatives proliferate rapidly. Prime editing is dNTP/cell-cycle sensitive
   (mouse embryo hematopoietic slowdown ← SAMHD1-limited dNTP supply). ⇒ **The state you most want
   to time may record most slowly**, systematically under-representing HPCS residency. **Row A2
   landing precisely on the variable of interest.** Measurable and correctable via the constitutive
   reference channel — but design for it.
2. **Timescale/saturation.** KP tumours take 12–30 weeks vs Park's 45 days. 4–6× longer ⇒ more
   capacity, longer tapes, or degraded late-stage resolution. Mulberry's framework gives the
   calculation *before* you start.
3. **The $q$ problem.** Strong induction ⇒ one symbol dominates ⇒ $\sum \xi_i^2$ rises ⇒ tree degrades
   exactly when the signal is most informative. **Keep a high-diversity constitutive background.**

## I.4 ⚑ What this means for the computational models

**1. Build the headline questions around ORDER, not TIME.** Pilarski: sequential editing
significantly improves topology, leaves timing unchanged. Mulberry: order is read directly from tape
position. ⇒ *"NF-κB preceded HPCS entry in this lineage"* needs only the **relative position of two
symbols in one tape** — no clock, no dating, no branch-length inference, robust to almost every
misspecification in the A-table. *"NF-κB peaked at day 12.3"* needs all of it.

> **Design the biology so the claim is an ordering claim, and the computational risk drops
> enormously.**

**2. The two-channel design makes the latent semi-supervised.** An ENGRAM channel driven by
*Slc4a11*, plus Slc4a11/mScarlet and full transcriptome measured at the tips ⇒ **the latent state is
observed at the leaves**, latent only internally. Best-identified version of the problem (§E.3) —
the reason to start there rather than with a purely latent signal.

**3. The tiers are good milestones because each has ground truth:** tier 1 validates $\xi(t)$ with no
latent field; tier 2 validates lineage assignment on a shallow tree with a known answer; tier 3
needs the full latent field, dropout model, and state-dependent rates.

## I.5 Open lead: Rudensky — regulatory T cells and TGF-β

**Status: raised by Jun Hong Choi; details unknown. Not yet worked out.** Placeholder with initial
thoughts to test against the actual proposal.

**Why it could be an unusually good ENGRAM fit — the *Foxp3* locus has textbook CREs.** ENGRAM's
design intent is recording *cis-regulatory element activity*, and Foxp3 has three well-mapped
conserved non-coding sequences with distinct, separable functions:

| Element | Function |
|---|---|
| **CNS1** | **TGF-β/Smad3-dependent**; required for *peripheral* Treg (pTreg) induction, dispensable for thymic |
| **CNS2 (TSDR)** | stability / heritable maintenance of Foxp3 expression |
| **CNS0** | Satb1-dependent, early priming of the locus |

⇒ Driving separate ENGRAM pegRNAs from CNS1 and CNS2 would record **induction** and **stabilization**
as *distinct, orderable symbols in the same tape.* That is a remarkably direct match to the
two-channel ordering design of §I.3–I.4.

**Candidate questions:**
- **Thymic vs peripheral origin.** A longstanding question with contested surrogate markers (Helios,
  Nrp1). A CNS1 record would settle it per-cell, retrospectively, without relying on markers.
- **Treg stability / "ex-Tregs."** Do Tregs lose Foxp3 in vivo, and how often? A permanent record of
  CNS2 activity would resolve a genuinely contested question.
- **Intratumoral Tregs: recruited or locally induced?** TGF-β is abundant in tumours; a TGF-β/CNS1
  record distinguishes cells that experienced tumour TGF-β from those that arrived already
  committed. Directly complementary to the §I.3 cancer application, and same institution.

**⚠ Serious technical caution.** The mouse embryo paper found **hematopoietic lineages edit
progressively more slowly as they differentiate**, attributed to PEmax silencing and/or
SAMHD1-limited dNTP supply. Lymphocytes may be a poor recording substrate. Check before committing —
this is row **A2** again, and it defeated recording in exactly this lineage. Possible mitigations:
transduced T-cell lines or adoptive-transfer systems rather than a germline GEMM; measure editing
rate in Tregs directly as a pilot.

**Also note:** T cells proliferate rapidly and are trivially isolatable by FACS, which is favourable
for both tree depth and cell recovery — *if* the editing rate holds up.

---

## Next up

**Session 2b — the BEAST 2 package specifics (p. 12).** BEAST 2 integration:
`SciPhySubstitutionModel`, `SciPhyTreeLikelihood` extending `GenericTreeLikelihood`,
caching, tape-level parallelism. What the MCMC actually samples (tree topology, branch
lengths, $\lambda$, $\xi$, birth–death parameters) and which operators move it.

**Session 3 — Validation and phylodynamics (pp. 13–15).** Well-calibrated simulation and
coverage, CCD summary trees, PI / wRF tree distances, the benchmark against UPGMA /
ordering-aware UPGMA / TiDeTree, and the birth–death-sampling priors in Tables 2–4
(including the piecewise-constant / Ornstein–Uhlenbeck skyline used for the gastruloid).

**Later — the extension work proper.** (i) Numerically verify the $H_m$ recursion in
§1c.7 against simulation. (ii) Identifiability of $\xi(t)$ from $N=6$ ordered positions.
(iii) Decide the SBI/likelihood boundary using the A1–A9 table.

---

# Session H.6 — Mulberry & Stadler, close read (Eqs. $f_k$, 1–4, Results 1)

Slow read of §2–3.1.1, adopting their notation. This is the foundational-theory task
flagged as thread #1. Kept in SciPhy register (§1a–1c). Numerics in this section were
checked against Monte Carlo (matches to 3 dp) before being written down.

## H.6.0 ⚠⚠ Notation — the house register, and the two source papers

**As of 2026-08-28 this repository uses one notation throughout: the HOUSE column.** The other two
columns exist only for reading the papers, whose symbols clash with each other and with ours.

| Concept | **HOUSE** | SciPhy paper | Mulberry & Stadler |
|---|---|---|---|
| sites per tape | $N$ | $N$ | $k$ |
| tapes per cell | $k$ | $k$ | $m$ |
| alphabet size (design) | $M$ | $M$ | $j$ |
| alphabet size (observed distinct) | $M_{\rm obs}$ | — | — |
| insert probabilities | $\xi=(\xi_1,\dots,\xi_M)$ | $\eta=(f_1,\dots,f_M)$ | $\xi$ |
| collision / homoplasy | $q=\sum_i\xi_i^2$ | $\sum_i f_i^2$ (buried in Eq. 9) | $q$ **(headline param)** |
| **editing rate** (per unit time) | $\lambda$ | $r$ | $\lambda$ |
| **birth–death pair** | $(b,\delta)$ | $(\lambda,\mu)$ | — |
| elapsed time | $\Delta t$ | $\Delta t$ | depth diff $d$; tips at depth 1 |
| expected edit count over an interval | $\lambda\,\Delta t$ | $r\,\Delta t$ | $r$ |
| edits realised | $\lvert c\rvert$ | $\lvert c\rvert$ | $x$ |

Three traps when reading the sources:

- ⚠ **Mulberry's $k$ and $m$ are the reverse of ours**: their $k$ = our $N$ (sites); their $m$ =
  our $k$ (tapes).
- ⚠ **Mulberry's $r$ is not a rate.** It is a *dimensionless expected count*: their $r$ = our
  $\lambda\Delta t$; their $\lambda$ = our $\lambda$. Their Table 1 flags this by calling $\lambda$
  the rate "**scaled by experimental duration**" — depths live in $[0,1]$, so $\lambda d$ =
  "expected edits by depth $d$". **Never let a bare $r$ stand in these notes.**
- ⚠ **$\delta$, not $d$, for the death rate**, because $d$ is already Mulberry's tree depth.

Mulberry's $q$ **is** SciPhy's $\sum_i f_i^2$ from §1c.2 / line 944 — the same object, promoted to
a first-class parameter. Everything about $\xi$ enters the theory through $q$ and nothing else.

> ### ⚑ Register decision (2026-08-28) — $\xi$ for insert probabilities, $f$ freed for functions
>
> Insert probabilities are $\xi$, and $q=\sum_i\xi_i^2$. **$f$ is reserved for genuine function
> symbols** — Mulberry's censored-Poisson pmf $f_k(x,\lambda d)$, and trajectory functions like
> $g_i$, $a_i$. The reason is not cosmetic: the entire ENGRAM extension is the claim that the
> insert probabilities *become functions of time and signal*, so it must be possible to write
> $\xi_i(t)$ and $\xi_i(\text{signal})$ without the symbol doing double duty.
>
> **The sweep through §0–§I was completed 2026-08-28**: $f_i\to\xi_i$, $\eta\to\xi$,
> $r\to\lambda$ (editing rate), $(\lambda,\mu)\to(b,\delta)$ (birth–death). Legacy $f_i$/$\eta$
> now appear only inside the SciPhy column of the table above.
>
> ⚠ **$\xi$ is a probability, not a rate.** It is *which symbol* is written given that an edit
> occurs; the rate at which edits occur is $\lambda$. The two are orthogonal, and §1a.3's
> jump-chain decomposition is what establishes that: the chain draws Categorical($\xi$)
> *independent* of the exponential holding time.
>
> Other live uses of these letters, all clearly scoped and deliberately left alone: $\lambda_a$ =
> CTMC exit rate from state $a$ (§1a.3, and it equals $\lambda$ for every non-absorbing state);
> $\mu$ = OU process mean (§G.2); Pagel's $\lambda$ (§G.3); and Park et al.'s own $\lambda$ in
> §1629, which is their organ-parsimony weight and their per-clone growth rate.

## H.6.1 $f_k(x,r)$ — the censored Poisson (their §2)

$$f(x,r)=\frac{r^x e^{-r}}{x!},\qquad
f_k(x,r)=\begin{cases} f(x,r) & 0\le x<k\\ 1-\sum_{x'=0}^{x-1}f(x',r) & x=k\\ 0 & x>k\end{cases}$$

**Identical to SciPhy Eqs. 3–5 / §1a.4 bounded Poisson**, with $r\mapsto\lambda d$. They cite
Seidel et al. for it. Let $N\sim\text{Poisson}(r)$; the tape records $X=\min(N,k)$; $f_k$ is
the pmf of $X$. Term by term:

- **Body** ($0\le x<k$): plain Poisson. Justified by constant exit rate = sequential
  architecture (one active site ever) ⇒ genuine homogeneous Poisson (§1a.4).
- **Boundary** ($x=k$): $f_k(k,r)=1-\sum_{x'=0}^{k-1}f(x',r)=\Pr(N\ge k)$. Tail piled onto
  the last state. This is §1a.6's absorbing wall as a probability. **No renormalisation.**
- **Support** ($x>k$): structural zero, same status as irreversibility.

**Terminology fix to propagate to §1a.4:** their word is **right-censored**, not "truncated,"
and theirs is correct. Censoring = observe $\min(N,k)$, keep all mass (pile at $k$).
Truncation = condition on $N\le k$ and renormalise. Line 2 divides by nothing ⇒ censoring.
Biologically right: a saturated tape didn't stop the editor, it ran out of writable sites;
the excess-attempt information is genuinely lost, not absent.

**Properties worth having in hand:**

1. Proper pmf on $\{0,\dots,k\}$, exactly (body + boundary telescope to 1).
2. **Saturation in closed form:** $f_k(k,r)=\Pr(N\ge k)=P(k,r)=\texttt{gammainc}(k,r)$, the
   regularised lower incomplete gamma (Poisson–Erlang duality: "$\ge k$ events by time $\lambda$"
   $\iff$ "sum of $k$ i.i.d. $\text{Exp}(1)\le r$"). Compute this way, never by summation.
3. **Monotonicity = the paper's whole tension:** $\partial_r f_k(k,r)=f(k-1,r)>0$ (saturation
   $\uparrow$), $f(0,r)=e^{-r}\downarrow$ (silence $\downarrow$). Every "optimal rate" result
   is a fight between these two monotone curves, and both live in $f_k$. Empirical shadow:
   §0.5, site 1 96.8% edited vs site 5 19.7%.
4. **⚠ Censored Poissons are NOT additive.** Ordinary Poissons compose (Chapman–Kolmogorov,
   §1a.3) — censored ones don't. You cannot get the depth-$d_2$ count by composing depth-$d_1$
   with an increment. **This is why every downstream expression is a disjunction over
   "saturated upstream, or not," instead of a clean product along a path.** (§1a.4 flagged the
   same: "truncation breaks additivity.")
5. **Marginal, not conditional.** SciPhy's $P_{a,b}(\Delta t)$ conditions on parent state $a$.
   Mulberry's $f_k(x,\lambda d)$ is marginal from an unedited origin — allowed because the
   questions are absolute ("saturated by depth $d$?"), not transitional. Buys simplicity,
   costs Markov composition (property 4).
6. **Purely the clock.** No $\xi$, no $j$. Symbols enter *only* later, *only* through $q$.
   This is the structural reason for §H.1(b): "$\xi$ affects accuracy only through $q$" is not
   empirical, it falls out of clock/jump independence (§1a.8). And it is why §H.1(c)'s tension
   is unavoidable: $q$ is the *sole* channel from $\xi$ to topology, and $q$ is minimised by
   uniform $\xi$ — ENGRAM peaks $\xi$ ⇒ no reparameterisation escapes it.

## H.6.2 Eq. (1) — the distance $D_{a,b}=\sum_{i=1}^m (k-k_i')$

$k_i'$ = largest index such that $S^i_{k''}(a)=S^i_{k''}(b)\ne 0$ **for all** $k''\le k_i'$
= **length of the longest common prefix** of the two tapes, $\lvert\mathrm{lcp}(a^{(i)},b^{(i)})\rvert$.

Three conditions fused in the clause, all load-bearing:
1. same character (not just both edited);
2. **$\ne 0$** — matching *zeros* is not sharing (every tape starts $0^k$; shared inactivity
   ≠ common ancestry);
3. **prefix closure** — a match behind an earlier mismatch does not count.

**Fig. 1 (right), worked:** A=`5 2 3 2 · ·`, B=`5 2 4 2 6 ·`. $k_1'=2$ (sites 1–2 agree; site
3 diverges 3 vs 4). **Site 4 agrees (2=2) but is NOT counted** — condition 3 — caption's
"non-sequential shared edits are not counted." That site-4 match is homoplasy the statistic
correctly refuses to credit. Contributes $k-k_1'=6-2=4$.

**Representation note:** SciPhy state = ordered tuple $\le N$ (§1a.7); Mulberry state =
fixed-length-$k$ vector over $\{0,\dots,j\}$, zero-padded. Equivalent *because* sequential
(zeros always a contiguous suffix). Theirs indexes sites cleanly; SciPhy's does prefix algebra.

**Four properties:**
- **(a) Not a metric:** $D_{a,a}=\sum_i(k-x_i)>0$ unless every tape saturated. $D$ measures
  *unshared recording capacity*, not divergence. Don't use metric intuitions.
- **(b) Depends on tree only via MRCA depth $d_v$:** with $N_i\sim\text{Poisson}(\lambda d_v)$,
  $D_{a,b}=\sum_i(k-\min(N_i,k))$. Tip depths (all 1) never appear. **This is where $f_k$
  enters:** each summand is $k-X$, $X\sim f_k(\cdot,\lambda d_v)$.
- **(c) Expected distance (not in paper, MC-verified):**
  $\mathbb{E}[D]=m\sum_{y=0}^{k-1}F_{\text{Pois}}(y;\lambda d_v)$, strictly decreasing $mk\to 0$.
  For $k=6$: $\approx k-\lambda d_v$ (one distance unit per expected edit) until $\lambda d_v\gtrsim k/2$,
  then collapses toward 0 as saturation destroys discrimination. The informative window is the
  middle; deep vs shallow MRCAs become indistinguishable once tapes fill.
- **(d) Homoplasy only *shrinks* $D$** (spurious prefix extension) ⇒ systematic bias making
  cells look **more** related, acting w.p. $q$ per site. Directional, not noise — can invert
  Eq. (2), not just blur it.

**⚑ Relation to SciPhy's lcp (third sighting, sharpened):** $\mathrm{lcp}(a^{(i)},b^{(i)})=
u^{(i)}_{\mathrm{MRCA}}$, the **maximal** element of $A_i=\mathrm{pre}(u_i)$ (§1c.2). So
$$D_{a,b}=mk-\big(\text{parsimony-reconstructed edit content at the MRCA}\big).$$
The paper = **SciPhy's ancestral-state machinery run in point-estimate (parsimony) mode**, so
accuracy is analytically tractable. Price: homoplasy must be modelled by hand (via $q$) instead
of integrated over. "Parsimony picks the top of the set; likelihood integrates over it" (line 951).

## H.6.3 Eq. (2) — resolution criterion $D_{a,b}<\min(D_{b,c},D_{a,c})$

$(a,b|c)$ = the rooted triple the true tree displays. With $v=\mathrm{MRCA}(a,b)$,
$u=\mathrm{MRCA}(a,b,c)$, $d_v>d_u$:

- **Green path** origin→$u$: edits shared by all three ⇒ cancel from Eq. (2).
- **Yellow path** $u\to v$, length $\ge\ell$: edits shared by $a,b$ only ⇒ **the sole source
  of signal.** ⇒ **This is why $\ell$ is *the* resolution parameter.**
- $(a,c)$ and $(b,c)$ both have MRCA $u$ ⇒ equal in distribution.

Holds in expectation automatically ($d_v>d_u$); the question is a *given realisation*.
- **$\min$**: must beat both alternatives (tie with one = unidentified triple).
- **strict $<$**: a tie is failure. With $q=0$ the only failure is a tie, occurring iff **zero
  edits land on the yellow path across all $m$ tapes** — the bridge to Eq. (3)/Result 1.

**It's the strict ultrametric three-point condition.** $\mathbb{E}[D]$ is genuinely ultrametric
(decreasing in MRCA depth) ⇒ **UPGMA is *correct here*, not just popular**: its molecular-clock
assumption is guaranteed by design (simultaneous harvest, constant $\lambda$). ⚠ **Fine print
for the extension:** ultrametric $\mathbb{E}[D]$ needs $\lambda$ shared across *lineages*.
Time-varying-but-lineage-common rate (§3.4; ZGA burst; **A1**) preserves it. State/lineage-varying
rate (**A2** hematopoietic slowdown, **A8** PE copy number) **destroys** it and breaks UPGMA
consistency. **A1 survivable, A2/A8 not** — not stated in the paper, directly relevant to us.

**"Every triplet identifiable" = the key logical move:**
- **Aho et al. 1981 (BUILD):** a consistent set of rooted triples ⇒ unique tree, poly-time.
  Converts global "P(whole tree right)" into local "P(this triple right)" = a one-edge calc.
- **Sufficient, NOT necessary:** real distance methods average over pairs and beat triplets ⇒
  bounds are **conservative lower bounds** (§H.1: NJ/UPGMA outperform triplet score). Note two
  *separate* loosenesses: (i) triplet reduction — conservative, structural; (ii) normal approx
  in Eq. (9) — approximate, either direction. Their "not rigorous bounds per se" = (ii).

**Two failure modes ⇒ two results:**
| Mode | Mechanism | Effect | Governed by | Bound |
|---|---|---|---|---|
| **Tie** | no edit on yellow path $(u,v)$, any tape | $D_{a,b}=D_{a,c}$ | $\lambda,\ell,d,m$ | $B_\infty$ §3.1.1 |
| **Inversion** | identical subseq arises independently on $(u,c)$ | $D_{a,c}\downarrow$ below $D_{a,b}$ | $q$ | $B_q$ §3.1.2 |

Setting $q=0$ deletes the inversion row ⇒ $B_\infty$ derivable in half a page.

## H.6.4 ⚠ Assumptions smuggled into Eqs. (1)–(2) — A-table candidates

1. **All $m$ tapes share $k$ and $\lambda$** (SciPhy has per-tape $r_z$, $N_z$). Heterogeneity
   turns every $(\cdot)^m$ into $\prod_i(\cdot)$ — mild, but §3.3 "how many tapes" answers
   become tape-set-specific.
2. **⚑⚑ Tape independence given tree (A5) — NOT benign.** The whole framework's power is the
   $m$-th power $p_0^m$. Per-cell frailty (§0.4 L3: shared PE dosage, cell-cycle, pseudo-
   processivity) makes tapes positively correlated ⇒ $\Pr(\text{all }m\text{ silent})>p_0^m$.
   **⇒ their bounds are anti-conservative in the one direction that matters** — every other
   looseness is conservative. Embryo #6 (no PEmax ⇒ effective $m=0$ despite 5 TAPEs) is the
   extreme. **Publishable-scale criticism; lands on the parameter §3.3's design advice is built
   from.**
3. **No dropout (A6):** $S^i_{k'}(v)$ always observed; ~50% of mouse matrix missing. Eq. (1)
   needs a missing-tape rule (drop → breaks cross-triple comparability of $D$; impute → not
   innocuous). Unaddressed.
4. **Ultrametric:** fine by design (§1c.1) but load-bearing — it's what legitimises UPGMA.
5. **$0$ = unedited conflated with unobserved** if real data fed in (same trap as line 920).

## H.6.5 Eq. (3) — $p_0$, the no-shared-edit-on-an-edge probability

$$\Pr(X^i_{u,v}=0)=\underbrace{f_k(k,\lambda d_u)}_{\text{saturated at }u}
+\underbrace{\big(1-f_k(k,\lambda d_u)\big)}_{\text{not saturated at }u}\underbrace{f(0,\lambda(d_v-d_u))}_{\text{no edit on }(u,v)}
\;\le\; f_k(k,\lambda d)+\big(1-f_k(k,\lambda d)\big)f(0,\lambda\ell)=:p_0(k,\ell,\lambda,d)$$

$X^i_{u,v}$ = shared edits on tape $i$ along edge $(u,v)$. It is **0 in exactly two disjoint
ways** — and the disjunction is *forced by non-additivity* (H.6.1 prop. 4), it is not a
modelling choice:
- **already saturated at $u$:** no capacity left ⇒ $f_k(k,\lambda d_u)=\texttt{gammainc}(k,\lambda d_u)$;
- **not saturated, but no event fires on the edge:** $(1-f_k(k,\lambda d_u))\cdot e^{-\lambda(d_v-d_u)}$
  (uses $f(0,\cdot)=e^{-\lambda\cdot}$).
Mutually exclusive and exhaustive ⇒ just add. (MC-verified: e.g. $k{=}6,\lambda{=}10,d_u{=}0.3,
d_v{=}0.5$ ⇒ analytic 0.2079, MC 0.2082.)

**The two bounding substitutions** (make it depend on $(k,\ell,\lambda,d)$ only, monotonically
worsening the estimate):
- $d_u\le d$ (**max depth of internal-split starts**) ⇒ raises the saturation term. ⚠ higher
  saturation ⇒ **higher** $p_0$ (a *full* tape can't record the split) — this is why $d$ is
  taken as a *max*, the pessimistic direction.
- $d_v-d_u\ge \ell$ (**min branch length**) ⇒ $e^{-\lambda(d_v-d_u)}\le e^{-\lambda\ell}$,
  raises the no-event term.
Both push $p_0$ **up** ⇒ $p_0$ is an **upper bound on the per-tape non-resolution prob**
(MC-verified: true 0.21 ≤ Eq3 0.61, etc.). Paper notes it "is not tight even" under synchronous
dense sampling, because it still uses max depth $d$.

**Then the $m$-th power (⚠ the A5-fragile step):** tapes independent ⇒
$\Pr(\text{no edit on }(u,v)\text{ on *any* of }m\text{ tapes})\le p_0^m$. With $q=0$,
irreversibility means *one* edit anywhere on the yellow path resolves *every* triple through $u$
(the edit is inherited by all of $u$'s descendants below $v$, absent in $c$'s subtree) ⇒
$p_0^m$ = **upper bound on P(split at $u$ not resolved)**.

**⇒ the informative-window story, now at edge level:** $p_0$ is U-shaped in $\lambda$. Small
$\lambda$: $e^{-\lambda\ell}\to1$, no edits, ties. Large $\lambda$: $f_k(k,\lambda d)\to1$, tapes
saturate before the split, also fails. Minimised at intermediate $\lambda$ — same window as
H.6.1(3)/§H.1(a). $m$ deepens the well ($p_0^m$) but doesn't move its floor in $\lambda$.

## H.6.6 Result 1 ($B_\infty$) — the first reconstruction bound

$$\boxed{\;\Pr(\text{exact reconstruction})\ \ge\ 1-(n-2)\,p_0(k,\ell,\lambda,d)^{\,m}\;}\qquad(q=0)$$

**Derivation = union bound over internal splits.**
- Tree on $n$ tips, ultrametric binary ⇒ $n-1$ internal nodes (§1c.1), of which the origin/root
  structure leaves **$n-2$ internal splits** whose resolution is at risk (traverse from the
  stem terminus, union-bound over the $n-2$ internal branches — they take a union bound because
  they can't assume independence between different splits).
- Each unresolved w.p. $\le p_0^m$ (H.6.5).
- $\Pr(\text{any split fails})\le (n-2)p_0^m$ (Boole) ⇒ complement is the bound.

**Reading it:**
- **Only $q=0$** — no homoplasy. Result 2 ($B_q$) restores it. $B_\infty$ is the ceiling: best
  case, infinite alphabet / uniform $\xi$.
- **⚠ Vacuous when $(n-2)p_0^m\ge1$** — goes negative (MC table: $m{=}10$ ⇒ bound $-6.4$;
  $\lambda{=}12$ oversaturates ⇒ $p_0=0.97$, bound $-50$). A union bound over $n-2$ terms is
  only useful once $p_0^m$ is driven below $1/(n-2)$, i.e. **$m$ must clear a threshold set by
  $n$** before *any* guarantee exists. This is the mathematical form of §H.1(d): the constraint
  is $m$ (tapes) and $\ell$ (resolution) — $n$ enters only weakly, as $\log n$, via the
  threshold $p_0^m<1/(n-2)$.
- **Design use (their §3.3):** invert it. Fix accuracy $c=1-\epsilon$, pick $\lambda^*$
  minimising $p_0$, solve $m^*=\lceil\log((1-c)/(n-2))/\log p_0(k,\ell,\lambda^*,d)\rceil$.
  This is where "$k{=}5$ ⇒ ~30 tapes for 512 tips at $\ell{\approx}0.1$" comes from (§H.1(d)).
- **Sensitivity ordering:** through $p_0^m$, sensitivity to $\lambda,\ell,m$ is exponential;
  to $n$, logarithmic. ⇒ **resolution $\ell$ and tape count $m$ dominate; sample size $n$ barely
  matters.** Reframes the scale question exactly as §H.1(d) already logs it.

**For us:**
- The $q=0$ ceiling is the *good* case; ENGRAM pushes $q$ up (§H.1(c)) so real performance sits
  below Result 1 and needs Result 2.
- The A5-fragility (H.6.4 #2) means the true exponent is $<m$, so even Result 1 is optimistic on
  real data with per-cell frailty. **Both corrections point the same way: Result 1 over-promises
  on ENGRAM data.** Quantifying that gap is a concrete contribution.

## H.6.7 Eq. (5) — $h_{k'}$, the homoplasy engine (their §3.1.2)

**Where we are.** §3.1.2 turns on $q>0$. The new failure mode is *inversion*: $c$ independently
acquires the same leading edits as $a,b$, shrinking $D_{a,c}$ below $D_{a,b}$ (H.6.2(d)). Eq. (5)
is the single primitive that quantifies it: **how long a shared prefix arises purely by chance
on two independent paths.** Everything $q$-dependent in the rest of the paper is built from $h$.

### The setup display

Two paths, $n_a$ and $n_c$ edits acquired independently. Given $n_a,n_c$, the probability of an
identical sequence of length $x$ from the first position:
$$q^x \ \text{(if the shorter path has no site } x{+}1)\qquad\text{vs}\qquad q^x(1-q)\ \text{(otherwise)}$$
$q^x$ = the first $x$ characters collide, i.i.d. w.p. $q$ each. The $(1-q)$ = **position $x+1$
must *differ***, or the shared prefix would be longer than $x$. This is $\Pr(\text{prefix}=x)$
exactly, not $\ge x$.

⚠ **Minor inconsistency in the paper.** The setup display gives the condition as "$q^x$ if
$n_a=k$"; the sentence after Eq. (5) gives it as "multiply by $1-q$ only if the length of the
**shorter path is strictly greater than $x$**", and Eq. (5)'s exponent is $\mathbf 1(i>x)$.
**The latter two are operative and mutually consistent; read the first display as the saturation
edge case ($x=n_a=k$).** The correct condition is $\min(n_a,n_c)>x$: you only need position
$x+1$ to differ if position $x+1$ *exists on both paths*. If the shorter path stopped at exactly
$x$ edits, the prefix ends by exhaustion, no $(1-q)$ needed.

### Equation (5) as printed

$$h_{k'}\big(x,\lambda(1-d),q\big)=\sum_{i=x}^{k'}\Big[f_{k'}(i,\cdot)^2\,q^x(1-q)^{\mathbf 1(i>x)}
\;+\;2f_{k'}(i,\cdot)\,q^x(1-q)^{\mathbf 1(i>x)}\!\!\sum_{j>i}^{k'}\!f_{k'}(j,\cdot)\Big]$$

**Arguments:** $k'$ = *remaining* capacity (sites still writable after what was consumed
upstream); $\lambda(1-d)$ = expected edits on a path from depth $d$ **down to the tips at depth 1**
— the two paths in question are $v\to a$ and $v\to b$, or $u\to c$, all running to the present.
(Upper limit printed as $k$ in the paper; harmless, since $f_{k'}(i,\cdot)=0$ for $i>k'$.)

**The two terms** are the paper's hand-decomposition of "min of two i.i.d. counts":
- first: both paths have **exactly $i$** edits ⇒ $f_{k'}(i)^2$;
- second: shorter has $i$, longer has $j>i$ ⇒ $f_{k'}(i)f_{k'}(j)$, **doubled** for the two
  orderings (which path is the short one).
The $(1-q)$ exponent uses the **shorter** length $i$ in both terms. ✓ consistent with the prose.

### ⚑ Eq. (5) collapses — much cleaner than printed (verified)

Let $S_i=\Pr(\text{len}\ge i)$, $M=\min(n_a,n_c)$ with $n_a,n_c\overset{iid}\sim f_{k'}(\cdot,r)$.
The bracket is $\xi_i^2+2\xi_i\sum_{j>i}\xi_j=\xi_i(2S_i-\xi_i)=S_i^2-S_{i+1}^2=\Pr(M=i)$. Hence

$$\boxed{\;h_{k'}(x,r,q)\;=\;q^x\Big[\Pr(M=x)\;+\;(1-q)\,\Pr(M>x)\Big]\;}$$

Equivalently, and this is the real content:
> **$X\mid M \sim$ Geometric$(1-q)$ censored at $M$**, where $M=\min$ of two i.i.d. censored
> Poisson path lengths. **Homoplasy is a geometric race — each site independently "fails to
> collide" w.p. $1-q$ — censored by whichever path runs out of capacity first.**
> Same censoring pattern as $f_k$ itself (H.6.1), one level up. The double sum is nothing but
> the textbook min-of-two-iid identity written out by hand.

**Verified numerically** (paper form vs closed form vs Monte Carlo of the generative process,
agreement to 4 dp across $k'\in\{4,6,9\}$, $r\in\{1,3,5,8\}$, $q\in\{1/64,1/16,1/4\}$):

| $k'$ | $\lambda$ | $q$ | $h(0)$ | $h(1)$ | $h(2)$ | $h(3)$ |
|---|---|---|---|---|---|---|
| 6 | 3 | 1/4 | 0.7743 | 0.1856 | 0.0349 | 0.0047 |
| 6 | 3 | 1/16 | 0.9436 | 0.0539 | 0.0024 | 0.0001 |
| 6 | 8 | 1/4 | 0.7502 | 0.1877 | 0.0469 | 0.0116 |
| 9 | 5 | 1/64 | 0.9846 | 0.0152 | 0.0002 | ~0 |

**$h$ is a proper pmf over $x\in\{0,\dots,k'\}$, summing to exactly 1** (conditional on $M$,
the censored geometric sums to $\sum_{x<M}q^x(1-q)+q^M=1$). Useful invariant for implementation.

### What it says quantitatively

Mean spurious prefix (uncensored limit) $=q/(1-q)$:

| $q$ | $1/64$ | $1/16$ | $1/8$ | $1/4$ |
|---|---|---|---|---|
| $\mathbb{E}[\text{spurious shared sites}]$ | 0.016 | 0.067 | **0.143** | **0.333** |

⇒ **The competition that decides $B_q$ vs $B_\infty$:** the yellow path contributes $\approx\lambda\ell$
*genuine* shared edits; homoplasy contributes $\approx q/(1-q)$ *spurious* ones to the out-group.
**When $\lambda\ell\lesssim q/(1-q)$, homoplasy wins and reconstruction fails.** This is the
mechanism behind §H.1's "$B_\infty$ significantly overestimates accuracy under low rates at
$q=1/4$" — at low $\lambda$ the real signal shrinks toward the noise floor, which is *fixed* by $q$.
Recall §1c.2 line 944: $q=\sum_i \xi_i^2\ge 1/j$ (Cauchy–Schwarz, equality iff uniform $\xi$), so
the mouse's $j=8$ floor is $q\ge0.125$ ⇒ **≥0.14 spurious sites per comparison, unavoidable.**

> ⚑ **For ENGRAM this is the sharp form of §H.1(c).** Fine time-resolution means small $\ell$;
> strong signal means peaked $\xi$ means large $q$. The two design goals push $\lambda\ell$ and
> $q/(1-q)$ toward each other from opposite sides. **The feasible region is where
> $\lambda\ell \gg q/(1-q)$** — that single inequality is the cleanest one-line summary of the
> experimental-design constraint, and it is not stated anywhere in the paper.

### Where $h$ gets used (Eqs. 6–7, next session)

- **Eq. (6), out-group** $\Pr(X^i_{\text{out}}=x)=\sum_{y'=0}^{k}f_k(y',\lambda d_u)\,
  h_{k-y'}(x-y',\lambda(1-d_u),q)$ — $y'$ genuine shared edits above $u$ (real common ancestry),
  then $x-y'$ **purely spurious** ones below, with capacity reduced to $k-y'$.
- **Eq. (7), in-group** adds the middle factor $f_{k-y'}(y,\lambda\ell)$ — the yellow path — before
  applying $h$ from $v$ down. **The in/out asymmetry is exactly that one extra term.** That is
  the entire signal, and Result 2 is the probability it survives the noise in $h$.

## H.6.8 Eqs. (6)–(8) — the two counts and the contest between them

### The one idea

**Resolution is a contest between two numbers.** Since $D_{a,b}=\sum_i(k-k_i')$ and $k$ is
constant, Eq. (2) $D_{a,b}<D_{a,c}$ is *identically* the statement
$$\sum_i k_i'(a,b)\;>\;\sum_i k_i'(a,c)\qquad\Longleftrightarrow\qquad \sum_i X^i_{\text{in}}>\sum_i X^i_{\text{out}}.$$
$X_{\text{in}}$ = shared prefix length between $a,b$; $X_{\text{out}}$ = between $a,c$. **Eq. (6)
is the pmf of one, Eq. (7) the pmf of the other, Eq. (8) says who wins.** Everything else in
§3.1.2 is bookkeeping. ⚠ The prose defining $X_{\text{in}}$ as edits "which arise *after* the
three lineages diverge at $u$" is misleading — the equations plainly include the pre-$u$ term
$y'$ in **both**. Trust the equations.

### The three zones and the budget

```
             origin ──── u ──── v ──── tips
  GREEN  origin→u   (len d_u)      : real, shared by a,b,c  → in BOTH counts, cancels
  YELLOW u→v        (len ≥ ℓ)      : real, shared by a,b    → in X_in ONLY  ⇐ THE SIGNAL
  BELOW  v→a,v→b / u→c (to depth 1): private; agreement only by chance → homoplasy, h()
```
$k$ sites is a **budget spent top-down**: green consumes $y'$, yellow consumes $y$, whatever
remains is available for spurious agreement below. Hence the capacity cascade
$k\to k-y'\to k-y-y'$.

### Eq. (6) — out-group: real + fake

$$\Pr(X^i_{\text{out}}=x)=\sum_{y'=0}^{k} \underbrace{f_k(y',\lambda d_u)}_{y'\text{ green edits}}\;
\underbrace{h_{k-y'}\big(x-y',\,\lambda(1-d_u),\,q\big)}_{x-y'\text{ spurious, remaining capacity}}$$

$a$ and $c$ share **two** things: the genuine green prefix, and a chance extension. Both their
post-$u$ paths run to depth 1 ⇒ both of length $1-d_u$ ⇒ $h$'s two-i.i.d.-paths setup is exactly
right. Marginalise over $y'$.

### Eq. (7) — in-group: real + **more real** + fake

$$\Pr(X^i_{\text{in}}=x)=\sum_{y=0}^{x}\sum_{y'=0}^{k}
f_k(y',\lambda d_u)\;\underbrace{f_{k-y'}(y,\lambda\ell)}_{\textbf{THE SIGNAL}}\;
h_{k-y-y'}\big(x-y-y',\,\lambda(1-d_v),\,q\big)$$

**Identical to Eq. (6) except for one inserted factor.** Side by side:

| Zone | Eq. (6) out-group | Eq. (7) in-group |
|---|---|---|
| green (real) | $f_k(y',\lambda d_u)$ | $f_k(y',\lambda d_u)$ — same |
| **yellow (real)** | **absent** | $f_{k-y'}(y,\lambda\ell)$ ⇐ **the entire signal** |
| below (fake) | $h_{k-y'}(x-y',\lambda(1-d_u),q)$ | $h_{k-y-y'}(x-y-y',\lambda(1-d_v),q)$ — later start, less capacity |

⇒ **The whole theory reduces to: does one extra $f(\cdot,\lambda\ell)$ factor outrun the noise
in $h(\cdot,q)$?** That is $\lambda\ell$ vs $q/(1-q)$ again (H.6.7), now exact instead of heuristic.
$\ell$ is used in place of $d_v-d_u$ — the same conservative substitution as Eq. (3).

### ⚑ The chaining trick — non-additivity resolved

H.6.1(4) said censored Poissons **don't add**. But they **chain exactly if you decrement the
capacity**:
$$\min(P_1,k)\;+\;\min\big(P_2,\,k-\min(P_1,k)\big)\;=\;\min(P_1+P_2,\,k)\quad\text{(exact, both cases)}$$
So $f_k(y',\lambda d_u)\,f_{k-y'}(y,\lambda\ell)$ is not an approximation — it is the honest joint
law. **This is the same conditioning move as Eq. (3)'s disjunction, generalised.** Eq. (3)
conditioned on "saturated or not"; Eqs. (6)–(7) condition on *how much budget is left*. Same idea,
finer grain. Good mental model: **the tape is a budget, and every equation in this section is
"spend from the top, pass the remainder down."**

### Eq. (8) — the contest

$$\Pr\Big(\sum_{i=1}^m X^i_{\text{in}}-\sum_{i=1}^m X^i_{\text{out}}\le 0\Big)$$
$=\Pr(\text{triplet not resolvable})$. Note **$\le$**, not $<$: a tie is a failure (Eq. 2 is strict).
Exact via $m$-fold convolution when $mk$ small; hence the normal approximation in Eq. (9).

### Verification (Eqs. 6–7 vs direct triplet simulation)

$k{=}6,\lambda{=}8,d_u{=}0.35,d_v{=}0.55,q{=}1/4$, 400k sims. Both proper pmfs (sum $=1.000000$):

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| Eq. 6 out | .0458 | .1397 | .2144 | .2210 | .1721 | .1081 | .0991 |
| MC out | .0453 | .1400 | .2154 | .2200 | .1716 | .1082 | .0996 |
| Eq. 7 in | .0094 | .0436 | .1014 | .1578 | .1844 | .1729 | .3306 |
| MC in | .0092 | .0437 | .1018 | .1573 | .1831 | .1730 | .3320 |

### ⚑⚑ NEW FINDING — $X_{\text{in}}$ and $X_{\text{out}}$ are strongly positively correlated, and Eq. (9) ignores it

Eq. (9) combines dispersions as $\sigma_{\text{in}}+\sigma_{\text{out}}$ with **no covariance term**
— i.e. it treats the two counts as independent. **They are not**: on the same tape they share the
same green-path realisation $y'$ (and are further coupled through $N_y$, $N_a$ and the shared
capacity budget). Measured at the parameters above:

$$\text{corr}(X_{\text{in}},X_{\text{out}})=\mathbf{0.68},\qquad
\mathrm{Var}(X_{\text{in}}-X_{\text{out}})=1.65\ \text{true}\ \text{vs}\ 5.19\ \text{assuming independence}\ (\mathbf{+215\%})$$

**Direction:** $\mu_{\text{in}}-\mu_{\text{out}}>0$ always (the yellow term), and for $Z\sim N(\mu,\sigma^2)$
with $\mu>0$, $\Pr(Z\le0)=\Phi(-\mu/\sigma)$ **increases** with $\sigma$. ⇒ **inflated variance ⇒
inflated failure probability ⇒ the bound is conservative.** Magnitude is large:

| $m$ | 1 | 3 | 5 | 10 | 20 | 30 |
|---|---|---|---|---|---|---|
| TRUE $\Pr(\text{fail})$ | .3056 | .0630 | .0178 | .00105 | .00001 | ~0 |
| independence assumption | .3678 | .2060 | .1314 | .04996 | .00900 | .00181 |
| over-estimate factor | 1.2× | 3.3× | 7.4× | **48×** | **900×** | — |

> ⚑ **This explains an observation the paper reports but does not account for:** *"$B_q$ is much
> more robust, and we do not find any parameter regimes in which this bound is violated. It is,
> however, not particularly tight."* **The un-modelled positive covariance is the reason for
> both halves of that sentence** — never violated (conservative direction) and never tight
> (1–3 orders of magnitude at realistic $m$).

**Bookkeeping of the three correlation issues so far — they do NOT all point the same way:**

| Correlation | Modelled? | Direction of error |
|---|---|---|
| $X_{\text{in}}$ vs $X_{\text{out}}$ within a tape | ✗ ignored (Eq. 9) | **conservative** — bound too pessimistic, large effect |
| Between different splits/triplets | ✗ avoided by Boole | **conservative** — union bound |
| **Between tapes (row A5, per-cell frailty)** | ✗ assumed independent | **⚠ ANTI-conservative** — bound too optimistic |

⇒ For us: the paper's headroom is larger than it looks *and* its one unsafe assumption is the one
we care about. **Both are quantifiable.** A corrected $B_q$ that (i) keeps the covariance and
(ii) puts a frailty term on the tapes is a concrete, self-contained methods contribution.

## H.6.9 Eqs. (9)–(10) — the normal approximation and the worst-case depth

### Why a normal appears at all — nothing biological

**$m$ (tape count) is the sample size in a CLT.** Define the per-tape **margin**
$Z^i=X^i_{\text{in}}-X^i_{\text{out}}$ — one tape's "vote" on whether the triplet resolves.
Tapes are i.i.d. (A5), so Eq. (8) is
$$\Pr\Big(\sum_{i=1}^m Z^i\le 0\Big),\qquad Z^i\ \text{i.i.d., bounded on }[-k,k].$$
A sum of $m$ i.i.d. bounded integer rvs ⇒ CLT ⇒ approximately normal. **There is no Gaussian
anywhere in the editing process.** The normal is purely a computational stand-in for the $m$-fold
convolution of $Z$'s pmf. Nothing is being *modelled*; something is being *approximated*.

Measured skewness of $Z$ at $k{=}6,\lambda{=}8,q{=}1/4$: **$-0.25$** — mild, so Berry–Esseen error
$\sim\text{skew}/\sqrt m$ is small. The CLT is well-behaved here; that is not the problem.

### Notation: $\Phi(\alpha,\mu,\sigma)$

Normal CDF with mean $\mu$, dispersion $\sigma$, **evaluated at $\alpha$** — i.e.
$\Phi\big((\alpha-\mu)/\text{sd}\big)$. Unusual way to write it; $\alpha$ is the *evaluation point*,
not a significance level.

### The continuity correction $\alpha$

$S=\sum Z^i$ is **integer-valued**, so $\Pr(S\le0)=\Pr(S<1)$ and a continuous approximation
should be evaluated at the midpoint $\mathbf{0.5}$ (textbook continuity correction). They use
$\boldsymbol{\alpha=1}$ instead — deliberately overshooting, because $\mu_S>0$ so evaluating
further right *raises* the failure probability. Their stated reason ("$\alpha=0.5$ occasionally
leads an overestimate of the reconstruction probability for small $m$") is confirmed below.

### ⚠⚠ Two notation problems in Eq. (9) as printed

$$\Pr\Big(\sum X^i_{\text{in}}-\sum X^i_{\text{out}}\le0\Big)\approx\Phi\big(\alpha,\ \mu_{\text{in}}-\mu_{\text{out}},\ \sigma_{\text{in}}+\sigma_{\text{out}}\big)$$

1. **$m$ is missing.** $\mu_{\text{in}}$ is defined as the **per-tape** mean $E[X^i_{\text{in}}]$,
   but $S$ has mean $m(\mu_{\text{in}}-\mu_{\text{out}})$ and variance $m(\sigma^2_{\text{in}}+\sigma^2_{\text{out}})$.
   As literally printed Eq. (9) **has no $m$ in it** — impossible, since Eq. (10) declares
   $p^*_{\text{trip}}(k,\ell,\lambda,q,m)$. Verified: the printed form is constant in $m$
   (0.468959 at every $m$). **Typo; read in the $m$.**
2. **Variance or SD?** They define $Var[X^i]=\sigma^2$, so "$\sigma_{\text{in}}+\sigma_{\text{out}}$"
   literally adds **standard deviations** — wrong for independent sums (variances add). Adding SDs
   is *also* conservative ($\sigma_A+\sigma_B\ge\sqrt{\sigma_A^2+\sigma_B^2}$) but wildly loose.
   Numerics below say they must mean **variances**; the add-SD reading is off by ~11× at $m=30$.

### Numerical check — exact vs. the variants

$k{=}6,\lambda{=}8,q{=}1/4,\ell{=}0.2,d_u{=}0.35$. "EXACT" = $m$-fold convolution under the
paper's *own* independence assumption (so this isolates the CLT error only).

| $m$ | EXACT conv | $\alpha{=}1$, add **var** | $\alpha{=}0.5$ | $\alpha{=}1$, add **SD** | as printed (no $m$) |
|---|---|---|---|---|---|
| 1 | 0.36676 | 0.45615 | 0.37082 | 0.46896 | 0.46896 |
| 3 | 0.20533 | 0.24265 | 0.20481 | 0.31083 | 0.46896 |
| 5 | 0.13143 | 0.15108 | 0.12924 | 0.23279 | 0.46896 |
| 10 | 0.04996 | 0.05502 | 0.04771 | 0.12921 | 0.46896 |
| 20 | 0.00887 | 0.00918 | 0.00804 | 0.04769 | 0.46896 |
| 30 | 0.00174 | 0.00170 | 0.00150 | 0.01919 | 0.46896 |
| 50 | 0.000075 | 0.000066 | 0.000058 | 0.00344 | 0.46896 |

- **$\alpha{=}0.5$ dips below exact from $m\ge3$** ⇒ anti-conservative ⇒ exactly why they chose
  $\alpha=1$. Their stated justification checks out.
- **$\alpha{=}1$ + add-variances tracks exact well** and is conservative up to $m\approx20$.
  ⚠ **But it goes slightly anti-conservative at $m\gtrsim30$** (0.00170 vs 0.00174; 0.000066 vs
  0.000075 — a 12% *under*estimate of failure at $m=50$). Small in absolute terms, but the
  "conservative" claim is not uniform in $m$. Worth knowing before quoting the bound as safe.
- **Add-SDs** is ~11× too pessimistic at $m=30$ ⇒ almost certainly not the intended reading.

### ⚑ The approximation is a convenience, not a necessity

They write "*for small values of $mk$ we can compute this directly as an $m$-fold convolution;
however, in general an approximation is necessary.*" **Measured: the exact 30-fold convolution
takes 0.13 ms.** Support of $S$ is $2mk+1$ points; repeated `np.convolve` (or one FFT) is
$O(mk\log mk)$. For every parameter set in the paper this is instant.

> ⇒ **Replacing Eq. (9) with the exact convolution is a trivial code change that removes the
> CLT error entirely** — and it removes the $m$-scaling ambiguity, the $\sigma$-vs-$\sigma^2$
> ambiguity, and the continuity-correction fudge in one stroke. Cheap improvement; take it.

### ⚑ The irony that matters for us

The normal approximation **needs $m$ large**. §3.3's entire purpose is **finding the minimum
$m$**. So the approximation is least reliable exactly where the paper leans on it hardest — and
at $m=1$–3 the error is 10–25%. They concede this ("*a significant limitation … is that $m$ needs
to be large*"). ⇒ **Any $m^*$ we quote from $B_q$ at small $m$ should be recomputed exactly.**

### Eq. (10) — $p^*_{\text{trip}}$, worst case over depth

$$p^*_{\text{trip}}(k,\ell,\lambda,q,m)=\max_{d'\in[0,d]}\Phi\big(1,\ \mu_{\text{in}}-\mu_{\text{out}},\ \sigma_{\text{in}}+\sigma_{\text{out}}\big)$$

**Why a max.** $\mu_{\text{in}},\mu_{\text{out}},\sigma$ all depend on **where in the tree the
triplet sits** — i.e. on $d_u=d'$ — via Eqs. (6)–(7). Result 2 is a Boole union bound over *all*
$\binom n3$ triplets, and a union bound needs **one** number that upper-bounds every triplet's
failure probability. So: take the worst depth. Same logical move as Eq. (3)'s $d_u\le d$, now
done by explicit optimisation instead of a crude substitution.

⚠ **Wording bug:** the paper says "this **minimum** occurs at the maximal depth" / "this
**minimum** can occur higher in the tree", but Eq. (10) is a **max**. They mean the minimum
*reconstruction* probability = maximum *failure* probability. Read accordingly.

**Why the worst case is usually deepest.** Two competing effects as $d'$ increases:
- ↑ failure: more budget spent above $u$ ⇒ **less capacity left for the yellow path to write the
  distinguishing edits**. In the limit the tape saturates before $u$ and the signal is
  structurally unwritable. (This is the paper's "irreversible nature of edits and limited number
  of target sites.")
- ↓ failure: paths below are shorter ⇒ less runway for homoplasy.
Usually the first dominates ⇒ max at $d'=d$.

**Verified, both regimes** ($\ell=0.15$, $m=10$, scan $d'$ on a 0.05 grid):

| Regime | argmax $d'$ | max allowed | $p_{\text{trip}}$ at $d'=0$ → $0.75$ |
|---|---|---|---|
| A: $k{=}6,\lambda{=}8,q{=}1/16$ (fast, diverse) | **0.85 (boundary)** | 0.85 | 0.0013 → 0.276, monotone ↑ |
| B: $k{=}13,\lambda{=}2,q{=}1/4$ (slow, low-div) | **0.75 (interior)** | 0.85 | 0.257 → 0.385, turns over |

✓ Reproduces their claim exactly: **high $k$, high $q$, low $\lambda$ moves the worst case off the
boundary.** Mechanism: with $k{=}13$ and $\lambda{=}2$ (≈2 expected edits vs 13 sites) the budget
**never** exhausts, so the dominant ↑ effect is switched off and the homoplasy-runway term wins at
the deepest depths. ⇒ **You cannot just evaluate at $d'=d$; the optimisation is real.** Note this
also means Result 1's crude "take $d_u\le d$" substitution is not merely loose but can point at
the wrong depth entirely.

## H.6.10 Result 2 / Eq. (11) — $B_q$, and why it is so much weaker than $B_\infty$

$$\boxed{\;\Pr(\text{exactly reconstruct }\mathcal T\text{ on }n\text{ tips})\;\ge\;1-\binom{n}{3}\,p^*_{\text{trip}}\;}\qquad(0<q<1)$$

Boole over **all $\binom n3$ triplets**, each failing w.p. $\le p^*_{\text{trip}}$ (Eq. 10).
Structurally identical to Result 1 — only the *unit of failure* changed.

### ⚑ Why $\binom n3$ here but $(n-2)$ in Result 1

| | Result 1 ($q=0$) | Result 2 ($q>0$) |
|---|---|---|
| unit | $n-2$ internal **branches** | $\binom n3$ **triplets** |
| why | one edit on the yellow path resolves **every** triplet through that branch *at once* — the edit is deterministically inherited by all of $v$'s descendants and absent from $c$'s side | homoplasy is **triplet-specific**: whether $c$ accidentally matches depends on *which $c$*. Two triplets sharing the same $(u,v)$ can have different outcomes ⇒ **no collapse** |

**The collapse at $q=0$ is the whole reason Result 1 is tight.** Turning $q$ on destroys it.

$$\binom n3\Big/(n-2)=\frac{n(n-1)}{6}:\quad n{=}128\to \mathbf{2{,}709\times},\quad n{=}512\to \mathbf{43{,}605\times},\quad n{=}1000\to \mathbf{166{,}500\times}$$

**Vacuity thresholds** (bound is negative until the per-unit failure prob clears these):

| $n$ | Result 1 needs $p_0^m<$ | Result 2 needs $p^*_{\text{trip}}<$ |
|---|---|---|
| 128 | $7.9\times10^{-3}$ | $2.9\times10^{-6}$ |
| 512 | $2.0\times10^{-3}$ | $4.5\times10^{-8}$ |
| 1000 | $1.0\times10^{-3}$ | $6.0\times10^{-9}$ |

### ⚑⚑ NEW FINDING — the paper's explanation for non-tightness is the *minor* cause

Paper: *"$B_q$ … does not reduce to $B_\infty$ when $q=0$, **due to the fact that we must bound
over all triplets**."* That is true but accounts for only a constant factor $n(n-1)/6$.
**The dominant cause is that Eq. (9) estimates an extreme-tail probability with a CLT.**

At $q\to0$ the truth is exactly $p_0^m$ (triplet fails iff no yellow edit on any tape).
Decomposed at $\lambda^*{=}4.5$, $k{=}6$, $\ell{=}0.15$, worst depth $d'{=}0.85$:

| $m$ | TRUTH $p_0^m$ | indep. + **exact** convolution | indep. + **normal** (the paper) |
|---|---|---|---|
| 5 | $7.9\times10^{-2}$ | $3.4\times10^{-1}$ | $3.8\times10^{-1}$ |
| 10 | $6.2\times10^{-3}$ | $2.6\times10^{-1}$ | $2.9\times10^{-1}$ |
| 20 | $3.8\times10^{-5}$ | $1.7\times10^{-1}$ | $1.8\times10^{-1}$ |
| 30 | $2.4\times10^{-7}$ | $1.2\times10^{-1}$ | $1.3\times10^{-1}$ |
| 40 | $1.5\times10^{-9}$ | $8.6\times10^{-2}$ | $9.1\times10^{-2}$ |

Per-triplet inflation: **46× at $m{=}10$, $5.3\times10^{5}$ at $m{=}30$, $8\times10^{11}$ at
$m{=}60$** — and it **grows without bound in $m$**, whereas the $\binom n3$ prefactor is constant
in $m$. At $m=30,n=128$ the tail error beats the prefactor by ~200×.

**Root cause, and it is simple:** at $q=0$, $Z^i=(\text{yellow edits})\ \ge 0$ **always**. So
$\sum_i Z^i\le0$ iff *every* $Z^i=0$ — a pure extreme-tail event. **Both the independence
assumption and the normal put probability mass on negative values that can never occur.**
⚠ Correcting H.6.9's claim: the decomposition above shows **the independence assumption is the
dominant error** (0.12 vs $2.4\times10^{-7}$), and the normal adds only a little on top
(0.128 vs 0.120). **Fixing the covariance matters far more than replacing the CLT.**

> **The general principle worth carrying:** Eq. (8) asks for a **large-deviation** probability;
> the CLT is a **central**-limit statement. A CLT controls the centre with *absolute* error
> $O(1/\sqrt m)$ — but the target here is $\sim10^{-7}$. An absolute error of $0.1$ swamps a
> $10^{-7}$ target by six orders of magnitude. **You cannot estimate a rare-event probability
> with a CLT**; you need exact convolution (0.13 ms, H.6.9) or a Chernoff/large-deviation bound.

### Practical cost, at the optimal rate

$k{=}6,\ \ell{=}0.15,\ d{=}0.85$; $\lambda^*=4.50$ (minimises Eq. 3), $p_0=0.6015$:

| $n$ | $m^*$ for 90% from $B_\infty$ | $m^*$ for 90% from $B_q$ | ratio |
|---|---|---|---|
| 128 | **15** | **534** | 36× |
| 512 | **17** | **706** | 42× |

⇒ **$B_q$'s $m^*$ numbers are ~1.5 orders of magnitude too large and should not be used as design
targets.** Note also how weakly both scale in $n$ (15→17 for a 4× larger tree) — §H.1(d) again.

### How to actually use the two bounds

The paper's own guidance is right, for the right reason:
- *"We include $B_\infty$ in our results since it is a tight bound in the case of $q=0$, whereas
  $B_q$ is not. Therefore, estimates derived from $B_\infty$ may be useful in high diversity
  settings."* ⇒ **$B_\infty$ is the usable one.**
- $B_q$ is a **robustness check**: it confirms the *direction* (homoplasy hurts, and hurts more at
  low $\lambda$ / high $q$) without giving usable *magnitudes*.
- ⇒ For our design work: **quote $m^*$ from $B_\infty$, use $B_q$ only qualitatively**, and if we
  need real numbers at moderate $q$, compute them ourselves (see below).

### ⚑ Two concrete improvements, both cheap

1. **Keep $\mathrm{Cov}(X_{\text{in}},X_{\text{out}})$ and use exact convolution.** Removes the
   dominant error; would make $B_q\to B_\infty$ as $q\to0$ up to the prefactor. This is the fix
   that matters.
2. **Shrink the prefactor.** Requiring *all* $\binom n3$ triplets is sufficient but nowhere near
   necessary — a classical result (Semple & Steel; Steel 1992) is that a rooted binary tree on $n$
   leaves is determined by as few as **$n-2$** well-chosen rooted triples. ⚠ Caveat: the guarantee
   would then only apply to a reconstruction procedure restricted to that defining set (BUILD on
   those triples), not to UPGMA. Still — **the $\binom n3$ is an artifact of the proof strategy,
   not a fact about the problem.** Pleasing symmetry if it works: $n-2$ branches ↔ $n-2$ triples.

⇒ Combined with the **A5 frailty** correction (H.6.8), (1)+(2) constitute a well-defined,
self-contained methods contribution: *a corrected reconstruction bound for sequential recorders
that is tight at $q\to0$ and honest about tape correlation.*

### Running tally of every approximation in §3.1, and its direction

| # | Approximation | Direction | Magnitude |
|---|---|---|---|
| 1 | triplet reduction (sufficient, not necessary) | conservative | large (real methods beat triplets) |
| 2 | Boole over triplets/branches | conservative | $\binom n3$ vs $n-2$ = $n^2/6$ |
| 3 | $d_u\le d$, $d_v-d_u\ge\ell$ (Eq. 3) | conservative | moderate |
| 4 | $\mathrm{Cov}(X_{\text{in}},X_{\text{out}})=0$ (Eq. 9) | conservative | **dominant** — grows in $m$ |
| 5 | normal for the tail (Eq. 9) | conservative | small on top of #4 |
| 6 | $\alpha=1$ continuity correction | conservative to $m\!\approx\!20$, then mildly anti | small |
| 7 | **tape independence (A5)** | ⚠ **ANTI-conservative** | unknown, potentially large |

**Six conservative, one anti-conservative — and #7 is the one nobody has quantified.**

## H.6.11 §3.2 — Validation & optimal rates

### What §3.2 establishes (four claims)

1. **Accuracy is single-peaked in $\lambda$.** Too slow ⇒ no information; too fast ⇒ tapes
   saturate before the deep splits. Optimum at intermediate $\lambda$. (This is the $p_0$ U-shape
   of H.6.5 showing up in real reconstructions.)
2. **The width of the usable window grows sharply with $k$, and also with $m$.** Not just the peak
   height — the *range of workable rates*. Practically: more sites per tape buys **tolerance to
   getting $\lambda$ wrong**, which matters because $\lambda$ is not precisely controllable.
3. **Both bounds reproduce the shape**, and $B_q$ is never violated in any regime they test;
   $B_\infty$ is violated (overestimates accuracy) at low $\lambda$ when $q$ is high.
4. **Both bounds skew toward *lower* editing rates than the simulations.** Their diagnosis:
   maximising over triplet depth (Eq. 10) **overestimates the saturation effect at high $\lambda$**.
   More pronounced for $B_q$ than $B_\infty$.

### ⚑ Reproduced independently (`fig32.html` / `sim32.py`)

Balanced tree, $n{=}64$, synchronous ($n_g{=}6$, $\ell{=}1/7$, $d{=}6/7$), $m{=}10$, $q{=}1/16$,
100 replicates/point, UPGMA, scored as exact-topology (RF $=0$):

| $k$ | peak accuracy | $\lambda$ with sim $\ge90\%$ | $\lambda$ with $B_\infty\ge90\%$ |
|---|---|---|---|
| 5 | **0.58** (never reaches 90%) | none | none |
| 9 | 0.99 | 6, 8, 10 | 5, 6, 8 |
| 13 | 1.00 | 6, 8, 10, 13, 16 | 5, 6, 8, 10, 13 |

✓ Claims 1, 2 and 4 all reproduce cleanly. **The $B_\infty$ window is shifted left by exactly one
grid step in both $k$** — the paper's "skew towards lower editing rates," confirmed quantitatively.
Also note **$k=5$ cannot resolve a 64-tip tree with 10 tapes at *any* rate** — a hard structural
limit, not a tuning problem. (Typewriter as published is $k=5$; cf. §H.1 "not yet in a regime
where exact reconstruction is possible for ~1000 cells.")

### Fig. 3 / Fig. 4 details worth keeping

- **$q=1/64$ (high diversity):** $B_\infty$ only *slightly* overestimates accuracy at low rates.
- **$q=1/4$ (low diversity):** $B_\infty$ **significantly** overestimates. ⇒ the $q\ge1/j$ floor
  (mouse $j{=}8\Rightarrow q\ge0.125$) puts real data uncomfortably close to the bad regime.
- **$B_q$ never violated, but not tight — *"and this is a problem which worsens with respect to
  the tree size."*** ⇒ they know about the $\binom n3$ growth (H.6.10).
- **Sub-sampled trees (Fig. 4): both bounds get looser.** They deliberately keep $\ell$ from the
  *full* process even though sampling stretches branches, arguing researchers know the minimum
  *cell-division time*, not the minimum branch length of a subsample. Conservative and honest —
  but it means Fig. 4's looseness is partly self-inflicted. **For our designs, $\ell$ should be
  the resolution we demand, not a biological constant** (their own §3.3 framing).

### §3.2.1 — scoring, and the concession that matters

- **Triplet score** = proportion of simulated distance matrices where *all* triplets satisfy
  Eq. (2). Corresponds exactly to the theory.
- **RF $=0$** = proportion where the reconstructed topology is exactly right.
- *"Theoretically, a reconstruction method based on triplets … would provide the same results as
  the triplet score. In practice, we expect any appropriate tree-reconstruction method to perform
  better."* Fig. 5: **UPGMA and NJ are both more optimistic than the triplet score**, and they
  expect *"a likelihood-based approach (such as Seidel et al.) to perform even better."*

> ⚑ **The concession:** the theory is calibrated to a method nobody uses. Bounds are conservative
> by an amount that (a) is not quantified and (b) varies with parameters. **So the bounds order
> designs correctly but do not measure them.** Use for ranking/screening, not for absolute $m^*$.

## H.6.12 ⚑ Methodological: bounds vs simulation for experimental design

**Question: for real design work, why not just simulate?** Largely right — but the division of
labour is not "simulation is more accurate," it is *what kind of question you are asking*.

**Where simulation clearly wins**
- **Accuracy.** $B_q$'s $m^*$ is ~40× off (H.6.10); $B_\infty$'s is conservative by an unquantified
  amount (§3.2.1).
- **Model richness — decisive for us.** Every row of the A-table that the bounds structurally
  cannot express is trivial to simulate: dropout (**A6**), per-cell frailty (**A5**),
  state-dependent rates (**A2**), time-varying $f$ (**A3**), heterogeneous $k_z,\lambda_z$.
- **It scores the method you will actually run** (SciPhy / LAML), not a triplet oracle.
- The paper's own §3.2 *is* a simulation study.

**Where the theory genuinely earns its keep (four things simulation can't do)**
1. **Inversion, not evaluation.** §3.3 solves *for* $m^*$ in closed form. Simulation is a noisy
   *forward* map; inverting it means grid-searching a 5–6-dimensional space
   $(k,m,\lambda,\ell,n,q)$, with a noisy inner optimisation for $\lambda^*$ at every point.
   $\lambda^*=\arg\max p_0$ is instant analytically.
2. **Scaling laws readable by inspection.** "$\ell$ and $m$ exponential, $n$ logarithmic" falls
   straight out of $1-(n-2)p_0^m$. A simulation grid would let you *fit* that; the formula lets
   you *know* it.
3. **Structural results — the real value here.** ⚑ *"Accuracy depends on $\xi$ only through
   $q$"* is a **theorem** (H.6.7: clock/jump independence ⇒ symbols reach topology solely via
   collisions). Simulation would show two $\xi$ vectors giving similar accuracy; it would never
   tell you the reduction is *exact and universal*. Ditto the $\lambda\ell\gg q/(1-q)$ feasibility
   inequality, and the existence (not location) of the U-shape.
4. **Extrapolation.** Simulation interpolates inside the grid you ran. Park's $n\approx10^5$ needs
   an $O(n^2)$ distance matrix ($10^{10}$ entries) per replicate; the formula is free.

**The trap to avoid:** *a simulator is also a model.* If it omits A5/A6 its answer is exactly as
wrong as the bound's — just more confidently wrong, because it comes with error bars that describe
Monte Carlo noise rather than model error. The algebra at least announces its assumptions.

> **Working rule for our design work:**
> **Theory for structure and screening** (which knob matters, roughly where the $\lambda$ window
> is, order-of-magnitude $m$, and the $q$ / $\ell$ trade-offs) → **simulation for the number**,
> with our actual inference method and our actual nuisance processes.
> **Do not quote $m^*$ from $B_q$.** Quote it from $B_\infty$ as a screen, then simulate.

**What this paper is actually worth to us — none of it is a number:**
(a) $q$ as the sole channel from $\xi$ to topology ⇒ **strong signal degrades the phylogeny**
(§H.1c); (b) the $\lambda\ell$ vs $q/(1-q)$ feasibility inequality; (c) §3.4's multi-rate result
reframing **A1** as a design *feature*; (d) sensitivity to $\ell$ not $n$, reframing the scale
question. All four are structural, and none would have come out of a simulation sweep.

*(Secondary but real: a closed-form design calculation is far easier to defend in a grant or
methods section than "I ran a simulation." Reviewers can check algebra.)*

## H.6.13 ⚑⚑ §3.4 — Multiple editing rates (the highest-value section)

### The problem in one sentence

**One clock cannot time two timescales.** A single rate $\lambda$ resolves a branch of length
$\ell$ only if $\lambda\ell\gtrsim1$; it avoids saturation only if $\lambda\cdot 1\lesssim k$.
Both at once requires $\ell\gtrsim 1/k$. Early development has short cell cycles ⇒ short deep
branches ⇒ exactly the case where no single $\lambda$ works.

### ⚑ The dynamic-range framing (mine, not the paper's)

> **A single tape is an exposure setting.** With $k$ sites at rate $\lambda$ it can time events
> over a window of roughly $[1/\lambda,\;k/\lambda]$ — under-exposed (no edits) below,
> over-exposed (saturated) above. **The dynamic range of one tape is therefore $\approx k$-fold.**
> If the tree's branch lengths span more than $k$-fold, **one rate provably cannot cover it** and
> you must bracket. Typewriter has $k=5$ ⇒ **a 5-fold dynamic range.** That is tiny.

Confirmed numerically below: with $k=5$ the two-rate benefit switches on right around
$\alpha\approx0.2$–$0.35$, i.e. a 3–5× branch-length spread. ✓ The heuristic predicts the
transition.

### ⚠ What "multiple editing rates" actually means

**Two populations of tapes with different constant rates in the same cell** — $\lambda_1$ on
$m_1$ tapes, $\lambda_2$ on $m_2$, with $m_1+m_2\le m$. **Not** a rate that changes over time.
(Correction applied to §H.1(a).) The ensemble behaves like a watch with an hour hand and a second
hand: fast tapes saturate early but resolve the early burst; slow tapes are near-blank early but
still have capacity when the late divisions happen.

⇒ **Experimentally implementable**: different promoters, spacer-mismatch levels, or pegRNA
strengths give different per-tape rates on the same construct. Cheap.

⇒ ⚑ **And SciPhy is already the right model for it.** SciPhy has a **per-tape clock rate $r_z$**
(§0.4 Level 2). We logged that as machinery for *cis* nuisance variation — but it is precisely the
parameter that makes a multi-rate recorder **inferable**. A method assuming one shared rate could
not exploit this design at all. **Design and model already match; nobody has said so.**

### Their procedure (§3.4) — greedy, and explicitly not guaranteed

Given $k,m$ fixed and $\ell_1,\ell_2,n_1,n_2$ known ($\ell_1<\ell_2$: fast early, slow late):
1. If all $m$ tapes at one rate tuned to $\ell_1$ already hit accuracy $c$ — stop.
2. $\lambda_1=\arg\max_\lambda p_0(k,\ell_1,\lambda,d_1)$, $d_1=(n_1-1)\ell_1$ *(the arg**max** is
   a typo for arg**min** — you minimise the failure probability)*.
3. $m_1=\max(m,\lceil m^*\rceil)$ with $m^*$ from the §3.3 formula *(also a typo — must be
   $\min$, or $m_1$ could exceed the budget)*.
4. $m_2=m-m_1$; $\lambda_2=\arg\min_\lambda p_0(k,\ell_2,\lambda,1-\ell_2)$.
Yields $\lambda_1>\lambda_2$, prioritising early divisions. They state plainly: *"this procedure
does not necessarily have a guarantee on the accuracy of the entire tree reconstruction."*

### Reproduction (`sim34.py`) — $n=256$, $k=5$, $m=20$, $q=1/64$, 8 generations, shift after 4, 30 sims

$\ell_1=\alpha\ell_2$; RF = mean Robinson–Foulds to truth (max possible 508):

| $\alpha$ | $\ell_1$ | $\ell_2$ | $\lambda_1$ | $\lambda_2$ | **RF one rate** | **RF two rates** | $p_0(\text{late})^m$ under one rate |
|---|---|---|---|---|---|---|---|
| 0.10 | 0.022 | 0.222 | 28.6 | 3.9 | **186.4** | **37.1** | **1.00** |
| 0.20 | 0.040 | 0.200 | 15.9 | 3.9 | 58.1 | 20.6 | 0.92 |
| 0.35 | 0.061 | 0.174 | 10.5 | 3.8 | 3.4 | 2.1 | 0.31 |
| 0.50 | 0.077 | 0.154 | 8.3 | 3.8 | 1.1 | 0.3 | 0.068 |
| 1.00 | 0.111 | 0.111 | 5.7 | 3.8 | 0.7 | 0.5 | 0.011 |

✓ Reproduces the claim: benefit grows sharply as $\alpha$ falls, negligible at $\alpha=1$.
**Mechanism confirmed by the last column:** with one rate tuned to $\ell_1$, the *late* splits fail
with probability **1.00** at $\alpha=0.1$ — the tapes are fully saturated before the late divisions.
Exactly the paper's *"they quickly become saturated and are unable to resolve the later divisions."*

### ⚑⚑ NEW FINDING — their allocation rule is badly suboptimal

Scanning $m_1$ directly at fixed $\lambda_1,\lambda_2$ (30 sims each):

| $m_1$ fast / $m_2$ slow | 20/0 | **18/2** | 16/4 | 14/6 | 12/8 | **10/10** | 8/12 | 4/16 |
|---|---|---|---|---|---|---|---|---|
| RF, $\alpha=0.10$ | 186.4 | **37.1** | 9.2 | 2.3 | 0.9 | **0.1** | 0.3 | 1.6 |
| RF, $\alpha=0.20$ | 59.0 | **19.2** | 6.3 | 1.7 | 0.4 | 0.4 | **0.1** | 0.5 |

**Their rule picks $m_1=18$ (RF 37.1); a balanced 10/10 split gives RF 0.1 — ~370× better.**

**Why it fails:** step 3 allocates to the early phase *first*, using $m^*$ derived from
$B_\infty$ — which is conservative (§3.2.1), so $m^*$ is inflated (18 of 20 tapes) and the late
phase is starved. **A greedy allocation driven by a conservative bound over-allocates to whichever
phase it processes first.** Fix: optimise $(m_1,\lambda_1,\lambda_2)$ jointly against total
expected failure, or just scan $m_1$ — it is one dimension and costs nothing.

⇒ Concrete, checkable contribution: **the multi-rate design is much stronger than the paper's own
numbers show**, because their allocation heuristic is throwing most of the benefit away.

### Takeaways

1. **Rate heterogeneity across tapes is a cheap design lever that buys what $k$ cannot.** $k$ is
   hard to increase (they cite Liao et al.); rate diversity is easy.
2. **Budget the design by dynamic range:** estimate the spread of cell-cycle lengths across the
   experiment; if it exceeds $\sim k$-fold, a single rate cannot work, full stop.
3. **A1 splits into two distinct things** — temporal/uncontrolled (model it) vs across-tape/
   engineered (exploit it). SciPhy's per-tape $r_z$ already supports the second.
4. **For ENGRAM (§I.3–I.4):** we need a constitutive reference channel anyway. **Make it
   multi-rate at no extra cost.** Pairs perfectly with the $q$ problem: the signal channel has
   peaked $\xi$ (high $q$, poor topology), so the constitutive channels must carry the lineage —
   and they should span the timescales, not just be numerous.
5. ⚠ **Circularity caveat:** the whole procedure assumes $\ell_1,\ell_2,n_1,n_2$ are **known in
   advance**. For a system where the growth phases are what we want to *discover* (HPCS kinetics,
   metastatic seeding), that is exactly what we don't have. **A rate-diverse design is robust
   precisely because it doesn't require knowing them** — a stronger argument for rate diversity
   than the paper's own optimisation framing.

### Next
§3.5 — insertion probabilities: the $\xi$-only-through-$q$ result validated (Fig. 8: skewed over 21
characters vs uniform over 12, both $q=1/12$, indistinguishable) and the estimator
$\hat q=\sum_{i,j}c_{ij}/\sum_{i,j}n_{ij}$ (Fig. 9). Then §4 Discussion (their stated limitations
and future work — the open invitation logged in §H.1).

## H.6.14 The corrected bound — consolidated spec

Four changes, in decreasing order of effect. Each is independently checkable.
1. **Keep $\mathrm{Cov}(X_\text{in},X_\text{out})$** (H.6.8, H.6.10). Dominant error; at $q\to0$
   it is the difference between $10^{-7}$ and $10^{-1}$.
2. **Exact $m$-fold convolution instead of Eq. (9)** (0.13 ms). Removes the CLT-for-a-tail error,
   the missing-$m$ ambiguity, the $\sigma$-vs-$\sigma^2$ ambiguity and the $\alpha$ fudge.
3. **Add a per-cell frailty term on the tapes** (row **A5**) — the only *anti*-conservative
   assumption in the whole paper (H.6.8 ledger).
4. **Optimise $(m_1,\lambda_1,\lambda_2)$ jointly** in the multi-rate design instead of greedily
   (H.6.13; ~370× in my test).
Optional 5: shrink the $\binom n3$ prefactor toward $n-2$ via a defining triple set.

---

# Session I.6 — ⚑⚑ Implementing rate heterogeneity in Typewriter/ENGRAM

*Prompted by §H.6.13. The design question: Mulberry's multi-rate result needs tapes with different
$\lambda$ in the same cell. Can Typewriter do that, and does it force pegRNA↔tape pairing?*

## I.6.1 The governing constraint (restating §0.4's identifiability boundary)

- **Symbol is *trans*.** All Typewriter pegRNAs share **one 20-nt spacer** and differ only in RTT.
  Any pegRNA writes to any tape in the cell.
- **Rate is *cis*.** pegRNA/PE abundance is cell-wide, so it sets a *global* rate and **cannot**
  differentiate tapes within a cell. PE dosage is likewise trans — **tuning PE does not work.**

⇒ **Per-tape rate heterogeneity must come from a *cis* change.** And in this architecture almost
every cis change that affects rate sits *inside the protospacer*, which forces a matched pegRNA.

## I.6.2 ⚑ Why attenuation-by-mismatch is architecturally blocked

Protospacer $=\underbrace{\text{key}}_{1..3}+\underbrace{\text{monomer}_n}_{4..17}+\underbrace{\text{monomer}_{n+1}[1..3]}_{18..20}$, PAM $=\text{monomer}_{n+1}[4..6]$.
**Each monomer base is multi-purposed:**

| Monomer position | Roles it plays |
|---|---|
| 1–3 (`TGA`) | protospacer 18–20 (**PAM-proximal seed**) as $m_{n+1}$; protospacer 4–6 as $m_n$ |
| 4–6 (`TGG`) | **the PAM** as $m_{n+1}$; protospacer 7–9 as $m_n$ |
| 7–14 | protospacer 10–17 as $m_n$ — **inside the seed** |

⇒ **Every monomer position is either double-purposed or deep in the seed.** There is no
"spare" position to place a graded PAM-distal mismatch. The only genuinely PAM-distal handle is
the **key**, and the key is *rewritten by every edit* (insert $=[\text{symbol}][\text{key}]$), so
changing it changes the pegRNA's RTT — i.e. a different pegRNA anyway.

> **This is why Choi et al. had to *screen* 48 tapes rather than design an attenuation series.**
> The constraints are tangled; efficiency is not a tunable dial within one family.

## I.6.3 The options, and whether each forces pegRNA↔tape pairing

| Route | Mechanism | Pairing required? | Verdict |
|---|---|---|---|
| **PE dosage / PE variants** | trans, cell-wide | n/a | ✗ **Does not work** — scales all tapes equally (this is row **A8**) |
| **Mismatch attenuation, shared spacer** | graded R-loop / PBS capture | no | ✗ **Blocked** by I.6.2 |
| **Orthogonal TAPE families** (48-TAPE menu; TAPE-27 >50% more efficient than TAPE-1) | different basal spacer/key/monomer ⇒ different intrinsic efficiency | **YES** — one pegRNA spacer family per tape family | ✓ Works; menu already measured. Rates are *fixed by the menu*, not tunable |
| **Chromatin / locus control** (Bxb1 landing pads at loci of known accessibility) | cis, sequence-neutral | **NO** | ✓ Works, no pairing. But rates are empirical, coarse, and cell-type-dependent (Li et al. 2024) |
| ⚑ **Orthogonal prime editors** (SpCas9-PE + FnCas9-PE / engineered orthogonal PE) | separate editor per family; **rate set by each editor's expression level** | **YES** (by construction) | ✓✓ **Best.** Converts a hard *cis* problem into an easy *trans* one: $\lambda_1,\lambda_2$ continuously tunable by promoter strength |

**Answer to "does it require pegRNAs that only target certain tapes?" — effectively yes**, for any
route with *tunable* rates. The exception (landing-pad chromatin control) needs no pairing but
gives you whatever rates the loci happen to have.

> ⚑ **The orthogonal-PE route is the one to pursue.** Rate becomes a promoter-strength knob rather
> than a sequence-screening exercise, and $\lambda_1/\lambda_2$ is continuously tunable — which is
> exactly what §3.4's joint optimisation over $(m_1,\lambda_1,\lambda_2)$ assumes. Prime editors on
> non-Sp scaffolds exist (FnCas9-PE, Genome Biol 2022) as do engineered orthogonal PE systems
> (Nat Commun 2024). **Verify current performance before committing** — orthologue PEs have
> historically been less efficient.

## I.6.4 ⚑⚑ The same architectural move solves the $q$ problem — and ENGRAM does *not* do it

**Confirmed from the ENGRAM protocol paper:** ENGRAM records *"many different events as unique
insertions to a **shared DNA Tape**"* — 4-bp insertions, up to 256 CRE channels, **all writing to
one tape type.**

⇒ **In the published architecture, a strongly induced channel dominates $\xi$ on *every* tape**, so
$q$ rises everywhere and the lineage degrades everywhere. This is §H.1(c) with no escape hatch.

**And the alphabet does not save you.** With signal share $p$ and the rest uniform over $j$:

| signal share $p$ | 0.05 | 0.10 | 0.20 | 0.30 | 0.40 | 0.50 | 0.70 |
|---|---|---|---|---|---|---|---|
| $q$ ($j=256$) | 0.006 | 0.013 | 0.043 | 0.092 | 0.161 | 0.251 | 0.490 |
| $q/(1-q)$ = spurious sites | 0.006 | 0.013 | 0.044 | 0.101 | 0.193 | 0.335 | 0.962 |

At $p=0.5$, $q\approx0.25$ **whether $j$ is 16 or 4096** (0.267 / 0.250). **$q$ is governed by the
skew, not the alphabet size** — so "add more symbols" is not a fix. (Direct corollary of
$q=\sum\xi_i^2\ge\max_i\xi_i^2$.)

**Design rule, from $\lambda\ell\gg q/(1-q)$ (H.6.7).** With $\ell=0.1$ and $\lambda=5$ edits per
experiment, $\lambda\ell=0.5$:
> **On a shared tape, the induced signal symbol must stay below ~30% of all insertions**
> ($q<0.09$, 5× margin) — **40–45% is the hard ceiling.** Above that the lineage signal is
> swamped by homoplasy.

**⇒ The fix is the same orthogonality that buys rate heterogeneity.** Put the signal pegRNAs on
spacer family **S** and the constitutive/lineage pegRNAs on family **L**. Then family L's $\xi$
stays uniform and low-$q$ *no matter how hard the signal fires*, while family S is free to be
maximally skewed — which is exactly what you want, because a peaked $\xi$ is *informative* about
signal and only harmful to topology.

> ⚑⚑ **One architectural decision buys three things at once:**
> **(1)** immunity of the lineage channel to the $q$ problem; **(2)** independently tunable
> $\lambda_L$ vs $\lambda_S$ (Mulberry §3.4 multi-rate); **(3)** a clean constitutive reference
> channel for normalising out **A2/A8** rate confounding (§I.3 risk 1, the HPCS quiescence
> problem). **This is the single most important design conclusion from the Mulberry read, and it
> is a change to ENGRAM's published architecture, not an application of it.**

**⚠ Cost to check in the ENGRAM papers:** two spacer families means two pegRNA scaffolds and two
tape arrays per cell, splitting the integration budget; and the signal channel loses the passive
lineage information it currently gets for free. Whether the $m$ split is affordable is the first
thing to work out from Chen et al.

## I.6.5 ⚠ THREE REVISIONS after reading Chen et al. in full (see §I.7)

1. **Shared tape is their central design *claim*, not an oversight.** *"1,024–4,096 unique
   biological signals could theoretically be recorded within the same cell, all competing to write
   to a shared DNA Tape. The advantage of a shared recording medium … is particularly manifest in
   the combination of ENGRAM and DNA Typewriter."* My orthogonal-tape proposal cuts against their
   thesis — keep it, but frame it as a cost-benefit trade, not a fix to an error.
2. **The two-channel design is already Shendure's stated roadmap** (§I.7.5). Not novel. What *is*
   missing is the quantitative constraint on it.
3. ⚠ **I was wrong that PE dosage is useless.** It is useless for differentiating tapes *within a
   cell* (still true, row A8). But **Dox-inducible PEmax gives a controllable, time-varying
   *global* rate** — and Chen et al. *use it exactly that way* to gate 24-h recording windows in
   gastruloids. That is a demonstrated third route to Mulberry's multi-rate result, and the
   easiest one. Revised route table:

| Route to multi-rate | Requires pegRNA↔tape pairing? | Status |
|---|---|---|
| **Inducible PE, rate varying in *time*** | **NO** | ✓✓ **Demonstrated in Chen et al.** Easiest. Needs exogenous control (Dox) + knowing when the phases are |
| Orthogonal PE/tape families, rate varying *across tapes* | YES | Hardest; but works in vivo with no exogenous control, and no phase knowledge needed |
| Chromatin/landing-pad locus control | NO | Coarse, uncontrolled |
| PE dosage across tapes | — | ✗ Impossible (trans) |

## I.6.6 Questions we set for ENGRAM — all now answered in §I.7

1. **Are channels spacer-orthogonal, or all on one tape?** (Protocol says shared — confirm, and
   check whether orthogonal tapes were tried.)
2. **How peaked does $\xi$ get at full induction?** ⇒ $q$ directly, ⇒ feasibility via I.6.4.
3. **Transfer function** promoter activity → pegRNA abundance → insertion frequency. This *is* the
   $\xi_i(\text{signal})$ map the whole extension needs. Is it linear? Saturating?
4. **Temporal integration window** — does a 2-hour burst register, or only sustained signal? Sets
   the achievable $\ell$, hence everything in H.6.
5. **Is there already a constitutive reference channel?** (Tet-On, Wnt, NF-κB were the three demo
   channels — was a fourth always-on channel included?)
6. **Crosstalk** — the tweet claims "minimal crosstalk"; quantify it, because crosstalk is exactly
   what would break the family-L isolation argument above.

---

# Session I.7 — ⚑⚑ Chen et al. 2024, ENGRAM (Nature 632:1073–1081) — close read

*Read against the six questions set in §I.6.5. All six answered. Three findings change the project.*

## I.7.1 Architecture — confirmed, and it is deliberate

- **Csy4-based Pol2 pegRNA release.** CRE→minP drives a Pol2 transcript containing
  `csy4–pegRNA–csy4`; Csy4 (Cas6f) excises the pegRNA. This is the trick that lets an *enhancer*
  drive a guide RNA. Three designs; **5′ ENGRAM** used throughout (3′ FT had the best S/N —
  13.9% vs 0.58% editing ±TNF, 23.8-fold — but 5′ is easier to clone).
- ⚑ **Shared spacer, shared tape, by design:** *"many ENGRAM recorders … may **share a common
  spacer** while encoding different insertions, such that signal-specific symbols will be written
  to a **shared location**."* And in the Discussion: *"1,024–4,096 unique biological signals …
  all competing to write to a shared DNA Tape. The advantage of a shared recording medium … is
  particularly manifest in the combination of ENGRAM and DNA Typewriter."*
  ⇒ **Confirms §I.6 exactly. Shared tape is the thesis.**
- **DNA Tape**: endogenous HEK3 (2–3 copies) or synthetic HEK3 via piggyBac (**~20 copies/cell**).
  ⇒ **$m\approx20$**, right in Mulberry's simulated range (10/30/50/70).
- **DTT** in the Typewriter-coupled experiment: **five units ⇒ $k=5$.**
- Coupling is trivial by construction: *"combining ENGRAM and DNA Typewriter requires only that
  **some or all** of the symbols of a DNA Typewriter be driven by ENGRAM recorders."*

## I.7.2 ⚑⚑ FINDING 1 — ENGRAM's editing rate is ~7× below Mulberry-optimal

Measured in gastruloids: **8–15% of DNA Tapes edited per 24-h PEmax window**, *"trending downwards
with time."* Over a 5-day course that is $\lambda_{\text{eff}}\approx0.4$–$0.75$ edits per tape per
experiment. (Corroborating: only 2.8% of endogenous HEK3 edited at 5 days in K562.)

| Setting | Mulberry $\lambda^*$ | ENGRAM $\lambda\approx0.58$ | gap | per-split failure, $m=20$ |
|---|---|---|---|---|
| $k{=}5$, resolve 24-h windows ($\ell{=}0.2$) | **3.85** | 0.58 | **6.6×** | $1.3\times10^{-5}$ → **0.098** |
| $k{=}5$, resolve 12-h windows ($\ell{=}0.1$) | 3.75 | 0.58 | 6.5× | $4.8\times10^{-3}$ → **0.314** |
| $k{=}6$, 24-h windows | 4.55 | 0.58 | 7.8× | $9.2\times10^{-7}$ → 0.098 |

> **ENGRAM as published sits deep in Mulberry's "λ too low" failure regime — the left limb of the
> Fig. 2 curve.** Per-split failure degrades by ~7,600×. **This is the single most actionable
> number from the whole reading programme**, and it is *good news*: the fix is more editing
> (PEmax over PE2 already helped; longer induction; better pegRNAs), not a redesign. It also means
> **any simulation we run should sweep λ upward from the published operating point**, not around it.

⚠ *"Trending downwards with time"* = rows **A1/A2** confirmed inside the ENGRAM system itself,
not just in the mouse embryo.

## I.7.3 ⚑⚑ FINDING 2 — the published proof-of-concept runs at $q=0.5$

The ENGRAM+Typewriter experiment used exactly **two symbols** (Tet-On, WNT) on a 5-unit DTT.
Uniform over $j=2$ ⇒ $\boxed{q=0.5}$ — **double Mulberry's "low diversity" regime ($q=1/4$), where
$B_\infty$ already fails badly.** The 26 PCA variables were "two symbols × five positions + four
bigrams × four position-pairs", confirming $j=2$.

⇒ **Direct confirmation of §H.1(c)/§I.6.4:** a signal-only tape cannot carry lineage. Not a
hypothetical — it is the actual parameter regime of the published demonstration. They weren't
doing lineage there, so no error; but it means **nobody has yet run ENGRAM+Typewriter at a $q$
where the lineage is recoverable.**

## I.7.4 The $\xi_i(\text{signal})$ transfer function — measured, and it factorises

$$\xi_i(\text{signal})\;\propto\;\underbrace{\beta_i}_{\text{barcode-intrinsic bias}}\times\underbrace{\sigma(\text{signal})}_{\text{sigmoid dose–response}}$$

- **Dose–response is sigmoid, not linear.** Fitted by nonlinear regression; EC50s: Dox
  **0.17 µg/ml**, TNF **2.5 ng/ml**, CHIR **2.2 µM**. WNT is *"almost switch-like across a
  fourfold range"* of CHIR.
- **Recording is a function of both intensity and duration** (Fig. 3f,g) — i.e. it integrates.
- **Relative activity is faithful**: 15.1-fold ENGRAM vs 15-fold MPRA for a high/low CRE pair;
  strong MPRA-vs-ENGRAM correlation over 300 CREs.
- ⚑ **Barcode-intrinsic bias is large but predictable.** 948 degenerate 5-mers; editing scores span
  several log2 units; **minimum free energy of the pegRNA secondary structure is the top predictive
  feature**; lasso model reaches Pearson **0.907** on held-out barcodes.
  ⇒ **$\beta_i$ is measurable *and* designable.** We can pick barcodes to flatten $\beta$, which
  directly lowers $q$ at no biological cost. **Free win.**

## I.7.5 ⚑⚑⚑ FINDING 3 — the two-channel design is Shendure's stated roadmap, and its constraint is unstated

Discussion, verbatim:
> *"we envision that hundreds to thousands of biological signals could be coupled to the ordered
> writing of signal-specific insertions ('symbols') to DTT(s) … **A further set of non-specific
> symbols, stochastically written to the same Tape(s), would facilitate the capture of cell
> lineage.**"*

⇒ **Exactly the two-channel design (§I.3–I.4, §I.6.4) — same tape, symbol-partitioned.** So it is
*their* target, not ours. **What is entirely absent is any quantitative constraint on the mix.**
That is precisely what Mulberry supplies and what §I.6.4 derives:

> **The signal symbols' share of insertions must stay below ~30% (hard ceiling 40–45%), or the
> "non-specific symbols" they are relying on for lineage are swamped by homoplasy.**

**And there is a second, simpler consequence they don't state:** because $q$ depends only on the
*share*, and the non-specific set can be made arbitrarily diverse and abundant, **the mix is a
tunable design parameter** — dial constitutive pegRNA abundance up until $q$ is safe. Cost: signal
dilution, hence more tapes. **That trade-off curve is a clean, self-contained contribution**, and
it does *not* require abandoning the shared tape.

⇒ **Revised recommendation (supersedes §I.6.4's orthogonal-tape emphasis):** the shared-tape,
symbol-partitioned design is fine *provided the share is controlled*. Reserve orthogonal tapes for
the case where the signal must be allowed to saturate.

## I.7.6 Other things worth keeping

- **Crosstalk is low.** Three recorders co-deployed, 8 agonist combinations: barcode abundances
  *"highly dependent on the combination of stimuli applied … consistent with the notion that these
  signalling pathways are orthogonal."* 15–20 integrations/cell. ✓ Q6 answered.
- **Temporal resolution: 6 h of stimulation suffices to exceed background.** NF-κB kinetics faster
  than WNT. ⇒ **$\ell_{\min}\approx6$ h**; in a 5-day run that is $\ell\approx0.05$. **A real number
  for our design calculations** — and note §H.1(d): halving $\ell$ costs a lot of tapes.
- **Background editing is real but bounded** and *plateaus* after several days (0.58% for 3′ FT).
  ⚑ With ~300 recorders each carrying its own barcode, background writes a *diverse* symbol set at
  low rate — i.e. **a nascent high-diversity constitutive channel already exists for free.**
  Worth quantifying: is background alone enough to keep $q$ low?
- **Bigrams work, but are not sufficient.** *"Within each programme class we could distinguish not
  only different orders but also different timings, solely based on the ratios of bigrams"* — but
  **not across classes** (serial vs layered vs pulse). Needed all 26 variables + PCA/random forest.
  ⇒ **Confirms §1a.9 *and* bounds it**: the adjacent-position dependence carries the temporal
  signal, but a bigram summary loses information a full likelihood would keep. **This is the
  argument for our model, stated by their own data.**
- **PEmax was Dox-inducible** to gate 24-h windows ⇒ see §I.6.5 revision 3: a demonstrated
  time-varying global rate.
- **Their stated open problems** (two more open invitations):
  1. *"the deconvolution of ENGRAM signals, when coupled to DNA Typewriter, will pose new
     algorithmic challenges."* ⇐ **this is our project, named by them.**
  2. Not suited to fast timescales, or to signals not couplable to CREs.
  3. Thousands of recorders hard by random integration → they propose consolidating to a single
     *"recorder locus."*
  4. Recording endogenous gene expression by integrating minimal cassettes into gene bodies
     **failed** (Supplementary Note 2) — barcode proportions did not track expression. Three
     candidate explanations offered. ⇒ **Don't build on that route.**
- **Readout is bulk gDNA.** They flag single-cell readout via a *"transcriptionally expressed DNA
  Tape"* as the next step, as done for DNA Typewriter. ⇒ Our per-cell latent-state model needs
  that; check whether the mouse-embryo/Park pipelines already have it.

## I.7.7 Where this leaves the project

**The gap is now sharply defined and small:**
- Shendure has stated the destination (signal symbols + non-specific lineage symbols on a shared DTT).
- Chen et al. have built every component and demonstrated order-recovery from bigrams.
- Mulberry has supplied the reconstruction theory but only for a *homogeneous, single-$\xi$* tape.
- **Nobody has connected them.** Specifically, nobody has answered: *given a signal channel with
  share $p$ and a constitutive channel with diversity $j$, at rate $\lambda$, on $m$ tapes of $k$
  sites — can you recover both the tree and the signal history, and at what resolution $\ell$?*

**That question is our thesis, and all three inputs to it now exist.**

Immediate next steps, revised:
1. **Simulate the joint design space** $(p,\lambda,m,k,j,\ell)$ under the ENGRAM-measured
   parameters, scoring tree accuracy *and* signal-history recovery together. The rate finding
   (§I.7.2) says sweep $\lambda$ up 5–10× from published.
2. **Derive the share/dilution trade-off curve** (§I.7.5) — self-contained, publishable, and it is
   the missing quantitative constraint on Shendure's own roadmap.
3. Park et al. compatibility measurement (§D.4) — still cheap, still decisive.
4. The corrected bound (§H.6.14).

---

# Reading brief — Schiffman et al. 2024, PATH (Nat Genet 56:2174–2184)

*Pre-read orientation only. Fill in with a proper close read; this is the map, not the territory.*

## What PATH is, in four lines

1. **Metric.** Adapts **Moran's $I$** (phylogenetic autocorrelation) to somatic evolution ⇒
   heritability vs plasticity of a cell state. Plus **cross-correlation** between distinct states.
2. **⚑ The actual novelty.** They *formally link the correlation metric to a Markov transition
   model*, so correlations become **transition-rate inferences**. Their words: *"phylogenetic
   autocorrelation has not been linked with a model of phenotypic transition dynamics, as we
   accomplish here."*
3. **PATHpro** extends this to state-specific **proliferation** rates (multitype branching process).
4. **Cheap.** Accuracy *"comparable to MLE"* but far faster; scales to many states × many cells.

**Input = a phylogeny + leaf annotations.** It does not build trees. That is the whole reason it
sits downstream of our problem.

## ⇒ Verdict on priority

**Worth reading — but as a survey, not an equation-by-equation session like Mulberry.** It is not
blocking any of the §I.7.7 next steps. **Its priority is coupled to the Park thread (§D.4):
Schiffman is a Park et al. coauthor**, so Park's heritability analysis is very likely PATH. Read it
*immediately before* touching Park's data, not before the design simulations.

## The five things to attend to

1. **⚑⚑ Branch-length imputation.** PATH can *impute* branch lengths from a somatic-evolution model
   + the sampling rate — **barcode-independent**, unlike reconstructed lengths which depend on scar
   count. Reported: accuracy rises with barcode length, **but for *short* barcodes imputation
   outperforms reconstructed branch lengths** (Fig. 2c). **Typewriter is $k=5$–6 — short.**
   ⇒ Directly bears on our architecture (§F.3/§H.2): possibly we do not need good branch lengths
   at all for state-dynamics questions. **Check the Supplementary Note for the imputation model.**
2. **⚑ The correlation → transition-rate derivation** (Methods + Supplementary Note). This is the
   part to actually work through. It is the moment-matching analogue of what we would do with a
   likelihood, and it is the thing to either reuse or position against.
3. **⚑ The lineage-tracing confounder benchmarks** (Fig. 3): accuracy vs *number of cut sites*, vs
   *dropout*, vs *sampling rate*. This is the closest published analogue to Mulberry's design
   analysis but for **state inference rather than topology**. Compare their conclusions with
   §H.6 — do the two agree about what limits you?
4. **⚑⚑ The equilibrium assumption.** *"both approaches assume cell state frequencies are near
   equilibrium."* ⚠ **Our applications are explicitly non-equilibrium** — gastruloid
   differentiation, HPCS emergence, metastatic seeding. **This is the single biggest reason PATH
   cannot simply be adopted for the signal-history project**, and the cleanest statement of what
   our method would add. Note exactly how they phrase and defend it.
5. **What they claim about Park-type data**, so we know what is already asserted before we
   re-analyse it.

## Read past quickly

- The three biology applications (pancreatic EMT, GBM, B-ALL) — read the *conclusions*, skip the
  mechanism. Come back only if the GBM astrocyte-bridge result becomes a template for an
  HPCS-intermediate claim.
- Moran's $I$ background / Pagel's $\lambda$ / Blomberg's $K$ — standard, skim.
- The CNV–phenotype cross-correlation section, unless we end up wanting genotype–phenotype links.

## ⚑ The conceptual question to hold while reading

PATH is a **moment-based** estimator: compress the tree+states into a correlation statistic, then
invert a model to get rates. We have been framing our options as **likelihood vs SBI** (§1a.9,
A5–A9). PATH is a third option we have not costed: **moment matching** — cheap, scalable, robust to
branch-length error, but statistically inefficient and blind to anything the summary discards.

> **And we already have direct evidence of that trade-off in our own domain.** ENGRAM's bigram
> analysis (§I.7.6) recovered order *and* timing within a programme class — but **could not
> distinguish serial vs layered vs pulse patterns**; that needed all 26 variables plus PCA.
> **Bigrams are to signal history what Moran's $I$ is to state dynamics: a fast summary that
> captures a great deal and provably not everything.**

⇒ Read PATH with this question: *what does the summary throw away, and is it the part we need?*
If the answer is "the non-equilibrium transient" — which points 4 and the ENGRAM bigram result both
suggest — then **that is the argument for our method, stated in one sentence.**

## Where it would slot in if we adopt it

Plausible hybrid: **our likelihood for the tape/signal layer** (which PATH cannot do) →
**PATH/PATHpro for downstream state-dynamics questions** on the resulting tree (which is cheap and
already validated). Worth deciding early whether we are competing with PATH or composing with it.
Current read: **composing.**

---

# D.4b — The Park compatibility check, as an executable protocol

*Concretising §D.4's "one-afternoon computation." Includes a reframing: it is a **residual**
analysis, not just a measurement, because we already have a prediction.*

## The object being measured

**Character** = a pair (tape $z$, prefix $p$), $|p|\ge1$. Its **clade** $S_{z,p}$ = the set of cells
whose tape $z$ carries $p$ as a prefix.

**Two characters are compatible** iff their clades are **nested** ($S_1\subseteq S_2$ or
$S_2\subseteq S_1$) or **disjoint** ($S_1\cap S_2=\varnothing$). Partial overlap = incompatible:
no single tree can carry both.

**Only cross-tape pairs need testing.** Within a tape the characters form a trie and are nested by
construction (§D.4 fact 1) — a single tape can never be internally incompatible. *This is the
sequential-recorder-specific fact that makes the whole thing cheap.*

$$\text{compatibility fraction}=\frac{\#\{\text{compatible cross-tape pairs}\}}{\#\{\text{cross-tape pairs tested}\}}$$

## ⚑ Reframing: this is a residual analysis

We **already have the prediction**, from our own notes: Park uses NNNNGGA, $M\approx256$,
$\sum_i \xi_i^2\approx\mathbf{0.4\%}$ — better than Mulberry's "high diversity" regime ($q=1/64$).
Spurious sharing of a length-$L$ prefix costs $\approx q^L$, so **homoplasy alone predicts
incompatibility in the low tenths of a percent.**

> **⇒ The informative quantity is not the fraction. It is the GAP between predicted (~0.4%) and
> measured.** Everything in that gap is dropout, sequencing/PCR error, doublets, tape
> misassignment, copy-number artefacts (§0.2b `tape/copynumber.py`) or genuine model violation —
> i.e. **rows A6/A7/A9 measured directly, on real data, for the first time.**
> That is a more interesting result than "the perfect-phylogeny route is live", and it comes free.

> ### ⚠⚠ CORRECTION (2026-08-28) — the measured $q$ is **4.3× larger** than this prediction
>
> Measured on the delivered edit tables (`analyses/2026-08_park-compatibility`, Step 0):
>
> | table | cells | $M_{\text{obs}}$ | edits | $q=\sum_i \xi_i^2$ | $1/q$ | missing |
> |---|---|---|---|---|---|---|
> | Initial  | 37,810 | 244 | 13.9 M | 0.01691 | 59.2 | 62.2% |
> | Mouse1   | 12,232 | 197 | 5.81 M | 0.01740 | 57.5 | 51.2% |
> | Mouse2   |  6,899 | 184 | 3.34 M | 0.01717 | 58.2 | 50.0% |
> | Mouse3   |  2,904 | 167 | 1.32 M | 0.01726 | 57.9 | 53.2% |
> | Subclone | 39,606 | 218 | 22.1 M | 0.01689 | 59.2 | 42.7% |
>
> **$q\approx0.0170$, not $0.004$.** The 0.4% figure assumed a *flat* distribution over all
> $M=256$ symbols ($1/256=0.39\%$). Neither half holds: only 167–244 of the 256 are ever observed,
> and the realised distribution is far from flat — the **effective alphabet is $1/q\approx58$,
> not 256.** The single commonest symbol `ATATGGA` carries 4.4% on its own.
>
> Two consequences:
>
> 1. **The comparison to Mulberry inverts.** Their "high diversity" regime is $q=1/64=0.0156$.
>    Park sits at $0.0170$ — *slightly worse* than that benchmark, not "better than" it, and not
>    "near homoplasy-free" (the same error appears at §1629's comparison table, line ~1681).
> 2. **The §D.4b null moves up by $\approx4.3\times$ at $L=1$.** Homoplasy alone no longer predicts
>    "low tenths of a percent". Recompute the expected incompatibility at $q=0.0170$ *before*
>    reading any gap as dropout/error. The residual framing survives intact — only the number
>    being subtracted changes.
>
> Consistency across five independently sequenced tables (0.0169–0.0174) makes this a property of
> the pegRNA pool, not of any one sample. Reproduce with
> `analyses/2026-08_park-compatibility/src/01_symbol_composition.py`.

> ### ⚠⚠ CORRECTION 2 (2026-08-28) — "$q^L$" is the wrong mechanism, and it understates homoplasy
>
> The paragraph above says spurious sharing of a length-$L$ prefix costs $\approx q^L$, so that
> homoplasy vanishes for $L\ge2$. **That describes the wrong event.**
>
> $q^L$ is the probability that two lineages which diverged *before any edit on the tape*
> independently fill it with the same $L$ symbols — all $L$ positions must collide. Real, correctly
> computed, and rare.
>
> But a character $(z,p)$ is acquired on the edge where its **last** symbol $p_L$ is written, in a
> lineage that already carries $p_1\dots p_{L-1}$. It gains a second origin when $p_L$ is written
> again, independently, elsewhere within the clade that already shares $p_1\dots p_{L-1}$ — those
> first $L-1$ symbols being shared *by descent*, and costing nothing. **One collision, not $L$.**
>
> ⇒ There is no $q^L$ collapse. Deep prefixes are not automatically clean, and "low tenths of a
> percent" was never the right null.
>
> **The correct scaling.** Let $m$ be the number of independent write events at site $L$ within the
> parent prefix's clade. Each draws from $\xi$, so the expected number of colliding pairs is
>
> $$\binom{m}{2}\,q$$
>
> — linear in $q$, quadratic in $m$. Setting it to 1 gives a **birthday threshold**
>
> $$m^{*}=\sqrt{2/q}\approx\sqrt{2/0.0170}\approx 11$$
>
> so roughly eleven independent writes at one site in one prefix clade already produce an expected
> recurrence. The governing variable is $m$ — i.e. **clade size** — not prefix length.
>
> ⚑ **Measured (`analyses/2026-08_park-compatibility`, scripts 06–09).** $m$ is not observable, but
> it is estimable from the distinct-symbol count $s$ by inverting $\mathbb{E}[s\mid m]=\sum_i(1-(1-\xi_i)^m)$
> against the measured $\xi$, and better still by the Poissonised MLE
> $\log L(m)=\sum_{i\in A}\log(1-e^{-m\xi_i})-m(1-W_A)$. Over **1,567,321 prefix nodes**:
>
> - **96.0% sit below $m^{*}$.** Median $s$ is 1–3 almost everywhere — the single-origin behaviour a
>   perfect phylogeny predicts.
> - Mean recurrences rise with clade size: 0.01 (clade 3) → 0.53 (21–50) → 5.75 (101–500) → 50.5 (>500).
> - **Homoplasy is concentrated: the top 1% of nodes carry 65% of it, the top 10% carry 87%** — and
>   this holds *within a single clone*, not only across the pooled arms.
>
> ⇒ By this section's own step-5 rule that is the **favourable** world: conflict concentrated on a
> few characters is removable by deleting them, rather than spread thin enough to make the
> maximal-compatible-set problem genuinely hard. The two corrections above both *raised* the
> predicted homoplasy, but Park's clades turn out small enough that $m^{*}$ is rarely reached.
> The metastasis mice are near homoplasy-free at their actual clade sizes; the subclone arm
> (median clade 933 at the root of the trie) carries almost all of it, by design.


## Procedure

1. **Work within a clone.** ⚠ *Not* "~75 clones" — see §D.4c. Cells in different clones share no ancestry, so
   cross-clone pairs are trivially disjoint and would inflate the fraction. Report per clone.
2. **Filter characters.** Keep those with clade size $\ge3$ cells (singletons are uninformative and
   noise-dominated). Record how many characters survive — that is itself a data-quality readout.
3. **Bitset the clades.** `np.packbits` per character; nestedness/disjointness are then
   `popcount(A & ~B)` / `popcount(A & B)`. Millions of pairs are seconds.
4. **⚠ Three-valued missing data.** A cell whose tape $z$ is undetermined is neither in nor out of
   $S_{z,p}$. **Compute the fraction both ways** — missing-as-absent vs missing-excluded — and
   report both. The spread between them is the dropout sensitivity, and with ~50% missingness in
   this technology it will not be small. *Do not report a single number.*
5. **Characterise the conflict graph, not just its size.** Degree distribution over characters:
   - conflicts **concentrated** on a few characters ⇒ drop them, route is live and easy;
   - conflicts **spread thin** ⇒ maximal-compatible-set is genuinely hard, route needs real
     machinery.
   §D.4 step 2 is NP-hard in general but easy when conflicts are sparse — **this is the step that
   tells you which world you are in.**

## ⚑⚑ The real output is $C$, not the fraction

The fraction is a means. The payoff metric is:

> $C$ = **how many of the $n-1$ internal nodes the compatible skeleton fixes outright.**

That is what determines the search-space reduction (§D.4: "search only $n-1-C$"). Build the laminar
family from the maximal compatible set, count its internal nodes, report $C/(n-1)$ per clone.
**A high compatibility fraction with a low $C$ would be a null result** — lots of agreeing
characters that all describe the same few clades. Measure $C$ or the check has not answered the
question.

## Decision rule

| measured compatibility | reading |
|---|---|
| $\gtrsim95\%$ **and** $C/(n-1)$ high | route is live; proceed to the skeleton + local likelihood design |
| 80–95% | live but needs conflict resolution; check whether conflicts are concentrated |
| $<80\%$ | something other than homoplasy dominates — needs an error model first, different project |
| any, with a large missing-as-absent vs missing-excluded spread | **dropout is the binding constraint**, which is row **A6** and argues for the SBI route |

## Sequencing with the second experiment

§D.4's follow-on (line ~2092) is the same afternoon's work once the skeleton exists, and is
arguably the bigger prize: **assign each edit to the branch where it first appears, bin by time,
plot symbol composition vs time. Park's pegRNAs are not CRE-driven ⇒ composition SHOULD be flat.**
A clean negative control for the entire $\xi(t)$ estimator, on real data, before ever pointing it at
ENGRAM. **Do these together.**

## ⚠ Step 0, which precedes both

Neither computation can start without a **per-cell × per-tape ordered-genotype matrix** in memory,
with the missingness encoding understood. Getting that, and reproducing one published summary
number from it (e.g. ~254 edits/cell by day 7, or ~150,000 unique insertion patterns), is the
actual first task — and a better first contact with the data than either analysis.


---

# D.4c — Park's clone structure, resolved against the paper (2026-08-31)

*Read `refs/metastasis_lineage_recording.pdf` (Park, Chang et al. 2026, bioRxiv 2026.08.10.744013)
Methods: "Single-cell sequencing data pre-processing", "Lineage-tree reconstruction", "Migration
inference using Metient".*

## ⚠⚠ CORRECTION — "~75 clones × ~74 cells" is the migration subset, not the analysis scope

These notes carried "Park has ~75 clones, ~74 cells each" in four places (§1629 table, §1629
recommendation, §H.2, §D.4b step 1) and used it to frame the whole per-clone protocol. **It is a
misreading.** The paper's own derivation:

> "The analysis was restricted to **Mouse 1**, the only animal with multi-organ dissemination; Mice
> 2 and 3 each carry a single focal liver metastasis and are not migration problems. Of the **93
> Mouse 1 clones with at least ten recovered cells, 76 were also present in at least two organs.**
> One of these (CGACCAGGAG) lost every cell of its second organ during the cross-clone collision
> screen … the remaining **75 clones (5,551 cells)** were analysed."

$5{,}551/75 = 74.0$ — that is where "~74 cells/clone" came from. It is the input set to **Metient
migration inference**, gated on multi-organ representation, from **one mouse**. It is not the
phylogenetic scope, and multi-organ gating is irrelevant to a compatibility check.

**The tree-reconstruction scope is different and has no clone-size threshold:** *"trees were
reconstructed one clone at a time, from the intersection of the clone's cells in the corrected
clonal-barcode table with the group edit table."*

## ✅ Reproduced exactly

Intersecting our `clonalbc_percell_hamming1_corrected.csv` with `Mouse1_EditTable_filtered.csv`:
**296 clones; 93 with ≥10 cells; 76 of those in ≥2 samples.** The paper's 93 and 76, to the clone.
(Their 75 is after the cross-clone collision screen, which we have not replicated.) ⇒ our ClonalBC
handling *is* their pipeline.

## What the paper pins down that we did not have

- **ClonalBC assignment**, confirmed identical to the delivered file: exactly 10 nt; within a cell,
  drop ClonalBCs under 50% of that cell's top UMI count; assign the single highest-UMI barcode;
  collapse at Hamming distance 1 by greedy abundance-ranked clustering, **single level, no chaining**.
- ⚑ **Cell-inclusion rule for lineage reconstruction: ≥100 recovered TargetBCs for Initial and
  Subclone, ≥20 for Mouse 1–3.** ⚠ **The delivered `*_EditTable_filtered.csv` do NOT have this
  applied** — minimum recovered tapes is 0–1. Applying it drops 2.1% of cells (Initial 4.7%,
  Subclone 0.8%, mice ~0.1%). Apply it ourselves from here on.
- **This is why per-arm tape dropout differs**: the mice are admitted at ≥20 of 166 tapes, the other
  arms at ≥100. Part of the dropout asymmetry is a QC threshold, not biology.
- **Cross-clone collision screen** (worth replicating): a cell is pruned when its sequential match to
  its own clone's consensus falls below 0.50 while another clone of the same mouse leads it by ≥0.20,
  on ≥5 co-observed tapes.
- **Subclone colonies:** 8 monoclonal colonies, 313–10,506 cells, trees by Cassiopeia greedy solver.
  (Our `Subclone` table carries 21 ClonalBCs, 13 with ≥20 cells — the colonies were pooled from ten
  wells, so ClonalBC ≠ colony here.)
- **Tissue key (Mouse 1):** LL primary lung · LLL lower-left lung · LN mediastinal/regional lymph
  node · TH thoracic mass · IP intraperitoneal lymph node · R right lung. (Mice 2–3: LV liver.)

## ⚑ Their homoplasy statement agrees with our corrected mechanism

The paper describes homoplasy as arising *"when two lineages independently reach a deep site and
draw from the same insertion spectrum"* — **one collision at the reached site**, exactly the
mechanism of §D.4b CORRECTION 2, not $q^L$. The $q^L$ error was ours, not theirs. Their claim is
that prefix parsimony is *insensitive* to it; our measurement (96% of nodes below $m^*$, homoplasy
concentrated in the top 1%) is consistent with that being broadly true for their clade sizes.

## ⇒ Analysis unit for the compatibility check

Follow the tree-reconstruction scope, not the migration subset: **per ClonalBC clone, cells =
(corrected clonal-barcode table) ∩ (group edit table), with the ≥100/≥20 tape filter applied.**
Then impose whatever clone-size floor the compatibility statistics need — a floor for *power*,
chosen by us, not inherited from the paper.


---

# D.4d — ⚠⚠ Missing-excluded compatibility does NOT license skeleton construction

*A gap in §D.4b's own procedure, found 2026-08-31 when the measured $C$ came back impossible.*

## The error

§D.4b step 4 says compute the compatibility fraction both ways and report the spread. The payoff
section says build the laminar family from the maximal compatible set and count its internal nodes
to get $C$. **Those two instructions do not connect**, and following both gives nonsense.

Computing $C$ from the conflict-free characters of the **missing-excluded** run on Park Mouse3 gave

$$C/(n-1) = 2.107$$

— more clades than internal-node slots, which is arithmetically impossible for a laminar family. A
laminarity check on the same clades failed on 37,737 pairs.

## Why

Under missing-excluded, a pair is tested on $D_1\cap D_2$ — the cells determined for *both*
characters. **That subset is different for every pair.** Compatibility therefore means "laminar on
this pair's own cell subset", and those local agreements do not compose into a single laminar family
over all cells, which is what a tree requires.

Verified on real pairs (clone 2, characters 0 and 5):

| | $\lvert S_1\rvert$ | $\lvert S_2\rvert$ | $\lvert S_1\cap S_2\rvert$ | $\lvert S_1\setminus S_2\rvert$ | $\lvert S_2\setminus S_1\rvert$ |
|---|---|---|---|---|---|
| raw sets | 8 | 7 | 5 | **3** | **2** |
| on $D_1\cap D_2$ (5 cells) | — | — | 5 | **0** | **0** |

Every witness that would make them incompatible sits on a cell where one of the two tapes was
undetermined. Restricted to co-determined cells they are identical; as raw sets they partially
overlap. The pair is *correctly* called compatible, and its clades are *correctly* non-laminar.

## ⇒ The two conventions answer different questions

| convention | Park Mouse3 | what it means | skeleton constructible? |
|---|---|---|---|
| missing-as-absent | **63.56%** | agreement using only what we can see | **yes** — compatibility ⇒ laminarity |
| missing-excluded | **94.66%** | agreement we *would* see given complete data | **no** — laminar only pairwise, on pair-specific subsets |

The 31-point spread is therefore **not** a sensitivity band around one number. It is the gap between
the achievable skeleton and the ideal one, and **only the pessimistic end is constructible**.

⇒ **$C$ must be computed against the missing-as-absent conflict graph.** The missing-excluded
fraction remains the right estimate of latent agreement — and the right measurement of row **A6** —
but it cannot be turned into a tree.

⇒ This sharpens the A6 reading: dropout is not merely the binding constraint on the *measurement*,
it is a hard ceiling on how much of the tree any compatible skeleton can fix.

## A third variant worth trying

Restrict each clone to a **common well-determined cell subset** (cells with, say, ≥80% of tapes
readable). On that subset the two conventions coincide and a skeleton *is* constructible. It trades
cells for validity; with Park's median clone size of 4 it may not leave much, but it is the
principled middle and is untested.

---

# Session 3 — SciPhy's own simulation design, and the birth–death sampling model (2026-09-15)

*The validation close read queued under "Next up" (§2a, "Session 3 — Validation and phylodynamics,
pp. 13–15"), done now because the simulator thread needs it. Register as §1a–1c. Numerics in this
section were verified by Monte Carlo before being written down.*

## S3.1 What SciPhy actually simulates

From Methods p. 13, in order:

1. **100 trees** under a **birth–death sampling** model (parameters in Supp. Table 1). Tree sizes
   span small (0–150 tips), medium (150–450), large (450–650).
2. Draw the **clock rate** $r\sim\mathrm{LogNormal}(\mu=-2,\sigma=0.5)$, 95% HDI $[0.035,0.31]$,
   and **edit probabilities** $f_k\sim\mathrm{Dirichlet}(\alpha=1.5)$ over 13 distinct edits
   (Table 2). The clock prior is chosen to give **one to eight insertions** over the experiment.
3. Simulate the editing of **10 independent tapes** along each tree.
4. Infer with SciPhy **using the same distributions as priors** → coverage of the 95% HPD.
5. Score: tree height, tree length, **B1 balance**; topology via a CCD0 point estimate, scored by
   **Phylogenetic Information (PI) distance**, benchmarked against a random birth–death tree.

⭐ **They already simulate both of our dropout axes**, by name: *"heritable loss of tapes at a
constant rate through time, capturing, e.g., transgene silencing, and tape dropout at sequencing."*
20 tapes per tree, 9.7–88% missing per alignment, ~11 tapes recovered per cell.
⚠ But their **inference** handling is to filter to "the largest complete set of tapes without
missing data that includes at least a third of all cells" — they simulate dropout and then delete
it rather than model it. That is precisely the row **A6** gap this project exists to close.
⚑ Reusable finding: **PI distance is "particularly sensitive" to tape loss, while wRF rises only
weakly.** Topology degrades under dropout; branch lengths hold up. Tells us which metric will show
the effect.

⚠⚠ **Do not inherit their procedure.** Drawing parameters from a prior is *simulation-based
calibration* — it tests that the implementation is correct, not that the parameters are realistic.
Our homoplasy null needs parameters **fitted to Park**, at one measured point. Both have a place:
fitted for the null, drawn for the design sweep (§I.7.7) and for any SBC later.

## S3.2 The repository (`github.com/azwaans/SciPhy`)

⚠⚠ **CORRECTED AND EXTENDED by §S4.0 (2026-09-24), from reading the source of BOTH repos.**
The paper names two: `azwaans/SciPhy` (the package) and `seidels/sciphy-materials` (the
analysis). Four things below are incomplete or wrong — the tape-loss simulation is in **neither**
repo, their simulator cannot vary rates across branches, validation trees come from `bdmmprime`
at $\rho=3\times10^{-5}$ rather than TreeSim, and they already run a skyline+OU prior on $b$ and
$\delta$. See §S4.0.

`src/sciphy/evolution/simulation/SimulatedSciPhyAlignment.java`, **260 lines**, and the tree is an
**input** (`examples/single_bcode/simulation/simulate_alignment_fixed_tree.xml`). SciPhy does not
simulate trees at all — they come from BEAST's birth–death simulators or R's TreeSim. The core is

```java
long nPotentialInserts = Randomizer.nextPoisson(deltaT * clockRate);
while (nPossibleInserts > 0 && nPotentialInserts > 0) {
    int newInsertion = Randomizer.randomChoicePDF(transitionProbs) + 1;
    rootSequence[insertionIndex] = newInsertion; ... }
```

⇒ **Language decision: simulator in Python.** Forward simulation touches each edit once (Park scale
≈ 32 M draws per replicate — seconds in numpy). The paper's optimisations — subtree likelihood
caching 3.5×, tape-level threading, 8× overall at 1,000 sequences — are all **MCMC likelihood
evaluation**, the other workload. If SciPhy *inference* is wanted on simulated data, drive BEAST as
an external process on generated XML. Java is forced only if the A9 absorbing state has to live
inside BEAST's MCMC.

## S3.3 The birth–death sampling model

Start with one lineage at time 0. Until the present $T$, each extant lineage independently splits at
rate $b$ and dies at rate $\delta$. At $T$ each of the $N(T)$ survivors is sampled independently
with probability $\rho$. The **reconstructed tree** spans the sampled tips; everything else is pruned.

**Biological reading.** $b$ = per-cell division rate (mean wait $1/b$); $\delta$ = per-cell removal —
apoptosis, necrosis, immune clearance, or differentiation/emigration out of the sampled compartment.
Derived: net growth $r=b-\delta$ (doubling time $\ln2/r$) and **turnover** $\delta/b\in[0,1)$.

⭐ **Why $\delta$ is not a nuisance parameter for us.** Turnover acts through the *pull of the
present*: high turnover means most deep lineages died, so survivors' common ancestors are recent and
branchings pile up near the present. **$\delta$ therefore sets how many independent lineages exist
at each depth — which is exactly $m$**, and homoplasy is $\binom{m}{2}q$.

### S3.3.1 The mean, and why it only sees $b-\delta$

In $[t,t+dt]$, given $N(t)=n$: a birth occurs w.p. $nb\,dt$ ($\Delta N=+1$), a death w.p.
$n\delta\,dt$ ($\Delta N=-1$). So $\mathbb{E}[\Delta N\mid N(t)=n]=n(b-\delta)dt$, and by the law of
total expectation

$$\frac{d\,\mathbb{E}[N]}{dt}=(b-\delta)\,\mathbb{E}[N]\qquad\Longrightarrow\qquad
\mathbb{E}[N(T)]=e^{(b-\delta)T}$$

⚠ **Only the difference appears.** $b=10,\delta=9$ and $b=1,\delta=0$ have identical mean growth and
completely different trees. This is the root of the identifiability problem.
⚠ **And the mean is a bad summary**: at $b=0.6,\delta=0.3,T=10$, $\mathbb{E}[N]=20.1$ while
$P(\text{extinct})=0.49$ and the conditional mean is 39.2 — the "expected" value essentially never
occurs.

### S3.3.2 $\alpha$ and $\beta$, derived

Let $F(s,t)=\mathbb{E}[s^{N(t)}]$. Conditioning on the first interval $[0,dt]$ — divide (w.p.
$b\,dt$, giving **two independent copies**, hence $F^2$), die (w.p. $\delta\,dt$, giving 1), or
nothing — yields the **Riccati** equation

$$\partial_t F=bF^2-(b+\delta)F+\delta=(F-1)(bF-\delta)$$

Its roots are $F=1$ and $F=\delta/b$. Separating and applying $F(s,0)=s$:

$$F(s,t)=\frac{(bs-\delta)-\delta(s-1)e^{rt}}{(bs-\delta)-b(s-1)e^{rt}}$$

Setting $s=0$ and reading the coefficients gives, with $u=e^{rt}$,

$$\alpha=\frac{\delta(u-1)}{bu-\delta},\qquad \beta=\frac{b(u-1)}{bu-\delta},\qquad
F=\alpha+(1-\alpha)\frac{(1-\beta)s}{1-\beta s}$$

$$\Rightarrow\quad P(N=0)=\alpha,\qquad P(N=n)=(1-\alpha)(1-\beta)\beta^{\,n-1}\ (n\ge1)$$

**Verified** (`scratchpad`, 2026-09-15): $F(s,0)=s$; $F(0)=\alpha$; Riccati form $\equiv$ geometric
form to machine precision at six values of $s$; MC $\mathbb{E}[s^N]$ matches to 1.4 se at 30,000 reps.
Separately, $\mathbb{E}[N]$ 20.14 vs 20.09, $P(N{=}0)$ 0.4879 vs 0.4872, conditional mean 39.33 vs 39.17.

**Reading them.** Same denominator, numerators differ only $\delta$ vs $b$, so $\beta/\alpha=b/\delta$
exactly. Checks: $\delta=0\Rightarrow\alpha=0$; $T\to\infty$, $b>\delta\Rightarrow\alpha\to\delta/b$
(ultimate extinction = death/birth ratio); $b=\delta\Rightarrow\alpha=\delta T/(1+\delta T)\to1$
(critical processes die out, but only as $1/T$). Also $1-\beta=r/\Delta$ and $1-\alpha=ur/\Delta$
with $\Delta=bu-\delta$, so $\mathbb{E}[N]=(1-\alpha)/(1-\beta)=u=e^{rT}$. ✓

**The structural consequence:** conditional on survival $N$ is **geometric** — an *exponentially
bounded* tail. Exact for every $b,\delta,T$, not an approximation.

### S3.3.3 ⭐⭐ Shape and time factorise — verified

For a constant-rate birth–death, **conditional on tip count the topology does not depend on $b$ or
$\delta$**: lineages are exchangeable, so every labelled history is equally likely.

Verified by forward simulation at $n=8$, $P(\text{smaller root clade}=k)$:

| $k$ | Yule $\delta/b=0$ | low turnover 0.14 | high turnover 0.75 | Yule–Harding theory |
|---|---|---|---|---|
| 1 | 0.2905 | 0.2814 | 0.2914 | 0.2857 |
| 2 | 0.2858 | 0.2834 | 0.3005 | 0.2857 |
| 3 | 0.2806 | 0.2892 | 0.2645 | 0.2857 |
| 4 | 0.1431 | 0.1460 | 0.1435 | 0.1429 |
| accepted | 12,072 | 10,434 | 1,860 | — |

se = 0.0041 / 0.0044 / 0.0105; largest deviation 2.0 se on one cell of twelve. Theory: the root
splits $(i,n-i)$ with probability $1/(n-1)$ for **every** $i$ — uniform over ordered splits, so a
1-vs-7 split is as likely as 4-vs-4.

⇒ **tree generation factorises: shape is parameter-free (Yule/Harding), and all of $b,\delta,\rho$
act on the branching TIMES.**

⚠⚠ **"A random binary tree" is ambiguous and the wrong choice biases the homoplasy null.** Uniform
over *topologies* (PDA) is **not** uniform over *labelled histories* (Yule). PDA is markedly more
imbalanced, and most libraries' "random tree" means PDA. Birth–death gives Yule. Clade sizes set $m$.

### S3.3.4 ⚠ Identifiability: fit two parameters, not three

$(b,\delta,\rho)$ are not separately identifiable from reconstructed tree shape. Verified: BD$(1.0,0.5)$
sampled at $\rho=0.7$ and BD$(0.7,0.2)$ sampled completely give matching conditional clade-size
distributions (0.01199/0.01226, 0.01324/0.01345, … to $n=50$), though different $P(0$ sampled$)$
(0.498 vs 0.283) — the equivalence concerns the tree *given it exists*.
⚠ The rescaling $\delta\mapsto\delta-b(1-\rho)$ requires $\delta>b(1-\rho)$; at Park-like $\rho$ the
equivalent $\delta$ is negative ($-0.499$ at $\rho=0.0008$), so it is a statement about the density,
not a simulable process.

### S3.3.5 Three routes to a topology, and which to use

| route | how | verdict |
|---|---|---|
| **forward + reject** | simulate to $T$, $\rho$-sample, discard unless tips $=n$ | correct, extends to anything, but **0.7% acceptance at high turnover** (measured) and hopeless at $n=10{,}997$. Use only to validate |
| **forward to size** | run until $n$ extant lineages, stop | conditions on $n$ but **not on $T$** — a different distribution, and we need $T$ because it sets $\Lambda=\lambda T$ |
| **⭐ direct conditioned sampling** | (a) shape by uniform random joining; (b) $n-1$ branching times from the BDS density given $n$ and $T$ | exact, $O(n)$, scales. **This is the one to build** |

⚠ Owed: derive and verify the conditional branching-time density, checked against forward+reject at
small $n$ where rejection is still feasible.

## S3.4 ⚠⚠ A single homogeneous birth–death CANNOT produce Park's clone sizes

The geometric tail of §S3.3.2 is exponentially bounded. Fitting a geometric to each arm's **median**
and asking how many clones it predicts at least as large as the largest observed:

| arm | clones | median | max | expected $\#\ge$ max | observed |
|---|---|---|---|---|---|
| Mouse3 | 149 | 4 | 210 | $2.8\times10^{-14}$ | 1 |
| Mouse1 | 295 | 4 | 1,607 | $4.0\times10^{-119}$ | 1 |
| Mouse2 | 216 | 2 | 3,387 | underflow | 1 |
| Initial | 2,946 | 6 | 127 | $1.4\times10^{-3}$ | 1 |
| Subclone | 15 | 997 | 10,997 | $7.2\times10^{-3}$ | 1 |

Mouse2's largest clone holds **62.9%** of that arm's cells. Biologically unsurprising — it is a
metastasis experiment, clones differ in fitness, and Subclone's sizes are by design — but it is the
default we would otherwise have adopted.

⇒ **DESIGN DECISION: do not simulate clone sizes. Take them from the data and simulate the tree
within each clone conditioned on its observed size.** This is what SciPhy's own benchmark does for
its comparator trees ("conditioning on the number of tips to match that of the dataset"). It absorbs
the across-lineage rate heterogeneity, leaving only the much weaker assumption of constant rates
*within* a clone, testable against the prefix-clade-size-by-depth data (§D.4b, 1,567,321 nodes).
⇒ It also **removes** a $(b,\delta,\rho)$ fit: with shape parameter-free and $\rho$ collapsed, the
tree contributes essentially **one effective number** — how deep the coalescences sit.


## S3.5 ⭐ TreeSim source read (2026-09-22) — SciPhy's trees, and route (c) in the wild

SciPhy does not simulate trees. Validation uses 100 trees under a BDS model (Supp. Table 1);
the benchmark comparator uses **TreeSim v2.4** (Stadler's own R package), *"conditioning on the
number of tips to match that of the dataset"* (Methods p. 13). Source read from CRAN.

**⭐ `sim2.bd.fast.single.origin` IS route (c), and structurally identical to our design.** It draws
the $n-1$ branching times **iid** from the closed-form inverse CDF, sorts them descending, then
builds topology by **uniformly choosing which extant leaf splits** (`species <- sample(leaves,1)`).
Shape by uniform random joining, times from the BDS density — §S3.3.5's route (c) exactly. Our
forward sampler and TreeSim are two independent implementations of one distribution, so TreeSim is
available as a third-party cross-check should the forward/density equivalence ever be wanted.

**⭐⭐ TreeSim uses the $\rho$-rescaling §S3.3.4 called "not a simulable process" — and that is fine.**
```r
lamb1 = rho * lambda ;  mu1 = mu - lambda * (1 - rho)
```
is precisely $\delta\mapsto\delta-b(1-\rho)$, $b\mapsto b\rho$. §S3.3.4 noted that at Park-like $\rho$
the equivalent $\delta$ goes **negative** ($-0.499$ at $\rho=8\times10^{-4}$) and concluded it is
"a statement about the density, not a simulable process". **TreeSim lets `mu1` go negative and uses
it anyway**, because it enters only the density, never a forward simulation. ⇒ the note was right
about the *why* and over-cautious about the *consequence*: negative $\mu_1$ is the intended regime of
that transformation, not a breakdown.

**⚠ TreeSim's DEFAULT sampling is an approximation.** `sim.bd.taxa.loop` has three paths and the
default is `stochsampling=FALSE`:
```r
phy2 <- sim2.bd.reverse(round(n/frac), ...)                 # FIXED tip count
phy1 <- reconstructed.taxa(phy2[[1]], round(n/frac) - n)     # delete a FIXED number
```
That replaces genuine $\rho$-sampling — $\mathrm{Binomial}(N,\rho)$ with $N$ itself random — by a
deterministic $n/\rho$ tips pruned by a fixed count. Only `stochsampling=TRUE` takes the analytic
route. SciPhy's Methods do not say which they used. ⇒ do not treat their random-tree comparator as
drawn from the same BDS model they fit, without checking.

**⚑ Two smaller things.** `sim.bd.taxa` **samples the origin** from its conditional given $n$ (via
$r^{1/n}$) rather than fixing it, so it could not serve our problem, where $T$ is pinned by
$\Lambda=\lambda T$ — `sim.bd.taxa.age` is the one that fixes age. And `LTT.general` builds lineage
counts as cumulative furcations against sorted branching times, the same construction as
`04_tree_library.py`, so our LTT curves are directly comparable to theirs.


---

# Session S4 — The time- and state-varying recorder (2026-09-23/24)

*Derived in discussion with Justin over two sessions, after reading the SciPhy simulator source
directly. This section is the theory record for the editing layer. Nothing here has been run;
the associated proposal is in `analyses/2026-09_simulator/CLAUDE.md` under "PROPOSAL (2026-09-24)".*

## S4.0 ⚠⚠ Corrections to §S3.1–§S3.2, from reading the source

Both repos named in the paper were cloned and read (session scratchpad, not committed):
`azwaans/SciPhy` (the BEAST package) and `seidels/sciphy-materials` (the analysis repo).

1. **⚠ The tape-loss simulation is in NEITHER repo.** `src/sciphy/evolution/simulation/` contains
   exactly one class, `SimulatedSciPhyAlignment.java`, and it has no loss of any kind; a
   case-insensitive search for silencing/dropout/loss across both trees returns nothing relevant.
   `sciphy-materials/supplemental_figures/` holds scripts for supp. figs 1–14 and data for 2, 6,
   11, 20, 21 — the **sparsity figures are 23–26** and neither script nor data is present.
   ⇒ **The row-A6 result has no released implementation and we have no reference to check against.**
2. **⚠ Their simulator cannot vary rates across branches.** `SimulatedSciPhyAlignment` declares no
   `branchRateModel` input; it reads the rate only from `siteModel.getRateForCategory(0, child)`.
   The `<branchRateModel id="StrictClock">` element in their own
   `examples/single_bcode/simulation/simulate_alignment_fixed_tree.xml` is **inert**. By contrast
   `SciPhyTreeLikelihood` *does* honour a `BranchRateModel`. ⇒ a relaxed clock is inferrable in
   their framework but not simulable; rows A1/A2/A8 are unreachable by construction.
3. **⚠ One tape per simulation object.** `numberOfTargets = 1; //TODO rewrite for arbitrary
   #targets`. Their 10 (or 20) tapes are 10 separate `simulationObject` blocks, each with its own
   clock. Tape independence (row A5) is structural in their simulator, not an assumption they could
   relax.
4. **⚑ Validation trees come from BEAST, not TreeSim.** `sciphy-materials/figure_2/
   simulate_alignment_and_tree.xml` uses `bdmmprime.trajectories.simulation.SimulatedTree` at
   $b=0.8$, $\delta=0.2$ ($\theta=0.25$), process length $T=25$, and $\rho=3\times10^{-5}$ — a
   capture fraction **27× smaller** than the $8\times10^{-4}$ we inherited from their HEK293T
   constant. TreeSim is only the random-tree comparator (§S3.5 stands).
5. **⭐ The machinery for time-varying rates is already in their stack, pointed at the tree.**
   `figure_3/inference_output/2-typewriter_SKY_OU_clockPerSite_...xml` runs
   `BirthDeathSkylineModel` with `bdsky.OUPrior` on piecewise-constant $b$ and $\delta$ over
   `changeTimes` — a skyline with an Ornstein–Uhlenbeck smoothing prior, i.e. §G.2's object. The
   clock meanwhile stays 13 independent `StrictClockModel`s, one per tape (`clockPerSite` in their
   filenames means **per tape**). ⇒ moving that same prior onto $\lambda(t)$ is precedented.

## S4.1 The time-inhomogeneous chain, and why $\Lambda$-time is the right coordinate

Let $\lambda_z(t)$ be the editing rate of tape $z$ — units edits · tape$^{-1}$ · day$^{-1}$ — and

$$\Lambda_z(s,t)=\int_s^t\lambda_z(u)\,du,\qquad \Lambda_z(t)\equiv\Lambda_z(0,t)$$

the **integrated editing rate**, units edits per tape (dimensionless). This is the same $\Lambda$
the project already uses as a scalar ($\hat\Lambda$ = 2.87 Initial, 4.69 Subclone, 5.39/5.52/5.69
Mouse1/2/3, §log session 13); it is now a function, with $\Lambda_z(T)$ the old number.

The generator of §1a.3 becomes $q_{a,\,a\oplus\gamma_i}(t)=\lambda_z(t)\,\xi_i(t)$ for $|a|<N$. The
exit rate from every non-absorbing state is $\lambda_z(t)$, **independent of the state** — the one
property every piece of SciPhy's tractability rested on. Substituting $\tau=\Lambda_z(t)$ turns the
process into the homogeneous unit-rate chain:

> ⭐⭐ **In $\Lambda$-time the recorder is exactly SciPhy's model.** All time variation is absorbed
> into the clock change $t\mapsto\Lambda_z(t)$, plus $\xi$ evaluated at the pre-image
> $\Lambda_z^{-1}(\tau)$. Epoch boundaries, cell-state transitions and branch endpoints are then all
> the same kind of object — **knots in $\Lambda$**.

## S4.2 The conditional-uniformity theorem, derived

*(Why the simulation draws uniforms, and what generalises when $\lambda$ varies.)*

Take a constant-rate Poisson process on $[0,L]$. The probability of exactly one event in each of
$n$ infinitesimal windows at $u_1<\dots<u_n$ and none elsewhere factorises by independent
increments:

$$\prod_{j}\big(\lambda\,du_j\,e^{-\lambda du_j}\big)\times e^{-\lambda(L-\sum_j du_j)}\;\longrightarrow\;\lambda^{n}e^{-\lambda L}\,du_1\cdots du_n$$

Dividing by $P(N(L)=n)=e^{-\lambda L}(\lambda L)^n/n!$ gives

$$f(u_1,\dots,u_n\mid N=n)=\frac{n!}{L^{n}},\qquad 0<u_1<\cdots<u_n<L$$

**$\lambda$ cancels.** The rate sets *how many* edits there are; conditional on how many, it says
nothing about *where*, because a constant rate has no preferred moment. And $n!/L^n$ on the ordered
region is exactly the density of the order statistics of $n$ iid $\mathrm{Uniform}(0,L)$ — the $n!$
is the number of orderings collapsing onto one sorted tuple.

Redo with $\lambda(u)$: the numerator becomes $\big[\prod_j\lambda(u_j)\big]e^{-\mu}$ with
$\mu=\int_s^t\lambda$, the denominator $e^{-\mu}\mu^n/n!$, so

$$f(u_1,\dots,u_n\mid N=n)=n!\prod_{j=1}^{n}\frac{\lambda(u_j)}{\mu}$$

Now $\lambda$ survives as the **normalised intensity** $p(u)=\lambda(u)/\mu$, a density on $[s,t]$.
⇒ the times are order statistics of $n$ iid draws from $p$, uniform iff $\lambda$ is constant.
Inverse-CDF sampling: $F(u)=[\Lambda(u)-\Lambda(s)]/\mu$, so $u=\Lambda^{-1}(\Lambda(s)+V\mu)$ with
$V\sim U(0,1)$. **$V$ is the edit's position as a fraction of the branch's integrated editing
budget; $u$ is its calendar time; $\Lambda^{-1}$ is the dial between them.** Constant-rate check:
$\Lambda^{-1}(y)=y/\lambda$ recovers $u=s+V(t-s)$. ✓

**Why the truncation "keep the earliest" is exact.** The true process is a Poisson process
*stopped* at the $(N-|a|)$-th jump. Stopping does not move earlier jumps, so the true edit times are
the first $\min(n,N-|a|)$ order statistics of the unstopped process. The discarded draws are events
of a hypothetical unstopped process used as a sampling device, not edits that happened and were
lost. This is §1a.4's View A extended from counts to times.

**Why the sort is needed at all.** Under constant $\xi$ the symbols are exchangeable, so SciPhy may
write them into consecutive slots in any order — which is what it does. Under $\xi(t)$ they are not:
(i) the map (time order) → (slot index) *is* the temporal signal, the structure Chen et al. read as
bigram asymmetry; and (ii) when more events occur than there are open sites, the survivors are the
**earliest**, so a saturating tape records only early composition — the recorder's own bias toward
early events, and the late edge of the best-recorded window. **A tape is a queue, not a bag;** under
constant $\xi$ the two are indistinguishable.

## S4.3 The forward algorithm — two exact routes, and which to build

**Route (i), count-then-place** (SciPhy's, generalised): $n\sim\mathrm{Poisson}(\mu)$; draw $n$
uniforms; map by $\Lambda^{-1}$; sort; keep the first $n_{\rm eff}=\min(n,N-|a|)$; draw symbols from
$\xi(u_j)$.

**⭐ Route (ii), partial sums** — the CTMC written directly, and strictly better. The first $c$ jump
times of a unit-rate Poisson process are the partial sums of $c$ iid $\mathrm{Exp}(1)$, and the tape
can never need more than $c=N-|a|\le6$ of them:

1. draw $E_1..E_c\sim\mathrm{Exp}(1)$; $S_m=\sum_{l\le m}E_l$;
2. $n_{\rm eff}=\#\{m:S_m\le\mu\}$ by `searchsorted` ($S$ increasing by construction);
3. $u_m=\Lambda^{-1}(\Lambda(s)+S_m)$; write Categorical$(\xi(u_m))$ into slot $|a|+m$.

| | route (i) | **route (ii)** |
|---|---|---|
| draws per tape per branch | $\mathrm{Poisson}(\mu)$, unbounded | **exactly $c\le N$** |
| sort | required | **none — sorted by construction** |
| wasted draws at the wall | ~20% at $\Lambda\approx5.5$ | **none** |
| $\Lambda^{-1}$ evaluations | all $n$ drawn | only the $n_{\rm eff}$ kept |
| vectorises over tapes | yes | **yes** (array (tapes, $N$), `cumsum` on axis 1) |

⇒ **build route (ii); keep route (i) as the independent second implementation for cross-checking**,
which is the use the verification policy wants. ⚠ Sub-branches created by epoch boundaries or state
transitions must be processed forward in time, carrying $|a|$ across, because saturation couples
them.

## S4.4 ⭐ The likelihood survives, at $O(N^2K)$ per branch

With $\lambda,\xi$ piecewise constant on $K$ epochs crossing a branch (integrated rates $\mu_k$,
compositions $\xi^{(k)}$), edits in distinct epochs are independent Poissons and time orders them,
so an observed suffix $c=(c_1..c_j)$ is cut into **contiguous blocks**, one per epoch:

$$P(c,|c|=j)=\sum_{j_1+\cdots+j_K=j}\ \prod_{k=1}^{K}\Big[e^{-\mu_k}\frac{\mu_k^{\,j_k}}{j_k!}\prod_{m\in\text{block }k}\xi^{(k)}_{c_m}\Big]$$

which is a convolution, evaluated by the forward recursion

$$F_k(m)=\sum_{i=0}^{m}F_{k-1}(i)\,e^{-\mu_k}\frac{\mu_k^{\,m-i}}{(m-i)!}\prod_{l=i+1}^{m}\xi^{(k)}_{c_l},\qquad F_0(m)=\mathbf 1(m=0)$$

with the last slot absorbing all further mass exactly as Eq. 4 does. $O(N^2K)$ at $N=6$ — negligible.
**Preserved:** $P_{a,b}$ still depends on $a$ only through $|a|$ and the suffix $c$, so the prefix/lcp
machinery and the Eq. 9 intersection are untouched, and the pruning recursion is unchanged.
**Lost:** time-homogeneity — $P_{a,b}$ depends on $(s,t)$, not $t-s$ — so caching keyed on branch
length must be rekeyed on the interval.

## S4.5 State-dependent rates, and the condition for reusing the tree library

Give each lineage a latent state $\sigma_c(t)\in\{1..S\}$ evolving as a CTMC with generator $G$
(units transitions · cell$^{-1}$ · day$^{-1}$), inherited by both daughters at division. Then

$$\lambda_{z,c}(t)=\underbrace{r_z}_{\text{per-tape, }cis}\times\underbrace{\lambda_{\sigma_c(t)}}_{\text{per-state}}\times\underbrace{\lambda_0(t)}_{\text{global}}$$

with $r_z>0$ dimensionless (mean 1, = SciPhy's per-tape clock), $\lambda_\sigma$ in edits · tape$^{-1}$
· day$^{-1}$, $\lambda_0$ dimensionless (mean 1). Simulation is two-pass: **paint** the tree with a
state path (Gillespie along each branch, copy at nodes), then **edit**, treating state transitions as
extra knots. No change to §S4.3.

⚠⚠ **Painting states onto the existing tree library is exact only if the state is fitness-neutral.**
If the state changes $b$ or $\delta$, the reconstructed tree is conditioned on survival and on
$\rho$-capture and its lineages are enriched for the states that won; drawing a path from the
*forward* CTMC and laying it on a single-type tree gives a state distribution no experiment would
show. This is Session 16's survivorship bias, now blocking. ⇒ proliferative states require a
**multi-type birth–death in the tree layer**, and the library is then a stepping stone.
⭐ The expensive optimisation survives: with types the count trajectory becomes a *vector* and the
lineage an event lands on is uniform *within its type*, so the two-pass split of `01_bdtree.py`
(trajectory, then genealogy only on acceptance) is unchanged — bookkeeping, not complexity class.

**Inference cost.** A global $\lambda_0(t)$ keeps tapes conditionally independent given the tree, so
pruning factorises as now. A state-dependent $\lambda_\sigma$ does **not** — all $k$ tapes in a cell
share $\sigma_c$ (row A5/A8) — and is exact only conditional on the state path. ⇒ **augment, don't
marginalise** (§E.3): sample state paths, then tapes factorise and §S4.4 applies unchanged.
⭐ If the state is **measured** (transcriptome alongside the tape) the coupling disappears entirely.

## S4.6 Time- and state-dependent composition

Keep $\xi$ on the simplex with a multinomial logit. With $x_p(t,\sigma)$ the activity of pathway $p$
(units: normalised pathway activity, 0 = unstimulated),

$$\xi_i(t,\sigma)=\frac{\exp\big(\alpha_i+\sum_p w_{ip}x_p(t,\sigma)\big)}{\sum_j\exp\big(\alpha_j+\sum_p w_{jp}x_p(t,\sigma)\big)}$$

$\alpha_i$ = barcode-intrinsic bias in log-odds — §I.7.4's $\beta_i$, measured, spanning several
$\log_2$ units, predicted to Pearson 0.907 from pegRNA folding energy, and **designable**.
$w_{ip}$ = coupling; the clean design is $w_{ip}=w_p\mathbf 1(i=s(p))$, one recorder per pathway,
which reproduces §I.7.4's measured factorisation $\xi_i\propto\beta_i\,\sigma(\text{signal})$ exactly.
**Build the two-channel partition in from the start** (§I.6.4/§I.7.5): signal set $\mathcal S$ at
share $p$, constitutive set $\mathcal L$ of diversity $j$ at share $1-p$ with $w=0$. The
constitutive channel pins the clock and the tree; the signal channel carries the history.

⚠ **Assumption to state explicitly, with its failure mode.** Induction raises the induced channel's
pegRNA abundance. §0.2b says this changes $\xi$ and not $\lambda$, because PE is limiting
($[\text{writer for }i]\approx[\text{PE}]\times\text{pegRNA}_i/\sum_j\text{pegRNA}_j$ — the "two
cleanly separated knobs"). **If PE is not limiting, $\lambda$ and $\xi$ couple and a strong signal
looks partly like a rate burst.** Build the knobs separate with a switch that couples them.

### ⭐ A homoplasy consequence, DERIVED BUT NOT YET VERIFIED

Homoplasy is a collision between two independent writes at the same prefix position. With $\xi$
constant it is $q=\sum_i\xi_i^2$. With $\xi$ time-varying, two writes at times $t_1,t_2$ collide with
probability $\langle\xi(t_1),\xi(t_2)\rangle=\sum_i\xi_i(t_1)\xi_i(t_2)\le\sqrt{q(t_1)q(t_2)}$
(Cauchy–Schwarz, equality iff $\xi(t_1)=\xi(t_2)$). Two consequences in opposite directions:

- **Independent write times:** $\mathbb E\langle\xi(t_1),\xi(t_2)\rangle=\langle\bar\xi,\bar\xi\rangle=\bar q$,
  the $q$ of the *time-averaged* composition — exactly what a **pooled** estimate measures. So Park's
  pooled $q\approx0.0170$ is the right homoplasy input despite $\xi$ moving. Meanwhile
  $\mathbb E[q(t)]\ge\bar q$ by Jensen, so averaging *instantaneous* skew over-states homoplasy.
- **Correlated write times:** collisions happen at the same site index, and writes at the same index
  happened at similar times, pushing the quantity from $\bar q$ up toward $\mathbb E[q(t)]$.
  ⇒ **the per-site $q$ is the correct homoplasy input, not the pooled $q$** — which the
  park-compatibility README already recommends, now derived rather than asserted.

⚠ **Prediction, not yet properly tested:** Jensen requires the *edit-weighted* mean over sites to
exceed pooled $q$. The direction holds in 5/5 arms on the recorded per-site table using an
**unweighted** mean (gap $+0.00015$ Mouse3, $+0.00035$ Initial, $+0.00067$ Subclone, $+0.00096$
Mouse1, $+0.00224$ Mouse2 — 0.9%–13.0% of pooled $q$), but edit counts fall monotonically
$n_1>\dots>n_6$, so the weighted version is the one that must hold and it has **not** been computed.
Do not quote these numbers as a result.

## S4.7 ⚠⚠ What is identifiable, and the information budget

**The editing data alone cannot see calendar time.** For a tape with $n$ edits, the $j$-th edit
satisfies $\Lambda(u_{(j)})/\Lambda(T)\sim\mathrm{Beta}(j,n+1-j)$ — **the site index is a clock that
reads $\Lambda$, not $t$.** Every marginal feature of the edit data (depths, bigrams, per-site $\xi$)
is a statement in $\Lambda$-time, and $\lambda(t)$ *is* the map between $\Lambda$-time and calendar
time. ⇒ $\lambda(t)$ and $\xi(t)$ are identified **only** through something carrying calendar time:
the branching times, or an externally timed intervention (which is why Dox-gated windows, §I.6.5
revision 3, are so valuable). Scale: at $n=6$ on $N=6$, $\mathrm{sd}[u_{(j)}]$ runs $0.124T$–$0.175T$
across $j$ — $\pm15$–21 h in a 5-day run, against ENGRAM's $\ell_{\min}\approx6$ h.

**How much the tree can supply.** With $L(t)$ the reconstructed lineages-through-time, $k$ tapes per
cell and $U(t)$ the expected fraction of tapes not yet saturated, define the **exposure**

$$A(t)=k\,L(t)\,U(t)\qquad\text{[open tape-lineages; one unit = one unsaturated tape on one independent lineage]}$$

Expected edits in $[t,t+dt]$ anywhere in the tree is $\lambda(t)A(t)dt$, and if edit times were
observed, $\mathrm{sd}(\hat\lambda_B)/\lambda_B=1/\sqrt{\int_B\lambda A}=1/\sqrt{\mathbb E[\#\text{edits in }B]}$.
⭐ This is the quantitative form of Session 16's framing, and it sharpens it: **$L(t)$ sets how many
independent records exist at $t$ (precision); $L'(t)$ sets how finely time is cut at $t$
(resolution)**, since the knots partitioning $[0,T]$ into estimable intervals *are* the branching
times, and $L'/L$ is exactly Fig S3's tip rate. ⚠ At the mouse capture fraction Fig S3(b) found
essentially no branch points in the last tenth of $T$ ⇒ $\lambda(t)$ is unresolvable there no matter
how many cells are sequenced.

**Nonparametric identifiability.** With node times $0=t_0<\dots<t_J=T$ and $\Delta_j=\int_{I_j}\lambda$,
every branch spans a contiguous run of intervals and its count is
$\mathrm{Poisson}(r_z\sum_{j\in S_e}\Delta_j)$. Every knot is by construction a branch boundary, so
the incidence matrix is generically full rank and all $\Delta_j$ are identified. ⚠ But the finest
bin's separation rests on the one lineage that splits there, so its effective sample size is $O(k)$,
not $O(kL)$, and adjacent $\hat\Delta_j$ are strongly negatively correlated. **Binning and smoothing
are what buy back the factor $L$** — which is why the skyline with an OU prior (§S4.0 item 5) is the
right model class, not merely a convenient one. *Heuristic; to be checked numerically.*

**⚠⚠ The dangerous confound.** §2a.3 argues rate–time confounding is broken by fixed $T$ plus
ultrametricity. That kills a *global* rescaling, **not a local trade**: "few edits early" reads
equally as "$\lambda_0$ low early" or "coalescences sit later than assumed" — and Fig S3 established
that raising either $\theta$ or $\rho$ pushes branching times later. ⇒ **the early-time shape of
$\hat\lambda_0(t)$ is confounded with $(\theta,\rho)$**, and mouse $\rho$ is the number we do not
have. Testable on the existing library.

**⚠⚠ And the one specific to Justin's application.** A state that changes proliferation plausibly
changes editing rate through the same mechanism — the mouse paper's hematopoietic slowdown is
explicitly confounded between PEmax silencing and SAMHD1/dNTP-supply limits on prime editing, and
dNTP supply is cell-cycle linked. So $\lambda$ and $b$ may be coupled by **biology**, not merely
correlated in the posterior; and $b$ is what the tree measures, and the tree is what supplies
calendar time to $\lambda$. The clean underlying question is empirical: **is editing per unit time,
or per division?** §1a.3 records Typewriter's claim that it is per time. If that holds exactly, a
measured $\lambda$–proliferation correlation is real signal; if only approximately, a proliferative
burst and a rate burst are the same observation.

### ⭐⭐ Two targets with completely different budgets — the dilemma, stated

- **(A) Population signal history $\xi(t)$**: every edit in every cell is an independent draw. At
  $n_{\rm cells}=10^4$, $k=30$, mean fill $\approx4.5$ of 6 ($=\mathbb E[\min(\mathrm{Poisson}(\Lambda),N)]$
  at $\Lambda=5$; Park observes 5.02 on *recovered* tapes, biased up by the $-0.63$ depth–recovery
  correlation), that is $\approx1.4\times10^6$ draws — a channel at share 0.05 measured to ~1%
  relative in each of ten windows. **Over-determined.**
- **(B) Per-lineage state path $\sigma_c(t)$**: cells sharing an ancestor share its edits, so a
  branch has $k$ independent records, not $mk$. Budget $m=k(1-d)\Delta U$ edits, $\Delta$ the
  branch's integrated rate. **This is where $k\approx30$ bites.**

Evidence per branch (Poisson discrimination, expected log-LR in favour of the truth):

$$\mathcal I_{\rm on}=m\big[p_1\ln(p_1/p_0)-(p_1-p_0)\big],\qquad \mathcal I_{\rm off}=m\big[p_0\ln(p_0/p_1)-(p_0-p_1)\big]\ \text{nats}$$

⇒ **the worry is entirely about (B); (A) is over-determined by orders of magnitude.**
⭐ **Hard ceiling worth carrying into the design sweep:** a cell can record at most $kN$ symbols
ever — 180 at $k=30,N=6$ — of which at most ~30% may go to signal without swamping the lineage
channel (§I.6.4). **A cell has roughly fifty signal symbols to spend on its entire history.**

⇒ Both bullets of (B) and the temporal-resolution question are answerable **in closed form, without
a simulator**. See the proposal in `analyses/2026-09_simulator/CLAUDE.md`.

## S4.8 ⭐ The per-lineage budget, answered (2026-09-24)

*Supersedes the closing pointer of §S4.7. Full record: `analyses/2026-09_simulator/README.md`,
"Session 17 (cont.)".*

⚠⚠ **Correction to §S4.7's plan.** The per-branch KL there is the right *per-edit* quantity but the
wrong *unit*: a state persists across branches and each sublineage records it independently, so a
per-branch number is neither an upper nor a lower bound on what a lineage-level call can use. The
temporal-rank half was dropped: it addressed target (A), already over-determined, and its
row-normalised kernel made the rank grid-dependent by construction.

**The object that replaced it.** A switch at $(x_0,s_0)$, inherited, lasting $\Lambda_e$; its expected
evidence is

$$\mathcal I=k(1-d)\sum_b W_b\,\mathrm{KL}_{\rm Bern}(\bar p_b\|p_0),\qquad
W_b=E(e_b)-E(a_b),\qquad E(s)=\textstyle\sum_{j=1}^{N}P(j,\Lambda_T s)=\mathbb E[\min(\mathrm{Poisson}(\Lambda_Ts),N)]$$

with $\bar p_b$ the on-fraction-weighted share on branch $b$. Three things fall out: (i) the per-edit
KL is **Bernoulli**, not Poisson, because ENGRAM moves $\xi$ and not $\lambda$, so a branch's edit
count is uninformative; (ii) branch-only ≤ timing-known always, by convexity of KL in its first
argument; (iii) $E_{H_0}[\mathrm{LR}]=1$ per edit exactly, so the $e^{-c}$ tail bound holds for the
branch-only pseudo-LR. $E(s)$ and $\mathcal I$ verified against Monte Carlo (§ README).

**⭐ Answer to Justin's worry ($k\approx30$, $N=6$).** Per-lineage history is recoverable only for
**long ($\ge$1–2 edits/tape), strong ($\ge$15×), early (first ~60% of $T$)** switches — and then in
clades as small as **2–5 cells**, with branch-level timing costing little (83–97% kept at 2 edits).
Short ($\le$0.5 edits/tape), 2-fold, and late switches are out of reach. So the §S4.7 dilemma resolves
neither way cleanly: (B) is not dead, but it is confined to a regime, and the regime is set by
**duration and start time**, not by $\rho$, $n$ or tree timing. ⚠ Upper-bound caveat: the tree is
taken as known and homoplasy-free.

## S4.9 The editing layer, specified — the build this section licenses (2026-09-24)

*Theory for the proposal in `analyses/2026-09_simulator/CLAUDE.md`, "PROPOSAL (2026-09-24c)".
Nothing here has been built or run. Everything below is derived; what is derived and **not yet
verified** is marked as such and must not be quoted until the validation in that proposal passes.*

⚠ **Notation.** Following §S4.2/§S4.7, **$j$ indexes sites/slots and the $j$-th edit on a tape**.
That is NOT the design sweep's $j$ (lineage-symbol diversity, §I.7.5). A branch is **$e$**, never
$b$ — the house register reserves $b$ for the birth rate.

### S4.9.1 The rate, in three factors

$$\lambda_z(t)=\underbrace{r_z}_{\text{per-tape, }cis}\times\underbrace{\Lambda_T}_{\text{scale}}
\times\underbrace{\lambda_0(t)}_{\text{shape}}\qquad[\text{edits}\cdot\text{tape}^{-1}\cdot\text{experiment}^{-1}]$$

$r_z>0$ dimensionless with mean 1 over tapes (SciPhy's per-tape clock, and the measured 1.33–5.54
spread in mean depth on Mouse3); $\Lambda_T$ in edits/tape is the integrated rate of an average tape
over the whole experiment (5.39–5.69 measured on the mice, 2.87 on Initial); $\lambda_0(t)$
dimensionless with $\int_0^1\lambda_0=1$, so $\Lambda_z(1)=r_z\Lambda_T$ by construction. The
state factor $\lambda_{\sigma}$ of §S4.5 is **deliberately absent from the first build** and enters
later as a per-segment multiplier — it is what breaks conditional independence of tapes given the
tree, so it belongs with the state layer, not before it.

$$\Lambda_z(t)=r_z\Lambda_T\int_0^t\lambda_0(u)\,du\qquad[\text{edits/tape}]$$

is **$\Lambda$-time**: the clock on which an open tape is edited at exactly one expected edit per
unit, whatever $\lambda_0$ does (§S4.1). A branch $e$ spanning $[t_e^0,t_e^1]$ has length
$\mu_{e,z}=\Lambda_z(t_e^1)-\Lambda_z(t_e^0)$ edits/tape.

⭐ **$\Lambda_{\rm pre}$ (new).** Editing that happened *before* the clone founder, in edits/tape.
A tape then arrives at $t=0$ at depth $\mathrm{Poisson}(\Lambda_{\rm pre})$ truncated at $N$, with a
prefix **identical in every cell of the clone** — it consumes slots but carries no within-clone
lineage information. Default 0. ⚠ Whether Park's tapes were already editing before clone founding is
**not settled in these notes and has not been checked against the paper**; it is irrelevant to the
design sweep, where the start of recording *defines* the simulated experiment.

### S4.9.2 Piecewise-constant $\lambda_0$, and why its inverse is exact

Take knots $0=\kappa_0<\kappa_1<\dots<\kappa_G=1$ and levels $\omega_g>0$ on $[\kappa_{g-1},\kappa_g)$,
normalised by $\sum_g\omega_g(\kappa_g-\kappa_{g-1})=1$. Write the cumulative weight
$W_g=\sum_{g'\le g}\omega_{g'}(\kappa_{g'}-\kappa_{g'-1})$, so $W_0=0$ and $W_G=1$. For
$t\in[\kappa_{g-1},\kappa_g)$,

$$\Lambda_z(t)=r_z\Lambda_T\big[W_{g-1}+\omega_g(t-\kappa_{g-1})\big],\qquad
\Lambda_z(\kappa_g)=r_z\Lambda_T\,W_g .$$

$\Lambda_z$ is a straight line inside each epoch, so its inverse is two steps and no root-finding:
**(i)** locate $\tau$ among the precomputed knot values $r_z\Lambda_T W_g$ (`searchsorted`);
**(ii)** invert that epoch's line,

$$\Lambda_z^{-1}(\tau)=\kappa_{g-1}+\frac{\tau-r_z\Lambda_T W_{g-1}}{r_z\Lambda_T\,\omega_g}.$$

*Check, constant rate:* $G=1$, $\omega_1=1$, $W_0=0$ gives $\Lambda_z^{-1}(\tau)=\tau/(r_z\Lambda_T)$,
i.e. $\Lambda$-time is calendar time rescaled. ✓
⚑ **A zero-rate window ($\omega_g=0$, e.g. a Dox-gated pause) needs no special case**: it makes
$W_{g-1}=W_g$, so the interval it occupies in $\Lambda$-time is empty and the lookup can never land
inside it. The boundary tie has probability zero; the convention is to resolve it into the *next*
active epoch (an edit "at" the boundary happened when editing resumed).
⚠ The price of piecewise-constant is stated in §S4.9.6: it is a modelling choice about resolution,
not a property of the data.

### S4.9.3 Channels: what the signal competes with

Let there be $A$ signal channels. Channel $a$ has share $p_a(t)$ of insertions and within-channel
composition $\xi^{(a)}$; the lineage channel $\mathcal L$ takes the remainder with composition
$\xi^{L}$. Each within-channel composition sums to 1 over its own symbols, and **each symbol belongs
to exactly one channel**:

$$\xi_i(t)=\begin{cases}p_a(t)\,\xi^{(a)}_i,& i\in\mathcal S_a\\[2pt]
\big(1-\sum_a p_a(t)\big)\,\xi^{L}_i,& i\in\mathcal L\end{cases}
\qquad\Rightarrow\qquad \sum_i\xi_i(t)=\sum_a p_a(t)+\big(1-\sum_a p_a(t)\big)=1 .$$

Sampling factorises as **channel first, symbol second** — draw the channel with probabilities
$\{p_a(t)\}$ and $1-\sum_a p_a$, then the symbol from that channel's own composition. The two forms
are the same distribution; the factored one keeps the knob the signal moves ($p_a$) separate from the
designed, fixed compositions ($\xi^{(a)}$, $\xi^{L}$).
⭐ **The budget is the coupling.** Every edit is one write, so $\sum_a p_a(t)\le1$ always and
$\lesssim0.3$ in practice (§I.7.5's shared-tape ceiling). A second recorder does not get its own
capacity: it either splits the same ~30% or eats the lineage channel. **This is the design-sweep
statement of $(p,j)$ and it is why the partition goes into the data structure before it is varied.**

### S4.9.4 ⭐ Homoplasy with a signal channel — DERIVED 2026-09-24, ✅ VERIFIED 2026-09-27

§S4.6 established that two independent writes at $t_1,t_2$ collide with probability
$\langle\xi(t_1),\xi(t_2)\rangle$. Under the partition above, **assuming $\xi^{(a)}$ and $\xi^{L}$
are constant in time and only the shares $p_a$ move**, the inner product splits by channel because
the channels have disjoint symbol sets:

$$\langle\xi(t_1),\xi(t_2)\rangle=\sum_a p_a(t_1)p_a(t_2)\,q_a\;+\;\Big(1-\sum_a p_a(t_1)\Big)\Big(1-\sum_a p_a(t_2)\Big)q_L,$$

with $q_a=\sum_{i\in\mathcal S_a}(\xi^{(a)}_i)^2$ and $q_L=\sum_{i\in\mathcal L}(\xi^L_i)^2$.
*Derivation:* $\sum_i\xi_i(t_1)\xi_i(t_2)$ splits into one sum per channel; within channel $a$ it is
$p_a(t_1)p_a(t_2)\sum_i(\xi^{(a)}_i)^2$, and likewise for $\mathcal L$. At equal times this is
$q(t)=\sum_ap_a(t)^2q_a+(1-\sum_ap_a(t))^2q_L$. ✓
⭐ **What it says:** the signal channel's contribution to homoplasy is $p_a(t_1)p_a(t_2)q_a$, largest
when **both** writes happen while that channel is induced. With a single signal symbol $q_a=1$, so at
$p=0.3$ against Park's $q_L\approx0.0170$ the instantaneous $q$ is
$0.09+0.49\times0.0170\approx0.098$ — **~6× Park's measured $q$**, i.e. the effective alphabet
$1/q$ falls from ~57 to ~10. That is the signal-vs-lineage trade-off in one number, and it is the
quantity the design sweep has to price.
~~⚠ **Derived, not verified — do not quote** until check E of the proposal reproduces it.~~
✅ **VERIFIED 2026-09-27** by checks E/E_u of `analyses/2026-09_simulator/src/15` (README "Session
18"), on the realised write times, with one signal symbol and $\xi^L$ = the three Park mouse arms
pooled by edit count (**$q_L=0.01664$**, 113 symbols): both writes in the on-window ($p=0.30$)
**0.0976 observed vs 0.0982 predicted** ($z=-0.66$); one in the window, 0.0176 vs 0.0174; neither,
0.0165 vs 0.0164. At that $q_L$ the exact figures are $q=0.0982$, **5.9×** $q_L$, and $1/q$ falls
from **60 to 10** — the "~6×" and "~57 → ~10" above were computed at the rounded 0.0170 and do not
move. ⚠ Verified as a property of the **model and the generator**, not of ENGRAM data.
⚠ It still inherits §S4.6's open caveat: collisions occur at the *same site index*, and same-index
writes happened at similar times, so the pooled $q$ understates and the per-site $q$ is the right
input.

### S4.9.5 The four closed forms the build must be validated against

**A. Depth, at any node.** Along one root-to-node path a tape sees a single Poisson process in
$\Lambda$-time, stopped at $N$; branches merely partition that path. With
$\mu=\Lambda_{\rm pre}+\Lambda_z(t)$ elapsed at a node at time $t$,

$$P(D=d)=e^{-\mu}\mu^{d}/d!\ \ (d<N),\qquad P(D=N)=1-\sum_{d<N}e^{-\mu}\mu^{d}/d! .$$

⚑ **This does not involve the tree at all** — only elapsed $\Lambda$. So A tests the clock, the
inverse and the sampler, and is *blind* to whether edits were assigned to the right lineage. That is
precisely why D and E below are needed.

**B. Composition by slot** — the only check that sees edit **order**. Conditional on a tape's final
depth $d$ at $\Lambda$-elapsed $\mu$, the $j$-th edit's $\Lambda$-time $x$ has density $K_{j,d}$:

- **unsaturated, $d<N$:** exactly $d$ events fell in $[0,\mu]$, so by conditional uniformity (§S4.2)
  their times are the order statistics of $d$ iid $\mathrm{Uniform}(0,\mu)$ and
  $x/\mu\sim\mathrm{Beta}(j,\,d+1-j)$;
- **saturated, $d=N$:** the $N$-th jump landed at or before $\mu$, so
  $K_{j,N}(x)\propto f_{\Gamma(j,1)}(x)\,F_{\Gamma(N-j,1)}(\mu-x)$ on $0<x<\mu$ — the density of the
  $j$-th jump times the probability that the remaining $N-j$ jumps still fit. At $j=N$,
  $F_{\Gamma(0)}\equiv1$ and this is $\Gamma(N)$ truncated to $(0,\mu)$. ✓

Writing $\tilde\xi_i(x)=\xi_i(\Lambda_z^{-1}(x))$ for the composition as a function of
$\Lambda$-time, the expected share of symbol $i$ at slot $j$ among tapes of final depth $d$ is

$$\mathbb E\big[\text{share of }i\text{ at slot }j\,\big|\,d\big]=\int_0^{\mu}K_{j,d}(x)\,\tilde\xi_i(x)\,dx .$$

⚠ The kernel conditions on $(\mu,d)$, so the check must be run **within strata of $(r_z,d)$** — at
$r\equiv1$, grouped by final depth. Pooling over $r_z$ mixes kernels and the check becomes
uninterpretable. ⚑ Under constant $\xi$ this collapses to "every slot shows $\xi$", which is why a
time-varying $\xi$ is the only setting in which B has teeth.
✅ **Passed 2026-09-27 under a time-varying $\xi$** (share 0.02 → 0.30 → 0.02, with a zero-rate
window in $\lambda_0$): depth-6 tapes carry the signal symbol in 3.2 / 7.2 / 14.0 / 19.9 / 20.6 /
15.6% of slots 1–6, tracked by the kernel to ~0.001, worst $|z|=2.03$ over 42 cells. ⇒ **§S4.2's
queue-vs-bag ordering holds in the generator**; the abandon criterion was not triggered.

**D. The inherited prefix is exact.** Let cells $c,c'$ have last common ancestor $A$ at depth $D_A$
on tape $z$. Every edit on the root-to-$A$ path is shared by construction and edits after $A$ are
independent between the two lineages, so the two tapes **agree exactly in slots $1..D_A$**. Zero
tolerance: this is an assertion, not a statistic.

**E. Collisions beyond the divergence.** At slot $D_A+1$, if both lineages filled it, the two writes
are independent draws at their own times $t_1,t_2>t_A$, so they match with probability
$\langle\xi(t_1),\xi(t_2)\rangle$ of §S4.9.4. Because edit times are stored, the expectation can be
evaluated **on the realised $(t_1,t_2)$ pairs** rather than assumed — a sharp check, and the one that
verifies §S4.9.4.
⚠ Pairs within a tree share ancestry, so the standard error must be taken **across trees**, never
across pairs — the same error the project already recorded for pooled $\rho$ (weighting by
$n_C(n_C-1)$ hid the A9 signal).
⚠⚠ **Correction to this specification, found in the 20-tree smoke run (2026-09-27): random TIP
PAIRS are the wrong unit even with the se taken across trees.** A slot written just below the LCA
is shared by every tip beneath it, so most tip pairs compare the *same two edits*; per tree the
statistic rests on a handful of independent rare events (a match has probability ~0.018), and its
t-statistic over 20 trees tripped at $|z|=4.30$. The minimum-count rule overstated the information
**~11×** (115,828 expected matches at LCA depth 0, against 10,111 unique comparisons). The honest
unit is the **unique comparison**, keyed by (branch that wrote edit 1, branch that wrote edit 2,
tape). Both weightings are unbiased, because neither depends on the symbols; only the unique one
has a calibrated se. At 200 trees both passed. ⚑ The general lesson — *a cell-level comparison of
edits is redundant wherever the cells share the edit* — applies to every later statistic built on
simulated tapes. It does NOT apply to B, whose closed form is stated per tip: deduplicating B
would re-weight early edits (shared by many tips) against late ones and bias it under a
time-varying $\xi$.

### S4.9.6 ⚠ What piecewise-constant $\lambda_0$ does to an eventual posterior

If inference uses the same construction — a skyline of epoch rates with a smoothing prior, as their
stack already runs for $b,\delta$ (§S4.0 item 5) — three consequences follow, none of them bugs:
1. **Each $\omega_g$ is an epoch average.** Variation inside an epoch is smeared across it, so
   resolution is set by where knots are placed, which is a modelling choice, not a thing the data
   decide.
2. **Many epochs ⇒ weak, strongly anti-correlated estimates**, so a smoothing prior is needed
   (§S4.7's $O(k)$-not-$O(kL)$ argument); a sharp change then returns as a gradual ramp.
3. ⚠⚠ **Validation can flatter us.** If the simulated truth uses the *same* knots as the inference,
   the model is correct by construction. To measure recovery of a real, off-grid change, the
   generator's knots must differ from the inference's — finely stepped $\lambda_0$ approximates any
   smooth curve, so the generator does not restrict which truths can be planted. **Carry this into
   the state layer's validation design.**

---

# §S5 The dropout layer, rung 1 — technical dropout with no lineage structure (2026-09-29/30)

Specified in `analyses/2026-09_simulator/CLAUDE.md`, "PROPOSAL (2026-09-29)" and its amendments
1–7 (approved by Justin 2026-09-30); built as `src/17_dropout.py`, validated by `src/18`/`src/21`;
results README "Session 20". Rung 1 of the simulator's ladder: rung 0 = complete observation,
**rung 1 = technical dropout only**, rung 2 = heritable Dollo loss (row A9, not built).

## S5.1 The model, in four parts

Notation as §S4.9: $c$ a tip, $z=1..k$ a tape, $N=6$, $W(t)=\int_0^t\lambda_0$, tape speed $r_z$
(mean 1), $\mu_z=r_z\Lambda_T$ a tape's total expected edits; $\Lambda_{\rm pre}=0$, tips at $t=1$.

1. **Technical mask.** $X_{cz}\in\{0,1\}$, 1 = missing,
   $P(X_{cz}=1)=\pi_{cz}=\sigma(\alpha_c+\beta_z)$, $\sigma(x)=1/(1+e^{-x})$; the ladder's $M_3$
   family, so at rung 1 the ladder fits the true model. $\alpha_c=s_\alpha a_c$, $a_c\sim N(0,1)$
   iid over cells and **blind to the tree** — the definition of the rung. (T3's clone-clustered
   capture is deliberately absent, Justin 2026-09-30.)
2. **The tape panel** — §S5.2 — drawn once per simulated experiment, shared by every cell of every
   tree in it (all Park clones share one founder line's integrations).
3. **Depth-0 censoring.** Observed recovery $Y_{cz}=(1-X_{cz})\,\mathbb 1[D_{cz}\ge1]$, $O=1-Y$:
   exactly `23_dropout_matrix.py`'s rule, which codes a tape whose first site is `None` as `ABSENT`.
4. **Cell filters** at export: QC $R_c=\sum_zY_{cz}\ge R_{\min}$; ClonalBC retention with
   probability $\psi(R_c)$ (Park Mouse1: 36% at 20–40 tapes … 83% at 140+).

Mask granularity is the **whole tape**: 0.02% internal gaps in Park, and the flat per-cell depth
profile excludes 3′ truncation (park-compatibility Fig 3d/e).

## S5.2 The closed-locus latent — why each piece

**Problem it solves.** In Park a minority of tapes are both rarely read and shallow — Mouse1's 15%
with recovery < 0.3 average 3.58 filled sites against 4.86 — a **step**, not a slope ($\rho=+0.119$
above the cut). Mechanism (park-compatibility README, "Construct and readout"): a closed integration
site is poorly transcribed (the tape is read from RNA) and poorly reached by the prime editor.
Drawing recovery and speed independently would delete the depth–dropout link that makes editing and
dropout non-separately-fittable (§S3 / log session 13), and would understate censoring, since slow
tapes are the ones left unedited. One hidden per-tape switch drives both:

$$u_z=\mathbb 1[U_z<\phi],\quad \beta_z=\mu_\beta+\Delta_\beta u_z+s_\beta\varepsilon_z,\quad
r_z=\bar r_0\,r_{\rm cl}^{\,u_z}\,e^{s_rv_z-s_r^2/2},\quad \bar r_0=\frac{1}{1-\phi+\phi r_{\rm cl}}$$

- $\phi$ = fraction of closed tapes; drawn through a uniform $U_z$ so the closed set is **nested** as
  $\phi$ rises (common random numbers).
- $\mu_\beta$ = overall dropout level, **solved** so the panel's realised tapes give mean technical
  missingness $\bar p=\frac1k\sum_z\mathbb E_\alpha\,\sigma(\beta_z+\alpha)$ (Gauss–Hermite
  over $\alpha$, Brent root); $\bar p$, not $\mu_\beta$, is the swept knob.
- $\Delta_\beta$ = closed-tape read penalty (2 logits: 30% → 76% missing); $s_\beta$ = within-class
  recovery scatter.
- $r_{\rm cl}^{u_z}$ switches the closed slowdown on; $e^{s_rv-s_r^2/2}$ has mean exactly 1;
  $\bar r_0$ makes $\mathbb E[r]=1$ (**the average tape held fixed**, Justin's choice), so raising
  $\phi$ is not confounded with less editing overall and $\Lambda_T$ keeps its meaning.
- $\varepsilon_z\perp v_z$: the class is the only link, so
  $\mathrm{Cov}(\beta_z,\ln r_z)=\Delta_\beta\ln r_{\rm cl}\,\phi(1-\phi)<0$ and, exactly,
  $\mathbb E[(\beta_z-\mu_\beta)\ln r_z]=\Delta_\beta\phi\,(\ln\bar r_0+\ln r_{\rm cl}-s_r^2/2)$.
- ⚑ **The recovery-0.3 "threshold" is not a simulator parameter.** It enters only when choosing
  $(\phi,r_{\rm cl})$ to resemble Park; the sharpness of the simulated step is $\Delta_\beta$ vs
  $s_\beta$ (large penalty, small scatter → two clouds; the reverse → a slope).
- ⚑ Even at $\phi=0$ the unedited share exceeds $e^{-\Lambda_T}$ (0.079 vs 0.055 at $\Lambda_T=2.9$,
  library manifest): $\mathbb E[e^{-r\Lambda_T}]>e^{-\Lambda_T}$ by Jensen under the $s_r$ spread.
  Expected, not a finding.

## S5.3 ⭐⭐ Depth-0 censoring makes OBSERVED missingness heritable — derived, ✅ verified in the model

Two tips $c,c'$ whose last common ancestor $x$ sits at time $t_x$; write $W_x=W(t_x)$. On tape $z$:

1. A tip is unedited iff its whole root-to-tip path carries no edit. Branches partition the path, so
   by §S4.9.5 A, $P(D_c=0)=e^{-\mu_z}$.
2. Both are unedited iff the **shared** path (to $x$, expected $\mu_zW_x$ edits) and **both private**
   paths ($\mu_z(1-W_x)$ each) carry none — three independent Poisson events:
   $P(D_c=0,D_{c'}=0)=e^{-\mu_zW_x}\,e^{-2\mu_z(1-W_x)}=e^{-\mu_z(2-W_x)}$.
3. Inclusion–exclusion: $P(D_c\ge1,D_{c'}\ge1)=1-2e^{-\mu_z}+e^{-\mu_z(2-W_x)}$.
4. The mask is independent of depth and across cells given $(\alpha,\beta)$, so with
   $\bar O=Y$, $P(\bar O_c)=(1-\pi_c)(1-e^{-\mu_z})$ and
   $P(\bar O_c\bar O_{c'})=(1-\pi_c)(1-\pi_{c'})\,P(D_c\ge1,D_{c'}\ge1)$.
5. Hence, conditional on the realised $\alpha$ (the form the validation uses),
   $$\mathbb E[O_cO_{c'}]=1-(1-\pi_c)(1-e^{-\mu_z})-(1-\pi_{c'})(1-e^{-\mu_z})
   +(1-\pi_c)(1-\pi_{c'})\big(1-2e^{-\mu_z}+e^{-\mu_z(2-W_x)}\big),$$
   and averaged over $\alpha$ the covariance is
   $$\mathrm{Cov}(O_c,O_{c'}\mid t_x)=(1-\bar p_z)^2\big[e^{-\mu_z(2-W_x)}-e^{-2\mu_z}\big]
   \;\xrightarrow{W_x\to1}\;(1-\bar p_z)^2e^{-\mu_z}(1-e^{-\mu_z}).$$
   No-effect value 0 (unrelated tips, $W_x=0$); it rises with how late the pair split.

**Why it matters.** Rung 1 has *no* silencing, yet its observed missingness co-varies along the tree,
because "no edit yet" is itself inherited. The disjoint tape split of park-compatibility `73`/`74`/
`77` does not defeat it — this is a shared state *within* one tape, and relatives are found
correctly on the other half. Hand arithmetic (illustration, not a result): sister covariance
$\le0.004$ at the mice's $\mu\approx5.5$; $\approx0.035$ at Initial's $\hat\Lambda=2.87$ (correlation
~0.2 against a variance of $0.25\times0.75$); larger on slow tapes, which are the poorly read ones.
⚠⚠ **Bears on the Pre-TX heritable-silencing numbers** (variogram top bin +0.2618; ladder +4.59
nats/cell, $Q$ 7.1%; unanimity 9.77× vs 1.22×; 2,019 events / 2.46%), less on Subclone
($\hat\Lambda=4.69$), essentially not on the mice. Direction: inflation only. **Magnitude on Park
unknown, and conditional on $\Lambda_{\rm pre}$** — a tape edited before the clone founder cannot be
unedited within the clone. An all-unedited small subclade also produces the Dollo test's "exactly
all missing" excess. ⇒ the rung-1 negative control (censoring off vs on) is what measures it.

**Verification.** ✅ Two-tip Monte Carlo (4 settings, $4\times10^6$ draws): $|z|\le0.87$; technical-
only covariance 0 to $10^{-4}$. ✅ In the generator (`src/21`, 840 trees × 5 panels, pooled):
both-unedited 0.09848 observed vs 0.09863 predicted on SLOW ($z=-0.64$); both-observed-missing
0.22661 vs 0.22670 ($z=-0.36$). The independence prediction misses by $z=26.8$ (pooled, SLOW).

## S5.4 The closed forms, and their status (`src/18`, PASS 2026-09-30)

F0 the panel law (unit = panel) · F1 $P(X=1\mid\eta)=\sigma(\eta)$ · F2
$P(O=1)=1-(1-\pi)(1-e^{-\mu_z})$ · F3 $P(D=d\mid Y=1)=P(\min(\mathrm{Pois}(\mu_z),N)=d)/(1-e^{-\mu_z})$
by class · F4t $\mathbb E[X_cX_{c'}]=\pi_c\pi_{c'}$ (the mask never reads the tree) · F4o §S5.3 ·
F5 retention $=\mathbb 1[R_c\ge R_{\min}]\psi(R_c)$ · H hard assertions (encoding in `23`/`44`'s
formats, prefix-code bijection, replay). F4 pairs = one tip from each side of every internal node,
per tape — never random tip pairs (§S4.9.5 E's lesson).

⚠⚠ **A defect in my check set, found when the validation failed by rule (seed 30092026):** F4o and
F4t coincide wherever censoring is rare ($z$ correlation 0.98–1.00 in BASE/FILTER), so one
fluctuation counted as two trips; and the ten $W$-bins of a check share their trees, so a sign
pattern across bins tracks the pooled value and is not independent evidence. Resolved by Justin's
amended scoring (validation code only; generator untouched): **each F4 check counts through one
pooled cell per fixture, and F4o only where censoring is not negligible.** ⚑ Generalises §S4.9.5's
lesson: *two statistics that coincide in a regime must not both count toward a verdict there.*

## S5.5 What rung 1 does NOT establish

- ⚠ It generates a *model*: no heritable loss (rung 2), no *trans* symbol removal (row A9's untested
  limb), no clone-level capture, no site-6 mechanism.
- ⚠ A Park-shaped run inherits a **double count**: measured $\hat\beta_z$ already contains depth-0
  censoring and heritable loss, so feeding it in as the *technical* rate counts both twice. To be
  handled in the negative control's proposal.
- ⚠ Editing and dropout must still be fitted **jointly** before any Park-calibrated claim.

---

# §S6 The dropout layer, rung 2 — heritable silencing as complete Dollo loss (2026-10-01)

Specified in `analyses/2026-09_simulator/CLAUDE.md`, "PROPOSAL (2026-10-01, rev. 1)" (approved by
Justin 2026-10-01); built as `src/22_silencing.py`, validated by `src/23` (README "Session 21", PASS).
Rung 2 of the ladder: a tape silenced in a cell is unreadable in every descendant and never returns
($\hat\pi\equiv1$). Decisions (Justin): knob = target silenced fraction; per-unit-time hazard with a
timing shape; no pre-founder silencing (one tree = one clone); the same hazard on every tape.

## S6.1 The model

Notation as §S4.9/§S5; branch $e$ = edge into node $e$ on $[t_e^0,t_e^1]$, stem $[0,t_{\rm root}]$;
$n_e$ tips below $e$; $x$ the LCA of tips $c,c'$. Silencing is a Poisson process per tape per lineage,
$\zeta(t)=\Gamma_T\zeta_0(t)$ [events · tape⁻¹ · lineage⁻¹ · experiment⁻¹], $\int_0^1\zeta_0=1$,
$\zeta_0$ piecewise constant on its own knots; exposure $\Gamma(t)=\Gamma_TW_\zeta(t)$,
$W_\zeta=\int_0^t\zeta_0$ (the silencing analogue of $\Lambda$-time); branch hazard
$\Gamma_e=\Gamma_T[W_\zeta(t_e^1)-W_\zeta(t_e^0)]$.
- **Sampler** (route (ii) with one slot): $E_{e,z}\sim{\rm Exp}(1)$, $L_{e,z}=\mathbb 1[E\le\Gamma_e]$,
  $t^*=W_\zeta^{-1}(W_\zeta(t_e^0)+E/\Gamma_T)$ with §S4.9.2's exact inverse. Exact by memorylessness,
  branch independence and absorption. Monotone in $\Gamma_T$ ⇒ silenced sets **nested** across the
  knob at fixed $\zeta_0$ (not across shapes).
- **Dollo:** $H_e=H_{{\rm pa}(e)}\vee L_e$, nothing above the stem; a visible event tops a lineage's
  first loss, $V_e=L_e\wedge\neg H_{{\rm pa}(e)}$. Clone-wide loss = a loss on the stem.
- **Observation:** $Y=(1-X)(1-H)\mathbb 1[D\ge1]$. Editing is untouched (unobservable under complete
  loss with no *trans* limb).

## S6.2 The knob and its closed forms (✅ verified in the generator, `23`, 2026-10-01)

Every tip's path carries exposure $\Gamma_T$ whatever the tree, so with $\bar H$ = expected fraction of
tip × tape entries silenced at harvest (true state, before mask, censoring and filters),
$$\bar H=1-e^{-\Gamma_T},\qquad\Gamma_T=-\ln(1-\bar H)$$
— independent of the tree and of $\zeta_0$ ($\zeta_0$ moves *which* cells share a loss, not how many
entries are lost). Solved on the expectation; the realised fraction fluctuates with
$\mathrm{Var}(\hat H_z)=n^{-2}\sum_{c,c'}e^{-2\Gamma_T}(e^{\Gamma_TW_\zeta(t_x)}-1)$, larger when
silencing is early (big clades). Forcing it per tree would condition the process and distort event
sizes. In the knob:
- **Pairs:** $P(H_c{=}0,H_{c'}{=}0\mid t_x)=(1-\bar H)^{2-W_\zeta(t_x)}$, so
  $\mathrm{Corr}=\frac{(1-\bar H)[(1-\bar H)^{-W_\zeta(t_x)}-1]}{\bar H}\to W_\zeta(t_x)$ as $\bar H\to0$:
  ⭐ **relatives' correlation in silencing = the share of the silencing hazard they lived through
  together.**
- **Visible events:** $P(V_e)=(1-\bar H)^{W_\zeta(t_e^0)}[1-(1-\bar H)^{\Delta W_\zeta}]$, and
  $\sum_en_eP(V_e)=n\bar H$ exactly.
- **Heritable share** (silenced entries in clades ≥ 2 cells, the part a relatedness statistic can
  see): $\bar H_{\ge2}/\bar H\to1-\frac1n\sum_c[1-W_\zeta(t^0_{e(c)})]$ — one minus the mean share of a
  cell's hazard spent on its own terminal branch. Fixtures at $\bar H$=0.25 (validation tree mix): 75%
  constant, 86% early, 31% late. ⇒ **quote $\bar H$ with $\zeta_0$ and the heritable share, never alone.**
- **Composed:** $P(Y=1)=(1-\pi)(1-\bar H)(1-e^{-\mu_z})$; the three causes are independent factors.

**Library (`src/24`, 2026-10-01):** 21 settings ($\bar H$ {0, .01, .02, .05, .10, .20, .33} × constant /
early / late) on the rung-1 library's trees and replicates. Expected heritable share at $\bar H$=0.10,
$\theta$=0.3 runs **20% ($n$=25, $\rho$=0.002, late) to 97% ($n$=1,976, $\rho$=0.25, early)**; it rises
with $\rho$, with $n$, and with earlier timing. ⚠ Under constant timing singletons are a minority even
at $\rho$=0.002 (34–50%) — the proposal's "most losses are singletons at low $\rho$" held only for
late timing.

## S6.3 ⚠ Silencing and depth-0 censoring are one object, mirrored — DERIVED, half verified

Censoring = the *not-yet-hit* state of a first-event process (first edit), §S5.3; silencing = the
*hit* state. Since $\mathrm{Cov}(H,H')=\mathrm{Cov}(1-H,1-H')$ the pair covariance is the same
function $e^{-r(2-w)}-e^{-2r}$ with $(\Gamma_T,W_\zeta)$ for $(\mu_z,W)$. At a matched missing fraction
$m_0$ (constant hazards):
$\mathrm{Corr}_{\rm cens}(w)=m_0(m_0^{-w}-1)/(1-m_0)$ vs
$\mathrm{Corr}_{\rm sil}(w)=(1-m_0)((1-m_0)^{-w}-1)/m_0$ — rare censoring is convex in split time
(only very recent relatives), rare silencing about linear. Illustration only: $m_0=0.1$, $w=0.5$
gives 0.24 vs 0.49. ⇒ candidate discriminators for the negative control: variogram convexity
(⚠ a late $\zeta_0$ also makes silencing convex) and the depth of observed relatives on the same tape.
Both halves of the covariance are now verified separately (§S5.3 censoring; `23` G2 silencing); the
matched-$m_0$ comparison itself has not been run. No recorded number moves.

## S6.4 What rung 2 does NOT represent

Partial loss (Mouse3 partial fraction 29.9% by the rebuilt detector); the *trans* limb (symbol
removal); per-division silencing; tape-to-tape propensity (⚠ unknowable from Park as it stands:
Fig 3b's low recovery is read as integration expression, which fits both "prone to silencing" and
"already silenced in the shared founder line", and a naive per-tape event count is biased because a
high-baseline-missing tape gives a loss less contrast); silencing shared across clones of one line.

---

# §H.7 LAML, ConvexML, LAML-Pro — close read for the reconstruction tool (2026-10-01)

Read in full: Chu, Mai, Schmidt & Raphael 2025 (*Genome Biol* 26:189, **LAML**); Prillo, Ravoor, Yosef &
Song 2025 (*Syst Biol* 75:115, **ConvexML**); Chu, Schmidt & Raphael 2026 (bioRxiv 2026.03.27,
**LAML-Pro**). PDFs in `refs/` (gitignored). Supplements not read.

## H.7.1 LAML — ML time-scaled trees under the PMM model
- **Model (per target site, sites independent).** CTMC on $\{0,1..M,-1\}$:
  $Q_{0,0}=-(1+\nu)$, $Q_{0,m}=q_m$, $Q_{0,-1}=\nu$, $Q_{m,-1}=\nu$; edited states never change except
  to silencing $-1$ (absorbing). With $\delta_e=\lambda t_e$ (mutation units),
  $\Psi(0\to0)=e^{-\delta(1+\nu)}$, $\Psi(0\to m)=q_me^{-\delta\nu}(1-e^{-\delta})$,
  $\Psi(\cdot\to-1)=1-e^{-\delta\nu}$, $\Psi(m\to m)=e^{-\delta\nu}$. ⇒ silencing hazard is $\nu\lambda$,
  i.e. per unit *editing* time. Layer 2: $-1\to\,?$ w.p. 1, any other state $\to\,?$ w.p. one global
  $\phi$. $q$ are **fixed hyperparameters**, never estimated.
- **Inference.** Ultrametric constraint as path-sum equalities on $\delta_e$ ($\sum_{\rm path}\delta_e=\lambda\tau$).
  Fixed topology: EM — E-step posterior transition counts in 5 classes per edge ($O(NK)$ via the
  sparse $\Psi$); M-step closed form if $\nu=0$ ($\hat\rho_e=C^{z\to z}/(C^{z\to z}+C^{z\to a})$,
  $\hat\phi=N_{\rm miss}/NK$), else block coordinate ascent (CVXPY/MOSEK). Topology: NNI + simulated
  annealing, full EM per proposal. Multi-progenitor variant: a progenitor label is one more
  "site" with its own silencing/dropout ⇒ each label forced to be one root clade.
- **Results worth keeping.** Mutation-count (parsimony) branch lengths are biased low, worse toward the
  tips, because available sites deplete — the same saturation point as §S4. On KP-tracer the
  silencing-aware tree attributes 175 of 753 missing entries to 80 heritable events; on the Startle
  tree the same data give $\nu=0$ and an inflated $\phi$ — **the tree and the missingness model
  identify each other**. ⚠ Published trees for the same sample differ by normalised RF 0.58–0.81
  between methods with comparable distance correlations: topology uncertainty is large and
  unreported. Scale: 5,000 cells < 24 h; deduplication of identical genotypes (21,108 → 1,461) is
  what makes the largest sample feasible.

## H.7.2 ConvexML — dating a fixed topology as a convex problem
- **Model.** Same irreversible single-hit CTMC, no silencing state; all missingness assumed
  *missing always completely at random* (ignorable) — they state themselves that time-dependent
  silencing is **not** ignorable but assume it anyway. Double resections encoded as two independent
  flanking indels + missing interior.
- **Conservative maximum parsimony (CMP).** Reconstruct only ancestral states unambiguous under all MP
  reconstructions; ambiguous → missing. With ancestral states fixed, each edge contributes
  $-\mathrm{uncuts}\,c\ell+\mathrm{cuts}\log(1-e^{-c\ell})$, $q$ drops out, and the MLE over branch lengths
  is **convex**. Bias of CMP → 0 geometrically as the indel alphabet grows.
- **Subtree-collapse theorem.** For any CTMC, the MLE can always set a homogeneous subtree's branch
  lengths to 0 — the plateau, as a theorem. Fix: minimum branch length $\epsilon$ (≈ minimum division
  time / $T$) plus pseudocounts $\lambda$ (= MAP under a prior). ⭐ **Regularisation mattered more than
  marginalising ancestral states**: ConvexML beat LAML on 106/106 intMEMOIR trees, attributed to
  LAML's lack of regularisation.
- Uncertainty: suggests character bootstrap; argues averaging over many trees replaces per-tree
  uncertainty. Topology is an input (Cassiopeia Maxcut in their benchmark).

## H.7.3 LAML-Pro — genotypes as latent, a general emission layer
- PMMO = PMM editing CTMC + per-leaf emission $\Gamma(x\mid z)$: $\Gamma(?\mid-1)=1$;
  $\Gamma(?\mid z)=\phi$, else $(1-\phi)f_z(x)$, with $f_z$ a density over raw observations (imaging
  KDE; UMI counts in their supplement). Genotypes are marginalised in pruning; MAP genotypes read off
  the posterior afterwards.
- Changes vs LAML: M-step solved jointly by IPOPT with exact sparse Hessian; **minimum branch length
  $\omega_e\ge\varsigma\varrho$ adopted from ConvexML**; ultrametric or unconstrained. Still NNI +
  annealing, still no support values ("bootstrap would be helpful" is future work), SPR/TBR and
  constraint clades named as future scaling.
- Results: genotype error from imaging 25–50% → 0.3%; RF vs published trees 0.54 (PEtracer), 0.96–1.0
  (baseMEMOIR). 300 cells × 5,000 NNI ≈ 1.7 h; 3,108 cells × 25,000 NNI = 18 h, one core.

## H.7.4 ⭐ What transfers to DNA Typewriter, and what does not
1. **None of the three can represent a sequential tape.** Their unit is an independent single-hit
   site; a Typewriter tape is one character whose state is an ordered prefix (§1a, §1c). Encoding the
   6 slots as 6 independent sites misstates timing (slot $j$'s waiting time is Gamma($j$), not Exp) and
   discards edit order — and **order is the only channel through which $\xi(t)$ is recorded**
   (§S4.2, §S4.7). Decisive for the signalling goal.
2. **The emission-layer abstraction (LAML-Pro) is exactly right for our readout**, and generalises for
   free in pruning: per (cell, tape) technical dropout $\sigma(\alpha_c+\beta_z)$ instead of one $\phi$;
   **depth-0 censoring as $\Gamma(?\mid\text{depth }0)=1$** (Park's `ABSENT` rule — strongly
   non-ignorable, so ConvexML's MACAR is wrong for us); artifact symbols; silencing as the absorbing
   hidden state (our rung 2 is LAML's $-1$, per tape, with $\zeta_0(t)$ instead of a constant).
3. **Parameterise node times, not branch lengths in mutation units.** $\delta_e=\lambda t_e$ only holds
   for a constant rate; a time-varying $\lambda_0(t)$, per-tape $r_z$ or a lineage multiplier
   decouples them. The ultrametric constraint then holds by construction (no path-sum equalities).
4. **ConvexML's convexity survives sequential editing** (derived 2026-10-01; ✅ checked numerically,
   $\ell\in[0.01,12]$ edits/tape): given ancestral prefixes, an edge with $m$ edits and no saturation
   contributes $\log\mathrm{Pois}(m;r\ell)$ (concave; linear at $m=0$), and one that fills its $c$ open
   slots contributes $\log P(\mathrm{Gamma}(c,1)\le r\ell)$ (log-concave for $c\ge1$). $\ell$ is linear in
   node times ⇒ **CMP-lcp dating is a convex problem in node times** — a cheap, globally optimal
   initialiser. The exact SciPhy marginalisation over $\le N+1$ prefix states is cheap anyway, so CMP
   is an initialiser, not the method.
5. **Regularisation = a tree prior.** Their $\epsilon$ and pseudocounts are ad hoc priors; our
   birth–death $(b,\delta,\rho)$ density on node times (already in the simulator) is the principled
   version and also supplies calendar time (§S4.7).
6. **Not borrowed:** EM with model-specific M-steps (LAML-Pro already had to re-derive it once; every
   extension — $\lambda(t)$, $\xi(t)$, lineage multipliers — would need another) ⇒ autodiff gradients
   instead; posterior ancestral states (their "imputation") come from the gradient of $\log L$ with
   respect to the leaf emissions. NNI-only annealing without support values.
7. **Use them as baselines** on the simulator library (LAML with slots encoded as sites; ConvexML on
   a given topology) — measures what the sequential model buys.

---

# §H.8 The four likelihoods side by side, and what our engine changes (2026-10-01)

*Sources: SciPhy (Seidel, Zwaans et al. 2026, Nat Commun 17:7398) Methods "Editing model for barcodes
with ordered inserts", "Transition probabilities" (Eqs 3–7), "Likelihood calculation" (Eqs 8–12),
"Implementation", "Validation"; Discussion on lossy data. LAML (Chu et al. 2025) Methods "The PMM
model" (Eqs 3–7), "Likelihood computation" (Eqs 8–9), "Maximum likelihood inference" (Eqs 10–11),
"The EM algorithm" (Eqs 12–14), "Topology search", "Multi-progenitor" (Eq 15). ConvexML (Prillo et al.
2025) "A Statistical Model…" (Eqs 1–2), "Modeling missing data", "Encoding double-resections",
"Maximum Likelihood Estimation of Branch Lengths" (Eqs 3–15, Prop. 1), "Regularizing the MLE"
(Thm 1, Eq 16). LAML-Pro (Chu, Schmidt & Raphael 2026) §2 (Eq 1), §2.1.1 (Eq 2), §2.1.2 (Eq 3), §2.2.1
(Eq 4), §2.2.2 (Eqs 5–6). Supplements not read. LAML-Pro's Greek is garbled in text extraction;
its symbols are mapped to LAML's here.*

## H.8.1 One skeleton, four fillings
All four are instances of
$$P(D\mid T,\theta)=\prod_{\rm characters}\ \sum_{\rm hidden}\ \pi(x_{\rm root})\prod_{e=(u,v)}P_e(x_u\to x_v)\prod_{\rm leaves\ w}\mathcal O(d_w\mid x_w),$$
differing in the character unit, state space, kernel $P_e$, emission $\mathcal O$, branch
parameterisation and what is marginalised vs fixed.
- **SciPhy:** character = tape; states = ordered prefixes $\le N$; $P_e$ = Eqs 5–7; $\mathcal O$ =
  indicator (perfect observation, missing tapes filtered out); node heights + birth–death prior; MCMC.
- **LAML:** character = site; states $\{0,1..M,-1\}$; $P_e=\Psi$ (Eq 4); $\mathcal O=\Phi$ (Eq 6,
  one global $\phi$); branch lengths in mutation units with path-sum constraints; EM + NNI.
- **LAML-Pro:** LAML's $P_e$; $\mathcal O$ = general emission (Eq 3) incl. raw-observation densities;
  IPOPT M-step; minimum branch length.
- **ConvexML:** site; $\{0,1,2,\dots\}$; $P(t)$ (Eq 2); ancestral states FIXED by conservative
  parsimony, missing = ignorable ⇒ Eq 14 is a complete-data likelihood, convex in branch lengths.

## H.8.2 ✅ Verified identity: LAML's kernel = survival × SciPhy at $N=1$
$\mathrm{expm}(Q_{\rm LAML}\delta)=e^{-\nu\delta}\,P^{\rm SciPhy}_{N=1}(\delta)$ on the unsilenced block and
$1-e^{-\nu\delta}$ into $-1$; checked numerically to $2.7\times10^{-15}$ ($M=3$, 9 $(\delta,\nu)$
pairs). ⇒ LAML = SciPhy at $N=1$ + an independent silencing clock tied to editing ($\zeta=\nu\lambda$)
+ a global dropout emission; ConvexML = SciPhy at $N=1$ with no silencing, conditional on parsimony
ancestors. **Our engine = SciPhy at general $N$ × silencing survival (calendar-time $\zeta(t)$, §S6)
× a per-(cell, tape) emission** — it nests all three.

## H.8.3 Our kernel and emission, written out
Tape $z$, branch $e$ on $[t^0_e,t^1_e]$, hidden state $x\in\{\text{prefixes } a,\ |a|\le N\}\cup\{\mathsf S\}$:
$$P_e(a\to b)=e^{-[\Gamma(t^1_e)-\Gamma(t^0_e)]}\;P^{\rm SciPhy}_{a,b}\big(\Lambda_z(t^0_e),\Lambda_z(t^1_e);\xi(\cdot)\big),\qquad
P_e(a\to\mathsf S)=1-e^{-[\Gamma(t^1_e)-\Gamma(t^0_e)]},\qquad P_e(\mathsf S\to\mathsf S)=1,$$
with $P^{\rm SciPhy}$ the epoch forward recursion of §S4.4 (time-varying rate and composition) and
$\Gamma(t)=\Gamma_TW_\zeta(t)$ (§S6.1). Assumes silencing independent of editing state.
Emission, cell $c$ (= rung 1/2's observation model, §S5.1/§S6.1, $\pi_{cz}=\sigma(\alpha_c+\beta_z)$):
$\mathcal O(?\mid\mathsf S)=1$; $\mathcal O(?\mid a)=\pi_{cz}+(1-\pi_{cz})\mathbf 1[|a|=0]$;
$\mathcal O(v\mid a)=(1-\pi_{cz})\mathbf 1[|a|\ge1]\mathbf 1[v=a]$.
⚠ Depth-0 censoring makes missingness non-ignorable — ConvexML's MACAR assumption does not hold here.

## H.8.4 ⭐ All-missing subtrees cost $O(N)$, not $|\Omega|$ — derived; ✅ VERIFIED 2026-10-02
A missing leaf's emission depends on $a$ only through $\mathbf 1[|a|=0]$ (and $\mathsf S$). The
number of edits on a branch depends on $a$ only through $|a|$, and summing $\prod\xi$ over symbols
gives 1 (also under time-varying $\xi$). By induction, **$L_i(a)$ at a node with no observed
descendant depends on $a$ only through $(|a|,\mathsf S)$** — $N+2$ numbers. ⇒ SciPhy's Eq 8–9 state
sets extend to dropout exactly: $A_i$ = prefixes of the lcp over **observed** descendants (no
$\mathsf S$ if any descendant is observed — Dollo), and all-missing children enter through depth
classes. This settles §1c.6's "wildcard representation" nuisance. To be checked against brute-force
enumeration in the engine's validation.
✅ **Verified 2026-10-02** (scratch check, not an analysis): depth-slot pruning vs exact enumeration over
the full state space ($N=3$, $M=3$, 41 states incl. $\mathsf S$; 4-tip tree; 25 random parameter draws ×
4 observation patterns incl. an all-missing subtree, nothing observed, and divergence at slot 2;
branch-specific $\xi$, silencing, depth-0 censoring, per-tip dropout) — max relative difference
$3.2\times10^{-15}$ over 100 configurations.

## H.8.5 What each paper's choice teaches the engine
- Node times, not branch lengths in mutation units (LAML/LAML-Pro/ConvexML use $\delta=\lambda t$,
  valid only for one constant rate). SciPhy already does this.
- Tree prior instead of $\epsilon$/pseudocounts (ConvexML Thm 1: the MLE collapses homogeneous
  subtrees; LAML's unregularised dating lost to ConvexML on 106/106 intMEMOIR trees).
- Estimate $\xi$ (LAML/LAML-Pro fix $q$; in ConvexML it drops out) — it is the signalling target.
- Per-tape $r_z$ (SciPhy fits per-tape clocks; LAML/ConvexML have one rate).
- Autodiff, not EM (LAML-Pro already re-derived its M-step once).
- ~~⚑ Robustness to miscalled symbols (§1c.6 failure mode 1) without inflating state sets: a per
  (cell, tape) mixture $\mathcal O\leftarrow(1-\varepsilon)\mathcal O+\varepsilon\,u(|a|)$ with a
  depth-only "garbage" component keeps the §H.8.4 structure.~~
  ⚠⚠ **CORRECTION (2026-10-02): it does NOT keep the structure.** With the mixture every leaf's
  partial likelihood is positive for every state, so a parent's bracket is (specific part on the
  prefixes of that child's tape) + (depth-only part); the product over children expands into terms
  supported on the prefix chain of EACH observed descendant separately. The set of states needing
  their own entry becomes the **trie of all observed descendant tapes** — up to (distinct prefixes
  below the node) entries, growing with subtree diversity, not bounded by $N+2$. Error robustness is
  therefore not free: it needs the trie representation (§H.8.6 option D) or upstream cleaning.
  No recorded number depended on the claim.

## H.8.6 Decision 1 — how a node's states are represented (discussed with Justin 2026-10-02)
Options, all applied to the same per-tape pruning sum: (A) dense full space $\Omega\cup\{\mathsf S\}$ —
exact for any emission, infeasible beyond toys ($\sim10^{12}$ states at $M\approx100$, $N=6$), kept as the
validation reference; (B) SciPhy's sparse prefix lists — exact, ragged, no missing-data rule as
published; (C) **depth slots** — $N+2$ entries per (node, tape), slot $d$ = the lcp's length-$d$ prefix
(observed below) or the class of all depth-$d$ states (nothing observed below); exact (§H.8.4),
fixed-shape, vectorisable; requires perfect observation of observed tapes; (D) descendant trie —
needed for any soft emission over symbols; size grows with subtree diversity; (E) point ancestral
states (ConvexML-style lcp) — convex, fast, no ancestral uncertainty, initialiser only; (F)
independent slots (LAML/ConvexML encoding) — misspecified timing ($P(\text{slot }j\text{ filled})$ is
$P(\mathrm{Pois}(\Lambda)\ge j)$, not $1-e^{-\Lambda}$) and false sharing past a divergence; baseline only.

**✅ Decision 1 SETTLED (Justin, 2026-10-02): depth slots (C)** — SciPhy's prefix-chain structure,
extended with heritable silencing and technical dropout + depth-0 censoring in the likelihood.
Deferred, to revisit: sequencing/read error (would need the trie, D — swap in behind the same
interface if it turns out to matter); a closer walk-through of how the Dollo state moves through
pruning, once the rest of the structure is in place.
Provenance of the missingness treatment: two-layer structure (absorbing heritable state in the
editing chain + an emission layer) from LAML/LAML-Pro; modified to (i) per-tape silencing in
calendar time $\zeta(t)$ rather than per site at $\nu\lambda$; (ii) dropout $\sigma(\alpha_c+\beta_z)$ per
(cell, tape) rather than one $\phi$; (iii) **depth-0 censoring — in none of the four methods**
(Cas9 arrays read an unedited site as 0); (iv) **the lumped all-missing-subtree recursion inside
the prefix structure (§H.8.4) — new**, since LAML sums a small per-site space directly and SciPhy
filters missing tapes.

## H.8.7 Decision 2 — how time is parameterised (discussed 2026-10-02, not yet settled)
Time enters the likelihood only through each branch's interval $[t^0_e,t^1_e]$: its editing length
$\mu_{e,z}=\Lambda_z(t^1_e)-\Lambda_z(t^0_e)$, its silencing survival $s_e=e^{-[\Gamma(t^1_e)-\Gamma(t^0_e)]}$,
the composition $\xi(t)$ during it, and the tree prior on branching times. With any time-varying
rate these need ABSOLUTE times, not durations. Tips at $t=1$, origin at $t=0$ ($\Lambda_{\rm pre}=0$);
the $n-1$ internal times are the unknowns. Options: (A) mutation-unit branch lengths + path-sum
constraints (LAML/ConvexML) — constant rate only; (B) unconstrained branch lengths — non-ultrametric,
useful only as a clock diagnostic; (C) node times with order constraints; (D) ratio transform
$h_{\rm root}=\sigma(x_{\rm root})$, $h_v=\sigma(x_v)\,h_{{\rm pa}(v)}$ ($h=1-t$) — unconstrained, ultrametric by
construction; (E) ranked inter-event intervals — needs the event ranking as a discrete variable;
(F) the same transform in $\Lambda$-time rather than calendar time — matches what the recorder reads.
✅ Checked 2026-10-02 (scratch, 200 random trees, 3–11 tips): (D) never violates parent-before-child,
and $\big|\partial h/\partial x\big|=\prod_v h_{{\rm pa}(v)}\,\sigma(x_v)(1-\sigma(x_v))$ (root factor $h_{\rm pa}=1$) to
$2\times10^{-8}$ relative (finite-difference precision).
**Decision 2 — Justin agrees with the recommendation (2026-10-02):** node times stored; ratio transform
(calendar time) as optimiser/sampler coordinates; (F) deferred; (B) kept as a clock diagnostic.
- **How SciPhy does it:** BEAST 2 stores node HEIGHTS (option C) with the origin fixed at the
  experiment length (25 d HEK293T, 11 d gastruloid); constraints are respected by the MCMC
  *operators* (uniform node-height moves between the oldest child and the parent, scale, subtree
  slide, exchange, Wilson–Balding, up-down along the rate–time ridge; §2a.3–2a.4), not by a
  reparameterisation. That works for random-walk Metropolis–Hastings, which needs neither gradients
  nor unconstrained coordinates; it does not carry over to L-BFGS/HMC, hence (D) for us.
- **⭐ Proliferation-coupled editing — derived 2026-10-02, NOT verified.** With $h(t)=1-p_0(t)$ the
  probability that a lineage alive at $t$ leaves a sampled descendant, conditioning a lineage on
  $h$ (an $h$-transform) gives division events along a sampled cell's ancestry at rate
  $b\,h^2/h=b\,h$ (both daughters sampled: the observed nodes) plus $b\cdot2h(1-h)/h=2b\,p_0(t)$
  (hidden: one daughter unsampled); total $b(1+p_0(t))$. ⚠ My first rung-2 draft wrote the hidden
  rate as $b\,p_0(t)$ — a factor 2 low; that draft was replaced and the line is in no file.
  ⇒ If editing is per division, along a reconstructed branch it is a Poisson process (in a Markov
  birth–death) with intensity $\kappa\,b\,(1+p_0(t))$ per tape: a global clock whose SHAPE is fixed by
  $(b,\delta,\rho)$ — rising from $\approx b$ early to $\approx b(2-\rho)$ near harvest. So per-division
  editing under homogeneous proliferation is a constrained $\lambda_0(t)$, representable in the
  current clock module but coupling editing to the tree prior. Under state-dependent proliferation it
  becomes a per-branch multiplier (augmentation; tapes share it). To verify against
  full-genealogy simulation before any use (would also let per-division editing be simulated
  exactly on the reconstructed library).

## H.8.8 Decision 3 — how the modules plug together (discussed 2026-10-02)
Coupled (per-division) editing deferred by Justin until a coupled simulator exists; the interface
should not preclude it.
✅ **Checked 2026-10-02 (scratch):** on the $N+2$ slot chain, the generator with edit rate
$\lambda\,\xi_{\mathrm{lcp}[d+1]}$ from slot $d$ to $d+1$, total exit $\lambda$ (the "leak" to other symbols is
mass that leaves the consistent set), and silencing $\zeta$ to $\mathsf S$, exponentiates to SciPhy's
Eqs 5–7 × survival, saturation included ($N=6$, 50 draws, max $|\Delta|=3.2\times10^{-15}$). A branch on which
rate AND composition change: the time-ordered product of per-segment exponentials equals the direct
convolution over how the edits split between segments (50 draws, $4.6\times10^{-15}$). ⇒ rates on
segments are a sufficient currency between process modules and the kernel builder; closed-form
recursion and matrix exponential are two exact implementations of the same kernel.
Consequence: with $\xi$ constant on a segment, the generators at different times are scalar
multiples of one matrix (plus a scalar silencing term), so only the INTEGRATED rates $\int\lambda$,
$\int\zeta$ over the segment matter — a non-piecewise $\lambda(t)$ (e.g. per-division
$\kappa b(1+p_0(t))$) needs integrals, not discretisation; segments are forced only by changes in $\xi$.
**Decision 3 — state 2026-10-05 (Justin):** the kernel builder uses the CLOSED FORM (SciPhy Eqs 5–7 ×
silencing survival; segments chained by summing over the depth reached at each composition change,
§S4.4). The matrix-exponential formulation is set aside — not needed for the current model — and is
to be revisited only if an extension has no closed form. Modules still hand over integrated rates
per segment ($\mu_k$, $G_k$, $\xi^{(k)}$). Remaining decision-3 questions (guardrail, shared parameter
classes, *trans* by augmentation) still open.
**✅ Decision 3 SETTLED (Justin, 2026-10-05):** rate-segment modules with the guardrail (forward edits +
silencing only); closed-form kernel builder, matrix exponential kept only as an automatic background
check; parameter classes shared with the simulator (moved to `src/` as a separate bit-identical
change); *trans* limb later, by augmentation.

## H.8.9 Decision 4 — where lineage-varying latents go (discussed 2026-10-05)
Core fact: with a lineage latent $\sigma$ shared by all $k$ tapes of a lineage, $L=\sum_\sigma P(\sigma)\prod_zL_z(\sigma)
\ne\prod_z\sum_\sigma P(\sigma)L_z(\sigma)$ — tapes are independent GIVEN the latent history, not after
averaging over it. Exact joint pruning needs the joint slot state of all tapes, $(N+2)^k$ per node.
Options: (A) exact joint marginalisation (toy-only); (B) augmentation — sample/optimise the latent
path, engine exact given it; (C) continuous relaxation — per-branch multipliers/shares as parameters
with a tree-structured prior (uncorrelated, autocorrelated/OU, or sparse local shifts); (D) variational
over discrete latents; (E) two-stage plug-in (fit tree, then latent on fixed tree). ⚠ Identifiability:
a per-branch RATE multiplier trades against branch duration (local rate–time confound, needs a
shrinkage prior); a per-branch COMPOSITION latent does not (§S4.8: ENGRAM moves $\xi$ not $\lambda$).
⚠ A signal symbol written independently by every "on" lineage raises homoplasy (§S4.9.4), so the
latent and the topology are entangled — fixing the topology before inferring the latent can build
the latent's convergence into false clades.
**✅ Decision 4 SETTLED (Justin, 2026-10-05):** hook only for now (per-branch rate multipliers and
composition inputs, fixed at "nothing varies"; a latent-prior slot in the objective); when lineage
features exist in the simulator: (C) per-branch dials with a tree prior first (sparse-jump prior for
signal latents, per Fig S4), (B) augmentation as the small-tree reference for discrete questions,
(E) to explore/initialise, (A) for validation; composition latents before rate latents (better
identified); the topology must not simply be fixed first when a signal latent is in play.
**✅ Decision 5 SETTLED (Justin, 2026-10-05):** JAX backend (with a NumPy reference twin; SciPhy's Java
likelihood as an external base-model check). Install JAX **with GPU support in a separate
environment — on Justin's go only, after the engine is scoped** (not yet done).
**✅ Decision 6 SETTLED (Justin, 2026-10-05):** the likelihood is computed for ONE clone (tree) at a
time — no summing across clones for now. All tapes are used; the engine returns the per-tape
log-likelihood array (nats; the clone's total is its sum) so tape subsets can be re-weighted for
support (bootstrap / jackknife / weighted likelihood bootstrap). Posterior mode on request (node
depth/prefix posteriors, per-branch edit assignment, per-missing-entry attribution); gradients via
JAX; sampled histories later.
**✅ Decision 7 SETTLED (Justin, 2026-10-05):** one clone at a time, starting with large simulated
trees and Park's larger clones; small-clone strategy (pooling / priors / the large-clone bridge)
decided later from evidence. Tapes blank at the clone founder ($\Lambda_{\rm pre}=0$). An
identifiability-by-clone-size study is wanted. Default free/fixed table accepted; every block
switchable. ⇒ Next: the engine proposal, part 1 = the math (`analyses/2026-10_likelihood-engine/`).
**2026-10-06 (Justin):** posterior mode DEFERRED to a later engine version (spec kept in
`analyses/2026-10_likelihood-engine/CLAUDE.md` §10). ✅ Checked: with the same composition in every
segment, chained segment kernels equal one segment with summed $\mu$ and $G$ (saturation included;
$2.2\times10^{-16}$) — in the first build every branch is one segment. Segment boundaries are fixed knots,
not inferred; kernels are differentiable in node times.

---

# §H.9 Park, Chang et al. 2026 — methods close read (2026-10-09/11)

*A front-to-back re-read of `refs/metastasis_lineage_recording.pdf` (bioRxiv 2026.08.10.744013,
posted 2026-08-11), done because reviewers have asked for more support for the reconstruction
algorithm. Covers Abstract, Introduction, Results §§1–5, Figures 1–3, Supplementary Figures 1–4 and
Supplementary Note 1, and the Methods sections "Plasmid design", "Cell line and lineage recorder
engineering", "Single-cell library preparation", "Single-cell sequencing data pre-processing",
"Clonal growth rate analysis", "Lineage-tree reconstruction", "Recorder-clock calibration and
metastasis dating". **No compute was run.** The standing method comparison against SciPhy and the
mouse embryo paper is the earlier section "Comparison: three tree-building approaches on DNA
Typewriter data"; this section is the detail behind it.*

## H.9.0 What the paper claims, and which claims need the tree

The headline chain is: metastatic potential is a pre-existing, heritable cell state, because (i) a
pre-transplant glycolytic state and a 349-gene lineage-heritable set each shift a clone's odds of
colonising the lung, while (ii) hypoxia — the program most strongly associated with phylogenetic
fitness *inside* the metastases — does not predict colonisation when scored beforehand.

⚑ **Separating what the recorder is load-bearing for.** Claims (i) and the per-gene scan (ENO1, the
16 genes) use **ClonalBC + scRNA only** — a static barcode and a prospective design, no tree. The
TAPE tree is load-bearing for exactly four things: **(a)** single-founder + dating of the liver
metastases; **(b)** phylogenetic fitness via the local branching index; **(c)** the *definition* of
"heritable" — the 349-gene set is lineage autocorrelation (Hotspot + PATH) on Cassiopeia trees of the
8 in vitro colonies; **(d)** the Metient migration reconstruction in Mouse 1. (c) is the one that
feeds the headline, and it rests on the **Subclone** colonies — the arm where our own ladder measured
the strongest lineage-structured dropout (+8.31 nats/cell, $Q$=15.9%) and where essentially all of
the homoplasy lives (median level-0 clade 933 cells, 40.8% of nodes with ≥1 recurrence).

⚠ Two textual slips worth knowing when quoting the paper: the Abstract says the 16 genes are
"predictive of **colonization**" where the scan and Fig 6f use **establishment** (the paper defines
the two as distinct and non-interchangeable); and the closing Introduction paragraph is **duplicated**
near-verbatim across pp. 2–3.

## H.9.1 The pipeline as a data-generating chain

The object our likelihood is the inverse of. Lossy steps marked ★.

```
cell -> RNA (Pol II, EF1a-mRFP-TAPE transcript)      LOSSY: scales with transcriptional output
     -> 10x GEM capture + RT                          LOSSY
     -> cDNA split 3 ways by amplicon size            (GEX / TAPE+TargetBC / ClonalBC)
     -> TAPE library, AVITI24, R2 260 bp, ~15k reads/cell
     -> CellRanger; reads need fx tag + corrected CB + UB
     -> parse: TargetBC after CATGCCCAAA; array trimmed at TGATGGTGACTACATCTA;
        monomers located allowing <=2 mismatches; inter-monomer sequence = the insertion
     -> count distinct UMIs per (CB, TargetBC, pattern, monomer count)
     -> ★ keep only records with >= 2 distinct UMIs
     -> ★ per (CB, TargetBC) keep the pattern with the HIGHEST UMI support   (winner-take-all)
     -> ★ restrict to a curated set of 166 TargetBCs
     -> ★ keep cells with >=100 (Initial/Subclone) or >=20 (mice) TargetBCs
     -> pivot to cell x (TargetBC, site); unobserved OR unedited -> "None"
```

⚑ The last line is the whole of §S5/§S6 in one sentence of their Methods: **"None" is the union of
three distinct events** — never captured, captured but blank (depth-0 censoring), heritably silenced —
written as one token. Our emission layer (§H.8.3) exists to undo exactly this.

⚠ **The ≥2 UMI rule is the mechanism behind $\alpha_c$.** A cell with low transcriptional output has
fewer UMIs per tape, so more of its tapes fall below the threshold. Rung 1 writes this as
$\pi_{cz}=\sigma(\alpha_c+\beta_z)$ with $\alpha_c$ iid; the true form is a Poisson tail on a count,
and $\alpha_c$ is a **cell-state variable, not noise** (§H.9.8).
⚠ **Winner-take-all over patterns** propagates no ambiguity. This is where LAML-Pro's general
emission $\Gamma(x\mid z)$ would go — but **not for free**: the 2026-10-02 correction in §H.8.5 showed
a soft emission over symbols breaks the depth-slot representation and needs the descendant trie
(§H.8.6 option D).

⚠ **"166 tapes" is a recoverability-thresholded set** ("TargetBCs detected above a coverage threshold
in the engineered clone screen"), and Supp Fig 1a estimates copy number from *unique TargetBCs
recovered*. So 166 is a **lower bound on integrations**, and $\beta_z$ as we fit it is estimated on a
sample **left-truncated in badness** — the worst integrations are structurally absent. Bears on the
closed-locus latent $(\phi, r_{\rm cl})$: "15% of tapes with recovery below 0.3" is 15% of survivors.

⚠ **No copy-number step exists** (the mouse DTT pipeline has `tape/copynumber.py`; Park's does not).
A piggyBac tandem duplication gives two independently-editing tapes under one TargetBC; winner-take-all
then picks one per cell, so that tape's apparent state **can go backwards from parent to child** —
a violation of irreversibility, not a perturbation of it. ⚑ Candidate fingerprint, and it may match
something already on record: Mouse3's conflict is **diffuse** (91.3% of 55,875 characters conflict
under missing-as-absent; top 1% of characters carry only 4.3% of edges) — the opposite of homoplasy's
concentrated signature. A few multi-copy tapes would look exactly like that. **Cheap untried probe:
does conflict concentrate by TAPE rather than by character?** `conflict_degrees_{as_absent,excluded}_Mouse3.npz`
is on disk.

## H.9.2 The bottleneck, and what it is for

Day −11 ClonalBC lentivirus at MOI 0.3 + 10 d puromycin; **day 0** Cre (recording starts); **day 3**
sort top 30% mRFP+/mClover3+ and bottleneck to ~8,000; expand ~20× to ~160,000; day 10 transplant;
day 45 harvest.

The stated purpose is **not** barcode uniqueness: *"expanding it ~20-fold to ~160,000 so that multiple
siblings of each clone were represented."* The design needs a clone's **state measured before** and
its **fate observed after**, and scRNA-seq destroys the cell it measures — so siblings are mandatory.
Bottleneck trades clone *diversity* for clone *depth*; without it, ~160,000 cells over ~10^5 barcodes
is ~1.6 cells/clone and the four-way split leaves no overlap.

Collision suppression is a **consequence, not the purpose**: with $n$ founders from $D$ effective
barcodes, expected colliding pairs $\approx\binom n2/D$ — at $D\approx10^6$, ~32 pairs at $n$=8,000
against ~5,000 at $n$=10^5. They do not rely on it; the cross-clone collision screen catches the rest.

⚑ **Each mouse receives ~1 cell per clone.** 5,000–10,000 cells drawn from ~160,000 over ~8,000
clones; each clone's 20 cells each have a 6.25% draw probability, so
$P(\text{clone absent from a mouse})=(1-0.0625)^{20}\approx 27\%$ **by chance alone**. This is why
every Fig 6d model conditions on $\log$(pool abundance): "recovered in Mouse 1's lung" is
(drawn into the injection) × (survived and expanded) × (recovered in sequencing), and only the middle
term is biology.

## H.9.3 Sequential (prefix) parsimony

Each tape is **one ordered character**, not six sites — same choice as SciPhy (§1a.7), opposite to
LAML/ConvexML/Cassiopeia on Cas9 arrays. For internal node $v$, tape $z$:
$\mathrm{lcp}_{vz}$ = longest common prefix of the **non-missing** descendants; the branch into $w$
contributes $\ell_{wz}=|\mathrm{lcp}_{wz}|-|\mathrm{lcp}_{{\rm pa}(w)z}|\ge0$; the score is
$\mathrm{SP}(T)=\sum_w\sum_z\ell_{wz}$ = **the total number of edits the tree must posit**. Sharing a
prefix lets the tree pay for it once. It is Camin–Sokal generalised from binary to ordered strings.
⚑ This is literally SciPhy's $u_i=\mathrm{lcp}$ (§1c.2), taken as a **point estimate** rather than
integrated over $A_i$ — the parsimony/likelihood distinction, now confirmed in two independent papers.

⚠⚠ **The missing-data rule is what causes the next problem.** A cell whose tape $z$ is missing
contributes nothing to $\mathrm{lcp}_{vz}$ at any ancestor ⇒ **a heavily dropped-out cell constrains
the topology weakly and can be moved almost anywhere at almost no parsimony cost.** Felsenstein
pruning differs *in kind*: it marginalises the missing tape rather than dropping it.

Search: a sequential-aware distance (mean per-tape prefix divergence over co-observed tapes) → NJ,
rooted on an **all-unedited outgroup** (the founder) → NNI hill climbing under the sequential
criterion with the rooting fixed, capped at 500 rounds.
⚠ **The validated distance is not the used distance.** The §3 subclone concordance test uses
$d=1-\mathrm{shared}/\sqrt{L_iL_j}$ with UPGMA; the trees use prefix divergence + NJ + NNI (+ Fitch).

Cross-clone collision screen, applied once upstream and inherited by every downstream analysis: a cell
is pruned when its sequential match to its own clone's consensus falls **below 0.50** while another
clone of the same mouse leads it by **≥0.20**, on **≥5 co-observed tapes**. ⚠ Three asserted,
uncalibrated thresholds.

## H.9.4 The transition-constrained search, the frontier, and the logical status of "single founder"

**The problem**: sequential parsimony is blind to sampling organ, so (by H.9.3's missing-data rule)
dropout-heavy cells drift across the lung–liver boundary at no edit cost and the topology implies
spurious tissue crossings. **The bias direction is to over-state the number of migrations.**

**Objective**: $S(T)=\mathrm{SP}(T)+\lambda\cdot\mathrm{Fitch}(\text{organ label})$, with $\lambda$ in
**insertions per crossing** on the ladder {0,1,2,5,10,25,50,100,200,400,800,1600,3200}. Fitch's
bottom-up set algorithm returns the minimum number of organ changes a topology implies; with a
lung-rooted tree and no reseeding, that is the number of distinct liver clades = the number of
inferred seeding events, call it $k$. Move set: NNI evaluated in place and undone (no tree copied) +
a **guided SPR** that prunes an organ-pure block under an impure parent and regrafts it beside the
largest same-organ clade. Three passes: $\lambda=0$ uncapped under the identical move set (so the
comparison is not confounded by search power); the $\lambda$ ladder by continuation; then **peeling**
one crossing at a time under a hard cap, taking the move that lowers $k$ for the smallest parsimony
increase.

**The frontier.** $P(\le k)$ = lowest parsimony reachable among topologies with at most $k$ crossings;
**monotone non-increasing by construction**, so $\delta_k=P(\le k)-P(\le k+1)\ge0$ is unambiguously
*the parsimony the extra crossing buys*, in insertions. Support: a **tape bootstrap** of $\delta$,
2,000 resamples, Kishino–Hasegawa framework. The reported topology is the one at $k=k_{\min}$.

⚠⚠ **What "single founder" means.** The search **penalises the quantity it reports**. That is not a
flaw provided the claim is stated at the strength the frontier supports:
*going from one crossing to two buys only $\delta$ insertions, and $\delta$ is not distinguishable
from zero under a tape bootstrap, so the edit data do not require more than one migration.*
That is **non-rejection, not demonstration**. The Results' "highly likely to be a single lung-to-liver
migration" is a reasonable gloss but is stronger than the test.
⚠ KH is valid for topologies chosen **independently of the data**; both trees here come from the same
search on the same data — the classic mis-application that SH/AU tests exist to fix. Anti-conservative.
⭐ **This is directly testable in simulation and nobody has done it**: generate a two-migration
metastasis, run the frontier, measure how often it collapses to $k_{\min}=1$. That false-negative rate
is the single most useful number a reviewer could be handed about this method.

## H.9.5 ⭐⭐ The recorder clock, and where its resolution is spent

**Model.** $E(t)=A(1-e^{-t/\tau})$, with $E$ = cumulative edit depth in **edits per recovered tape**,
$t$ = days since Cre. Equivalently $dE/dt=(A-E)/\tau$: **the accumulation rate is proportional to the
room left** — the deterministic mean-field version of our saturating editing model. $\tau$ is the time
to reach $1-e^{-1}=63.2\%$ of the ceiling.
**Fit** (Supp Fig 4d, 2,000 residual bootstraps, $\tau$ refitted holding the bulk series fixed):
$A=4.9553$ (95% CI 4.8799–5.0443) edits/tape, $\tau=10.7089$ (10.3167–11.0886) days. $R^2=0.99$ on
held-out day-45 cells.

**Inversion.** $X=E^{-1}(d)=-\tau\ln(1-d/A)$. The bracket $1-d/A$ is **the fraction of capacity still
unused**, so the clock counts time in $e$-foldings of remaining capacity, each costing $\tau$=10.7 d.

⭐⭐ **The resolution budget — the number that explains every fragility in the section.**
*Reading rule: a window carrying a larger share of the depth is better resolved; a window carrying
less depth than time is under-resolved.* (Arithmetic on their own two fitted constants.)

| window | edits/tape written | share of the RECORD | share of the TIME |
|---|---|---|---|
| day 0–3 (before the clonal bottleneck) | 1.21 | **24.8%** | 6.7% |
| day 3–10 (in vitro, within clone) | 1.80 | **36.8%** | 15.6% |
| day 10–21 (early in vivo) | 1.25 | 25.6% | 24.4% |
| day 21–34 | 0.49 | 10.0% | 28.9% |
| **day 34–45** | **0.13** | **2.7%** | **24.4%** |

⇒ **62% of the record is spent before the cells enter a mouse; the last quarter of the experiment is
recorded in 2.7% of it.** The whole 35-day in vivo experiment gets 1.87 edits/tape.

**Date sensitivity.** $dX/dd=\tau/(A-d)$, i.e. days moved per unit error in the founder's depth:

| at | $d$ (edits/tape) | $dX/dd$ (days per edit·tape⁻¹) | 0.1 edits/tape of error moves the date by |
|---|---|---|---|
| day 21 | 4.26 | 15.4 | **1.5 d** |
| day 34 | 4.75 | 51.7 | **5.2 d** |
| day 45 | 4.88 | 144 | 14 d |

⚑ Scale for the error itself (illustrative, not their number): a consensus mean over 166 tapes with
per-tape spread ~1 slot has se $\approx1/\sqrt{166}=0.08$ edits/tape ⇒ **~4 days at day 34**, before
the consensus-threshold and topology contributions. Consistent with the two late clones being
"robustly late" but not resolvable to a day.
⚑ The dated events sit **inside** the calibrated range (day 10 to day 45), so the dating is
interpolation, not extrapolation. The fragility is the flatness of the curve near $A$, not the fit.

⚠⚠ **$A=4.9553$, not $N=6$.** A single-rate saturating curve *cannot* asymptote below the number of
slots; ~1.04 sites per tape (17% of nominal capacity) is never reached. Candidates: array contraction;
**per-tape rate heterogeneity with a slow or dead class** (averaging $\mathbb E[\min(\mathrm{Pois}(r_z\Lambda),6)]$
over an $r_z$ spread including near-zero rates gives a pooled mean asymptoting below 6); silenced tapes
still in the denominator. ⇒ **$A$ and $\tau$ are effective, not physical** — $A$ is not "the number of
sites" and $\tau$ is not one over the rate. ⭐ This is a direct argument for our parameterisation:
$\lambda_z(t)=r_z\Lambda_T\lambda_0(t)$ puts the heterogeneity in $r_z$ where it is identifiable and
leaves the ceiling at the true $N=6$. It is also the same heterogeneity behind the measured
recovery–depth coupling ($\rho$ = −0.33 to −0.63).

⚠ **Three free parameters, not two**, and the level rests on two points. The bulk-amplicon series
(day 17–45) is rescaled onto the single-cell scale by a multiplicative factor **fit jointly** with
$A,\tau$ — so bulk contributes the *shape* and not the *level*, and the absolute depth scale is pinned
by the **two single-cell anchors (Pre-TX day 10, Subclone day 24)**, with day-45 held out for validation.

✅ **Consistency check with our own measurement.** Their $E(10)=3.01$ edits/tape at transplant against
our zero-truncated per-tape fit on the Initial arm, $\hat\Lambda\approx2.87$ — agreeing to 5%, with the
residual in the right direction (theirs is per *recovered* tape, conditioning on recovery, which is
depth-biased upward; ours corrects for censoring).

⭐ **2026-10-23 — MEASURED per tape on our data (engine CLAUDE.md §13): the front-loading is a real rate decline.** With slot
saturation removed tape by tape (capped, zero-truncated Poisson fits at day 10 / 24 / 45), the editing rate in days 10–24 in vitro
is **0.45 [0.38, 0.51]** of the day 0–10 rate and in vivo days 10–45 **0.25 [0.24, 0.26]** (three mice 0.24–0.28). Not array
contraction. ⚠ The per-cell depth is **under-dispersed** relative to Poisson (index 0.44–0.91) — unverified, see §13.

## H.9.6 ⚠⚠ $\Lambda_{\rm pre}$ is NOT zero — the open simulator decision, answered from the paper

The editing layer was approved with $\Lambda_{\rm pre}=0$ and the decision table recorded it as
*"genuinely open: whether Park's tapes were already editing before the clone founder. Not in the
notes, not checked against the paper."* The paper settles the arithmetic.

ClonalBC identity is fixed at day −11; recording starts at day 0; the **clonal bottleneck is at day 3**.
A clone whose sampled descendants trace to a single day-3 survivor has its MRCA at day 3, and every
edit written in days 0–3 is a **constant prefix shared by the whole clone** — slots consumed, zero
within-clone information:

$$E(3)=4.9553\,(1-e^{-3/10.7089})=\mathbf{1.21\ \text{edits per tape}}\quad\text{against } E(45)=4.88$$

⇒ **~25% of realised recording depth is burned as an uninformative within-clone prefix**, on top of
the 62% spent before transplant.

⚠ Two caveats, both material:
1. **The clock has no anchor before day 10** (earliest single-cell anchor; bulk starts day 17), so
   $E(3)$ is extrapolation of the functional form. A Cre/PE expression lag pushes it down; an early
   burst while all site-1s are empty pushes it up.
2. **"~8,000 cells" (Methods) vs "~8,000 clones" (Fig 1a legend) are different statements.** If a clone
   contributed several day-3 survivors whose common ancestor predates day 0, they share *no* edits and
   $\Lambda_{\rm pre}=0$ for that clone, with days 0–3 fully informative. $\Lambda_{\rm pre}$ is
   therefore a per-clone quantity between 0 and 1.21, set by how many day-3 founders each clone had.

⇒ For Park adjudication, $\Lambda_{\rm pre}$ should be a **parameter with a prior supported on
[0, 1.21]**, not a fixed 0. Irrelevant to the design sweep, where the start of recording defines the
experiment.

## H.9.7 Dating: the consensus-depth estimator, and its two opposing biases

**Procedure.** The metastatic founder is the MRCA of the liver cells. Its depth is the **liver-only
consensus** — per tape, the leading run agreed by at least a threshold fraction of liver cells, with
the **threshold swept 0.6–0.8** for uncertainty — measured per recovered tape to match the clock
scale, then $X=E^{-1}(d)$. The threshold softens a strict lcp, which a single dropout-heavy or
homoplastic cell would truncate to nothing.
**Uncertainty included**: tape bootstrap; consensus threshold; and in Fig 3e's horizontal bars the
clock-parameter $(A,\tau)$ bootstrap. **Not included**: topology uncertainty; clock functional form.

⚠⚠ **Two reconstruction biases of opposite sign, neither measured.**
- **Consensus truncation ⇒ shallower ⇒ date too EARLY.** Any dropout, read error or post-founder
  divergence breaks agreement and shortens the consensus prefix. (Homoplasy could extend it, but
  needs agreement among 60–80% of cells — implausible at $q=0.017$ and these clade sizes.)
- **Sample MRCA is later than the founder ⇒ deeper ⇒ date too LATE.** Set by coalescent depth, hence
  by $\rho$ — which §S3 found **dominates $\theta$ by 3–5×** and which is unknown for the mice.

They do not obviously cancel. ⇒ **A simulator target**: both are directly measurable against a known
founding time.

## H.9.8 The distance-ratio estimator, derived

Under the clock, two cells coalescing at day $t$ have expected parsimony distance $2[E(T)-E(t)]$,
$T=45$. For a single-founder metastasis, two **liver** cells coalesce at the dissemination day $X$;
a **liver** and a **primary-lung** cell coalesce at the clone founder $T_f$. Hence

$$R=\frac{\mathrm{median}\,d_{LL}}{\mathrm{median}\,d_{LP}}=\frac{E(T)-E(X)}{E(T)-E(T_f)}
\;\Longrightarrow\; E(X)=E(T)-R\bigl[E(T)-E(T_f)\bigr],\quad X=E^{-1}(E(X)).$$

In words, $R$ = (edits written after dissemination) / (edits written after the clone founded).
**$R\to1$ = early, $R\to0$ = late.** Observed: **0.57, 0.44, 0.13** (GCATTAGCGA-M3 earliest,
GCATTAGCGA-M2, TTTGGAAACC-M3 latest) — note this **resolves the two clones the consensus route can
only call "near day 34"**. CI: a **cell** bootstrap, 2,000 resamples, collision cells excluded.

**What cancels**: the factor of 2; dropout and homoplasy (both medians inflated similarly); any day-0
anchoring error, since $X$ is referenced to $T_f$ not to a day-0 root.
⚠ **What does not**: the final inversion uses the clock, and $E(T_f)$ is itself a reconstructed
ancestral depth. The Methods are precise — *"an independent check that shares the clock but not the
estimator."* ⇒ **the ORDERING is clock-free and reconstruction-free; the DATE is neither.**
⭐ The real contrast with the consensus route: **distance-ratio never reconstructs the metastatic
founder's genotype — it only uses distances between cells that were actually sequenced.**

**Agreement, stated at the paper's own strength**: to within half a day for the well-resolved early
clone, and only *"on a late dissemination"* — i.e. qualitatively — for the two near-saturation clones.
Exactly what the $dX/dd=51.7$ sensitivity predicts.

## H.9.9 The two supporting analyses

1. **Per-tissue lineage growth** (Supp Fig 4f–i): peak lineage expansion at lung mean day 34.1
   (31–36) vs liver mean 41.1 (40–42), **no overlap**; max instantaneous expansion lung 0.21/day vs
   liver 0.40/day. Both invariant to a constant sampling fraction, which matters given liver 39% vs
   lung 86–95% non-recovery. ⚠⚠ **The depth axis here is anchored LINEARLY from day 10 to day 45, not
   through the saturating clock** — they say so, and say the claim is **ordinal** only.
2. **Pre-TX cells graft basal** to the lung–liver divergence in all three clones — a known-age
   outgroup placed blind, supporting post-transplant seeding. ⚠ Power is limited: pre-TX cells have
   lower depth ($E(10)=3.01$ vs 4.88), hence shorter prefixes, and a prefix criterion structurally
   favours shallower cells sitting basally.

## H.9.10 Supplementary Note 1 — the low-recovery population, and what it says about $\alpha_c$

12 tumour samples; each cell labelled recovered/non-recovered by whether its CB appears in that
sample's clonal-barcode table. **77% of transcriptomically defined tumour cells yield no barcode**,
ranging 39% (Mouse 2 liver) to 86–95% (lung). Recovered cells carry a median **27,854 UMIs against
2,578** (10.8×). Tissue-adjusted logistic model: **recovery odds rise 8.6× per SD of log total counts**
(95% CI 8.3–9.0); dormancy lowers recovery once output is adjusted (OR 0.65); cell-cycle score flat
(OR 1.02). The low-recovery population shows a coordinate shutdown (cell-cycle module NES −3.0, MYC
−3.0, E2F −2.2, G2M −1.5, DNA repair −1.6, OXPHOS −1.7); the claim rests on the *falling* axis because
the dissociation control also rises, and of two quiescence references only the empirical one is
enriched (NES 1.64) while the mechanistic G0 pathway is not (NES −0.87, adj $P$=0.72).

⚠ **Consequence for rung 1.** $\alpha_c$ is drawn iid and independent of the tree. But recovery is a
readout of transcriptional output, and output is a coherent cell state. If that state is itself partly
heritable, **$\alpha_c$ is lineage-correlated** — a third route to heritable observed missingness
beside depth-0 censoring (§S5.3) and silencing (§S6). Not in the rung ladder; no recorded number is
known to depend on it; it sits exactly where the negative control is pointed.
⚠ The Results sentence "*rather than technical failures in barcode capture*" inverts the emphasis of
Supp Note 1's own "*recovery is itself largely a readout of that output*" — it is a technical failure
with a biological cause, and both halves matter.

## H.9.11 ⚠ Candidate confound: capture sits INSIDE the distance that builds the tree

⭐⭐ **2026-12-07: this section is now the centre of the project's direction.** Justin opened
`analyses/2026-12_heritability/` (root `CLAUDE.md` thread **0-HERIT**) around it; its CLAUDE.md is the complete
handoff, and the "well-posed test" at the end of this section is rung 1 of its ladder, quoted verbatim.
⭐ Since this was written we have measured that the confound's premise fails: the normalisation is defensible only
under *random* dropout, and `77_ladder.py` finds lineage-structured dropout in **5/5 arms, strongest in Subclone**
(+8.31 nats/cell, $Q$ = 15.9%) — **the very arm the 349-gene set is defined on**. ⚠ The net sign is still unknown:
PATH's own incomplete-sampling bias runs the other way (§H.3).

Stated as a hypothesis; **untested**, and the natural first use of the simulator libraries.

The subclone validation distance is $d(i,j)=1-\mathrm{shared}(i,j)/\sqrt{L_iL_j}$, where $L_i$ is cell
$i$'s **total observed edit count** — a property of how well that cell was captured, not of its
history. By Supp Note 1 capture is a readout of transcriptional output. So capture rate enters the
distance; the tree partly orders cells by output; and "heritable" (= varies smoothly along that tree)
can then be satisfied by any gene correlated with output. Under random dropout the geometric-mean
normalisation attenuates similarity by $\sqrt{f_if_j}$ (with $f$ the capture fraction), which pushes
poorly-captured cells *apart*; under **lineage-structured** dropout — which we have measured in 5/5
arms — the direction is not obvious and must be simulated.

**What the paper does against it**: module scores residualised on mito fraction and log total counts;
mitochondrial/ribosomal signal removed before the Hotspot run; two autocorrelation statistics agreeing
at $\rho$=0.86 (⚠ but both consume the *same* tree); and — the strong defence — the heritable set then
predicts **out of sample**, in three independent mice. Plus **OXPHOS is null across every outcome**
despite its genes being highly expressed, which excludes "any abundant module predicts recovery".
**Where the path is not severed**: *colonization is defined as recovery*, and recovery scales with
transcriptional output, so a high-output clone is better represented pre-transplant, scores higher on
any output-correlated signature, and is more likely to be detected in a mouse. $\log$ pool abundance
absorbs part of this; UCell's within-cell ranking absorbs a uniform depth effect but not a
compositional one.
**Direction if real**: inflation — 349 would be an upper bound on genuinely heritable genes. It would
not obviously touch glycolysis. **Magnitude**: unknown, not estimable from anything on disk.
**The well-posed test**: simulate colonies with heritability set to **zero** and dropout at a known
level, push them through Cassiopeia-greedy + Hotspot/PATH, and read off how much heritability the
pipeline manufactures from missingness alone. Needs a proposal.

## H.9.12 ATGATCATAT-M2 — the undateable fourth clone

Mouse 2's **largest** clone (3,387 cells = **62.9%** of that arm's 5,388 barcoded cells) was recovered
**only in the liver** and is excluded from dating.

**Why excluded** — and it is not power. The consensus-depth estimator is liver-only, so a depth *could*
be computed. What the lung is needed for is: (i) the distance ratio ($R$ needs liver×lung pairs);
(ii) locating $T_f$; (iii) the organ penalty, which is vacuous when every cell is one organ; and most
fundamentally (iv) **showing it is a metastasis at all** — with no lung cells, the liver MRCA is just
the clone's MRCA, which sits near transplantation for any clone seeded as ~1 cell. The paper's wording
("could not be dated **against a primary**") is exactly right.
⚑ Ironically this is the clone where an MRCA would be **best** estimated: at $n$=3,387 the sample MRCA
is almost surely the lesion's MRCA, whereas at 153–229 tips the coalescent may not reach back.

**How strong is "absent from the lung"?** At most ~2,001 barcoded Mouse 2 cells belong to all other
clones across LV + LL1 + LL2. By the rule of three, zero observations among $n_{\rm lung}$ recovered
lung cells gives $f<3/n_{\rm lung}$: **$f<0.6\%$ at 500 cells, $<0.3\%$ at 1,000**. A clone that is 63%
of the animal is under ~0.5% of its lung.

**Does size favour immediate post-transplant seeding?** Within Mouse 2 and within the same liver
capture (so recovery largely cancels), against GCATTAGCGA-M2 (153 tumour cells, seeded ~day 34), with
the liver share taken as ~100 and equal net growth rate $r$: $\Delta t=\ln(3387/100)/r=3.53/r$ ⇒
11.8 d at $r$=0.3, 8.8 d at 0.4, 7.1 d at 0.5 ⇒ **seeding ~day 22–27, not day 11**. ⚠ Illustrative:
assumes equal growth and guesses the lung/liver split.

**Four candidate explanations**, not mutually exclusive, distinguished by **one measurable number —
the liver-only consensus depth of its MRCA**:

| explanation | predicted liver MRCA depth |
|---|---|
| lung population regressed after seeding the liver | ~4.3–4.5 (day 22–27) |
| **anatomical under-sampling** — Mouse 2's survey is **LV, LL1, LL2 only** (no LLL, R, LN, TH, IP) | ~4.3–4.5 (day 22–27) |
| direct seeding at/near injection (the paper raises this caveat for Mouse 1) | $\approx E(10)=3.01$ |
| present in the lung below detection | any |

⚠ A shallow depth is strong evidence of early founding; a deep depth could also come from a bottleneck
or sweep inside the lesion.
⭐ **A third anchor the paper did not use**: Pre-TX cells carrying this barcode are sampled at **day 10**,
so $d(\text{PreTX},\text{liver})=[E(10)-E(t)]+[E(45)-E(t)]$ — asymmetric, which breaks the symmetry the
standard ratio relies on and would give $T_f$ **without any lung cells**. A small generalisation of
their own estimator to mixed sampling times; it would make this clone dateable.

## H.9.13 Flags carried forward

1. ⚠ KH applied to two topologies both selected from the same data (SH/AU territory) — anti-conservative.
2. ⚠ Collision-screen thresholds 0.50 / 0.20 / 5 tapes are asserted, not calibrated.
3. ⚠ Dating uncertainty excludes **topology**, yet the Results name tree reconstruction as a
   sensitivity source.
4. ⚠ The clock's absolute level rests on **two** single-cell anchors; bulk contributes shape only.
5. ⚠ The validated distance (subclone concordance) is not the distance used for the trees; and the
   concordance test cuts to a **known** 8 clades, is blind to within-colony topology, and its labels
   are partly wrong (our ground-truth rerun: ClonalBC over-splits, 11 groups → 8 colonies).
6. ⚠ $\lambda$ is fitted on **264 of ~3,208 clones** (detected at all five bulk timepoints), so the
   proliferation comparison lives inside a survivor-selected set. Fig 2e's in-vitro drift is a good
   positive control; in vitro frequencies are bulk gDNA while in vivo ones are expression-weighted
   scRNA.
7. ⚠ Clonal sharing (Fig 2c) requires recovery in **both** organs, and non-recovery varies 39–95% by
   site ⇒ shared-clone counts are undercounts biased **differently per organ**.
8. ⚠ ClonalBC multiplicity: MOI 0.3 gives $P(\ge2\mid\ge1)=14.3\%$, and 10 days of puromycin
   positively selects multi-integrants. Our ground truth saw 11 groups → 8 colonies. Consequences:
   clone sizes biased down; pool abundance diluted; **pseudo-clones are not independent observations**
   in the Fig 6 logistic models and the reshuffling null does not reproduce the pairing ⇒
   anti-conservative, effective $n<1{,}229$. ⭐ **Fix exists and is validated**: merge ClonalBCs whose
   tape consensus matches (off-diagonal median 0.048 vs 2.18–2.54 for the split pairs). Never applied
   to the mouse or Pre-TX arms.
9. ⚑ Every uncertainty device in §5 — the $\lambda$-frontier, the KH test, the tape bootstrap, the
   consensus-threshold sweep, the distance-ratio cross-check — is a bespoke substitute for a
   posterior. The frontier in particular is a hand-built profile likelihood over $k$.
