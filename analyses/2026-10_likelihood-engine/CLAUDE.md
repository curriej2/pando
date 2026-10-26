# Analysis: the likelihood engine — exact per-clone likelihood for DNA Typewriter trees

**Question.** Build an exact, differentiable likelihood for one clone's tree under the simulator's
model (editing + heritable silencing + technical dropout + depth-0 censoring), as the core of our own
tree-reconstruction tool, extensible to time-, lineage- and signal-varying editing.

**State (2026-10-05): design settled (decisions 1–7, `notes/sciphy_notes.md` §H.8); proposal parts 1–2 APPROVED 2026-10-06; engine BUILT (`src/01`–`04`), env `envs/pando-jax`
(conda-forge, jax 0.11.2 + CUDA 12). Validation FAILED BY RULE on two CHECK-SET issues: V5 one
finite-difference comparison at a high-curvature boundary point (diagnosed: step-size error, autodiff
correct) and V8 one deterministic library cell; V1–V4 and V7 PASS. Amended V5 + a V8 follow-up
proposed to Justin; level-batched pruning proposed for gradient scaling; V6 (SciPhy Java) not done.
Findings: README.md "Session 22". Write-up: writeup/likelihood_engine.tex.**
⭐ **2026-10-25: second write-up `writeup/sampler_and_priors.tex` (18 pp) — HMC-within-Gibbs vs MH-within-Gibbs, every prior
decided so far with its evidence, the toy and topology-toy results, open questions (Justin's request).**
✅ **2026-10-12 (Session 25) — closeout: V8 and V6 PASS; V5′ re-proposed.** V8a (engine prior density
integrates to `bds_G`, 1.3e-15) and V8⁺ (2,000 fresh trees: the failing cell's deciles −3.00/−3.03 → +0.53/+0.35,
worst |z| 2.55 of 55) ⇒ the trip was chance, and the old V8 rule was miscalibrated ($t_{19}$, not normal).
**V6 PASS: our engine = SciPhy's own Java likelihood to 1.4e-15 on 1,500 tapes**, blank coded either way;
negative control (rates × 1.0001) detected at 1,600× tol. **V5′ held:** a probe showed the approved step
$h=10^{-4}$ cannot resolve the failing entry (curvature scale ~3.7e-4); step-ladder version awaits Justin.
README "Session 25".
⭐ **2026-10-20: sampler design + HMC deep dive complete (notes §G.4). Implementation starts in a new chat —
read §8 "IMPLEMENTATION HANDOFF" at the end of this file first; the first deliverable is a proposal.**

**⭐⭐ DIRECTION SET (2026-10-11, Justin): likelihood-based reconstruction with POSTERIOR DATING is
the method to invest in — see "THE PROGRAMME (2026-10-11)" at the end of this file, and the Park
methods close read in `notes/sciphy_notes.md` §H.9 that motivates it. Driver: reviewers have asked
for more support for the reconstruction algorithm (comments not yet seen).**

Settled design (notes §H.8.6–H.8.9 and the decision records after them):
1. depth-slot state representation (SciPhy prefix chains + missing data; trie later if read errors
   matter); 2. node times stored, ratio-transform coordinates; 3. rate-segment process modules with a
   guardrail, closed-form kernels (matrix exponential only as a background check), parameter classes
   shared with the simulator; 4. lineage-latent hooks only (fixed at "nothing varies"); 5. JAX + a
   NumPy reference twin + SciPhy's Java likelihood as an external base-model check; 6. one clone per
   evaluation, per-tape log-likelihood array, posterior mode on request; 7. one clone at a time, large
   clones first, blank founder, identifiability-by-clone-size study wanted.

---

## PROPOSAL (2026-10-05), PART 1 — THE MATH

### 0. What the engine computes, in one sentence

For one clone, the engine returns, for every tape $z$, the log-probability $\ell_z$ (in nats) of
everything that was read on that tape across the clone's cells, given a tree with node times and the
model's parameters; the clone's log-likelihood is $\ell=\sum_z\ell_z$, and the fitting objective adds
a birth–death prior on the node times and priors on the parameters.

### 1. Notation (grouped; repeated where it is used)

**Tree and time**
| symbol | meaning |
|---|---|
| $t\in[0,1]$ | calendar time as a fraction of the experiment; the clone's founder at $t=0$, harvest at $t=1$ (days $=t\times T$, $T$ known) |
| $h=1-t$ | height: time remaining until harvest |
| $n$ | number of cells (tips) in the clone; the tree is rooted and binary, with $n-1$ internal nodes |
| $o$ | the **origin**: the founder cell at $t=0$, tape blank |
| $r$ | the **root**: the most recent common ancestor of all sampled cells, at time $t_r\in(0,1)$ |
| stem | the branch $o\to r$, spanning $[0,t_r]$ |
| $v,u,w$ | nodes; ${\rm pa}(v)$ = parent, ${\rm ch}(v)$ = children |
| $e$ | a branch, **named by its lower node**: branch $w$ runs from ${\rm pa}(w)$ down to $w$, over $[t^0_w,t^1_w]=[t_{{\rm pa}(w)},t_w]$ |
| $t_v$ | node time; all tips at $t=1$ |
| $x_v$ | the unconstrained coordinate of internal node $v$ (ratio transform, §9) |

**Tapes, cells, reads, hidden states**
| symbol | meaning |
|---|---|
| $k$ | tapes per cell; $z=1..k$ indexes tapes |
| $N$ | slots per tape ($N=6$) |
| $c$ | a cell (a tip) |
| $d_{cz}$ | the **read** of tape $z$ in cell $c$: either an observed string $v_{cz}=(s_1,\dots,s_m)$ with $1\le m\le N$, or "?" (missing). A blank tape never appears as observed — Park's pipeline codes it as missing |
| $X_{vz}$ | the **true (hidden) state** of tape $z$ at node $v$: a string of $\le N$ symbols, or $\mathsf S$ (silenced) |
| $d$ | a **slot** = depth = number of symbols on the tape, $d\in\{0,\dots,N\}$, plus the slot $\mathsf S$ |

**Editing clock**
| symbol | meaning | units |
|---|---|---|
| $\Lambda_T$ | expected edits on an average tape over the whole experiment | edits/tape |
| $\lambda_0(t)$ | time shape of editing, $\ge0$, $\int_0^1\lambda_0=1$, piecewise constant | — |
| $W(t)=\int_0^t\lambda_0$ | share of the experiment's editing spent by time $t$ ($W(0)=0$, $W(1)=1$) | — |
| $r_z$ | speed of tape $z$ relative to the average tape (mean 1) | — |
| $m_w$ | per-branch rate multiplier — **hook for lineage-varying editing; fixed at 1** | — |
| $\lambda_z(t)=r_z\Lambda_T\lambda_0(t)$ | editing rate of tape $z$ at time $t$ | edits/tape/experiment |

**Composition**
| symbol | meaning |
|---|---|
| $\xi_i(t)$ | probability that an edit made at time $t$ writes symbol $i$; $\sum_i\xi_i(t)=1$ |
| $\xi^L$ | the lineage (background) composition — fixed, measured |
| $p_a(t)$, $\xi^{(a)}$ | share and within-channel composition of signal channel $a$ — **hook; no signal channels in the first build**, so $\xi=\xi^L$ |

**Silencing**
| symbol | meaning |
|---|---|
| $\bar H$ | expected fraction of tip × tape entries silenced at harvest |
| $\Gamma_T=-\ln(1-\bar H)$ | total silencing exposure along one root-to-tip lineage (events/tape) |
| $\zeta_0(t)$, $W_\zeta(t)=\int_0^t\zeta_0$ | time shape of silencing ($\int_0^1\zeta_0=1$) |
| $\Gamma(t)=\Gamma_TW_\zeta(t)$ | silencing exposure accumulated by time $t$ |

**Dropout (technical loss at readout)**
| symbol | meaning |
|---|---|
| $\pi_{cz}=\sigma(\alpha_c+\beta_z)$ | probability that tape $z$ of cell $c$ is lost technically; $\sigma(y)=1/(1+e^{-y})$ |
| $\alpha_c$ | cell offset (a poorly captured cell has larger $\alpha_c$) |
| $\beta_z$ | tape offset (a poorly read tape has larger $\beta_z$) |

**Tree prior**: $b$, $\delta$ = division and death rates (per experiment); $\rho$ = fraction of the
final population that was sampled.

**Derived, per branch and segment** (§5): segment $k$ of branch $w$ is $[a_k,b_k]$;
$\mu_{wzk}$ = expected edits on tape $z$ in that segment; $G_{wk}$ = silencing exposure in it;
$\xi^{(k)}$ = composition in it. **Per node and tape** (§4–7): $\mathrm{lcp}_{vz}$, the partial
likelihood $L_{vz}(d)$, the message $M_{w\to v,z}(d)$, the kernel $K_{wz}[d',d]$, the outside
message ${\rm Out}_{vz}(d)$.

### 2. The model the likelihood scores (identical to the simulator's rung 2)

1. **Tree and time.** One founder cell at $t=0$ divides and dies as a birth–death process; at $t=1$
   a fraction $\rho$ of the population is sampled; the tree relating the sampled cells is rooted,
   binary and ultrametric (every tip at $t=1$), with a stem from the founder to the root.
   *[SciPhy's set-up: origin fixed at the known experiment length, stem, birth–death-sampling prior.]*
2. **Editing.** Each tape starts **blank** at the founder. Along every lineage, independently for
   each tape, edits arrive as a Poisson process at rate $\lambda_z(t)$; each edit **appends** one
   symbol, drawn with probabilities $\xi(t)$; once $N$ slots are full, editing stops. At a division
   both daughters inherit the tape.
   *[SciPhy's model, Definitions 1–3, Eqs 3–7; time-varying rate and composition are our §S4.]*
3. **Silencing.** Along every lineage, independently for each tape, silencing strikes at hazard
   $\zeta(t)=\Gamma_T\zeta_0(t)$; a silenced tape stays silenced in every descendant (Dollo).
   *[LAML's absorbing "−1" state; here per tape, in calendar time, with a timing shape — new.]*
4. **Readout.** At harvest each cell's tape is read: a silenced tape is always missing; otherwise it
   is lost technically with probability $\pi_{cz}$; a captured but **blank** tape is also reported
   missing (censoring); otherwise it is read **exactly**.
   *[Two-layer structure from LAML/LAML-Pro; per-(cell,tape) logit dropout and depth-0 censoring —
   new.]*
5. **Independence assumptions.** Given the tree and the parameters: tapes are independent of each
   other (SciPhy; ⚠ rows A5/A8 — cells' tapes share latent factors, so this overstates evidence);
   silencing is independent of editing; technical losses are independent across entries given
   $(\alpha,\beta)$.

### 3. The likelihood is a product over tapes, each a sum over hidden histories

Because tapes are independent given the tree $\mathcal T$ (topology + node times) and the parameters
$\theta$,
$$L(\mathcal T,\theta)=\prod_{z=1}^{k}L_z,\qquad \ell=\log L=\sum_{z=1}^k\ell_z,\qquad \ell_z=\log L_z .$$
For one tape, $L_z$ adds up the probability of every complete story — a true state at every node —
consistent with the reads:
$$L_z=\sum_{\{X_{vz}\}}\underbrace{P_{\rm stem}(\varnothing\to X_{rz})}_{\text{founder blank}}
\prod_{\text{branches }w}\underbrace{P_w(X_{{\rm pa}(w)z}\to X_{wz})}_{\text{what happens on branch }w}
\prod_{\text{cells }c}\underbrace{\mathcal O_{cz}(d_{cz}\mid X_{cz})}_{\text{what was read}} .$$
*Intuition:* each factor answers a local question — given the tape at the top of a branch, how likely
is its state at the bottom; given a cell's true tape, how likely is what the sequencer reported. The
sum is over every way the hidden ancestors could have looked. It is never computed by listing
stories; §7 computes it exactly by passing messages up the tree (Felsenstein pruning).
*[SciPhy Eqs 10–12.]*

### 4. Which states each node can be in: anchored and floating nodes (depth slots)

Write ${\rm Obs}_z(v)$ for the cells below node $v$ whose tape $z$ was read (not missing).
- **Anchored node** (${\rm Obs}_z(v)$ non-empty): the true state must be a prefix of every read tape
  below it, because editing only appends. So it is one of the prefixes of
  $$\mathrm{lcp}_{vz}=\text{longest common prefix of }\{v_{cz}:c\in{\rm Obs}_z(v)\},$$
  and it cannot be $\mathsf S$ (anything readable below means it was never silenced — Dollo).
  Slot $d$ ($0\le d\le|\mathrm{lcp}_{vz}|$) means the specific string $\mathrm{lcp}_{vz}[1..d]$.
- **Floating node** (nothing read below): only the depth matters — a missing read can only say
  whether the tape was blank or silenced, never which symbols it held (verified by exhaustive
  enumeration, notes §H.8.4). Slot $d$ ($0\le d\le N$) means "any string of depth $d$"; slot
  $\mathsf S$ is allowed.

So every (node, tape) carries a vector of $N+2=8$ numbers. Two structural facts used below: if a
child is anchored, so is its parent, and $\mathrm{lcp}_{{\rm pa}(w)z}$ is a prefix of
$\mathrm{lcp}_{wz}$ — so the parent's slot $d'$ and the child's slot $d$ refer to the same string up
to depth $d'$.
*[SciPhy Eqs 8–9 for anchored nodes. The floating-node lumping and the unified 8-slot representation
— new.]*

### 5. Breaking each branch into segments

Each process module (decision 3) reports where it changes: the knots of $\lambda_0$, of $\zeta_0$ and
of the composition. On branch $w$, merge those that fall inside $[t^0_w,t^1_w]$; this cuts the branch
into segments $k=1..K_w$, $[a_k,b_k]$, on each of which the composition is constant. Per segment:
$$\mu_{wzk}=r_z\,\Lambda_T\,m_w\,\big[W(b_k)-W(a_k)\big]\quad(\text{expected edits on tape }z),\qquad
G_{wk}=\Gamma(b_k)-\Gamma(a_k)\quad(\text{silencing exposure}),\qquad \xi^{(k)} .$$
*Intuition:* within a segment where the composition is fixed, only the **total** amount of editing and
of silencing matters, not when inside the segment they happened — speeding the clock up or down plays
the same "film" faster. Segments are needed only where the composition changes, because then which
symbol sits in a slot depends on whether it was written before or after the change. In the first
build (constant composition) every branch is a single segment unless $\lambda_0$ or $\zeta_0$ have
knots — and even then only the integrals matter.
*[Integrated-rate segments: our §S4.4 / §H.8.8. SciPhy uses one constant rate per tape.]*

### 6. The branch kernel — closed form

For branch $w$ (parent $v={\rm pa}(w)$), tape $z$, the kernel $K_{wz}[d',d]$ is the probability that
the tape ends the branch in slot $d$ given it started in slot $d'$ (for an anchored child, *and* wrote
exactly the symbols $\mathrm{lcp}_{wz}[d'+1..d]$ on the way).

**One segment** with editing amount $\mu$, silencing exposure $G$, composition $\xi$:
$$\boxed{\;K[d',d]=\underbrace{e^{-G}}_{\text{not silenced}}\times\underbrace{C_N(d'\to d;\mu)}_{\text{right number of edits}}\times\underbrace{\Xi(d',d)}_{\text{right symbols}}\qquad(d'\le d)\;}$$
- **Right number of edits.** If the tape does not fill ($d<N$), exactly $d-d'$ edits:
  $C_N(d'\to d;\mu)=e^{-\mu}\mu^{\,d-d'}/(d-d')!$. If it fills ($d=N$), at least $N-d'$ edits were
  attempted (extras had nowhere to go): $C_N(d'\to N;\mu)=1-\sum_{j=0}^{N-d'-1}e^{-\mu}\mu^j/j!$. (A full
  tape stays full: $C_N(N\to N)=1$.) *[SciPhy Eq 5.]*
- **Right symbols.** Anchored child: one probability per symbol written,
  $\Xi(d',d)=\prod_{j=d'+1}^{d}\xi_{\mathrm{lcp}_{wz}[j]}$. Floating child: $\Xi=1$ (whatever was written
  is summed over, and each write's probabilities sum to 1). *[SciPhy Eq 6; the floating case — new.]*
- **Not silenced.** $e^{-G}$; silencing is independent of what is on the tape.
  *[LAML's $\Psi$ factorises the same way — verified: LAML's per-site kernel is exactly this at $N=1$.]*
- **Silenced slot** (floating child only): $K[d',\mathsf S]=1-e^{-G}$, $K[\mathsf S,\mathsf S]=1$,
  $K[\mathsf S,d]=0$. For an anchored child the $\mathsf S$ column is not used (Dollo).
- $K[d',d]=0$ for $d<d'$: editing never removes symbols.

**Several segments:** play them in time order,
$$K_{wz}=K^{(1)}K^{(2)}\cdots K^{(K_w)},\qquad\text{i.e.}\quad (AB)[d',d]=\sum_{j}A[d',j]\,B[j,d],$$
where each $K^{(k)}$ is the boxed formula with that segment's $(\mu_{wzk},G_{wk},\xi^{(k)})$, and $j$
runs over the depth the tape had reached at the segment boundary. *Intuition:* the sum enumerates
every way the edits could be split between the segments, each symbol scored by the composition in
force when it was written. *[§S4.4's epoch recursion; checked against direct convolution, §H.8.8.]*

**Written out in full** (added 2026-10-06). With $j_0=d'$, $j_K=d$ and $j_1\le\dots\le j_{K-1}$ the depths
at the $K-1$ segment boundaries,
$$K_{wz}[d',d]=e^{-\sum_kG_{wk}}\sum_{d'\le j_1\le\cdots\le j_{K-1}\le d}\ \prod_{k=1}^{K}C_N\big(j_{k-1}\to j_k;\mu_{wzk}\big)\,\Xi^{(k)}(j_{k-1},j_k),
\qquad K_{wz}[d',\mathsf S]=1-e^{-\sum_kG_{wk}} .$$
**When the composition is the same in every segment** (the first build), the sum collapses to ONE
segment with $\mu=\sum_k\mu_{wzk}$ and $G=\sum_kG_{wk}$ — Poisson counts add, saturation included
(✅ checked 2026-10-06: 3 segments, 200 draws, max $|\Delta|=2.2\times10^{-16}$). Segments then only ever
arise where the composition changes.

**Segment boundaries are not inferred.** They are the knots of $\lambda_0$, $\zeta_0$ and the
composition — fixed inputs of the model (the knot *levels* may be free parameters; their *positions*
are set by the analyst or the experimental design). What is inferred is the node times, and the
kernel is a continuous, differentiable function of them: $\mu$ and $G$ are integrals of piecewise-constant
rates up to the node time, and a node moving across a composition knot just shrinks one segment to
zero length (a zero-length segment is the identity). So gradients exist and no Monte Carlo over
segments is needed. Inferring an unknown switch *time* later would be a latent (decision 4).

### 7. Tips, pruning, and the root

**Tip vectors** (cell $c$, tape $z$):
$$\text{read as }v_{cz}:\quad L_{cz}(d)=(1-\pi_{cz})\,\mathbf 1\big[d=|v_{cz}|\big],\ \ L_{cz}(\mathsf S)=0;\qquad
\text{missing:}\quad L_{cz}(d)=\pi_{cz}+(1-\pi_{cz})\mathbf 1[d=0],\ \ L_{cz}(\mathsf S)=1 .$$
*Intuition:* an observed tape was captured (probability $1-\pi$) and is exactly what we read. A
missing tape was lost technically (probability $\pi$, whatever it held), or captured but blank
(probability $1-\pi$, only if $d=0$), or silenced (probability 1).
*[LAML-Pro's emission framework; per-(cell,tape) dropout and the blank-tape term — new.]*

**Message from child $w$ up to its parent** (for each parent slot $d'$):
$$M_{w\to{\rm pa}(w),z}(d')=\sum_{d}K_{wz}[d',d]\,L_{wz}(d)$$
— "if the parent was in slot $d'$, how probable is everything in $w$'s subtree?"

**Partial likelihood at an internal node** $v$ (the subtrees below $v$ evolve independently given $v$):
$$L_{vz}(d')=\prod_{w\in{\rm ch}(v)}M_{w\to v,z}(d')\quad\text{on }v\text{'s valid slots, and 0 elsewhere.}$$

**Root and stem.** The founder is blank, so the tape enters the stem in slot 0:
$$L_z=\sum_{d}K_{{\rm stem},z}[0,d]\,L_{rz}(d),\qquad \ell_z=\log L_z .$$
(If tape $z$ was missing in every cell, the root is floating and $d$ includes $\mathsf S$.)
Numerically the recursion is carried in log space or with per-node rescaling, since products over
thousands of nodes underflow. *[SciPhy Eq 12 / Felsenstein pruning.]*

### 8. The per-tape array, and tape subsets for support

The engine returns the vector $(\ell_1,\dots,\ell_k)$ in nats; the clone's log-likelihood is
$\ell=\sum_z\ell_z$. Any re-weighting $\ell_{\mathbf w}=\sum_zw_z\ell_z$ is then free:
- tape bootstrap: $\mathbf w$ = counts of a with-replacement draw of $k$ tapes;
- jackknife: $w_z\in\{0,1\}$, one tape left out;
- weighted likelihood bootstrap: $\mathbf w=k\times\mathrm{Dirichlet}(1,\dots,1)$, refit, repeat.
A tape whose $\ell_z$ is persistently out of line flags a problem tape.
*[The tape as the resampling unit: Park's and the Typewriter paper's tape bootstraps; §F.2.
Returning the per-tape likelihood array as a first-class output — new to these methods.]*

### 9. Coordinates, priors, and the objective

**Times from coordinates (ratio transform).** Heights from the root down:
$$h_r=\sigma(x_r),\qquad h_v=\sigma(x_v)\,h_{{\rm pa}(v)}\ \ (v\ne r\text{ internal}),\qquad t_v=1-h_v .$$
Each node sits a fraction $\sigma(x_v)$ of the way from the present up to its parent, so **every real
vector $x$ is a valid ultrametric tree** with the root below the founder. Its log-Jacobian is
$$\log\Big|\frac{\partial h}{\partial x}\Big|=\sum_{v\ \rm internal}\Big[\log h_{{\rm pa}(v)}+\log\sigma(x_v)+\log\big(1-\sigma(x_v)\big)\Big],\qquad h_{{\rm pa}(r)}=1 .$$
(Both properties checked on 200 random trees, notes §H.8.7.) *[Kishino–Thorne–Bruno node-height
ratios — citation from memory, to verify.]*

**Tree prior** (constant-rate birth–death with sampling fraction $\rho$; heights in experiment units;
origin at height 1):
$$p(\mathcal T\mid b,\delta,\rho)\ \propto\ p_1(1)\prod_{v\ \rm internal}b\,p_1(h_v),\qquad
p_1(h)=\frac{\rho\,(b-\delta)^2e^{-(b-\delta)h}}{\big[\rho b+\big(b(1-\rho)-\delta\big)e^{-(b-\delta)h}\big]^2},$$
conditioned on the clone having its observed $n$ cells. $p_1(h)$ is the probability that a lineage
alive at height $h$ leaves exactly one sampled descendant; each internal node contributes "a division
happened here, and each daughter left sampled descendants". This $p_1$ is §S3's (checked there by
finite differences); ⚠ the normalisation for conditioning on $n$, and agreement with the tree library,
are to be verified in part 2. *[SciPhy's / BEAST's birth–death-sampling prior (Stadler). It replaces
ConvexML's minimum branch length and pseudocounts as the regulariser — ConvexML's lesson.]*

**The objective.** With $\theta$ the free parameters of the blocks chosen (decision 7):
$$J(x,\theta)=\underbrace{\sum_z\ell_z\big(t(x),\theta\big)}_{\text{data}}+\underbrace{\log p\big(t(x)\mid b,\delta,\rho\big)}_{\text{tree prior}}+\underbrace{\log p(\theta)}_{\text{parameter priors}}\ \Big[+\log\Big|\tfrac{\partial h}{\partial x}\Big|\ \text{when sampling}\Big].$$
- **Point estimate (penalised ML / MAP in time):** maximise $J$ *without* the Jacobian; $x$ is only
  the optimiser's coordinate system, so the optimum is the MAP in time coordinates.
- **Posterior sampling (HMC) in $x$:** include the Jacobian, so the samples follow the posterior over
  times.
Gradients of $J$ with respect to $x$ and $\theta$ come from automatic differentiation (JAX).

### 10. Posterior mode — ⏸ DEFERRED to a later version (Justin, 2026-10-06)

Not part of the first build. Kept here as the specification for when it is added (it is the bridge to
signal inference and to per-entry missingness attribution).

**Outside messages** — "how probable is everything *outside* $v$'s subtree, if $v$ is in slot $d$" —
computed top-down:
$${\rm Out}_{rz}(d)=K_{{\rm stem},z}[0,d],\qquad
{\rm Out}_{wz}(d)=\sum_{d'}\Big[{\rm Out}_{vz}(d')\prod_{u\in{\rm ch}(v),\,u\ne w}M_{u\to v,z}(d')\Big]K_{wz}[d',d],\quad v={\rm pa}(w).$$
Then, with $L_z$ the tape's likelihood:
- **Node state:** $P(X_{vz}=d\mid\text{reads})={\rm Out}_{vz}(d)\,L_{vz}(d)/L_z$ — the ancestor's depth,
  and at anchored nodes its exact prefix $\mathrm{lcp}_{vz}[1..d]$.
- **Edits on a branch:** $P(X_{vz}=d',X_{wz}=d\mid\text{reads})=\big[{\rm Out}_{vz}(d')\prod_{u\ne w}M_{u\to v,z}(d')\big]K_{wz}[d',d]\,L_{wz}(d)/L_z$
  — the probability that branch $w$ took the tape from depth $d'$ to $d$, i.e. wrote
  $\mathrm{lcp}_{wz}[d'+1..d]$ (anchored child). This is the input to signal inference.
- **Why a missing entry is missing** (cell $c$, tape $z$, with tip posterior $q(d)=P(X_{cz}=d\mid\text{reads})$):
  $$P(\text{silenced})=q(\mathsf S),\qquad P(\text{blank, censored})=q(0)\,(1-\pi_{cz}),\qquad
  P(\text{technical loss})=\sum_{d=1}^{N}q(d)+q(0)\,\pi_{cz},$$
  which sum to 1. *[LAML's per-entry imputation, extended to three causes.]*
(Equivalently, these posteriors are gradients of $\ell_z$ with respect to the tip emissions and branch
kernels — a standard identity, to be checked against brute force in part 2.)

### 11. Cost

Per tape: building lcps is $O(nN)$ (topology only, cached until the topology changes); kernels and
pruning are $O\big((2n-1)\,\bar K\,(N+2)^2\big)$ with $\bar K$ the mean number of segments per branch.
Tapes are independent ⇒ computed in parallel. *[Same order as SciPhy's $O(knN^2)$.]*

### 12. Deliberately not in this version

Read/sequencing error (would need the trie representation); cross-tape coupling (rows A5/A8, the
*trans* limb); lineage-varying rate or composition (hooks fixed); partial silencing; per-division
editing coupling; editing before the founder ($\Lambda_{\rm pre}>0$); pooling across clones; the
site-6 mechanism (§S3 measured slot 6 behaves differently on Park).

### 13. Provenance

| component | taken from / similar to | what is new here |
|---|---|---|
| tape = character; prefix states; kernel Eqs 5–7; ancestral sets Eqs 8–9; pruning Eq 12 | **SciPhy** | — |
| time tree with stem, fixed experiment length, birth–death-sampling prior, per-tape clocks | **SciPhy / BEAST** | — |
| absorbing heritable-silencing state; editing + observation as two layers | **LAML** (its kernel = ours at $N=1$, verified) | silencing per tape, in calendar time, timing shape $\zeta_0$, parameterised by $\bar H$ |
| general per-leaf emission; per-entry posterior attribution | **LAML-Pro / LAML** | per-(cell, tape) logit dropout; **depth-0 censoring**; three-way attribution |
| regularise branch lengths | **ConvexML**'s lesson | done with the tree prior instead of ε / pseudocounts |
| node-height ratio coordinates | Kishino–Thorne–Bruno; BEAST HMC work | — |
| **depth-slot representation** unifying anchored and floating nodes | extends SciPhy Eqs 8–9 | **new** (verified exact) |
| time-varying rate *and* composition via integrated-rate segments | our §S4 | **new** relative to all four methods |
| rate-segment module interface with guardrail; lineage hooks | — | **new** |
| per-tape log-likelihood array as an output; edit-to-branch posterior as the bridge to signal inference | tape bootstrap (Park, Typewriter) | **new** as engine outputs |

---

## PROPOSAL (2026-10-06), PART 2 — BUILD AND VALIDATION. ✅ APPROVED 2026-10-06, BUILT; VALIDATION FAILED BY RULE (check-set issues; README Session 22)

### 1. The question

Does the engine compute exactly the likelihood of part 1 — the probability, under the simulator's
rung-2 model, of the reads on each tape of one clone — with correct gradients, and how fast is it as a
function of clone size? **A failed check is a bug, not a finding.** What depends on it: every later
fit (tree search, support values, the identifiability-by-clone-size study, signal inference) sits on
this function. **No scientific run is included**; the identifiability study returns as its own
proposal, because its numbers will be quoted.

### 2. Deliverables

| step | file | what it is |
|---|---|---|
| 0 | environment | **On Justin's go only:** a separate env `/data1/choij10/justin/envs/pando-jax` (python 3.12, `jax[cuda12]`, numpy, scipy, matplotlib), plus a one-minute GPU smoke job on `-p lesliec,gpu --gres=gpu:1`. The simulator's env is untouched. |
| 1 | `src/01_engine_ref.py` | **NumPy reference twin** — plain loops, written for readability: anchors/lcps, closed-form kernels, pruning, per-tape $\ell_z$, ratio transform, tree prior. Slow and obviously correct. |
| 2 | `src/02_engine.py` | **JAX engine** — the same functions on fixed-shape arrays: topology passed as data (parent index + level order), tapes batched, log-space, float64 throughout, `jit` + `grad`. Returns the per-tape array $(\ell_1..\ell_k)$ and the objective $J$. |
| 3 | `src/03_validate_engine.py` | the validation suite below, one JSON + one printed table |
| 4 | `src/04_time_engine.py` | timing vs clone size (descriptive only) |

Inputs are the simulator's own arrays (true depth, symbols, technical mask, silencing) and parameter
objects (`14_editing.Recorder`, `17_dropout` panel/mask, `22_silencing.SilencingParams`), **imported
as-is — no simulator code is changed** in this build (moving the classes to `src/` stays a later,
separate, bit-identical step). Posterior mode, tree search and optimisers are NOT in this build.

### 3. The checks (pre-registered)

**Hard checks** — exact up to floating-point; tolerance stated; any violation is a defect.
- **V1 exhaustive enumeration.** On small trees ($N=3$, $M=3$, 3–6 cells, all 41 states incl. $\mathsf S$),
  sum the probability of every hidden history directly and compare with the NumPy twin's $\ell_z$.
  Random parameters; observation patterns incl. all-missing subtrees, nothing observed, divergence at
  every slot, homoplasy (same symbol written twice independently), multi-segment branches with a
  composition change. Tolerance: relative error $\le10^{-10}$. *Tests decision 1's representation and
  every formula of part 1 against first principles.*
- **V2 normalisation.** On the same tiny settings, enumerate every possible set of reads (every
  observed string or "?" per cell) and sum $L$ over them: must equal 1 to $10^{-10}$. *A likelihood
  that is a proper probability distribution over what can be observed — tests the emission and
  censoring terms, which V1 alone cannot (V1 checks one dataset at a time).*
- **V3 twins agree.** JAX vs NumPy on simulator data: library trees $n\in\{25,64,210\}$ × 3 capture
  fractions × 2 turnovers × 5 trees, $k=30$, $N=6$, Park $\xi^L$, rung-2 settings (technical dropout,
  censoring, silencing at $\bar H\in\{0,0.1\}$, constant and early timing). Per-tape $\ell_z$ relative
  error $\le10^{-10}$. *Tests the vectorised, padded, topology-as-data implementation.*
- **V4 kernel cross-check.** Closed form vs matrix exponential on random segments and multi-segment
  branches: $\le10^{-12}$ (the background check of decision 3).
- **V5 gradients.** JAX gradients vs central finite differences, w.r.t. every node coordinate $x_v$
  and each parameter ($\Lambda_T$, $\bar H$, $\mu_\beta$, $\alpha_c$, $b$, $\delta$): relative
  $\le10^{-5}$ on 20 trees.
- **V6 SciPhy cross-check — optional, needs its own setup (BEAST 2.7 + SciPhy package + the `java`
  module).** Base model only (no dropout, silencing or censoring; complete tapes): our $\ell_z$ vs
  SciPhy's tree likelihood on the same tree and parameters, $\le10^{-8}$. *The only check written by
  someone else — it catches a misconception the twin and the simulator might share.*

**Statistical checks** — deviation in standard errors across trees (as in `15`/`18`/`23`).
- **V7 score at the truth.** For data simulated at parameters $\theta^*$ on the true tree, the expected
  gradient of the log-likelihood at $\theta^*$ is zero (a property of any correct likelihood). Mean of
  $\partial\ell/\partial\theta$ at $\theta^*$ over 200 simulated datasets, per parameter and per node-time
  block, against 0. *Tests that the engine and the simulator mean the same model — e.g. the same
  normalisation of $\lambda_0$, the same censoring rule.*
- **V8 tree prior.** The owed check of part 1 §9: the birth–death density, conditioned on $n$, against
  the tree library — the distribution of root height and of the internal heights (deciles) implied by
  the density vs the library's realised trees, at the library's $(b,\delta,\rho)$ grid.

### 4. What could make it wrong

**Defeated.** No Park data enters, so the edit-data circularity cannot reach this build. V1/V2 are
first-principles and share no code with the engine; V3/V4 are two implementations each.
**NOT defeated.**
- ⚠ **A misconception shared by the engine and the simulator** (both written by me, with shared
  parameter objects) would pass V3 and V7. V1/V2 reduce this (first principles); only V6 (SciPhy's
  code) removes it, and only for the base model.
- ⚠ **Passing means the engine computes OUR model**, not that our model fits Park: rows A5/A8, partial
  loss, the *trans* limb, slot 6 and read errors are all outside it (part 1 §12).
- ⚠ **Numerical:** float32 underflows on large trees; the build is float64 throughout (on GPU this
  costs speed — measured in step 4).

**Abandon rather than patch if:** V1 fails on floating (all-missing) subtrees while passing on fully
observed ones — that would mean the depth-slot lumping (decision 1) is wrong, and the answer is to
revisit the representation (trie), not to patch the code. If V7 is biased while V1–V5 pass: the engine
and the simulator disagree about the model — find which convention is wrong; never tune the engine to
match the simulator.

### 5. Output — the mock, and the reading rule

`results/validate_engine.json`, printed as one table. ⚠ **Placeholder numbers.**

> *Reading rule.* Hard checks (V1–V6): the number is the worst relative error; PASS iff it is below the
> stated tolerance in every configuration. Statistical checks (V7–V8): $|z|$ against the no-effect
> value 0, se across trees; PASS iff worst $|z|\le3.0$; one trip ⇒ re-run at a new seed, two trips or
> a sign pattern ⇒ defect. **Overall PASS = all hard checks pass AND no statistical defect.**

```
  check                                   compared against                    configs   worst      tol    verdict
  V1  NumPy twin vs exhaustive sum        all hidden histories, 41 states        400     3e-15    1e-10   PASS
  V2  sum of L over all possible reads    1                                      120     1e-14    1e-10   PASS
  V3  JAX vs NumPy, per-tape l_z          library trees n 25-210, rung 2         900     4e-14    1e-10   PASS
  V4  closed form vs matrix exponential   random segments                       1000     5e-15    1e-12   PASS
  V5  autodiff vs finite differences      x_v, Lam_T, Hbar, mu_beta, alpha, b, d  20     3e-07    1e-05   PASS
  V6  ours vs SciPhy (base model)         BEAST 2.7 + SciPhy                      50     2e-10    1e-08   PASS / SKIPPED
  V7  mean score at the truth             0                          per param   12     |z| 2.1   3.0    PASS
  V8  tree prior vs library               root height, height deciles  per cell  60     |z| 2.4   3.0    PASS
```

**Timing (descriptive, not in the verdict)** — seconds per evaluation of all $k$ tapes, and per
gradient, CPU (1 core) and GPU (1× A100), float64, at library sizes $n$ = 25, 210, 1,976, 11,081
(Park's largest clone is 10,997). Reading: the cost of one likelihood / gradient at each size; it
decides whether tree search needs incremental re-evaluation (decision 5, option E).

### 6. Cost and where it runs

V1/V2 are exhaustive and small (minutes, 1 core); V3–V8 minutes to an hour on 1–4 cores; timing one
short GPU job. All via `scripts/submit.sh` on `-p cpu`; GPU only for step 0's smoke job and step 4,
on `-p lesliec,gpu --gres=gpu:1`, small and short. Results JSON committed; nothing large written.

### 7. Decisions for Justin

| decision | proposed | alternative |
|---|---|---|
| JAX environment | separate `pando-jax` with `jax[cuda12]`, created on your go | — |
| simulator code | import the existing parameter classes; change nothing now | graduate to `src/` first (separate bit-identical step) |
| precision | float64 everywhere | float32 on GPU for speed, after V3 shows where it is safe |
| V6 (SciPhy Java) | include, as a separate setup step (download BEAST 2.7 + SciPhy) | defer; rely on V1/V2 for first principles |
| identifiability-by-clone-size study | its own proposal after this PASSes | — |


---

# ⭐⭐ THE PROGRAMME (2026-10-11) — likelihood-based reconstruction with POSTERIOR DATING

**Justin's decision, recorded 2026-10-11:** this is the method he is building and the one to invest
in. Tiers 1 and 2 below are useful and can run in parallel, but **Tier 3 is the destination.**

Context: reviewers on Park, Chang et al. 2026 have asked for **more support for the reconstruction
algorithm**. The paper's methods are read in full in `notes/sciphy_notes.md` **§H.9** — read that
first; everything below refers to it. ⚠ The actual reviewer comments have **not been seen yet**;
three things would change the sizing (see "What to ask the comments", below).

## 1. What the paper lacks, in one sentence

Four uncertainty devices (tape bootstrap on the frontier $\delta$, the Kishino–Hasegawa test, the
$\lambda$-ladder, the distance-ratio cross-check) and **not one support value on a clade of a
reported tree.** Figures 3a–c carry no support annotation.

⭐ **And the whole single-founder claim is ONE clade.** Whether a liver metastasis had one founder
*is* whether the liver cells are monophyletic. A request for reconstruction support on this paper is
functionally a request for support on that one node, plus the handful whose depth sets the date. Small,
well-defined target — not "re-validate the tree".

## 2. The three tiers, and their readiness

| tier | what it delivers | readiness |
|---|---|---|
| **1. Support values on the three dated trees** | tape bootstrap / jackknife / weighted likelihood bootstrap by re-weighting the per-tape $\ell_z$ array (decision 6); support on the liver clade | **engine can do this now.** The three clones are **194–249 tips**; measured timing at $n$=210, $k$=30: likelihood **0.039 s**, gradient **0.094 s** on one CPU core (×~5.5 for $k$=166 ⇒ still sub-second). The super-linear gradient cost (121 s at 11,081 cells) is a Subclone-scale problem and does not touch these. ⚠ No topology search: this is "score their tree and competing resolutions of the liver clade, and bootstrap the difference" — a strict upgrade on the KH test because it includes the missingness model, but not our own reconstruction. |
| **2. Ground-truth benchmark of THEIR pipeline** | (a) reconstruction accuracy of prefix parsimony vs known truth under *structured* missingness; (b) dating bias and spread for both their estimators against a known dissemination day; (c) ⭐ **operating characteristics of the $\lambda$-frontier** — simulate a two-migration metastasis, measure how often it collapses to $k_{\min}=1$ | simulator is **built and validated** (tree library incl. $n$=210; editing at Park's $\xi^L$; rung 1 technical dropout + depth-0 censoring as Park's `ABSENT` rule + their ≥20/≥100 filters; rung 2 Dollo silencing at known $\bar H,\zeta_0$; `17.export_arm` writes caches `73`/`74`/`77` read). ⚠ **Gated on the joint editing/dropout fit** — no Park-calibrated run exists because missingness is informative for depth, so fitting $\Lambda$ on clean reads is biased upward. |
| **3. Likelihood reconstruction + posterior dating** | replaces all four devices with one posterior | **the destination.** Mathematical half exists (likelihood, kernel, emission, ratio coordinates, tree prior). Missing: tree search, optimisation, posterior mode, heterochronous tips, level-batched pruning, end-to-end validation. |

## 3. What the likelihood changes about DATING

The current pipeline is a chain of point estimates, each arrow discarding uncertainty — topology (no
CI) → liver clade (asserted) → consensus genotype (threshold 0.6–0.8) → mean depth → day (frozen
clock). The reported interval covers only the last two arrows.

1. ⚠ **CORRECTED 2026-10-12 (`notes/sciphy_notes.md` §G.4.9):** the founder is a cell on the branch
   *above* the liver cells' MRCA, not that node; the MRCA is later. Without a location model the
   posterior brackets dissemination between the MRCA's parent and the MRCA; with topology sampled the
   estimand must be "time of the liver-cell MRCA" (always defined), not "the liver-clade node". The
   text below is kept as written.
   ⭐ **The dissemination time becomes a PARAMETER, not a derived quantity.** The unknowns are node
   times $t_v$ (ratio coordinates $x$). The metastatic founder **is a node**, so the dissemination day
   is $t_v\times T$ and its posterior is read directly. **The entire middle of that chain disappears:
   no ancestral genotype, no consensus threshold, no clock inversion.**
2. **Ancestral states are marginalised, not thresholded.** The founder's tape state is summed over by
   pruning ($N+2=8$ slots). There is no 0.6-vs-0.8 knob because there is no point estimate of the
   genotype.
3. **Missing data contributes evidence instead of nothing.** At ~50% missingness in the mice this is
   not a detail. $L_{cz}(d)=\pi_{cz}+(1-\pi_{cz})\mathbf 1[d=0]$, $L_{cz}(\mathsf S)=1$ — "lost
   technically, **or** blank, **or** silenced", correctly weighted. A missing tape in a cell whose
   other ~150 tapes are deep is weak evidence the tape was not blank, hence against a shallow
   ancestor. The lcp rule throws this away, and it is **lineage-structured** information (ladder
   +1.48 to +8.31 nats/cell, 5/5 arms), not noise.
4. **Full tapes become censored observations, not dead weight.** The kernel's
   $C_N(d'\to N;\mu)=1-\sum_{j<N-d'}e^{-\mu}\mu^j/j!$ says "at least $N-d'$ edits were attempted" — a
   full tape still contributes "**at least** this much time has passed". In a mean-depth clock the
   41.4% of Mouse3 tapes that are full at harvest silently dilute the signal instead.
5. ⭐ **Per-tape rate heterogeneity goes where it belongs — and their $A$ is the evidence.** A
   single-rate saturating curve cannot asymptote below the slot count; $A=4.96<6$ because the pooled
   average mixes fast tapes with slow/dead ones (§H.9.5). Our $\lambda_z(t)=r_z\Lambda_T\lambda_0(t)$
   keeps the ceiling at $N=6$ and puts the heterogeneity in $r_z$, where it is identifiable and where
   it also explains the measured recovery–depth coupling ($\rho$ = −0.33 to −0.63).
6. **Topology uncertainty can reach the date** — "which cells are in the liver clade" becomes part of
   the interval instead of being invisible.
7. **One-founder vs two-founder becomes a comparison on the same scale as the date**, and — more
   useful — the date can be **reported under each**, so the reader sees how much it depends on the
   migration call.
8. **Heterochronous tips would make ATGATCATAT-M2 dateable** (§H.9.12). Pre-TX cells sit at day 10;
   a likelihood handles a tip at $t=10/45$ natively, the $2[E(T)-E(t)]$ distance formula cannot.
   ⚠ **Extension, not current capability**: the engine fixes all tips at $t=1$ and the ratio transform
   guarantees ultrametricity. Serially-sampled tips are standard in phylodynamics (BEAST does it), so
   bounded work, not new theory.

### ⚠⚠ What the likelihood does NOT fix — say this out loud

**The information is not there.** Only **0.13 edits/tape** separate day 34 from day 45 (§H.9.5's
resolution budget), so no estimator recovers a sharp late date. The likelihood will say so honestly —
a wide posterior — rather than a bootstrap CI around a point estimate that looks tighter than it is.
⇒ **Expect correctly calibrated intervals, which may be WIDER than the published ones.** There is a
counterweight (we use information the parsimony route discards: missing entries, full-tape censoring,
per-tape rates, all 166 tapes jointly), so the net is empirical — and Tier 2 can answer it on a known
truth before Park is touched.
⚠ Shared limitation: tapes are independent given the tree (rows A5/A8). Cells' tapes share latent
factors, so we overstate evidence too — less than they do, but we do.

## 4. Priors to take from the current approach (and two not to)

✅ **(a) The in vitro clock as a PRIOR on $\Lambda_T$, $\lambda_0$ — not a constraint.** Their
calibration is a genuinely independent measurement (bulk days 17–45 + single-cell anchors day 10 and
24): $A=4.9553\,(4.8799,5.0443)$, $\tau=10.7089\,(10.3167,11.0886)$ from 2,000 residual bootstraps.
⭐ **Freezing it assumes the recorder runs at the same speed in a flask and in a lung tumour** — an
assumption the frozen-clock design cannot test and which the paper's own data make doubtful (editing
is tied to proliferation/dNTP supply, §0.4 level 3; the in vitro pool drifts toward fast growers while
in vivo clones sit at the pool mean). Entering it as $\log p(\Lambda_T,\lambda_0)$ makes it testable:
**if the in vivo data pull away from the prior, that is a finding** and it would shift every published
date.
✅ **(b) The parsimony tree as initialiser; the $\lambda$-frontier as a candidate set.** §H.7.4 pt 4:
CMP-lcp dating is **convex in node times**, so an lcp point estimate is a cheap globally-optimal
initialiser — their NJ+NNI tree is exactly that, already computed. The frontier hands us a **ladder of
topologies indexed by migration count**, far better than a cold search.
✅ **(c) The birth–death prior replaces the clock's REGULARISING role, not its CALIBRATING role.**
ConvexML Thm 1: an unregularised MLE collapses homogeneous subtrees. They regularise implicitly by
forcing depth→day through a monotone curve; we use $p(\mathcal T\mid b,\delta,\rho)$ on node times,
which is principled and also supplies calendar time. The editing clock is then freed to do only its
own job.
✅ **(d) $\Lambda_{\rm pre}$ as a parameter with a prior on $[0,1.21]$ edits/tape** (§H.9.6), not fixed
at 0 — per clone, set by how many day-3 founders that clone had.
⚠ **(e) The distance ratio is a CHECK, not a prior.** Same quantity from the same data ⇒ using it as a
prior double-counts. But it is an excellent **posterior predictive check**: simulate from the fitted
posterior, compute $R$, compare with observed 0.57 / 0.44 / 0.13. A test the current approach cannot
run.
⚠ **(f) Dropout parameters — NOT yet.** Their per-sample non-recovery rates and our fitted $\beta_z$
are natural emission priors, but the rung-1 double-count applies: measured $\beta_z$ **already
contains** depth-0 censoring and heritable loss, so feeding it in as the *technical* rate counts both
twice. Needs the joint fit first.
⚠ **(g) Do NOT anchor on $E(45)=4.88$.** Measured per *recovered* tape ⇒ conditions on recovery ⇒
depth-biased upward. In our model that quantity falls out of $\Lambda_T$ and the emission layer with
the conditioning handled; importing 4.88 would import the bias.
❌ **Still unobtainable from the paper:** $\rho$ for the mice. IVIS gives relative flux. Standing ask
to Jihye Park: total viable cells per dissociation, or tumour mass, per organ at day 45. It matters
because $\rho$ dominates $\theta$ by 3–5× on coalescent depth, and coalescent depth is exactly the gap
between "the founder" and "the MRCA of the sampled liver cells" (§H.9.7).

## 5. Build queue toward Tier 3 (nothing here is approved; each returns as its own proposal)

1. **Close out the engine's validation** — Justin's call on the amended V5 (finite-difference step at
   a boundary point) and the V8 follow-up (fresh trees for the one library cell). V6 (SciPhy Java)
   still not done.
2. **Level-batched pruning** — sequential steps = tree depth, not node count. Fixes the $n^{2.3}$ CPU
   gradient and the GPU being slower than one core. Would need V3/V5 re-run.
3. **The first dating study, on the SIMULATOR only**: what does the dating posterior look like on a
   tree of ~200 tips with Park-like missingness and a **known** true dissemination day? Answers "do
   the intervals widen or narrow" before any commitment to Park. ⭐ This is the natural next proposal.
4. **Tree search** under the likelihood (NNI/SPR; their frontier as the candidate ladder).
5. **Heterochronous tips** (item 3.8) — unlocks ATGATCATAT-M2 and the Pre-TX anchor generally.
6. **Posterior mode** — deferred 2026-10-06; spec kept in §10 above. Needed for per-entry missingness
   attribution and for the bridge to signal inference.
7. **The joint editing/dropout fit on Park** — gates Tier 2 and any Park-calibrated run.

## 6. What to ask the reviewer comments when they arrive

1. Is the ask for **support values on the reported trees** (Tier 1) or **benchmarking against an
   alternative method** — Cassiopeia, LAML, NJ (Tier 2)? Different amounts of work.
2. Does anyone question the **dating** specifically, or only the topology? The dating is where the
   fragility lives (52 days per edit/tape at day 34) and where a posterior most changes the claim.
3. Does anyone question the **single-founder** call? If so, the frontier's false-negative rate
   (Tier 2c) is the answer and nothing else is.

## 7. Sampling (2026-10-12, session 26 — discussion only, no compute)

Full record: `notes/sciphy_notes.md` **§G.4** (sampler notation proposal, the three jobs, expected
geometry problems, method roles A–F, what no sampler fixes, the correction to §G.1's "~1,500×").

**Roles (Justin liked all of them; none approved for building).** HMC/NUTS is the workhorse for the
continuous posterior given a topology. Around it: **A** Laplace + Pathfinder (inits, dense mass matrix
for the rate–time ridge, multimodality detection) · **B** tempered SMC with HMC moves (marginal
likelihood, multimodality, may use the GPU by batching particles — unmeasured) · **C** bridge sampling
from HMC draws (Bayesian model averaging over a finite candidate set of topologies, e.g. the
$\lambda$-frontier ladder) · **D** PSIS-LOO over tapes from the per-tape $\ell_z$ array (model
comparison, problem-tape flags) · **E** combinatorial SMC for topology (prior proposals exact under the
coalescent-point-process view of the BD-sampling prior) · **F** HMC-within-Gibbs with MH topology moves
(BEAST's hybrid; closest prior art).
⚠ **None of them fixes A5/A8 overconfidence** (posterior too narrow because tapes share cell factors);
that needs generalised Bayes ($\eta<1$, calibrated) or a cell-factor model. A tape bootstrap misses it too.
⚠ **Corrected same day:** most of our "discrete" questions do NOT need a marginal likelihood — one vs
two founders is the posterior probability of liver monophyly under any topology-moving sampler;
rung 1 vs 2 and $\Lambda_{\rm pre}$ are nested continuous parameters. Evidence is needed only for
non-nested comparisons or to weight a fixed candidate set of topologies.

**Justin's steer (2026-10-12): get results quickly on the three dated clones while investing in the
robust pipeline; plain MCMC acceptable even if slow.** Recommendation recorded (§G.4.7): the quickest
route is **fixed-topology NUTS** (NumPyro/BlackJAX on the engine's JAX log-density, automatic tuning)
— *less* code than hand-built random-walk MH, which needs BEAST-style operators for the ridges. What
plain MCMC *with topology moves* adds that fixed-topology HMC cannot is **clade support** on the liver
clade — the reviewers' likely question; that is custom code under either sampler (F, or WLB).

**⚠ Blockers for the quick route — none are about the sampler. Each needs resolving before a Park run:**
1. **$\Lambda_{\rm pre}$ is fixed at 0 in the engine**, but on Park the clone founder (day-3 bottleneck)
   already carried $E(3)=1.21$ edits/tape, ~25% of realised depth (§H.9.6). Dating with it at 0 biases
   every node time. Small engine change: extra editing amount on the stem with a prior on $[0,1.21]$.
2. **Which cells form each tree is not pinned.** The record holds three inconsistent sets: "194–249
   tips" (root CLAUDE.md, this file §2, log session 24); "153–229 tips" (§H.9.12, GCATTAGCGA-M2 = 153
   tumour cells); Justin's **153 / 208 / 229**. Barcoded cells in the delivered table (all samples, before
   the edit-table intersection, the ≥20-tape filter and any tumour-cell annotation): GCATTAGCGA-M2 **221**,
   GCATTAGCGA-M3 **373**, TTTGGAAACC-M3 **240**. A cheap probe can reconcile; the mapping of 208/229 to
   clones is unconfirmed.
3. **Park's published trees are not on disk** (searched `/data1/choij10/justin`, 2026-10-12). Fixed
   topology needs either their trees (ask Jihye Park) or our own starting tree (NJ on prefix distance;
   our tree search is not built).
4. **Parameter transforms + log-Jacobians** for every free non-time parameter are not written (§G.4.3),
   and the per-clone free/fixed table for Park is undecided — with ~200 cells, per-tape $\beta_z$ (166)
   and per-cell $\alpha_c$ may be weakly identified against silencing; priors needed.
5. **Calibration gate:** run the identical sampler on a simulated ~200-tip clone with a known
   dissemination day first (build-queue item 3) — same code, tells us whether intervals are honest.
6. **Cost:** ~0.5 s per gradient at $k$=166 (assumed linear in $k$ from the measured 0.094 s at $k$=30)
   ⇒ ~18 h per NUTS chain by arithmetic; chains run in parallel on separate cores. Level-batched
   pruning would cut this.

**Addendum (2026-10-12, later the same session):** Justin — posteriors should ultimately include
topology ⇒ **HMC-within-Gibbs** (one NUTS transition on $(\mathbf h,\theta)$ given $\tau$, then $K$ MH
topology moves given $(\mathbf h,\theta)$). Mechanics, make-or-break points, cost, and the §3.1
estimand correction: `notes/sciphy_notes.md` **§G.4.9**. New engineering items it implies: partial
re-pruning for topology moves; a check that the tree prior's normaliser is topology-independent.

**Addendum 2 (2026-10-13): HMC deep dive (Betancourt 2017), implications for building the sampler.**
Records: `notes/sciphy_notes.md` §G.4.10–G.4.16. None approved for building; each returns as a proposal.
- **Reporting (§G.4.10, rules proposed, awaiting Justin):** clade probabilities; posterior medians and
  equal-tailed intervals for dates (not HPD — coordinate-dependent); every derived quantity computed per
  draw; the point tree labelled "mode per unit calendar height"; MAP-vs-median gap reported as a diagnostic.
- **Run diagnostics to build in (§G.4.13–14):** ≥4 chains from dispersed starts incl. one- AND
  two-founder trees; split $\hat R$ (≤1.01) on every reported quantity, the log-posterior and the
  liver-monophyly indicator; bulk and tail ESS per quantity; switch count of the monophyly indicator;
  MAP-start chains must show the log-posterior falling ≈$D/2$ nats in warm-up; divergences (continuous
  block only).
- **Parameterisation candidates (§G.4.14, unverified):** sample $\log\Gamma_T$ (the V5 boundary curvature at
  $\Gamma_T=0$); non-centred form for any fitted spread ($r_z$, $\alpha_c$).
- **Justification wording (§G.4.15):** joint random-walk proposals cost O(D) per independent draw and
  O(k²) along elongated directions; HMC ≈117× fewer evaluations / ≈50× wall-clock at $D$=400 on an
  ideal Gaussian with our gradient/likelihood cost ratio (2.4). ⚠ Not "50× faster than BEAST" (BEAST uses
  one-node operators with partial recomputation); ⚠ the topology block is untouched by this argument.
- Teaching figures and probes: `src/07`–`11`, `figures/fig_coord_*`, `fig_volume_*`, `fig_funnel_pathology.png`.

---

## 8. IMPLEMENTATION HANDOFF (2026-10-20) — read this first in the implementation chat

**Where things stand.** The engine (`src/02_engine.py`, JAX, float64, env `/data1/choij10/justin/envs/pando-jax`)
is validated: V1–V4 exact, V6 = SciPhy's own Java likelihood to 1.4e-15, V7 PASS, V8 PASS (README Sessions 22,
25). V5′ (formal finite-difference ladder over all gradient entries) is still open, but the one failing entry is
explained — `src/14_probe_grad_ladder.py` / `results/v5_ladder.json` show finite differences converging on the
autodiff value. Sampler design and an HMC deep dive with Justin are complete: `notes/sciphy_notes.md` **§G.4**
(roles §G.4.5–8, HMC-within-Gibbs §G.4.9/§G.4.25, reporting §G.4.10, run rules §G.4.13, candidate pinches
§G.4.14, mass matrix §G.4.27, NUTS §G.4.28–33, step size §G.4.35, **dashboard §G.4.36**). No sampler code exists yet.

**Engine API the sampler will wrap** (`02_engine.py` docstring): `prepare(parent, n, D, sym, Y, N)` → `Data`
(topology and reads as arrays — a new topology never recompiles); `make_loglik(N, rate_knots, comp_knots,
sil_knots)` → `loglik(t, prm, data)` = per-tape nats, shape (k,); `times_from_x(x, data)` (ratio transform, x
has one entry per internal node in id order); `log_jacobian(x, data)`; `log_tree_prior(t, b, delta, rho, data)`
(iid conditioned branching heights, up to an n-only constant); `make_objective(loglik)` →
`J(x, prm, data, tree, sample)` = Σ ℓ_z + log tree prior [+ log Jacobian of x when `sample=True`]. `prm` keys:
`Lam_T, r, m, rate_levels, Gam_T, sil_levels, logxi, alpha, beta`. **Parameter priors and the
transforms/log-Jacobians for every free non-time parameter are NOT in the engine — the caller adds them.**
Timing (README Session 22, k = 30, one CPU core): n = 210 likelihood 0.039 s, gradient 0.094 s; gradient cost
super-linear at large n (level-batched pruning not built); GPU slower than CPU at these sizes.

**The first deliverable is a PROPOSAL, not code** (root CLAUDE.md approval gate; four parts, < ~25 lines,
mock output + reading rule). Agreed direction (Justin, 2026-10-12/20): an **interpretable toy** before anything
Park-calibrated —
1. one **simulated** ~200-cell clone from the simulator library (rung-2 data, known tree, known parameters,
   $\Lambda_{\rm pre}=0$ as in the simulator — so the engine's $\Lambda_{\rm pre}=0$ is not a blocker for the toy);
2. **fixed, true topology**; NUTS on $q=(x,\tilde\theta)$ with a small free set first (node coordinates +
   $\log\Lambda_T$, maybe $\log\Gamma_T$), everything else fixed at truth, then free more blocks one at a time;
3. **BlackJAX** (decided 2026-10-20, notes §G.4.37; env `/data1/choij10/justin/envs/pando-hmc`) with the engine's J as the potential (`sample=True` + the caller's transforms/priors);
   target acceptance 0.8; ≥ 4 chains from dispersed starts; warm-up adapts ε and $M$ then freezes;
   initial $M$ from the Laplace Hessian at the MAP is the planned improvement (method A, §G.4.5);
4. the **§G.4.36 dashboard** for every run (divergences, E-BFMI, tree depth, adapted ε and $M$, acceptance, split
   $\hat R$, bulk/tail ESS, the D/2 warm-up drop from a MAP start), plus **truth-vs-posterior** checks
   (true node dates and parameters inside equal-tailed intervals);
5. **failures provoked on purpose**, so each diagnostic is seen firing on a known cause: $\bar H\approx0$ (the
   $\Gamma_T$ boundary curvature — divergences expected; compare sampling $\Gamma_T$ vs $\log\Gamma_T$), a broad
   prior on a weakly identified parameter (E-BFMI), diagonal vs dense $M$ on the rate–time ridge (tree depth).
Then: coverage over replicate simulated clones (SBC-style), the dating study (§5 item 3), topology moves
(HMC-within-Gibbs), and only then Park.

**Do not:** fix the trajectory length (periodicity trap, §G.4.27); adapt ε or $M$ during sampling; report HPD
intervals or summarise-then-transform (§G.4.10 — report clade probabilities, medians and equal-tailed intervals
computed per draw); quote a posterior SD as if it were MCMC error (§G.4.13); dismiss a few divergences (3 of
6,000 hid a 2.4× bias on the funnel, §G.4.36); patch the sampler around a geometry problem — reparameterise.

**Still blocking anything Park-calibrated** (not the toy): $\Lambda_{\rm pre}$ fixed at 0 in the engine (Park's
founder carried ≈1.21 edits/tape, §H.9.6); the dated clones' cell sets unreconciled (194–249 / 153–229 / Justin's
153, 208, 229); Park's trees not on disk; the per-clone free/fixed table (per-tape β_z and per-cell α_c may be
weakly identified in a ~200-cell clone); the joint editing/dropout fit (§5 item 7).

**Working with Justin on this.** He followed the HMC deep dive closely and wants to understand what the code does
and read its diagnostics himself. Explain in his images — a particle on the −log-posterior landscape, a swing
(catch-and-relaunch, a photo at a random moment), carts on springs for the mass matrix; not satellites — and in
Betancourt's notation (§G.4.1). Teaching figures he has seen: `figures/fig_coord_*`, `fig_volume_*`,
`fig_funnel_pathology.png`, `fig_hmc_*` (`src/07`–`22`). He values a small figure after each concept, numbers
checked by quick probes before being quoted, and corrections flagged rather than buried.

## 9. PROPOSAL (2026-10-21) — the likelihood's shape, parameter by parameter (awaiting Justin's go)

**Question.** Does each parameter sit in the situation derived in notes §G.4.44 (pinned / shelf / exact symmetry / trade)?
What changes: a confirmed shelf gets a designed, reported prior; a confirmed pinned parameter gets a default weak one; any
mismatch overturns that row of §G.4.44 before the toy's priors are fixed.
**Math.** $\ell(\phi,\psi)=\sum_z\ell_z$ (nats; no prior, no Jacobian), $\phi$ = the profiled quantity in its *sampled* coordinate
($\log\Lambda_T$, $\log\Gamma_T$, $\log r_z$, $\alpha_c$, $\beta_z$), $\psi$ = all other free quantities (209 $x_v$, $\log\Lambda_T$, $\log\Gamma_T$, 30 $\log r_z$,
210 $\alpha_c$, 30 $\beta_z$ — 481 dims; constraints mean$\log r$=0, mean $\alpha$=0; $W$, $\xi$, $m$, silencing shape at truth).
Profile drop $P(\phi)=\max_\psi\ell(\phi,\psi)-\max_{\phi,\psi}\ell$; slice drop $S(\phi)=\ell(\phi,\psi_{\rm true})-\max_\phi\ell(\phi,\psi_{\rm true})$, nats, ≤0.
Null for "pinned": none needed — a shape classification; the 1.92-nat line is the one-parameter 95% likelihood interval.
Plus three symmetry profiles, constraints removed: common shift of $\alpha$ vs $\beta$; $\Lambda_T$ with mean $\log r$ free; the $W$ level
ratio (2 levels) with heights free. Predicted $P\equiv0$ (to optimiser tolerance). Heights: slices only (3 nodes: early/mid/late).
**Data.** One library tree $n$=210, $\rho$=0.1, $\theta$=0.3, Park-like panel, 2 × 2: $\Lambda_T\in\{2.9,5.5\}$ × $\bar H\in\{0,0.10\}$. Grid 21
points per $\phi$, spanning ±3 prior SD of §G.4.41 (Λ: 0.9–18; Γ: 0.003–1.2, extended to 1e-5 at $\bar H$=0); $r_z$ for 3 tapes
(fastest / median / slowest true speed), $\alpha_c$ 2 cells (most-missing / median), $\beta_z$ 2 tapes; ±3 log units about truth.
**Could be wrong.** Defeated: under-maximisation (forward and backward warm-started sweeps, keep the max, flag disagreement
>0.1 nats; at truth the optimum must reach ≥ $\ell$(truth)); dataset dependence of shelves (the 2 × 2). Not defeated: **profile ≠
marginal** — maximising 210 per-cell $\alpha_c$ fitted from 30 entries each overfits (Neyman–Scott), so widths are not posterior
widths; a level direction stays level, so the *class* survives, the numbers do not. One tree, $k$=30: classes, not Park
magnitudes. **Abandon** if sweeps disagree by >0.5 nats at >10% of grid points, or the truth check fails ⇒ re-propose.
**Output.** Fig: one panel per $\phi$ × dataset; $x$ = sampled coordinate, $y$ = drop (nats, 0 to −10); solid $P$, dashed $S$, line
at −1.92, tick at truth, the §G.4.41 log prior (dotted, rescaled). Table (one row per $\phi$ × dataset, 48 rows), columns:
`class` | `P at left end (nats)` | `P at right end (nats)` | `95% width (sampled units)` | `prior SD` | `width / prior SD`.
**Reading rule.** End drop > −0.5 nats on a side ⇒ shelf there (the prior sets that tail); < −1.92 both sides ⇒ pinned;
$|P|<10^{-4}$ across the grid ⇒ exact symmetry; $S<-1.92$ while $P>-0.5$ ⇒ trade. width/prior SD < 0.2 ⇒ prior negligible;
> 1 ⇒ prior dominates; between ⇒ report sensitivity.
**Cost.** ≈ 2,000 L-BFGS fits × ~30–60 s (0.094 s/gradient, ~300–600 gradients, warm-started) ≈ 20–30 core-h; array of ~48
one-core tasks on `-p cpu` (not `lesliec`), ~30–60 min each. `src/24_profile_shapes.py` + submit script + `src/25_fig_profiles.py`.
**GO 2026-10-21 (Justin, full version). Launched as array `1577097` (48 tasks, `-p cpu`, `src/24_submit_profiles.sh`).**
⚠ **Change made after the smoke test, before any real run (disclosed):** on the $n$=25 smoke tree the right→left Γ sweep
ended 93–180 nats below the left→right one at small $\Gamma_T$ — a warm start from heavy silencing carries the dropout logits
into the flat tail of the sigmoid (vanishing gradients), not a second optimum. Added **start C** (each grid point fitted
afresh from the full fit); profile = max of A, B, C. C matched the best value at every smoke point. The abandon rule is
re-stated as **best minus second-best of the three > 0.5 nats at > 10% of points**; the original |A−B| rule is still
reported. Also: out-of-support trial steps return a large finite value so L-BFGS-B backtracks (it previously stopped at the
start point after one iteration). Decorations are regenerated with the library generator (`03`'s `simulate`, one seed for
all four datasets), not read from the stored library files.

## 10. PROPOSAL (2026-10-22) — the toy: fixed-topology NUTS on one simulated clone (awaiting Justin's go)

Priors and parameterisations decided in session 27: notes §G.4.41–§G.4.52. Topology moves, free $W$, free $(r,c)$ and SBC are
LATER proposals.
**1. Question.** On data where everything is known, does fixed-topology NUTS sample the posterior we wrote down, and does each
diagnostic fire on its known cause? Pass ⇒ the continuous block is the base for HMC-within-Gibbs and the dating study; fail ⇒
change the parameterisation before building on it. Machinery only; no evidence about Park.
**2. Target** (all priors on the sampled coordinate; Jacobians listed). Position $q$: $x$ (209), $u_\Lambda=\log\Lambda_T$, $\eta_z$ (30),
$u_{\sigma_r}$, $u_\Gamma=\log\Gamma_T$, $\mu$, $\eta^{\alpha}_c$ (210), $u_{\sigma_\alpha}$, $\zeta_z$ (30), $u_{\sigma_\beta}$ — 485 dims at stage D. Derived:
$r_z=e^{\sigma_r\eta_z}$ ($\Lambda_T$ = median tape), $\pi_{cz}=\sigma(\mu+\sigma_\alpha\eta^\alpha_c+\sigma_\beta\zeta_z)$, $t=t(x)$.
$$\log\pi=\textstyle\sum_z\ell_z+\sum_v\log\tilde p_1(h_v;r,c)+\sum_v[\log h_{\rm pa}+\log\sigma(x_v)+\log(1-\sigma(x_v))]
-\frac{(u_\Lambda-\log4)^2}{2(0.5)^2}-\frac{\sum\eta_z^2}{2}-\frac{(u_{\sigma_r}-\log0.35)^2}{2(0.5)^2}$$
$$\qquad-\frac{e^{u_\Gamma}}{0.1}+u_\Gamma-\frac{\mu^2}{2(1.5)^2}-\frac{\sum\eta^{\alpha2}}{2}-\frac{e^{u_{\sigma_\alpha}}}{0.5}+u_{\sigma_\alpha}-\frac{\sum\zeta^2}{2}-\frac{(u_{\sigma_\beta}-\log1)^2}{2(0.5)^2}+{\rm const}.$$
Fixed at truth: topology; $r$=7.65, $c$=0.143 (T1); $W$, silencing shape constant; $\xi$; $m=1$; $\Lambda_{\rm pre}=0$.
**Stages** (one free block added at a time): A $x$ · B + $\Lambda_T$, tape speeds · C + $\Gamma_T$ · D + dropout (full).
**Data.** The profile run's library tree ($n$=210, $\rho$=0.1, $\theta$=0.3, $k$=30, Park-like panel), $\Lambda_T$=5.5, two clones:
$\bar H$=0.10 and **$\bar H$=0 (the shelf test, decided)**. ⚠ Truth for comparison uses invariant quantities (per-tape absolute rates
$\Lambda_Tr_z$; per-entry logits; $\Gamma_T$; node times) because the simulator uses mean-1 speeds and un-centred offsets.
**3. Checks.** C1 likelihood off vs an exact sampler (heights: iid $G^{-1}$ draws on a uniform linear extension of $\tau$;
parameters: their closed-form priors) — per quantity $z=(\bar q_{\rm NUTS}-\bar q_{\rm exact})/\sqrt{{\rm MCSE}^2+{\rm SE}^2}$, mean and
variance; PASS worst $|z|\le3.5$. C2 dashboard (§G.4.36): 4 dispersed chains + 1 from the mode; divergences (any is a finding);
E-BFMI ≥ 0.3; tree-depth saturation < 1%; acceptance ≈ 0.8; split $\hat R\le1.01$ and bulk/tail ESS ≥ 400 on every reported quantity
and $\log\pi$; the mode-start chain must drop ≈ $D/2\pm\sqrt{D/2}$ nats in warm-up. C3 truth vs posterior (weak, one dataset):
fraction of the 209 true node times inside their 95% intervals (expect ≈0.95; correlated), each parameter in or out.
C4 shelf clone: $\bar H$ posterior median and 95% upper bound vs the data edge; contraction of $\Gamma_T$.
**Provoked failures** (small extra runs): drop the $x$ Jacobian (C1 must fail, dashboard stay green); centred instead of
non-centred $\sigma_\alpha$ (divergences expected); diagonal vs dense mass matrix at stage B (tree depth / ESS on $\Lambda_T$).
**4. Could be wrong.** Defeated: wiring and Jacobians (C1); geometry (C2). Not defeated: one dataset ⇒ no calibration claim
(SBC next); mild misspecification (simulator's tape panel is a closed-locus mixture with corr($\log r$,$\beta$) −0.30; model
priors are independent lognormals); intervals are conditional on the fixed $W$, $\xi$, $(r,c)$, topology ⇒ narrower than a
real analysis's. ⚠ Watch: the profile maximum of $\Lambda_T$ sat 8% above truth at 5.5 — the posterior will show whether that
was maximisation bias. **Abandon** if C1 fails twice (stop and find the bug), or divergences persist at target acceptance 0.95
(reparameterise and re-propose; never patch the sampler).
**5. Output (mock; reading rule above each).** Dashboard table, one row per stage × clone × check:
`stage | clone | D | div | E-BFMI min | depth-sat % | accept | max R̂ | min bulk ESS | min tail ESS | D/2 drop (nats, expect) | C1 worst |z| | C3 cover`
e.g. `D | Hbar0.10 | 485 | 0 | 0.71 | 0.0 | 0.81 | 1.004 | 612 | 455 | 238 (243±16) | 2.9 | 0.94`. Figures: C1 quantile plots
(3 nodes + each parameter); posterior vs truth for node times (209 intervals, ordered by true time); per-parameter
prior-vs-posterior with truth; the shelf clone's $\bar H$ posterior over its prior; traces + energy histograms.
**Deliverables:** `src/28_sampler.py` (target with plug-in priors, BlackJAX warm-up/NUTS, dashboard record),
`src/29_exact_prior.py`, `src/30_toy.py` + submit script, `src/31_toy_report.py`. **Cost (arithmetic):** gradient ≈0.1 s;
2,000 transitions × 2⁵–2⁷ leapfrog steps ⇒ 1.8–7 h per chain; 5 chains × 4 stages × 2 clones = 40 chains + ~10 provoked
⇒ 90–350 core-h, one core per chain on `-p cpu`, wall-clock ≲ 1 day in parallel. C1 minutes.
**GO 2026-10-22 (Justin): proceed as described; asked for results by morning, more parallelism.** Built `src/28_sampler.py`
(target, priors, starts, BlackJAX run with a checkpoint every 100 draws), `src/29_exact_prior.py`, `src/30_toy.py` +
`30_submit_toy.sh`, `src/31_toy_report.py` (works on partial draws). Smoke-tested on an $n$=25 tree. **Launched as array
`1957049`: 56 one-chain tasks, `-p cpu -c 2 --mem 8G -t 18h`.** Raw draws in `results/toy/` (gitignored); summary
`results/toy_summary.json`. **C1 PASS (2026-10-22): worst |z| 2.83 of 436 tests (209 heights + 9 parameter coordinates ×
mean, 2nd moment; 4 chains × 4,000 draws vs 20,000 exact draws), 0 divergences.**
**C1 provoked (Jacobian dropped) FAILS as required:** worst |z| 609 (a node height's 2nd moment), 207 of 436 tests beyond 3.5.
⚠ My prediction "dashboard stays green" was **partly wrong**: these chains also had **54 divergences** — without the Jacobian
the density in $x$ is nearly flat toward $|x|\to\infty$ (§G.4.38), and the particle runs into the extremes. So this error is
not silent here; it would be silent only where the dropped term is smooth and bounded.
**Main runs (2026-10-23 morning; README "Session 27 (cont.) — the toy").** Stages A–C complete in both clones, stage D complete
for both clones (the last chain finished 2026-10-23 01:22); dense-mass runs still in warm-up after 2 h.
**Zero divergences in all 44 likelihood-on chains** (40 main + 4 centred). E-BFMI min 0.68; depth saturation 0%; acceptance
0.87–0.92 (target 0.8; above target is benign); 15–36 leapfrog steps per draw. C3: 96–98% of the 209 true node heights inside
their 95% intervals; every scalar truth inside its interval. **By the pre-registered rules:**
- **Stage A: PASS on every check** incl. the D/2 drop (110 vs 104.5 ± 10 nats, +0.6 SD).
- **Stages B, C: PASS except the D/2 drop**, +1.5 to +1.75 SD above $D/2$.
- **Stage D: FAIL by rule on one quantity, $\mu$** ($\bar H$=0, complete: split $\hat R$ 1.013 > 1.01, bulk ESS 308 < 400;
  $\bar H$=0.10, complete: 1.014 / 526 — passes ESS, fails $\hat R$). D/2 drop **+8 SD** (370 / 367 nats vs 242.5 ± 16).
⚠⚠ **Both failures are diagnosed, and neither is a sampler defect — but both are check-set or parameterisation findings, not
passes.** (1) **The D/2 rule's premise is false in non-centred hierarchical blocks** (notes §G.4.54). Probe (L-BFGS mode, `src/33_mode_probe.py`):
at the joint mode $\sigma_r$=1.13, $\sigma_\alpha$=4.40, $\sigma_\beta$=3.50 vs posterior medians 0.32 / 0.63 / 1.36, with
$\sum\eta^{\alpha2}$=7.8 over 210 cells (typical ≈ 210). The non-centred mode is the **un-pooled fit**: $\eta\to0$ with $\sigma$
inflated to compensate, a point no draw comes near (best draw 294 nats below it). The excess appears exactly when a hierarchical
block is added (A +0.6 SD → B +1.7 → D +8), and all five chains, the mode-start one included, agree on mean $\log\pi$ to ≤1.6 nats.
(2) **The slow direction is the hyper-level of a data-pinned tape block**: bulk ESS (5 × 1,000 draws, $\bar H$=0) $\mu$ 308,
$\Lambda_T$ 649, $\sigma_\beta$ 748, against 2,500–9,700 for every identified quantity (mean logit 5,956; gauge-fixed cell and tape
effects ≥ 5,086; $\sigma_\alpha$ 2,524; $\bar H$ 5,029). Moving $\mu$ (or $\Lambda_T$) with 30 pinned $\beta_z$ ($r_z$) requires
moving all 30 $\zeta_z$ ($\eta_z$) together — a direction a diagonal metric cannot follow.
⚠ **My prediction "centred $\sigma_\alpha$ ⇒ divergences" was WRONG**: 0 divergences, $\mu$ ESS 286 (same as non-centred). The funnel
neck is never visited because $\sigma_\alpha$'s posterior is [0.53, 0.74], far from 0 ⇒ **that provoked test had no teeth at this
truth**; it needs $\sigma_\alpha\approx0$ or few cells. And it centred the wrong block for the $\mu$ problem — the cells are weakly
identified (non-centred is right), the **tapes** are pinned (centred is right).
⚠ **C4 metric miscalibrated** (mine): log-$\Gamma_T$ SD contraction 0.95–0.96 says "no contraction", yet the shelf posterior's
95% bound (0.85–0.89%) is 29× below the prior's (25.9%). On a shelf the posterior's left tail keeps the prior's shape in log
coordinates; the location moves, the width does not. Read C4 by the bound, not the SD.
**C4:** shelf clone $\bar H$ median 0.21–0.23%, 95% upper 0.85–0.89% (prior Beta(1,10): 6.7% / 25.9%; profile data edge 0.47% at
−1.92 nats). Bound ~1.9× the profile edge; q95/median 3.9 vs 4.3 for an exponentially falling likelihood — consistent with a
linear-in-$\Gamma$ log-likelihood (not verified). Silencing clone: $\bar H$ 7.8% [5.1, 10.4], truth 10.0%.
**Watch item answered:** geometric-mean per-tape rate 5.12 [4.81, 5.44] vs truth 4.995 (+2.5%, inside); the profile's +8% does not
reappear at that size.
**Not acted on — each needs Justin's call:** (a) amend the D/2 check (apply it to the non-hierarchical block, or replace it with
"mode-start chain settles at the dispersed chains' mean $\log\pi$"); (b) **centre the tape blocks** ($\beta_z$, $\log r_z$) and keep
cells non-centred, re-run stage D — the prediction is $\mu$/$\Lambda_T$ ESS rises several-fold; (c) a provoked-funnel run with
$\sigma_\alpha^{\rm true}$=0. Figures (`src/32_toy_figures.py`): `fig_toy_c1`, `fig_toy_heights`, `fig_toy_params`, `fig_toy_shelf`,
`fig_toy_traces`.
**Dense mass matrix (provoked, stage B), 2026-10-23 10:20:** 1 of 4 chains complete — 0 divergences, ~30 leapfrog steps per draw and
step 0.25 (diagonal: ~30 steps, 0.17), but **39,041 s wall-clock vs ~6,100 s** for the diagonal chains. The sampling phase costs the
same per draw, so the extra ~9 h is in warm-up (inferred; warm-up step counts are not recorded) — plausibly a poorly estimated
241×241 matrix in the early adaptation windows forcing long trajectories. The other 3 chains had no checkpoint after 11.5 h; limit 18 h.

## 11. PROPOSAL (2026-10-23) — the topology toy: HMC-within-Gibbs at k = 30 (awaiting Justin's go)

**1. Question.** On the toy clone, how many Gibbs iterations does topology need to mix, from a correct, a nearby-wrong and a
random start? ⇒ sets whether the Park-scale run (k ≈ 166) is an overnight job, needs engine speed-ups, or needs better moves.
**2. Math.** Topology $\mathcal T$ (script, to avoid the editing-time $\tau$ of §G.4.50); heights $h$; parameters $\theta$. Target
$\pi(\mathcal T,h,\theta\mid D)\propto\mathcal L(D\mid\mathcal T,h,\theta)\prod_v\tilde p_1(h_v)\,p(\theta)$; the tree prior is uniform over ranked
labelled topologies given $h$ (CPP), i.e. Yule–Harding marginally. One iteration = one NUTS transition of $(x,\theta)$ given
$\mathcal T$ (§10's target, frozen step size and mass matrix from 1,000 warm-up at the start tree) + $K$=20 MH moves on $\mathcal T$
with $h,\theta$ fixed (10 narrow exchange, Hastings ratio = eligible-node count before/after; 10 wide exchange, symmetric).
At fixed $h$ the tree prior and $p(\theta)$ cancel, so $\log a=\ell(\mathcal T')-\ell(\mathcal T)+\log(\text{Hastings})$ — stated in $h$,
so the $x$-Jacobian does not enter. **RF** = rooted Robinson–Foulds distance to the true tree: clades in one tree and not the other,
0 = identical, max 416 at $n$=210. **ASDSF** = mean over clades (frequency ≥ 0.1 in any chain) of the SD of clade frequency across
chains; < 0.01 converged, < 0.05 acceptable (MrBayes convention). **Burn-in** = first iteration after which a chain's RF stays
inside the central 95% of the truth-start chains' second halves. Engine change: an explicit post-order array replaces the
"children have smaller ids" assumption (pruning, ratio transform, `prepare`).
**Runs** (clone $\bar H$=0.10, $n$=210, $k$=30; 12 h cap, checkpoint every 100 iterations; `-p cpu`, 2 cores, 8 G):
T-C1 likelihood off, stage D + $\mathcal T$, 4 chains × 4,000 iterations · T-A heights + $\mathcal T$ · T-D all 485 continuous + $\mathcal T$;
T-A and T-D each 6 chains: 2 from the true tree, 2 perturbed (truth + 20 random wide exchanges), 2 random (a prior draw).
**3. Could be wrong.** Defeated: move/Hastings bugs (T-C1 against closed forms: smaller root-split side ~ $2/(n-1)$ on 1…104,
$1/(n-1)$ at 105; sorted branching heights vs exact iid draws, |z| ≤ 3.5); relabelling bugs (log π invariant to permuting node
ids, ≤ 1e-10); dependence on a true start (perturbed and random starts). Not defeated: **k=30 understates k=166** (sharper
landscape ⇒ slower mixing) ⇒ the projection is a **lower bound**; one dataset; the mass matrix is adapted on the start tree.
**Abandon:** T-C1 fails twice (bug); divergences persisting once topology moves start (re-propose; no patching).
**4. Output.** Reading rule: mixes at k=30 ⇔ ASDSF < 0.01 between truth-start and perturbed-start chains AND perturbed burn-in
≤ 25% of the run. Acceptance < 1% for a move type ⇒ that move is useless here. Random starts failing to reach the band ⇒ an
initial tree is required (expected). Projected k=166 hours = iterations to mix × s/iteration × 5.5 (linear-in-k, unmeasured):
≤ 24 h ⇒ overnight-feasible; 1–4 days ⇒ needs engine speed-ups; > 4 days ⇒ better moves before Park.
`config | start | chains | iters in 12 h | s/iter | accept narrow/wide % | RF start → end (of 416) | burn-in iters | ESS(RF) | ASDSF | proj. h @ k=166`
e.g. `T-D | perturbed | 2 | 9,800 | 4.4 | 6 / 0.8 | 38 → 12 | 1,900 | 210 | 0.008 | 34`. Figures: RF-to-truth traces (log iterations,
coloured by start, stationary band shaded); clade-frequency scatter, chain against chain. Plus T-C1 pass/fail line.
**Cost.** Build + checks ~2–3 h; runs 12 h wall-clock (16 tasks in parallel); report ~1 h ⇒ inside the 20 h window.

**⇒ REVISED 2026-10-23 (Justin: no real Park data; results within ~20 h) — the parallel plan, awaiting go.** Same target, moves,
metrics and correctness checks as above (T-C1; relabelling invariance), and all of §11's reading rules, with three changes:
(i) **k=30 toy cut to T-D only, 4 h cap** (6 chains: 2 truth, 2 perturbed, 2 random) — the early warning, readable ~7 h in.
(ii) **Park-scale simulated clone instead of the ×5.5 extrapolation:** same library tree ($n$=210, $\rho$=0.1, $\theta$=0.3), same generator
and settings, **$k$=166**, $\Lambda_T$=5.5, $\bar H$=0.10; stage D + $\mathcal T$; 6 chains (2 truth, 2 perturbed, 2 random); 14 h cap; `-p cpu`,
2 cores, 16 G. Chains from Park's parsimony tree are **added** once the parsimony proposal is approved (no change to these chains).
(iii) No T-A. Reading rule for k=166 is direct: perturbed chains inside the truth-start band AND ASDSF < 0.05 within 14 h ⇒ Park scale
is overnight-feasible from a good start tree; otherwise report RF trajectories and the iterations still needed (≈ remaining RF
distance ÷ observed RF decline per iteration — a rough extrapolation, labelled as such). Mock row:
`k=166 | perturbed | 2 | 1,900 | 26 | 4 / 0.3 | 41 → 15 | 1,200 | 80 | 0.03 | (measured)`.
**Timeline:** build + checks ~2–3 h; launch both; k=30 read at ~7 h, k=166 report at ~18 h.
**GO 2026-10-23 (Justin): k = 30 only; the k = 166 run is ON HOLD (Justin wants to think about it first).** Built
`src/34_topology.py` (moves, order-aware `prepare_ordered`, Gibbs loop), `src/35_topo_toy.py` + `35_submit_topo.sh`.
**Checks before launch (`--check`):** log π identical (0.00 nats) under the standard build, the order-aware build and 5 random
permutations of internal ids; 2,000 proposals all valid trees. Smoke ($n$=25): perturbed start RF 40 → 0 in 60 iterations, 0
divergences; ⚠ **random start: RF 46 → 0 but 15 divergences in 60 iterations** (50-step warm-up on a random tree) — the
named risk (mass matrix adapted on the start tree); watched in the real runs under the abandon rule. ⚑ Disclosed change: T-D
runs until 11 h of wall-clock (12 h limit) rather than stopping at 4 h — the pre-registered read is still at ~4 h of sampling;
longer chains add data and cost no decision time now that k = 166 is on hold. **Launched:** T-C1 array `2126242` (tasks 0–3),
T-D array `2126243` (tasks 4–9), `-p cpu -c 2 --mem 8G`. Raw output `results/topo_toy/` (gitignored).
**T-C1 PASS (2026-10-23, `src/36_topo_report.py`):** with the likelihood off, HMC-within-Gibbs with topology moves reproduces
the exact prior — worst |z| 3.07 (pass ≤ 3.5) over 438 tests (root-split smaller side vs its closed form: z −0.86 / −1.05 on
mean / 2nd moment; the 209 sorted branching heights vs 20,000 exact iid draws; the 9 parameter coordinates), 0 divergences;
4 chains × 3,600 iterations after dropping 10%. Move acceptance with the likelihood off: narrow 99.9% (Hastings ratio only),
wide 50.1% (= the share of wide proposals that are valid trees). ⇒ moves, Hastings ratios, order-aware data build and the
Gibbs glue are correct.

## 12. PROPOSAL (2026-10-23) — migration-count benchmark: Park's parsimony vs our posterior on simulated metastases (awaiting go)

**1. Question.** On Park-like simulated clones with 1, 2 or 3 lung→liver migrations, early or late, how often does Park's
pipeline report the right number of seedings, and where it fails does our posterior put its mass on the right number? ⇒ whether
our method adds anything on the single-founder question, and on which kinds of clone. Decisions (Justin, 2026-10-23): both
generators; 1/2/3 migrations incl. early and late; detectable liver clades only; no separation sweep, no reseeding; **no
decision rule for ours — the full posterior distribution**; a large parsimony grid, a small grid for ours, later runs of ours
targeted at parsimony's failures.
**2. Design.** *Clock.* Clone founder = day-3 bottleneck ($t$=0), harvest day 45 ($t$=1), $t=(d-3)/42$; migrations only after
transplant (day 10, $t$=0.17). **Early** = day 12–20 ($t$ 0.21–0.40), **late** = day 31–40 ($t$ 0.67–0.88), uniform within window.
*Timing patterns* (9): $m$=1: E, L · $m$=2: EE, EL, LL · $m$=3: EEE, EEL, ELL, LLL.
*Generator (a), neutral painting.* A library tree; for each migration pick uniformly a lineage of the reconstructed tree alive
at $t_j$ (not inside an earlier liver clade), label all its sampled descendants liver; redraw until every liver clade has
≥ 5 cells ("detectable"). Our tree prior stays correctly specified. *Generator (b), grafted metastasis.* Lung = a library tree;
each liver clade = a separate library tree of $n_L$ tips rescaled onto $[t_j,1]$ and grafted on a lung branch alive at $t_j$.
Growth/capture of metastases are unknown, so (b) brackets them with the library's capture extremes for the liver subtree,
$\rho_L\in\{0.0005,0.25\}$ (which set how early in the metastasis's life its sampled cells coalesce), and $n_L\in\{20,60\}$ —
large *late* clades, which (a) cannot make. Our single-process tree prior is misspecified under (b); parsimony has none.
*Shared, Park-like:* $k$=166 tapes, $N$=6, $\Lambda_T$=5.5 (toy's; mean realised depth ≈ Park's 4.9), the toy's dropout panel
(mean missing 30%, Park's own 7b header: 30–37%), $\bar H$=0.10, toy $\xi$, $\Lambda_{\rm pre}$=0, constant clock, Park's cell filter
(≥ 20 of 166 tapes recovered). Lung tree: $\theta$=0.5 (in-vitro estimate 0.46–0.60); ⚑ $\rho\in\{0.002, 0.1\}$ (mouse $\rho$ unknown).
*Truth.* Generative $m$, and $m^{\rm F}$ = Fitch's minimum number of organ changes on the true tree (what any method can recover;
$<m$ when two liver clades end up sister). Both reported.
*Park's pipeline, as published* (`github.com/choi-junhong/lung-xenograft-lineage`, cloned outside the repo): an adapter writes
`cells.tsv` (tissue = lung/liver) and `chars.csv` ("" unedited, "s1-s2-…" prefix, NA dropout/silenced); then 7b distance → 7c NJ
(R `ape`) → 7d NNI parsimony → 7f λ-frontier → 7g tape bootstrap, $B$=2,000, their automated elbow ($k_{\rm sel}$: walk out from
$k_{\min}$ while support ≥ 0.95). Skipped: 7e collision screen (needs other clones), 8a/8b dating. Their default parameters.
*Ours.* §11's sampler (stage D + topology, $r,c$ at truth), on the same simulated data. Per clone 4 chains: 2 from Park's 7d
tree, 2 from the true tree (a convergence reference: if parsimony-start and truth-start chains disagree, ASDSF > 0.05, the clone is
reported as **not converged**, not as a result). Reported per clone: posterior $P(k=j)$, $j$=1…≥4, $k$ = Fitch count of the organ
labels on each posterior tree (labels never enter the likelihood); and the **prior** $P(k=j)$ for the same labels (tree-prior draws).
*Grids.* **Parsimony:** (a) 9 patterns × 2 $\rho$ × 20 replicate trees ($n$=210) = 360; (b) 9 × 2 $\rho_L$ × 2 $n_L$ × 10 (lung $n$=133,
$\rho$=0.002) = 360 ⇒ **720 clones**. **Ours: 24 clones**, a subset of the same clones: (a) at $\rho$=0.002, 8 patterns (E, L, EE, EL,
LL, EEE, ELL, LLL) × 2 replicates = 16; (b) 8 clones ($m$ = 1 L, 2 EL, 2 LL, 3 ELL at $n_L$=60, both $\rho_L$). ≈ 30× smaller.
**3. Could be wrong.** Defeated: the same data for both methods (paired); truth defined as what is recoverable ($m^{\rm F}$);
non-convergence passed off as a result (truth-start reference). **Not defeated:** under (a) the simulator IS our model — a
structural advantage for us that (b) only partly removes; constant clock (Park's is front-loaded: 62% of edits before day 10) ⇒
late migrations are **easier here than in Park, for both methods**; $\Lambda_{\rm pre}$=0; no collision screen, ClonalBC
multiplicity or capture-in-distance confound; one organ pair. **Abandon / stop:** Park's code needs changes beyond the input
adapter to run (fidelity — stop and discuss); a pilot's per-clone cost makes 720 clones impractical (shrink replicates, say so);
our chains not converged on most clones (report mixing failure, do not read the distributions). Our grid launches **only after**
the k = 30 topology toy's read (tonight) shows no mixing or divergence failure.
**4. Output (mock).** Reading rule: $k_{\rm sel}=m^{\rm F}$ correct; $k_{\rm sel}<m^{\rm F}$ = under-count (the "single founder"
false negative when $m^{\rm F}\ge2$); $k_{\rm sel}>m^{\rm F}$ = over-count. A pattern where parsimony is correct in < 50% of clones
is a **failure region** — targets for later runs of ours.
Table A (parsimony, one row per generator × $\rho$ or $(\rho_L,n_L)$ × pattern, 36 rows):
`gen | setting | pattern | clones | m^F (median) | k_sel = m^F % | k_sel < m^F % | k_sel > m^F % | RF(7d tree, truth) median /2(n−2)`
e.g. `a | ρ 0.002 | EL | 20 | 2 | 55 | 40 | 5 | 0.31`.
Table B (paired, 24 rows): `clone | gen | pattern | m^F | k_sel | ours P(k=1) P(k=2) P(k=3) P(k≥4) | prior P(k=m^F) | ASDSF | RF 7d | mean RF ours`
e.g. `a-EL-1 | a | EL | 2 | 1 | 0.04 0.91 0.05 0.00 | 1e-5 | 0.02 | 0.28 | 0.12`. Reading rule for B (no threshold, as decided): compare
our mass on $m^{\rm F}$ with whether $k_{\rm sel}=m^{\rm F}$, per pattern; our posterior beside its prior shows what the data added.
Figures: parsimony confusion bars ($m^{\rm F}$ × $k_{\rm sel}$, by timing pattern and generator); paired panel: our posterior over $k$ per
clone with $k_{\rm sel}$ and $m^{\rm F}$ marked.
**Cost / steps.** (i) Set up Park's environments (py 3.11 per their requirements; R `ape`) and the adapter; pilot 5 clones to time
the pipeline. (ii) Simulator extension (painting, grafting, export) with checks: every liver clade ≥ 5 cells; $m^{\rm F}$ by Fitch
on the truth; the painted/grafted tree passes `check_tree`. (iii) Parsimony grid on `-p cpu`. (iv) Ours: 96 chains (24 × 4),
`-p cpu`, 2 cores, 24 h cap each; cost per iteration at k = 166 unmeasured (≈ 20–30 s by linear arithmetic).
⚠ Found while reading their code: `Step7a` gives the published dated-clone cell counts as **154 / 210 / 177** (TargetBC ≥ 20;
89 / 153 / 136 at ≥ 100) — bears on our unreconciled cell sets (root CLAUDE.md 0-SAMPLING), to be reconciled separately.
⚠⚠ **Clock check (2026-10-23, Justin's question; arithmetic, no data).** The "62% before day 10" is $E(10)/E(45)=3.008/4.881=0.616$ on
Park's fitted $E(d)=A(1-e^{-d/\tau})$ ($A$=4.9553, $\tau$=10.71 d; notes §H.9.5) and includes days 0–3, which precede our clone founder.
The comparison that matters for the simulation is the **post-founder record (days 3–45)**: Park's clock puts **49.0%** of it in days
3–10 and **3.6%** in days 34–45; §12's constant clock ($\Lambda_T$=5.5, log $r_z\sim N(0,0.3)$, $N$=6, empty tapes) puts **20.4%** and
**17.8%** there. ⇒ as proposed, late migrations would get **~5× more record** than in Park — a design flaw, not a caveat. Proposed
amendment (awaiting Justin): a time-varying editing rate, piecewise-constant $\lambda_0(t)$ with knots at days 10, 21, 34, levels set so
the simulator's mean depth increments match Park's per window (the simulator and the engine both support this, §S4.9; inference
uses $W$ at its true shape, as $\xi$). ⚠ Calibrating to their fit inherits its caveats: per *recovered* tape (depth-biased up),
effective $A<N$, and an exponential form that cannot by itself separate a falling rate from saturation and slow/dead tapes.
⚠ **Correction (2026-10-23):** I told Justin the in-vivo clock shape "rests mostly on their bulk amplicon series" — WRONG. Per Park's
`Step8a` header the bulk series (days 17/24/31/38/45) is **in vitro**, as are the single-cell anchors (day 10, day 24); in vivo the
clock is only *validated* (day-45 captures held out). ⇒ Park's whole clock, including its front-loading, is an in-vitro shape
assumed to hold in the mouse ("frozen clock", §H.9). Calibrating our simulation to it reproduces Park's *assumption*, not a
measured in-vivo rate. `TAPE_Amplicon_Detailed_Counts.csv` is per TargetBC (per tape) — the basis of any check of the shape.
**Bulk-amplicon check — data availability (2026-10-23, probes only, nothing run).** Justin asked to run the check before fixing
the grids. ⚠ **The per-tape amplicon data are not public**: GEO GSE339406 returns nothing (private, paper under review);
Zenodo 21875723 is the code only; not in our copies. Public (repo `demo/tree_input/clock/`): the 7 fitted points only — bulk
in-vitro mean depth over ALL tapes 3.64 / 4.06 / 4.32 / 4.41 / 4.55 at days 17 / 24 / 31 / 38 / 45 (increments per week 0.42, 0.26,
0.08, 0.14), single-cell in-vitro anchors 3.03 (day 10) and 4.42 (day 24) per EDITED tape, and in-vivo day-45 validation 4.83 /
5.00 / 5.04 (Mouse1/2/3; fit predicts 4.88). Five means cannot separate a falling rate from slow/dead tapes (both bend the
mean). ⇒ the check needs `TAPE_Amplicon_Global_Summary.csv` (per-site %) or better `TAPE_Amplicon_Detailed_Counts.csv` (per tape)
from Jihye Park. ⚑ Also public in `demo/`: one real dated clone (GCATTAGCGA, Mouse2) in their input format with their trees — a
test case for the pipeline adapter.

## 13. PROPOSAL (2026-10-23) — per-tape editing clock across days 10 / 24 / 45 (awaiting go)

**Context.** Justin chose B2 for the benchmark's clock (clock from Cre at day 0, a shared day 0–3 stem, piecewise-constant
rate). This check sets B2's levels from data we hold instead of from Park's in-vitro mean curve.
**1. Question.** Does each tape keep editing at a constant rate from day 0 to 24 in vitro and on to day 45 in vivo, or does the
rate fall? ⇒ constant: B2 is nearly A (late migrations well recorded); falling: B2 is front-loaded as Park's clock says; the in-vivo
ratio is the first measurement of editing in the mouse.
**2. Math.** Arms: Initial (Pre-TX, day 10, in vitro), Subclone (colonies, day 24, in vitro), Mouse1/2/3 (day 45, in vivo; pooled
and per mouse); same 166 tapes in every arm; cached `dropout_matrix_{arm}.npz`, Park's cell filters. Tape $z$, arm at day $d$:
recovered depth $D=\min(X,6)$, $X\sim\mathrm{Pois}(\mu_{z}(d))$, observed only if $D\ge1$ (unedited and missing are indistinguishable
at a tip ⇒ zero-truncated). $\mu_z(d)$ = expected edits on tape $z$ by day $d$ since Cre had it never filled (edits/tape); MLE per tape
per arm. Window rates (edits/tape/day): $R_1=\mu_z(10)/10$ (days 0–10, vitro), $R_2=[\mu_z(24)-\mu_z(10)]/14$ (days 10–24, vitro),
$R_3=[\mu_z(45)-\mu_z(10)]/35$ (days 10–45, vivo). **Statistics:** $S_2=\mathrm{median}_z(R_2/R_1)$, $S_3=\mathrm{median}_z(R_3/R_1)$.
**Null** (one constant rate, vivo = vitro): $S_2=S_3=1$, i.e. $\mu_z$ in ratio 10 : 24 : 45 for every tape — the tape's own speed
$r_z$ cancels. *Eligibility* without selecting on noise: day-10 cells split in two by clone; half A selects tapes with
$0.2\le\hat\mu^A_z(10)$ and $4.5\,\hat\mu^A_z(10)\le4$ (day-45 depth not driven into the 6-slot cap under the null); half B estimates
$\mu_z(10)$. Uncertainty: 1,000 bootstraps resampling **clones** within each arm (cells of a clone are related). Context only: Park's
curve gives depth-increment ratios 0.34 and 0.18 for the same windows, but those include slot saturation, which this removes.
**3. Could be wrong.** Defeated: tape-speed spread (each tape its own control); the 6-slot cap (capped likelihood + eligibility from
an independent half); unedited-vs-missing (zero truncation); related cells (clone bootstrap). **Not defeated:** arms are different
populations (clone mixes; Subclone is 15 colonies, so its CI rests on 15 units); **cell-to-cell rate variation within a tape** makes
$\hat\mu$ an effective mean whose bias grows with depth — it can mimic a decline (would show as $S$ falling with the tape's depth;
reported); recovery–depth coupling. **Abandon** if < 30 tapes are eligible, or per-tape fits fail on > 10%.
**4. Output.** Reading rule: 1 = constant rate; < 1 = slowing. CI entirely below 0.8 ⇒ decisive decline; CI inside 0.9–1.1 ⇒
constant supported; otherwise marginal.
`comparison | window | arm(s) | tapes used | median R_later/R_1 [95% CI] | null`
e.g. `vitro | days 10–24 vs 0–10 | Subclone | 92 | 0.71 [0.58, 0.86] | 1` · `vivo | days 10–45 vs 0–10 | Mice pooled | 92 | 0.45 [0.40, 0.51] | 1`
(+ one row per mouse). Plus the B2 levels this implies: relative rate days 0–10 = 1, days 10–45 = $S_3$ (vivo has one time point,
so its within-window shape stays unknown). Figure: per-tape $\hat\mu$ (log) at days 10/24/45 with each tape's constant-rate line;
histogram of $\log(R_3/R_1)$ with the null; $S$ against the tape's depth (the within-tape-heterogeneity check).
**Deliverable / cost.** `src/37_tape_clock.py`, seconds to minutes on `cpushort`. Per-tape table gitignored (TargetBC ids); summary
JSON + figure committed.
**GO 2026-10-23 (Justin) → STOPPED BEFORE RUNNING by its own abandon rule; amendment re-proposed.** A feasibility probe (cached
`dropout_matrix_Initial.npz`, Park's ≥100-tape filter, 36,048 cells) found the eligibility rule admits **0 of 166 tapes**: every
tape's zero-truncated mean depth at day 10 is 2.57–3.44 (5–95%), i.e. $\mu_z(10)\approx2.5$–3.3, so under the constant-rate null all
would hit the 6-slot cap by day 45 and the rule (built to avoid that cap *under the null*) excludes them all. But the later arms
are far from the cap (edited cells at depth 6: Subclone 27%, mice 35–40%), so the capped likelihood can estimate $\mu_z(24)$ and
$\mu_z(45)$ directly. **Amendment (awaiting go):** no tape selection, so no day-10 split; a tape × arm fit that runs to the upper
bound ($\mu\ge20$, essentially every cell at 6) is right-censored and enters the median ratio as a lower bound, with the count
reported (the median stays valid while fewer than half are censored). Reads stopped by an unreadable token (`term`=JUNK, 2.4% of
Initial entries) enter as censored, $P(X\ge d)$. Everything else in §13 unchanged.
**RESULT (2026-10-23, `src/37_tape_clock.py`, `figures/fig_tape_clock.png`, `results/tape_clock_summary.json`).** All 166 tapes,
none censored; cells after Park's filters: Initial 36,048 · Subclone 39,304 · mice 22,004 (12,218 / 6,889 / 2,897).
Reading rule: 1 = constant rate; CI wholly < 0.8 = decisive decline.
- **In vitro, days 10–24 vs 0–10 (Subclone): S₂ = 0.45 [0.38, 0.51]** — decisive decline.
- **In vivo, days 10–45 vs 0–10 (mice pooled): S₃ = 0.25 [0.24, 0.26]**; per mouse 0.24 [0.23, 0.25] / 0.24 [0.23, 0.27] /
  0.28 [0.26, 0.29] — decisive, and consistent across the three mice.
- Median tape: μ(10) = 2.85, μ(24) = 4.60, μ(45) = 5.41 expected edits (uncapped) ⇒ ≈0.29 edits/tape/day in days 0–10, ≈0.07 in
  vivo. ⇒ **Park's front-loading is a real fall in the editing rate, not only slots filling** (their depth-increment ratios
  0.34 / 0.18 include saturation; with saturation removed per tape the rate still falls to 45% in vitro and 25% in vivo).
- Checks. Array contraction is not the cause: 1/166 tapes has < 1% of edited mouse cells at depth 6; typical 26–46%. Ratio vs
  day-10 depth: Subclone Spearman −0.35 (p 4e-6; faster tapes slowed more in vitro), mice pooled +0.08 (n.s.), per mouse
  +0.22 / −0.16 / −0.26 — no consistent sign in vivo. ~3 tapes have μ(45) < μ(10) (impossible under irreversibility) ⇒ arm
  differences (populations, recovery) exist at the tape level, small.
- ⚠ **Side finding — the recorder is UNDER-dispersed.** Dispersion index (observed ÷ capped-zero-truncated-Poisson variance of
  recovered depth, median over tapes): Initial 0.91 · Subclone 0.81 · Mouse1 0.76 · Mouse2 0.44 · Mouse3 0.61 (1 = Poisson). Mixing
  cells with different rates can only raise this above 1, so the per-cell edit count is MORE regular than Poisson — consistent
  with editing tied to division or with a refractory step between edits. Bears on the engine (Poisson editing per branch) and on
  the per-division vs per-time question (§S4). Not yet checked against depth-dependent recovery. Unverified; its own follow-up.
**Implied B2 levels (relative rate, days 0–10 = 1):** in vivo average days 10–45 = 0.25. Within days 10–45 the shape is unmeasured
(one time point). Two variants that both match day 45: (i) flat 0.25 from day 10; (ii) the in-vitro shape continued — 0.45 for
days 10–24, then 0.12 for days 24–45. Uncapped intensity share of the post-founder record (days 3–45) in days 34–45: (i) 17%,
(ii) 8% (realised-edit shares are lower still, because slots fill).
**§11 T-D READ at ~4 h of sampling (2026-10-23; chains continue to 11 h).** Warm-up took 1.1–2.0 h (estimated ~1 h), so the
read came ~5.7 h after launch. Iterations: truth 5,100 / 5,500 · perturbed 4,400 / 4,600 · random 1,300 / 3,700. Cost 3.0–3.4 s per
iteration (truth/perturbed); random chain 8 at 10.1 s (112 leapfrog steps/transition — the mass matrix was adapted on a random tree).
- Stationary band (truth-start second halves): RF **30–48** of 416 — the posterior sits ~40 clades from the truth (clades the data
  cannot resolve), not at 0.
- **Burn-in from far starts ≈ 800–1,100 iterations:** perturbed (RF 186 / 208 at start) 1,109 / 779; random (RF 416) 1,123 / 1,029.
- ASDSF truth+perturbed **0.016** (rule < 0.01: not yet met); perturbed burn-in 25.2% / 17% of the run (rule ≤ 25%: one chain just
  over) ⇒ **by the pre-registered rule, not yet "mixes" at 4 h** — marginal on both. ASDSF over all six 0.052 is inflated by
  chain 8, whose second half still contains burn-in. ESS of RF per chain-half only **25–56** ⇒ topology autocorrelation ≈ 50–100
  iterations.
- Moves: narrow exchange accepted 10–11% at stationarity (24% early in chain 8); **wide exchange 0.05–0.12% — below the 1% rule,
  useless here.**
- Divergences: truth 0; perturbed 88 / 11; random 14 / 32 — **0–1 in every second half**, i.e. during burn-in only (abandon rule
  not triggered: they do not persist). NUTS acceptance 0.52–0.67 in perturbed chains vs 0.88–0.90 from truth (frozen mass matrix
  from the start tree).
- Truth recovery (weak, one dataset): 90% of the 208 true clades have posterior > 0.5; 11 false clades > 0.5.
- Projection to k = 166 (×5.5, linear, unmeasured; a lower bound): ~18 s/iteration ⇒ burn-in ≈ 5–6 h; ≈ 18 min per effective
  topology draw per chain.
**§12 clock decided (Justin, 2026-10-23): B2 — clock from Cre (day 0), shared stem days 0–3, founder day 3; relative rate 1 in days
0–10, then (i) 0.25 flat, or (ii) 0.45 days 10–24 / 0.12 days 24–45 (§13). Parsimony on both (i) and (ii); ours on (ii).**
**Sampler v2 — approved and launched 2026-10-23 (Justin).** (1) **Subtree slide** replaces wide exchange (BEAST 2 SubtreeSlide with
the root fixed: $i$ uniform over the nn−3 nodes whose parent $p$ is not the root; $h_p'=h_p+N(0,0.05^2)$ inside $(h_i,h_{\rm root})$; up =
the unique ancestral lineage of the sibling at $h_p'$, down = uniform over lineages in the sibling's subtree alive at $h_p'$; log
Hastings $= +\log\#$down destinations, or $-\log\#$ of the reverse move's down destinations; the tree prior enters through
$\log\tilde p_1(h_p')-\log\tilde p_1(h_p)$). Schedule per iteration: 10 narrow + 10 slide. (2) **One re-tuning** of step size and
diagonal mass matrix at iteration 1,000 (1,000-step window adaptation on the current tree, topology moves paused; pre-tuning
iterations remain valid draws of the same target). Same seeds as the v1 twins (same start tree, parameters, warm-up).
Checks: 2,000 slide proposals all valid trees (1,908 inside the height bounds); relabelling still exact. Smoke ($n$=25): slide
accepted 48% / 43% (perturbed / random) vs wide 2% in the v1 smoke; random start still diverged 20 / 60 during burn-in.
**Launched:** T-C1 v2b array `2194312` (tasks 10–13), T-D v2a + v2b array `2194313` (tasks 14–25), `-p cpu -c 2 --mem 8G`, 11 h.
Comparison at matched sampling time against tasks 4–9: burn-in, s/iteration, acceptance by move, ESS(RF) per hour, ASDSF,
divergences, NUTS acceptance; v2a isolates the slide, v2b − v2a the re-tuning. T-C1 v2b must pass before any T-D v2 reading.
**§12 additions (Justin, 2026-10-23):** (i) **near-optimal-set arm** on the 24 paired clones — Park's `7d` from ~20 starts (seeds +
perturbed NJ starts), keep distinct trees within 1% of the best parsimony score; report per clone the number of near-optimal trees,
the spread of Fitch $k$ across them (unweighted), RF among them and to the truth, our posterior mass on each one's clades, and
our $P(k)$. (ii) **Our two non-truth chains start from two different near-optimal parsimony trees** (the most dissimilar pair) —
the realistic start for Park data and a direct check that "equally parsimonious" starts reach one posterior.

**v2 RESULT and step 4 (2026-10-24).** T-C1 v2b PASS (worst |z| 2.70 of 438, 0 divergences; slide accepted 78.6% with the
likelihood off). At MATCHED sampling time (every chain truncated to its first 4 h after warm-up): median ESS(RF) per hour / ASDSF /
far-start burn-in / second-half divergences — v1 22.2 / 0.0153 / 783–1,140 / ≤ 1; **v2a 24.9 / 0.0161 / 594–1,136 / 7 in one
perturbed chain (disqualified)**; v2b 16.4 / 0.0193 / 585–1,078 / 0. ⇒ **v1 by the pre-set rule**; benchmark launched with it.
Slide acceptance 38–41% with the likelihood on (wide exchange 0.05–0.12%). ⚠ v2a's second-half divergences are a finding to
understand before T2 or any Park-data run (§G.4.36: treat any divergence as a finding).
⚠ **The k = 166 projection above (~18 s/iteration, burn-in 5–6 h) is superseded by measurement:** gradient 0.34 s, warm-up
5.3–8.3 h, **11.8 s/iteration** (first 24 of 144 chains). The 30-step smoke stalled on long NUTS trajectories in young adaptation,
not on compilation.

## 14. Posterior-over-trees views — prototypes (Justin's go 2026-10-24; figures for when the benchmark lands)

`src/38_posterior_views.py` (`--toy`, `--bench CLONE`, `--answer`; numpy/scipy/matplotlib only; toy truth cached once by
`--cache-truth` under pando-hmc to `results/topo_toy/truth.npz`). Draws = second half of every chain, thinned evenly. Numbers
behind the captions: `results/posterior_views_toy.json`, benchmark `results/posterior_views_{bench_S0483,answer}.json`.
Overview page `figures/fig_post_overview.png`. Benchmark versions are watermarked PROTOTYPE (chains unconverged at drawing time).
1. **Consensus** (`fig_post_consensus`): majority-rule (clade kept if in > 50% of draws; rest → polytomies); branch colour =
   clade probability; bar = 95% interval of the clade's date across the draws containing it (conditional); × = kept clade not
   in the true tree. Toy (1,500 draws): 200 of 208 clades kept, 7 polytomies; 164 at p > 0.99, 176 > 0.95; true clades kept
   188 / 208; 12 false clades kept, mostly at lower probability. ⚠ A consensus can combine clades no single draw has.
2. **DensiTree** (`fig_post_densitree`): 200 draws at opacity 0.02, tips in the consensus order, node at mean y of children;
   truth beside it drawn the same way.
3. **Tree space** (`fig_post_treespace`): classical MDS of RF among 100 draws/chain + truth (+ Park's 21 parsimony trees on the
   benchmark); right panel = exact RF to truth. ⚠ **The 2-D map is weak on the toy**: 2 axes carry 8% of the positive variance,
   rank agreement 2-D vs RF 0.36 ⇒ read the histogram, not the map. Toy posterior RF to truth median 38 [30, 46] (matches the
   §11 stationary band 30–48 — an independent check). ⚠ **Bug found and fixed before reporting:** the toy's truth-START chains
   were named "truth", the same label as the true tree, so the first version measured distance to one draw (median 30) and
   dropped 200 draws; the true tree now has its own key.
4. **MRCA matrix** (`fig_post_mrca_matrix`): per cell pair, the date of the MRCA — truth, posterior median, 95% width, median −
   truth. Toy: median |error| 0.011 of the experiment (≈ 0.5 d at 45 d), median width 0.087 (≈ 3.9 d); 99.8% of pairs inside
   their 95% interval (pairs are strongly dependent, so this is not a calibration statement).
5. **The answer** (benchmark only): per clone P(k) with truth and Park's k_sel; per single-founder clone the liver-MRCA day and
   the seeding window (parent of the MRCA → MRCA) against the true seeding day, true MRCA day and Park's Step8b date.
**§14 (cont.) — where the tree is unresolved, and why (Justin's go 2026-10-24; `src/39_resolution_views.py`, toy only;
`results/resolution_views_toy.json`).** $p_C$ = share of 1,500 draws containing true clade $C$; prior baseline from the
likelihood-off chains (2,000 draws): max 0.013, median 0 ⇒ anything above ~0.01 is data.
- (a) `fig_post_support_truth`: 174 of 208 true clades at $p_C>0.95$, 30 between 0.05 and 0.95, 4 at ≤ 0.05. Expected true
  clades missing per draw $\sum(1-p_C)$ = 19.1 ⇒ RF ≈ 38, matching §14.3's median 38 (consistency check). Unresolved branches
  are short, scattered and mid-to-late (t ≈ 0.5–0.9); no large unresolved region.
- (a′) `fig_post_support_consensus`: consensus (200 kept, 7 polytomies) | MCC (9 of 208 clades at p < 0.5; MCC RF to truth 34).
- (b) `fig_post_unres_alternatives`: at three 3-group polytomies the arrangements split 35/34/31%, 37/35/28%, 38/36/26% ⇒
  essentially no information on the order (uniform = 33%); at a 4-group one all 15 rooted arrangements occur, top 15% (uniform
  6.7%). P4: 575 of 1,500 draws skipped because a group was not monophyletic.
- (d) `fig_post_support_mechanism`: $p_C$ vs $E_C$ (expected edits the stem branch could write, summed over 30 tapes, no
  dropout): Spearman 0.68; mean $p_C$ 0.51 at $E_C\approx1$, 0.87 at ≈3, ≈1.00 from ≈11 edits. ⚑ Shape resembles
  $1-e^{-E}$ (chance at least one edit lands) lowered by dropout — interpretation, unchecked.
- ⚠ **Rogue score did not measure what I said it would.** I proposed $s_c$ to catch cells that WANDER because of missing tapes.
  39 cells have $s_c<0.9$, 10 below 0.5 — but $s_c$ is unrelated to the cell's missing fraction (Spearman 0.00; 31% missing in
  $s<0.5$ cells vs 35% in the rest). The low-$s$ cells are members of the short-branch triplets above: a cell in an unresolved
  3-group polytomy has two candidate sisters by construction. So $s_c$ here measures local order uncertainty, not wandering;
  no wandering cells were found in the toy. A wandering-specific score would need placement distance, not sister identity.
**§14 (cont.) — resolvability (Justin's go 2026-10-24; `src/40_resolvability.py`, `figures/fig_post_resolvability.png`,
`results/resolvability_toy.json`).** Clades = the MCC tree's 208. 85% at p > 0.95; U = Σ(1 − p) = 11.8 (MCC clades a typical
draw lacks — a different denominator from §14 (a)'s 19.1 TRUE clades missing). Resolution profile, share at p > 0.95 by size:
2 cells 87% (70 clades) · 3–4 80% (61) · 5–8 82% (34) · 9–16 76% (17) · 17–64 95% (22) · ≥65 100% (4). ⭐ **Size does not predict
support (Spearman −0.03); stem-branch edits do (0.74).** Calibration (one clone, anecdotal): p > 0.95 → 98.9% true (176);
0.8–0.95 → 91% (11); 0.6–0.8 → 40% (10, CI 10–70%); 0.4–0.6 → 25% (4); 0.2–0.4 → 29% (7).
⚠ Deviation from the approved design, disclosed: E_C uses the TRUE per-tape rates (the chains store Λ_T and σ_r per draw but not
the 30 r_z), with per-draw stem times. On real data this needs the sampler to save per-tape rates (the running benchmark chains
do not either) or posterior-median rates.
Nesting example (a 3-group consensus polytomy, groups of 3/3/4 cells): parent clade p = 1.00; groups 1.00 / 1.00 / 0.62;
pairings A+B 0.30, A+C 0.30, B+C 0.20 — each branch's support is about that branch's own edits.

## 15. Parked sampler ideas (2026-10-25; discussion only — Justin will return after more exact-sampler work)

Full record: `notes/sciphy_notes.md` §G.4.55–G.4.57. (i) PPHMC and M-HMC are not better than HwG for us now (unrooted/static;
discrete-update cost; per-draw metrics). (ii) Hypothesis: topology mixing is proposal-limited — a node gets a narrow exchange ≈ once
per 15–20 iterations vs topology autocorrelation 50–100 (§11) — testable by a $K$-sweep at matched wall-clock (not approved).
(iii) ⭐ Learned (or, first, hand-built shared-prefix) tree proposals with exact $q$, Hastings-corrected by the engine: re-rank at
fixed heights, clade regeneration with clade size as the tuning knob, network-in-CSMC. Whole-tree independence proposals fail by
dimension (acceptance $2\Phi(-\sigma/\sqrt2)$, checked). Each step returns as its own proposal.
