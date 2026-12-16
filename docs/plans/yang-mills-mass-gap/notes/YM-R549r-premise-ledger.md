# YM-R549r. Premise ledger for the native normalization, the coarse replacement and the five-reading test

Cross-family source and quantifier review (Claude Fable 5.2) of YM-R549 at `e6a0a189`, with the
notes it rests on (R545, R546) and the five-reading target of R552. The November source is
`OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`, abbreviated `NOV` below; all `NOV`
paths are relative to its `lean/` directory. Program notes that are not in the history of this
branch are cited by number only; their pins are on tracker item 13 (the claim and submit comments
of this packet).

## Result

1. **R549 Section 1 agrees with the source.** The `back` field of `TransferData.Based` bounds the
   finer (bare) coefficient by the priced columns times the coarser one, in the full `coeffSize`
   norm that includes the unit coordinate. With `bare_coord` and `reads` this gives
   $\|T^{-1}_{N,p}v\|_1\le\|v\|_1\prod_{m=r}^{N-1}c_{m+1}$. The cost, threshold and polynomial steps
   of R549 follow from the cited fields, and the sup bound (1) of R549 holds for every fitting
   cutoff $N\ge\mathtt{ref}(d)$, uniformly in the period index and the site. I froze this reading
   before opening the same-family audit of R549; the two readings agree on every step.
2. **An explicit exponent (new, unreviewed).** `Family.Makes.stages` gives $J(\mathtt{ref}\,d)\ge d+3$.
   With monotonicity of $J$ and `logCost` this yields, with no $\eta$-splitting,
   $$\|T^{-1}_{N,p}v\|_1\le\Big(\frac{a_{\mathtt{ref}(d)}}{a_N}\Big)^{1/(d+3)^2}\|v\|_1
     \qquad(N\ge\mathtt{ref}(d),\ \text{all }p),$$
   so the terminal factor of a grade-four token is at most $(a_r/a_N)^{1/49}$, and
   $$\|O_{N,p}(v)\|_\infty\le L\,\widehat\beta_N^{\,G/2}\,a_r^{1/(d+3)^2}\,a_N^{-d-1/(d+3)^2}\,\|v\|_1 .$$
   Here $L$ is the largest coefficient sum of the basis polynomials and $G$ the largest second
   grade component of the frame.
3. **Period and patch.** `periodPatch` is the open cube of the period intersected with Euclidean
   injectivity. Separation modulo the period is not part of it, but it is automatic on compact
   subsets of the patch. Five two-point readings at delays $d+jt$, $0\le j\le4$, have centered
   representatives in the patch exactly when $d>0$ and $d+4t$ is smaller than the period $P$; with
   the reflected word held fixed at time $-d/2$ the literal configurations are in the patch exactly
   when $d>0$ and $d+8t<P$. The bare coupling of the issued family depends on the period index.
4. **Telescope.** Granting R546 (1), replacing $n$ separated native marks by their local coarse
   predictions costs at most $nC\,a_N^{gD}\prod_jM_j$ at box radius
   $\lceil A\beta+D\log(1/a_N)\rceil$, with $M_j$ the sup norms. With item 2 this tends to zero at
   fixed period when $gD>\sum_j\big(d_j+(d_j+3)^{-2}\big)$; for the two grade-four marks of one
   reading the condition is $gD>394/49$. The five returned readings of a grade-four word and of
   its coarse replacement then coincide, in the issued order (cutoff at fixed period, then the
   outer return). No rate survives either return.
5. **R546 revision.** The current revision differs from the same-family reviewed one in two text
   hunks. Both state requirements that the review itself derives (its Sections 1 and 3), so no
   mathematics entered without that review. The commit subject of the current revision also names
   complex predictor averaging; neither the diff nor the note contains such text.
6. **Ledger.** 38 premises: 23 source-proved, 10 conditional, 5 unavailable. The earliest
   unavailable premise in dependency order is C8, a modulus for the fixed-period cutoff return:
   the source statement is qualitative (`∃ δ`, eventually in `N`) and its proof passes through a
   compactness argument and a `CauchySeq` statement. It precedes the outer modulus, the numerical
   constants of R546, and the sign itself.

## Labels

| Statement | Label |
|---|---|
| Result 1, the individual source fields | **source-claims** (statements of the pinned Lean source, opened at the cited lines; no Lean execution here) |
| Result 1, the derived bound (1) of R549 | **verified** in the limited sense of a manual derivation from those fields read independently by two model families (Codex author and audit, this note); not kernel-checked as one statement |
| Result 2 | **conjectured** (new derivation in this note, no review yet) |
| Result 3 | **reproduced** for the definitions; the modular-separation consequence is an elementary derivation that agrees with the same-family audit |
| Result 4 | **conjectured**, conditional on R546 (1) and on Result 1 or 2 |
| Result 5 | **reproduced** (the diff is two hunks; command below) |
| Result 6 | the tags are defined in the ledger; a tag is a statement about availability, not a proof label |

## Evidence

### Order of reading

The instruction for this packet was to fix an independent reading of the source inequality and
its direction before opening the same-family audit of R549. The order was:

1. 16:13 UTC, December 16, 2026: R549 at `e6a0a189` read in full.
2. 16:13–16:14 UTC: `NOV:YM/Source/Insertion.lean`, `YM/RG/History.lean`, `YM/Lattice/Scale.lean`,
   `YM/Labels/Reference.lean`, `YM/Labels/Basis.lean`, `YM/Source/Construction.lean`,
   `YM/Source/Local.lean` read in full. First frozen reading written at 16:14 UTC (direction,
   norm, endpoints, cost, threshold).
3. 16:14–16:18 UTC: R545, R552, R546 (both revisions) and the R546 review read; the public
   statement files and the bridge files of the source read. Second frozen reading written at
   16:18 UTC (issued family, law, coupling, period, patch, returns, telescope arithmetic).
   SHA-256 of the two frozen files, taken at 16:18:33 UTC:
   `11646bcc8c626f1c3bd21724285599e30b291d611d2883fb721f6cc4e72d9929` and
   `6b71a7bf4512c98821ee1c2bbe1900030494e14ddf57e0c2421d64170530c706`.
4. 16:18:37 UTC: the same-family audit of R549 opened for the first time.

The two frozen files are kept with the private delivery record of this packet.

### The coefficient direction (Result 1)

Write $x_m=(T.\mathtt{entries}\ m\ u).x$ for the input $u=T.\mathtt{terminal}^{-1}v$.

- Level order. `NOV:YM/Lattice/Scale.lean:96` (`a_step`): $a_{m+1}=a_m/b_m$ with $b_m$ the block,
  odd and at least three (lines 23–24). A larger index is a finer lattice.
  `NOV:YM/Source/Insertion.lean:107–110` (`unnormalized`) pushes the density from level $m+1$ to $m$.
- Norm. `NOV:YM/Labels/Reference.lean:128`: `coeffSize x = ∑ i, ‖x i‖` over all indices. Lines
  123–126: `core` deletes coordinate zero. `cap` (`Insertion.lean:92–94`) uses `coeffSize (core x)`;
  `back` and `front` use `coeffSize x`.
- `back`, `Insertion.lean:95–96`: for $r\le m<N$ and every input,
  $\|x_{m+1}\|_1\le c_{m+1}\|x_m\|_1$ with $c_{m+1}=(\mathtt{params}\ (m+1)).\mathtt{columns}$.
- `front`, `Insertion.lean:97–99`: $\|x_m\|_1\le c_{m+1}b_m^{\,d}\|x_{m+1}\|_1$, the reverse
  direction with an extra block power.
- Endpoints. `bare_coord` (line 103): $x_N=u=T^{-1}v$. `reads` (line 111): $x_r=T u=v$.
- Iterating `back` from $m=r$ to $N-1$ gives $\|T^{-1}v\|_1\le\|v\|_1\prod_{m=r}^{N-1}c_{m+1}$.
  This is the direction required for an upper bound on the cylinder
  `initial C H N p (T.terminal.symm v)` (`Insertion.lean:77–79, 87`).
- Cost. `NOV:YM/RG/History.lean:106–109` (`logCost`):
  $\log(1+\mathtt{paths}+\mathtt{width}^{-1}+\mathtt{columns}+\mathtt{relaxation}+\mathtt{supportExponent})/\log b_m\le J(m+1)^{-2}$
  at the parameters of level $m+1$. The other summands are positive (`History.lean:47–49`,
  `NOV:YM/RG/PathActions.lean:133`), `columns ≥ 1` (`History.lean:51`), and $\log b_m>0$. Hence
  $\log c_{m+1}\le J(m+1)^{-2}\log b_m$. `deep` (line 94) and `mono` (line 92) give $J\to\infty$
  monotonically; the parameters depend on the level only (`History.lean:68`), not on $N$ or $p$.
  With `a_step`, $\prod_{m\ge m_0}^{N-1}c_{m+1}\le(a_{m_0}/a_N)^\eta$ once $J(m+1)^{-2}\le\eta$ for
  $m\ge m_0$. This is the $C_\eta a_N^{-\eta}$ of R549.
- Threshold. `History.lean:70–74`: $\widehat\beta_N=\bar\beta+\mathtt{slopeConstant}\cdot\log(1/a_N)$,
  $\vartheta_N=\widehat\beta_N^{-1/2}\exp((\log\log\widehat\beta_N)^2)$, so
  $\vartheta_N^{-1}\le\widehat\beta_N^{1/2}$. `Reference.lean:58–59`: `scaled t` multiplies
  coordinate $i$ by $t^{g_{i,2}}$. `History.lean:98` (`delayed`): $\widehat\beta_N>1$.
- Polynomial. `NOV:YM/Source/Local.lean:89–91, 97–106`: `places` evaluates a fixed polynomial in
  matrix entries and their conjugates on a fixed stencil, linearly in the coefficient vector.
  `NOV:YM/Gauge/MatrixGroup.lean:112`: the matrices are unitary, so every entry has modulus at
  most one and each basis polynomial is bounded by its coefficient sum $L_i$.
- The hypothesis is available. `NOV:YM/Source/Construction.lean:61` (`Makes.calibrated`) gives
  `Based` whenever `ref d ≤ N`. `NOV:YM/FullVolume/Cross.lean:46, 53`: the run carries `makes`
  for its family. `NOV:Comparators/Existence/Solution.lean:32–37, 72–74`: the public family of the
  existence theorem is `wilsonFamily R.family` and the proof uses `R.makes`.
- The public insertion is this cylinder.
  `NOV:YangMills/PerturbativeMatching/NativeLattice.lean:12–22` (`insertion := C.seen`),
  `NOV:YM/Extraction/LatticeFamily.lean:26` (`seen t y = C.O N p t.2 y`), `Construction.lean:42`.

Combining: for $N\ge\mathtt{ref}(d)$, every period index and every site,
$\|O_{N,p}(v)\|_\infty\le a_N^{-d}\sum_iL_i\vartheta_N^{-g_{i,2}}|(T^{-1}v)_i|
 \le L\,\widehat\beta_N^{G/2}a_N^{-d}\|T^{-1}v\|_1$, which with the product bound is (1) of R549,
with a constant linear in $\|v\|_1$.

Three places cited by the same-family audit that I opened afterwards:
`NOV:YM/Gauge/Casimir.lean:174` (`slopeConstant_pos`, confirmed), `NOV:YM/RG/PathActions.lean:126–133`
(`Clip`, `radius_pos` at line 133, confirmed), and
`NOV:YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean:22–29`. The last is a definition
of a proposition. The proved statements are `NOV:Solution/PointReturns.lean:333–343`
(`nativeReturns`) and the `pointwise` field at `NOV:YangMills/Existence.lean:24–26`, supplied at
`NOV:Comparators/Existence/Solution.lean:35, 59`. The substance of the audit's sentence is right.

### The explicit exponent (Result 2)

`NOV:YM/Source/Construction.lean:47–48` (`Makes.stages`): $d+3\le J(\mathtt{ref}\,d)$.
`History.lean:92` (`mono`): $J$ is monotone, so $J(m+1)\ge d+3$ for every $m\ge\mathtt{ref}(d)$.
`logCost` then gives $\log c_{m+1}\le(d+3)^{-2}\log b_m$ on the whole range $r\le m<N$, and
`a_step` gives $\prod_{m=r}^{N-1}b_m=a_r/a_N$. Hence
$\prod_{m=r}^{N-1}c_{m+1}\le(a_r/a_N)^{1/(d+3)^2}$. For $d=4$ the exponent is $1/49$.

### Period, patch, law and returns (Result 3)

- `NOV:YangMills/FiniteVolume.lean:16–18`: `periodPatch C m n` is the set of $z$ in `separated n`
  with every coordinate strictly between $\mp$ half the period.
  `NOV:YangMills/Geometry.lean:59–60`: `separated n` is injectivity of the point map in
  $\mathbb R^4$.
- Modular separation. Let $K$ be a compact subset of the patch, $s>0$ the least sup-norm distance
  between two points of a configuration in $K$, and $\eta>0$ the distance from $K$ to the boundary
  of the cube. If $|x_a-y_a|\ge s$ in some coordinate, then $|x_a-y_a|\le P-2\eta$ and the distance
  on the circle of length $P$ is at least $\min(s,2\eta)$. Outside the open cube this fails: $0$
  and $Pe_1$ are separated and coincide on the torus.
- Period. `NOV:YM/Lattice/Scale.lean:25–27`: the period is divisible by four and strictly
  increasing. Line 60: the side is the period times the denominator; lines 48, 69: denominators are
  odd and the side is divisible by four; line 162: $a_m\cdot\mathtt{side}(m,p)$ is the period.
  `NOV:YangMills/CutoffTrajectory.lean:30–39` is the public form.
- Law. `NOV:YangMills/WilsonLattice.lean:25–33, 54–57` and
  `NOV:YangMills/WilsonProof/WilsonBridge.lean:13–36`: `finiteMoment` is the integral of the product
  of insertions against the Wilson law of weight $\exp(-\beta\sum_p(1-\mathrm{Re}\,\mathrm{tr}/\dim))$
  at $\beta=\beta(N,p)$, with product probability Haar measure.
- Coupling. `History.lean:220–221` (`Running`) at $m=N$:
  $|\beta(N,p,N)-\widehat\beta_N|\le\varepsilon\log(1/a_N)$ eventually in $N$, for all $p$.
  `NOV:YM/Gauge/Colors.lean:184` and `Casimir.lean:174`: the slope is positive for a simple group.
  `History.lean:230` (`reaches`): the coupling at level zero equals $\bar\beta$ for every $(N,p)$.
  The bare coupling $\beta(N,p)$ is therefore a function of the period index, pinned only to
  $o(\log(1/a_N))$ uniformly in $p$; the public statement gives the factor-two band
  (`CutoffTrajectory.lean:37–39`).
- Cutoff return. `FiniteVolume.lean:37–42` (`fixedPeriod`): for a fixed period, tokens, compact
  $K$ in the patch and $\varepsilon>0$ there is $\delta>0$ such that eventually in $N$, for every
  $z\in K$ and lattice nodes within $\delta$ of $z$, the finite moment is within $\varepsilon$ of
  the period value.
- Outer return. `Existence.lean:24–26, 41–46`: for compact $K$ in `separated n`, eventually in $k$
  along `p ∘ limit.indices`, the period value is within $\varepsilon$ of `correlation none`. The
  indices come from `run.refine` (`NOV:YangMills/VolumeLimit.lean:9–16`), an existence statement.
- Label. `NOV:YangMills/CorrelationHierarchy.lean:146` (`stressTrace`), lines 150–152
  (`centeredTrace`, centered in the selected character), line 158 (`traceTwo`, selected),
  lines 184–187 (`unitInsertion`, every optional character).
  `NOV:YangMills/LatticeFields.lean:78` (`covers`) and `NOV:YangMills/LatticeSections.lean:25–26`
  (`orthogonalSection`) give a lattice token for each field. The field belongs to the hierarchy,
  which depends on the requested volume sequence; finite readings exist for every token, so the
  choice is not circular. `Construction.lean:99–101`: the unit token is the constant one at fitting
  cutoffs.
- Five readings. Put $s_j=d+jt$. With the reflected word at time $-s_j/2$ and the word at
  $s_j/2$, the configuration is in the patch iff $0<s_j<P$; for all five this is $d>0$ and
  $d+4t<P$. With the reflected word fixed at $-d/2$ and the word at $d/2+jt$, the largest time
  coordinate is $d/2+4t$ and the condition is $d+8t<P$. The two placements differ by a time
  translation by $jt/2$, under which finite moments are invariant when $jt/2$ is a lattice vector
  (`NOV:YM/Extraction/LatticeFamily.lean:87–91`, `anchored`). The issued reflection is the site
  reflection through the time-zero plane (`NOV:YangMills/LatticeFields.lean:20–27, 63–65`), valid
  eventually in $N$. `CutoffTrajectory.lean:32` (`divides`): if $d/2$ and $t$ are multiples of
  $a_{N_0}$ they are lattice vectors at every $N\ge N_0$, and exact recentering needs $t$ to be an
  even multiple; the source return also allows moving nodes, so commensurability is a convenience
  for matched placements and not a condition of the limit statements.

### How the source proves the fixed-period return (status of premise C8)

I followed the proof of `fixedPeriod` three levels down, to see whether a rate is exposed.

1. `NOV:Solution/PointReturns.lean:192–234` (`Uniform.compact`) proves the `∃ δ, ∀ᶠ N` statement
   by contradiction (`by_contra!` at line 203) and sequential compactness (line 206), from a
   hypothesis `Cluster`.
2. `NOV:YM/FullVolume/Strings.lean:55–58`: `Cluster` is continuity of the limit on the no-hit set
   together with convergence along every sequence of nodes that approaches a point. It has no rate.
3. `Cluster` comes from `PositionsUV` (`NOV:YM/FullVolume/Profiles.lean:25–36, 42`), which is
   `positioned (M : FixedBounds C) (h : Purchased C e)`. `NOV:YM/FullVolume/Tuned.lean:58`:
   `Purchased` is a `CauchySeq` statement at grid points, with no rate.
   `NOV:YM/FullVolume/Discrete.lean:50`: `FixedBounds` supplies uniform difference bounds; they give
   the Lipschitz modulus in positions used at `PointReturns.lean:28–55` (`SpatialModulus.purchased`),
   whose constant is an existence statement.
4. `Purchased` for the issued family is `NOV:YM/FullVolume/Fields/Filled.lean:30–44`
   (`Campaign.sees`, `purchased`), which obtains the Cauchy property from `Rising.cinema`.

So the three statements between the renormalization-group estimates and the public theorem are
qualitative, and the last step is a compactness argument. GAP: `Rising.cinema` and what it rests
on were not opened; if the Cauchy property there is proved by a summable explicit bound, a rate
at grid points exists inside the proof, and item 3 would carry it to compact sets with a Lipschitz
loss. That is the first place where C8 could become available.

### The telescope (Result 4)

Let $f_i=O_{N,p}(v_i,x_i)$, $1\le i\le n$, with $M_i=\|f_i\|_\infty$, and let $F_i$ be the
conditional mean of $f_i$ given the coarse observations in its box. Then
$$\mathbb E\prod_if_i-\mathbb E\prod_iF_i=\sum_{k=1}^n
  \mathbb E\Big[F_1\cdots F_{k-1}\,(f_k-F_k)\,f_{k+1}\cdots f_n\Big].$$
In the $k$-th term the factor $h=F_1\cdots F_{k-1}f_{k+1}\cdots f_n$ is bounded by
$\prod_{j\ne k}M_j$ (a conditional mean does not increase the sup norm) and is measurable in the
coarse data and the fine variables outside box $k$, provided the boxes are disjoint and each mark
sits in the center of its own box. The tower property and R546 (1) bound the term by
$C M_k e^{-g(R-C_0\beta)_+}\prod_{j\ne k}M_j$. With $R=\lceil A\beta+D\log(1/a_N)\rceil$ and
$A\ge C_0$ the total is at most $nC\,a_N^{gD}\prod_jM_j$. By Result 2,
$\prod_jM_j\le C'\,\widehat\beta_N^{\,nG/2}\,a_N^{-\sum_j(d_j+(d_j+3)^{-2})}$. For two grade-four
marks the exponent is $8+2/49=394/49$.

Geometry at fixed period: the physical box radius is of order $a_N\log(1/a_N)$ and tends to zero;
$\log(1+R)=O(\log\log(1/a_N))=o(\beta)$; by the modular separation above the boxes are disjoint
and fit, eventually in $N$ and uniformly on $K$; `Construction.lean:50–51, 103–111` give the
fitting stencil, gauge invariance and locality of the marks.

The five readings $C_j=C(d+jt)$ are five two-mark words. With $e_j$ the replacement error of
$C_j$, the error of $g_j=C_j-C_{j+1}$ is at most $e_j+e_{j+1}$ and that of an entry
$g_{k+1}-qg_k$ of the R552 form (4) is at most $e_{k+2}+(1+q)e_{k+1}+qe_k$. I checked the three
entries of (4) by substitution: with $X=e^{-tH}$, $u=e^{-dH/2}(1-X)^{1/2}v$ and
$g_j=\langle v,e^{-dH}(1-X)X^jv\rangle$, one has $\langle X^iu,(X-q)X^ju\rangle=g_{i+j+1}-qg_{i+j}$.

### R546 revisions (Result 5)

`git diff <reviewed pin> <current pin> -- docs/plans/yang-mills-mass-gap/notes/YM-R546-ordinary-spacetime-prediction.md`
shows one file, 8 insertions and 5 deletions, in two hunks.

1. Section 1: "a fixed thickening of $I$, chosen to contain all the relative path and action
   stencils" becomes an explicit list: relative path faces, including fixed spectator faces whose
   conjugators move, and every action plaquette with a variable link, including those crossing a
   wall. The review derives exactly this list in its Section 1 (the sets it calls
   $\mathcal A(I)$ and $\mathcal S(I)$, with the remark that spectator faces must be tested).
2. Section 3: the local coarse observation list now also includes every coarse input of the
   rooted mark. The review states this in its Section 3.

The review's result line names the earlier revision, so the current text has no review of record;
its two changes are adoptions of the review's own requirements. The commit subject of the current
revision reads "Specify annular spectator stencils and complex predictor averaging". The word
"complex" does not occur in the current note (`git show <current pin>:<path> | grep -ci complex`
prints 0). The review's Section 3 contains the needed sentence: for a complex mark the distance
from the average to any value is at most the diameter.

### The ledger

Tags: **S** source-proved (a field or theorem of `NOV` opened at the cited line, or an elementary
consequence written out above); **C** conditional (the condition is named; pins of program notes
are on the tracker); **U** unavailable (no source or program statement supplies it).

| ID | Premise | Tag | Evidence or condition |
|---|---|---|---|
| A1 | The issued family is `wilsonFamily R.family` and `R.family.Makes` holds | S | `Solution.lean:32–37, 72–74`; `Cross.lean:46, 53` |
| A2 | The public insertion of a token is the cylinder $a_N^{-d}\,\mathtt{places}[\mathtt{scaled}(\vartheta_N^{-1})T^{-1}v]$ | S | `NativeLattice.lean:12–22`; `LatticeFamily.lean:26`; `Insertion.lean:77–79, 87` |
| A3 | Finite moments are ordinary Wilson expectations at $\beta(N,p)$ | S | `WilsonLattice.lean:25–33, 54–57`; `WilsonBridge.lean:13–36` |
| A4 | SU(2) in the fundamental representation is an admissible simple gauge group | C | Standard fact; the source theorem is quantified over all simple groups and I found no SU(2) instance (not searched exhaustively) |
| A5 | `Based` holds at every fitting cutoff and period | S | `Construction.lean:61` |
| A6 | Marks are gauge invariant, local on a fixed stencil, and the stencil fits | S | `Construction.lean:50–51, 103–111` |
| B1 | A larger level index is a finer lattice; blocks are odd and at least three | S | `Scale.lean:23–24, 96` |
| B2 | `coeffSize` is the full $\ell^1$ norm, unit coordinate included | S | `Reference.lean:123–128` |
| B3 | `back`: $\|T^{-1}v\|_1\le\|v\|_1\prod c_{m+1}$ | S | `Insertion.lean:95–96, 103, 111` |
| B4 | $\prod c_{m+1}\le C_\eta a_N^{-\eta}$, uniformly in the period | S | `History.lean:44–51, 68, 92, 94, 106–109`; `Scale.lean:96` |
| B5 | $\prod c_{m+1}\le(a_r/a_N)^{1/(d+3)^2}$ | C | Fields `Construction.lean:47–48`, `History.lean:92, 106–109`; the two-line derivation is new and needs a different-family check |
| B6 | Threshold cost at most $\widehat\beta_N^{\,g/2}$ per coordinate | S | `History.lean:70–74, 98`; `Reference.lean:58–59` |
| B7 | Basis polynomials bounded by coefficient sums | S | `Local.lean:89–106`; `MatrixGroup.lean:112` |
| B8 | Sup bound (1) of R549 for $N\ge\mathtt{ref}(d)$ | S | B3, B4, B6, B7 |
| C1 | $\beta(N,p)=B\log(1/a_N)+o(\log(1/a_N))$ uniformly in $p$, $B>0$ | S | `History.lean:220–221, 231`; `Colors.lean:184`; `Casimir.lean:174` |
| C2 | The side is divisible by four; the factor-two observation is auxiliary to odd blocking | S | `Scale.lean:48, 60, 69` |
| C3 | `periodPatch` is the open cube with Euclidean injectivity | S | `FiniteVolume.lean:16–18`; `Geometry.lean:59–60` |
| C4 | Compact subsets of the patch are uniformly separated modulo the period | S | Derivation above |
| C5 | The five delays have centered representatives in the patch iff $d>0$ and $d+4t<P$ (literal fixed-reflection placement: $d+8t<P$) | S | Derivation above; `LatticeFamily.lean:87–91`; `LatticeFields.lean:20–27, 63–65` |
| C6 | Cutoff return at fixed period, uniform on compacts, moving nodes (qualitative) | S | `FiniteVolume.lean:37–42`; `Solution.lean:35` |
| C7 | Outer return to `correlation none` along the refined indices (qualitative) | S | `Existence.lean:24–26, 41–46`; `PointReturns.lean:333–343` |
| C8 | A modulus for C6 at the five delays of the chosen token | U | The statement has `∃ δ` and `∀ᶠ N` only; its proof is by compactness from a `CauchySeq` statement (`PointReturns.lean:192–234`; `Strings.lean:55–58`; `Tuned.lean:58`). GAP: `Rising.cinema` (`Filled.lean:37`) was not opened |
| C9 | A modulus for C7, or an identification of the refined indices | U | `VolumeLimit.lean:9–16` is an existence statement |
| C10 | The grade-four trace label, a lattice token for it, and the unit insertion | S | `CorrelationHierarchy.lean:146–158, 184–187`; `LatticeFields.lean:78`; `LatticeSections.lean:25–26`; `Construction.lean:99–101` |
| C11 | The bare coupling depends on the period index | S | `NativeLattice.lean:17`; `History.lean:220–221, 230` |
| C12 | The internal renormalization-group patch and cover fit the side | S | `History.lean:100–101`; unrelated to the auxiliary boxes of R549 |
| D1 | Joint curvature tail for the ordinary law, R509 (4) | C | R473 (1), a program note with a proposed elementary proof; not reviewed here |
| D2 | Localized saddle, reset and chart inputs | C | R516, R524, R533 as used by R546; not reviewed here |
| D3 | R546 (1), constants independent of the transverse size | C | D1, D2; same-family review at the earlier revision only; no different-family review |
| D4 | Predictor averaging for complex marks | C | D3; elementary, stated in the review, absent from the R546 text |
| D5 | Numerical values of $g,C,C_0,\theta,A$ in R546 (1) | U | Existence only |
| D6 | Boxes fit, are disjoint, shrink, and $\log(1+R)=o(\beta)$ at fixed period | S | C1, C4, A6 |
| D7 | Telescope error $nC\,a_N^{gD}\prod_jM_j\to0$ for $gD>\sum_j(d_j+(d_j+3)^{-2})$ | C | D3 and B5 (or B8 with any $\varepsilon$) |
| D8 | The five returned readings of the word and of its coarse replacement coincide | C | D7, C6, C7 |
| E1 | Returned unselected readings are $\langle v,e^{-(d+jt)H}v\rangle$ with $H\ge0$ | C | YM-R106 on master, which cites `NOV:YM/Phase/Mixture.lean` and related files; not reopened here |
| E2 | The form (4) of R552 and the additive error rule | C | E1; entries checked by substitution above |
| E3 | Certified return errors at a stated finite $(N,p)$ for the five readings | U | C8, C9 |
| E4 | The sign: (4) nonpositive for one common $q<1$ on a determining family, including the extension from one word | U | The missing infrared estimate; no source or program statement |

Counts: S 23 (A1–A3, A5, A6, B1–B4, B6–B8, C1–C7, C10–C12, D6), C 10 (A4, B5, D1–D4, D7, D8, E1,
E2), U 5 (C8, C9, D5, E3, E4).

**Earliest unavailable premise: C8.** Every premise before it in the order A, B, C is
source-proved or elementary. For a statement about limits only (the reduction of R549) C8 and C9
are not needed, the chain is conditional on D1–D3, and its first unavailable premise is E4. For
any use of finite ordinary data in the five-reading test the first missing input is C8, then C9.

### Small corrections to the audited texts

None changes a conclusion.

1. R549 Section 1: the constant in (1) depends on the token (linearly in $\|v\|_1$) and the bound
   holds for $N\ge\mathtt{ref}(d)$.
2. R549 Section 2: the source blocks are odd (`Scale.lean:23`), not "may be odd".
3. R545 Section 1: the `NativeSupport` files are under `YangMills/WilsonProof/NativeSupport/`.
4. R545 Section 3: its second unavailable premise (terminal and threshold growth) is discharged
   by B3–B8; its first (admissibility $\theta\beta\ge\log V$ of the whole transverse section) is
   replaced by the local condition of R546, which holds at logarithmic tuning (D6).
5. R546: the complex case should be written into Section 3.

## Not done / not checked

- No Lean execution. The source fields are read, not replayed.
- R546 (1) and its inputs (R473, R507, R509, R516, R524, R533) were not rederived. The ledger
  records them as conditions.
- The folded kernel and the finite-period sign of the R551 period note were not opened; that is
  another packet's subject.
- E1 was not reopened in the source; it rests on YM-R106.
- GAP: the proof of `fixedPeriod` was followed to `Campaign.sees` and no further. Whether
  `Rising.cinema` proves the Cauchy property with an explicit rate for the two-point reading of a
  grade-four token is not known. C8 is unavailable from the public statement and from the three
  intermediate statements.
- GAP: no SU(2) instance of the gauge-group structure was located.
- The constants $L$ and $G$ of Result 2 were not computed for the issued grade-four frame.
- Result 2 has no reviewer yet. It needs a different model family.

## Questions for the strategist

1. Result 2 makes the normalization explicit. If a later packet relies on the exponent $1/49$,
   please assign a different-family check of the three cited fields.
2. C11: a lattice measurement that holds $\beta$ fixed while the period changes is not literally
   on the issued family. Should the registered comparisons state which $(N,p)$ coupling they
   target?
3. C8: is a search of `Rising.cinema` and its dependencies for an explicit rate worth a packet?
   It is a source-reading task suited to a smaller model, with a decision rule: either a bound on
   successive differences at grid points that is summable with a stated dependence on $a_N$ at
   fixed period, or a documented place where the proof again passes through a qualitative limit.

## Resume here

Done: the ledger above, the source reading of R549 Section 1, the patch and return quantifiers,
the telescope arithmetic, the R546 diff, and the proof chain of `fixedPeriod` down to
`Campaign.sees`. Next concrete step: have Result 2 checked by another family, then open
`Rising.cinema` as called at `NOV:YM/FullVolume/Fields/Filled.lean:37` and look for a quantitative
Cauchy bound (premise C8). After that, C9 requires reading how `run.refine` selects indices
(`NOV:Comparators/Existence/Solution.lean:38–71`); I would expect a compactness selection there
as well, since the source states that every increasing sequence of volumes only has a convergent
subsequence.
