# YM-A08r. Independent review of YM-A08: finite Wilson transfer data to the R112 and R118 hypotheses

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignments 18 and 19). Reviewed: [YM-A08](YM-A08-wilson-premises.md) and its Lean evidence at commit `b9d66930`. The imported R107, R112 and R118 records and the November Wilson declarations were read as text.

## Verdict

**Accept.** No change is required; two clarifications are proposed (Section 5).

- The kernel replay is byte-identical to the recorded audit.
- Every field map, zero face, scalar normalization and quantifier checks out by hand against the imported target records.
- The author's rank-one countermodel is correct. A second exact example, below, shows that the transverse twisted transfers are a separate input, not implied by the paired kernel.
- No Wilson integral is instantiated in this packet. The seed, the source rows, the Wilson-loop comparison and the continuum remain separate obligations.

## 1. Replay

- Command: `ledger/evidence/YM-A08/check-premises.sh` in the pinned offline image `claw-work/lean-agent:lean4.35.0-mathlib`, local ID `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa`, Lean 4.35.0.
- Settings: no network, a read-only root, one CPU and a 6 GB memory cap, with the evidence tree mounted read-only and a fresh temporary output directory. The run took 179 s.
- Result: 20 files compiled. The transcript ([replay.txt](../ledger/evidence/YM-A08r/replay.txt)) is byte-identical to `ledger/evidence/YM-A08/lean-audit.txt`, source hashes included.
- Axioms: every reported declaration depends only on `propext`, `Classical.choice` and `Quot.sound`.
- A scan of the sources finds none of the following: `sorry`, `admit`, an `axiom` declaration, `native_decide`, `implemented_by`, `unsafe`, `opaque`, `extern`.

## 2. The field maps

### R112

`YMR112W.Hyp` has six fields, quantified over **all** natural sides.

- **Symmetry.** The three symmetry fields come from `Swap` through `extended_swap`: positivity of a box is invariant under permutation, and the zero extension is symmetric.
- **`nonneg`, `mono`, `sharp`** come from `one_axis` along axis 1, using one positive sampled sequence at the times $t$, $2t$ and $4t$:
  - `nonneg`: $B\le A^2$ (purity);
  - `sharp`: the collision inequality $2(B^2-C)\le(A^2-B)^2$ and the scalar R56 bound;
  - `mono`: the finite Hölder inequality $B^3\le A^2C$, obtained from two Cauchy–Schwarz steps $B^2\le AD$ and $D^2\le BC$ with $u=\lambda^t$. It gives $2\log B-\log C\le2\log A-\log B$ with no smallness condition.

  Each finite inequality passes to the three limits by `le_of_tendsto_of_tendsto'`.
- **Zero faces.** When a side is zero, doubling keeps it zero. The extended costs are then $2\cdot0-0=0$, so all three fields hold trivially (`extended_axis`, `pos_double_iff`).

### R118

`YMR118.Hyp` has ten fields. Here $Z$ is the periodic partition, $V$ the partition with a center twist in the plane of axes 1 and 2, and the sector parts are $E=(Z+V)/2$ and $O=(Z-V)/2$. Then $\rho=(Z-V)/(Z+V)=O/E$, and `idR` proves this identity, including the division convention.

| Field | Check |
|---|---|
| `le` | $\log V\le\log Z$ from $V<Z$; trivial on zero faces. |
| `f3`, `f4` | Periodic transfer along axes 3 and 4; `extended_axis`. |
| `v3`, `v4` | `lifted_third`/`lifted_fourth` applied to $V$; this requires positive **transverse twisted** transfers (Section 4). |
| `rho_nonneg`, `rho_le`, `le_rho` | `ratio_bounds` with $r=O/E<1$. The inequalities used are $\log\frac{1+r}{1-r}\ge2r$ and $\log\frac{1+r}{1-r}\le\frac{2r}{1-r^2}\le2.01r$ for $r\le\frac1{100}$, since $1-r^2\ge\frac{200}{201}$. |
| `base` | `sector_seed` (see below). |
| `plane` | R107 `area_law_seed` (see below). |

**`base`.** Write $A,B$ for the two sector traces at time $n$, and $C,D$ for those at time $2n$. The inputs are the purity bounds $C\le A^2$ and $D\le B^2$, which hold for the compressed positive matrices $PK$ and $(1-P)K$, and $P=p_1(\log Z)\le\frac1{200}$. Then:

- $E=(A+B)^2/(C+D)\le\frac{200}{199}$;
- $(E-1)(1+r^2)\ge2r$, which gives $r\le\frac1{199}$ and then $r\le\frac1{300}$;
- $A^2\le E\,C$, because $E\,C\ge A^2(1+2r-r^2)$ when $E\le2$, so the neutral cost satisfies $\kappa(E)\le P$.

**`plane`.** R107 `area_law_seed` is used with $\kappa=P/2\le\frac1{38}$, $\kappa(E)\le2\kappa$, $v=\log E-\log O$ at $(n,2n)$ and $m=1$. This gives $\log(O/E)(2n,4n)\le4\log(O/E)(n,2n)+\frac{68}{25}P$. Since $e^{0.0136}\le\frac1{1-0.0136}=1.01379\le1.02$, it follows that $\rho(2n,4n)\le1.02\,\rho(n,2n)^4$.

On zero faces $\rho=0$ and both boxes are nonpositive, since $n$, $c$ or $d$ vanishes, so every flux field is trivial.

**Sector logarithms and raw logarithms.** R118's $F$ and $F_v$ are the raw logarithms of $Z$ and $V$. The `plane` field uses R107 `TwoDir` for the **sector** logarithms $\log E$ and $\log O$, each with a positive transfer along axis 1 given by the compressed matrices. The raw $\log V$ is never asked to satisfy `TwoDir` along axis 1, and it need not: along the twist axis $V=\operatorname{Tr}(J K^t)$ is a signed trace. The example in Section 4 shows that the axis-1 cost of $\log V$ can be negative.

**The center structure.** `paired_seam` builds the permutation matrix $J$ of the involution $c$. $J$ is self-adjoint and involutive, and it commutes with $K$ because $K(ca,cb)=K(a,b)$. `projection_of_seam` then gives $P=(1+J)/2$, and `sector_traces` the two compressed traces. `paired_trace` is the endpoint identity $\operatorname{Tr}(JK^t)=\sum_a(K^t)(ca,a)$.

## 3. The Wilson inputs, one by one (assignment 19)

1. **The original Wilson price.**
   - In the November construction, $\mathrm{price}(g)=1-\frac1N\operatorname{Re}\operatorname{Tr}g$; this is A10 `delta_price`, with $\delta(p)=2(1-p)$.
   - The weight is $e^{-\beta\,\mathrm{price}}$. The constant offset $e^{-\beta\cdot\#\text{plaquettes}}$ cancels in every cost, because each cost compares a box with its double.
   - Declarations read independently:
     - R56 `realBox_pos` (positivity);
     - R57 `rotated_box` (invariance under every permutation of the sides, which supplies `Swap` for $Z$);
     - R55 `box_axis` (the box integral equals the transfer partition along any axis $a$);
     - R54 `graph_positive` (a positive semidefinite sample for $\beta\ge0$) and `graph_trace_limit` (one sampled sequence for every $t>0$).
   - Together they supply `Positive Z`, `Swap Z i` and `Along Z i`, up to taking real parts of the complex traces.
   - **Verdict: matches; available in 4.32, not yet ported.**
2. **The signed plaquette, including period one.**
   - A10 `signedEnergy` replaces the price by $\mathrm{price}+\delta=2-\mathrm{price}=\mathrm{price}(-g)$ on one stack: the plaquettes of the twist plane at $x_k=x_l=0$, for every value of the other coordinates.
   - For SU(2) this is the center-flipped plaquette. The weight stays positive, so $V>0$ is automatic.
   - With period one along the transfer axis, the stack plaquette closes on the same spatial link, and the paired trace at $t=1$, $\sum_a K(ca,a)$, carries this signed weight.
   - **Verdict: correct form; the identification of `signedBox` with A08's $V$ is not yet made.**
3. **Symmetry of the doubled quadrature.**
   - Haar measure is invariant under multiplying the crossing links by the center element. A quadrature that adjoins the center image of each node, with equal weights, therefore still converges to the link law.
   - The sample of a positive kernel with positive weights stays positive semidefinite.
   - **Verdict: valid; to be constructed** (R54's `graphQuad` is not closed under the center action as stated).
4. **Equality of the two endpoint weights.**
   - $K(ca,cb)=K(a,b)$ holds for the Wilson transfer kernel. Each plaquette contains zero or two flipped links, and $-1$ is central, so no plaquette changes; the spatial half-weights are invariant too.
   - On the sample, the property also requires equal quadrature weights at $a$ and $ca$, which item 3 provides.
   - **Verdict: true; to be constructed.**
5. **Strict odd-sector positivity, $V<Z$.**
   - It amounts to $O=\operatorname{Tr}(P_1T^t)>0$. That needs a nonzero odd electric-flux sector, which a Polyakov loop in direction 2 provides, together with strict positivity of the Wilson transfer operator on it.
   - This is the paper argument of R107b §4. It is not kernel-checked, and as the note says it is distinct from the signed trace representation.
   - **Verdict: true by a paper argument.**
6. **Transverse twisted transfers (`v3`, `v4`).**
   - Along axis 3 or 4 the twisted plaquettes are spatial. The transfer is $W^{1/2}KW^{1/2}$, with $W$ the twisted spatial weight, which is positive and gauge invariant, so it is positive. According to the author, R54 `graph_step_positive` accepts such a half-weight; I did not reread that declaration.
   - The trace limit must still be identified with $V$ on mixed rectangles.
   - **Verdict: true by a paper argument; needed as a separate input (Section 4); not constructed.**
7. **Quantifiers.**
   - All R112 and R118 fields are required on every natural box, and the zero extension supplies them, as A05r recommends in its fifth substantive finding. Applying the records to the clamped original function would fail on a zero first side.
   - The R118 conditional fields `base` and `plane` take the premise $p_1\le\frac1{200}$ at the same $(n,c,d)$.
   - **Verdict: correct.**

**Remaining 4.32/4.35 attachment.** A08 is checked in 4.35 against 4.35 copies of R107, R112 and R118. The Wilson declarations of items 1–6 are in the pinned 4.32 development, or not yet written. The bridge needs:

- a port of R54–R57 into 4.35, or of A07 and A08 into 4.32;
- the twisted counterparts of `box_axis`, `rotated_box` and `graph_trace_limit` for `signedBox`;
- the center-doubled quadrature with its paired endpoint limit;
- strict odd-sector positivity.

## 4. Examples

1. **The author's rank-one countermodel, rechecked.**
   - $Z=1$ and $V=2^{-x_1x_2x_3x_4}$, with $1\times1$ positive transfers in every direction.
   - At $(1,2,1,1)$, $V=\frac14$ and $\rho=\frac{3/4}{5/4}=\frac35$, while $p_1(\log Z)=0\le\frac1{200}$. So `base` fails, and no common center seam exists (`missing_common_center`).
2. **A second exact example: a paired kernel without transverse twisted positivity.**
   - Take $K=\frac12\begin{pmatrix}1+\lambda&1-\lambda\\1-\lambda&1+\lambda\end{pmatrix}$ with $0\le\lambda<1$, and $c$ the swap of the two indices.
   - Then $K=P_++\lambda P_-$ and $J=P_+-P_-$, so $\operatorname{Tr}K^t=1+\lambda^t$ and $\sum_a(K^t)(ca,a)=1-\lambda^t$.
   - With $\lambda=r^{w}$, where $w$ is the transverse volume, this is an exact `PairedWilsonTrace` along axis 1 for $Z=1+r^{\mathrm{vol}}$ and $V=1-r^{\mathrm{vol}}$. Then $E=1$ and $O=r^{\mathrm{vol}}$, and both are symmetric.
   - `base` and `plane` hold in this example, `plane` with constant $1$, since $\rho(2n,4n)=\rho(n,2n)^4$. `base` holds with $\rho\le0.00251$ whenever $P\le\frac1{200}$, consistent with A08's $\frac1{300}$.
   - But $V$ has no positive transfer along any axis. Its cost $2\log(1-s)-\log(1-s^2)=\log\frac{1-s}{1+s}<0$, so `v3` fails.

   Hence the transverse twisted transfers cannot be dropped from A08's premises; their status for Wilson is item 6 of Section 3. The example also shows the raw axis-1 cost of $\log V$ is negative, which is why `plane` uses the sector logarithms.

## 5. Proposed clarifications (not blocking)

1. State in the note that the raw $\log V$ does not satisfy the two-direction hypothesis along the twist axis, citing example 2, so that the use of sector logarithms is visibly necessary.
2. Add the strong-coupling input now available: YM-R129 gives the full SU(2) Wilson seed $\kappa(2)\le\frac1{80}$ for $\beta\le0.326$. That is an R112 starting seed at fixed strong coupling, once the bridge of Section 3 exists. It is not a continuum seed.

## Labels

| Statement | Label |
|---|---|
| Replay and axioms | **reproduced** (kernel replay by a second family) |
| Sections 2 and 3 | a review by a second family; the field maps are **reproduced** by hand; the Wilson verdicts are paper arguments |
| Section 4, example 1 | **reproduced** by hand (the author's kernel check) |
| Section 4, example 2 | exact paper example, not kernel-checked |
