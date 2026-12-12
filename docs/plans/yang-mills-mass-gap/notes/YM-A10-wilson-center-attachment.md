# YM-A10. Wilson center attachment on finite four-dimensional tori

## Result

For the defining representation of \(SU(2)\), every positive periodic rectangle and every \(\beta>0\), the full Wilson integral \(Z\) and the integral \(V\) with one based vortex stack satisfy \(0<V<Z\).
At \(\beta\ge0\), one sequence of positive matrices gives both partition functions by ordinary and paired traces at every fixed positive time.
Transverse cuts of the same \(V\) have ordinary positive matrix approximants.
At \(\beta>0\) these results instantiate the complete R112 and R118 finite hypothesis records.
The proof of strictness uses a separating moment of the electric kernel and the second odd trace.

## Labels

**Kernel-checked.** All theorem names below without a namespace prefix are in `YM.GraphWilson.Seam`. The positive integrals are `positive_Z` and `positive_V`, strictness is `strict_su_two`, and the finite transfer statements are `ordinary_axes`, `su_two_paired` and `transverse_along`. The joint conclusion is `su_two_hyp` in `StrictWilson.lean`. Independent cross-family review is pending.

## Evidence

### The single full-field action

Coordinates are numbered 0 through 3. Each labeled plaquette \(P\) contributes \(\exp(-\beta p(P))\), with \(p(P)=1-\operatorname{ReTr}(P)/2\). The link measures are independent probability Haar laws. `WilsonAttachment.lean` defines `Z` and `V` as the real parts of full-field integrals. For \(V\) only the plane \((0,1)\) at \(x_0=x_1=0\) receives a correction. `FieldVortex.lean` adds \(2(1-p(P))\) to each such price, so the resulting price is \(1+\operatorname{ReTr}(P)/2\). Swapping the plane axes inverts the plaquette and preserves the price. The full-field proof uses `rotation_box` and `swap_box`. `sides` supplies a positive default for a zero length. The public functions `YMA08.lifted` and `YMA08.physicalFlux` perform their own zero extension, so this default plays no role in the asserted records.

The pinned defining group is the determinant-one subgroup of \(U(2)\). `WilsonSeam.lean` constructs its actual matrix \(-I\) as `minusI`. More generally `Minus G` supplies \(z\) with \(G.\mathrm{mat}(z)=-I\). Injectivity makes \(z\) central, nontrivial and of order two. On a spatial slice perpendicular to axis 0, \(c\) multiplies each axis-1 link based at \(x_1=0\) by \(z\). This is a free continuous measure-preserving involution. Parallel signs cancel on spatial plaquettes, including coincident links, and `flip_transfer` gives \(K(cX,cY)=K(X,Y)\).

`VortexCut.lean` proves `signed_axis` from the original product Haar cut. `signed_cycle` in file `WilsonTwist.lean` uses \(K(cX_0,X_1)\) at time zero, followed by ordinary transfers. Exactly the marked mixed plaquettes acquire a sign. This places the stack at the declared base without translating the integration variables. When \(t=1\) there is a single integration variable and the integrand is \(K(cX,X)\). The endpoint identity also gives \(K(cX,X)=K(X,cX)\). On a cut through axis 2 or 3 the stack is wholly spatial. `transverse_axis` and `spatial_limit` realize the same \(V\) with the altered spatial half-weights and the original electric factor.

### A common equivariant mesh

The construction in `OrbitQuad.lean` differs from the doubled sampling law in A09. On the compact slice, \(d(X,cX)\) has positive minimum. A fixed sufficiently fine finite partition \(B\) therefore gives \(B(X)\ne B(cX)\). Comparing these labels measurably selects exactly one representative \(r(X)\) per pair. At order \(q\), label \(X\) by the cell of \(r(X)\) in the ordinary shrinking partition and the Boolean recording which side it belongs to. Keep the corresponding ordinary tag on one side and its transform on the other.

The mass is the measure of the preimage of a **label**. Coincident tags remain distinct labels. The involution exchanges preimages exactly, so paired masses agree even for empty cells. The sampled point converges to \(X\) by continuity of \(c\). `YM.Analysis.OrbitQuad.trace_limit` uses dominated convergence on the finite product and the pinned finite trace identity. In `WilsonPaired.lean`, equal square-root weights turn the first transformed kernel into row \(j(i)\) of the ordinary matrix. Thus `ordinary_limit` and `paired_limit` give
\[
 \operatorname{tr} M_q^t\longrightarrow Z,\qquad
 \sum_i (M_q^t)_{j(i),i}\longrightarrow V .
\]
The order \(q\) is sent to infinity separately for each \(t>0\). The choice of the sequence and the pairing is independent of \(t\).

### A strict odd trace with no character calculation

1. Write \(1\) for the all-identity slice. A gauge field \(u\) with zero mixed cost between \(c1\) and \(1\) would have to transport \(u\) unchanged around the marked coordinate except for one multiplication by \(z\). Closing that circle forces \(z=1\). `OrbitSeparation.lean` proves this for every positive period by propagation along labeled links.
2. Put \(A(X,Y)=\sum_e (2-p(X_eY_e^{-1}))\). It is nonnegative and positive semidefinite as a kernel, since \(2-p\) is a constant plus a normalized real Frobenius inner product. With \(Y=1\) gauge transformed by \(u\), the score for \(X=1\) reaches \(2|E|\) at the identity. For \(X=c1\) it is strictly smaller everywhere, hence also at its maximum by compactness. Choose \(b\) strictly between the maxima. The ordinary score is above \(b\) on an open set of positive Haar measure. Consequently its integrated \(n\)-th power strictly exceeds its mate's for some \(n\). This is `strict_moment`.
3. For this \(n\), \(\exp(\beta A)-\beta^n A^n/n!\) is still a positive semidefinite kernel by the Schur product theorem and limits of finite partial sums. `ElectricRemainder.lean` removes exactly this term. Independent vertex-gauge averaging on both sides preserves positivity. Haar invariance collapses the two averages to the single physical one in `averaging_identity`. The residual two-point matrix on \(1,c1\) has equal diagonal entries and equal off-diagonal entries. Its diagonal dominates its off-diagonal. Restoring the deleted term with positive coefficient gives the strict inequality. The physical factor \(\exp(-2\beta |E|)\) and the two spatial half-weights are positive, and `diagonal_strict` gives \(\operatorname{Re}K(1,1)>\operatorname{Re}K(c1,1)\).
4. The continuous Hermitian kernel \(O(X,Y)=(K(X,Y)-K(cX,Y))/2\) has \(O(1,1)\ne0\). The two-cycle integral of \(|O(X,Y)|^2\) is therefore positive by full support. `OddSquare.lean` identifies it with \((Z(2)-V(2))/2\) using the A08 projector on exactly the same labeled matrices.
5. The positive odd approximants give nonnegative moments \(b_t=(Z(t)-V(t))/2\) and pass \(b_{t+1}^2\le b_t b_{t+2}\) to the limit for each \(t\ge1\). Starting at \(b_2>0\) gives \(b_1,b_3>0\) and inductively all positive times. `StrictPowers.lean` and `StrictWilson.lean` complete this argument. The proof works whenever the specified `Minus G` exists.

### Source mapping and replay

The evidence directory is `ledger/evidence/YM-A10`. `stage-pinned.py` checks byte hashes before staging. The upstream pin is `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464` in `SOURCES.md`. Relevant definitions are `YM/Gauge/MatrixGroup.lean` lines 20–23, 78, 112, 141 and 187, `YM/Next/FOUNDATIONS/SU2.lean` line 36, `YM/Analysis/Quadrature.lean` lines 22, 40 and 68, and `YM/TimeKernel/Trace.lean` lines 81, 90, 96 and 109. These are selected October sources rebuilt against Lean 4.35. The staged files substitute imports and extract the needed parts of the list, axis, site and group modules. Two quadrature proof calls use the current `Measurable.of_eval` signature.

The graph and cut inputs come from `YM-R54/GraphHeat.lean`, `YM-R54/GraphTorus.lean`, `YM-R54/GraphTrace.lean` lines 14–96, `YM-R55/AxisCut.lean`, `YM-R55/AxisEnergy.lean` lines 55–100, and the rotation prefix of `YM-R57/IsotropicBox.lean`. The staging script raises the elaboration budget, omits the unused cubic specialization and later rotation lemmas, and replaces the last reflexivity step of R55 `full_energy` by congruence for two extensionally equal finite enumeration instances. The Wilson prices, fields, integrals and transfer definitions are unchanged.

`WilsonAttachment.lean` builds the record of `YM-A08/PairedKernel.lean` line 48. The calls at `YM-A08/ZeroFaces.lean` line 96 and `YM-A08/PairedKernel.lean` line 65 give the records of `YM-R112/SeedAllWidths.lean` line 69 and `YM-R118/WideTori.lean` line 144. In particular the latter's plane estimate is conditional on the stated cost bound. It does not supply that bound.

The commands below use symbolic arguments for the pinned checkout, the ledger evidence root and a fresh staging directory. Run the second command inside the approved offline Lean 4.35 environment, with the two input trees read-only.

```sh
python3 "$EVIDENCE/YM-A10/stage-pinned.py" "$SOURCE" "$EVIDENCE" "$STAGED"
sh "$EVIDENCE/YM-A10/check.sh" "$EVIDENCE" "$STAGED"
```

The successful output is `lean-audit.txt` with SHA-256 `99c8824c002c84c8cdc1e331bab5511fa98b6b2ccdf0c4a3a03143a1a05ba272`. It records all 52 compiled input hashes and 149 axiom reports. The 68 reports in A10 include `su_two_hyp`, whose only axioms are `propext`, `Classical.choice` and `Quot.sound`. `SHA256SUMS` also covers the A10 drivers and has SHA-256 `1940a7e1951e0c20b8c2a607adde2f063893b8e760c5a2bcfa0c167fec2fd5ec`. To check the transcript and the public files, run

```sh
cd "$EVIDENCE/YM-A10"
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
sha256sum -c SHA256SUMS
```

The transcript checker matches the Lean header, module order, staged source bytes, printed declaration names and their allowed foundational axioms. It is a consistency check. The fresh source build performs the proof check.

## Not done / not checked

The argument does not establish the Rayleigh lower bound from A09, an explicit rate for the mesh limit or a lower bound uniform in the box. It supplies no initial full-purity inequality on a returning family. It checks no continuum construction, reconstruction, uniqueness or physical mass gap. The zero-coupling paired trace remains valid, but the strictness claim requires \(\beta>0\). This is a source-level attachment to the stated finite definitions, without replaying the entire upstream project or the later November submission.
