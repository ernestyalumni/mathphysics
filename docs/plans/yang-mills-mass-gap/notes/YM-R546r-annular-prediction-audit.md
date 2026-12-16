# YM-R546r. Red-team audit of the annular ordinary predictor

## Result

R546 at `ae6fa195` passes under the pinned joint coarse curvature tail.
Localized relative coercivity includes all path-comparison faces and all action plaquettes incident to a varied link. A constant-thickness enlargement contains both sets, including plaquettes straddling a wall.
The annular bridge comparison, inward kernel composition, disjoint witness estimate, and conditioning on retained coarse observations yield (1) without a whole-transverse-section bound.
At logarithmic tuning the physical buffer shrinks for a finite number of separated native marks whose exact finite-cutoff norms obey the stated polynomial bound.

## Labels

**Checked, conditional.** Independent same-family derivation audit. The first-step ordinary joint curvature premise and the native normalization premise retain their original status.

## Evidence

Read these pinned versions with `git show <pin>:<path>`.

- `mathphysics@ae6fa195:docs/plans/yang-mills-mass-gap/notes/YM-R546-ordinary-spacetime-prediction.md`.
- `mathphysics@c360d45d:docs/plans/yang-mills-mass-gap/notes/YM-R483b-locality-and-coercivity.md`, Section 1 for local path reach.
- `mathphysics@a262d0e0:docs/plans/yang-mills-mass-gap/notes/YM-R507-covariant-reference-fiber.md`, Sections 1–2 for the copied lift and all path-swap faces.
- `mathphysics@db10a0f0:docs/plans/yang-mills-mass-gap/notes/YM-R516-small-curvature-saddle.md`, Sections 2–3.
- `mathphysics@742fc687:docs/plans/yang-mills-mass-gap/notes/YM-R518-conditional-local-surgery.md`, Sections 2–3, and `mathphysics@04a2a62f:docs/plans/yang-mills-mass-gap/notes/YM-R524-conditional-boundary-influence.md`, Section 1.
- `mathphysics@afc408a4:docs/plans/yang-mills-mass-gap/notes/YM-R533-hard-fiber-transfer-gap.md`, full-layer midpoint comparison.
- `mathphysics@4d9762b3:docs/plans/yang-mills-mass-gap/notes/YM-R509-coarse-action-annealed-derivatives.md`, equation (4), and `mathphysics@3092a153:docs/plans/yang-mills-mass-gap/notes/YM-R473-wilson-joint-curvature-tails.md`, Sections 1–3.
- `mathphysics@750573fb:docs/plans/yang-mills-mass-gap/notes/YM-R545-native-trace-coarse-return.md`, normalization and finite support.

### 1. Annular saddle and crossing faces

For an arbitrary variable set \(I\), let \(\mathcal A(I)\) consist of fine action plaquettes whose word contains a varied free link.
It includes words straddling either wall of the annulus.
Let \(\mathcal S(I)\) be all the path-swap faces used by the tree-path quotient for each \(e\in I\).
Every face in either list, and each coarse square on which its copied reference depends, is within a fixed lattice distance of \(I\).
The tree paths live inside one cell or two adjacent cells and are independent of the topology of the annulus. They can enter its hole only within this fixed reach.
The coarse witness list must contain the corresponding coarse squares for both lists of fine faces. For a copied fine plaquette the reference word is identity or the coarse square across its two crossings.

For two fields \(U,V\) in the same fiber, matching outside \(I\), the relative quotient at \(e\) gives
\[
   d(U_e,V_e)
       \le C\sum_{p\in\mathcal S(e)\cap\mathcal A(I)}
                               d(P_p(U),P_p(V))
          +C\varepsilon\sum_{\ell\in\mathcal L(e)\cap I}
                               d(U_\ell,V_\ell),
\]
where \(\mathcal L(e)\) are the links in the conjugating paths and the comparator faces in \(\mathcal S(e)\) have angle \(O(\varepsilon)\).
Each plaquette outside \(\mathcal A(I)\) has zero plaquette displacement. These faces can still enter the conjugator error and must be tested.
Indeed for a fixed unit quaternion \(P\) of angle \(\pi/2\), rotating its imaginary axis into the opposite direction changes \(BPB^{-1}\) by angle \(\pi\) while the plaquette \(P\) itself has not changed.
The small angle of the spectator face is what produces the factor \(\varepsilon\) in the bound.

The paths have bounded incidence in both directions, so the block Schur estimate and absorption give a lower bound \(m\sum_{e\in I} d(U_e,V_e)^2\) from the relative cost summed over \(\mathcal A(I)\).
The actual energy excess also uses only \(\mathcal A(I)\), since all other plaquettes cancel.
At the copied reference, the relative cost's Hessian has the resulting positive floor.
Its difference from the actual Hessian is \(O(\varepsilon)\) in absolute block row and column sums by the R516 correction on those same plaquettes.
The restricted gradient is \(O(\varepsilon)\) in sup norm.
The finite-range inverse argument works on the principal set \(I\), with exponential entry bounds in the ambient metric and uniformly bounded row sums. It uses no regularity of the two walls.
This gives the artificial restricted stationary point with copied exterior and displacement \(O(\varepsilon)\), preserving smallness on the same stencils.
At this point the first variation of the correction vanishes in the \(I\)-directions by restricted stationarity. Its Hessian is \(O(\varepsilon)\) on the full principal balls.
This proves restricted global quadratic excess. Arbitrary coarse curvature away from the stencil thickening does not enter.

For the true exterior \(z\), use product principal logs at the artificial center, including the copied exterior as reference.
The mixed difference
\[
      H(u,z)-H(0,z)-H(u,0)+H(0,0)
\]
uses a bounded finite-range mixed Hessian and only the actual interaction boundary of the reset region.
Its bound is \(C\sqrt{AB}\) for inside squared log norm \(A\) and boundary squared log norm \(B\).
The reset compares numerator and denominator at the same actual \(z\) and pays both \(B\)-terms on \(B\le\eta A\).
In \(H(u,0)-H(0,0)\) all non-reset logs are at the artificial center, so the restricted quadratic excess applies.
For a fixed positive bad radius the first-good-shell argument has a fixed maximum radius by geometric volume growth versus exponential forced norm growth.
It therefore works inside \(I\) for all sufficiently interior links, uniformly in the actual arbitrary fine exterior.
No assumption that the actual endpoints are small enters this calculation.

### 2. Radial positive kernels and the interface estimate

Use the distance from the central cell in the periodic sup metric, which agrees with the lifted coordinate distance in the box.
It is 1-Lipschitz in the ambient lattice distance. On successive layers of thickness at least the range of the fine variable stencils, every action term is internal to one layer or connects neighboring layers.
The local forest disintegration has a product Haar base with no remaining global constraint on the free links at fixed \(W\).
Thus after allocating single-layer weights into adjacent kernels, the ring-free inward layer chain has positive kernels \(K_j(x_j,x_{j-1})\) and a fixed positive inner weight \(q_0(x_0)\).
Define
\[
     q_j(x)=\int K_j(x,y)q_{j-1}(y)\,d\rho_{j-1}(y),
 \qquad
     P_{j\to j-1}(x,dy)
          =\frac{K_j(x,y)q_{j-1}(y)}{q_j(x)}\,d\rho_{j-1}(y).
\]
These kernels do not depend on the outer endpoint.
If exterior fields induce a distribution on the first layer, it is simply an initial mixture of its states.
Conditioning on the inward endpoint of a window cancels the \(q\) factors in the bridge path density up to its common endpoint multiplier.

For a good \(2k\)-layer window, place the midpoint layer \(J\) and central smaller annulus \(Q\) with both walls a distance comparable to \(k\) from the arbitrary endpoints.
By the preceding reset and a union bound, the cost of a bad link in \(Q\cup\partial Q\) is at most \(C(k+1)(1+R)^{d-1}e^{-b\beta}\).
The factor is the ordinary shell volume bound, counting every link direction at once.
After paying this event, both walls have small logs and conditioning the inside to the good balls gives a common convex product chart.
For any bounded test on \(J\), its conditional mean over the \(J\)-balls is a function only of the interaction boundary of \(J\) with Lipschitz norm at most \(C\beta(1+R)^{(d-1)/2}\) times the test bound.
A varied-boundary energy score on either wall has Lipschitz norm at most \(C(1+R)^{(d-1)/2}\) by finite incidence.
The radial distance difference gives ambient separation of order \(k\) from the boundary of \(J\).
The weighted chart estimate, with its inverse-\(\beta\) factor and with the \(\beta\) from differentiating the density, yields \(C\beta(1+R)^{d-1}e^{-ck}\) times the test bound.
These two costs prove the common midpoint estimate with no dependence on an outer transverse section.

Mixing over the inward endpoint with its law under \(P\) keeps the midpoint within \(\delta_R\) of the same law for each input state. Hence the window's midpoint transition has Dobrushin coefficient at most \(2\delta_R\).
Continuation inward contracts TV. Compose the windows using the same inner weights throughout.
Bad windows and intervening layers have the trivial coefficient one. This is a one-sided inward nesting with fixed inner weight and a single outer boundary distribution.

### 3. Witnesses and equality of the local predictor

Choose window gaps wider than twice the fixed reach needed for the coarse witness stencils.
This can be implemented with constant extra padding independent of \(R,k\); the witness lists then contain pairwise distinct coarse plaquettes across windows.
Their size is \(O((k+1)(1+R)^{d-1})\) per window.
Expanding the union over one witness per bad window and using the R509 joint bound yields
\[
   \mathbb P(\text{all specified } s\text{ windows bad})
       \le [C(k+1)(1+R)^{d-1} e^{-b'\beta}]^s .
\]
In particular this step cannot be obtained by multiplying one-face tail probabilities without the joint premise.
For \(k=\lceil A\beta\rceil\), increase \(A\) and shrink \(\theta\) so that both \(2\delta_R\) and the per-window witness bound are exponentially small in \(\beta\) under \(\log(1+R)\le\theta\beta\).
Expand the product of \(2\delta_R+\mathbf1_{\rm bad}\) as in the source.
There are order \(R/(1+k)\) windows outside a fixed-size core, up to an additive constant. This gives \(C e^{-g(R-C_0\beta)_+}\).

Retain all coarse bonds entering any fine action term touching the box, all coarse witness plaquette stencils, and the coarse inputs of the mark in its rooted representation.
The needed paths and inputs have fixed thickening.
At fixed local retained values \(w\), all completions give the same conditional inside-density formula with the fine interaction boundary as its only external argument.
The interior core function, the kernels, and their common midpoint constructions therefore depend on \(w\) and the specified fine boundary, with no further coarse inputs.
The conditional expectation \(F_R\) is the average of this function over the conditional distribution of the fine exterior and the omitted coarse values at that \(w\).
For any two possible boundary values the propagated row bound gives the same diameter estimate. The distance to the average is at most this diameter, also for complex marks by the triangle inequality.
This is precisely the conditional \(L^1\) estimate (1).

### 4. Scope for native and reflected marks

The product telescoping uses the full rooted support of each mark, after the fixed forest-size thickening.
The other fine insertion supports must lie outside the current box and all coarse-only replacements are measurable in \(W\).
In particular gauge-invariant fine marks can be written on their rooted supports. For a mark presented before gauge fixing, its conditional gauge average can be used in (1); a product comparison must also ensure that no retained gauge variables couple the separated marks.

At fixed periods with positive physical separation, \(R\) of order \(\beta+\log(1/a)\) times any fixed constant fits around each mark at sufficiently small \(a\), and \(aR\to0\) along logarithmic tuning.
The condition \(\log(1+R)\le\theta\beta\) then holds eventually.
A larger fixed buffer constant overcomes any given finite polynomial product of exact native norms. Their growth rate remains a separate assumption in this application.

For a reflection-invariant plane mark a translated residual can also be paired with its reflected adjoint across a plane outside its tested fine support.
Place the whole retained coarse box on the chosen half lattice, with its fixed thickening, and use the fact that the reflected fine support is outside the tested box.
The reflected predictor is \(W\)-measurable. This gives the same small reflected square in the ordinary finite-period law.
Fixed-section cylinder TV convergence from R537 supplies the vacuum version for that section, with the residual estimate uniform in the total transverse area wherever the local box fits.
This observation leaves the ordinary coarse-prediction spectrum unchanged as an open input.

## Not done / not checked

No different-family review, numerical measurement, or formal verification.
R546 is conditional on the ordinary joint curvature input and is a one-step prediction comparison.
It supplies neither the bound on the exact native terminal and threshold factors nor physical infrared control of the coarse predictions.
