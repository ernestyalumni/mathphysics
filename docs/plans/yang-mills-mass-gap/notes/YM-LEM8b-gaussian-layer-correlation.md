# YM-LEM8b — Polynomial Gaussian end-layer correlation for local curvature energies

Proposed analytic result, December 19, 2026. Declared dependency: YM-LEM8 at `5d7fcb713`. Uses the conditional energy-quotient conventions of YM-LEM7 at `a1d99bc3`, the all-function recursion of YM-D1 at `4c5ef6c3` (review `9b50644aa`), and YM-AXP Lemma 7. A separate proof review is required. Paper only.

For the Gaussian coarse law with ordinary Maxwell energy Q, opposite lost layers have conditional maximal correlation bounded by a transverse-size-independent constant divided by their separation. For the effective energies S_k of the linear-averaging tower in LEM8, there are constants A<infinity and alpha>0 independent of k, torus size, box size, and offset, with end-layer correlation at most A s^(-alpha) at fine thickness s. Together with LEM8, this gives a summable averaged Gaussian (X) bound for the tower and hypothesis (D) for all square-integrable physical coarse functions. The exponent in the effective-kernel argument is conservative. The estimate is compatible with the masslessness of the Gaussian law and gives no Wilson mass-gap result by itself.

## 1. Touched-link geometry and conditional precision

Work on a periodic coarse lattice of side L, with boxes contained in an interval of length at most L/2 in each coarse coordinate. In particular this includes the fitting boxes on the fine torus of side 2n'+4 used by YM-LEM7 when the coarse block factor is two. The longest time-coordinate interval of active plaquette bases below must have diameter at most L/2. In a larger box approaching its own periodic image, the bound here uses separation on the torus instead of unwrapped thickness.

For a box in one coordinate direction (call it time), write t=1,...,m for its transverse spatial slices. There is a common transverse rectangle B of coarse sites. For each spatial direction i let E contain all links in direction i based in B, and optionally also the entering links based at the negative i face immediately outside B. The option can vary by direction but is constant along the time interval. Let E also denote the Euclidean coordinate space of spatial fields on these links, extended by zero to the full transverse torus. The temporal variable b_t is supported on B for t=1,...,m, with an optional entry b_0. Set a_0=a_{m+1}=0 for the spatial fields. The optional entry is either fixed to zero or freely varies on B. These are geometrical supports of link fluctuations, not of plaquette fluxes.

There are two relevant fine-to-coarse touched sets.

- For a canonical straight path of length two, a coarse link of direction i and base y is touched when one of the fine base positions 2y, 2y+e_i belongs to the fine rectangle. The transverse coordinates y_j for j!=i must have 2y_j in the corresponding fine intervals. Along i the interval is the same except for a possible extra lower coarse base when the first fine coordinate is odd. Thus the coarse set has the above form: the transverse interval in each coordinate contains its even fine sites, with the optional entering links determined by lower fine parity.
- For the declared domain of the linear block average, a pair (y,i) touches if B_y union B_{y+e_i} intersects the fine rectangle. The blocks intersecting that rectangle form a product of coarse intervals, and the touched links are those with at least one endpoint in that product. All the entry options above are then present.

If a transverse interval has no even fine coordinate in the first case, B may be empty, while E can still contain links in a direction crossing that interval. The formulas below apply with the zero temporal scalar space. If there are fewer than three transverse spatial time slices use the trivial correlation bound one. For larger fine thickness s the number m of coarse slices is at least floor(s/2) for both maps.

After removing the first fine layer, a lost coarse link belongs to a_1, b_0 or b_1. After removing the last fine layer, a lost coarse link belongs to a_m or b_m. These inclusions are sufficient. For the straight path, a lost lower entering temporal link occurs when the first fine coordinate is odd, and a last temporal link is lost when the last coordinate is even; a fine removal can lose no link. For the linear average, removing a whole intersecting block at the first end loses its spatial slice and entering temporal link, and doing so at the last end loses its spatial slice and exiting temporal link. Inclusion of b_1 at the first end permits the based-link coarse box convention as well.

Condition on the common coarse exterior, with physical fluctuations supported in the touched-link rectangle and divided by its null gradient directions. A conditional physical linear innovation from either smaller exterior has, on that fluctuation space, coefficients supported on the corresponding lost links. Indeed its original coefficients are supported on the smaller exterior, and subtraction of the common exterior information does not change the restricted functional. One may bound the norm on the larger space of all physical linear forms on these lost links. This is the local constrained quadratic-energy quotient, as used in YM-LEM7 E1 and LEM8 Section 3. It is not the Gaussian defined by imposing a nonlocal condition such as zero total field after freezing link coordinates. A conditional mean due to nonzero frozen fields drops out of the covariance.

For clarity, in the global energy quotient let N be its nullspace (including any flat directions), and let R_ext be restriction of link coordinates to the exterior. The exterior physical linear forms are precisely the supported coefficient vectors that annihilate N, or equivalently all linear forms on exterior coordinates orthogonal to R_ext N. Their common kernel in the global quotient therefore consists of classes with R_ext a in R_ext N. Subtracting an element of N yields a representative supported in the touched set. The remaining equivalence in that set is exactly N intersect the supported fields. This linear-algebra identity justifies the use of the constrained precision even when the exterior is described by physical forms instead of recorded link representatives. It also shows why subtracting a common exterior form has zero restriction to the supported representatives.

## 2. Complete the temporal squares

Use the transverse Euclidean gradient D from scalar functions supported in B (extended by zero) to *all* transverse edges. Thus D sees boundary edges on both sides of B, even if some cannot fluctuate. On a proper nonempty B it is injective. On an empty B all scalar terms below are absent. Write d_sp for the transverse curl on that full transverse lattice.

The exact ordinary Maxwell energy on the supported fluctuations is

```
Q = ||a_1||²                                      [if b_0 is fixed]
    + sum_{t=1}^m ||a_{t+1}-a_t-D b_t||²
    + sum_{t=1}^m ||d_sp a_t||² .
```

If b_0 is free, replace the first term by ||a_1-D b_0||². This identity is a partition of all plaquettes into their temporal planes, including the entry and exit plane, and the purely transverse planes. In particular there are no omitted exterior plaquettes whose curl can see a fluctuating link.

Let D^+=(D*D)^(-1)D* on the scalar space and let P be the orthogonal projection onto its gradient complement. Set

```
J=P|_E,    M=J*J,    G=ker(J),    V=E⊖G,
a_t=v_t+g_t,         v_t in V, g_t in G,
r_t=b_t-D^+(a_{t+1}-a_t)  (for each free b_t).
```

The magnetic curl kills G since G=E intersect im D. The temporal curvature at every free b_t is exactly

```
F_t=J(v_{t+1}-v_t)-D r_t .                    (1)
```

Its two terms are orthogonal. Set v_0=v_{m+1}=0. Where the entry is fixed the curvature is a_1=v_1+g_1 instead. In this case g_1 is an independent Euclidean energy coordinate and the remaining g_t, t>=2, are null. If the entry is free, every g_t is null. Indeed varying such a g_t is a gradient of a scalar at that time slice supported in B, with its transverse gradient in E, and changing the two adjacent temporal links by the corresponding differences leaves (1) unchanged. The permitted times are exactly those for which both adjacent temporal links are free. Conversely the completed energy has no other nulls: a zero energy fixes every D r_t to zero and every J difference to zero, fixes g_1 in the fixed-entry case, and forces v_t=0 from v_0=0 and the injectivity of J on V. This both identifies the constrained nullspace and proves that the remaining coordinates parametrize the quotient. Choose the representative in which all null g_t vanish.

In these coordinates the first group of lost-link physical linear functionals depends on v_1, v_2, the free r_0 and r_1, and g_1 if retained. The last group depends only on v_m and r_m. To see this, use a_t=v_t except for the possible first g_1, and recover b_t=D^+(a_{t+1}-a_t)+r_t in the chosen representative. This is legitimate for physical linear forms irrespective of how they extend to global gauge-invariant observables. In particular no observable in the last group sees the unphysical cumulative temporal gauge parameter.

Use Q as a squared norm on the quotient. The same identities give the important bound

```
sum_{t=0}^m ||J(v_{t+1}-v_t)||² <= Q.          (2)
```

This also holds with fixed entry because ||Jv_1|| <= ||v_1||. In all cases the construction uses D^+ only as an exact change of coordinates. No bound on its norm, or a transverse Poincare gap, is needed.

## 3. Ordinary Q: comparison to a Dirichlet chain

For Q, all the r_t and any retained g_1 are mutually independent Gaussian coordinates, independent of the v chain. Write w_t=M^(1/2)v_t, using M restricted to V, and H=M^(-1/2)(d_sp|_V)^*(d_sp|_V)M^(-1/2)>=0. This turns the remaining energy into a matrix-valued Dirichlet chain:

```
sum_{t=0}^m ||w_{t+1}-w_t||² + sum_{t=1}^m <w_t,H w_t>
+ <w_1,(M^(-1)-I) w_1> if the entry is fixed.
```

The first extra diagonal term is positive semidefinite, since J is a contraction. For m>=3 the independent r and g coordinates contribute no correlation between the enlarged end groups from Section 2. The Markov property of this tridiagonal precision gives the same largest canonical correlation between (w_1,w_2) and w_m as between w_2 and w_m. Indeed the part of a first-group linear form orthogonal to w_2 is conditionally independent of w_m by the chain factorization.

Increasing the first diagonal block from the ordinary Dirichlet value can only decrease the latter correlation. Eliminate w_1: the extra first block increases the Schur diagonal at w_2, leaving all other blocks unchanged. Eliminating the intermediate w_3,...,w_{m-1} then leaves the same extra positive semidefinite block only at w_2. For a positive two-end precision with blocks A,-C,-C*,B, the largest canonical correlation is ||A^(-1/2) C B^(-1/2)||. This follows by whitening the precision diagonal and then making a singular-value decomposition of its off-diagonal block: each two-coordinate precision has diagonal one and coupling c, and its normalized covariance has correlation c. The squared norm is the largest eigenvalue of B^(-1/2) C* A^(-1) C B^(-1/2), which decreases under increasing A. The same argument with left endpoint w_1 applies when only that slice is used.

In the Dirichlet baseline diagonalize H, put 2 cosh(theta)=2+lambda for each eigenvalue lambda>=0, and invert the scalar tridiagonal chain. Its entry i,j for i<=j is

```
sinh(i theta) sinh((m+1-j)theta) /
    [sinh(theta) sinh((m+1)theta)] .
```

For theta=0 take the continuous limiting ratio. At endpoints 2,m the squared canonical correlation is

```
sinh(2 theta) sinh(theta) /
    [sinh((m-1)theta) sinh(m theta)] <= 2/[m(m-1)].
```

The inequality uses the monotonicity of sinh(x)/x for x>=0, and holds in the theta=0 limit. At endpoints 1,m the unsquared correlation is sinh(theta)/sinh(m theta)<=1/m. Thus r<=sqrt(2/[m(m-1)])<=2/m under the enlarged end-layer inclusion and m>=3. For the declared averaging domains the first group depends only on v_1,r_0 because it loses the entering link and first spatial slice, so r<=1/m. The estimate is an upper enclosure in all transverse sizes and all offset classes, unlike the numerical lower Ritz values in YM-D1.

## 4. Effective nonlocal curvature energy: a weighted estimate

Assume the constrained energy is S(a)=<da,K da>, with

```
Q <= S <= Lambda Q, Lambda>=1,
sup_i sum_j |K_ij| <= M_0,    sup_j sum_i |K_ij| <= M_0,
sup_i sum_j dist(i,j) |K_ij| <= M_1,
sup_j sum_i dist(i,j) |K_ij| <= M_1 .          (3)
```

The indices are plaquette bases and orientations, and dist is the torus lattice distance of the bases. These conditions follow uniformly for the periodized effective kernels in LEM8 Section 4, with Lambda=256: the source theorem on effective locality (Hexagon v7, main.tex around 25699) gives absolutely convergent exponential bounds on the infinite-lattice coefficients, and the wrapped distance is no greater than that of any representative in their periodization. The proof below only needs the first absolute moment. It does not require K to be local in one time slice, nor the conditional residuals from (1) to remain independent for S.

Take 0<alpha<=1/5. Set W_t=max(1,t/2)^alpha for t=1,...,m and W_0=1, and use weights W_t on plaquettes based at time t. Denote by W_F this weight operator on the active plaquette bases. The compression of K to these bases gives the identical energy on supported fluctuations. Define an invertible quotient-coordinate operation W_A by multiplying v_t, r_t, and any retained g_1 by their slice weights W_t. It is defined using the representative of Section 2 and is independent of any choice of the removed null coordinates. Equation (1) gives

```
W_F^(-1) d W_A a = da + E_+ a,
W_F d W_A^(-1) a = da + E_- a .               (4)
```

Both errors vanish on purely spatial plaquettes and on the fixed entry plane. On a temporal plaquette at a free b_t they are exactly Jv_{t+1} multiplied by W_{t+1}/W_t-1 or by W_t/W_{t+1}-1, respectively. The entry t=0 incurs no error (W_0=W_1=1); the exit has v_{m+1}=0. On interior planes t>=1 the absolute multipliers are at most alpha/t, since (1+1/t)^alpha <= 1+alpha/t, and truncating the first two weights to one can only decrease the ratio.

For any Hilbert-space sequence x_0=0, the elementary finite Hardy bound is

```
sum_{t=1}^m ||x_t||²/t² <= 6 sum_{t=1}^m ||x_t-x_{t-1}||².
```

In fact the squared norm of its partial sum at t is at most 2 sqrt(t) sum_{i=1}^t sqrt(i)||x_i-x_{i-1}||² by Cauchy-Schwarz with weights 1/sqrt(i). Summing t^(-2) and using sum_{t>=i} t^(-3/2)<=3/sqrt(i) proves the bound. Apply this to x_t=Jv_t and use (2) and (t+1)/t<=2. It follows that both errors in (4) satisfy ||E_+ a||,||E_- a|| <= sqrt(24) alpha ||a||_Q <= 5 alpha ||a||_Q.

For active plaquettes i,j the greater of W_F(i)/W_F(j) and its inverse is bounded by (1+dist(i,j))^alpha under the fitting condition. This follows from the Lipschitz bound for max(1,t/2), and the unwrapped coordinate difference is at most the torus distance when the active interval has diameter <= L/2. By concavity the absolute deviations of these ratios from one are bounded by alpha dist(i,j). The row and column Schur bound and (3) therefore give

```
|| W_F^(-1) K W_F - K || <= alpha M_1.       (5)
```

The same holds for the inverse conjugation. Combining (4) and (5),

```
| S(W_A^(-1)u,W_A v) - S(u,v) |
 <= alpha [M_1 (1+5 alpha)^2 + M_0 (10+25 alpha)]
       ||u||_Q ||v||_Q
 <= alpha (4 M_1 + 15 M_0) ||u||_Q ||v||_Q.   (6)
```

Here S(u,v) is the symmetric bilinear form. To verify the first line, conjugate K between the two factors in (4), bound its difference from K by (5), and expand the remaining two error terms and their product against ||K||<=M_0. There is no commutation assumption between K and the constrained curvature subspace.

Choose

```
alpha = min(1/5, 1/[2(4 M_1+15 M_0)]) .
```

If the denominator is zero take alpha=1/5 (the coercivity assumption already excludes this in a nontrivial quotient). Then the nonsymmetric conjugated bilinear form satisfies

```
S(W_A^(-1)u,W_A u) >= (1/2) ||u||_Q².         (7)
```

Let f be any first-layer physical linear form and u_f its S-Riesz representative, i.e. S(u_f,v)=f(v) for every quotient vector v. Let u_W=W_A u_f. By Section 2 and W_0=W_1=W_2=1, f(W_A v)=f(v) exactly. Thus (7) gives

```
(1/2)||u_W||_Q² <= S(W_A^(-1)u_W,W_A u_W)
                  = f(W_A u_W) = f(u_W),
||u_W||_Q <= 2 ||f||_{Q*}.
```

For any last-layer form g, Section 2 implies g(W_A^(-1)v)=W_m^(-1)g(v). Hence

```
|g(u_f)| <= 2 W_m^(-1) ||f||_{Q*} ||g||_{Q*}
         <= 2 Lambda W_m^(-1) ||f||_{S*} ||g||_{S*}.   (8)
```

The last step follows from S<=Lambda Q by dual norm comparison. The left side is the conditional covariance up to the common Gaussian energy convention factor, which cancels in canonical correlations. The dual norms in S are the conditional standard deviations up to that same factor. Thus the maximal canonical correlation is at most min(1,2 Lambda max(1,m/2)^(-alpha)). The argument controls every linear form, including modes that are poorly conditioned in link coordinates. Normalization was by the constrained curvature energy throughout.

Since m>=floor(s/2), the fine-layer bound has the asserted form r_s<=min(1,A s^(-alpha)) with a constant depending only on the bounds (3). Small m or s, or an empty end group, use r<=1 (or zero for an empty group). Independent Gaussian color components have the same maximum because their linear spaces sum orthogonally.

## 5. All functions and averaged Gaussian (X)

The conditional Gaussian result of YM-D1 Lemma 1 identifies the norm of the opposite-exterior innovation product on all of L² with the largest canonical correlation of the physical linear subspaces. This identification holds also if the exterior is fixed at a nonzero value, because the conditional covariance is deterministic. Therefore the bound of Section 4 supplies the constants for the translated-box recursion of YM-D1 Proposition 2.

For one coordinate width s in fine layers, take Gamma_2=1 and Gamma_s=1+(1-r_s)^2 Gamma_{s-1}. The recursion gives a one-layer loss at most 1/Gamma_s of the averaged conditional variance. For 0<alpha<=1 and r_s<=A s^(-alpha), Gamma_s>=c s^alpha with c>0 uniform in all the other widths and scale indices. To check this explicitly choose s_0 so 2A s^(-alpha)<=1 for s>=s_0, and c<=min(s_0^(-alpha),1/(2A+1)). Gamma_s>=1 handles the initial finite range. For s>s_0 the induction uses

```
Gamma_s >= 1+c(s-1)^alpha -2Ac ((s-1)/s)^alpha
        >= c s^alpha +1-(2A+1)c >= c s^alpha .
```

The second inequality uses s^alpha-(s-1)^alpha<=1. The sum over all fine positions includes both parities. The box with the first layer removed and the box with the last layer removed are translates of the same smaller shape in that sum, even though a particular local touched-link pattern depends on parity.

Successively remove 2j fine layers in each of the four directions from a cube of width n'. For n'-2j>=2, the loss delta of (D) is bounded by

```
delta <= min(1, 8j/[c (n'-2j+1)^alpha]).
```

This follows by adding the losses of the successive factors, each applied to the corresponding intermediate nonnegative variance sum, and using that all intermediate widths at the removal steps are at least n'-2j+1. It is an all-function inequality, uniform over box sizes, offsets in the translated sum, and effective scale k.

LEM8 gives screening epsilon_c(j) <= C exp(-b j) for j sufficiently large, when using the Gaussian linear-average tower and uniform kernel bound. YM-AXP Lemma 7 then gives

```
rho_bar <= epsilon_c(j) + sqrt(delta).
```

Taking j=ceil(D log n') with D sufficiently large and n' eventually large enough for j<n'/4 yields rho_bar <= C' sqrt(log(n')/(n')^alpha). In particular along n'=2^l m_0 this bound is summable in l. For a single straight-path step with ordinary Q input, LEM8 Section 3 supplies its screening. The effective coarse law produced by that step must separately be checked against (3) to combine the two estimates in that particular case. The uniform tower conclusion uses the source's *linear average* effective kernels only.

## 6. Boundaries of the result and review request

- The statement is for a Gaussian constrained energy quotient and fitting boxes, for arbitrary square-integrable functions of the physical Gaussian observations. The layer proof does not transfer to compact nonlinear variables by formal linearization near the identity.
- Conditions (3) are a spatial first-moment kernel condition and a curvature coercivity assumption. Energy comparison alone cannot supply (5). No corresponding uniform Wilson-law hypotheses at increasing bare coupling are derived.
- The proof gives existence of a positive uniform exponent for the effective kernels. It supplies no useful explicit small-box constant unless the kernel moments are themselves bounded quantitatively. Ordinary Q has the stronger exact Dirichlet comparison of Section 3.
- Independently check the constrained nulls and physical end-group inclusions in Sections 1–2, the Hardy-weighted quotient conjugation (4)–(8), and the all-function layer summation in Section 5. In particular a reviewer should test an offset with the first temporal entry free but some transverse entries fixed, and the aligned declared-domain box with all entries free.
- Combining LEM8 and this packet proves the averaged estimate only for the Gaussian model whose effective kernels satisfy the stated comparison and moment bounds. No physical mass-gap or continuum claim follows.
