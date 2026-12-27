# YM-PAIR1e. Directed one-field disk certificate with rational coordinates and one-dimensional integration

**Status.** Implementation design only, based on the strict-half reduction `d8074fba2` and registered exploratory grid `00aa5b973`. No field is selected and no code, grid calculation, numerical test, or GPU work was performed for this note. The selected field, threshold, error budget, implementation and independent reader must be frozen after the exploratory selection seals and before a directed run. The target is a certificate of the strict-half sign at one field, not a parameter-domain result.

## 1. Keep exact marginal denominators

At rational \(\beta=11949/5000\), let \(Z(r)=\int_{S^3}e^{r x_1}\,dx\). Use normalized probability Haar on both variables. The true compact singular operator on the two unweighted Haar spaces has kernel
\[
 S(x,y)=\frac{e^{\beta x\cdot y}e^{b\cdot x/2+d\cdot y/2}}
                  {\sqrt{Z(|d+\beta x|)Z(|b+\beta y|)}}.
\]
Its norm is one and its second singular value is the actual maximal correlation \(\rho\), as in PAIR1e §2. Keep these exact denominators and replace only the central numerator by the rational-coefficient polynomial
\[
 \widetilde K_J(x,y)=\sum_{j=0}^{J} \widetilde a_j U_j(x\cdot y),\qquad J=10.
\]
The exact central coefficients at this cap are
\[
 a_j=(j+1)\frac{2I_{j+1}(\beta)}{\beta}
    =(j+1)(\beta/2)^j\sum_{k\ge0}
       \frac{(\beta^2/4)^k}{k!(k+j+1)!}.
\]
Choose \(\widetilde a_j\) as exact rational positive partial sums. A bound \(r_j\) on each omitted tail follows by multiplying the first omitted term by a geometric factor: after truncation through \(k=N\), the consecutive ratios starting with the ratio from term \(N+1\) to term \(N+2\) are at most \((\beta^2/4)/[(N+2)(N+j+3)]\). There is no signed-series cancellation here. Taking the registered central cap bound \(\epsilon=10^{-4}\), together with \(|U_j|\le j+1\) and \(e^\beta<12\), gives
\[
 \epsilon_0=\epsilon+12\sum_{j=0}^{10}(j+1)r_j,
 \qquad
 |\widetilde K_J-e^{\beta x\cdot y}|\le\epsilon_0e^{\beta x\cdot y}.
\]
The corresponding finite-rank operator \(\widetilde S\) differs from \(S\) in operator norm by at most \(\epsilon_0\). Indeed the absolute error acting on \(f\) is pointwise at most \(\epsilon_0 S|f|\); use the positive kernel and \(\|S\|=1\). Singular-value perturbation then gives
\[
                    |\rho-\sigma_2(\widetilde S)|\le\epsilon_0.       \tag{1}
\]
There is no quadrature error in (1). Keeping the exact denominators avoids the extra cap-row-normalization charge. All subsequent weight approximations are accounted for as Gram form comparisons. The rational coefficients may have a certified tail far below the central cap error; the actual truncation order and bound belong in the future registration.

## 2. A rational block basis for the field grid

For nonzero, noncollinear fields write \(r=|b|\), \(h=|d|\), \(c=(b\cdot d)/(rh)\), \(\gamma=1-c^2>0\), and take the oblique plane coordinates
\[
 s=\widehat d\cdot x,\qquad t=\widehat b\cdot x,
 \qquad w=1-\frac{s^2-2cst+t^2}{\gamma}.
\]
The remaining two orthonormal coordinates have radial square \(w\) and angle \(\theta\). The same plane directions, oblique coordinates, and transverse frame are used for both source and target variables. The planar dot product in these coordinates is
\[
 P(s,t;s',t')=\frac{ss'-c(st'+ts')+tt'}{\gamma}.
\]
The full dot product is \(P+\sqrt{ww'}\cos(\theta-\theta')\). The grid's \(r,h,c\) are rational; all coefficients of \(P,w\) are therefore rational. In particular the possible irrational Cartesian coordinate \(h\sqrt{1-c^2}\) needs no rational rounding or field displacement. For collinear fields use ordinary orthonormal disk coordinates \(s,t\), with \(s\) along a common field axis, so \(P=ss'+tt'\), \(w=1-s^2-t^2\); allow the signed coefficients of each field's \(s\)-component. If either field is zero use this scheme with a nonzero field as axis, or arbitrary common axis when both vanish.

Use the raw block basis \(\phi_{mpq}(x)=w^{m/2}s^p t^q\), \(p+q\le J-m\), times normalized transverse phase \(e^{im\theta}\). For strictly real blocks the two angular functions at positive \(m\) are \(\sqrt2\cos m\theta\) and \(\sqrt2\sin m\theta\). They have the same Gram and coupling matrix and count twice; the \(m=0\) block counts once. The block dimensions are as in PAIR1e §3. The field tilts and row denominators are independent of the transverse angle.

Construct the real rational coefficient matrix \(C_m\) of \(\widetilde K_J\) in the raw block basis directly, without harmonic square roots. Expand
\[
 U_j(z)=\sum_{l=0}^{\lfloor j/2\rfloor}(-1)^l\binom{j-l}{l}(2z)^{j-2l}.
\]
For each power \(z^n\), expand \((P+\sqrt{ww'}\cos\vartheta)^n\). Its term with \(k\) copies of the cosine has Fourier coefficient at signed transverse frequency \(m\)
\[
 \binom nk P^{n-k}(ww')^{m/2}(ww')^{(k-m)/2}
                    2^{-k}\binom{k}{(k-m)/2},
\]
when \(k\ge m\) and \(k-m\) is even; otherwise the coefficient is zero. After extracting \((ww')^{m/2}\), expand the remaining polynomial in the two sets of monomials. Each separate degree is at most \(n-m\le J-m\). This gives real rational \(C_m\) and the twofold realification at positive frequency with no additional factor: \(e^{im(\theta-\theta')}+e^{-im(\theta-\theta')}=2\cos(m\theta-m\theta')\), the sum of the products of the two normalized real angular functions. A rational coefficient reconstruction and symmetry check can verify every entry independently.

The exact block Gram matrices for \(\widetilde S\) now are
\[
 G_X=\int \phi_m\phi_m^T\frac{e^{r t}}{Z(|d+\beta x|)}dx,
 \qquad
 G_Y=\int \phi_m\phi_m^T\frac{e^{h s}}{Z(|b+\beta y|)}dy,          \tag{2}
\]
using the signed one-axis field expressions in the collinear case. Apparent angle factors have already integrated to one. The full cap singular values are those of \(G_X^{1/2} C_m G_Y^{1/2}\), with the multiplicities above. The tilts in (2) include no additional standalone \(Z(r),Z(h)\), because (1) uses the true Haar singular operator directly.

## 3. Positive and adaptive scalar weight approximations

For the \(X\) weight let \(s\) be the denominator-axis coordinate, so
\[
 z(s)=|d+\beta x|^2/4=(h-\beta)^2/4+\beta h(s+1)/2,
 \quad
 V(s)=Z(|d+\beta x|)=\sum_{k\ge0}\frac{z(s)^k}{k!(k+1)!}.
\]
For \(Y\) interchange the denominator and other axes. In the collinear case use the signed denominator field in the squared-length formula and evaluate both endpoints. On \([-1,1]\), \(z\ge0\). The exact rational partial sum \(V_N(s)\) is positive and at least one. Using the maximum \(z_*=\max z(s)\) in the same positive-series tail argument as §1 gives a rational upper tail \(\tau\), with
\[
                         1\le V(s)/V_N(s)\le1+\tau.
\]
For the other field use the Taylor polynomial \(E(t)=\sum_{k=0}^{L}(r t)^k/k!\) with a rational proved relative error \(\xi<1\). For example the Taylor remainder gives \(\xi\le e^{2|r|}|r|^{L+1}/(L+1)!\), and a rational upper bound on the exponential follows from a positive series with geometric tail. Thus \(E\) is strictly positive at every valid coordinate. Similar formulas with the axis variable and signed numerator field apply for collinear fields.

A reciprocal polynomial adapted to one chosen field can replace the uniform approximation in PAIR1e §4. Let \(0<L_0\le V_N(s)\le U_0\) be positive rational endpoint bounds (monotonicity of \(z\) and positivity of its powers), optionally rounded outward to convenient dyadics. If \(L_0=U_0\) exactly, use a constant reciprocal. Otherwise put
\[
 R_M(v)=\frac{1-T_{M+1}[(U_0+L_0-2v)/(U_0-L_0)]/
                   T_{M+1}[(U_0+L_0)/(U_0-L_0)]}{v}.              \tag{3}
\]
The numerator vanishes at \(v=0\); this is a degree-\(M\) polynomial with rational coefficients. For \(L_0\le v\le U_0\),
\[
 |v R_M(v)-1|\le\zeta:=1/T_{M+1}[(U_0+L_0)/(U_0-L_0)].
\]
Choose \(M\) so that this exact rational \(\zeta\) meets the registered desired error and \(\zeta<1\). This uses a recurrence for the Chebyshev denominator at a single rational argument. It avoids irrational coefficient ratios and the uniform high order when fields are small. The polynomial \(R_M(V_N(s))\) has degree at most \(MN\). For larger fields the degree may still be substantial. A certified positive polynomial comparison is sufficient; there is no requirement to evaluate or expand (3) if using the positive quadrature below.

## 4. Exact inner angular integration and a single outer quadrature

For \(X\), let \(z_2\) denote the plane variable orthogonal to \(\widehat d\), so \(t=cs+\sqrt\gamma\,z_2\). For uniform probability Haar on \(S^3\), the \((s,z_2)\) projection is uniform probability on the unit disk. Disintegrate it by setting \(z_2=\sqrt{1-s^2}\,u\). The marginal measure of \(s\) is \((2/\pi)\sqrt{1-s^2}\,ds\) on \([-1,1]\) and \(u\) is conditionally uniform probability on \([-1,1]\). In particular \(w=(1-s^2)(1-u^2)\). Swap \(s,t\) for the \(Y\) weight, retaining the same common basis for final matrix entries. All even conditional angular moments are rational:
\[
 B_{q,m}=\frac12\int_{-1}^1 u^{2q}(1-u^2)^m du
        =\frac{2^m m!}{\prod_{j=0}^m(2q+2j+1)}.
\]
Thus the inner integral of \(s^a t^b w^m E(t)\) at fixed \(s\) is the rational polynomial
\[
 I_{a,b,m}(s)=s^a(1-s^2)^m\sum_{k=0}^{L}\frac{r^k}{k!}
  \sum_{q=0}^{\lfloor(b+k)/2\rfloor}\binom{b+k}{2q}(cs)^{b+k-2q}
          [\gamma(1-s^2)]^q B_{q,m}.                               \tag{4}
\]
Only even powers of the transverse square root occur. Formula (4) remains valid for signed monomial products. For arbitrary quadratic combinations of basis functions the entire integrated quantity (including \(E\)) is nonnegative. This last positivity is the reason the relative reciprocal sandwich applies to the full Gram matrix despite signs of individual moments.

A useful degree-linear recurrence for implementing (4) avoids the inner binomial sum. Put \(a_0=cs\), \(v_0=\gamma(1-s^2)\), and
\[
 T_k=\tfrac12\int_{-1}^1(a_0+\sqrt{v_0}u)^k(1-u^2)^m du.
\]
Integration by parts of \((1-u^2)^{m+1}(a_0+\sqrt{v_0}u)^k\), using its zero boundary values, gives
\[
 T_0=B_{0,m},\ T_1=a_0 T_0,\qquad
 (k+2m+2)T_{k+1}=(2k+2m+2)a_0 T_k+k(v_0-a_0^2)T_{k-1}.           \tag{5}
\]
Then (4) uses \(s^a(1-s^2)^m\sum_{k=0}^L r^k T_{b+k}/k!\). Recurrence (5) is algebraic; interval evaluation may widen in signed cancellations, so the direct binomial formula provides an independent replay option. In the collinear basis, the inner integral of \(s^a t^b w^m E(s)\) is zero for odd \(b\), and equals \(s^a(1-s^2)^{m+b/2}E(s) B_{b/2,m}\) for even \(b\).

For the true integration of the auxiliary positive weight \(E(t)/V_N(s)\), use the single Gauss-Chebyshev second-kind quadrature in \(s\) with
\[
 s_i=\cos\frac{i\pi}{n+1},\qquad \lambda_i=\frac{2(1-s_i^2)}{n+1},
 \qquad i=1,\ldots,n .
\]
These weights are strictly positive, sum one and integrate polynomials in \(s\) of degree at most \(2n-1\) exactly under the above marginal. For every product of two block basis polynomials, the inner integration of the auxiliary polynomial weight \(E(t) R_M(V_N(s))\) has outer degree at most \(2J+L+MN\) (the \(w^m\) factor counts as degree \(2m\)). Choose \(n=\lceil(2J+L+MN+1)/2\rceil\). No numerical two-dimensional disk nodes need be formed. Define \(Q\) to be this exact outer quadrature with (4) divided by \(V_N(s_i)\). It uses the auxiliary positive weight, not the reciprocal polynomial itself.

For any test vector in a block, the inner integration of its squared polynomial times \(E\) is nonnegative both on the continuum and at every outer node. Applying the reciprocal bound from (3) to both integral and positive quadrature, and using exactness for the auxiliary polynomial, proves the form comparison with \(H\) the true integral with weight \(E/V_N\):
\[
                    \kappa_R^{-1}Q\preceq H\preceq\kappa_R Q,
       \qquad \kappa_R=(1+\zeta)/(1-\zeta).
\]
Since \(E/e^{r t}\in[1-\xi,1+\xi]\) and \(V/V_N\in[1,1+\tau]\), the actual Gram in (2) obeys
\[
       \frac{Q}{\kappa_R(1+\xi)(1+\tau)}\preceq G
               \preceq \frac{\kappa_R Q}{1-\xi}.                  \tag{6}
\]
This sandwich is independent of dimension and of monomial conditioning. It applies separately to the two field weights, possibly with different orders/errors.

### Optional exact polynomial integration at modest degree

If \(MN\) is small enough, expand the univariate rational polynomial \(R_M(V_N(s))\) and the Taylor polynomial in \(t\). Haar moments in the orthonormal plane can be integrated without any quadrature:
\[
 E[s^{2i}z_2^{2j}w^m]=\frac{(1/2)_i(1/2)_j m!}{(i+j+m+1)!},
\]
with odd powers of either coordinate integrating to zero. This follows from the Dirichlet law of \((s^2,z_2^2,w)\) with parameters \((1/2,1/2,1)\). Use \(t=cs+\sqrt\gamma z_2\) and discard odd powers of \(z_2\); all surviving coefficients are rational. Thus the Gram of the positive polynomial weight is exact rational, with direct comparison to the actual Gram via (3) and the Taylor and denominator errors. In this variant the comparison factors relative to the exact polynomial Gram are \(1/[(1+\zeta)(1+\xi)(1+\tau)]\) and \(1/[(1-\zeta)(1-\xi)]\), charging the reciprocal error once. The degree and rational coefficient bit growth should be evaluated from the selected parameters and prospective bounds before choosing this variant. It can avoid directed trigonometric nodes entirely.

## 5. Directed node intervals and rational Gram comparison

For the quadrature variant, certify \(\pi\) by a rational Machin arctangent identity with alternating-series remainder and enclose each cosine by a directed Taylor series on \([0,\pi]\), with argument interval charge (cosine is 1-Lipschitz). Symmetric node pairs are exact negatives; the middle node, when present, is exactly zero. Enclose \(\lambda_i\) using its formula and require a positive lower bound. At each node evaluate the positive series \(V_N(s_i)\) from the nonnegative \(z(s_i)\), and (4) or (5), using directed dyadic interval arithmetic (arbitrary-precision integers, rounding each lower and upper endpoint outward). Intersect node intervals with \([-1,1]\); never divide by a denominator interval containing zero. All signed weight sums and Gram moment combinations are enclosed, including coefficients and the effect of node error. Use matrix symmetry by constructing one triangle and mirroring it. An independent reader can use (4) in place of (5) and higher precision node bounds.

The intervals provide \(|Q_{ij}-\widehat Q_{ij}|\le R_{ij}\) for a rational symmetric center \(\widehat Q\) and symmetric nonnegative radius matrix \(R\). Set \(D_R=\operatorname{diag}(\sum_j R_{ij})\). For every test vector, \(-D_R\preceq Q-\widehat Q\preceq D_R\), by \(2|f_i f_j|\le f_i^2+f_j^2\). Prove \(\widehat Q\succ0\) and \(\eta\widehat Q-D_R\succeq0\) at a rational \(0<\eta<1\). This yields \((1-\eta)\widehat Q\preceq Q\preceq(1+\eta)\widehat Q\). The GLUE6v finite PSD exact rational congruence method is applicable here at a larger matrix dimension; its synthetic implementation's cap of 12 cannot simply be reused as an admission of these matrices.

Use rational preconditioning to control cancellation. Compute the exact raw-basis Haar Gram from the Dirichlet moments in §4. Rational LDL and power-of-two rescaling of its orthogonalized basis can give an invertible rational change of basis whose Haar Gram is diagonal with bounded spread. Apply this same transform to every Gram interval and the inverse-congruence transform to the kernel coefficients: for \(\psi=T\phi\), use \(G_\psi=T G_\phi T^T\) and \(C_\psi=T^{-T}C_\phi T^{-1}\). The transform, its invertibility and all transformed radii must be checked. It is also valid to combine moment intervals directly in this basis. A comparison failure or pivot ambiguity yields an unresolved block, with precision retries allowed solely if specified in the future registration.

Combining the verified directed radius charge with (6) gives exact rational factors
\[
       l_X\widehat Q_X\preceq G_X\preceq u_X\widehat Q_X,
           \qquad l_Y\widehat Q_Y\preceq G_Y\preceq u_Y\widehat Q_Y.
\]
For each weight in the quadrature variant, take \(l=(1-\eta)/[\kappa_R(1+\xi)(1+\tau)]\), \(u=(1+\eta)\kappa_R/(1-\xi)\). In the exact polynomial variant use the factors at the end of §4 with \(\eta=0\). Use worst factors across the blocks if a full singular-value list is to be compared. Singular values of the true cap block are bounded by the corresponding values for the rational Gram centers times \(\sqrt{l_Xl_Y}\) and \(\sqrt{u_Xu_Y}\), respectively. This follows by factoring each true weighted matrix through the rational reference via the Grams' square-root comparisons and the singular-value product inequality, with the reversed factorization for the lower bound. Taking common factors across blocks preserves the comparison for the ordered union with multiplicities.

## 6. Rational reduced inertia and pointwise decisions

For one block put \(X=\widehat Q_X\), \(Y=\widehat Q_Y\) and \(C=C_m\), with both rational Grams certified positive definite. For a rational singular threshold \(t_0>0\), condense PAIR1e (3) via its positive block \(t_0 X\). The negative index equals that of the rational symmetric matrix
\[
        M_m(t_0)=t_0^2Y-YC^T X C Y.                               \tag{7}
\]
Indeed congruence of the Schur complement by \(Y^{-1/2}\) gives \(t_0^2 I-Y^{1/2}C^T X C Y^{1/2}\). Each negative eigenvalue of (7) counts a singular value of the rational Gram block above \(t_0\), and zero eigenvalues count equality. Only dimension \(n_m\le66\) rather than \(2n_m\) is needed. Equation (7) avoids any approximate Gram inverse or square root. Retain the positive definiteness of both original Gram centers as a separate prerequisite.

A complete exact inertia proof can use rational symmetric Schur elimination with nonzero signed pivots, tracking every congruence and adding its sign. If all diagonal entries of a remaining symmetric block vanish but an off-diagonal entry is nonzero, use the two-dimensional congruence with sum/difference of the corresponding coordinate vectors (or eliminate that invertible 2-by-2 indefinite block). If all entries vanish, record the remaining zero count. An alternative for larger exact rational matrices is to propose a rational invertible congruence \(P\) from a numerical LDL factor and verify directly that \(P^T M P\) is strictly diagonally dominant by rows. Then its inertia equals the signs of its diagonal: homotopy from the diagonal matrix to the full matrix preserves invertibility by strict dominance. The candidate transform can be an explicit product of permutations, unit triangular operations and nonsingular block operations so invertibility is algebraically certified. Failure of dominance is inconclusive, and exact elimination remains a possible fallback. This avoids depending on uncontrolled floating eigenvectors or interval signs near a zero pivot.

For a putative counterexample, a cheaper sufficient certificate requires no full spectrum or all blocks. One verified \(f^T M_m(t_0)f<0\) in any \(m>0\) block establishes one singular value above \(t_0\) with twofold multiplicity. For \(m=0\), a rational two-column trial matrix \(V\) with \(V^T M_0 V\prec0\) establishes two such singular values by the min-max principle. A negative direction in each of enough distinct blocks likewise suffices. The corresponding Gram comparisons can be limited to the proved blocks, using the worst lower factors for those blocks. For a pointwise upper certificate verify all blocks, with total negative index (multiplicity one for \(m=0\), two for \(m>0\)) at most one. Exact equality at \(t_0\) is acceptable for the nonstrict intermediate upper threshold. A contracted strict final margin still has to be proved.

With the common factors and central error in (1), the exact directed decision can be made without square roots:

- Counterexample at the selected field: verified at least two rational-block singular values above \(t_0\) (with multiplicities) and \(l_Xl_Y t_0^2>(1/2+\epsilon_0)^2\). Then \(\rho>1/2\).
- Upper at the selected field: verify at most one singular value strictly above \(t_0\), \(\epsilon_0<1/2\), and \(u_Xu_Y t_0^2<(1/2-\epsilon_0)^2\). Then \(\rho<1/2\).

If the estimated margin cannot accommodate the central cap error, more precision in this Gram calculation alone cannot establish the requested sign. A higher cap or a different mathematical certificate would require separate review and registration. Neither a pointwise upper result nor a grid of such results proves a uniform strict-half bound.

## 7. Prospective acquisition and cost boundary

The future implementation can choose the exact-polynomial path or the one-dimensional quadrature path by the chosen field's analytically computed degree and rational coefficient size. Freeze the choice and the bounds first. For an illustrative design cap \(N\le32,M\le128,L\le48\), the outer rule has at most 2083 nodes per weight by §4, versus 286492 nodes in the uniformly high-order 2D disk rule. These caps are design options, not validated runtime or accuracy claims. There are 946 distinct moments across all blocks when \(w^m\) is kept explicit (the sum of \((2j+1)(2j+2)/2\) for \(0\le j\le10\)). Expanding \(w^m\) would reduce the required disk moments to 231, at the cost of signed coefficient combinations. The recurrence (5) takes a linear number of operations per node in the largest inner moment power, followed by the Taylor dot products. At the maximum illustrative orders the latter require about 12.4 million scalar interval multiply/add terms per weight, whose cost depends on chosen integer precision. Exact rational matrix elimination at size 66 may be the limiting stage. A certified two-dimensional negative subspace or positive/negative frequency witness would be substantially cheaper than a complete inertia traverse if a counterexample candidate exists.

A prospective schema should include the sealed exploratory field-selection keys, grid seals and rational \(\beta,r,h,c\); central coefficient intervals and sum-of-tail charge; weight orders and exact rational residual bounds for each side; precise integration rule (or exact polynomial), node intervals and directed precision; common block ordering, exact coefficient construction, preconditioning and transformation hashes; rational Gram centers and radii, their exact PD/PSD proof and comparison factors; threshold and complete inertia proofs or direct strict negative subspace certificates; and final rational inequality in §6. All certificates should be reproducible by an independently frozen reader with alternate formula for the moments or independent coefficient/interval reconstruction. Synthetic controls include zero fields (known convolution singulars), collinear coordinate symmetry, rational oblique moments versus independent plane coordinates, exact normalized weight constant, and induced singular multiplicity. No such control has been executed here.

No actual field, degree, precision, threshold, or resource reservation is made by this paper. Wait for the registered exploratory grid/repeat seal before selecting a candidate and freeze the one-field design, expected decision and independent procedure. A missing error charge, failed interval positivity, unresolved matrix inertia, resource exhaustion or insufficient final margin leaves the field unresolved. Native Wilson conclusions are outside this two-spin certificate.
