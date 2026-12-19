# YM-LEM8h — Uniform total-scale nonlinear curvature kernels through the constrained flux projection

Proposed analytic result, December 19, 2026. Depends on LEM8f (`37657a7c4`), LEM8c–d (`2557665eb`, `0197b225e)), and the source's total-scale linear averaging and Whitney extension (Hexagon v7, main.tex around 25455–25630). Paper only. Independent review required.

For the globally uniformly curvature-convex **noncompact** model with an exponentially local fine curvature Hessian, the effective curvature Hessian after k factor-two linear block-average steps can be chosen with exponential kernel moments in coarse-block units, uniformly in k and volume. The new ingredient is a uniform analytic projection onto the entire exact fine flux subspace subject to zero coarse curvature, obtained by solving for its low Fourier alias instead of projecting that alias by the singular ordinary massless Maxwell projection. An ambient extension of the fiber vector covariance operator then permits a coarse-block weight without needing to preserve the exact curvature constraints. This addresses the uniform-k locality obstacle of LEM8f Section 6.

## 1. Exact flux geometry and the total averaged curvature map

Let L=2^k>=2 be the total blocking length in dimension four. The fine periodic torus has side LN, and coarse torus side N. The finite real physical Maxwell quotient identifies isometrically with its exact plaquette flux space F_f=im(d) in the Euclidean fine plaquette array space, by a→da and Q(a)=||da||² (all null directions are removed). The coarse quotient is F_c=im(d_c). This flux description is for a real noncompact quotient, including removal of flat nulls. It is not a coordinate description of the compact Wilson link law.

For plane P={mu,nu}, the total linear average of fine curvatures is

```
(C_L F)_(y,P) = L^(-4) sum_(x in B_L(y)) sum_(s,t=0)^(L-1)
                           F_(x+s e_mu+t e_nu,P) .            (1)
```

The total link average V^(k) is the mean of the straight L-link paths from the sites of B_L(y), by the source's Lemma straightpaths. Summing each fine plaquette square and canceling its internal links proves C_L d=d_c V^(k). Formula (1) acts on arbitrary arrays, and ||C_L||<=1: each output is an L^(-4) sum of L^6 terms, its square is bounded by L^(-2) times the sum of their squares, and each fine plaquette occurs L² times in the full coarse and starting-point sum. This uses dimension four exactly. The relevant conditional fine zero-coarse fiber in flux coordinates is

```
Z_L = F_f intersect ker(C_L).
```

Indeed a coarse link field with zero coarse curvature is null in the coarse physical quotient, and (1) is exactly the induced linear map in flux coordinates.

The uniform locality needed below concerns the *orthogonal projection* Pi_L onto Z_L in the ambient fine plaquette space, measured in blocks B_L(y). It is not the ordinary exact flux projection on the unconstrained fine field.

## 2. Alias representation and the low-alias graph

Work first in the complex Bloch cell description, one coarse momentum theta in [-pi,pi]^4. For within-block sites r in {0,...,L-1}^4 the normalized alias basis is

```
q_n=(theta+2pi n)/L,   n in {0,...,L-1}^4,
u_n(r)=L^(-2) exp(i q_n · r).
```

A Bloch field with within-block cell coordinate u_n equals L^(-2) exp(i q_n · x) at fine site x=Ly+r, since exp(i q_n Ly)=exp(i theta y). Put d_L(q)=L^(-1)sum_(r=0)^(L-1) exp(i q r). Substituting the normalized aliases into (1) gives a diagonal-in-plane map from each alias to the coarse six-component flux:

```
C_n(theta)_(P,P)= [prod_j d_L(q_n,j)] d_L(q_n,mu) d_L(q_n,nu).  (2)
```

The coefficient's normalization follows from L^(-4) in (1), L^(-2) in the alias basis, and six factors each of L from the sums. This equality is special to dimension four.

For real q let b_j(q)=exp(i q_j)-1 and define the link-to-flux matrix D(q) by (D(q)a)_(mu,nu)=b_mu a_nu-b_nu a_mu. The exact flux subspace E(q)=im D(q) has dimension three for q unequal to zero modulo 2pi, and dimension zero at zero. The orthogonal projection at nonzero momentum is

```
P(q) = D(q)D(q)^* / lambda(q),    lambda(q)=sum_j |b_j(q)|².   (3)
```

This follows from D(q)^*D(q)=lambda(q)I-b(q)b(q)^* and equality of its three nonzero eigenvalues. In the Bloch aliases the fine exact-flux subspace is the direct sum of the E(q_n). The coarse exact subspace is E(theta). By the cochain identity following (1), each C_n maps E(q_n) into E(theta).

Separate n=0 from the high alias collection n!=0. C_0 is diagonal invertible uniformly for real theta, because

```
|d_L(theta_j/L)| >= |sin(theta_j/2)/(theta_j/2)| >= 2/pi
```

in [-pi,pi], with the limiting value one at zero. The lower bound by the sinc follows from L|sin(theta_j/(2L))|<=|theta_j|/2. Thus for real theta!=0, C_0 maps the three-dimensional E(q_0) bijectively onto E(theta). Let C_H be the row of high-alias blocks in (2), and P_H=diag_(n!=0) P(q_n). Every high exact array f_H in im P_H determines a unique constrained low alias

```
f_0=A f_H,  A=-C_0^(-1) C_H.                                     (4)
```

Because C_H f_H lies in E(theta), this f_0 automatically lies in E(q_0). At theta=0 every exact alias maps to E(theta)={0}, by the same cochain identity, and the low exact alias is zero. Consequently A P_H=0 at theta=0, and the graph description is valid there as well. No singular low-alias exact projection is used anywhere in (4).

Define the graph map G from ambient high-alias arrays to all aliases and its graph metric M by

```
G = ( A P_H ; P_H ),   M= I + P_H A^* A P_H .
```

For real theta, M>=I and commutes with P_H. The orthogonal projection onto the constrained exact flux subspace is

```
Pi_alias(theta) = G M^(-1) G^*.                                 (5)
```

To verify this directly, G^*G=P_H+P_H A^* A P_H=M-(I-P_H). Since G kills the complementary high space and M is the identity there, the displayed symmetric operator acts as the identity on im G and vanishes on its orthogonal complement. The formula includes theta=0.

## 3. A uniform complex strip for the projection

We now bound the holomorphic continuation of (5) uniformly in L, despite its increasing number of aliases. Extend theta to real parts in [-pi-1/4,pi+1/4]^4 and imaginary components of sufficiently small absolute value. The extension beyond the fundamental real interval will also handle periodic seams. For any matrix analytic in theta define its sharp transpose H^sharp(theta)=overline(H(conjugate theta))^T; it agrees with H^* on real theta and is analytic where H is. Use this analytic continuation of every adjoint.

For a high alias n!=0, at least one coordinate of q_n(theta_real) has torus distance from zero at least (pi-1/4)/L. Therefore ||b(q_n(real theta))||>=c/L for a fixed c>0, by |exp(i q)-1|=2|sin(q/2)| and the sine bound on the principal interval. Under an imaginary perturbation of theta of size at most eta, b and its sharp row components change by at most C eta/L in Euclidean norm, uniformly in n and L. The real denominator lambda=||b||² in (3) thus changes in its analytic extension sum_j b_j b_j^sharp by at most C' eta lambda for eta<=1. Choose a common eta_0>0 so this is at most lambda/2. The numerator D(q)D(q)^sharp has norm at most C'' lambda in the same strip, because D is a fixed wedge matrix linear in b and both b and b^sharp have norm bounded by a constant times the original ||b||. Hence each high P(q_n), and their block diagonal P_H, is holomorphic and uniformly bounded in operator norm. We have never attempted analogous analyticity of P(q_0).

On the extended real interval, the sinc lower bound for each factor of C_0 remains a positive constant c_* independent of L: the interval lies strictly inside (-2pi,2pi). The sums defining d_L(theta_j/L) have uniformly bounded derivatives in theta_j on bounded imaginary strips, since each exponent derivative introduces a factor r/L<=1. Thus after possibly reducing eta_0, C_0 and C_0^(-1) are analytic and uniformly bounded there.

The high row C_H also has a uniform operator bound in the complex strip, rather than an entrywise bound multiplied by L^4. For each coordinate, finite Fourier orthogonality gives exactly

```
sum_(n_j=0)^(L-1) |d_L((theta_j+2pi n_j)/L)|²
   = L^(-1) sum_(r=0)^(L-1) |exp(i theta_j r/L)|² <= exp(2 eta_0).
```

Each single factor |d_L| is at most exp(eta_0). In (2), summing squared moduli over all aliases in a given plane therefore gives at most exp(12 eta_0). Distinct planes use distinct ambient components, so the full operator C has norm at most exp(6 eta_0). These bounds prove a uniform analytic operator bound for A and G.

Use the analytic formula M=I+P_H A^sharp A P_H. At real theta it has inverse norm at most one. Its operator norm is uniformly bounded throughout the above strip. Cauchy's derivative estimate on a smaller strip gives a uniform derivative bound with respect to each theta component in a neighborhood of the fundamental real interval. Consequently ||M(theta)-M(real theta)||<=C eta on a further uniform strip. Choose eta>0 small so this is at most 1/2. The analytic inverse M(theta)^(-1) there has norm at most two by the Neumann bound. Thus G M^(-1) G^sharp is holomorphic and uniformly bounded in that strip.

Convert back to cell coordinates by the alias matrix U(theta), whose columns are the u_n, identically on each orientation. It equals diag_r(exp(i theta·r/L)) U(0), with U(0) unitary. Both U and its analytic inverse have norm at most exp(4 eta) on the strip. The cell projection U Pi_alias U^(-1) therefore has a uniform bound. On real theta it is the unique orthogonal projection onto the exact constrained cell subspace of the coarse Bloch mode, hence is periodic in each component of theta. The extended real interval used above overlaps across both representatives of each seam. The analytic formulas there describe the same real projection under the alias relabeling, because the Bloch cell mode is unchanged by theta→theta+2pi in any coordinate. Equality on the real open overlaps gives equality of their holomorphic continuations, by the identity theorem (one variable at a time). Thus the cell symbol is periodic on a uniform strip.

Contour shifting in each coarse Fourier coordinate proves the block-kernel bound in infinite coarse lattice coordinates:

```
||Pi_L(y-y')||_(op between fine plaquette cell spaces)
                           <= C_P exp(-eta' |y-y'|_1),       (6)
```

for any fixed eta'<eta. The constants are independent of L. For the finite coarse torus its matrix is obtained from the same discrete symbols, hence its coefficients are the periodization of these absolutely summable operator-valued Fourier coefficients (for each fixed L). Periodic block distance is no greater than the distance of any representative in the periodization. The row and column sums of the block-operator norms with a sufficiently smaller exponential distance weight thus have a bound independent of both L and N. Equation (6) is a bound on a whole cell operator, with no factor proportional to its number of fine plaquettes.

## 4. A uniform curvature lift from total-scale Whitney forms

Use the Whitney construction of the source, with centers c_y=Ly+(L-1)/2 and its one-dimensional interval indicators chi_y and hat functions lambda_y. On arbitrary ambient coarse plaquette arrays F, define J_L by the displayed two-form interpolation formula in Lemma whitney of the source, i.e. the integral over each fine unit plaquette of

```
Omega_(mu,nu)(xi) = L^(-2) sum_y F_(y,mu nu)
                    chi_y^mu(xi) chi_y^nu(xi)
                    prod_(rho!=mu,nu) lambda_y^rho(xi).
```

The Jensen/partition-of-unity estimate of that lemma uses no exactness of the array, so ||J_L||<=1 in dimension four: each plane integrates lengths L² and sums both transverse hat functions with weights L each, canceling L^(-4). The coarse base support of each packet occupies a bounded neighborhood of its cell, independently of L. For exact F=d_c v the source's curl identity gives J_L F=d Pi(v), where Pi is the Whitney one-form interpolation of the coarse links.

The same factorization of one-dimensional averages also gives C_L J_L=T on *all* coarse plaquette arrays, for T the convolution with one-coordinate factors (1/8,3/4,1/8). To check this beyond the exact arrays, substitute the two-form expression into (1): the two sums of unit-square integrals in the plaquette plane become an integral over [0,L]^2, and the other factors evaluate the two transverse hats at the starting sites. The average over starting sites factors into four one-coordinate means. The two indicator-length fractions and the two hat means are each (1/8,3/4,1/8), as computed in the source's one-form identity, so the same T acts in every plane.

The symbol of T is the fixed product of (3/4+cos(theta_j)/4), bounded below by 1/16 on the real torus. T^(-1) has a uniform exponential coarse kernel by its bounded analytic inverse on a fixed strip. Put

```
R_L^flux = J_L T^(-1) .
```

It satisfies ||R_L^flux||<=16 and C_L R_L^flux=I on all coarse plaquette arrays. For exact coarse arrays its image is exact, since T scalar convolution commutes with d_c and J_L then is a curl lift. The cell-block kernels of this lift have uniformly bounded weighted absolute row and column sums in block operator norm. In fact J_L has fixed cell support and each individual block norm at most one from its full contraction, and T^(-1) has uniformly summable exponential coefficients. The same finite-period construction works by periodization of the coarse filter, the cell hats and intervals, with the identical identities.

## 5. Effective density and a coercive ambient fiber vector operator

Assume at the fine original scale the potential U on F_f is smooth on its entire Euclidean quotient, with Hessian represented by an ambient fine flux kernel K(a). In flux coordinates this means

```
D²U(a)[h,k]=<h,K(a)k> for h,k in F_f,
lambda ||h||² <= D²U(a)[h,h] <= Lambda ||h||²,
lambda>0, and K(a) has uniform absolute exponential row/column moments
in the original fine plaquette-base distance.                         (7)
```

Here a is a fine exact flux, so U(a) denotes the original physical field potential expressed in its Q-isometric coordinates. The moments are uniform over all fine configurations and tori. Symmetrize K if needed. The Hessian bound need only hold on the physical exact flux space. A common coupling scale multiplying the Hessian bounds and moments is permitted.

For coarse exact flux F_c, every fine conditional fiber is represented by a=R_L^flux F_c+z with z in Z_L. Integrate z with Lebesgue measure in any orthonormal basis of this fixed subspace. This gives the actual total pushforward density, up to a constant normalization, on the coarse physical quotient. Its normalized conditional measure is μ_(F_c). The uniform floor lambda on Z_L permits the Helffer–Sjöstrand covariance representation there and the twice differentiable effective Hessian as in LEM8f. The restricted Hessian matrix is Pi_L K(a)Pi_L acting on Z_L.

For the vector covariance identity it is helpful to extend the vector *values* from Z_L to the full ambient fine flux space. Keep the same scalar fiber generator L_z, in the orthonormal z-coordinates and measure μ_(F_c), but use the ambient vector form with Hessian

```
H(a) = Pi_L K(a)Pi_L + lambda (I-Pi_L).                  (8)
```

The corresponding operator A_ext = L_z I + H(a) is positive self-adjoint with lower bound lambda on the ambient-vector L² space. On its Z_L-valued subspace it coincides with the actual fiber Helffer–Sjöstrand operator. The constant projection Pi_L commutes with configuration derivatives, L_z I and H(a), and therefore with the resolvent. Consequently its inverse on any Z_L-valued source agrees exactly with the actual fiber inverse. This extension changes neither the potential nor the scalar integration domain. Its purpose is to permit an invertible ambient cell weight which does not preserve the constrained curvature subspace.

All terms in (8) have uniform exponential coarse-block moments in the operator block norms. For Pi_L use (6). For the fine K(a), group its individual entries into fine plaquette cells. If two cell bases differ by periodic coarse l1 distance r, any fine plaquette bases in those cells have fine periodic l1 distance at least max(0,L(r-4)), by the coordinate triangle inequality in dimension four. The entrywise fine row/column moment bound in (7) then gives an operator bound on their block of at most M exp(-eta_f max(0,L(r-4))) by Schur. Summing over coarse cells gives a uniform exponential block moment for L>=2 and some positive rate. Products of operators with such moments preserve a uniform moment at the same rate, by triangle inequality for distances and summing the product of block operator norms. The term I-Pi_L obeys the same bound. Thus (8) has such a bound uniformly in configuration, F_c, L and volume.

Take a deterministic ambient weight W_y=exp(alpha dist_b(y,y_0)), common for all fine plaquettes in cell y. The exponential block moments and Schur bound give

```
|| W^(-1) H(a) W-H(a)|| <= C_H alpha
```

uniformly for alpha sufficiently small, and the analogous inverse conjugation. Choose alpha>0 uniformly so the error is at most lambda/2, using the moment constant relative to lambda. On vector forms the derivative part is invariant under inverse-slot conjugation since W is a self-adjoint deterministic ambient scaling. Thus the extended weighted vector inverse obeys

```
|| W A_ext^(-1) f ||_(L²) <= (2/lambda) ||W f||_(L²).        (9)
```

The proof is precisely the weighted equation test as in LEM8f: apply the form to (W^(-1)u_W,W u_W) with u_W=W A_ext^(-1)f, and use the conjugated Hessian lower bound. W is allowed to map constraint-tangent vectors out of the fiber because the form is now defined and coercive on all ambient vector values. No multiplication of a link representative by a weight, nor subsequent correction of the coarse constraint, is required.

## 6. Uniform total-scale effective curvature kernel

As in LEM8f, differentiating the induced coarse density in exact coarse flux directions F,G yields a direct Hessian term minus the exact force covariance. Define for any ambient coarse arrays

```
h_F(z) = Pi_L K(a) R_L^flux F,
<F,K_L(F_c) G>
 = E_(F_c)< R_L^flux F, K(a) R_L^flux G >
   - <h_F, A_ext^(-1) h_G>_(L²(μ_(F_c); ambient)).           (10)
```

For exact F,G, h_F is precisely the fiber Euclidean gradient of the directional fine force. Since h_F is Z_L-valued and A_ext^(-1) restricts to the actual fiber inverse there, (10) gives the true effective curvature Hessian on the physical coarse quotient. For ambient F,G it defines a symmetric extension of that kernel. Its direct part has uniform exponential block moments from the lift in Section 4 and the original K.

For a unit coarse plaquette array e_y at base y and a fixed orientation, Section 4, (6) and (7) give a uniform weighted bound on its vector source:

```
|| W^(y) h_(e_y) ||_(L²) <= C_h .
```

This follows pointwise in a from the uniform exponential block moments of the three factors Pi_L, K(a), R_L^flux. For a different unit plaquette e_{y'}, the triangle inequality gives the opposite weighted norm
|| (W^(y))^(-1) h_(e_{y'}) ||_(L²)<=C_h exp(-alpha dist_b(y,y')).
Using (9), the force covariance term of (10) has absolute coefficient at most (2 C_h²/lambda) exp(-alpha dist_b(y,y')). The direct term obeys the same type of estimate. Therefore K_L(F_c) has a uniform exponentially decaying kernel, with constants depending only on (7) and the fixed map, **independent of k, F_c and the volume**. The polynomial ball count in coarse dimension four with six planes gives uniform exponential absolute row and column moments at any sufficiently smaller rate.

If a common coupling scale multiplies the original Hessian, lambda and the kernel moment constants have that factor, and the source constant C_h is proportional to it. The effective kernel moment constant then has the same factor, since C_h²/lambda scales linearly. Thus the exponent can depend on the initial relative Hessian constants rather than on that coupling scale.

For physical curvature ellipticity use LEM8f's direct comparison lambda S_k<=D²U_k<=Lambda S_k and the source's Q_c<=S_k<=256 Q_c. Alternatively derive it using (10) with the pointwise Schur bound and the Gaussian minimizing lift; the conditional fiber is the entire zero-coarse flux space. In particular all effective Hessians satisfy

```
lambda Q_c <= D²U_k <= 256 Lambda Q_c
```

uniformly in the level, and have the uniform moments just proved. If the original K has ambient floor and ceiling lambda I, Lambda I, then the same Schur minimum on arbitrary coarse arrays gives lambda I<=K_L<=256 Lambda I: use C_L R_L^flux=I, C_L z=0, ||C_L||<=1 and ||R_L^flux||<=16. That stronger ambient statement is optional and not needed for the physical application.

## 7. Consequence and limitations

The k-step marginal is the same as iterating the linear averages, by constant-Jacobian linear disintegration. Thus its conditional laws on touched rectangles have the uniform curvature coercivity and kernel moments of LEM8c, and its next fine-to-coarse conditional fibers have those of LEM8d. Combining those all-function bounds yields the uniform polynomial layer estimate and exponential collar screening at all levels of this globally convex noncompact linear-average tower. The corresponding averaged (X) constants shrink summably along a doubling cube schedule as in LEM8b. This supplies the specific uniform-locality input missing after the one-step result in LEM8f; it does not itself establish the other independent hypotheses of a mass-gap split, such as almost orthogonality of coarse exterior information if separately required.

The proof uses the exact *linear* cochain averaging map and the real exact-flux Hilbert space. A compact Wilson potential in nonlinear non-Abelian link coordinates is not globally curvature-convex on that space; there is no such globally linear exact-flux parametrization of the compact measure. In particular none of the uniform fiber vector estimates or analytic graph projection establishes the analogous compact coarse Hessian. Chart removal and conditional escape as in LEM8e remain separate. This candidate is compatible with known massless behavior of noncompact Abelian continuum limits and asserts no physical Yang–Mills gap.

The alias-graph construction, Whitney lift and weighted conditional response employ established Fourier, finite-element and Helffer–Sjöstrand methods; originality relative to the full literature on convex gradient models and block renormalization would need further checking.

## Review request

Independently check the normalization and cochain identity in (1)–(2), in particular the exact high-alias image at theta=0 and the graph projection removing the low singularity. Check the uniform complex strip estimates and the conversion to periodized cell-operator kernels without dimension factors. Verify C_L J_L=T on arbitrary plaquette arrays by the four elementary averaging factors. Finally check the extended ambient-vector form (8)–(10): its inverse on Z_L-valued sources must coincide with the true fiber inverse, and conjugation should affect only the vector values, not the configuration or scalar generator. The result is conditional on the global convexity and exponential moment assumptions (7), throughout the entire original fine quotient.
