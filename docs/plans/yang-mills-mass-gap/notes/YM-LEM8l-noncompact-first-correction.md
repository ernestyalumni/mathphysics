# YM-LEM8l — First weak-coupling curvature correction across total noncompact blocking

Proposed analytic result, December 19, 2026. Depends on LEM8h (`a70342e2e`) and LEM8i (`f74a7f80b`). Paper only. Separate proof review required.

For the even globally curvature-convex single-plaquette model of LEM8i, the normalized flat coarse Hessian has a uniform expansion through first order in beta^(-1), with exponentially local O(beta^(-2)) remainder. The first correction at large total blocking length approaches a constant stiffness shift. This is an Abelian noncompact control of the nonlinear scale behavior and gives no compact non-Abelian running-coupling inference.

## 1. Normalize the actual Gaussian minimum lift

Use the notation of LEM8i: Pi=Pi_L is the orthogonal fine flux projection onto the exact zero-total-coarse fiber Z_L, R=R_L^flux the Whitney/filter coarse flux lift. Both are uniformly local in cell-block operator moments. Assume in addition to the hypotheses there that for the even single-plaquette potential V,

```
V''(t)=kappa+(nu/2)t²+R_4(t),    |R_4(t)|<=C_4 |t|^4,        (1)
```

where kappa=V''(0)>0, nu=V''''(0). A smooth even potential with this expansion near zero and bounded full Hessian has a global remainder estimate of the stated type, after adjusting C_4. The fine original density is proportional to exp(-beta sum_p V(a_p)) on its real exact flux quotient. At flat total coarse condition a is distributed in Z_L with normalized conditional law μ, even in a. Fine flux moments satisfy E a_p²<=1/(beta lambda) and E a_p^4<=16/(beta²lambda²) by LEM8i.

Write

```
R_min=(I-Pi)R.
```

It is a right inverse of the total coarse curl averaging map and maps exact coarse curvature to exact fine curvature, since R does and C_L Pi=0. It has uniformly exponential block moments. For exact directions it is the Gaussian minimizing flux lift because it lies in the orthogonal complement of the total zero-coarse fiber. This is consistent with subtracting a constant linear fiber translation from R. On ambient coarse arrays the formula extends linearly, giving a convenient common kernel representation.

Hereafter take this lift in the force-covariance Hessian formula, and let K(a)=diag V''(a_p) be the normalized fine Hessian, Delta(a)=K(a)-kappa I. The normalized fiber vector operator A is the one in LEM8i, with the ambient extension and lower bound lambda. For unit coarse directions F,G,

```
<F,K_L^beta(0)/beta G>
 = E <R_min F,K(a)R_min G> - <h_F,A^(-1)h_G>_(L²),
h_F=Pi K(a)R_min F=Pi Delta(a)R_min F.                       (2)
```

The identity Pi R_min=0 removes the constant fine Hessian part from the force source. By LEM8i (2), uniform localization of Pi and R_min, and the weighted inverse (3) there, both the source and its inverse have weighted L² norms O(beta^(-1)) centered at the base of F. Taking opposite weights for F and G proves that the force covariance term in (2) has exponential kernel moments O(beta^(-2)), uniformly in L and volume. Thus only the normalized direct mean Hessian is needed at first order.

## 2. The exact mean-square response with O(beta^(-2)) error

For a fine plaquette p let w=Pi e_p, where e_p is its ambient unit array. In the flat fiber a_p=<w,a>. Put B(t)=V'(t)-kappa t and define h_p(a)=<w,B(a)>, componentwise. The symmetry of the conditional density gives E a_p=E h_p=0. The differential of the scalar function h_p in the Euclidean fiber is

```
grad_Z h_p = Pi diag(V''(a_q)-kappa) w .
```

This is a random diagonal perturbation applied to the deterministic packet w. Its expected squared norm is O(beta^(-2))||w||²<=C beta^(-2) by LEM8i's fourth-moment argument, without summing an absolute row of the fine projection. The inverse-Hessian variance bound on the fiber gives Var(h_p)<=C beta^(-3). Hence

```
|E[a_p h_p]| <= sqrt(Var a_p Var h_p) <= C beta^(-2).
```

Integration by parts in the fixed fiber along w is legitimate by strong convexity and the upper Hessian bounds. Its left derivative of a_p is ||w||²=Pi_pp; its right derivative of U is beta(kappa a_p+h_p). Thus exactly

```
Pi_pp=beta kappa E a_p² + beta E[a_p h_p],
E a_p²=Pi_pp/(beta kappa)+O(beta^(-2)).                       (3)
```

The error is uniform even when the cell contains L^4 fine sites. Combining (1), (3), and the fourth-moment bound,

```
E V''(a_p)=kappa + [nu/(2 beta kappa)] Pi_pp + O(beta^(-2))  (4)
```

uniformly in every p. The O(beta^(-2)) normalized fine diagonal matrix has exponential block moments of the same order. With (2) this proves a common ambient curvature-kernel representation of the expansion

```
K_L^beta(0)/beta
 = kappa R_min^* R_min
   + [nu/(2 beta kappa)] R_min^* diag_p(Pi_pp) R_min
   + E_(L,beta),                                           (5)
```

where E_(L,beta) has absolute exponential coarse row/column moments O(beta^(-2)) at some fixed positive rate. Products of R_min with bounded fine diagonal block operators preserve the uniform moment, and the force remainder has already been bounded at that order in Section 1. The normalized stiffness kappa R_min^* R_min is the Gaussian effective curvature kernel in this representation.

## 3. The fine diagonal of the excluded coarse sector

Let P_f denote the ordinary orthogonal projection onto exact fine fluxes. Then P_f-Pi_L is the orthogonal projection onto the complement of the zero-total-coarse fiber inside the exact fine flux space. This projection is generally nonlocal as a function of coarse momentum, but we only need its fine diagonal.

On the periodic hypercubic fine torus of side LN the exact d image has dimension three for each nonzero momentum and zero at zero. Translation and hypercubic symmetry give the same diagonal for every fine plaquette and orientation:

```
(P_f)_pp = [3((LN)^4-1)]/[6(LN)^4]
          = (1/2)(1-(LN)^(-4)).                             (6)
```

At a nonzero coarse Bloch momentum theta, the low alias map C_0 of LEM8h is a bijection from its exact three-dimensional space onto the exact coarse curvature space. Its smallest singular value there is at least c_0=(2/pi)^6 by the diagonal formula and norm comparison. Thus, within the coarse exact flux range,

```
C P_f C^* >= c_0² I .
```

The complementary fine projection at that theta is
P_f C^* (C P_f C^*)^dagger C P_f, where the inverse is on the coarse exact range. At theta=0 the coarse flux map vanishes on all exact aliases and this complement is zero.

For any within-cell fine unit plaquette e_(r,p) the alias representation in LEM8h assigns a component of modulus L^(-2) to each alias in its plane. Since ||P(q_n)||<=1 for real theta (zero at q=0), the complementary projection's cell diagonal is bounded by

```
c_0^(-2) ||C P_f e_(r,p)||²
 <= c_0^(-2) L^(-4) [sum_n ||C_n(theta)||]^2 .              (7)
```

Now for a single real theta_j the alias sums d_L satisfy

```
sum_(n_j=0)^(L-1) |d_L((theta_j+2pi n_j)/L)|² = 1,
sum_(n_j=0)^(L-1) |d_L((theta_j+2pi n_j)/L)| <= C (1+log L).
```

The first equality is finite Fourier orthogonality of the normalized path sum. For the second, its closed form is
|sin(theta_j/2)|/[L |sin((theta_j+2pi n_j)/(2L))|], with the continuous value at apparent zeros. Apart from the low alias, the fine angle's distance to 2pi integers is at least (2pi/L)(dist(n_j,LZ)-1/2) when |theta_j|<=pi. Bounding sine from below on the principal half interval yields a harmonic sum with constant independent of theta_j. Each summand is also at most one. Thus the stated logarithmic bound holds at all theta_j, including zero.

In each plane the coefficient in LEM8h (2) has two directional d_L factors squared and two transverse factors to the first power. The alias sum of its absolute values thus factors into two sums of squares (each one) and two logarithmic sums. Summing over the six planes to bound the operator norm gives

```
sum_n ||C_n(theta)|| <= C (1+log L)^2
```

uniformly in theta. Therefore (7) implies that the complement's diagonal is at most C L^(-4)(1+log L)^4 for every within-cell index and coarse momentum. Averaging over the discrete Bloch momenta gives the same bound on the actual fine diagonal of P_f-Pi_L. Together with (6),

```
sup_p |Pi_L,pp - 1/2| <= C L^(-4)(1+log L)^4               (8)
``]

uniformly in the coarse torus side N. This uses only the scalar fine projection diagonal by symmetry and the high/low alias normalization; it does not claim entrywise fine locality of P_f.

## 4. Scale dependence of the first stiffness correction

Replace diag(Pi_pp) in (5) by (1/2)I. Since its error is a fine diagonal operator satisfying (8), its multiplication by the uniform cell-moment lifts R_min and R_min^* has an exponential coarse kernel moment bound of the same order. We obtain, at sufficiently small fixed exponential moment rate,

```
K_L^beta(0)/beta
 = [kappa + nu/(4 beta kappa)] R_min^* R_min
    + O_moment(beta^(-2) + beta^(-1) L^(-4)(1+log L)^4).    (9)
```

The normalized first correction tends to a scale-independent stiffness shift in this even noncompact control as L increases, uniformly in N. In unnormalized units the shift is nu/(4 kappa), and the leading Gaussian geometric kernel remains R_min^*R_min. There is no growing logarithmic correction at this order. This concerns the flat coarse Hessian under the stated real convex model, not arbitrary coarse backgrounds, other nonlinear terms, a compact non-Abelian plaquette law, or the continuum existence/nontriviality. In particular the proof does not address asymptotic freedom or mass-gap generation in SU(2).

Review (3) and the derivative bound for h_p, the exact first-order defect expansion (5), and the dimension-sensitive alias normalization L^(-2) and logarithmic sums in (7)–(8). No measurement was made. The mathematical methods used here are standard moment/integration-by-parts and Fourier estimates combined with the previously proposed uniform projection and covariance bounds; novelty requires a separate literature comparison.
