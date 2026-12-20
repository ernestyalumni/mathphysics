# YM-LEM8i — Uniform weak-coupling curvature-Hessian stability on the flat noncompact fiber

Proposed analytic result, December 19, 2026. Depends on the total-scale constrained flux projection and uniformly weighted vector inverse of LEM8h (`a70342e2e`). Paper only. Independent review required.

An example of the strength and the limits of the uniform kernel result is a noncompact, even, uniformly convex single-plaquette model. At flat total coarse data its normalized effective curvature Hessian differs from the Gaussian effective kernel by O(beta^(-1)) in an exponential coarse-block row and column norm uniformly in the blocking level. This is a local weak-coupling error bound for globally convex noncompact potentials. It makes no assertion that the compact SU(2) Hessian admits this representation.

## 1. Assumptions and flat-fiber moments

Use the real exact fine-flux quotient and total linear-average map of LEM8h. For clarity take a scalar fine flux per plaquette and the potential

```
U_beta(a)=beta sum_p V(a_p),  beta>=1,
V even and smooth,   0<lambda<=V''(t)<=Lambda,
kappa=V''(0),       |V''(t)-kappa|<=C_V |t|² for all real t.  (1)
```

A smooth even uniformly convex potential with bounded local fourth derivative near zero and bounded full second derivative has the last property, with an adjusted constant. The flat total coarse condition is F_c=0, so the conditional fine physical flux equals z in Z_L, the exact zero-total-coarse flux subspace of LEM8h. Its density is proportional to exp(-U_beta(z)) in orthonormal fiber coordinates. It is even and hence each a_p=z_p has mean zero.

The Hessian on the conditional fiber is at least beta lambda I. Tilt by t a_p, which leaves the Hessian unchanged. The variance bound by inverse Hessian (from the vector identity in LEM8f Section 2) gives Var_t(a_p)<=1/(beta lambda), because the coordinate functional is the projection of its ambient unit vector onto Z_L and has norm at most one. Integrating the second log-moment derivative from the zero-tilt mean zero yields

```
E exp(t a_p) <= exp(t²/(2 beta lambda)).
```

Thus P(|a_p|>=x)<=2exp(-beta lambda x²/2) and E a_p^4<=16/(beta²lambda²), uniformly in p,L,N. All tilted integrals exist by global coercivity.

Let K(a) denote the normalized fine curvature Hessian diag_p V''(a_p), and Delta(a)=K(a)-kappa I. For any deterministic ambient vector b (also after multiplying it by any deterministic cell weight W of LEM8h) the diagonal structure and the above bound give

```
|| W Delta(a) b ||_(L²(μ; ambient))
                <= C_D beta^(-1) ||W b||_2,
C_D=4 C_V/lambda .                                          (2)
```

This bound needs only the one-plaquette fourth moments, not their independence. In particular it has no factor equal to the number of fine plaquettes or their count per coarse block.

## 2. The normalized vector equation and its constant comparison

Write Pi=Pi_L for the exact constrained flux projection and R=R_L^flux for the ambient curvature lift from LEM8h. They have uniform exponential block moments. Let L_z be the positive scalar generator of the conditional density at the flat coarse value. Divide the extended ambient-vector form of LEM8h by beta. Its normalized operator and the deterministic Gaussian comparison in the *same scalar measure* are

```
A = (L_z/beta) I + Pi K(a) Pi + lambda(I-Pi),
A_0 = (L_z/beta) I + H_0,
H_0 = kappa Pi + lambda(I-Pi).
```

Both are bounded below by lambda. LEM8h's weighted inverse proof applies to A, uniformly in beta: its Hessian is now the normalized K(a), and the derivative term divided by beta is still invariant and nonnegative under inverse-slot conjugation. Thus for sufficiently small fixed alpha>0 and a coarse cell weight W_y=exp(alpha dist_b(y,y_0)),

```
|| W A^(-1) h ||_(L²) <= (2/lambda) ||W h||_(L²).            (3)
```

For unit coarse plaquette direction F, let h_F=Pi K(a) R F and h_F^0=kappa Pi R F. The latter is a deterministic vector. Since the scalar generator annihilates constants, irrespective of its non-Gaussian measure,

```
w_F^0=A_0^(-1) h_F^0=H_0^(-1) h_F^0=Pi R F .
```

This is also deterministic, and localized in coarse-block operator norm around the base of F. Comparing the two vector equations at the same normalized density μ gives exactly

```
A^(-1)h_F-w_F^0
   = A^(-1) [h_F-h_F^0 - Pi Delta(a) Pi w_F^0]
   = A^(-1) Pi Delta(a) (I-Pi) R F .                         (4)
```

No comparison of the nonlinear conditional density with a Gaussian density is needed here. For F a unit coarse plaquette at base y_F, let W be centered there. The uniform block moments of Pi,R imply that both W R F and W Pi R F have bounded ordinary norm, and W Pi W^(-1) has bounded operator norm. Applying (2) to the deterministic packet (I-Pi)R F and (3) gives

```
|| W (A^(-1)h_F-w_F^0) ||_(L²) <= C beta^(-1).              (5)
```

The same reasoning bounds ||W(h_F-h_F^0)||_(L²) by C beta^(-1). All occurrences of Delta to be estimated using (2) act on deterministic packets; no illicit claim that Delta is a small random matrix in operator norm is required.

## 3. Normalized effective curvature comparison

The exact normalized effective Hessian at flat F_c=0 has the ambient representation of LEM8h, with the coupling factor removed:

```
<F, (K_L^beta(0)/beta) G>
 = E <R F,K(a)R G> - <h_F,A^(-1) h_G>_(L²).
```

Indeed the unnormalized force differential is beta h_F, and the unnormalized vector operator is beta A, so dividing its covariance term by beta gives this expression. The deterministic Gaussian effective curvature kernel in the same ambient representation is

```
<F,K_L^Gauss G> = <R F,kappa R G> - <h_F^0,w_G^0>
                = kappa <R F,(I-Pi)R G>.
```

For exact coarse flux F this is the Gaussian Schur minimum with bare curvature stiffness kappa, by orthogonally removing the constrained zero-coarse flux component. Its ambient definition need not equal a particular diagonal-in-plane representation of the same physical Gaussian form; this common lift/projection representation is used for the comparison.

Let F,G be unit coarse plaquettes at bases y_F,y_G and d=dist_b(y_F,y_G). The difference of the direct Hessian terms is

```
E <R F, Delta(a) R G>.
```

Using the opposite weights centered at y_G and their triangle inequality, (2) and the uniform lift bounds give absolute value at most C beta^(-1) exp(-alpha d). For the force covariance difference expand exactly

```
<h_F,A^(-1)h_G>-<h_F^0,w_G^0>
 = <h_F-h_F^0,w_G^0> + <h_F,A^(-1)h_G-w_G^0>.
```

For each term use the weight centered at y_G on the second factor and its inverse on the first. The triangle inequality bounds the inverse-weighted first factor by exp(-alpha d) times the weight centered at y_F. The localized deterministic comparison, the localized h_F bound from LEM8h, and the O(beta^(-1)) estimates in (5) and its source counterpart therefore yield

```
|(K_L^beta(0)/beta - K_L^Gauss)_(F,G)|
                    <= C beta^(-1) exp(-alpha d) .           (6)
```

All constants in (6) are independent of fine and coarse torus sizes and the total blocking length L. As usual summing over the fixed six planes and polynomial coarse lattice growth yields, for eta<alpha,

```
max absolute exponential row and column sums at rate eta
of K_L^beta(0)/beta - K_L^Gauss <= C_eta / beta .
```

This establishes an O(1/beta) weak-coupling correction in a uniform total-scale curvature-kernel norm at flat coarse data, not just in the norm of its quadratic form. At nonzero coarse data the same argument would require a uniform substitute for (2), for example uniform small fourth moments of the conditional fine physical fluxes; flat-fiber symmetry was used to prove that substitute here.

## 4. Scope and review

The fluctuation bound (2) is for a globally convex real measure, not for a Gaussian approximation or a chart selected by a rare-event criterion. Its diagonal structure and even symmetry are substantial assumptions. The proof cannot be applied to a compact Wilson law via a formal small-log Hessian expansion, because the constrained fiber is not the real linear Z_L, the Hessian lacks the stated global coercivity and curvature factorization, and the correct compact effective Hessian has additional geometry and measure terms. The comparison at F_c=0 alone would also be insufficient for the uniform conditional covariance estimates at arbitrary compact coarse exterior.

Review (4) carefully: both vector equations are taken in the same nonlinear scalar measure, and A_0 inverse on its deterministic source is constant. The beta normalization in Section 3 and the deterministic-source location of every application of (2) are essential to uniformity. This is an analytic noncompact example, with no physical mass-gap claim.
