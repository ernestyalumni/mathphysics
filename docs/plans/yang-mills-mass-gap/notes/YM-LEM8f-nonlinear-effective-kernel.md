# YM-LEM8f — Effective nonlinear curvature Hessian and one-step locality

Proposed analytic result, December 19, 2026. Depends on LEM8 (linear lift and fiber gap, `8a7c64920`), LEM8c (variance-dual identity, `db22c9d6f`) and LEM8d (`3bfec845f`). Paper only. Separate proof review required.

For a globally uniformly curvature-convex noncompact fine field with a configuration-dependent curvature Hessian of exponential range, the nonlinear induced coarse density after a factor-two linear block step again has a curvature Hessian of exponential range, with a positive curvature-energy floor. The proof gives the exact force-covariance formula, including the contribution from fluctuations in the constrained fiber. Uniform curvature comparison across the full linear-average tower follows separately from the source's Gaussian effective-energy comparison. The one-step kernel range estimate does not establish uniform exponential moments across a growing tower.

## 1. Linear coordinates and hypotheses

Use a finite real Maxwell energy quotient on a four-dimensional periodic fine torus. Take the factor-two average (or straight path for the one-step statement). As in LEM8 use the map V, lift R and fiber chart L_f, and write physical fields as a=Rv+L_f z in the chosen tree gauge. The fiber z is Euclidean with

```
V(Rv)=v,  V(L_f z)=0,
Q(Rv)=4 Q_c(v),  d_min I<=L_f^* Q L_f<=d_max I,
d_min=1/224, d_max=528.
```

The corresponding curvature operators are

```
B=d L_f,  P F=dR v when F=d_c v.
```

For the crossing-link lift R the operator P is defined on all coarse plaquette arrays F, whether exact or not: duplicate each coarse plaquette at its fine crossing locations in the four transverse copies, with no other contributions. The support and identity on exact curvatures are the lift identity of LEM8 Section 1, and ||P||²=4. Both B and P have bounded absolute row and column sums and fixed finite range when measured between block bases.

Assume the fine density is proportional to exp(-U(a)) on the whole real quotient, with U smooth and

```
D²U(a)[h,k] = <dh,K(a) dk>,
lambda Q <= D²U(a) <= Lambda Q,  0<lambda<=Lambda,
max(sup_i sum_l e^(eta dist_b(i,l))|K(a)_il|,
    sup_l sum_i e^(eta dist_b(i,l))|K(a)_il|) <= M_eta.         (1)
```

All constants are uniform in configuration and volume. The curvature operator K(a) may be taken symmetric, replacing it by its symmetric part if needed. The positivity bounds in (1) need only hold on actual physical curvatures unless the stronger ambient statement of Section 5 is invoked.

Let the induced coarse potential be

```
U_c(v) = -log ∫ exp(-U(Rv+L_f z)) dz .                       (2)
```

Constant Jacobians, including the chosen real tree-gauge quotient normalization, are absorbed in the additive constant in U_c. The conditional measure of z in (2) is μ_v. Its Hessian in z is B* K(a) B >=lambda d_min I, so it is uniformly coercive at each v. The smoothness and uniform Hessian bound give growth of first derivatives at most linear along every fixed finite-dimensional fiber, and Gaussian confinement. Differentiation of (2) twice is therefore valid by dominated convergence locally in v. All resulting terms are integrated against the same normalized μ_v.

## 2. Exact effective curvature Hessian

For physical coarse directions h,k let F=d_c h, G=d_c k. Then

```
D²U_c(v)[h,k]
 = E_v[D²U(a)[Rh,Rk]] - Cov_v(DU(a)[Rh], DU(a)[Rk]).
```

The first term is E_v <P F,K(a)P G>. For the force covariance the fiber differential is

```
grad_z(DU(a)[Rh]) = B* K(a) P F.
```

Define the vector field h_F(z)=B* K(Rv+L_fz) P F, also for arbitrary coarse plaquette arrays. Let A_v be the Helffer–Sjöstrand vector operator on this conditional fiber, with form

```
A_v(u,w)= E_v[sum_i <∂_i u,∂_i w> + <u,B* K(a)B w>].
```

It is bounded below by lambda d_min. Its covariance identity (LEM8c Section 2) yields, on all actual coarse curvatures, the following representation:

```
D²U_c(v)[h,k] = <F,K_c(v) G>,
<F,K_c(v)G> = E_v <P F,K(a)P G>
                 - <h_F,A_v^(-1)h_G>_(L²(μ_v; fiber)).       (3)
```

The second line defines a symmetric kernel on the whole ambient coarse plaquette array space. The force need not be defined for a non-exact F: its vector source h_F is well-defined and the second line extends the quadratic representation from exact curvatures. The minus sign is essential; omitting it would produce the unrelaxed Hessian of the chosen lift.

The physical Hessian comparison is sharper than the lift-specific upper bound. In (3) one can replace R in the differentiated direction by *any* linear lift satisfying V R=I. The change of variables in the fiber is a translation by a function linear in v, with unit Jacobian. Thus (2) and its derivatives are unchanged. From A_v>=B*K(a)B pointwise in the vector form, inverse order gives

```
<h_F,A_v^(-1)h_F> <= E_v <h_F,(B*K(a)B)^(-1)h_F>.
```

The right side is the usual variance bound by inverse Hessian, here directly from the same vector representation. Substitution in (3) gives the lower bound by the averaged pointwise Schur minimum:

```
D²U_c(v)[h,h] >= E_v inf_z' D²U(a)[Rh+L_f z',Rh+L_f z']
               >= lambda inf_(Vb=h) Q(b) = lambda S_1(h).
```

For the upper bound drop the nonnegative covariance and differentiate using the Gaussian minimizing lift of h, which is linear in h. This gives D²U_c(v)[h,h]<=Lambda S_1(h). Consequently

```
lambda S_1 <= D²U_c <= Lambda S_1 .                         (4)
```

For the linear average Q_c<=S_1<=4 Q_c. For a straight path Q_c/4<=S_1<=4 Q_c follows from the path-square comparison and the crossing lift. Thus there is a uniform positive physical curvature floor after one step regardless of the detailed force covariance, with the stated geometry constants.

## 3. Weighted vector inverse on the fiber

Let w(y)=exp(alpha dist_b(y,y_0)) for an arbitrary coarse base y_0, and let W_z and W_F be the corresponding weights on fiber coordinates and fine flux coordinates. Periodic distance is used. Because B is a local stencil, multiplying on the two sides by these weights keeps its norm uniformly bounded and changes it by O(alpha), by the absolute row/column Schur bound. Similarly (1) gives

```
|| W_F^(-1) K(a) W_F-K(a) || <= C alpha,       0<alpha<=eta/2,
```

uniformly in a and y_0. The inverse conjugation has the same estimate. Combining with B and its transpose shows

```
|| W_z^(-1) B*K(a)B W_z - B*K(a)B || <= C_D alpha.
```

Indeed B*K(a)B has uniform exponentially weighted row and column sums from its fixed local factors and (1). All bounds are pointwise in configuration. Take alpha<=min(1,eta/2,lambda d_min/(2C_D)). The derivative part of A_v is unchanged under inverse-slot conjugation by the deterministic W_z, and the Hessian part is coercive with floor at least lambda d_min/2. Testing the vector equation A_v u=f against W_z²u yields

```
|| W_z A_v^(-1) f ||_(L²) <= (2/(lambda d_min)) ||W_z f||_(L²).  (5)
```

To spell out the test, set u_W=W_z u and use
A_v(W_z^(-1)u_W,W_z u_W)=<f,W_z u_W>=<W_z f,u_W>.
The form's derivative term is nonnegative and its Hessian is bounded below by lambda d_min/2 after conjugation. The weights preserve the form domain at each finite volume. No derivative of the random kernel K(a) enters this argument.

## 4. Exponential moments of the effective kernel at this step

For a coarse plaquette index i (base y_i and orientation), take e_i the unit plaquette array, and use weight with center y_i. Since P e_i is a local flux packet with bounded support, (1) and the local factors give a uniform constant C_h such that

```
|| W_z^(i) h_(e_i) ||_(L²(μ_v)) <= C_h .
```

This follows even pointwise in z from
W_z B* W_F^(-1), W_F K(a) W_F^(-1), and W_F P e_i, all of uniformly bounded norm. For a second index l, the triangle inequality for block distance gives

```
|| (W_z^(i))^(-1) h_(e_l) ||_(L²) <= C_h e^(-alpha dist_b(y_i,y_l)).
```

Apply (5) to h_(e_i). Using the symmetry of the inverse, the force-covariance kernel in (3) satisfies

```
|<h_(e_l),A_v^(-1)h_(e_i)>| <= [2 C_h²/(lambda d_min)]
                                    e^(-alpha dist_b(y_i,y_l)).
```

The direct kernel E_v<P e_l,K(a)P e_i> has the same exponential bound from (1) and the fixed support of P. Thus

```
|K_c(v)_(l,i)| <= C' exp(-alpha dist_b(y_i,y_l)) .            (6)
```

The constants depend only on the hypothesis constants of (1) and the fixed one-step stencils and gap. The four-dimensional coarse torus has a uniform polynomial growth bound of the number of plaquette bases at distance r, including its six orientations. Summing (6) gives absolute exponential row and column moments at any eta'<alpha, uniformly in v and volume.

This establishes the hypotheses of LEM8c for the next coarse law at fixed step, and those of LEM8d for the subsequent conditional fine screening if the required constants are allowed to depend on this step. In a conditioned coarse rectangle the ambient kernel is simply compressed to its active flux bases and retains the same bounds. The probability densities remain on the full affine Euclidean quotient; the proof does not invoke chart truncation.

## 5. Ambient ellipticity, and uniform physical comparison across the tower

If the stronger fine assumption lambda I<=K(a)<=Lambda I holds on *all* fine plaquette arrays, the kernel in (3) can be chosen with an ambient ellipticity bound as well. Define C to average fine curvature over the factor-two coarse squares: for the linear average,

```
(C F)_(y,mu nu) = (1/16) sum_(x in B_y) sum_(s,t=0,1)
                                      F_(x+s e_mu+t e_nu,mu nu).
```

Then C d=d_c V. Also C P=I on all coarse plaquette arrays because every translated fine square in that sum sees exactly one of the four fine crossing copies for the given coarse plaquette. C B=0. By Cauchy-Schwarz its squared norm is at most one: there are 64 terms per output with coefficient 1/16 and each fine plaquette occurs four times in the full sums, counting repetitions. For straight paths use the single aligned square sum (norm at most two), for which C P=I and C B=0 also hold.

The same inverse-Hessian Schur argument as in Section 2 now applies to arbitrary ambient coarse array F in (3), because K is bounded below on that larger space. Thus

```
<F,K_c F> >= lambda inf_z' ||P F+B z'||²
          >= lambda ||F||² / ||C||²,
<F,K_c F> <= Lambda ||P F||² <= 4 Lambda ||F||² .
```

In particular the ambient lower bound lambda is preserved at the average step, with the upper constant at most multiplied by four in this representation.

For the *physical* Hessian a stronger uniform tower comparison is available without assuming ambient ellipticity. Apply Section 2 directly to the whole linear map V^(k), integrating all zero-coarse variables at once in any linear fiber coordinates. The finite-dimensional conditional Hessian is positive on the quotient at every v because of the fine lambda Q hypothesis. The same differentiation, covariance representation and inverse-Hessian minimum give

```
lambda S_k <= D²U_k <= Lambda S_k,
S_k(v)=inf_(V^(k)b=v) Q(b).
```

The source's Gaussian effective-energy theorem (Hexagon v7, around main.tex 25604) gives Q_k<=S_k<=256 Q_k, including the finite periodic version explained in LEM8. Consequently lambda Q_k<=D²U_k<=256 Lambda Q_k at every level, uniformly in the scale index. No locality assumption on intermediate nonlinear Hessians was used for this comparison. The iterated marginal coincides with the direct marginal because the block maps are linear and their fiber Lebesgue disintegrations differ only by constant Jacobians.

## 6. What remains for a uniform nonlinear tower

The constants in (6) are one-step constants. A direct iteration of the proof chooses the next exponent smaller than the previous kernel moment and the ratio involving C_D and the fiber Hessian floor. The new moment M_eta' may be much larger. Even though (4) gives the uniform physical curvature comparison by the direct k-level argument, it does not keep the next kernel moment uniformly bounded. Thus repeated application does not prove summability of the averaged constants at an unbounded sequence of nonlinear scale indices.

There is a concrete candidate for improving this. In the source's effective-upper construction (Whitney cubical forms, around main.tex 25518–25630), for block length L=2^k the interpolating field Pi times the inverse of the scale-independent coarse filter T gives a right inverse of V^(k) with Q(Pi T^(-1)v)<=256 Q_k(v). Its curvature map can be extended to ambient coarse plaquette arrays by the displayed Whitney two-form expression. It is exponentially localized in coarse-block units because T has the fixed strictly positive tridiagonal-product symbol. The single-step proof would yield uniform tower kernel locality if its fiber vector inverse could be shown to have a uniform weighted response to those total-scale curvature packets, at exponential weights in units of L. This is a localization problem for the *entire fine zero-V^(k) constraint fiber*, with dimension and internal scales growing with L. The one-step block-tree gap by itself is not such a total-fiber estimate. A multiscale weighted gauge quotient or quantitative total-fiber curvature projection bound is needed. This isolates a possible route for nonlinear uniformly convex models, separate from transferring any result to the compact Wilson law.

## Review request

Check the fiber force differential and sign in (3), the minimum under changing the lift in (4), and the weighted vector inverse (5) with its deterministic configuration-independent weights. Check the ambient duplication and fine-square count in Section 5 if using that stronger conclusion. Uniform one-step range bounds and uniform physical ellipticity across the tower are distinct claims; no uniform nonlinear tower kernel bound or compact Wilson conclusion is asserted.
