# YM-SEED30. An alternating test for the total Wilson prediction loss

## Result

On the actual nested Wilson skins, apply one divergence on the product of all selected links. Alternating signs give two contributions of the same sign to the pairing at each interior skin. The cost from plaquettes normal to a flat facet is at most four times the corresponding gradient energy in units of \(\beta\). The doubled pairing pays this factor of four after squaring. We can keep the signed tangential Hessian on the base facet throughout. This avoids transport to a separate strip, its curvature weight and its taper.

Equations (8)–(10) give a finite lower bound and the resulting sufficient test for the middle term of SEED16 (15). It is the signed discrepancy of two totals that matters. For example, at core gradient energy \(4\beta W_i/i\) per step, the total can tolerate a tangential and Hessian cost ratio up to \(4/3\) including equality. These ratios have not been proved for the running Wilson law. There is a full-skin variant with an explicit corner price.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED18, SEED28 and SEED29. The PI checked the alternating pairing and suggested the direct summation by parts. A same-family reader checked the simultaneous slab geometry. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED16-double SEED18-ibp SEED28-bochner SEED29-parallel
do
    git show 858b1ecce:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. One experiment across the skins

Use the periodic SU(2) Wilson law of SEED28 §1, at periods \(4s,8s,8s,8s\), with density proportional to \(\exp(-\beta\mathcal A)\) against product probability Haar. Here \(\beta>0\) and \(\mathcal A\) sums \(c(W)=1-\operatorname{Re}W\) on elementary faces in quaternion notation. The reading \(\partial_r\) contains all positive links anchored on the boundary of \([-r,s-1+r]^4\). Put
\[
 j_0=\lceil3s/4\rceil,\quad D=j_0-\lfloor s/4\rfloor,\qquad
 Y=\partial_{j_0},\quad R_i=\partial_{j_0-i},\quad X=R_D .
\]
Use full \(R_i\) through \(D-1\). The actual final reading is \(\bar X=(B_X,A(X))\). Keep the SEED14–16 early prefix \(B_Y\) and label C, and set \(\bar Y=(B_Y,C(Y))\). The remaining m Y links in raw quaternion coordinates form U. With independent standard Gaussian G use
\[
 \begin{split}
 Z_t&=\sqrt t\,U+G,\quad \mathcal D=(t,\bar Y,Z_t),\quad
 \mu=E[U\mid\mathcal D],\qquad \sigma^2=E[|U-\mu|^2\mid\mathcal D],\\
 F_i&=(E[U\mid\mathcal D,R_i]-\mu)/\sigma,\quad
 [z]=\tfrac12\int_0^T E[\sigma^2 z]\,dt,\qquad W_i=[|F_i|^2] .
 \end{split}
\]
Use zero at zero scale. At every t these random functions use the **same** raw field, observation, prefix and noise. Take \(0<T\le\infty\). All prediction and derivative norms below are finite at fixed lattice by SEED18 (2) and SEED28 §2. In particular \(W_i=I(R_i;Z_T\mid\bar Y)\), with Y replacing \(Z_T\) at infinity.

Let \(2\le H\le D-3\). For \(H\le j\le D-2\) put \(D_j=F_j-F_{j+1}\). The D without subscript denotes the separation. If \(j<l\), the one-anchor separation gives \(E[F_j\mid\mathcal D,R_l]=F_l\), so \([F_j\cdot F_l]=W_l\). Consequently
\[
   [D_j\cdot D_l]=\mathbf1_{\{j=l\}}(W_j-W_{j+1}),\qquad
   \left[\left|\sum_j d_j D_j\right|^2\right]
                      =\sum_j d_j^2(W_j-W_{j+1}).                 \tag{1}
\]
This is orthogonality under the common experiment. The skin sigma-fields need not be nested.

### 2. Integration over all the selected coordinates

On each \(R_i\), \(H\le i\le D-1\), take its core from SEED28 §3. These are the tangential links with both endpoints at least four lattice steps from the rims of their facet. Denote the core gradient by \(\nabla_i\), with the product round metric on the links, and set
\[
        A_i=[|\nabla_i F_i|^2],\qquad H_i=[|\nabla_i^2 F_i|^2].
\]
The letter \(H_i\) denotes a Hessian cost. Both derivative indices in it are core indices. At fixed \(\mathcal D\) each \(F_i\) is a smooth function of its own skin, including the remaining links on that skin. Use these functions as they stand even when the other fields are fixed.

Let P be the union of all the cores, condition on \(\mathcal D\) and the other links, and write \(\nabla_P\) for the product gradient. In this conditional integral the only dependence of the density on P is through \(\exp(-\beta\mathcal A)\). This follows since no pin or noise likelihood reads any link of P. For a vector field v on P denote the componentwise adjoint divergence by
\(\delta v=-\operatorname{div}_P v+\beta\nabla_P\mathcal A\cdot v\).
For vector outputs give v a tangent row per output and use the summed inner products. Let \(v_i\) be a field on core i, depending only on \(\mathcal D,R_i\), extended by zero to other cores. For the moment take smooth fields of finite integrated square and first derivative square. Set \(C_i=[\nabla_i F_i:v_i]\). Integration by parts gives
\[
 \begin{split}
  [D_j\cdot\delta v_i]&=(\mathbf1_{\{i=j\}}-\mathbf1_{\{i=j+1\}})C_i,\\
  \left[\left(\sum_j d_jD_j\right)\cdot\delta\left(\sum_i u_i v_i\right)\right]
        &=\sum_i u_i(d_i-d_{i-1})C_i .
 \end{split}                                                       \tag{2}
\]
Use zero for missing d at either end. All coefficients \(u_i,d_j\) here are deterministic. Differentiation acts on the arguments of the original predictors. Refitting the predictors to the fixed complement would change the test.

For \(v=\sum_i u_i v_i\), a second integration by parts gives
\[
 [|\delta v|^2]\le [|\nabla_P v|^2]+2[|v|^2]
                 +\beta[\nabla_P^2\mathcal A(v,v)] .              \tag{3}
\]
Indeed the exact first term for each row in an orthonormal frame is
\(\sum_{a,b}(\nabla_a v_b)(\nabla_b v_a)\) inside the bracket. Differentiate \(\delta v\) against v, commute the two covariant derivatives to get Ricci \(2I\), and integrate the remaining derivative and drift back onto v. This leaves the transposed product and the derivative of the drift. Cauchy gives (3), with equality for gradients. The first two norms on the right are sums with coefficients \(u_i^2\), because the fields have disjoint active coordinates and each uses only its own skin.

### 3. Normal, parallel and corner plaquettes

Consider any face containing a core edge. The tangential coordinates at its corners stay at least three steps from the facet rims in the base box. In a plane parallel to the facet all four anchors therefore lie on that one skin, including edges outside the core. In a normal plane the opposite tangent is one layer away. The two connectors are normal to the unique facet of their anchor skins, so neither connector is active. This works on the negative facets too, where positive normal links point inward. Translating by one step cannot bring any of these anchors to a different facet or across a period. Thus the normal face has at most two active links, whether or not the adjacent layer is included.

For the normal face, a product geodesic with two entries of speed lengths x and y has second derivative of its action bounded above by \((x+y)^2\). Indeed a unit group factor with velocity length x has acceleration \(-x^2\) times the factor, and the mixed term is bounded by \(2xy\). This includes inverse factors. Use zero for a missing entry. Counting each such face once and each active link in two normal faces gives total at most \(4|v|^2\). This pays all cross terms between neighboring skins, with no hypothesis on their sign.

Let \(L_i\) be the Hessian on core i of the sum of the parallel face costs touching that core, each face once. On each row the velocity is zero on remaining links. All links entering \(L_i\) are read on \(R_i\). Use the signed first line of SEED28 (5), or the equivalent product second derivative. We have proved
\[
   [|\delta v|^2]\le\sum_i u_i^2 B_i,\qquad
   B_i=[|\nabla_i v_i|^2]+2[|v_i|^2]
                +\beta[\,\langle v_i,(4I+L_i)v_i\rangle\,].       \tag{4}
\]
In particular \(B_i\ge0\) by taking just that field. There is no mixed derivative at a corner left uncharged. Core restriction can reduce the pairing, which is why \(A_i\) uses only the selected gradient components.

For the gradient choice \(v_i=\nabla_i F_i\), put
\(N_i=E[K_i\mid R_i,\bar Y,Z_T]-E[K_i\mid R_i,\bar Y]\),
where \(K_i=-\beta\nabla_i\mathcal A\) uses only the core coordinates. Use Y at infinity. SEED29 (1) and polarization on this initial-history matrix give
\[
 \begin{split}
 C_i&=A_i=\tfrac12 E|N_i|^2,\qquad
 P_i=[\langle \nabla_i F_i,L_i\nabla_i F_i\rangle]
                              =\tfrac12 E\langle N_i,L_iN_i\rangle,\\
 B_i&=H_i+2 A_i+\beta(4 A_i+P_i).
 \end{split}                                                       \tag{5}
\]
This \(P_i\) is a signed scalar. The isometry applies even to the commutator term, since it uses only the initial skin. Neither a random weight from a hidden layer nor a normal comparison over several steps enters (5).

### 4. The finite test and both ends

Subtract the square of the error of the trial \(\delta v\) against \(\sum d_jD_j\) from the square of the latter. By (1)–(4), for every choice of u,
\[
 \sum_{j=H}^{D-2}d_j^2(W_j-W_{j+1})\ge
 \sum_{i=H}^{D-1}\{2u_i(d_i-d_{i-1})C_i-u_i^2 B_i\}.               \tag{6}
\]
If \(B_i=0\), then \(\delta v_i=0\) in squared norm, hence \(C_i=0\) by (2) with one adjacent j. Optimize separately in u. For nonnegative w the signs \(d_j=(-1)^j w_j\) maximize every squared difference simultaneously. Use
\[
 w_j=((j+1)/s)^{3/2}\quad(H\le j\le D-2),\qquad
 w_{H-1}=w_{D-1}=0,\qquad b_i=w_i+w_{i-1}.                           \tag{7}
\]
The resulting bound, with zero quotients at zero denominator, is
\[
 \boxed{\displaystyle
 \sum_{j=H}^{D-2} w_j^2(W_j-W_{j+1})\ \ge\
       \mathcal J=\sum_{i=H}^{D-1} b_i^2 C_i^2/B_i .}               \tag{8}
\]
In particular the first and last coefficients on the right are \(w_H^2\) and \(w_{D-2}^2\). Either or both end terms can be omitted.

Set \(\alpha_j=1-(j/(j+1))^3\). Summation by parts gives the exact identity
\[
 \sum_{j=H}^{D-2} w_j^2(W_j-W_{j+1})
   =(H/s)^3 W_H-((D-1)/s)^3 W_{D-1}
           +\mathcal R,\qquad
 \mathcal R=\sum_{j=H}^{D-2}w_j^2\alpha_j W_j.                      \tag{9}
\]
Here the first term and the first summand of \(\mathcal R\) together give \(w_H^2 W_H\). The last negative term has magnitude \(w_{D-2}^2 W_{D-1}\). Project through the last full skin and apply SEED18 (3) at the original endpoint to obtain
\[
 \boxed{\displaystyle
 I(\bar X;Y\mid\bar Y)
 \le \left(\frac{s}{D-1}\right)^3
     \left\{(H/s)^3W_H+\mathcal R-\mathcal J\right\}
                           +9\beta m/T .}                          \tag{10}
\]
At infinity there is no observation tail. In particular, under the SEED18 §5 start and tail conditions, it suffices that
\[
                         (\mathcal R-\mathcal J)_+=o(1).
\]
A surplus of the lower test in one range can offset a deficit in another. Equation (8) gives no per-step lower bound from an individual summand on its right.

### 5. The allowed size of the parallel term

For an interior index \(H<i\le D-2\),
\[
   \frac{b_i^2}{w_i^2\alpha_i}
       =\frac{(i+1)^{3/2}+i^{3/2}}{(i+1)^{3/2}-i^{3/2}}
       =\coth\!\left(\tfrac34\log(1+1/i)\right)\ge4i/3.             \tag{11}
\]
Use \(\tanh x\le x\) and \(\log(1+1/i)\le1/i\). Thus \(C_i^2/B_i\ge3W_i/(4i)\) covers that summand of \(\mathcal R\). With the gradient choice (5), a sufficient pair of tests for these indices when \(W_i>0\) is
\[
            \frac{A_i}{\beta}\ge\frac{4W_i}{i},\qquad
           \frac{P_i}{A_i}+\frac{H_i+2A_i}{\beta A_i}
                                                 \le\frac43.       \tag{12}
\]
Indeed \(B_i\le(16/3)\beta A_i\). The residual \(w_H^2\alpha_H W_H\) is covered by the vanishing starting budget since \(w_H^2=O((H/s)^3)\). No endpoint condition at \(D-1\) is required. The constant in (12) is a sufficient threshold for this test. Failure of (12) does not decide (10).

As a check, in the open Gaussian tile in scaled coordinates of SEED28 §6, at fixed b, infinite T and no nonlinear label, take the core restriction removing a fixed rectangular rim. There the Ricci cost vanishes, the Hessian of the predictor is zero, the parallel form is the squared linear curl and the gradient energy is \((4+o(1))W_i/i\) after the restriction, by SEED28 (10) and SEED29 §6. Its parallel ratio is \(O_b(i^{-2})\) at tile size \(H_{\rm tile}^{10}\) with \(i\le H_{\rm tile}\) tending to infinity. Hence \(C_i^2/B_i=(1+o(1))W_i/i\) in these units, above the threshold in (11). The Wilson input required at physical distances is stronger than this check.

### 6. A full-skin alternative

One may also take every link on each selected skin. Use the same integration by parts over this enlarged union and the full derivatives in (2)–(3). Split each row into core x and remainder y. For any face, separate its second derivative into the core-only term, cross terms and the remainder-only term. A mixed derivative in two distinct entries is bounded by the product of speed lengths. For \(\eta>0\), letting X and Y here denote the sums of core and remaining speeds on that face, the two extra costs together are bounded above by
\(2XY+Y^2\le\eta X^2+(1+1/\eta)Y^2\).
Use four occurrences and six face incidences. Retain the core-only calculation of §3. Thus (4) holds with full derivatives in the first two terms there and the action part replaced by
\[
    \beta[\,\langle x_i,L_i x_i\rangle+
          (4+24\eta)|x_i|^2+24(1+1/\eta)|y_i|^2\,] .               \tag{13}
\]
This pays even pairs of moving links on different facets near a corner. A volume count of remaining edges would not control their gradient energy. The full-skin version has a different pairing and need not improve the core result.

## Not done / not checked

**GAP:** For the start use \(2\le b\le H\), \(b\log(2b)=o(H)\), \(s\ge(10H^{10})^4\), \(\beta\ge(10H^{10})^{80}\), \(\beta m/T=o(1)\), as in SEED18 §5. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), keep the cutoff limit at fixed issued outer index and then the prescribed outer returns. The estimate of \(\mathcal R-\mathcal J\) on that family is open, including the derivative magnitudes on the true histories. The alternating test works directly on this middle term. Any separate Poisson argument via SEED27 must still pay the incoming \(V/W_h\) there. The remaining terms in SEED16 (15), the other masks and the continuum gap are unresolved.

## Resume here

Choose the core field in (4) by weighting the gradient with a bounded inverse of a positive majorant of the normal and parallel forms. This can reduce the price of high spatial frequencies. Its derivative must be included in the first term of (4).
