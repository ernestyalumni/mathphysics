# YM-SEED71qvy. A scale from ordinary Wilson readings and a test at a second delay

## Result

Fix one November SU(2) return with the hypotheses of §1. A smooth average of separated stress-trace differences in the **ordinary** Wilson law defines a dimensionless observable. It has fixed-radius brackets and a locally unique crossing in the ordered limit. No seed bound, phase uniqueness or leading-log calibration of the bare coupling is needed to locate such a branch. The branch, token and onset can depend on the return.

Use this length to specify the cell size in SEED71qvw. All eight positive tensor tests at a sufficiently large fixed multiple would suffice if they hold frequently on this same return. For the weaker thermal test \(K_m\le61/1000\), existence at some bounded physical length is **equivalent** to existence at a fixed multiple of this observable length. Neither existence claim is proved.

Equation (8) is a separate finite failure test. It uses a delayed correlation of a four-dimensional source and measured or bounded separated four-point functions on the native torus. At \(m=4s\) it can rule out \(K_m\le1/18\) and therefore the all-mask certificate there. At any fixed multiple of the observable length, a sufficiently far ultraviolet choice of the crossing necessarily fails. The order of quantifiers matters here.

## Labels

**Conjectured** pending independent review. **Source-claims** for the November declarations and the paper trace, folding, growth and attachment inputs below. Three author-side readers checked the scale, finite inequality and conditional return. Paper only. The PI proposed a normalized Ward trace as a scale and the variable-length use of R138b. An author-side reader identified the direct November phase bound below. The motivation is the prescription of holding an observable fixed while changing the cutoff in [M. Creutz, *Confinement, chiral symmetry, and the lattice*](https://arxiv.org/abs/1103.3304), §§1.3 and 6.4. The observable and finite inequalities here are separate deductions.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R69b-selected-tuning R97-native-phase-testing R129-spherical-seed R134-one-unit-growth R138b-diagonal R152-returned-chamber R152s-native-witnesses R153-positive-seed-length R551-period-correction SEED2-slab SEED71qvw-reciprocal-tensors SEED71qvx-cycle-envelope R110ye-one-sequence R110yc-wilson-loops
do
    git show 32bd06719:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Source and order

Write \(J=J_N\to\infty\) for the mesh denominator, \(P=P_p\) for the physical period tending to infinity on the returned volume sequence, and \(2n=PJ\) for the eventually even native side. Keep the issued coupling at that pair of indices, eventually nonnegative, in **all** the comparison boxes. Take eventual returned periods and then eventual mesh indices at each such period. Frequency means arbitrarily late returned periods each with arbitrarily fine hits. All claims below use this one order. Fix physical test shapes, delays and compact radius windows before taking either limit.

Use the ordinary positive Wilson measure with fundamental normalized trace on periodic four-dimensional tori, with the same Wilson identification, transfer and adjoint conventions as R152 and R152s. Assume the point and compact returns, physical label, stress and ultraviolet laws of the November source at pin
`c1bb5a5566b2bad9d593980d470439f815895317`. The following paths are under its `lean/YangMills/` directory.

* `Existence.lean` 18–45 and `FiniteVolume.lean` 28–43 give the two returns on compact separated sets, with the full mesh at fixed period. The unselected correlation is the outer limit. We use continuity and mixture as in `CorrelationHierarchy.lean` 117–137.
* Take the uncentered grade-four Ward trace \(\Theta=\sum_\mu T_{\mu\mu}\) and one fixed native grade-four token lifting it. Use the issued inverse terminal map and scaled finite stencil as in R551 §1. Use its reflected adjoint on the left. Its limiting label is the same trace by the native adjoint and quotient identifications in R551 and R152s. In particular see `LatticeFields.lean` 55–83 and `WilsonProof/NativeSupport/IssuedBridge/OriginalPhaseContours.lean` 23–38. An arbitrary elementary plaquette would require a new matching theorem.
* Let \(T_0(x,y)\) be the mixed two-point function of this label. Mixed translations follow from translation of finite words and compact returns. The selected table is translation invariant by the phase laws used in R97. The rotation and tensor laws of `StressTensor.lean` 71–82 show that the trace is a scalar, by orthogonality after summing the diagonal. The selected subtraction in `CorrelationHierarchy.lean` 145–158,177–197 changes the selected trace pair by a constant by linearity, the unit rule and translation invariance. The selected centered time-axis test obeys the positive short-distance limit there with \(A=3\dim\mathfrak g/\pi^4\).

Here a direct phase estimate is available. The ultraviolet field of the same continuum return supplies `ShortDistance.lean` 43 and 99. Apply `FieldMeasurements.lean` 19–22, PhaseBound, to the two fixed trace labels and \(\delta=1/2\). On any fixed compact separated set of shapes, eventually as \(r\downarrow0\), it gives
\[
     r^8|T_0(rx,ry)-T_*(rx,ry)|\le 2\sqrt r,
\]
where the star refers to the selected uncentered table. By scalar covariance and translation the selected trace depends only on the separation. With \(|x-y|\) bounded above and away from zero, the single-radius limit is uniform after replacing r by \(r|x-y|\). Consequently
\[
        r^8\log^2(1/r)\,T_0(rx,ry)\ \longrightarrow\
                         A|x-y|^{-8}                                \tag{1}
\]
uniformly on that compact set. This does not identify the two tables at any given nonzero radius.

### 2. Calibrating the scale

Fix real nonnegative smooth bumps f on four-dimensional space and \(\psi\) on the line, each of integral one. Take f compactly supported at times in \((1,2)\), and \(\psi\) compactly supported in \((1,2)\). Let \(\vartheta\) reflect time and let e be the unit vector of positive time. Write
\[
 d_t(x,y)=|y+t e-\vartheta x|,\qquad
 d\omega=f(x)f(y)\psi(z)\,dx\,dy\,dz.
\]
For any fixed delay multiplier \(\tau\ge0\) put
\[
 \begin{split}
 F_\tau(r)&=r^8\operatorname{Re}\int
   [T_0(r\vartheta x,r(y+\tau e))
      -T_0(r\vartheta x,r(y+(\tau+z)e))]\,d\omega,\\
 A_\tau&=A\int[d_\tau(x,y)^{-8}-d_{\tau+z}(x,y)^{-8}]\,d\omega>0 .
 \end{split}                                                       \tag{2}
\]
The distances strictly increase with t. The subtraction removes constant changes of the trace mean. By (1),
\[
    F_\tau(r)\log^2(1/r)\to A_\tau,\qquad
    \tau^9 A_\tau\ \longrightarrow\ 8A\int z\,d\omega
                         \quad(\tau\to\infty).                     \tag{3}
\]
For the second limit integrate the derivative of \(d_t^{-8}\) from \(\tau\) to \(\tau+z\) and use compact supports. The first limit always fixes \(\tau\) first.

At the regulator let \(f_r(u)=r^{-4}f(u/r)\). Use the mark
\[
       V_r=J^{-4}\sum_x f_r(x/J) O(x),\qquad
       b_j(r)=(rJ)^{-1}\psi(j/(rJ)),\quad j\ge1 ,
\]
with centered-box integer sites and the native insertion O from §1. Write \(C_l(r)\) for the real part of the actual periodic reading of the reflected adjoint mark and the forward mark shifted by \(l\ge0\) lattice steps. Use the literal discrete differences
\[
     D_k(r)=r^8\sum_{j\ge1} b_j(r)[C_k(r)-C_{k+j}(r)],
              \qquad k=\lfloor\tau rJ\rfloor .                    \tag{4}
\]
The weights need no discrete renormalization. For a fixed compact interval of positive radii the readings eventually fit, including every translated stencil. The ordered convergence is uniform in r there,
\[
           D_{\lfloor\tau rJ\rfloor}(r)\to F_\tau(r),\qquad
                         D_0'(r)\to F_0'(r).                       \tag{5}
\]
Indeed set \(u=x/J,v=y/J,t=j/J\) in (4). In these physical variables the weight against the mesh volume is \(r^8 f_r(u) f_r(v) r^{-1}\psi(t/r)\). The weights, and their r derivatives, have common compact support and bounded absolute Riemann sums. All configurations lie in one compact separated set on the displayed interval, allowing the one-step rounding of the extra delay. At fixed sufficiently large period use the compact inner point estimate and uniform continuity of that period's table. The resulting Riemann sums converge uniformly by continuity on the product with the radius interval. The outer point estimate applies uniformly on the same shapes. For zero delay r enters only the weight, so differentiation of the finite sums and the limiting physical-coordinate integrals gives the second part of (5). No derivative of a microscopic field is being estimated.

In particular, for every sufficiently large **fixed** integer a,
\[
                F_0(e^{-2a})<A_0/(2a^2)<F_0(e^{-a}).
\]
Both strict inequalities hold eventually with \(D_0\) in the given order. A crossing exists between these fixed radii. To obtain a stable branch choose a point inside this interval where \(F_0'>0\) by the mean value theorem, then a closed subinterval \([l,u]\) there with \(F_0'\ge2\gamma>0\). Choose any positive rational target between its endpoint values. The subinterval can be taken with rational endpoints. Now **freeze** the target and window. The continuum root \(\rho\) and eventual finite roots \(\rho_{N,p}\) in this window are unique there. Their displacement is at most \(\sup_{[l,u]}|D_0-F_0|/(2\gamma)\). The finite slopes are eventually at least \(\gamma\). Any numerical root residual at most b inside this window would cost at most another \(b/\gamma\). We have no numerical onset for (5). The construction fixes a scale on the issued family without choosing another bare trajectory by fitting the observable.

### 3. An independent four-dimensional test at the same bare coupling

Write \(K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)\) with the full periodic Wilson law. Test either of these premises, always at the native coupling:
\[
 \begin{array}{c|c|c}
 \text{hypothesis} & \text{length constraints} & z_*\\ \hline
 K_m\le d,\quad 0<d\le1/18 &128\le m\le n &17d\\
 K_m\le61/1000 &16384\le m\le2n/9 &(99879/100000)^{2/9}
 \end{array}                                                       \tag{6}
\]
R134 (1) in the first case and R138b (8) in the second give \(K_n\le z_*^{n/m}/16.9\). Put
\[
                           \delta=z_*^{n/m}/16 .
\]
On the native spatial side \(2n\) normalize the positive semidefinite transfer by its largest eigenvalue to W. Write \(\Omega\) for a unit top vector and \(Z'=\operatorname{Tr}W^{2n}\). By the trace argument of R149 §1,
\[
  \operatorname{Tr}W^n\le e^{K_n},\qquad
  \sum_{i\ne0}\lambda_i^n\le\delta,\qquad
  Z'-1\le\delta^2,\qquad
  \lambda_i^k\le z_*^{k/m}\quad(i\ne0).
                                                                    \tag{7}
\]
Here \(0\le\lambda_i\le1\) and \(\lambda_0=1\). The constant uses \(e^{1/16.9}-1<1/16\) and convexity, for example bound the exponential tail after its linear term at x by \(x^2/[2(1-x)]\). These steps use only ratios and the original Wilson identification.

For a finite test suppose the positive-time stencil fits strictly inside \([0,h]\) for V, with \(h\) an integer, and let A now denote its folded marked kernel in normalized steps. The amplitude in (1)–(3) will only be used again outside this calculation. Set \(B_l=A^* W^l A\), \(h_l=2h+l\). Use every delay \(l\in\{0,k,j,k+j\}\) needed for (4). Require \(c_l=n-h_l-J>0\). Write
\[
 \begin{split}
  {\cal J}(B_l)&=\operatorname{Tr}(B_l^* W^{2J}B_l W^{2c_l})/Z',\\
  L_k(r)&=r^8\sum_j b_j(r)\,[\sqrt{{\cal J}(B_k)}
                                     +\sqrt{{\cal J}(B_{k+j})}] .
 \end{split}
\]
The first expression is nonnegative, the actual reflected four-point reading of two copies of the composite, with a gap \(2J\) at their near ends. All steps and insertions are those of R152 §§2–4, including the shifted anchor when a time bond is reflected. In particular \(C_l=\operatorname{Tr}(W^{2n-h_l}B_l)/Z'\). These are ordinary periodic expectations. Products of sums mean sums of products of the original marks.

**Finite rejection rule.** Either hypothesis in (6) implies
\[
      \boxed{\quad D_k(r)\le z_*^{k/m}[D_0(r)+\delta L_0(r)]
                                         +\delta L_k(r).\quad}    \tag{8}
\]
For a directed comparison also check \(D_0+\delta L_0\ge0\), itself necessary. All inputs on the right and left can be defined without knowing \(K_m\). An observed violation with verified errors would exclude the tested inequality on that regulator.

Indeed \(C_l\) differs from \(\langle v,W^l v\rangle\), \(v=A\Omega\), by at most \(\delta\sqrt{{\cal J}(B_l)}\). To see this set \(U=W^J B_l W^{c_l}\), \(P_o=|\Omega\rangle\langle\Omega|\). The difference equals
\(\operatorname{Tr}((W^n-Z'P_o)U)/Z'\).
The squared Hilbert–Schmidt norms of the two factors are \(Z'(Z'-1)\) and \(Z'{\cal J}(B_l)\), respectively. Replacing the two differences in (4) therefore costs \(\delta L_k\) and \(\delta L_0\). The leading component cancels. On each eigenvalue the remaining delayed quadratic weight is
\[
              \lambda_i^k \sum_j b_j(r)(1-\lambda_i^j),
\]
with the sum nonnegative. Apply (7) to get (8). This test reads a delayed shape with the same physical mark and **no refitting** of r or the coefficient vector. It needs no assertion about phase purity or the attached spectrum.

For clarity an optional connected variant needs no delayed subtraction. Write \(a_r=E V_r\), let \({\cal J}(A)\) use h in place of \(h_l\), and put
\[
 Y_l=r^8(C_l-|a_r|^2),\qquad
 R_l=r^8\left[\delta\sqrt{{\cal J}(B_l)}
        +\delta\sqrt{{\cal J}(A)}
             (2|a_r|+\delta\sqrt{{\cal J}(A)})\right].
\]
Then \(Y_k\le z_*^{k/m}(Y_0+R_0)+R_k\). Apply the same trace comparison to A for the leading scalar and bound the difference of squared moduli. The exact leading subtraction leaves the excited spectral terms with unit weights at zero delay. This variant charges the mean separately.

### 4. Physical length and the ultraviolet obstruction

Use \(r=\rho_{N,p}\), take any fixed \(b>0\), and put
\[
            s=\lceil b rJ\rceil,\qquad m=4s,\qquad
                                k=\lfloor\tau rJ\rfloor.           \tag{9}
\]
The cell length and comparison length in units of the observable tend to b and \(4b\). The second full observable is \(K_m\) in the periodic four-dimensional theory on these boxes. All eight tests (3) of SEED71qvw imply the first case of (6) with \(d=1/18\) by SEED2. They may be implemented as exact inequalities or with certified errors, for instance by the positive trial (11). The one-bit test alone does not give that implication.

On the compact bracket, for any fixed \(\tau\) the two L terms in (8) stay bounded eventually. Choose \(h=HJ\) for a fixed positive integer H large enough to cover all marks and their stencils. The four groups of sites in \({\cal J}(B_l)\) range in a fixed compact separated set, after translating the two blocks to the positions of R152 §3. Within a composite the two groups are separated by the positive minimum times and across the two composites by the near gap of two physical units. The far gap tends to infinity in the outer period. The compact point bounds apply to the expanded four-token sums, whose absolute smearing weights have bounded sums. The same applies to the connected variant with one and two tokens. In particular the estimate uses no bound on a coincident microscopic square.

If one row of (6) holds frequently with (9), then \(n/m\to\infty\), \(\delta\to0\) and (5), (8) imply
\[
                 \frac{F_\tau(\rho)}{F_0(\rho)}
                       \le z_*^{\tau/(4b)} .                        \tag{10}
\]
The division is safe by the positive target. For example for \(d\le1/18\) and a positive delayed ratio, the test forces
\[
                  d\ \ge\ \frac1{17}
                  \left(\frac{F_\tau(\rho)}{F_0(\rho)}\right)^{4b/\tau}
                               \qquad(\tau>0).
\]
This prices an obstruction in the actual ordinary mixed table. A related necessary condition from the connected variant has the limiting short-distance delayed ratio
\[
  \frac{\int f(x)f(y)d_\tau(x,y)^{-8}\,dx\,dy}
       {\int f(x)f(y)d_0(x,y)^{-8}\,dx\,dy}.
\]
The mixed one-point contribution is bounded before multiplication by \(r^8\) by translation invariance. This gives the order \(\tau^{-8}\) version of the selected-state check suggested by the PI.

For a fixed b, choose a finite positive \(\tau\) so large that \(A_\tau/A_0>2 z_*^{\tau/(4b)}\) by (3), even for the larger of the two bases with \(d=1/18\). Fix that \(\tau\). Then for **all sufficiently small fixed** \(\rho>0\), (3) contradicts (10). Hence all branches from sufficiently far ultraviolet brackets fail (6) eventually for this b. This is a test at a second delay after the radius has been set. It does not justify varying the physical bracket with the cutoff. It is consistent with R153 and gives a finite witness criterion (8) in addition to a length restriction.

One can also hold the entire second test at a different fixed radius \(r_1\). Use (8) there with \(k=\lfloor\tau r_1J\rfloor\), retaining m from (9). For any
\(0<B=F_\tau(r_1)/F_0(r_1)<1\), a frequent hit requires
\[
              4b\rho\ \ge\
                 r_1\,\frac{\tau\log(1/z_*)}{\log(1/B)} .          \tag{11}
\]
Such pairs exist by (2)–(3), since at some fixed large delay the leading ratio is strictly between zero and one. Here take \(F_0(r_1)>0\), also forced by the companion inequality to (8) on frequent hits when the ratio is defined. The right side involves a fixed ordinary correlation ratio independent of the scale-setting branch. It gives a positive length bound for that return without knowing the first passing box.

### 5. What this reformulates

Fix a single calibrated branch from §2. The following two existence statements are equivalent on its return.

1. Frequently there is an integer \(m\ge16384\) with \(m/J\le L_+\) for some fixed finite \(L_+>0\), at which \(K_m\le61/1000\).
2. For some fixed positive integer b the lengths (9) frequently have \(K_{4s}\le61/1000\).

The second gives the first by the upper bracket. Conversely choose b so \(4b l>(9/2)L_+\). On the same hits R138b (8) with target \(4s\) gives \(K_{4s}\le1/16.9<61/1000\). Increasing b further reaches any fixed positive thermal threshold. The statement uses no monotonicity assumption outside the comparison's range. There is no asserted converse from a small thermal cost to all eight conditional tests.

For the conditional mass bound in the first statement, set \(z_*=(99879/100000)^{2/9}\). On those hits (7) eventually holds at the actual native half-side, since \(n/m\to\infty\) in the ordered sense. For fixed \(t>0\), excited eigenvalues raised to \(\lfloor tJ\rfloor\) are at most \(z_*^{(t-1/J)/L_+}\). Apply the composite estimate in §3 to any pair of fixed separated positive-time words, just as in R152 §§3–5. The same argument allows different left and right words, with a possibly non-self-adjoint composite and its actual reflected adjoint in the error. Its extra four-block moment stays bounded by point returns at the fixed separated configurations. At delay zero this gives convergence of the norms of the vectors obtained by applying the folded marks to the leading vector, and the empty-word pairing gives convergence of their vacuum coefficients. At fixed delay it gives the mixed Gram entries. Subtract the leading component and pass the spectral inequality on finite linear combinations to the limit. The mixed centered heat form is bounded by \(z_*^{t/L_+}\) times its zero-delay value. R152 §6, taking the two-car train separation to infinity after both ordered returns and using continuity and full support, then gives phase equality on separated words. Require the matched strengthened witness of R152s §1 for the physical conclusion. Under its common resolution, onto isometric attachment and energy-Laplace identification this excludes the attached positive-energy band through any
\[
                    E<\frac{2\log(100000/99879)}{9L_+}.
\]
No assertion about the upper endpoint is needed. This implication concerns the attached return subject to those hypotheses. In the first row of (6) the same argument uses \(z_*=17d\). No phase equality entered the scale construction or the rejection test.

### 6. Scope of existing controls

* At strong coupling SEED2 §4 gives a uniform cell comparison at \(s=64,\ \beta\le1/36\), and R129 (1) reports \(K_2<1/45\) through \(\beta=0.348\) by a separate argument. The issued coupling eventually leaves both ranges.
* R110ye records a joint spectral and flux result in two long directions with a small twisted two-torus, in units of its side. R110yc gives an upper area bound for long-plane loops. Passing from this geometry to the ordinary boxes of (6) would require additional estimates on the twist and transverse size at the matched scale. An upper area bound alone does not fix a ratio of four loops.
* The construction selects a length, keeping the actual issued parameter on every comparison. It does not show that independently tuned bare roots with a common leading logarithm have the same readings. For the native period selection see R69b on selected tuning.

## Not done / not checked

**GAP:** No proof of either existence statement in §5, no representative coefficients or numerical root interval, and no verified continuum gap. The November inputs and earlier paper growth comparisons are used as cited. No Lean replay, lattice run or tensor contraction was performed.

## Resume here

For a fixed bracket, a fixed b and a fixed held-out delay, enclose both sides of (8) at the same native parameters before spending effort on an all-mask trial. A failure of (8) rules out the corresponding thermal threshold at that block. A pass of (8) does not verify it. The missing positive estimate remains the ordinary thermal or all-mask bound at a sufficiently large finite physical size.
