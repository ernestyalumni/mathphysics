# YM-SEED51. A Wilson prediction bound for the original framed curvature probe

## Result

Let L be one scalar spatial patch probe of SEED50b at scale R. Let \(\mathcal H_d\) be the entire raw field of links based at maximum distance at least d from its center. In the ordinary unselected Wilson law,
\[
 \boxed{\quad
 \|E[L-EL\mid\mathcal H_d]\|_2
         \le C\left[(R/d)^8+R^8/s^6+R^4/\sqrt\beta\right],
       \qquad C_0R\le d\le s,\quad\beta\ge1 .\quad}               \tag{1}
\]
The constant depends on the fixed spatial bump. The variance of L stays bounded below when the last two errors are sufficiently small and R is large. This is a normalized prediction estimate with an unrestricted exterior observation. It applies to the same L that can be predicted well at distances small compared with R.

The main step uses a second integration by parts to pay the part of the curvature variation that would differentiate the observation. Only its **own** squared cost enters this step. The calculation uses no conditional small-field event.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4 (6), SEED8b and SEED50b. Two author-side readers checked the lattice kernel bounds, the second integration by parts and the improved frame errors. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED8b-growing SEED50b-shared-alignment
do
    git show 2abeca2db:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The probe and a localized cochain

Use periodic sides \(4s,8s,8s,8s\) and probability Haar, with density proportional to \(e^{-\beta S}\) for \(S=\sum_f(1-\operatorname{ReTr} U_f/2)\). Use the same lifted coordinate paths from the patch center as in SEED8b, with time first. Put \(F(f)=\sqrt\beta\operatorname{Im}(g_x U_f g_x^{-1})\) for a positive face based at x and path transport \(g_x\). Define the real spatial 12-face cochain h on time zero, zero elsewhere, by
\[
       h(x)=R^5 A_{\rm sp}^3\psi(x/R),\qquad
       V=\sum_f h(f)F(f),\qquad
       L=\int_{S^2}\cos(n\cdot V)\,d\sigma(n).
\]
Here \(A_{\rm sp}\) is the positive spatial nearest-neighbor Laplacian, \(\psi\) the fixed nonnegative nonzero smooth bump of SEED8b, and \(\sigma\) uniform probability. The origin and observation can be translated anywhere on the torus. Distances use the periodic maximum norm. In deterministic lattice sums write \(r_x=1+|x|_\infty\) on the lift. Use \(\ell^p\) for counting norms, \(L^p\) or expectation for probability norms.

On the infinite lattice put \(A_4=d_1d_1^*+d_2^*d_2\) on faces, the positive scalar Laplacian on each component. Define
\[
   v=d_1^* A_4^{-1}h,\qquad w=d_2 A_4^{-1}h .
\]
The Fourier multipliers are locally integrable, and
\(h=d_1v+d_2^*w,\ d_1v=\Pi h\), with \(\Pi\) the orthogonal curl projection as in SEED8b. We use the bounds
\[
 \begin{split}
  \|v\|_\infty+\|w\|_\infty&\le C,\qquad
       \sum_x r_x(|v(x)|+|w(x)|)\le CR^4,\\
  |v(x)|+|w(x)|&\le C R^8 r_x^{-9},\\
  |\nabla_{\rm lat}v(x)|+|\nabla_{\rm lat}w(x)|
                           &\le C R^8 r_x^{-10} .                  \tag{2}
 \end{split}
\]
The last two lines apply at \(r_x\ge C_1R\), with any first lattice difference. Fixed cell multiplicities enter C.

For the first line sum the lazy walk of SEED8b (4) over all times k. For \(k\le R^2\), use the first-difference kernel against \(\|h\|_\infty\le C/R,\ \|h\|_1\le CR^2\). For \(k>R^2\), transfer all seven differences to the kernel against \(R^5\psi_R\) on the plane, of sup norm \(O(R^5)\) and counting mass \(O(R^8)\). The sup estimates sum \(C R^{-1}(k+1)^{-1/2}\) and \(C R^5(k+1)^{-7/2}\) on the two ranges. The counting estimates with weight \(1+|x|^2/R^2\) sum to \(O(R^3)\) as in SEED8b (3), since the large-k series with the additional factor \(1+k/R^2\) still converges. The walk sum uses \(P=1-A_4/32\) and prefactor \(1/32\), giving the stated inverse.

For the last lines, before convolution with the plane bump the multiplier is a product of seven or eight difference symbols divided by the symbol of \(A_4\). On a smooth dyadic shell at frequency \(\rho\le1\) the derivatives of order j of the localized multiplier are bounded by \(C_j\rho^{5-j}\) or \(C_j\rho^{6-j}\), since the denominator is comparable to \(\rho^2\) there. Use differences of rescaled smooth cutoffs equal to one near zero, and a smooth periodic remainder away from zero. Integration by parts in a largest spatial or time component of x, or the direct integral when \(\rho |x|_\infty\le1\), bounds each kernel by
\(C_J\rho^{9}(1+\rho |x|_\infty)^{-J}\) or the version with exponent 10 on \(\rho\). Sum with \(J>10\). The plane convolution at the stated distances costs its counting mass, proving (2).

For a cutoff radius H let \(\chi_H\) be one inside H, zero outside \(2H\), with first differences \(O(1/H)\). Use \(B=\lfloor s/10\rfloor\), \(v_B=\chi_B v,\ w_B=\chi_B w\). Choose \(C_0\) large enough that the inner region covers the full probe and its incidence neighbors. Then
\[
     h=d_1v_B+d_2^*w_B+e,\qquad
       \|e\|_1\le CR^8/B^6,\qquad (d_1v_B,h)=(\Pi h,h).           \tag{3}
\]
Only the cutoff differences in the outer band remain, of size \(O(R^8/B^{10})\) on \(O(B^4)\) cells. The whole construction fits a lift with room for the necessary plaquettes.

### 2. Local errors in second norm

Fix a unit color n. For real cochains use \(F_n(u)=\sum_f u(f)n\cdot F(f)\). Let \(D_a\) vary each edge based at x by left multiplication in direction \(g_x^{-1}n g_x\) times its real coefficient \(a(e)\), and sum. The variation has zero Haar divergence. As in SEED8b §3, a coordinate path to x either avoids that edge or ends with its inverse, in which case the varying vector is right multiplication with coefficient independent of the edge. Write
\[
                        Z_a=\sqrt\beta D_a S .
\]
For smooth H the exact identity is \(E[Z_a H]=E[\beta^{-1/2}D_a H]\).

We record the following estimates on the lift. A subscript \(x_f\) or \(x_e\) indicates the base of a cell. The last estimate applies to real face cochains u.
\[
 \begin{split}
  \|(d_2 F)(x)\|_{L^2}&\le C r_x/\sqrt\beta,\\
  \|Z_a-F_n(d_1a)\|_{L^2}&\le C\beta^{-1/2}
                                  \sum_e r_{x_e}|a(e)|,\\
  \|\beta^{-1/2}D_a F_n(u)-(d_1a,u)\|_{L^2}
                &\le C\beta^{-1/2}\|a\|_\infty\sum_f r_{x_f}|u(f)| .
                                                                    \tag{4}
 \end{split}
\]
For clarity, the first line gains a distance factor over the crude quadratic frame remainder. The SEED4 (6) fourth moment gives \(O(1/\sqrt\beta)\) for each face deviation in fourth norm and \(O(r_x/\sqrt\beta)\) for each link deviation in the coordinate frame by path interchanges. On one elementary cube change instead to paths inside that cube from its base, prefixed by the base's coordinate path. Each local framed link now costs \(O(1/\sqrt\beta)\) in fourth norm by a bounded number of face interchanges. In those frames the scaled imaginary face differs from the additive curl of the scaled imaginary links by \(O(1/\sqrt\beta)\) in second norm. This follows by expanding the four factors to first order, with inversion reversing the imaginary part. The additive terms vanish in \(d_2\). Changing the face frames back conjugates each vector by a product of at most three coordinate-framed links or their inverses. Use their fourth-norm deviations and the bounded fourth norm of the scaled face vector. This costs \(O(r_x/\sqrt\beta)\) in second norm.

For the action derivative differentiate the squared distance of each face from the identity divided by two. The frame commutator makes no contribution to this scalar. A direct insertion differs from the signed unit vector by \(O(r_x/\sqrt\beta)\) in fourth norm because all other factors are nearby framed links. Pair with the scaled face deviation and sum. This gives the second line. For the last line use the same direct insertion and also differentiate the transport to the base of each face. The conjugation derivative is a commutator with a generator of norm at most \(C r_{x_f}\|a\|_\infty\) since the paths are coordinate paths. After scaling by \(\beta^{-1/2}\), the imaginary face costs \(O(1/\sqrt\beta)\) in second norm. This proves (4), including the dependence of the frame on the links.

For \(H=F_n(h)\), (2)–(4) and summation by parts give
\[
 \|H-Z_{v_B}\|_{L^2}\le C(R^8/s^6+R^4/\sqrt\beta).
                                                                    \tag{5}
\]
The error e in (3) is charged by the uniform bounded second norm of each scaled face. The \(w_B\) term uses the first line of (4).

### 3. Price the distant variation without differentiating the observation

Let \(D=\lfloor d/64\rfloor\) with \(C_0\) enlarged so \(D\ge C_1R\) and \(2D<B\). Take
\[
               a=(1-\chi_D)v_B,\qquad a_0=\chi_D v_B .
\]
The far variation a has
\[
 \begin{split}
  \|a\|_\infty&\le C R^8 D^{-9},&
  \sum r_{x_e}|a(e)|&\le C R^8D^{-4},\\
  \|d_1a\|_{\ell^2}&\le C(R/D)^8,&
  \sum r_{x_f}|(d_1a)(f)|&\le C R^8D^{-5}.
 \end{split}                                                       \tag{6}
\]
Indeed use the pointwise estimates of (2) on dyadic spatial-time shells of radius at least \(D-O(1)\), with both cutoff differences bounded by the inverse radius on their supports. This uses four-dimensional counting.

Set \(Y=F_n(d_1a)\), \(z=\|Z_a\|_{L^2}\). By (4) and (6),
\[
 \begin{split}
 \|Z_a-Y\|_{L^2}&\le C R^8/(D^4\sqrt\beta),\\
 E Z_aY=E[\beta^{-1/2}D_aY]&\le
          C (R/D)^{16}+ C R^{16}/(D^{14}\sqrt\beta).
 \end{split}
\]
The second line uses the supremum of the variation over the **whole** path in (4). A path to a distant face can pass close to D. Now bound \(z^2=E Z_aY+E Z_a(Z_a-Y)\) by these two lines and Cauchy–Schwarz. This yields
\[
 \begin{split}
 z&\le C\left[(R/D)^8+R^8/(D^7\beta^{1/4})+
                                  R^8/(D^4\sqrt\beta)\right]\\
  &\le C\left[(R/d)^8+R^4/\sqrt\beta\right].                         \tag{7}
 \end{split}
\]
For the middle term use the geometric mean of \((R/D)^8\) and \(R^8/(D^6\sqrt\beta)\), then \(D\ge R\). No multiplier from the exterior reading occurs in this second integration by parts.

### 4. Prediction from all the distant links

Let B' be any bounded scalar measurable in \(\mathcal H_d\). The variation \(a_0\) differentiates none of its coordinates. For \(|t|\le2\) write \(\Phi(t)=E[B'e^{itH}]\). Replace H in its derivative by \(Z_{a_0}\) using (5) and (7). The error is bounded by
\(C\|B'\|_2\,\mathcal E\), where \(\mathcal E=(R/d)^8+R^8/s^6+R^4/\sqrt\beta\). Use Haar integration by parts for the remaining term with B' fixed by Fubini. The third line of (4) costs \(O(R^3/\sqrt\beta)\) by \(\|a_0\|_\infty\le C,\ \|h\|_1\le CR^2\) and the support of h. The exact coefficient is \((d_1a_0,h)=(\Pi h,h)=c_R(0)\) because the inner cutoff leaves the incidence neighborhood of h intact. Consequently
\[
       |\Phi'(t)+t c_R(0)\Phi(t)|
                        \le C\mathcal E\|B'\|_2 .
\]
Integrate from zero, with \(\Phi(0)=EB'\), take real parts for real B', average over n at \(t=1\), and subtract the same formula for 1 times \(EB'\). This proves (1) by truncation and duality. The proof uses only unconditional Wilson moments.

For the variance statement one may use the same unweighted calculation directly with \(v_B\) and (5), with no distant split. The error is \(O(R^8/s^6+R^4/\sqrt\beta)\) uniformly for frequencies of norm at most two, by choosing the color along the frequency. Thus the spherical cosine variance differs by at most that order from
\[
     e^{-c_R(0)}\left(\sinh(c_R(0))/c_R(0)-1\right).
\]
This uses the two-direction cosine product formula as in SEED8b §4. The variance stays positive uniformly by SEED8b (8).

## Not done / not checked

**GAP:** These are single-probe estimates. The power eight uses six spatial differences and the diameter margin. It is not a uniform rate for arbitrary physical observables. The conditional prediction error can have a nondecaying remainder in d at a fixed regulator. No claim about the other masks or a continuum gap is made.

## Resume here

Apply (1) to the same orthonormal list at all true observation distances. In the joint Gram calculation keep any coherent combinations and the orthogonal complement of the probe space.
