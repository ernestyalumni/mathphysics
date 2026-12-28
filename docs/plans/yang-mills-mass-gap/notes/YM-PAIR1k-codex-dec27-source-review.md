# YM-PAIR1k independent source review

## Disposition

**Accept the directed certificate construction for items 1 and 2 at \(\beta=11949/5000\).** The acceptance is a static mathematical and Rust source review. Given the archived successful execution, PAIR1g interpolation, the PAIR1g/R136 field screens and the PAIR1g2 origin-ball argument complete
\[
 \rho_\beta(b,d)\le a=\frac{I_2(\beta)}{I_1(\beta)}<\frac12,\qquad
 \rho_\beta(b,d)=a\ \Longleftrightarrow\ b=d=0 .
\]
The proof covers equal, parallel and antiparallel fields throughout the field domain. Neither author run was repeated in this review. The Kimi and Gemini comparisons in the author note are floating-point checks of selected values. The remaining verification gap is a second directed implementation or a replayable certificate containing the verified pointwise witnesses.

Reviewed integrated pin `76a75868fcbb69dd489de96d4c086662801faf65`, PAIR1k report `688194a1c`, registration `f6e34c9e0`, post-pilot source revision `043c7bdb4` and execution receipts `4359bc55f`. The source blobs are `6f1009b848b6dae73e61f214166400887331f4a8` for `src/main.rs` and `d8d463ee0dda1ad4a643d1f0eeed8797cc392cfa` for `src/interval.rs`, under `ledger/evidence/YM-PAIR1k/`. This review treats the fixed-coupling proof. A numerical root of the curvature coefficient in item 3 leaves the full claimed interval above that root to a separate sign argument.

## Normalized operator and truncation

Let \(\sigma\) be probability Haar on \(S^3\), \(F(z)=\sum_{k\ge0}(z/4)^k/[k!(k+1)!]\), and
\[
 D_X(x)=F(|d+\beta x|^2),\qquad D_Y(y)=F(|b+\beta y|^2).
\]
Integration over the other spin gives \(p_X(x)=e^{b\cdot x}D_X(x)/Z\) and \(p_Y(y)=e^{d\cdot y}D_Y(y)/Z\). Conjugate the conditional expectation \(L^2(p_Y)\to L^2(p_X)\) by the two isometries \(f\mapsto \sqrt{p}\,f\) to \(L^2(\sigma)\). The partition constant cancels and the kernel is
\[
 S(x,y)=\sqrt{w_1(x)}\,e^{\beta x\cdot y}\sqrt{w_2(y)},\qquad
 w_1(x)=e^{b\cdot x}/D_X(x),\quad w_2(y)=e^{d\cdot y}/D_Y(y).
\]
Conditional Jensen gives \(\|S\|=1\), attained by the marginal square roots. Positivity of the joint density implies that equality in conditional Jensen requires an almost surely constant original function. Thus the top singular value is simple, and the next singular value is \(\rho\).

Place the fields in a fixed plane and use the complex Fourier sectors of the angle in the perpendicular plane. In sector \(m\), the kernel factor depending on the perpendicular radii is \(I_{|m|}(z)\), with \(0\le z\le\beta\), and the other factors are positive. Termwise comparison gives \(I_{m+1}(z)\le I_m(z)\) for \(m\ge1\), since the positive series term ratio is \(z/[2(k+m+1)]<1\) when \(z>0\). At \(z=0\) the higher sectors vanish. Thus \(|S_m f|\le S_1|f|\) for \(|m|\ge1\). The top marginal mode is in \(m=0\), so the two tests are precisely the second singular value in \(m=0\) and the first in \(m=1\). This reduction applies also when the fields span a line or the zero space.

For degree \(j\), the Haar eigenvalue of the central kernel is \(\lambda_j=2I_{j+1}(\beta)/\beta\). The degree-\(j\) harmonic projection has diagonal \((j+1)^2\), so its kernel has absolute value at most \((j+1)^2\) by Cauchy–Schwarz. The positive series yields
\[
 \frac{\lambda_{j+1}}{\lambda_j}\le\frac{\beta/2}{j+2},
 \qquad
 \frac{(j+2)^2\lambda_{j+1}}{(j+1)^2\lambda_j}
 \le \frac{\beta(j+2)}{2(j+1)^2}<\frac12\quad(j\ge15).
\]
The source sums degrees \(15,\ldots,25\) and charges one more last term. With \(\epsilon=e^\beta\sum_{j>14}(j+1)^2\lambda_j\), the pointwise estimate \(|(S-S_{14})(x,y)|\le\epsilon S(x,y)\) gives \(\|S-S_{14}\|\le\epsilon\|S\|=\epsilon\). The directed upper endpoint is added to the certified singular value of each truncated sector.

## Roots, weights and arithmetic

Write the denominator as \(F(z)\) with \(z= r^2+\beta^2+2r\beta s\), where \(r\) is the length of the field in that denominator and \(s\in[-1,1]\) is its projection coordinate. When \(r=0\) the denominator is constant. On the filled Bernstein ellipse of parameter 3, \(\Re s\ge-5/3\), and therefore
\[
 \Re z\ \ge\ \left(r-\frac53\beta\right)^2-\frac{16}9\beta^2
 \ \ge\ -z_*,\qquad z_*=\frac{16}9\beta^2 .
\]
Here is a proof of the required root exclusion without rounding a Bessel zero. If \(F(-\xi)=0\), \(v(u)=uF(-\xi u^2)\) solves
\[
 -(uv')'+u^{-1}v=\xi u v,\qquad v(1)=0,\qquad v(u)=u+O(u^3)\quad(u\downarrow0).
\]
Multiplying by \(\bar v\) and integrating makes \(\xi\) strictly positive and real. The positive series gives \(|F(z)|\le\cosh\sqrt{|z|}\), hence order at most \(1/2\), and the genus-zero product is \(F(z)=\prod_\nu(1+z/\xi_\nu)\) with \(F(0)=1\). For \(0\le z\le z_*\), \(q=z/4<64/25\) and the alternating tail from the fourth term gives
\[
 F(-z)\ \ge\ 1-q/2+q^2/12-q^3/144
 \ \ge\ \frac{336656}{2250000}>0 .
\]
The cubic decreases on this interval since \(q/6<1/2\). In particular, all \(\xi_\nu>z_*\), and
\[
 |F(z)|\ge\prod_\nu(1-z_*/\xi_\nu)=F(-z_*)>0
 \quad\text{for }\Re z\ge-z_*.
\]
The reciprocal has Chebyshev truncation error \(E_C\le 3^{-45}/F(-z_*)\), by summing the coefficient bounds \(2\,3^{-j}/F(-z_*)\) for \(j\ge46\). For the numerator field length \(R\), the degree-45 exponential Taylor error is \(E_T\le e^R R^{46}/46!\). On the real sphere \(F\ge1\). The product polynomial of degree at most 90 has error at most \(e^R E_C+(1+E_C)E_T\), which is the per-field outward charge in `poly_error`. A fixed \(10^{-17}\) from the registration would be insufficient for that charge at some off-domain corners. For example, the retained side-\(1.6\) cube with lower corner \((4.8,3.2,3.2)\) tests \(|d|=24\sqrt2/5>27/4\). There \(e^R R^{46}/46!>10^{-17}\), using \(e^R>700\), \((27/4)^6>90000\), \((27/4)^4>2000\), and \(46!<6\cdot10^{57}\). The source charges its larger value at that corner.

The real denominator is evaluated as a series in the squared norm, including when \(d+\beta x=0\). This makes \(F(0)=1\) the corresponding exact value and requires no division by the field length. The source intersects computed square intervals with \([0,\infty)\). The positive-series tails in `moment` and `lambda` are bounded by the last included term once all following ratios are below \(1/2\). For `moment_negative`, the allowance \(10^{-40}\) exceeds \(4^{41}/(41!42!)\) on its admitted range. The exponential routine uses its degree-12 tail on \([-1/4,1/4]\), an allowance \(10^{-17}\), and six interval squarings. The trigonometric routine uses integer quadrant reduction and the printed outward \(\pi\) endpoints. The degree-22 cosine tail and the degree-22 tail for \(\sin(x)/x\) on \([-\pi/4,\pi/4]\) are smaller than the allowance \(10^{-25}\). Interval arithmetic takes the adjacent binary64 numbers outward after each elementary operation. This requires correctly rounded binary64 with gradual underflow and without reassociation or contraction of proof operations.

## Quadrature and positive index

Under Haar, \(u=|x_{\parallel}|^2\) is uniform on \([0,1]\) and the two plane angles are conditionally independent uniform angles. For \(k\) in the field plane and \(m\) in the perpendicular plane, the radial harmonic factors are
\[
 u^{k/2}(1-u)^{m/2} P_s^{(m,k)}(2u-1),\qquad j=k+m+2s .
\]
The angular multipliers are cosine or sine for \(k>0\), one for \(k=0\), and \(e^{im\psi}\) for the perpendicular angle. The shifted Jacobi inverse squared norms are \(2s+k+1\) for \(m=0\) and \((2s+k+2)(s+k+1)/(s+1)\) for \(m=1\). The code multiplies by the angular inverse squared norm 2 for \(k>0\). This accounts for each retained harmonic in the two sectors. Real and imaginary combinations in \(m=\pm1\) give copies of the same operator test.

For \(n=60\), the Fejér nodes \(u_k=(1+\cos\theta_k)/2\), \(\theta_k=(2k+1)\pi/(2n)\), integrate all radial polynomials of degree at most 59 with the weights in `tables`. In the Chebyshev basis, \(\int_0^1 T_\ell(2u-1)du\) is \(0\) for odd \(\ell\) and \(1/(1-\ell^2)\) for even \(\ell\). The discrete cosine orthogonality at \(\theta_k\) gives these moments for \(0\le\ell<n\). The extra \(\cos(n\theta_k)\) term in the coded sum is exactly zero. Weight positivity is checked interval-wise. The 120 angle nodes integrate all angular frequencies through 119. In any Gram entry the approximating polynomial times the product of degree-at-most-14 basis functions has total degree at most 118. Once the two angles are integrated, the surviving terms are polynomials in \(u\) and \(1-u\) of degree at most 59, because a term with odd power in a plane has zero angular constant. This is the exactness required by the proof.

Write \(G_i\) for the true Gram and \(G_i^\square\) for positive quadrature of the true weight. For a normalized coefficient vector \(z\), both integral and quadrature of the unweighted basis norm squared equal \(\|z\|^2\). Replacing the true weight by the polynomial incurs at most \(e_i\|z\|^2\) in each, and the two polynomial forms agree. Therefore
\[
             G_i\preceq \widetilde G_i=G_i^\square+2e_iI .
\]
The Gram entries and the radius are themselves enclosed before the factorization tests. The weight lower bound \(w_{\min}=\exp(-|b|)/F((|d|+\beta)^2)\) ensures \(\widetilde G_1\succeq w_{\min}I\). The code takes its lower endpoint. Its residual row sum \(\delta\) verifies \(\|\widetilde G_1-CC^\top\|\le\delta\), so \(CC^\top\succeq(w_{\min}-\delta)I\) and
\[
       G_1\preceq(1+\eta)CC^\top,\qquad \eta\ge\delta/(w_{\min}-\delta).
\]
The eigenvalues determining squared truncated singular values are those of \(G_2^{1/2} L G_1 L G_2^{1/2}\), where \(L\) is diagonal with the \(\lambda_j\) in basis order. Apply the first Loewner bound, interchange \(A^\top A\) with \(AA^\top\), and apply \(G_2\preceq\widetilde G_2\). This gives an ordered bound by the eigenvalues of \((1+\eta)B\) with \(B=C^\top L\widetilde G_2LC\).

The verified test is \(T I-B+vv^\top=FF^\top+\gamma I+E\) with \(\|E\|\le\gamma\). It gives \(\lambda_2(B)\le T\) in sector 0 by restricting to \(v^\perp\), and \(\lambda_1(B)\le T\) in sector 1 where \(v=0\). Consequently \(\sqrt{(1+\eta)T}+\epsilon\), rounded outwards, is valid even when the target singular value is repeated. The numerical Cholesky, power iteration and trial thresholds propose dyadic candidates. The residual inequalities justify their use. The unit Gram, top singular diagnostic and lowered-threshold pilot controls provide additional checks.

## Cover and equality

The stage 1 rectangular loops match the 1,708 candidates of PAIR1g `4, folding only via common Haar rotations. In the half-lattice units, the integer norms cutoffs obey \(961\cdot426<409600<961\cdot427\) and \(961\cdot249<240100<961\cdot250\). A skipped point therefore qualifies for the PAIR1g/R136 analytic field screens. Both analytical bounds are below \(.492<a\). PAIR1g gives \(\log\rho(p)+|p|^2/8\) convex for \(p=(b,d)\). On a body-centered cubic tetrahedron of side parameter \(h=31/50\), its maximum interpolation variance is \(5h^2/16\). The stage 1 factor is \(e^{4805/320000}\). A one-ulp difference between the binary64 threshold and the exact \(1231/2500\) fits within the strict half-bound margin. Even using \(0.492400000000001\) in its place gives
\[
       \frac{0.492400000000001}{1-4805/320000}<\tfrac12 .
\]

For stage 2, first rotate and exchange to \(b=(r,0)\), \(d=(u,v)\), \(r\ge0,v\ge0,\,u^2+v^2\le r^2\). The two root cubes cover \(r<6.4,\sqrt{u^2+v^2}<4.9\). In exact integer units \(6.4/2^{14}\), the source drops a cube only when its smallest possible \(u^2+v^2\) exceeds \(\min(r_{\max},12544)^2\), or when its largest possible \(r^2+u^2+v^2\) is at most \(32^2\). The first test excludes at least one of the cone and field-length constraints. The second places the whole cube in the closed origin ball \(t\le1/80\). For every other cube, the product corner weights reproduce the point \(p\). Each coordinate has endpoint variance \(\theta(1-\theta)h^2\le h^2/4\), so
\[
 \rho(p)\le\max_{\text{corners}} U\,e^{3h^2/32}.
\]
The program compares an upper interval endpoint of this value to the lower interval endpoint of \(a\). Cubes need neither lie wholly in the residual domain nor respect the chosen ordering at each corner. The tested pointwise bound is valid at these off-domain corners. Equality surfaces of field screens and of the dropped origin ball are covered by the respective analytic arguments. The archived run records 1,460 accepted, 775 dropped, none left, and 2,832 distinct tested corners.

The PAIR1g2 result and its independent curvature review apply to the whole fourfold degree-one cluster, including repeated values. Its hypotheses are \(|b|^2+|d|^2=1\) for the direction and scalar \(0\le t\le1/80\) for the length, so the equal-field direction \((b,d)=(e,e)/\sqrt2\) is included. The reviewed Schur complement has \(F_2\preceq-.002I\), is even, and its remainder is bounded by \(10t^4\). Hence
\[
 F(t)\preceq-(.002-10/6400)t^2 I=-.0004375t^2I .
\]
The complementary block has one positive direction and its negative restriction costs at least \(.30\) in squared norm. Keeping only that negative restriction and using the reviewed norm conversion factor \(1.1\) gives \(\rho(t)\le a-.0003t^2\). At \(t=0\) the degree-one eigenvalue of the isotropic operator is precisely \(a\). This handles the sharp boundary of the bisection and allows equal fields at every radius without a special singular-value separation assumption.

## Archive and implementation follow-up

- The positive result uses the directed comparisons at full binary64 precision in the registered execution. Printed `U`, `largest_cube_bound` and `a_lower` summaries use round-to-nearest decimal formatting. For a replay, store exact dyadic endpoints with the basis and arithmetic conventions, per-sector \(C,\eta,T,v,F,\gamma\) and residual bounds, plus the accepted and dropped cube list. The published decimals alone omit these witnesses. A second implementation using its own integration rule can certify the same true operator without duplicating the primary rounded values.
- Add explicit finite-value guards to interval constructors or the completion path. `f64::max` can skip NaNs during a row-maximum reduction. The reviewed bounded field inputs keep the interval tables finite, and a nonfinite factor on a Cholesky row with finite initial diagonal would prevent a positive final pivot. An explicit guard makes this condition local to the verifier when used with future data or altered bounds. Also guard against a zero divisor in the positive-integer table and compare against an exact rational or a conservatively chosen dyadic threshold if the registered threshold itself matters.
- Use the dynamic `poly_error` statement for off-domain corners. The reported \(10^{-17}\) quantity in the registration is distinct from the \(10^{-17}\) small-argument exponential remainder allowance in `I::exp`.
- This gives a two-spin estimate at a fixed coupling. Removal of spatial pins, an absolute exposure lower bound, and a lattice or continuum mass-gap inference require additional arguments.
