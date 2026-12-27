# YM-PAIR1g. Quadratic interpolation for the actual two-spin correlation

## Result

For the normalized pair on \(S^3\times S^3\) with arbitrary linear fields \(b,d\) and fixed \(\beta>0\), let \(\rho\) be maximal correlation. Then
\[
                 \log\rho(b,d)+\frac{|b|^2+|d|^2}{8}
                    \quad\text{is convex in the eight field coordinates}.  \tag{1}
\]
At \(\beta_*=11949/5000\) it suffices to certify \(\rho\le0.4924\) at a set of **at most 1,708 rational field pairs** given in §4 to conclude \(\rho<1/2\) globally. There is a strictly positive error margin after interpolation. Section 5 gives adaptive alternatives and the charge to a directed single-field test.

## Labels

**Conjectured** pending independent paper review. The analytic reduction does not supply the missing numerical certificates. No new acquisition, grid evaluation or validation run. No claim of priority.

## Evidence and sources

I used the exact normalized kernel and the field range argument of the PAIR1e strict-half design, the rational disk proposal, and R133/R136. The two-spin estimate in R133 also appears as Lemma 23 of Leake and Li, [Beyond the Bochner Method](https://arxiv.org/pdf/2611.05228). For earlier single-spin ingredients see the PAIR1 provenance correction at 6b14e8c93. The proof below applies standard Hilbert exterior powers and the three-lines theorem. There is no assumption of monotonicity of the second singular value under tilting.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 56c9bf4d2:"$N/YM-PAIR1e-strict-half-certificate-design.md" | head -130
git show f9a562517:"$N/YM-PAIR1e-directed-disk-certificate.md" | head -22
git show d7ffb3e73:"$N/YM-R136-ball-transport.md" | head -115
~~~

### 1. Fixed spaces and two copies

Write \(p=(b,d)\), \(|p|^2=|b|^2+|d|^2\) and \(\Phi(v)=\log\int_{S^3} e^{v\cdot x}dx\), with probability Haar. The law is proportional to \(\exp(\beta x\cdot y+b\cdot x+d\cdot y)\). Dividing the joint density by the square root of the product of the two marginal densities cancels the full partition constant. On the two unweighted complex Haar spaces this gives
\[
 \begin{split}
 S_p&=M_{\exp L_p} K M_{\exp R_p},\qquad K(x,y)=e^{\beta x\cdot y},\\
 L_p(x)&=\tfrac12(b\cdot x-\Phi(d+\beta x)),\\
 R_p(y)&=\tfrac12(d\cdot y-\Phi(b+\beta y)).
 \end{split}                                                       \tag{2}
\]
Here M means multiplication. This is conditional expectation conjugated by the square roots of the two actual marginal densities. It has norm one, with a top singular pair from constants, and second singular value \(\rho(p)\) by removing those constant directions. The extension to complex functions has the same singular values as the real operator. The kernel is compact and has rank at least two since the central exponential has a nontrivial cross ratio and the multipliers are positive. Thus \(\rho(p)>0\).

Take the restriction of \(S_p\otimes S_p\) to antisymmetric two-copy functions. Its norm is the product of the first two singular values, by applying the singular decomposition to the normalized antisymmetric products of distinct basis vectors. Hence
\[
                    \|\wedge^2 S_p\|=\rho(p).
\]
In particular changes of the top singular vectors with p are already accounted for. Let \(L_p^{[2]}(x,x')=L_p(x)+L_p(x')\), and similarly on the right. The exterior operator is exactly (2) with \(L^{[2]},R^{[2]}\) and \(\wedge^2 K\). These multipliers preserve antisymmetry. The central exterior kernel can change sign.

### 2. Interpolation with the exact marginal denominators

For a linear tilt on \(S^3\), \(0\preceq\nabla^2\Phi(v)\preceq I/4\) by the covariance bound in PAIR1 (3), including the zero field. For \(p_t=(1-t)p_0+tp_1\), \(0\le t\le1\), the logarithm of each left multiplier in (2) lies above its affine interpolation and exceeds it by at most \(t(1-t)|d_1-d_0|^2/16\). Indeed the Hessian loss for \(\Phi\) is at most \(1/4\) times the interpolation variance divided by two, and (2) has another factor \(1/2\). Summing over the two copies gives
\[
 0\le L^{[2]}_{p_t}-[(1-t)L^{[2]}_{p_0}+tL^{[2]}_{p_1}]
               \le t(1-t)|d_1-d_0|^2/8.                         \tag{3}
\]
On the right the same formula holds with b in place of d.

Interpolate the two-copy log weights affinely in complex z on the strip \(0\le\operatorname{Re} z\le1\), exponentiate, and put these multipliers on the two sides of \(\wedge^2 K\). This bounded analytic family has norm \(\rho(p_j)\) on the line \(\operatorname{Re}z=j\) for \(j=0,1\), because the imaginary factors are unitary multipliers on the antisymmetric spaces. Applying three lines to matrix elements between fixed unit vectors and taking the supremum bounds the norm at real t by \(\rho(p_0)^{1-t}\rho(p_1)^t\). Multiplying back the two real corrections in (3) gives
\[
 \rho(p_t)\le \rho(p_0)^{1-t}\rho(p_1)^t
                  \exp\!\left[t(1-t)|p_1-p_0|^2/8\right].       \tag{4}
\]
This is precisely (1), since the left correction charges d and the right correction charges b. This argument uses no pointwise comparison of signed determinants.

For any convex combination \(p=\sum_j w_j p_j\), (4) gives
\[
         \log\rho(p)\le\sum_j w_j\log\rho(p_j)
                        +\tfrac18\sum_j w_j|p_j-p|^2 .           \tag{5}
\]
One can independently rotate both fields of each pair by a common element of \(SO(4)\) or exchange their roles before forming the combination. These operations act by simultaneous Haar isometries or adjunction. The variance in (5) must use the representatives whose weighted sum equals p.

### 3. Reduction to a bounded three-dimensional domain

Use R136 (2) with \(a(k)=(\log Z)'(k)/k,\ Z(k)=\exp\Phi(k e_1)\), and \(a(0)=1/4\). A chord in the conditional field \(d+\beta x\) has length parameter at least \((|d|-\beta)_+\) in radial norm, throughout the straight segment. Thus the conditional prediction contracts chordal Lipschitz seminorm by at most \(\beta a((|d|-\beta)_+)\), using that a decreases. Apply the reverse bound with b and use the compact smoothing singular-function argument of R133 on the two-way prediction. This yields
\[
 \rho(p)^2\le\beta^2 a((|b|-\beta)_+)a((|d|-\beta)_+),
       \qquad a(k)\le(1+\sqrt{9+k^2})^{-1}.                      \tag{6}
\]
The last inequality is PAIR1 (4). At \(\beta_*\), if one length is at least \(6.4\), the bound on \(\rho\) is at most \(\beta_*/\sqrt{24}<.4924\). If both lengths are at least \(4.9\), it is at most \(\beta_*/(1+\sqrt{9+2.5^2})<.4924\). Both tests are valid at vertices even when used to cover a smaller target.

Rotate, and swap if needed, to write \(b=r e_1,\ d=u e_1+v e_2\), \(s=\sqrt{u^2+v^2}\), \(0\le s\le r\), \(v\ge0\). The field plane has an orthogonal complement so these placements can be realized by proper rotations. Within these coordinates squared distance in (5) is precisely the ordinary squared distance in \((r,u,v)\). The residual domain has \(r<6.4,\ s<4.9\).

### 4. Rational body-centered cubic cover

Use the lattice of axis-aligned cubes of side h with their centers added. Fill each cube by the six pyramids from its center to the faces. Across a face, the two adjoining pyramids split into four tetrahedra, one per edge of the face, each with that edge and the two cube centers as vertices. Indeed each triangle from the face center to an edge gives half of such a tetrahedron on either side. Up to scaling and rigid motion a tetrahedron has vertices
\[
     (0,0,0),\quad(1,0,0),\quad(1/2,1/2,1/2),\quad(1/2,1/2,-1/2).
\]
Its circumcenter is \((1/2,1/4,0)\) and squared circumradius \(5/16\). Its diameter is one. At every point p of a scaled tetrahedron, the barycentric interpolation variance is the squared circumradius minus the squared distance to the circumcenter. Hence by (5),
\[
       \rho(p)\le \max_j U_j\,\exp(5h^2/128)                    \tag{7}
\]
if \(U_j\) bounds the actual \(\rho\) at its vertices. All neighboring tetrahedra touching the target domain are allowed to extend outside the domain. Only after identifying the vertices may one use symmetry to look up their bounds.

Choose \(h=31/50=.62\). The exponent in (7) is \(4805/320000=.015015625\). A uniform \(U_j\le.4924\) suffices since \(2(.4924)=.9848<1-4805/320000\) and \(e^w\le(1-w)^{-1}\) for \(0\le w<1\).

Any needed vertex has distance at most h to the target. After folding negative r by flipping u with it, and folding v to be nonnegative, its coordinates satisfy \(s\le r+\sqrt2 h\) by Cauchy–Schwarz. Discard vertices handled by (6). The remainder have \(r<6.4,\ s<6.4\), and either \(r<4.9\) or \(s<4.9\). The following rectangular index lists suffice, in units of h. Impose the length screens after generating them.

* At integer vertices \(r/h=i=0,\ldots,10\), use \(|u|/h\le i+1,\ 0\le v/h\le i+1\), both integral. For \(i\ge8\), reduce both upper bounds to 7.
* At half-integer vertices \(r/h=i+1/2,\ i=0,\ldots,9\), take both \(|u|/h\) and \(v/h\) from \(1/2,3/2,\ldots,i+3/2\), with either sign for u. For \(i\ge8\), reduce both upper bounds to \(7+1/2\).

These upper indices follow by rounding \(r/h+\sqrt2\) within the corresponding lattice and using \(4.9/h=245/31\) for the reduced lists. In particular \(7.5h<4.9<8h\). Their combined size before duplicate and radial removal is at most
\[
 \sum_{i=0}^7 (2i+3)(i+2)+3(15)(8)
       +\sum_{i=0}^7 2(i+2)^2+2(2)(8)^2
          =524+360+568+256=1708.                                \tag{8}
\]
The two sums use \(\sum_{i=0}^7 i=28\) and \(\sum_{i=0}^7 i^2=140\).

### 5. Directed budget and adaptation

The pointwise requirement on a retained vertex is an upper bound on the **true** second singular value. In the exact-denominator approach of f9a562517, a norm error \(\epsilon\) for the central numerator approximation transfers to additive singular error \(\epsilon\) if the pointwise relative kernel error is at most \(\epsilon\). Indeed absolute values in the error operator are dominated by \(\epsilon S_p\) of norm \(\epsilon\). Thus for \(\epsilon\le10^{-4}\) a certified cap bound .4923 including all other errors suffices. If quadrature Grams are each within a multiplicative Loewner factor \(\kappa\) in both directions, multiply the quadrature singular bound by \(\kappa\) before adding \(\epsilon\), by factoring the true Gram square roots through the quadrature roots on their ranges. A computed floating value alone is insufficient.

With nonuniform upper bounds \(U_j>0\), a rational sufficient condition on each tetrahedron is negativity of
\[
       \sum_j w_j(2U_j-1)+
         \tfrac18\left[\sum_j w_j |p_j|^2-\left|\sum_j w_j p_j\right|^2\right]
                                                                  \tag{9}
\]
throughout its weight simplex, by \(\log x\le x-1\). This concave quadratic can be maximized by solving for stationary points in each relative face interior, including all vertices. On an affinely independent face the tangential quadratic is strictly concave. This permits coarser tetrahedra where the certified margins are larger. Conversely failure of a proposed uniform vertex threshold only spoils this shortcut. It does not falsify the strict-half inequality.

## Not done / not checked

**GAP:** No complete directed vertex list is supplied here. The exploratory 606-case diagnostic does not certify the pointwise inputs. There is no global pair result yet, and even the uniform pair bound would leave the physical Wilson exposure question open.

## Resume here

Independently check the two-copy factors in (3), the rational cover and the error accounting. Pre-register any directed vertex campaign separately before acquisition. Retain the actual field coordinates and normalized marginal spaces.
