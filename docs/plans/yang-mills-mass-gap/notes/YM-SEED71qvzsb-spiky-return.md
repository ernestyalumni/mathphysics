# YM-SEED71qvzsb. A Gaussian rate and a slow visible interaction for Wilson trials

## Result

Consider the four-draw correction of SEED71qvzs (11)–(12). For a product of
Gaussian endpoint pairs with arbitrary correlations in \([0,1)\), the
interaction gap is at least \(1/50\), independently of the dimension and
correlations.

For the SU(2) Wilson transfer on the periodic spatial cube of side \(2m\),
\(m\ge\beta\to\infty\), there are smooth strictly positive invariant trials
with \(L^m=1+o(1)\) for which an excited **observation** direction survives
exponentially many corrections. More precisely put \(N=(2m)^3,\ n_e=3N\).
There are absolute \(c,C>0\) and a centered invariant unit vector u in the
range of the one-endpoint predictor W such that
\[
 \langle u,B_j u\rangle\ge 1-C(j+1)e^{-c\beta n_e},\qquad
 \langle u,F u\rangle\le 2/3 .                                      \tag{1}
\]
The trial and u also work in the sector even under a specified spatial half
translation. The first inequality survives any nonnegative reweighting of
the common phase Z for which the interaction form remains bounded by the
identity on invariant symmetric pairs. In particular, controlling just the
pointwise upper ratio and restricting to smoothed observations does not give
a polynomial convergence guarantee for SEED71qvzs (12).

## Labels

**Conjectured** pending independent review. **Source-claims** for the
transfer and midpoint identities in SEED71qvzp and SEED71qvzs. The Wilson
construction uses a deliberately chosen trial. The Perron trial and the
short-cylinder trial with constant input remain separate questions.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show ba7e267f2:"$N/YM-SEED71qvzs-midpoint-return.md"
git show ba7e267f2:"$N/YM-SEED71qvzp-pair-heat.md"
git show ba7e267f2:"$N/YM-SEED71qvzl-short-cylinder.md"
~~~

### 1. The correction

Let X and Y be conditionally independent with identical law given Z, with
pair law \(\rho\). In the symmetric pair space let \(\Pi_{\rm add}\) project
onto sums \(e(X)+e(Y)\). Write
\[
 Jf=E[f(Z)\mid X,Y],\quad We=E[e(X)\mid Z],\quad
 B=J^*J,\quad R=WW^*,\quad F=J^*\Pi_{\rm add}J=2R(1+R)^{-1}.
\]
Indeed the map \(\Psi e=(e(X)+e(Y))/\sqrt2\) satisfies
\(\Psi^*\Psi=1+W^*W,\ \Psi^*J=\sqrt2 W^*\). The conditional interaction
form at a nonnegative measurable weight \(\omega\) is
\[
 \langle g,D_\omega g\rangle
  =\tfrac14 E\,\omega(Z)
    |g(X,Y)-g(X',Y)-g(X,Y')+g(X',Y')|^2,                            \tag{2}
\]
using four conditionally iid draws. For \(D=D_1\) it is the mean squared
residual after separate centering in both arguments at fixed Z. In
particular \(0\preceq D\preceq I\). Write
\(B_j=J^*(1-D)^j J\) and \(B_{j,\omega}=J^*(1-D_\omega)^jJ\) for the
weighted version when \(0\preceq D_\omega\preceq I\). In an invariant
sector use the form restriction throughout. If \(\omega\) lacks
invariance, take powers **after** compressing \(D_\omega\) to the sector. Both
corrections preserve the constant, and \(B_{j,\omega}\succeq F\) because
the interaction vanishes on additive functions.

### 2. A uniform Gaussian rate

In standardized coordinates let
\[
 X_i=\sqrt{r_i}Z_i+\sqrt{1-r_i}\,U_i,\qquad
 Y_i=\sqrt{r_i}Z_i+\sqrt{1-r_i}\,V_i,\qquad 0\le r_i<1,
\]
where \(Z,U,V\) are independent standard Gaussians. This allows
different endpoint variances across coordinates by common rescaling of
each pair. Take g symmetric with \(E[g\mid X]=0\), equivalently orthogonal
to the additive space. Then
\[
 \langle g,Dg\rangle
 =\|g\|^2-2\|E[g\mid Z,X]\|^2+\|E[g\mid Z]\|^2.                     \tag{3}
\]
In (3) the last term restores the constant at each fixed Z after both
one-coordinate projections have been subtracted. Use the normalized
Hermite basis in X and the independent innovations
\(U'_i=(Y_i-r_iX_i)/\sqrt{1-r_i^2}\). The terms without innovations
vanish. Given X, the correlation of \(U'_i\) with
\((Z_i-\sqrt{r_i}X_i)/\sqrt{1-r_i}\) is \(\sqrt{r_i/(1+r_i)}\).
Thus the conditional projection in (3) has squared norm multipliers
\(\prod_i(r_i/(1+r_i))^{k_i}\) for innovation multi-index k. This follows
by conditioning the Hermite generating functions, with orthogonal outputs.

Let H be the space with exactly one innovation in a coordinate with
\(r_i>1/\sqrt2\). The first two terms in (3) pay at least
\((3-2\sqrt2)\|(1-P_H)g\|^2\). Indeed two or more innovations have
multiplier at most \(1/4\), one low-correlation innovation at most
\(1/(1+\sqrt2)\), and all remaining multipliers are at most \(1/2\).

Let S swap the endpoints. At fixed total coordinate degrees \(\alpha\),
the matrix of \(P_H S P_H\) on the eligible single innovations
\(i\) with \(\alpha_i\ge1\) is, with \(r^\alpha=\prod_i r_i^{\alpha_i}\),
\[
 r^\alpha\big(vv^*-\operatorname{diag}(r_i^{-2})\big),\qquad
 v_i=\sqrt{\alpha_i}\sqrt{r_i^{-2}-1}.
\]
In fact the swapped coordinates are
\((r_iX_i+\sqrt{1-r_i^2}U'_i,\sqrt{1-r_i^2}X_i-r_iU'_i)\).
For a matching innovation index the coefficient in that coordinate is
\((\alpha_i-1)(1-r_i^2)r_i^{\alpha_i-2}-r_i^{\alpha_i}\).
Moving the innovation between two indices contributes one factor
\(\sqrt{\alpha_i}\sqrt{1-r_i^2}r_i^{\alpha_i-1}\) at each changed
index. Unchanged coordinates give their ordinary \(r_i^{\alpha_i}\).
Only eligible indices enter the inverse powers.

Write \(x=\|v\|^2\). Since \(\log(1+t)\ge t\log2\) on \([0,1]\),
\(r^\alpha\le2^{-x/2}\). Therefore the top eigenvalue is at most
\(\max_{x\ge1}(x-1)2^{-x/2}=2/(e\sqrt2\log2)<.76\), also when
\(x<1\) and the matrix is nonpositive. The symmetry projection
\((I+S)/2\) compressed to H has norm at most .88. Taking the squared
norm of the product of the two projections gives
\(\|P_Hg\|^2\le .88\|g\|^2\) for symmetric g. Hence
\[
 D\succeq\tfrac1{50}(1-\Pi_{\rm add}),\qquad
 0\preceq B_j-F\preceq(49/50)^j(B-F).                              \tag{4}
\]

### 3. A restriction on phase reweighting

For the rest of the note set \(n_e=3N,\ p=4n_e,\ \sigma^2=1/(4\beta)\)
and use the actual Wilson observation
\(Z=(X+Y)/2+\sigma G\) in \(\mathbb R^p\). Each raw link is a unit
quaternion. The endpoint density against product Haar is smooth and
positive, and the conditional one-endpoint density at every fixed Z is
smooth and positive. The group \(\mathcal G\) consists of site gauges,
optionally extended by a half translation. The sector uses simultaneous
action on both endpoints and the induced orthogonal action on Z.

Suppose \(D_\omega\preceq I\) on invariant symmetric pairs. We can group
average \(\omega\) without changing this restricted form. For that averaged
weight one necessarily has
\[
 \int\omega(z)\phi_{\sigma^2}(z-c)\,dz\le1
 \qquad\left(c\in\mathcal C=\prod_{e=1}^{n_e}\overline B^4\right),     \tag{5}
\]
where \(\phi_b\) is the centered Gaussian density of covariance \(bI\).

To prove (5), first truncate the weight by a constant and an invariant
compact ball. Test (2) on the indicator g of a shrinking tube about the
simultaneous orbit of a pair \((x,y)\) and its swap. At fixed z in that
ball the conditional product law gives interaction energy at least
\((1-2\epsilon)\,E[g^2\mid Z=z]\), where \(\epsilon\) bounds the
conditional mass of the tube's projection on either individual endpoint.
Indeed each squared one-endpoint conditional mean is bounded by
\(\epsilon E[g^2\mid Z=z]\) by Cauchy. This \(\epsilon\) tends uniformly
to zero. Each individual orbit has Haar measure zero since its dimension
is at most \(3N<3n_e\), and the conditional densities are uniformly
bounded on the fixed compact ball at this regulator. Divide by the
positive \(\rho\)-mass of the tube. The conditional expectation of the
truncated weight given the pair is continuous by Gaussian convolution,
constant on the orbit and its swap. Passing to the shrinking limit and
then removing the truncation proves (5) at \((x+y)/2\). Every point of
\(\mathcal C\) is such a midpoint, link by link.

For any \(c,c+u\in\mathcal C\), (5) and a Gaussian shift give
\[
 \int\omega(z)\mathbf1_{\{u\cdot(z-c)\ge |u|^2\}}
                      \phi_{\sigma^2}(z-c)\,dz
                   \le e^{-|u|^2/(2\sigma^2)} .                    \tag{6}
\]
No conditional independence of the links under the weight is required.

### 4. Trial with a rare frustrated input

Use the raw spatial slice of side \(2m\) and the magnetic price
\(P(x)=\sum_f(1-\operatorname{Re}x_f)\), with \(n_e\) spatial squares.
Write \(a(x)=e^{-\beta P(x)/2}\),
\(K(x,y)=e^{-\beta|x-y|^2/2}\). On invariant functions T has kernel
\(a(x)K(x,y)a(y)\) against probability Haar. All pair distributions below
use this aligned kernel. Write \(\lambda=\|T\|\), and let \(\varphi>0\)
be its invariant unit Perron vector. We use
\(\beta^{-12N}\le\lambda\le1\) for large \(\beta\), as in SEED71qvzl
(5). The lower bound follows by restricting the two slices and joining
time links to radius \(\beta^{-1/2}\) balls. Their \(7N\) Haar factors
are at least \((c_0\beta^{-3/2})^{7N}\) and the action costs \(O(N)\).

At a site u take
\[
 (x_*)_\mu(u)=(-1)^{\sum_{\nu<\mu}u_\nu}.
\]
This assignment is periodic and every spatial plaquette equals \(-1\).
Translating it multiplies the links by constant signs per direction,
removable by a periodic center gauge on the even cube. Choose a smooth
invariant probability density \(\zeta\) on the slice supported within
Euclidean distance \(1/(100\beta\sqrt{n_e})\) of this orbit, for instance
by averaging a normalized smooth bump. Put
\[
 f=\zeta/a,\qquad d=\langle f,Tf\rangle,\qquad
 b=\langle f,T\varphi\rangle,\qquad
 \varepsilon=e^{-\beta n_e/32},\qquad \Lambda=(1+\varepsilon)\lambda .
\]
Define
\[
 f+h=(I-T/\Lambda)^{-1}f,\qquad \theta=b/(3d),\qquad
 v=\varphi+\theta(f+h).                                             \tag{7}
\]
The series converges in second norm with nonnegative terms, \(h\ge0\) is
smooth by the smoothing integral operator, and \(v\) is smooth, strictly
positive and invariant. Since \(T(f+h)=\Lambda h\), \(Tv\le\Lambda v\).
Using \(\ell=\lambda\) in qvzp gives
\(1\le L^m\le e^{m\varepsilon}=1+o(1)\).

Here and below \(c,C>0\) are absolute constants that may change at each
occurrence. We record the size estimates to control the very small masses.
For \(x\) in the tube, changing x to its orbit representative changes
\(\log K(x,y)\) by at most \(1/100\) for every y, since the difference
is a dot product with \(\beta y\) of norm \(\beta\sqrt{n_e}\).
For d insert one
independent Haar site gauge on the second input. Given the two orbit
representatives, site gauges within radius \(\beta^{-1/2}\) of a gauge
aligning them have probability at least \((c\beta^{-3/2})^N\).
Their aligned squared distance is \(O(n_e/\beta)\). Thus
\[
                       d\ge e^{-C n_e\log\beta}.                    \tag{8}
\]
No inverse of the volume of the original bump appears.

For an orbit representative x put \(D_x=|x-y|^2\). Each plaquette chord
from \(-1\) is at most the sum of its four link chords. Each spatial link
is in four squares, so
\[
           P(y)\ge2n_e-8D_x,\qquad D_x+P(y)\ge n_e/4 .
\]
It follows that
\[
      \|Tf\|_2^2\le e^{-\beta n_e/4+O(1)},\qquad
      b\le\|Tf\|_2,\qquad
      \kappa:=\langle f,Th\rangle/d
       \le \frac{\|Tf\|_2^2}{\varepsilon\lambda d}
       \le e^{-c\beta n_e}.                                        \tag{9}
\]
The resolvent estimate sums
\(\langle f,T^{j+1}f\rangle\le\lambda^{j-1}\|Tf\|_2^2,\ j\ge1\).

An important lower estimate is
\[
                  b\ge\sqrt\lambda\,e^{-11\beta n_e/12-Cn_e}.        \tag{10}
\]
Indeed \(\int a\varphi\ge\sqrt\lambda\) by \(K\le1\). In the integral
for b average a site gauge on y. At fixed x,y, change this gauge law on
a perfect matching of \(N/2=n_e/6\) links in one axis. On each matched
pair take Haar gauges conditioned on the transformed link having dot
product at least \(1/2\) with its target x link. The probability is an
absolute positive constant and both individual site marginals remain Haar.
Use independent matched pairs. All unmatched links join distinct pairs
for \(2m\ge4\), so their mean dot products are zero. Restricting to the
matching events and applying Jensen to the exponential proves (10).

### 5. Disintegration and separation

Under \(\rho\propto v(x)a(x)K(x,y)a(y)v(y)\), independently label each
endpoint given the raw pair, with label 1 of probability
\(q(x)=\theta f(x)/v(x)\) at x. The label-0 part is
\(\varphi+\theta h\). Denote the ordered label masses by \(r_{ij}\) and set
\(r=r_{11}\). For \(\mathcal Z=\langle v,Tv\rangle\) we have exactly
\[
    r=\theta^2d/\mathcal Z,\qquad
    r_{10}/r=3+\kappa,\qquad
    0<r\le b^2/(9d\lambda)\le e^{-c\beta n_e}.                      \tag{11}
\]
Here \(\mathcal Z\ge\lambda\) by positivity. For x in the tube,
\[
   \Pr(\text{second label }1\mid X=x)
      \le \theta\,\frac{K\zeta(x)}{K(a\varphi)(x)}<.4 .             \tag{12}
\]
In this ratio K acts by Haar integration. Each factor is constant on the
central orbit and differs therefrom on the tube by factors between
\(e^{-1/100}\) and \(e^{1/100}\). Its \(\zeta\)-average is d or b,
respectively. The bound in (12) is therefore at most \(e^{4/100}/3\).

Fix a sufficiently small absolute \(\delta>0\), say \(1/1000\).
Conditional on \(11\), except with probability \(e^{-c\beta n_e}\),
\[
                 |X-Y|^2\le\delta^2 n_e/10^5 .
\]
This follows by bounding K on the complement and dividing by (8).
Conditional on \(10\), except with probability \(e^{-c\beta n_e}\),
\[
                 |X-Y|^2\ge\delta n_e .
\]
Indeed the h portion has relative mass at most \(\kappa/3\).
In the remaining portion the close-pair constraint gives
\(P(y)\ge2n_e-8\delta n_e-O(1/\beta)\) by the tube radius. Bound K by
one and use \(\int\varphi\le1\), then divide by (10). The gain in the
exponent is at least \((1/12-4\delta)\beta n_e-O(n_e\log\beta)\).
These estimates hold uniformly once \(\beta\) is sufficiently large,
without an upper bound on m.

Let E be the observation event that at most \(\delta n_e/16\) links
satisfy \(|z_e|\le1-\delta/32\). We claim
\[
   E[\omega\mathbf1_{E^c}\mid11]+E[\omega\mathbf1_E\mid10]
                          \le C e^{-c\beta n_e}.                   \tag{13}
\]
The exceptional pairs above still pay at most their probabilities by (5).
At a fixed ordinary pair put \(c_e=(x_e+y_e)/2\), so
\(\sum_e(1-|c_e|^2)=|x-y|^2/4\).
On the close-pair set fewer than \(\delta n_e/100\) links have
\(|c_e|<1-\delta/128\). Failure of E therefore requires inward deviations
of size at least \(\delta/64\) on at least \(\delta n_e/32\) links,
measured along the respective radial directions. On the far-pair set
at least \(\delta n_e/8\) links have \(|c_e|\le1-\delta/16\), since
the rest contribute at most \(\delta/8\) per link. E requires outward
deviations of Euclidean norm at least \(\delta/32\) on at least
\(\delta n_e/16\) of those links. Pick a fixed finite net of unit
directions in four dimensions giving dot product at least half the norm.
For either event choose u supported on the deviating links, of length
\(\delta/128\) per link in the corresponding inward or net directions.
Then \(c+u\in\mathcal C\) and (6) applies. Summing over the at most
\(C^{n_e}\) choices proves (13). This is a weighted Gaussian shift
estimate, with no claim of independence under \(\omega\).

### 6. A visible slow direction

Let \(p_1(z)=\Pr(\text{first label }1\mid Z=z)\). The labels are
conditionally iid at Z because the endpoints are. In particular
\(p_1=Wq,\ E p_1^2=r,\ E p_1=(4+\kappa)r\). Splitting on E gives
\[
 E[\omega p_1^2(1-p_1)]
 \le r E[\omega\mathbf1_{E^c}\mid11]
       +r_{10}E[\omega\mathbf1_E\mid10]
 \le C r e^{-c\beta n_e}.                                          \tag{14}
\]
This holds also for \(\omega=1\). Define
\[
        u_0=p_1/\sqrt r,\qquad g(x,y)=q(x)q(y)/\sqrt r,\qquad
        H=\mathbf1_{\{11\}}/\sqrt r .
\]
The unit vectors \(u_0,H\) on the joint law satisfy
\(\|u_0-H\|^2=2E[p_1^2(1-p_1)]/r\). Independent labeling gives
\[
  E[H\mid X,Y,Z]=g(X,Y).
\]
Thus by two successive orthogonal projections,
\[
  1-\|Ju_0\|^2+\|Ju_0-g\|^2
       =E|u_0-g|^2\le E|u_0-H|^2\le C e^{-c\beta n_e}.
\]
Also
\[
 \langle g,D_\omega g\rangle
   =r^{-1}E[\omega\operatorname{Var}(q(X)\mid Z)^2]
   \le r^{-1} E[\omega p_1^2(1-p_1)^2]\le Ce^{-c\beta n_e}.
\]
Since \(D_\omega\preceq I\), the triangle inequality for its square
root gives the same upper estimate for \(Ju_0\).
Using \(I-(I-D_\omega)^j\preceq jD_\omega\) proves the first estimate
of (1) for \(u_0\), including the weighted version.

On the other hand
\[
 \|E[H\mid X]\|^2
 =r^{-1}E[\Pr(11\mid X)^2]\le .4
\]
by (12), since \(q(X)\) vanishes off the tube. Projection of
\(u_0-H\) gives \(\langle u_0,Ru_0\rangle\le .4+Ce^{-c\beta n_e}\)
after reducing c. Finally take \(u=(u_0-Eu_0)/\sqrt{1-(Eu_0)^2}\).
\(R,F,B_{j,\omega}\) fix constants, \((Eu_0)^2=(4+\kappa)^2 r\), and for each
self-adjoint contraction A fixing constants
\[
     1-\langle u,Au\rangle
          =\frac{1-\langle u_0,Au_0\rangle}{1-(Eu_0)^2}.
\]
This retains the first estimate, and \(\langle u,Ru\rangle\le1/2\)
for large enough \(\beta\). Scalar spectral Jensen for \(2x/(1+x)\)
proves the second estimate of (1). The centered vector still belongs to
the range of W, since W fixes constants.

In particular \(\operatorname{Tr}_{\mathcal G}(B_{j,\omega}^{2m})-1
\ge1-o(1)\) whenever \(m(j+1)e^{-c\beta n_e}\to0\), by spectral Jensen
on u. The trace is finite by \(B_{j,\omega}\preceq B\) and qvzs (3).

The Chebyshev correction in qvzs §6 also has a slow visible direction.
For \(0<\alpha\le1/2\) its polynomial obeys
\[
           0\le1-p_j(x)^2\le8j^2 x\qquad(0\le x\le1).
\]
Indeed \(|T_j'|\le j^2\) on \([-1,1]\) by the sine multiple-angle
bound, and \(T_j'(\cosh t)/T_j(\cosh t)=j\tanh(jt)/\sinh t\le j^2\)
for \(t>0\). The affine derivative costs at most four and the
normalizing denominator is at least one and dominates \(T_j\) on the
part above one. Thus the same proof gives the first bound in (1) with
\(1+j^2\) for \(J^*p_j(D_\omega)^2J\). Also, (1) and its energy proof
force any certified gap on the interaction space to be exponentially
small, since \(\|(1-\Pi_{\rm add})Ju\|^2=\langle u,(B-F)u\rangle\)
is bounded away from zero.

## Not done

**GAP.** These obstructions concern the small-return test for the indicated
trials. They do not lower-bound the true thermal sum. Improved trials,
other corrections, and a physical-scale mass gap remain open.
The uniform relative comparison in SEED71qvzsa §4 uses additional
information about the trial and is consistent with this example.
