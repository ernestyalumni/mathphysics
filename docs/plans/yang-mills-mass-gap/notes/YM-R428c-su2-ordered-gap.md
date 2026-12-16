# YM-R428c C5b. An ordered all-spin gap on the interacting periodic two-cube

## Result

Consider the physical SU(2) Wilson transfer on a **fixed** spatial
\(2^3\) torus with temporal coupling t and spatial coupling s.
Write \(\lambda_0,\lambda_1\) for its two largest eigenvalues,
counted with multiplicity across **all** flux sectors. At
\(t=2.3898,\ s=0.01\) the proposed enclosure in lattice units is
\[
\begin{aligned}
 0.24216129963082092
 &\le \lambda_1/\lambda_0\le0.24216198263615629,\\
 1.41814842700388978
 &\le -\log(\lambda_1/\lambda_0)\le1.41815124745609749.
\end{aligned}
\]
This uses all electric representations and the full magnetic
exponential. For this t the first excitation is in a one-bit
center sector and its gap is strictly **smaller** than the
electric gap for \(0<|s|\le0.0575\). Through 0.035 the first
excitation has multiplicity three, once per axis. The eigenstate
continues a winding loop, so a measurement restricted to the
vacuum's flux sector probes a different gap.

For every fixed \(t>0\) the coefficient of \(s^2\) in the log of
the first excited to vacuum ratio is
\[
 \frac14+\frac{x}{1+x}+\frac{3cx}{2(1-cx)}>0,\qquad
 x=\left(\frac{I_2(t)}{I_1(t)}\right)^2,\quad
 c=\frac{I_3(t)}{I_1(t)}.
\]
This is a local expansion in s. The finite intervals below use
explicit remainder estimates. They do not rely on extrapolating
that coefficient.

## Labels

**Reproduced** for the two directed reductions and the C5a
moment data. **Conjectured** for the proof under the program's
review convention. **Inconclusive** for an isotropic continuum
limit or a gap on growing slices.

## Evidence

### 1. Full ordered spectrum and the relevant symmetry channels

Use the normalized temporal convolution D of C2 and the
multiplication operator \(M=\sum_P\chi_1(U_P)/2\) of C3.
The physical transfer \(e^{sM/2}De^{sM/2}\) has the same positive
eigenvalues as
\[
 A_s=\sqrt D\,e^{sM}\sqrt D,
\]
by taking the two products of \(e^{sM/2}\sqrt D\) with its
adjoint. All operators preserve the gauge-invariant subspace,
center sectors and translations. D is positive trace class.
All spatial links of C5a are present and \(\|M\|\le24\).

On a single link let \(a_i=I_{i+1}(t)/I_1(t)\) for twice-spin i.
Then \(a_i\le a_1^i\). To see this, as in H at `3f4d6070`,
\(I_{j+1}/I_j\) is the tilted mean of a sphere coordinate.
After folding to \(u\in[0,1]\) it is the mean of
\(u\tanh(tu)\) with density proportional to
\((1-u^2)^{j-1/2}\cosh(tu)\). Increasing j by one reweights
by the decreasing function \(1-u^2\). Its covariance with
the increasing integrand is nonpositive by taking two
independent samples and multiplying differences. Multiplying
these ratio bounds gives the assertion. In particular
\(0<c<x<1\).

The sum of incident twice-spins at any vertex must be even.
Summing at the black vertices of the bipartite cube shows the
total label sum is even. At total two a lone label two admits
no invariant at either end. Two labels one must occupy the
two distinct positive bonds between one vertex pair. The
invariant at each endpoint is unique. Thus D has a simple
constant at one, twelve fundamental winding loops at x and all
remaining eigenvalues at most \(x^2\). Each loop crosses one
seam once and has one-bit center flux. This argument includes
the other five sectors and all labels.

Put \(z=24|s|\). The form bound \(A_s\preceq e^z D\) and
min-max show that if
\[
                     x e^z<1,                                      \tag{1}
\]
all levels past those thirteen are below x. More specifically,
in the neutral sector every level below its top is below x.
In each one-bit sector split by the two transverse translations.
The four characters give four orthogonal leading loop vectors,
one per channel. Their adjacency eigenvalues are \(d=2,0,0,-2\)
as in C5a at `96e687ee`. The two zero modes are interchanged
by an axis symmetry. The first eigenvalue in each channel is
at most \(xe^z<1\), and the remaining ones are below x.
All other sectors have top below x.

For the opposite inequalities use the center flip \(\eta\)
on the spatial bonds, with sign \((-1)^{\sum_{b<a}v_b}\) on
the positive a-bond from v. It negates M and preserves D.
Translating this cochain changes it by flips of all positive
bonds in certain directions. Each such directional flip is
the vertex gauge transformation \((-1)^{v_a}\) on this even
torus. Thus \(\eta\) commutes with translations on physical
states. It fixes the constant and every winding loop because
the two bonds of the loop have the same sign. For any such
leading vector v the diagonal of \(e^{sM}\) is that of
\(\cosh(sM)\), at least one. Consequently the vacuum top is
at least one and all twelve channel tops are at least x.
The ordering and isolation in (1) follow in the full space.
The vacuum is simple. The first excited eigenvalue is the
largest of the three loop channel values, repeated over axes.

### 2. Parity-resolved Schur bound

Work in one of these channels. Write \(\ell=1\) for the
constant or \(\ell=x\) for a loop. Let v be the unit leading
electric vector, \(Q=I-|v\rangle\langle v|\),
\(S=\sqrt{D/\ell}\), and \(A=A_s/\ell\) on this channel. Define
\[
 B=QAQ,\quad B_0=QS^2Q,\quad R=(I_Q-B_0)^{-1/2},\quad
 h=QAv,\quad h_1=QSMv.
\]
All Q-block operators act on the range of Q.
Here \(B_0\preceq\rho I_Q\), with \(\rho=x^2\) for the
vacuum or x for a loop. Let \(m_j=\langle v,M^jv\rangle\).
The C5a moments are weighted by the squared channel vector.

| Channel | \(m_2\) | \(m_4\) | Relative eigenvalue p and norm weight w in Mv |
|---|---:|---:|---|
| Vacuum | 6 | 1713/16 | \((x^2,6)\) |
| \(d=2\) | 13/2 | 251/2 | \((x^2,4),(x,1),(cx,3/2)\) |
| \(d=0\) | 6 | 213/2 | \((x^2,4),(x,1/2),(cx,3/2)\) |
| \(d=-2\) | 11/2 | 181/2 | \((x^2,4),(cx,3/2)\) |

Here p is the electric eigenvalue divided by \(\ell\), and
the w's sum to \(m_2\). Set
\[
 H=\|Rh_1\|^2=\sum w\frac p{1-p},\qquad
 G=\|R^2h_1\|^2=\sum w\frac p{(1-p)^2},\quad
 F=\rho/(1-\rho).
\]
Write \(C=\cosh z,\ S_z=\sinh z\) in the analytic formulas.
Set \(E=F(C-1),\ O=FS_z\) and
\[
 k=\sqrt H,\qquad j=\sqrt{F m_4}\frac{S_z-z}{24z},\qquad
 b=\sqrt{F m_4}\frac{C-1}{24z},\qquad a=k+j.                       \tag{2}
\]
Terms with a removable singularity take their continuous limit.

The leading eigenvalue \(\Lambda\) of A is at least one, while
\(\|B\|\le\rho e^z<1\). Its Schur equation gives
\[
 0\le\Lambda-\langle v,Av\rangle
 =\langle h,(\Lambda-B)^{-1}h\rangle
 \le\langle Rh,(I-K)^{-1}Rh\rangle,\quad
 K=R(B-B_0)R .
\]
In the odd and even blocks of \(\eta\), K has block norms
bounded by \(\begin{pmatrix}E&O\\O&E\end{pmatrix}\).
Indeed \(\|RQS\|^2\le F\). The even series starts at
\(\cosh(sM)-I\) and the odd series is \(\sinh(sM)\).
Since \(E+O<1\), every term in the inverse Neumann series
can be bounded by a product of these nonnegative blocks.

For \(n\ge2\), \(\|M^nv\|\le24^{n-2}\sqrt{m_4}\).
The odd block of \(Rh-sRh_1\) therefore has norm at most
\(|s|j\) and the even block of Rh has norm at most \(|s|b\).
Also for even \(n\ge4\) the diagonal moment is at most
\(24^{n-4}m_4\). Summing the two series and the matrix
inverse gives
\[
 \Lambda\le1+s^2 U,\qquad
 U=\frac{m_2}{2}+\frac{m_4(C-1-z^2/2)}{576z^2}
       +\frac{(1-E)(a^2+b^2)+2Oab}{(1-E)^2-O^2}.                 \tag{3}
\]
All bounds are monotone in the positive majorants by their
series representations, including the inverse.

### 3. Lower bound from an adaptive vector

Use the normalized version of \(v+s u\), \(u=R^2h_1\).
The vector u is odd and has squared norm G. The odd diagonal
of \(B-B_0\) is positive semidefinite by the even series
\(\cosh(sM)-I\). Therefore
\(\langle u,Bu\rangle\ge G-H\).
The cross term is at least \(2s^2(H-kj)\) by Cauchy-Schwarz
using \(Rh-sRh_1\) on the odd subspace. The vacuum or loop
diagonal is at least \(1+s^2 m_2/2\). Subtracting the trial
norm squared before dividing by it yields
\[
 \Lambda\ge1+s^2 L,\qquad
 L=\max\left\{\frac{m_2}{2},
 \frac{m_2/2+H-2kj}{1+s^2G}\right\}.                            \tag{4}
\]
The first choice is the uncorrected vector itself. This is a
constructive estimate from local flux-preserving corrections.
It uses no assumed gap of the interacting system. The bound L
is nonincreasing in \(|s|\) because the second expression
decreases where it is positive. Consequently L and U at an
endpoint apply with the actual \(s'^2\) at every
\(|s'|\le |s|\).

Equations (3) and (4) squeeze the leading correction to
\(m_2/2+H+O(s^2)\) in the coefficient after removing the
factor \(s^2\). Neighboring loop modes in descending order
have second-order coefficients differing by
\(1/4+x/(2(1-x))>0\). Subtracting the vacuum coefficient
from that of the uniform loop gives
\[
 \frac14-\frac{2x^2}{1-x^2}+\frac{x}{1-x}
          +\frac{3cx}{2(1-cx)}
 =\frac14+\frac{x}{1+x}+\frac{3cx}{2(1-cx)} .
\]
Thus at sufficiently small nonzero s the first excitation is
the uniform transverse mode and its log ratio increases.
This conclusion for fixed t follows without numerically
differentiating the transfer.

### 4. Directed comparisons

Put \(f=\max_d L_d,\ g=\max_d U_d\) over loop modes,
and let V,W be the vacuum lower and upper coefficients.
The endpoint ratio at \(y=s^2\) obeys
\[
  x\frac{1+y f}{1+y W}\le\frac{\lambda_1}{\lambda_0}
  \le\min\left(xe^z,x\frac{1+y g}{1+y V}\right).
\]
The strict comparison \(f>W\) decides a smaller gap than at
zero throughout the punctured interval. For a threefold
first excitation use \(L_2>\max(U_0,U_{-2})\). Adding
\(L_0>U_{-2}\) resolves all branch groups of multiplicities
3, 6 and 3, with cubic symmetry giving exact degeneracies.

The design is at `de407b35`, both sources at `d090e73e`.
Use H's independently matched floors at \(10^{45}\) for the
first two character ratios, adding one unit for upper endpoints.
Use upper x,c for F,G and upper H and lower x,c for lower H.
Use upper H in k and lower H in the positive numerator of (4).
If this numerator bound is negative, the maximum selects the
uncorrected trial. Use the C3 hyperbolic upper procedure
through powers 120 and 121 and upward rounding at \(10^{-65}\).
Round square roots upward at \(10^{-55}\) by integer comparison,
coefficients outward at \(10^{-40}\) and ratio endpoints
outward at \(10^{-30}\).

For a ratio endpoint \(0<v\le1\) take the least \(k\ge0\)
with \(t'=2^k v\ge1/2\). Then
\(-\log v=k\log2+2\operatorname{atanh}((1-t')/(1+t'))\).
Round the argument outward at \(10^{-36}\), sum through degree
71 and bound the doubled residual by
\(2r^{73}/(73(1-r^2))\) at the upper argument r. Use the
same procedure at \(1/3\) for \(\log2\). All decisions precede
display rounding.

### 5. Results and checks

These are the last registered endpoints retaining a uniform
conclusion. Column (1) gives the ordering of the winding cluster
between the vacuum and the remaining spectrum. The sign is
the decrease relative to the electric gap, with no monotonicity
claim between nonzero couplings. The threefold and complete
branch tests had identical last endpoints on this grid.

| t | (1) | Sign | All branch groups |
|---:|---:|---:|---:|
| 0.352 | .2000 | .1500 | .1250 |
| 0.545 | .1500 | .1500 | .1250 |
| 0.600 | .1500 | .1500 | .1000 |
| 1 | .1000 | .1000 | .0800 |
| 2.04 | .0600 | .0600 | .0450 |
| 2.27 | .0600 | .0600 | .0375 |
| 2.37 | .0575 | .0575 | .0375 |
| 2.3898 | .0575 | .0575 | .0350 |
| 2.4734 | .0550 | .0550 | .0350 |
| 2.6 | .0525 | .0525 | .0325 |
| 3 | .0450 | .0450 | .0275 |
| 4 | .0325 | .0325 | .0175 |
| 6 | .0225 | .0225 | .0100 |
| 8 | .0150 | .0150 | .0050 |

At \(t=2.3898\) the electric gap is between
1.41820169180732377 and 1.41820169180732379.
The log ratio curvature lies between 0.51185762217314242 and
0.51185762217314243. At \(t=8,\ |s|=0.001\) the gap is between
0.39873176473173763 and 0.39873179036209063.
All six registered predictions held. Of 504 fixtures, 359
admitted the ordering estimate and 145 were unresolved by (1).
Both readers, one from Claude Sonnet, were byte-identical on
1,954 rows including all 1,436 channel intervals, 359 gaps,
145 guard failures and 14 curvatures. The independent reader's
invalid-ratio path was changed to fail closed before freezing.
The controls rejected a changed electric channel weight, a
dropped fourth-moment excess, a missing parity off-diagonal
and an unsafe guard. A separate Sol paper review considered
the parity transformation and Schur comparison. The full
proof still requires independent source review.

From `ledger/evidence/YM-R428c/gap` use Python 3.10 or later,
with OUT an absolute existing directory and all-spin and haar
as its siblings.

```sh
python3 -I -B ordered.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -I -B ordered.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

Neither a fixed-period purity nor small-volume winding
excitations determine the mass gap in the infinite-volume
vacuum sector. The allowed s range in (1) shrinks with t.
None of these fixtures lies on the isotropic line. No lattice
spacing is assigned and no continuum lower bound follows.
