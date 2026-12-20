# YM-R552x. Lateral pins and arbitrary fields at a temporal crossing

## Result

At \(0<\beta\le 8/25\), the temporal-gauge cube of R552v (8)
has exponentially small central sensitivity to **all** boundary
changes, uniformly in every observation. The estimate also allows
arbitrary linear fields on the two marked layers. Full spatial
squares suffice, with a boundary error for the outer shell.
The marked layers have a larger response coefficient than the bulk.
An explicit weight in time absorbs it. This proves the stronger
local sufficient test on this fixed-coupling range.

## Labels

**Conjectured** for the paper bounds pending independent review.
**Source-claims** for R136 (2), the bounded-field estimate of
R552w Section 2 and the R552v posterior reduction. No measurement.

## Evidence

### 1. Two field comparisons on the unit three-sphere

Write \(\nu_b\) for Haar tilted by \(\exp(b\cdot x)\), and
\(a(s)=a_4(s)\) as in R136. Its monotonicity follows from
\(3a(s)=1-\mathbb E_s x_1^2\) in the field direction. The law of
\(|x_1|\) has weight proportional to \(\cosh(s|x_1|)\) relative to
the uniform-sphere marginal. For larger \(s\) the ratio of these
weights is increasing, by differentiation in \(|x_1|\), so the
second moment increases. Use
\[
 b_* = 8/25,\quad c=b_*/4=.08,\qquad
 f(m)=4a((m-b_*)_+),\qquad z(m)=m f(m)/4.
\]
For \(|b|=m,\ |v|,|v'|\le b_*\), R136 (2) gives
\[
 W_1(\nu_{b+v},\nu_{b+v'})\le f(m)|v-v'|/4                       \tag{1}
\]
in chord metric. There is a second comparison when
\(|b'|=|b|=m\), even for antipodal fields,
\[
 W_1(\nu_{b+v},\nu_{b'+v})\le f(m)|b-b'|/4.                      \tag{2}
\]

Indeed take the first axis parallel to \(b-b'\) if nonzero.
The two full fields have identical transverse part. Both lengths
are at least \((m-b_*)_+\). For axial coordinates of like sign
the chord stays at least this far from zero and R136 (2) applies.
For opposite signs first reflect the smaller absolute axial
coordinate to its negative. The two densities in this reflection
step have equal normalizers. Match their common density pointwise,
then reflect the excess in the hyperplane perpendicular to the
axis. The excess has a single sign of the axial coordinate.
All displacements are parallel with one orientation, so the cost
equals the distance of the means, which is \(a(s)\) times the
field displacement at their common radius \(s\). Finish with the
like-sign argument. The two lengths add to the original field
displacement. In particular rotating a field of length \(m\)
through a quaternion multiplier of chord displacement \(d\)
costs at most \(z(m)d\) with the extra field fixed.

Compare DS2e–f on equal external radii and a tangential derivative
of a log integral. Here the comparison acts directly on a pair of
single-link laws with a common additional field. No bound on third
derivatives, forest structure or hereditary coefficient is used.

### 2. Scalar bounds for the rotation costs

We will use
\[
 \begin{split}
 0\le z\le1,\quad 0<f\le1,\qquad
 f(1+z+z^2)&\le 1.6,\\
 f(1+z+z^2)&\le 1.46\qquad (m\le 5b_*).
 \end{split}                                                     \tag{3}
\]
Set \(s=(m-b_*)_+\). By the transverse identity and
\(\mathbb E_s x_1^2\ge(s a(s))^2\),
\(a(s)\le 2/(3+\sqrt{9+4s^2})\). This gives \(z\le1\)
since \(m\le s+.32\). For \(s\ge6\) it gives \(f<8/15\),
which suffices. For \(s\le6\), put \(x=s/4\).
R552w (3) gives
\[
 f\le F=\frac{3+x^2}{3+3x^2},\qquad z\le(x+.08)F.
\]
Here and below decimals are exact rationals. Multiplying
\(1.6-F-(x+.08)F^2-(x+.08)^2 F^3\) by \(27(1+x^2)^3\)
yields the polynomial with coefficients in ascending order
\[
 (13.8672,-31.32,35.8272,-49.32,55.8624,-22.44,24.9536,-3.16,-1).
\]
For \(0\le x\le1.5\) the last two terms cost at most
\(6.99x^6\). The remainder dominates the sum
\[
 (13.86-31.32x+18x^2)
 +x^2(17.82-49.32x+35x^2)
 +x^4(20.86-22.44x+17.96x^2).
\]
All three quadratics have negative discriminant and positive leading
coefficient. This proves the general bound. For the second range
split \(m\) at \(0,1.30,1.45,1.60\). The three upper bounds on
\(f\) from \(F\) at the left endpoints are \(1,.964,.951\).
Use each with \(z\le f\,m_{\rm right}/4\) to obtain (3).

### 3. Sorting the successive exposures

Use (1) of R552w with \(k\le4\), arbitrary fields, and
\(f_i=f(|b_i|),\ z_i=z(|b_i|)\). Common unit factors between the
variables can be absorbed into one of their neighbors by isometries.
There are two estimates.

* Change only the field at \(i\). Bound the distance of its own
  marginal by \(A_k d\). For an ordinary change use
  \(d=|\Delta b_i|/b_*\). For a rotation at fixed radius use
  \(d=f_i|\Delta b_i|/b_*\).
* Change one unit factor in the cyclic product by chord distance
  \(p\), keeping the fields fixed. Bound the distance at target
  \(i\) by
  \[
                   T_k f_i\prod_{l\ne i}z_l\,p .                 \tag{4}
  \]
  The product is over other free variables only. Changing several
  unit factors costs the sum of their distances by telescoping.

In the first estimate \(A_1=c\) by R136 and (2). In the second
\(T_1=c\) by (1) since the interaction field moves by at most
\(\beta p\). Here are recursions with all denominators positive
as checked below. For the first estimate at size \(k\ge2\)
take \(j\ne i\) maximizing \(z_j\) among the unchanged fields.
Write \(w_l\) for the distance of marginal \(l\) before and after
the perturbation and \(Q=\prod_{l\ne i,j}z_l\). Conditioning on
\(j\) and then separately on \(i\) gives
\[
 w_i\le A_{k-1}d+T_{k-1}Q w_j,\qquad
 w_j\le T_{k-1} f_j Q w_i.                                     \tag{5}
\]
Indeed in the first inequality change the field at fixed pin,
then vary the pin and use \(f_i\le1\) at the new field. In the
second the field being changed drops out. These comparisons of
mixtures use optimal couplings of the conditioning marginals,
as in R552w. For \(k=2\) use \(f_j Q^2\le1\). For \(k=3,4\)
there is at least one remaining factor and
\(f_jQ^2\le f_j z_j^2\le1.6/3\) by (3) and \(z_j\le1\).
Thus one may take
\[
 A_2=c/(1-c^2),\qquad
 A_k=A_{k-1}/(1-(1.6/3)T_{k-1}^2)\quad(k=3,4).
\]

For (4) at size \(k\ge2\), absorb the changed factor into an
adjacent free variable \(q\ne i\), exactly as in R552w Section 2.
If there are intervening constants they preserve the displacement.
After the substitution the field at \(q\) rotates by displacement
\(|b_q|p\), so its marginal in common coordinates moves by at
most \(A_k z_q p/c\). Condition on this variable. The field
change disappears and (4) at size \(k-1\) gives the remaining
factors in the product. The target coordinate was preserved.
Hence \(T_k=T_{k-1} A_k/c\) for \(k=2,3\). This closes the
induction in the order \(A_2,T_2,A_3,T_3,A_4\).
Direct rational substitution gives
\[
 A_2=T_2<.08052,\quad A_3<.08081,\quad T_3<.08134,\quad
 A_4<.08111.                                                    \tag{6}
\]

For a single external field perturbation expose that link first
in an optimal coupling.
Sort the other three by **decreasing** \(z_1\ge z_2\ge z_3\),
relabeling for exposure only, leaving the cyclic product intact.
At each draw use the optimal conditional marginal coupling. Each
previously exposed link is a fixed unit factor for this draw,
even if the exposed links are separated in cyclic order. By (4)
the additional cost is at most the cumulative cost times the
corresponding entry of
\[
 T_3 f_1 z_2 z_3,\qquad T_2 f_2 z_3,\qquad c f_3 .
\]
As in R552w one may use measurable finite-partition approximations
with errors tending to zero. If \(U\) is the applicable bound in
(3), the sum of the three entries is at most \(.08134 U\).
Indeed, writing \(g(z)=1+z+z^2\),
\[
 \frac{z_2z_3}{g(z_1)}+\frac{z_3}{g(z_2)}+\frac1{g(z_3)}
 \le z_3\frac{1+z_2}{g(z_2)}+\frac1{g(z_3)}\le1
\]
because \((1+z)/g(z)\) decreases. If these entries are \(r_l\), the initial cost is multiplied
by at most \(\prod_l(1+r_l)\le(1+.08134 U/3)^3\).

Apply this to spatial plaquettes as in R552w. Let \(D\) be the sum
over the four links of their exterior partner distances, nine
spatial and two temporal per link with multiplicity. The vertical
couplings can be anywhere in \([0,\beta]\) and the common linear
sources need not agree between links. Only exterior values change
between the two conditional laws. Telescope field changes, using
\(\sum_i|\Delta b_i|\le\beta D\). With no sources the fields
stay within \(5\beta\), so use the sharper R552w own-marginal
coefficient \(.08041\) in units \(|\Delta b_i|/\beta\) at the
first draw. With arbitrary sources use (6) and \(\beta\le b_*\).
In sum metric the joint costs are at most
\[
 \begin{array}{rl}
 .08041(1+.08134\cdot1.46/3)^3 D < .0904 D
       &\quad\text{in the bulk},\\
 .08111(1+.08134\cdot1.6/3)^3 D < .0922 D
       &\quad\text{on the marked layers}
 \end{array}                                                     \tag{7}
\]
for \(D>0\), and zero for \(D=0\).

### 4. Weighted comparison with lateral pins

Use the R552v cube with links based in \([-R,R]^3\), layers
\(j=1-R,\ldots,R\), \(R\ge2\), fixed exterior, arbitrary common
linear fields on layers 0 and 1. Use the Wilson temporal-gauge
bulk elsewhere and the possibly weakened vertical interaction
between 0 and 1. For two exteriors minimize the expected unweighted
sum of interior chord distances as in R552w Section 3. Write
\(d_{j,e}\) for the resulting expected distances, including the
fixed distances at layers \(-R,R+1\). Put
\[
 b=1.0001,\quad M=3(2R+1)^3,\quad
 S_j=\sum_e b^{-\|\mathrm{base}(e)\|_\infty} d_{j,e},\quad
 K_j=\begin{cases}.0922&j=0,1,\\ .0904&\text{otherwise}.\end{cases}
\]
For each interior layer,
\[
 S_j\le K_j[9 b^2 S_j+b(S_{j-1}+S_{j+1})]+2M b^{1-R}.            \tag{8}
\]
To see this, use only squares with **all four** link bases of
norm at most \(R-1\). For each, optimality under recoupling gives
the unweighted inequality (7). Multiply by the maximum spatial
weight of its four links. Each spatial partner has weight at
least this maximum divided by \(b^2\), since one moves by at most
one in base sup norm within a square and once more to a partner.
Every such partner is interior spatially. Time neighbors have
weight at least the maximum divided by \(b\). Each link based at
norm at most \(R-2\) occurs on the left four times. On the right
there are at most \(36\) spatial and four occurrences per time
direction by the R552w count. Divide by four and pay diameter two
for the discarded shell at weights at most \(b^{1-R}\).
No comparison for truncated plaquettes is needed.

Set \(\ell_j=(4/5)^{\operatorname{dist}(j,\{0,1\})}\) and
\(S=\sum_{j=1-R}^R(\ell_j/K_j)S_j\). Multiply (8) by
\(\ell_j/K_j\) and sum. **After collecting columns**, the internal
coefficient relative to the corresponding weight is at most
\[
 \begin{cases}
 .0922(9b^2+1.8 b)&j=0,1,\\
 .0904(9b^2+2.05 b)&\text{otherwise}.
 \end{cases}
\]
Both are below \(.9995\) by multiplication. Missing interior
terms at the ends only help. Since \(\sum \ell_j\le10\) and
each end distance sum is at most \(2M\), this yields
\[
 .0005 S\le 2M b^{1-R}\,10/.0904+4M b(4/5)^{R-1}.
\]
In particular the diameter of the central posterior sum in R552v
is bounded uniformly by
\[
 \Delta_R(u,y)\le\min\{4,\ .0922 S_{\rm bd}\},\qquad
 S_{\rm bd}=2000M\left[\frac{20}{.0904} b^{1-R}
                            +4 b(4/5)^{R-1}\right].             \tag{9}
\]
Indeed the two central link distances enter \(S_0+S_1\) with
spatial weight one, and this sum is at most \(.0922 S\).
The bound is asymptotic, with large prefactors.

For the actual Gaussian observation the shared sources are
\(\sqrt u\,y_e\) and the central coupling is \(\beta-u\).
Thus \(A_R(\beta)\le\beta\min\{4,.0922 S_{\rm bd}\}^2\)
even with the prior boundary supremum of R552v (8). The argument
also permits different precisions link by link. Use the fitting
condition \(2R+4<\min(P/a,n/2)\) for each of
\(n=(P-t)/a,P/a\). For fixed sufficiently large \(P\) relative
to \(t\) take \(R=\lfloor P/(8a)\rfloor\) and send \(a\) to zero
first on the issued parity schedule. Then
\(6(P/a)^3 A_R(\beta)\to0\) uniformly for \(\beta\le8/25\),
so both log ratios vanish in this restricted test before the
outer return in \(P\). The physical eigenvalue bound comes
separately from R552w (9) for the unobserved periodic system at
fixed spatial size, taking a long-time root. A bound on these
two log ratios alone supplies no such inference.

### Source record

The relevant passages are R136 (2) and its transverse identity,
R552w (1)–(7), and R552v Sections 4–5. Read at the repository
root using the following commands, whose output is the source text.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show 8b263c21:$N/YM-R136-ball-transport.md | head -26
git show 7c437c3ce:$N/YM-R552w-temporal-collar.md | sed -n '20,190p'
git show c70543129:$N/YM-R552v-seam-response.md | sed -n '192,289p'
```

The separate DS2e–g comparison pins are recorded on local item 13.

## Not done / not checked

**GAP:** The proof needs an independent check. It does not cover a
trajectory with unbounded bare \(\beta\), the native infrared sign,
or arbitrary freezing throughout the interior. No generalization
to ordinary Wilson gauge hereditary updates is asserted.

## Resume here

Check the reflection step with a nonzero common axial shift,
the removal of the changed field in (5), and the sorted exposures
even for nonconsecutive pins. Verify the two rational coefficient
budgets independently and check the transpose weight in (8).
For a sharper physical target, isolate which part of the estimate
must persist for the actual posterior mixtures if uniform control
over all exteriors fails.
