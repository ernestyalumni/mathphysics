# YM-R552aw. Joint curvature tails on the actual output by random reflections

## Result

A random sequence of two-seam reflections with deletions turns
a global action estimate into a joint local probability bound.
It works for arbitrary marked site sets on fitting even tori.
No tiling divisor or independence among overlapping tests is
required. For the actual ordinary November SU(2) output the
result pays an exponential in the number of large-curvature
sites under explicit coefficient and patch growth conditions.
This conclusion concerns the actual law, before reweighting.

## Labels

**Conjectured** for this paper estimate. **Source-claims** for
the producer, history, seed geometry and fine reflection inputs.
No fine-to-trial transport of the bound or spectral conclusion.

## Evidence

### 1. Global estimate

Write \(L\) for the output side in lattice sites and \(M=L^4\).
Take \(N>k\), the actual history and ordinary output \(\nu\)
of R552aj and R552as. Let \(B_x\) mean that at least one
plaquette incident to site \(x\) has chord greater than
\(z\), \(0<z\le t\), with \(t\) the actual mask threshold.
Write \(p(A)=\nu(\bigcap_{x\in A}B_x)\), \(p(\varnothing)=1\).
The events are scalar, gauge invariant and transported as site
events by any axis reflection. Under inversion or change of
starting vertex the chord is unchanged.

Use \(b_0=\widehat\beta_k,\ P=\exp[(\log\log b_0)^2]\),
\(t=P/\sqrt{b_0}\) and parameters of R552av `2d7424977`.
Let \(F_0\) be the number of plaquette axes per site, and \(S_0\)
the number of signed channels. Write
\[
 \begin{split}
 A_0 &=\frac{\beta}{4S_0}
        \min(c_{\rm dir}z^2/2,c_{\rm lin}t^2),\\
 U_0 &=\beta C_0(t^3+t^4)+\Lambda_0 t^2+\delta_0,\\
 y &=\min(t/8,1/8,b_0^{-1/2}/8),\\
 B_0 &=2U_0+8F_0\beta(c_{\rm dir}+C_0^2)y^2
             +4\log(1/v_y),
 \end{split}                                                     \tag{1}
\]
where \(v_y\) is probability Haar volume of a chord ball of
radius \(y\) in SU(2). For every set,
\[
             -\log p(A)\ge A_0 |A|-M B_0{\bf1}_{A\ne\varnothing}.
                                                                    \tag{2}
\]

Indeed cancel the common vacuum scalar. The untruncated forced
gas lies in \((0,1]\), by the strictly positive push and the
inventory induction in R552as Section 1. With no flags it equals
one. All direct terms and gated squares are nonnegative costs.
At least \(|A|/4\) different faces cross \(z\). The identity
channel alone gives the displayed cost using both branches of
`clipped`, including its possible downward jump at \(t\).
All signed cubic, quartic and loop terms and the regular sum
are bounded in absolute value by \(M U_0\). Indeed any unmasked
leg in a contributing atom has curvature norm at most \(t\)
by health of the footprint. Use the full budgets as in
R552av Section 3 with no truncation.

For the partition lower bound put all \(4M\) links within
chord \(y\) of one. Then every face chord is at most \(4y\)
in every signed channel by the triangle inequality. There are
no flags. Each row norm is at most \(4y C_0\) by the sum of
absolute coefficients, giving the quadratic cost in (1).
Use the same absolute estimate for the signed terms and the
Haar volume of this product set. This gives (2), including
the separate zero cost for the empty event.

### 2. Fold rule on the actual law

Let \(D=\lceil 4(J(k+1)+10)\rceil\) in output lattice units.
It suffices that \(D\) strictly exceed the full history halo of
each event. Indeed the incident plaquettes lie within two
lattice units, and by R552ac (7) and `stepSlow` the additional
radius is bounded by
\[
     \sum_{i\ge k}(J(i+1)+6)a_i/a_k
       \le \sum_{j\ge0}(J(k+1)+6+j)3^{-j}.
\]
This includes all site and bond seeds involved in the
conditional probabilities as in R552aj Section 3. Use
\(L\ge64D\). In one coordinate choose an integer \(b\)
modulo \(L\), with seams at \(b-1/2\) and \(b+L/2-1/2\).
They divide the circle into two consecutive halves. Discard
the first and last \(D\) site layers of each half. On the
remaining marks take the two children \(A_+,A_-\), each
keeping just one retained half together with its mirror
\(x\mapsto 2b-1-x\) in that coordinate. Then
\[
          -\log p(A)\ \ge\
             \tfrac12[-\log p(A_+)-\log p(A_-)].                 \tag{3}
\]

To see this, discarding requirements increases probability.
In each half pull back its **joint** indicator by conditional
expectation given the original fine field. No products of
separate conditional means within a half are needed. Across
halves all seed dependence cones are disjoint. Hence the
probability of the retained event is the fine expectation of
the product of these two pullbacks. Both are measurable,
bounded, gauge invariant and interior to their respective
half by the margins. In fine units the reflection has offset
\((2b-1)a_k/a_N\), odd because every intervening block is odd.
It is a link reflection with two opposite cuts. The aligned
kernel symmetries carry the reflected pullback to the pullback
of the reflected event. Fine Wilson reflection Cauchy–Schwarz
therefore applies. In the two diagonal terms the retained half
and its mirror again have disjoint seeds, giving exactly the
two child probabilities. This proves (3). No claim of full
reflection positivity on the output has been used. At the small
thresholds of interest \(p(A)>0\) for every set. For example
assign constant anticommuting unit quaternions in directions
1 and 2 so every site has a plaquette of chord two. Open
neighborhoods have positive mass. An impossible initial event
would in any case need no upper bound.

### 3. Shrinking the set of possible ancestors

Independently at every step choose \(b\) uniformly and the
child by a fair coin. Perform \(m=\lfloor L/(32D)\rfloor\)
steps in each of the four axes. This is a proof by averaging
finite inequalities, with no stochastic measurement. Write
\(A'\) for the final set. A mark avoids deletion with
probability \(1-4D/L\) in a step, and conditional on retention
it is either copied twice or lost with equal probabilities.
Copies in a child are distinct. Consequently
\[
 \mathbb E |A'|=(1-4D/L)^{4m}|A|\ge |A|/2.                       \tag{4}
\]

For the second estimate ignore all deletions. Each child is
the inverse image of the parent under the map fixing one
half and reflecting the other into it. With deletions the
child is contained in that inverse image. Therefore if \(A'\)
is nonempty the image of the final torus under the composition
back to the original torus must meet \(A\).

Consider one coordinate. Read the independent maps in reverse
chronological order starting with the entire circle. The first
image is an interval of \(L/2\) sites. A further image of
an interval of \(n\le L/2\) sites is again an interval.
If there is no internal seam the size is unchanged. If a seam
separates \(j\) sites from \(n-j\), both pieces map to
overlapping intervals at the same edge of the chosen half,
so the new size is \(\max(j,n-j)\). The probability for
each such internal cut is \(2/L\), since either seam can
land there and both cannot be internal. Thus the conditional
mean decrease is
\[
 \frac2L\sum_{j=1}^{n-1}\min(j,n-j)
        =\frac2L\lfloor n^2/4\rfloor\ \ge\ (n-1)^2/(2L).
\]
For \(x_i=\mathbb E[n_i-1]\) after \(i\) maps,
\(x_{i+1}\le x_i-x_i^2/(2L)\) by Jensen. Taking reciprocals
when positive gives \(1/x_{i+1}\ge1/x_i+1/(2L)\).
Since \(x_1\le L/2\), the expected final interval size
is at most \(1+2L/(m+3)\le65D\). A zero value of \(x_i\)
stays zero.

The four image intervals are independent and their product is
translation invariant in distribution by the uniform cuts.
Each original site is therefore in the image with probability
at most \((65D)^4/M\). A union bound gives
\[
               {\mathbb P}(A'\ne\varnothing)
                   \le |A|(65D)^4/M.                            \tag{5}
\]
This estimate does not assume that retained marks are independent
of the image. The image uses the maps before deleting any sites.

Iterate (3), apply (2) to the final set and use (4)–(5).
The result is the finite bound
\[
             p(A)\le\exp[-\xi |A|],\qquad
      \xi=\max\{0,A_0/2-B_0(65D)^4\}.                            \tag{6}
\]
The volume cost in (2) is paid only on the nonempty branches.
There is no assertion that single-seam prefix folds isolate
interior symbols. Both seams of a periodic cut enter (3)
and (5), and the proof only needs identical nonnegative
indicator tests. This is independent of the withdrawn
local normalization argument of R552ap.

### 4. Consequences and the scope of the gates

For example assume along the openings
\[
             1+C_0+c_{\rm dir}+c_{\rm lin}^{-1}
                       +J(k+1)=P^{o(1)}.                         \tag{7}
\]
This explicit gate is separate from the finite formula (6).
For \(z=\sqrt{P/b_0}\), (1) has \(A_0\ge P^{1-o(1)}\)
and \(B_0=P^{o(1)}\) or smaller. Indeed
\(U_0\le b_0^{-1/2+o(1)}\) up to fixed factors from the budgets,
the row cost is \(P^{o(1)}\), and
\(\log(1/v_y)=O(1+\log b_0)\) by the SU(2) radial volume.
Thus \(\xi\ge P^{1-o(1)}\). At the full threshold \(z=t\)
the lower bound improves to \(P^{2-o(1)}\).
No growth gate on inverse path width is needed in this
untruncated estimate.

For a tile of R552av, under (1) of that note and (7) here,
the shell contains at most \(P^{o(1)}\) sites. Its probability
of failure under **the actual law** is at most
\(P^{o(1)}e^{-\xi}\) with the lower threshold. For a specified
collection of \(j\) disjoint such shell neighborhoods the
corresponding simultaneous failure bound is
\((P^{o(1)}e^{-\xi})^j\), by selecting one witnessing site
from each and applying (6). This handles arbitrary overlapping
history dependence across the witnesses.

For the actual flag components of R552as join sites within
distance \(4r\), \(r=(2B+1)\lceil(1+s)^3\rceil\).
A component at a specified site of diameter greater than
\(r\lceil(1+s)^3\rceil\) contains a connected subset through
that site of size \(j=\lceil\lceil(1+s)^3\rceil/4\rceil\)
or larger, by the diameter bound on any spanning tree.
Prune a rooted tree down to exactly \(j\) vertices. There
are at most \(((8r+1)^4)^{2(j-1)}\) candidate subsets
by the walk count of R552at. Since \(\log r=O(\log(2+s))\)
and the full-threshold \(\xi\) dominates this, the probability
is at most \(e^{-\xi j/2}\) eventually. This pays any fixed
inverse mesh power even after a union bound over one R552ar
window. It does not bound the probability of a very small
signed cover sum on a small component.

### 5. Source checks

The following commands displayed the proof inputs in this
session. The `F` variables denote relative paths to the
corresponding notes. `S` is the November source repository
and `V` the pin `c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 2d7424977:$FAC |sed -n '224,257p'
git show 2d7424977:$FAJ |sed -n '140,179p'
git show 2d7424977:$FAV |sed -n '21,49p;182,201p'
git show 4310c59b0:$FAS |sed -n '39,69p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Cells/Polar '35,78p'
so YM/Cells/Cut '18,54p'
so YM/Cells/Certificate '9,31p'
so YM/RG/History '91,95p;111,119p;225,233p'
so YM/Lattice/Scale '21,28p'
```

## Not done / not checked

**GAP:** Condition (7) has not been identified on an arbitrary
issued sequence. The trial law of R552at and the weighted
successive measures in R552av do not have this reflection
argument. No transfer to those laws or proof of the window
variance inequality is claimed. No measurements.

## Resume here

Independently check the reversed-map averaging, the two
trimmed seams, the occurrence cost in (2) and the patch halo.
Try to use the actual-law tail directly in a comparison that
preserves local marginals on both sides, or control the
exceptional contribution of small signed sums separately.
