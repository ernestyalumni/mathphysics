# YM-R510. Spatially smeared marks and coarse predictors

R507 gives a one-step ordinary Wilson predictor for a fixed
local fine mark. For bounded lattice averages, the collective
error can be small in ordinary \(L^2\). This extends the
comparison to arbitrarily many moving locations without
requiring all their neighborhoods to stay in a small chart
on one joint event.

## 1. A deterministic weight estimate

At each marked fine center \(x\) use a translate \(f_x\)
of a fixed finite-stencil mark and the predictor
\(F_x^\circ(W)\) from R507 with its radius-\(R\) patch.
Allow a bounded finite family of stencil types and uniform
bounds \(\|f_x\|_\infty\le B\), with chart Lipschitz
constant at most \(L\). Define
\[
 r_x=f_x-F_x^\circ(W),\qquad
 \epsilon_R=C R^d(Le^{-cR}+Be^{-b\beta}).
\]
Let \(D_R\) be a fixed multiple of \(R\) containing the
rooted patch and all supports at the contact distance.
For centers with \(\operatorname{dist}(x,y)>D_R\), \(f_y\)
is measurable with respect to \(W\) and the fine free
links outside the patch at \(x\). Its predictor is a
function of \(W\). Thus R507 gives
\[
 |{\mathbb E}(r_x\overline{r_y})|
                 \le 2B\epsilon_R .
\]
For closer centers the bound \(4B^2\) follows from
boundedness. With complex coefficients \(w_x\), introduce
\[
 W_1=\sum_x|w_x|,\qquad
 W_R=\sup_x\sum_{y:\operatorname{dist}(x,y)\le D_R}|w_y|.
\]
Absolute summation of the two parts of the squared norm
gives
\[
 \left\|\sum_x w_x f_x-\sum_x w_x F^\circ_x(W)\right\|_2^2
                   \le 4B^2 W_1 W_R+2B\epsilon_R W_1^2.
                                                        \tag{1}
\]
The estimate does not condition on the good events at two
points simultaneously. Uniformity in how many marks are
used follows from the weighted near-pair bound, and its
far contribution is controlled by the conditional estimate
at just one of the two marks.

For marks with centers on a \(d'\)-dimensional fine slice
and coefficients \(w_x=a^{d'} g(a x)\) with fixed bounded
compactly supported \(g\), one has \(W_1=O(1)\) and
\(W_R=O((aR)^{d'})\) for \(R\ge1\). At \(R\asymp\beta\),
\(a\beta\to0\), (1) tends to zero for standardized bounded
marks. This continues to hold if \(B,L\) and the weight
normalization grow polynomially in beta on a logarithmic
bare coupling trajectory. Explicitly one needs
\(B^2W_1W_R\to0\) and \(B\epsilon_R W_1^2\to0\).

## 2. Transfer vectors and products

If such a smeared mark and its coarse predictor sit
in a common ordinary future slab, reflection and
Cauchy--Schwarz give the Osterwalder--Schrader norm
comparison at finite regulator,
\[
 \|\psi_{\sum_x w_x r_x}\|^2
       ={\mathbb E}[(\Theta \sum_x w_x r_x)
                            (\sum_x w_x r_x)]
       \le \left\|\sum_x w_x r_x\right\|_2^2 .
\]
Here \(\Theta\) includes complex conjugation. This uses
ordinary reflection positivity for the same future slab.
The estimate applies also after subtracting the ordinary
mean, by using the centered \(L^2\) norm. Every
orthogonal spectral projection is a contraction, so the
same bound controls the difference of spectral vector
norms within a fixed band at that regulator. For a
vacuum transfer limit, keep the same slab at each fixed
spatial volume, beta and fine cutoff and take the ordinary
temporal limit of the reflected reading. At fixed
physical periods in a native return the finite-regulator
inequality can instead be used before the return.

For real sums, a bounded Lipschitz function of each sum
can replace that sum in the same \(L^2\) comparison,
paying its Lipschitz constant. A product of finitely
many bounded transforms also compares by telescoping
and paying the sup norms of the remaining factors.
In particular a characteristic mark \(e^{it S}\)
uses the bound \(|t|\|S-\widetilde S\|_2\).
The supported coarse predictor uses a spatial and
temporal collar of physical width \(O(aR)\) around
the original summed locations.

## 3. Remaining physical inputs

Equation (1) can be carried into a continuum comparison
only for observables matched to the native lattice
realization with sufficient error control. The bare
microscopic stencils above are not automatically the
renormalized continuum words in R106. Inverse-spacing
normalization can violate both terms of (1), including
the close-pair term. Even when the comparison holds,
the spectral mass of the coarse-only predictor is
a remaining input. This result does not assert decay
or support exclusion for that coarse law.
