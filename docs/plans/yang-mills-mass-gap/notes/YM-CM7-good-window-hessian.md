# YM-CM7. Local convexity of the native posterior in a good chart

## Statement and status

This deduction uses CM3--CM6, in particular the paid principal
inverse for the literal issued Run in CM6 at 2db6e049b, and the
finite-range regular exponent from R552as at f617820e3. The
source pin is c1bb5a5566b2bad9d593980d470439f815895317.

At a sufficiently fine native step, take the source canonical
block forest, fully observed coarse links, and a free window of
fine non-tree links. Write \(b=\widehat\beta_k\), let \(\beta\)
be the coefficient of the preceding-field action, and set
\[
 P=\exp[(\log\log b)^2],\quad z=P^{1/2}/\sqrt b,\quad
 \theta=P/\sqrt b .
\]
Assume the observations \(c\) have coarse plaquette chord at
most \(\delta=b^{-1/2}P^{1/2}(\log b)^{O(1)}\) on the expanded
window specified below. Let \(R(c)\) be the replica fine field:
internal links are identity, and a crossing bond has the
corresponding positive or inverse coarse link variable. In
relative SU(2) exponential coordinates
\(U_e=\exp B_e R(c)_e\) on the forest chart take the product
domain \(|B_e|<u\), with \(u=b^{-1/2}P^{1/2}(\log b)^{O(1)}\).
Exterior variables read by the finite-range conditional
potential must obey the same bound. Assume all masks and
the Min/Best gates have a strict good margin over this
domain, as quantified in Section 2.

Use the actual R552as truncated regular exponent and the
actual fully observed last-step noise, with the all-good
constant tag likelihoods. Add the negative logarithm of
the product Haar Jacobian on the free links. Then throughout
this convex product domain their negative-log Hessian satisfies
\[
  H(B)\ \succeq\ {\beta\over48e^8(\log b)^5}\,I,\qquad
  \max_i\sum_j |H_{ij}(B)|e^{\chi d(i,j)}
                      \le C\beta(\log b)^{16},                 \tag{1}
\]
with some \(\chi\ge c_0/(\log b)^2\). Here and below
\(C,c_0>0\) are schedule-dependent constants, uniform in
the fitting regulator, window size, free-coordinate
submatrix, and the allowed observed coarse field. The
comparison truncations must retain every path of total
length at most \(T_0\) in (8) below and respect the original
absolute budgets. In particular the R552as long-distance
truncation does this eventually.

This is a conditional source/paper result, pending independent
review. It gives a candidate uniformly convex all-good
conditional law for a positive finite-range trial posterior,
rather than a statement about the exact signed gas.
The repair term of a lower trial density must also be
constant throughout the whole read buffer. Joint witness
probability, entropy comparison, and physical covariance
decay are separate tasks.

## 1. Actual paid stage and the flat reference

Retain all identities of CM6 for \(E.paths\), including
the actual Yamen.Payment and the public support exponent
\(\kappa=100\). A useful strengthening of the stage-size
bound in CM6 follows directly from the payment. Let
\(J=J(k+1)\). In RG08/Yamen/Penny.lean:14--25,53--60, apply
Posts.precision at \(q=i=J,r=0\), stamped on the actual
stone with hatch. Then
\[
   [(\mathrm{atlas}\,J).\mathrm{coats}(J,0)]^{-1}
      \le \log b.
\]
RG08/Yamen/Peak.lean:18,36--52 identifies coats with
granted, whose positive warehouse width is at most its
input by RG08/Spar/Overhead.lean:30--39. That input is
honesty \(J,J\), at most \(1/(8(J+1))\) by honesty_rise
and trod_below. Thus
\[
                   8(J+1)\le \log b.                           \tag{2}
\]
The actual block ratio \(L\le\log b\) is already in CM6.
Write \(r=L(J+3)\), \(h_1=L(J+6)\). By Fits.logCost the
preceding path budget \(C_p\), inverse path width
\(\sigma^{-1}\), and gate relaxation are at most \(L\).
The direct metric coefficient is at most 1, because
the metric_zero identity is a sum of a positive direct
coefficient and nonnegative diagonal row squares.
CM6 gives \(G_0=\Gamma_0/\beta\),
\(\|G_0\|_{\chi_0}\le12e^8(\log b)^5/\beta\), and the
actual full flat Hessian is a perturbation by the
unscaled loop and regular Hessians. In particular, at
all sufficiently fine steps,
\[
   H_{\rm flat}\succeq\lambda_0 I,\qquad
   \lambda_0=\beta/[24e^8(\log b)^5].                           \tag{3}
\]
This is on the entire canonical forest before restricting
to a free submatrix. The scalar \(\beta\) has order \(b\)
and the fixed noise coefficient is \(\rho=\varepsilon\beta\).
The flat lower bound includes the actual path action and
actual predictor derivative.

## 2. Reference geometry and uniform good gates

Every reference fine plaquette is identity unless it
crosses two coarse boundaries, in which case it is the
oriented coarse plaquette after duplication. Thus the
chord of every fine plaquette in the product ball is at
most \(\delta+4u\), by four telescoping group products.
The source threshold at level \(k+1\) is asymptotic to
\(\theta\). In addition to the strict inequality below,
all retained masks, row gates, and observation patches
reading a free coordinate must be tested on their
*entire* read sets. Apply the bounds of CM3 (7)--(8)
to every such observed bond, writing \(\Gamma_e\) for
the connector discrepancy from its straight coarse
root path. Sufficient conditions are
\[
 \delta+4u<\mathrm{threshold}(k+1),\qquad
 128r^2(\delta+4u)<\min(1/16,\mathrm{frame\_cut}),\qquad
 \Gamma_e<\min(1/4,\sqrt{2\,\mathrm{predictor\_cut}}).           \tag{4}
\]
Here \(\Gamma_e\le1284r^2(\delta+4u)\), as in CM3. The
smallness holds eventually on the literal Run: frame_cut
and predictor_cut are fixed positive KernelChoices fields
(RG/Patch.lean:29--38, RG/History.lean:78--81), and the
source threshold is of order P/sqrt(b). We retain (4) as
a direct finite-step check. The main path, atom and
regular masks are then inactive wherever a retained
term reads the free coordinates. The last-step tags
in this strict Min/Best patch are uniform dummy tags.

The relative link-coordinate bound is compatible with
a deterministic witness criterion. In the actual canonical
forest, loops formed by a non-tree internal bond and
its root paths fill with at most \(13L^2\) fine plaquettes
(CM4, the within-block paths), because the predecessor
paths are monotone coordinate paths. A crossing edge
compared to a straight coarse root path uses the same
comparison with a constant no larger than \(13L^2\)
(CM3/CM4). CM3 (7) then compares that root path to the
actual predictor with error \(2568r^2\) times the local
fine chord. In particular if the required fine curvature
and observation-noise witnesses have chord at most
\(z\), the crossing edge deviation from \(R(c)\) is at most
\((13L^2+2568r^2+1)z\). The chord-to-log conversion is
at most 2 for small chords. A convenient choice is
\[
                          u=5200r^2z.                          \tag{5}
\]
All the necessary witness paths must be in the expanded
good read buffer. The same local root-path argument
bounds coarse curvature by a polynomial in \(r,L\) times
\(z\), by filling the four-root loop and adding the four
prediction errors. This is a sufficient geometric
condition, not a probability bound. The all-good buffer
may be much larger than the chart domain of free links.

Although \(R(c)\) need not globally admit small logs in
a single coarse gauge, here is a local reduction that
suffices for quadratic forms. In a coarse box of radius
\(R_g\) with plaquette chord at most \(\delta\), impose
coordinate axial gauge with paths from its reference
corner. A bond off those paths is a product loop formed
by swapping an appended step past later coordinate
steps. At most \(4R_g\) elementary plaquettes are needed,
taking \(R_g\) to bound the coordinate side length up
to a fixed constant (or enlarging the displayed factor).
Every such local reference bond therefore has a logarithm
with norm \(O(R_g\delta)\). Lift this local gauge constant
within each fine block. This preserves the canonical
forest, and transforms each relative log \(B_e\) by an
orthogonal adjoint rotation at the tail. In the box the
absolute fine link logs are bounded by \(O(u+R_g\delta)\).
The same transformation is used for all observations
read by those fine links. No global gauge choice or
small global holonomy is assumed.

## 3. Off-diagonal moments on a good product domain

Use periodic max-distance \(d\) of positive-link bases
and the scalar-coordinate absolute row norm. Put
\[
 \chi=\min\{\sigma/4,\kappa/[4(2B+1)],1/(2h_1),1\},\qquad
 B=\lceil(\log b_{k+1})^2\rceil .
\]
Then \(\chi\ge c_0/(\log b)^2\) by (2). For the path
part, the following direct derivative count applies
both to repeated links and to a path wrapping the fitting
torus. A length-\(m\) product of unit quaternions with
each link factor in an exponential chart has derivative
of order \(l\le3\) in specified scalar coordinates
bounded by the number of ordered placements of the \(l\)
derivatives among matching occurrences. Indeed every
derivative of a single factor is bounded by 1, by the
iterated integral formula for differentiating a matrix
exponential on the skew-Hermitian subspace. The real
quaternion scalar or vector components obey the same
bounds. Each transported curvature component is a
component of the conjugated plaquette, a product of
length at most twice its source slot length.

At fixed scalar input row, a choice of the first
differentiated occurrence determines the translated
anchor (possibly uniquely per lift); choose the other
occurrences and their independently summed colors.
For a monomial with source total length \(m\) the summed
absolute second and third derivatives are therefore
\(O(m^2)\) and \(O(m^3)\), respectively, times its absolute
scalar coefficient. Coordinate distances between
occurrences are bounded by \(2m+O(1)\), including
inverted-link base offsets. The six row orientations,
three colors and signed channels introduce fixed
constants. The direct chord square is \(2(1-\Re U_p)\),
and its half has the same count. Expanding a row square
before weighting gives weighted total coefficient
bounded by a fixed constant times \(C_p^2\), from the
product of the two row budgets in PathActions.lean:160--163.
The cubic and quartic coefficients are bounded by
\(C_p\); the loop coefficients by \(\Lambda\), and the
loop does not carry \(\beta\).

Using \(\sup_{m\ge0}m^l e^{-\alpha m}=(l/(e\alpha))^l\)
and \(\chi\le\sigma/4\), the path Hessian weighted row
bound is
\[
 O\big(\beta c_{\rm dir}
       +(\beta C_p^2+\beta C_p+\Lambda)\sigma^{-2}\big).
                                                               \tag{6}
\]
The third derivatives, summed over both other scalar
inputs at fixed row, have the same estimate with
\(\sigma^{-3}\). The latter estimate also applies when
each fine factor is split as \(\exp B_e\exp D_e\),
with \(D_e\) varied in another exponential coordinate
system. This only doubles the placement count. The
row-majorants justify differentiation and summation
under the original absolute budgets. Globally inactive
gates are unnecessary for the finite-range trial, but
the full read sets of every retained term must be good
as in (4); this includes the read radius of kept.

For a regular term use the exact source Healthy and
left derivative bounds in RG/Masks.lean:142--167.
CM5 (3) gives its weighted Hessian bound at flat.
In an exponential chart, ordered left derivatives of
order two have the same bound on directions supported on
individual links; the variation of the left Jacobian
adds an acceleration term bounded by the first derivative
budget. The operator norm of the left Jacobian is at
most 1, and its directional derivative is bounded by a
fixed absolute constant on the product ball, by Duhamel
differentiation. The first derivative adds at most
\(O(b_i/t_0)\) per link-coordinate pair, which is
dominated by \(O(b_i/t_0^2)\) since \(t_0\le1\).
Summing over the three Lie algebra components and the
support geometry as in CM5 gives \(O(M_R)\), with
\(M_R=O(b^{-1/10}(\log b)^{16})=o(1)\) from CM6 (4).
This uses the actual nonflat regular derivative receipts.
No third regular derivative is needed.

For the observation factor \(\rho(1-\langle c_e,Q_e\rangle)\),
put \(S_1=183r\), \(S_2=160000r^2\) from CM3 (12).
The derivative calculation there applies to linear
variations of exponential-coordinate arguments too,
because the products of unit quaternions have exactly
the same first and second derivative counting bounds.
Thus \(|DQ_e X|\le S_1\|X\|_\infty\),
\(|D^2Q_e(X,X)|\le S_2\|X\|_\infty^2\).
The exact Hessian quadratic form is
\[
 \rho\big(|DQ_e X|^2-
             \langle c_e-Q_e,D^2Q_e(X,X)\rangle\big).          \tag{7}
\]
Polarization gives a mixed second derivative bound
\(2S_2\|X\|_\infty\|Y\|_\infty\).
A factor reads \(O((1+h_1)^4)\) scalar fine inputs and
each fixed row belongs to at most \(N_{\rm ov}=O((J+6)^4)\)
observation read boxes, since their bases are on the
coarse lattice. Thus its total weighted Hessian row is
\(O(\rho (S_1^2+S_2) N_{\rm ov}(1+h_1)^4 e^{2\chi h_1})\).
The exponent is bounded and this is \(O(\beta(\log b)^{16})\).
A sharper row count can remove the read-box volume here:
for a fixed scalar row, test the other scalar inputs
with their signs to estimate its unweighted absolute
sum. These signs have Euclidean norm at most sqrt(3)
in each link slot, so (7) and the polarized sup-norm
second derivative directly bound the row sum of one
factor by O(rho(S_1^2+S_2)). The same exponential
weight is at most exp(2 chi h_1) on a factor's read.
Summing the N_ov factors then gives O(beta(log b)^8).
The more conservative stated power 16 suffices for
all the comparisons below.

The block-tree gauge fixing of product Haar, followed by
relative translation of each free coordinate, preserves
product Haar on the non-tree links. On each good log ball the Haar density is proportional
to \((\sin|B|/|B|)^2\). Its negative-log radial and
tangential Hessian eigenvalues are positive and uniformly
bounded for \(|B|\le1/2\), the radial expression being
\(2(\csc^2|B|-|B|^{-2})\), and the tangential one
\(2(|B|^{-2}-\cot|B|/|B|)\). This contributes a bounded
nonnegative block-diagonal matrix, with a symmetric
three-by-three block per link. Combining all estimates
gives the weighted bound of (1). It also gives a second
spatial moment bound
\(\max_i\sum_j |H_{ij}|d(i,j)^2\le C\beta(\log b)^{20}\).

## 4. Local comparison and coercivity without global flattening

The size issue is that a macroscopic reference field can
have large link holonomies even when its plaquettes are
tiny. Use the local axial gauge of Section 2 on each
localization patch. For the path Hessian, first cut the
expanded row-square monomials and other atoms at total
source length
\[
                         T_0=\lceil20\sigma^{-1}\log b\rceil.
                                                               \tag{8}
\]
If the trial row slots were truncated individually, every
pair of total length at most \(T_0\) is still present.
From the weighted budgets the discarded *Hessian* row
is at most
\(O((\beta C_p^2+\beta C_p+\Lambda)\sigma^{-2}e^{-\sigma T_0/2})\).
The same bound holds for the tails at the actual flat
reference. Its order is \(o(\lambda_0)\).
The retained monomials have the same coefficients as
the flat source. Use the third derivative estimate from
Section 3 to compare the relative-chart Hessian at
\(\exp B_e\exp D_e\) to that at \(B=D=0\). The error
on a local quadratic form is bounded by its summed
third derivative majorant times \(O(u+R_g\delta)\).
All regular contributions, including omissions from
the trial, are handled by the \(O(M_R)\) absolute bound.

For the observation derivative compare with the exact
flat derivative \(P_0=DQ_e(1)\), whose norm is at most
\(S_P=24r+L\) by CM4. Use \(U_e(t)=\exp(t B_e)\exp(tD_e)\),
with simultaneous variations of the relative \(B_e\)
coordinates. The argument giving CM3 (12) applies with
a fixed multiplier of its \(S_2\) bound (doubled
occurrence count for the two exponentials). Thus
\(\|DQ_e-P_0\|_{\infty\to 2}=O(S_2(u+R_g\delta))\).
This uses the strict Min/Best margin along the local
interpolation too. A sufficient condition is (4) with
\(\delta+4u\) replaced by a fixed multiple of
\(u+R_g\delta\). At flat the identity data are retained.
The actual mismatch in (7) is bounded without a
large gauge coordinate displacement:
\[
 |c_e-Q_e|\le Lu+2568r^2(\delta+4u)=m_*,
\]
by the straight root path of the replica and CM3 (7).
For a vector supported in the local patch the total
observation Hessian difference is bounded in quadratic
form, per unit squared Euclidean norm, by
\[
 O\big(\rho N_{\rm ov}
       [S_2(S_1+S_P)(u+R_g\delta)+S_2m_*]\big).
\]
Here \(\|X\|_{\infty,\mathrm{read}(e)}^2\) is at most
the sum of squared coordinates in that read box, and
each coordinate is counted at most \(N_{\rm ov}\)
times. The adjoint rotations in the local lift are
orthogonal, so the lower bound (3) applies to the
resulting localized flat vectors.

Choose a square partition of unity \(\chi_\alpha\)
on fine link bases, supported in boxes of side
\(O(\ell)\), with
\(\ell=L\lceil(\log b)^{14}\rceil\).
It may be constructed as tensor products of the
one-dimensional piecewise sine/cosine interpolation
between adjacent equally spaced centers, on a periodic
grid with gaps comparable to \(\ell\). The comparison
also works for a smaller regulator by a single box if
it admits this axial gauge; otherwise the statement is
for fitting periods larger than the stated expanded
boxes. In particular a physical window at sufficiently
small native mesh meets the size requirement.
For \(d=d(i,j)\),
\(\sum_\alpha(\chi_\alpha(i)-\chi_\alpha(j))^2
 \le C d^2/\ell^2\).
Each localized vector sees a reference gauge box
whose coarse radius may be taken
\(R_g=C_1\lceil(\log b)^{14}\rceil\), by enlarging
for the retained length \(T_0\), the observation
radius \(h_1\) and fixed endpoint margins. The source
regular terms need no small-gauge comparison and
their full retained read sets must separately be good.

The buffer requirement is thus all read sets of
retained factors that can meet the free window,
and these additional polylogarithmic reference
gauge boxes. In particular, for the R552ayr2 trial
at 8202ce3e8 (separate branch), use its actual complete
finite interaction/read radius d_ref, which can grow as
exp(O(P^(1/3))) in native units, not merely polylogarithmically.
Enlarge for the kept radius
ceil(relaxation * log(2/threshold))+1, the Healthy
inspection layer of every retained regular/atom support,
the two endpoint observation reads, and the local axial
reference boxes. This is a sufficient buffer requirement;
conditional convexity does not require the trial's full
read radius itself to be a localization-box radius. Since \(R_g=O((\log b)^{14})\),
\[
 u+R_g\delta=b^{-1/2}P^{1/2}(\log b)^{O(1)}
            =o(P/b^{1/2}).
\]
The preceding local comparison errors have size
\(O(\beta(\log b)^{O(1)}(u+R_g\delta+m_*))
+O(M_R)+o(\lambda_0)=o(\lambda_0)\), with
constants independent of the number of localization
patches. The Haar term may be discarded in this
lower comparison. Each local form is at least
\((\lambda_0-o(\lambda_0))\|\chi_\alpha X\|^2\).

For any real symmetric Hessian the finite matrix identity
\[
 \sum_\alpha\langle\chi_\alpha X,H\chi_\alpha X\rangle
 =\langle X,HX\rangle
 -\frac12\sum_{i,j}H_{ij}X_iX_j
                    \sum_\alpha(\chi_\alpha(i)-\chi_\alpha(j))^2
\]
holds. The absolute error is bounded, using the second
spatial moment above and symmetry, by
\(C\beta(\log b)^{20}\ell^{-2}\|X\|^2=o(\lambda_0)\|X\|^2\).
Sum the local lower bounds using
\(\sum_\alpha\|\chi_\alpha X\|^2=\|X\|^2\).
Eventually the error is at most \(\lambda_0/2\).
This proves the coercivity in (1) on the entire free
window, including arbitrary fixed good exterior
values and any free-coordinate submatrix.

## 5. Trial repair, conditional use and review targets

R552as makes its finite-range gas share constant at
an unflagged anchor, and R552ay/R552az introduce an
additional repair penalty counted on flagged large
components. For (1) to describe the lower trial
posterior itself, all retained gas-share reads and
repair-penalty reads that could meet the free variables
must have no flags throughout the entire product
domain. In particular a repair threshold equal to
\(z\) is generally too small. A threshold
\(P^{3/4}/\sqrt b\) leaves room for the actual
\(z\)-witnesses after the polynomial logarithmic
chart enlargement and is strictly below \(\theta\)
eventually. Quantitatively the real product domain must
satisfy delta+4u<z_R as well as (4). With z=sqrt(P/b),
u=5200r^2 z and delta<=10300r^2 z from the subsequent
CM9 geometry, a sufficient repair margin is
P^(1/4)>31100r^2. Since r=O((log b)^2), the ratio tends
to infinity, but this can require extremely late stages.
The local gauge interpolation also needs the strict
Min/Best inequalities (4) after its stated enlargement,
and the comparison and localization errors in section 4
must be at most lambda_0/2 in total. These are eventual
conditions on the fixed actual schedule; no finite
numerical onset is asserted. The repair estimates with
this threshold and the enlarged read buffer must be
proved separately.
They cannot be replaced by an assertion of convexity
for an arbitrary bad configuration.

On a good conditional product domain the density is
smooth and uniformly log-concave, and the weighted
Hessian bound supplies the input to a weighted
Brascamp--Lieb or Helffer--Sjöstrand conditional
covariance estimate with convex Neumann boundary.
One still needs the event-reveal/entropy comparison
that transfers averaged conditional control to the
actual law. Equation (1) alone supplies no probability
of the good event or coarse split estimate.

Independent review targets are (i) the actual paid J
inequality and stage/gate compatibility; (ii) the
geometry of the product replica and local axial gauge,
including the exact forest; (iii) the occurrence
counts in the weighted Hessian norms, particularly
row-square truncations and chart differentiated
observation factor; (iv) the localization step and
required complete good read buffer; (v) the use in
the repaired finite-range trial versus the signed
gas. This packet does not modify any source or
establish the requested Wilson continuum mass gap.
