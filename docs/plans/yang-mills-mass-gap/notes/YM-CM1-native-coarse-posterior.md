# YM-CM1. Native coarse density, exact-cover obstruction, and posterior influence

## Result and status

Source audit and conditional paper deductions for the same November native
output law used in R552ak/al/an. The dependence is R552an at
`63cb0df73`, with R552ak at `b703bd182`. November source statements
refer to `c1bb5a5566b2bad9d593980d470439f815895317` under `lean/YM`.

The actual native density is positive and includes the clipped path action,
masked regular activities and the entire forced exact-cover gas. Its
absolute activity localization bounds do not supply localization of the
logarithm of that gas. An explicit abstract admissible represented
density demonstrates the missing implication. This example is not a
selected history or a counterexample to the ordinary Wilson theory.

For the actual native output law there is a separate way to pay
R552an (5). An exponential off-diagonal bound on the covariance of
two last-step scores, conditional on the **entire** native output field,
suffices under an explicit growth condition on its prefactor and rate.
The source gives the basic identity and global boundedness of each score
through the kernel formula, but no spatial decay of that fully observed
posterior covariance has been located in the relevant producer data.
The weak block variance premise of R552an (10) remains separate.
No Lean replay, model calls or measurements. New paper deductions need
independent-family review.

## 1. Exact ordinary marginal

Write \(R=H.rep(N,p,k)\), where \(H\) is the path of the **same**
Album family as in R552ak. `FullVolume/Shroud/Clan.lean:30–50`
constructs that family with history `H` and the actual Album
records. `FullVolume/Dusk/Cargo.lean:39–48,70` supplies the
family-specific `Mauve` and extraction package. Its density is
not a bare Wilson action at the fitted scalar beta. The representative
is defined in `RG/History.lean:155–174`. The `Selected` contract
(`RG/History.lean:204–240`) fixes the ordinary bare fine start, the
iterated unnormalized density push, the coupling band, the terminal
coarse scalar and the common partition identity. Hence for \(k<N\)
\[
  d\nu_{k,N,p}(V)=q_k(V)\,d\mu_k(V),\qquad
  q_k(V)=R.eval(V)/Z_{N,p},                                      \tag{1}
\]
with \(\mu_k\) probability product Haar at level \(k\).
Here \(Z_{N,p}\) is the original fine bare Wilson partition, not
the partition of an auxiliary coarse model. The push is precisely
`StepData.push`, `RG/Block.lean:63–74`, and preserves the
partition because the kernel is normalized (`Block.lean:192–203`).
This also directly verifies the same-run readout in
`Integration/ActualRunCoarseReadout.lean:23–29,50–89` (that file
states its version for a Run family).

Strict positivity is a consequence of the positive push and the
positive fine density. It also occurs as `bright` in
`Extra/SOURCE_HISTORIES/Offsets.lean:38–52`, or
`chosen_positive` in `Next/MULTISOURCE/Determined.lean:52–64`.
The action up to an additive scalar is therefore
\[
  {\cal S}_k(V) =
        R.path.inChannels(R.clip,R.p,R.beta,V)
       +R.activities.additive(R.p,V)
       -\log R.activities.gas(R.p,V).                            \tag{2}
\]
The sign of an individual forced payload need not be positive.
The positivity of the total physical gas follows from (1)–(2).

### What the local action actually contains

In each signed orientation the path part is \(\beta\) times the sum
of a clipped direct plaquette term, the gated row-square, the cubic
and quartic atom series, plus the separately weighted quadratic loop
series. See `RG/PathActions.lean:197–229`. The transported curvature
slots and their true path support and chord bound are in lines 24–48;
the atoms and absolute length-weighted magnitude in lines 71–122.
The orientation average is of the whole exponent. The following
are uniform-in-\(N,p\) *fixed-level* tail estimates from its
`Bounds` (lines 160–172).

* Write \(\sigma\) for the positive width, \(C\) for the row/cubic/
  quartic budget, \(\Lambda\) for the loop budget. Each row has norm
  at most \(2C\); dropping slots of length \(>r\) gives a tail at
  most \(2C e^{-\sigma r}\). The resulting error in half its squared
  norm is at most \(4C^2e^{-\sigma r}\), since both full and truncated
  norms are at most \(2C\).
* The gate `kept` only reads plaquettes of base distance at most
  \(r_{\mathrm{keep}}=\lceil c.relaxation\log(2/t)\rceil+1\)
  from its anchor, where \(t=R.p.threshold>0\). For a farther
  plaquette the right side in `kept` is at least 2, so the
  chord bound makes that condition automatic. Include its final
  plaquette vertices in the support. Its test may be discontinuous
  across the threshold.
* At one anchor, the absolute tail from atoms of total path length
  \(>r\) is at most \(2^j C_j e^{-\sigma r}\) for degree \(j\)
  and the corresponding budget \(C_j\). This follows from
  `Atom.placed_bound` and the length-weighted mass. Flag
  inspection adds one plaquette layer
  (`RG/Masks.lean:85–111`). The coarse scalar is bounded by
  \(2\widehat\beta_k\) in the `Conv` band, so these tails also
  control the weighted principal terms at each fixed level.
  Reflections and translations of their supports preserve diameter.

For regular and forced activities, `RG/Activities.lean:98–111`
bounds an absolute sum over regular anchors and forced support
incidences, paid by \(\exp(\kappa\,\mathrm{coverNumber}(B,X))\),
where \(\kappa=R.p.supportExponent>0\)
(`RG/Masks.lean:145–149`). The connected-union condition
in `Lattice/Support.lean:49–74` is important. A connected union
of \(h\) balls of radius \(B\), with nearest-neighbor edges of
max-distance 1, has diameter at most \((2B+1)h-1\):
the graph of ball centers with distance at most \(2B+1\) is
connected, and at most \(h-1\) center steps suffice. This remains
an upper bound in the toroidal distance. Thus individual
regular/forced payloads have diameter tails controlled by
\(\exp[-\kappa r/(2B+1)]\) up to the fixed flag-inspection
margins. In the regular case the anchor lies in the support.
The per-anchor bound on \(\sum_{\operatorname{diam} X>r} b_X\)
is at most \(\delta \exp[-\kappa r/(2B+1)]\); for forced
addresses containing a specified site use \(w\) in place of
\(\delta\). The masked regular value is bounded by \(b_X\)
using the empty derivative list in
`RG/Masks.lean:165–167`. These are localization estimates
on the individual activities.

The total forced gas is instead the sum of products of disjoint
supports with union of inventories **exactly** the flag set,
`RG/Activities.lean:113–146`. It equals 1 if the flag set is
empty. If the flag set is nonempty, the empty family is not an
admissible term. `RG/ActivityBounds.lean:50–63` proves an absolute
dominating series, not a lower relative bound on the gas of a
specified flag pattern. Individual K payloads are real and
may be signed. The exact gas can therefore have very large
negative logarithm, and a small absolute change in an
individual payload need not be a small change in the action (2).

## 2. Exact-cover gas obstruction in the abstract source format

This control uses the actual SU(2) flags and abstract
`Rep.Lawful` contracts, including symmetry and pointwise
payload support. It makes no assertion about `History.Selected`,
which adds the exact push relationship and other constraints.

On a sufficiently large periodic lattice choose two positive links
at an arbitrarily large, nonwrapping separation. Each single-link
defect, with all other links set to the identity, flags one
connected finite set of sites \(A\) or \(B'\), precisely the
union of vertices of plaquettes containing that link. Take the
distance large enough that those flag clusters are truly disjoint
and no plaquette meets both. Choose a fixed \(t<z<2\), possible
since the threshold \(t\le1\). The chord of a single-link
SU(2) holonomy can take values below and above \(z\) while
remaining strictly above \(t\). Let
\[
 \sigma_A(V)=
 \begin{cases}
 1,&\max_{P:\,\mathrm{touched}(P)\subset A}
                      \mathrm{chord}(V_P)>z,\\
 -1,&\text{otherwise}.
 \end{cases}
\]
Define \(\sigma_{B'}\) similarly. Both are invariant functions
of links with endpoints in their respective cluster. At the
four two-defect configurations specifying the two chord values
independently, the complete flag inventory remains \(A\cup B'\),
while the two \(\sigma\)'s independently take either sign.
The flags and `touched` conventions are
`RG/Masks.lean:30–46`. The chord range \([0,2]\) is
`Gauge/MatrixGroup.lean:115–145` and for fundamental SU(2)
every chord in that interval occurs.

Choose one connected support \(S\) covering \(A\cup B'\) and a
connecting path, and take inventory \(A\cup B'\), with a true
extra test. Give the corresponding forced address the value
\[
 K(V)=\epsilon\,{\bf1}_{S\cap\mathrm{flags}(V)=A\cup B'}
                        e^{J\sigma_A(V)\sigma_{B'}(V)},\quad J>0. \tag{3}
\]
This is measurable, gauge invariant, and uses only internal links
of \(S\) and its flags. It satisfies `ForcedFamily.reads`,
`reads_test` and `permit` in `RG/Activities.lean:77–84\).
Include a full finite signed-affine orbit of this address,
including jointly transported payloads, with equal weight
\(\epsilon\). The orbit can be indexed by the symmetry group
itself, allowing repeated addresses with distinct indices.
For every site include an additional singleton support and
inventory \(\{x\}\) with payload
\(\eta\,{\bf1}_{x\in\mathrm{flags}(V)}\) and true extra test.
All these singleton payloads obey the same read discipline.
Include countably many zero repetitions of singleton addresses
for the required countable indexing and permute labels by the
signed-affine action, using the transported labels and zero
padding for the full `Moves` condition (lines 86–96).
The regular family can consist of equivariantly indexed zero
payloads on singleton supports. Take the path data with
zero rows and zero atom coefficients, and a clip with direct
coefficient 1, linear coefficient strictly between 0 and
\(1/16\) and positive relaxation. This meets
`PathData.Bounds.metric`, all other path bounds, and the
normalized zero-momentum condition in
`RG/PathActions.lean:148–172\). Its only nonzero principal
action is a local clipped direct plaquette term.

Any positive absolute cap \(w\) for forced activities holds:
choose \(\epsilon>0\) with
\[
 \epsilon\, e^J\,|\mathrm{orbit}|\,
       e^{\kappa\,\mathrm{coverNumber}(B,S)} \le w/2
\]
and then choose \(\eta>0\) so small that
\(\eta e^\kappa\le w/2\). Symmetry preserves the cover number.
The other activity caps are immediate. All terms are positive
on their eligibility sets, and the singleton collection covers
every flag pattern, so the gas is strictly positive everywhere
(and 1 in the all-good pattern).

At the four two-defect configurations all long orbit labels
that can occur have inventory exactly \(A\cup B'\): their
inventory cardinal is the cardinal of that set. A symmetry
preserving that union must preserve or exchange its two
connected components. The product of the two \(\sigma\)'s
is unchanged, so all such eligible copies equal the same value
in (3). Each such copy covers the entire inventory and cannot
occur alongside another nonempty inventory. The remaining
admissible family is the singleton cover. Thus, with
\(s,t'\in\{-1,1\}\) the two independently chosen signs and
\(M\ge1\) the number of long orbit copies with this inventory,
\[
   G_{s,t'}=\eta^{|A|+|B'|}+M\epsilon e^{Jst'}.
\]
The mixed logarithmic difference is
\[
 \log G_{++}+\log G_{--}-\log G_{+-}-\log G_{-+}
       =2\log\frac{r+e^J}{r+e^{-J}},\qquad
         r=\eta^{|A|+|B'|}/(M\epsilon).
\]
Choose \(\eta\) small enough also to give \(r\le1\). The ratio
is at least \(e^J\), so the mixed difference is at least \(2J\),
independent of the endpoint separation and despite arbitrarily
small absolute activity budgets. The direct plaquette action
has zero mixed difference on these separated single-link
changes, and the same lower bound in magnitude holds for the
logarithm of the full represented density. This supplies a
pointwise obstruction to inferring a uniform exponentially
local log interaction norm from the absolute activity caps,
even with exact-cover eligibility, strict positivity and
gauge and signed-affine symmetry.

The example is not a native coarse push. In particular the
actual push has extra smoothness and the quantitative single-link
likelihood controls below. Those facts preclude treating an
arbitrary abstract lawful representation as the selected Wilson
history.

## 3. Last-step score identity for the actual output

Return to (1), with \(k<N\). Let
\(\rho=\beta(N,p,k+1)\,\mathrm{kernel.penalty}>0\).
By the `Conv` band in `RG/History.lean:209\), there is a
bound \(\rho^*_k\) uniform in \(N,p\) at fixed \(k\).
Let the hidden variable \(D\) consist of the actual preceding
field \(Y_{k+1}\) and all its last-step frame and predictor
tags, sampled with their actual preceding-field-dependent
probabilities. Then conditional on \(D\) the output bonds are
independent. Its \(e\)-th output density is
\[
  p_e(V_e\mid D)=
       \exp\big(\rho\,\tau(V_e P_e(D)^{-1})\big)/Z_\rho,\qquad
   \tau(g)=\operatorname{ReTr}(g)/2,
\]
where \(P_e\) is the selected prediction. This is exactly
`RG/Block.lean:39–67,118–131,141–150`, with the constant
\(e^{-\rho}\) canceled from each bond density by normalization.
In formulas below \(Z_\rho=\int e^{\rho\tau(g)}dg\).
The marginal is the probability mixture of these products,
with the actual law of \(D\). For any two full outputs \(V,W\)
differing on only the bond \(e\), the probability mixture
preserves the pointwise likelihood ratio bound
\[
          e^{-2\rho}\le q_k(V)/q_k(W)\le e^{2\rho}.               \tag{4}
\]
No total-volume ratio enters (4).

For unit pure imaginary quaternion \(X\) define the directional
score, using the left-multiplication variation,
\[
  S_e(X;D,V)=\rho\,\tau\big(X V_e P_e(D)^{-1}\big).
\]
Here \(\tau\) is extended linearly to the matrix entry in the
derivative. Its absolute value is at most \(\rho\), since
\(X\) has unit operator norm and the other factors are unitary.
Writing \(\ell(V)=\log q_k(V)\), for distinct bonds \(e\ne f\)
and unit tangent generators \(X,Y\),
\[
 \begin{split}
 \partial_{e,X}\ell(V)&=\mathbb E[S_e(X;D,V)\mid V],\\
 \partial_{f,Y}\partial_{e,X}\ell(V)
      &=\operatorname{Cov}(S_e(X;D,V),S_f(Y;D,V)\mid V).
                                                                    \tag{5}
 \end{split}
\]
All output coordinates are conditioned in (5). At finite regulator,
the output dependence of each summand in the kernel is the product
of smooth positive exponentials, with bounded derivatives on the
compact group. The tag probabilities and the preceding distribution
are independent of the output differentiation. Differentiating
the ratio under the mixture proves both identities; the derivatives
of the tag decisions themselves never enter. This also proves
smoothness of the actual positive output density, even if its
represented pieces are masked individually. The mixed derivative
has uniform bound \((\rho_k^*)^2\) by the variance bound on the two
real scores. This bound contains no separation decay.

## 4. From fully observed posterior scores to R552an (5)

Index the coarse product coordinates by positive links, grouped in
four link variables at the same base site as one cell. Use the
periodic max-distance between base sites. Suppose there exist
\(A_k\ge0\) and \(\alpha_k>0\), uniform in the retained cutoffs
and fitting periods, such that for **all** full outputs \(V\),
distinct links \(e,f\), and unit generators \(X,Y\),
\[
 |\operatorname{Cov}(S_e(X;D,V),S_f(Y;D,V)\mid V)|
       \le A_k e^{-\alpha_k d(\mathrm{base}(e),\mathrm{base}(f))}.
                                                                    \tag{6}
\]
This is an additional fully conditioned posterior estimate, not
supplied by (5). The following establishes a sufficient growth
condition for the normalized cube-influence sum in R552an.

Let the cube \(V_y\) include the cells at a given base \(y\) and
their translates over a side \(n\) integer cube. Fix two exteriors
whose values differ only on cells of \(V_x\setminus V_y\), say
\(u,u'\), and two assignments \(a,a'\) in \(V_y\). Interpolate
independently from \(a\) to \(a'\) and from \(u\) to \(u'\),
along simultaneous shortest SU(2) geodesics for the changing
links, with time parameters in \([0,1]\). Their generator norms
are at most \(\pi\). The mixed derivative of \(\ell\) along the
two paths is the sum over distinct links in the disjoint index
sets of these generator-weighted mixed scores. All intermediate
outputs are still full configurations. Two applications of the
fundamental theorem of calculus and (6) give
\[
 |\ell(a,u)-\ell(a',u)-\ell(a,u')+\ell(a',u')|
 \le D_{y,x}:=\pi^2 A_k\!
       \sum_{e\in V_y,\ f\in V_x\setminus V_y}
          e^{-\alpha_k d(\mathrm{base}(e),\mathrm{base}(f))}.     \tag{7}
\]
In link sums we identify the cubes with their link coordinates.
The argument includes overlap of the cubes, since only exterior
links of \(V_x\) can change the conditioning law of \(V_y\).

The conditional law of \(a\) at exterior \(u\) is proportional
to \(e^{\ell(a,u)}\) against Haar on \(V_y\). Let
\(H(a)=\ell(a,u')-\ell(a,u)\), whose oscillation is at most
\(D_{y,x}\). Interpolate the normalized conditional laws with
density proportional to \(e^{\ell(a,u)+sH(a)}\).
The derivative of any event probability is
\(\operatorname{Cov}_s({\bf1}_E,H)\). Since indicator variance
is at most \(1/4\) and \(\operatorname{Var}(H)\le D_{y,x}^2/4\),
the absolute derivative is at most \(D_{y,x}/4\).
Integration and the supremum over events therefore give the
uniform coupling cost
\[
 c_{y,x}\le \min(1,D_{y,x}/4).                                  \tag{8}
\]
Equation (8) bounds precisely the total variation sensitivity
of R552an, including arbitrary exterior values.

For cube bases at least \(3n\) apart, the distance of any base
cells from opposite cubes is at least \(d(x,y)-n\), by the
triangle inequality and the diameter of the difference of the
two equal oriented offset cubes. Periodization preserves this
lower bound. Each cube contains at most \(4n^4\) positive links,
so in these far shells
\[
 c_{y,x}\le
   \min\{1,\ 4\pi^2 A_k n^8 e^{-\alpha_k(d(x,y)-n)}\}.            \tag{9}
\]
The factor \(n^8\) pays both entire cube link sets. At zero
exterior difference \(c_{y,x}=0\) and at all close bases use
\(c_{y,x}\le1\).

Let \(\zeta>0\) be the desired exponential weight exponent
(not the source marker scale). There are at most \((6n+1)^4\)
bases of distance \(<3n\); the normalized close-base sum is
at most \(7^4e^{3\zeta}\) for \(n\ge1\). The normalized
number of bases in a shell \(mn\le d(x,y)<(m+1)n\) is at
most \((2m+3)^4\). A finite torus can only reduce these
counts. Summing (9) for \(m\ge3\) gives
\[
 \begin{split}
 n^{-4}\sup_y\sum_x c_{y,x}e^{\zeta d(x,y)/n}
 &\le 7^4e^{3\zeta}
   +4\pi^2 A_k n^8\!\sum_{m\ge3}(2m+3)^4
                 e^{-\alpha_k n(m-1)+\zeta(m+1)}\\
 &\le 7^4e^{3\zeta}+4\pi^2 e^{4\zeta} C_0
                  n^8 A_k e^{-2\alpha_k n},                    \tag{10}\\
 C_0&=\sum_{j\ge0}(2j+9)^4e^{-j}<\infty ,
 \end{split}
\]
provided \(\alpha_k n\ge\zeta+1\). The second estimate shifts
the shell index \(m=j+3\).
Thus (6) is sufficient for R552an (5) whenever the chosen cube
sizes \(n_k a_k\) are uniformly bounded above and below by
positive physical lengths and
\[
 \alpha_k n_k\ge\zeta+1,\qquad
       \sup_k n_k^8 A_k e^{-2\alpha_k n_k}<\infty .               \tag{11}
\]
For a common nonzero lattice decay exponent and a polynomial
prefactor in \(n_k\), (11) holds. A rate merely of order \(a_k\)
with a nonvanishing prefactor need not suffice via this bound.
The source's unconditional score bound without spatial decay
also does not suffice. Equations (6)–(11) require only the full
conditioned posterior, including all native frame tags, for
arbitrary full outputs. They do not call for a posterior with
missing cube interiors.

The variance/energy premise R552an (10) is still required to
turn this influence result into the desired common physical
covariance rate. If a different theorem gives that rate for
the actual masked approximants directly, R552an (1)–(4)
already give the needed spectral reduction.

## 5. Other source predicates that might look like native mixing

Several seemingly relevant statements have other precise content.

* `RG/Bounded.lean:3–5,100–114` explicitly states bounded
  measurable finite-step envelopes, not uniformity over periods.
  `Vac/Treasury.lean:28–58` supplies an extensive bill and
  denominator comparison rather than a spatial covariance bound.
* `Integration/ActualRunWholeAction.lean:23–42,87–108`
  identifies the exact rendered model plus beta discrepancy,
  every residual regular term, and the retained logarithm of
  the covered gas, conditional on its `Coin`. Its opening
  comments explicitly state that smallness of the residual is
  not assumed. `ActualRunCoarseReadout.lean:91–107`
  retains that entire expression in the normalized integral.
* `Integration/OriginalMarkedRunAction.lean:39–48,97–100`
  keeps the original path and gas and factors an omitted
  additive action. `Integration/OriginalMarkedRunCovariance.lean:116–153`
  proves the exact normalized tilt discrepancy
  \(\operatorname{Cov}_{\mathrm{keep}}(f,w)/
  \mathbb E_{\mathrm{keep}}w\), with the omitted-action
  exponential \(w\). This is a covariance identity, not
  a spatial estimate, and \(w\) can be extensive.
* The covariance identification in
  `Integration/OriginalMarkedHeatCovariance.lean:60–71`
  concerns a free Gaussian tree inverse at the origin conditional
  on forest and tags. `Integration/NativePaidCovarianceRows.lean:49–60`
  prices its full fine-coordinate row. These are not covariance
  inequalities for observables in (1).
* `RGComparison/Core16/Silk/Wages.lean:55–60` bounds
  `nth j (gap P w u)`, the finite set of coefficients of a
  formal series for prescribed `Good` shelf and steady planet
  data. It does not give an actual native Gibbs expectation.
  `Integration/WilsonThermometerWeakMixedCapture.lean:50–91`
  gives a `Served` joint marked-coefficient representation
  with support and price bounds. Its clustering term in the
  introduction does not denote a connected expectation estimate.
  `Extra/MULTISOURCE_TRAJECTORIES/Localization.lean:6–12`
  explicitly distinguishes exact coefficient localization from
  uniform cluster decay.

At level 0, the scalar equals the schedule `bar` by
`History.Selected.reaches`. Since \(a_0=1\) and scale 0 equals
0 (`Lattice/Scale.lean:92–115`), `Calendar.Fits.delayed`
(`RG/History.lean:98`) forces \(\mathrm{bar}>1\).
No high-temperature premise on the represented coarse law is
supplied by that scalar. The coarse action is also not just a
bare plaquette Wilson action.

## 6. Why a still coarser output requires additional estimates

For a level \(j<k\), conditioning observations \(h_x(Y_k)\) and
\(h_y(Y_k)\) on the yet coarser output gives the exact identity
\[
 \operatorname{Cov}(h_x,h_y)=
 \operatorname{Cov}\big(\mathbb E[h_x\mid Y_j],
                        \mathbb E[h_y\mid Y_j]\big)
   +\mathbb E\,\operatorname{Cov}(h_x,h_y\mid Y_j).
\]
A one-way native Markov kernel with local forward dependence
does not make the inverse conditional means local or the
conditional covariance small. There is an elementary stochastic
control even with strictly positive local noise. On a finite torus
let \(A_x\) be iid fair signs, let \(Z\) be an independent common
fair sign, and given \(Z\) let \(B_x\) independently equal
\(Z\) times a sign with mean \(c\in(0,1)\). The fine site
variables \((A_x,B_x)\) have strictly positive joint probability
on the full finite product. Output one sign at each site by
a positive noisy copy of \(A_x\) with probability of faithful
copy strictly between \(1/2\) and 1. The coarse outputs are iid
fair signs, but the fine \(B_x\) have covariance \(c^2\) at
every nonzero separation. This is a control on the inference
from forward locality and positive noise to backward mixing,
not a model of the November producer.

A usable coarser-view route therefore needs a quantitative
conditional reconstruction/forgetting bound in addition to
mixing of the coarser marginal. A mixture with independent
positive noise does not eliminate distant hidden correlations
by itself. R552an's direct route on increasing fixed native
levels avoids that inverse inference, at the price of
establishing the actual posterior decay and weak block variance
estimates at those levels. Neither source locality alone nor
the arguments above establish those premises.
