# YM-W5s — Native-word clipping with a reflected higher absolute power

## Result (conditional paper extension)

The local weak Poincare route of W5 can be applied to the dense native
positive-time words without constructing continuum limits of their bounded
clippings. A higher reflected absolute-power estimate at each unshifted
word and one fixed translate suffices. A direct correlation estimate
has rate \(m(p-1)/p\) if the corresponding power is \(p>1\). A spectral
edge argument recovers the full W5 rate \(m\), even when the available
power \(p>1\) depends on the word. The statement is conditional on the
ordinary Wilson weak inequality and its vanishing local defect, the
higher reflected estimate, and the actual returned native Gram data.

## 1. Common finite-cutoff forms

Fix a returned native chamber with the word and pairing hypotheses
of YM-R152 and YM-R152s, on ordinary finite Wilson tori with nonnegative
couplings. The relevant common cutoff form, for bounded gauge-invariant
functions of links in the strict positive half, is
\[
 (A,B)_\alpha=\mu_\alpha((\bar A\circ\vartheta) B),
 \qquad \|A\|_\alpha=(A,A)_\alpha^{1/2}.
\]
Here \(\alpha\) denotes the actual mesh and period pair. Its reflection
plane is the time-zero site plane and the side in lattice units is even.
The source provides reflection positivity on this full bounded
strict-interior class (see section 4). It includes both native words,
which are continuous and bounded at each fixed regulator, and their
continuous radial clippings and differences. A common finite regulator
is necessary for Cauchy--Schwarz on arbitrary pairs of these functions.

Fix a native positive-time word \(F_\alpha\), with plant f in the
limiting chamber, and a fixed physical shift \(s>0\). Positive time
translations are exact integer lattice translations approximating
the stated physical shifts. The shifted supports lie strictly inside
the positive half for sufficiently large returned periods and fine
meshes, at each fixed s and delay t. In the following identities
\(\tau_s,\tau_t\) denote these lattice translations at cutoff \(\alpha\),
and \(\tau_{2t}\) means two applications of the same lattice shift.
The resulting rounded physical displacement tends to \(2t\).

Let
\[
 G_\alpha=(1-\tau_s)F_\alpha,\qquad g=(1-e^{-sH})f .
\]
The finite expectation of \(G_\alpha\) is exactly zero on each common
cutoff by translation invariance. The native separated Gram limits give
\[
 C(t):=\lim_\alpha(G_\alpha,\tau_t G_\alpha)_\alpha
       =(g,e^{-tH}g),\qquad t\ge0 .
\]
The finite form is symmetric with respect to translation in the sense
\((A,\tau_tB)_\alpha=(\tau_tA,B)_\alpha\). This is the identity
\(\vartheta\tau_t=\tau_{-t}\vartheta\) combined with invariance
under \(\tau_t\). In particular
\(\|\tau_tG_\alpha\|_\alpha^2=(G_\alpha,\tau_{2t}G_\alpha)_\alpha\).
No finite torus translation contraction is asserted. Instead, the
returned native norm converges to \(\sqrt{C(2t)}\), and the limiting
semigroup is a self-adjoint contraction with positive energy.

## 2. Absolute-power premise and clipping

For the two words \(F_\alpha\) and \(\tau_sF_\alpha\) assume, for some
\(p>1\), that the following returned upper limits are finite:
\[
 Q_p(A)=\limsup_\alpha
   \mu_\alpha\bigl(|A\circ\vartheta|^p |A|^p\bigr).
 \tag{1}
\]
The upper limits refer to the same native ordered filter as the Gram
limits and the weak-Poincare input, with the mesh limit before the outer
period limit. The constants may depend on the word and its fixed shift.
No moment estimate uniform over all delay translates is required.
There is no claim of a uniform ordinary unreflected \(L^{2p}\) norm,
which would be a sufficient but stronger input.

Clip radially at height \(M>0\) by
\[
 c_M(z)=z\min(1,M/|z|),\qquad c_M(0)=0 .
\]
Write \(F_{\alpha,M}=c_M(F_\alpha)\) and
\(G_{\alpha,M}=(1-\tau_s)F_{\alpha,M}\). These are continuous local
gauge-invariant functions. The latter has exact finite mean zero and
supremum norm at most \(2M\). Clipping commutes with translation.
For \(D_{\alpha,M}=G_\alpha-G_{\alpha,M}\),
the pointwise bound
\[
 |A-c_M(A)|\le M^{-(p-1)}|A|^p
\]
and the common reflection form give
\[
 \begin{split}
 \limsup_\alpha\|D_{\alpha,M}\|_\alpha
 &\le K M^{-(p-1)},\\
 K&=Q_p(F)^{1/2}+Q_p(\tau_sF)^{1/2}.
 \end{split}                                                     \tag{2}
\]
This uses the triangle inequality for the common positive semidefinite
reflection form, which follows from Cauchy--Schwarz there. The
absolute-power estimate supplies the uniform bound for the two
unshifted clipping errors in this expression.

Let \(m=16\omega/(625e^2\ell_+)>0\) be the W5 rate. Assume W5's local
weak estimate and upper-limit hypothesis hold on these same returned
tori, with \(\ell_-\le n_\alpha a_\alpha\le\ell_+\). The covariance
bound of W5 (5)--(6), applied to the reflection and translated pair of
the mean-zero \(G_{\alpha,M}\), gives
\[
 \limsup_\alpha |(G_{\alpha,M},\tau_tG_{\alpha,M})_\alpha|
 \le A M^2(1+t)e^{-mt}=:X_M(t) .                                  \tag{3}
\]
The constant A depends on the physical support and s, not M or t.
Increase A at bounded separations if necessary using the uniform
supremum bound. The real and imaginary parts give the complex case.
The cutoff and period limits are taken at each fixed M and t, so the
vanishing W5 defect times the bounded physical support factor suffices.
There is no use of a limit of the clipped observables themselves.
By the finite translation identity and positivity,
\[
 \limsup_\alpha\|\tau_tG_{\alpha,M}\|_\alpha^2\le X_M(2t).
 \tag{4}
\]

## 3. Correlation comparison and full spectral exclusion

Expand the difference between the native and clipped correlations in
the same cutoff form:
\[
 \begin{split}
 (G_\alpha,\tau_tG_\alpha)_\alpha
  -(G_{\alpha,M},\tau_tG_{\alpha,M})_\alpha
  &=(D_{\alpha,M},\tau_tG_\alpha)_\alpha\\
  &\quad+(\tau_tG_{\alpha,M},D_{\alpha,M})_\alpha .
 \end{split}
\]
Cauchy--Schwarz, (2)--(4) and the native Gram limit yield for every M,t
\[
 0\le C(t)\le X_M(t)+K M^{-(p-1)}
                   \bigl(\sqrt{C(2t)}+\sqrt{X_M(2t)}\bigr).
 \tag{5}
\]
This is the reason for retaining the shifted clipped norm from the
bounded decay estimate instead of bounding it by M. Only the reflected
higher moment of \(F\) and its one fixed translate entered.

For a direct pointwise estimate use \(C(2t)\le C(t)\). Applying
Young to each of the last two terms of (5) gives
\[
 C(t)\le 2X_M(t)+2K^2M^{-2(p-1)}+X_M(2t).
 \tag{6}
\]
Choose \(M=[(1+t)e^{-mt}]^{-1/(2p)}\) at sufficiently large t,
and increase M to at least one for all t. This proves a bound by
a constant times
\[
 (1+t)^{(p-1)/p}e^{-m(p-1)t/p}.
 \tag{7}
\]
The choices of M as functions of the final physical delay in (6)
are made after taking the returned limits at that delay, which
preserves the use of fixed bounded observables in (3).

There is a stronger spectral implication. If \(g\ne0\), let
\(b_g\) be the infimum of the support of its finite positive spectral
measure for H. Then \(\sqrt{C(2t)}\le\|g\|e^{-b_gt}\). Suppose
\(b_g<m\), and use (5) with
\[
 M=e^{ct},\qquad c=(m-b_g)/(p+1)>0 .
\]
The first two terms on the right have the common decay exponent
\[
 m-2c=b_g+(p-1)c>b_g .
\]
The last term has decay exponent \(m-(2-p)c\), exceeding the first
by \(pc>0\). The polynomial factors in (3) do not change these
exponents. Thus for some \(b'>b_g\), \(C(t)\le C'e^{-b't}\) at
sufficiently large t. This contradicts the positive mass of the
spectral measure on some interval \([b_g,b'')\) with \(b''<b'\).
Consequently \(b_g\ge m\). This uses only \(p>1\) for each
individual word, with no common lower bound on \(p-1\) across the
core.

The closed range of \(1-e^{-sH}\) after taking closure is
\((\ker H)^\perp\). A bounded operator takes the dense span of
native plants to a set dense in the closure of its range. Therefore
the spectral projection of \((0,m)\), which kills each of the
filtered plants by the argument, vanishes on the entire chamber.
The filter itself annihilates the whole zero-energy subspace.
Simplicity of that subspace is a separate hypothesis or source
conclusion on the particular attached chamber. A mixture of
phases is not made into a single-vacuum theory by this filter.
To transfer the band assertion to the physical action use the
same attached chamber and common witnesses as in the preceding
native-attachment reductions. No assertion is made about a
different return. A nontrivial positive-energy spectrum is still
needed for a mass-gap assertion.

## 4. What the November source gives

All citations in this section refer to
OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/.

* The common finite reflection form is available.
  YM/Cells/Cut.lean:40–62 defines the site and link cuts and their
  reflected maps. Lines 109–117 define the local bounded interior
  class and positivity for every such function, with PSD families
  obtained by taking finite sums. YM/Cells/Certificate.lean:14–24
  obtains positivity and the chessboard inequality at nonnegative
  beta. YM/Cells/Packing.lean:76–79 supplies the Seam for the actual
  selected Wilson family. The positive half can be chosen after
  fixing the finite list of strictly interior supports. The
  cutoff function need not be a submitted native token to use
  this positivity. YM/Source/Construction.lean:105–114 gives
  gauge invariance, locality and continuity of the literal
  cylinder. The public source's
  YangMills/WilsonProof/NativeSupport/IssuedRuns/FinalWilsonData.lean:35–60
  supplies exact translation and the eventually correct time
  reflection adjoint. These are sufficient for the finite identities.
* The separated signed Gram limits are available on the retained
  witness. YangMills/WilsonLattice.lean:54–56 defines finiteMoment
  as the integral of the product of the token insertions.
  YangMills/FiniteVolume.lean:16–18,33–42 restricts the point
  return to separated configurations in the period patch.
  The NativeSupport/IssuedBridge/OriginalPointReturns.lean
  under YangMills/WilsonProof gives the fixed-period and outer
  point statements at lines 19–39,41–62 and 64–82.
  These identify the ordinary native Gram meant above, but the
  restrictions exclude coinciding repeated insertions.
* The strongest source bound I located for all native tokens
  is FullVolume.FixedBounds in YM/FullVolume/Discrete.lean:48–52.
  At no differences it bounds the norm of a signed word integral,
  at all sufficiently fine N, all periods, and mutually
  separated anchors. YM/FullVolume/Cohort.lean:33–40 defines
  word and spaceout explicitly, and lines 68–69 state the
  corresponding financed bound. YM/FullVolume/Literal.lean:42–62
  obtains FixedBounds for the actual run. It neither bounds
  the integral of the absolute product nor allows the coincident
  repeated anchors required by \(|F|^p\) on each half.
* The funded root estimate underlying that bound also has the
  norm outside a signed integral. YM/Cells/Tiling.lean:220–227
  defines copies and rootTest; YM/Cells/Embedded.lean:25–38
  uses chessboard planting. YM/Extraction/Center.lean:21–23,36–40
  defines the centeredBudget and Wcmain condition for the
  normalized token, with a physical reference-scale price.
  YM/FullVolume/Rent.lean:19–28,120–128 defines Affords,
  Funded and the primary financing at that price. This is useful
  for signed separated products and their derivatives together
  with the original root inequality. An absolute power
  \(|F|^p\) is a different cutoff function. The displayed
  financing does not supply its root bound. The same distinction
  applies to the heterogeneous chessboard at
  YM/Integration/WilsonThermalReplicaChessboard.lean:27–59,
  which requires the full individual replicated integrals as
  inputs.
* The fixed-regulator integrability and basis estimates also do
  not give (1). YM/Extraction/LatticeFamily.lean:26–34 obtains
  integrability by continuity at the particular finite regulator.
  YM/Source/Construction.lean:54–60 and YM/RG/Masks.lean:165–167
  give the healthy-configuration derivative bound for the chosen
  basis section. The physical cylinder in
  YM/Source/Insertion.lean:73–87 includes \(a_N^{-d}\), a scale
  map and the cutoff-dependent terminal inverse. These prevent
  treating the unscaled finite basis bound as a uniform estimate
  of powers of the normalized physical insertion. Even for an
  even integer p, identifying the pointwise power as a single
  funded physical token at a higher grade would require an
  additional exact product identity and control of its terminal
  coefficients.
* The source has actual positive local moment estimates of
  other quantities. In
  YM/Integration/WilsonPlaquetteMoments.lean:13–38,81–95 a
  nonnegative test dominated by a fixed power of a single
  plaquette chord is controlled by the threshold and rare
  event, or transferred against a bounded outgoing test.
  This does not control higher powers of arbitrary normalized
  words at the physical cutoff. The actual conditional moment
  contraction in
  YM/Integration/WilsonLimitConstruction/FundedWilsonTransportMoments.lean:71–82
  bounds the moment after transport by the supplied moment
  before transport. It cannot provide a new bound for the
  latter. YM/Integration/WilsonLocalHeldCurvatureMarginal.lean:66–82,89–98
  similarly uses the supplied true second moment of a spectator
  to pay a rare-configuration error. These are genuine
  moment inequalities, with different inputs from (1).

A precise possible source-side extension of the existing chessboard
route is to prove Funded for the actual cutoff trial
\(|C.O_{N,p}(v,o)|^p\) at some \(p>1\) for each token needed in a word.
If the resulting powers have the required stencil and translation
properties, the same positive chessboard planting of a finite list
of the powered fields at the distinct reflected and forward word
anchors would give (1), using the exact reflected adjoint.
Different token exponents can be lowered to a common exponent
within a finite word by the elementary bound
\(|z|^q\le1+|z|^p\) for \(1<q\le p\).
Positivity and the triangle bound for the absolute-powered root
would handle this lowering. The actual powered trial financing
remains unproved. This isolates a definite missing estimate.

## 5. Control for the signed/absolute distinction

A simple reflection-positive example demonstrates that bounded
signed separated moments do not in themselves imply (1).
Let \(Y_j\in\{-1,1\}\) be the stationary two-state Markov chain
with symmetric one-step transition
\(P(y,y')=(1+r yy')/2\), \(0<r<1\), on an even periodic time
lattice. One can choose \(r=\exp(-m_0a)\) at mesh a and then
take the large-period limit. Independent Bernoulli variables
\(B_j\) of parameter \(\eta\downarrow0\) give the observed
field \(X_j=\eta^{-1}Y_j B_j\). More generally use independent
B for every distinct anchor of a word. The conditional
expectation of any signed product at distinct anchors is
exactly the product of the corresponding Y values. All its
separated signed moments are therefore those of the bounded
native spin chain. Reflection positivity of X on the strict
halves follows by integrating the independent emission variables
in each half, and then applying the spin-chain reflection form.
The symmetric transition has eigenvalues 1 and r, giving
that positive form directly.

At two reflected distinct anchors the absolute powered product
is instead
\[
 \mathbb E |X_{-j}|^p |X_j|^p=\eta^{2(1-p)} ,
\]
which diverges at every \(p>1\). For any fixed M and sufficiently
small eta the radial clipping of X is \(MY_jB_j\). Its strict
half reflection pairing is \(M^2\eta^2\) times that of Y and
vanishes in the limit. The native spin word still has a
nonzero reflection vector, and its filtered vector at a
fixed positive shift is nonzero since \(m_0>0\). Thus even
all stable signed separated moments and reflection positivity
do not justify replacing the higher reflected estimate by that
signed information in this clipping argument.

The control is a test of the inference, not a model of the
Yang--Mills cutoff field. In particular it does not decide
whether another bounded approximation method could work on
the actual native Wilson family. The present implication
requires an additional moment or approximation estimate and
an actual weak-BP input. Neither has been established here.
