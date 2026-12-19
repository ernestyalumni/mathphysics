# YM-CMV3. Hereditary posterior score bounds suffice for local coupling

## Proposed result

A uniform hereditary score-to-event covariance estimate for the
actual one-step augmented native posterior implies the coupling
premise of CMV2. The coupling is constructed on far fine blocks
in order from exterior to interior. This upgrades conditional
total variation of the individual blocks to a simultaneous
coupling with a summable spatial disagreement envelope.

The needed covariance has a different test class and conditioning
from an unconditioned score-score estimate. The hereditary
estimate has not been proved for the actual native posterior.
Paper candidate pending independent review. No numerical
measurement or Lean execution.

## 1. Posterior interpolation

Use the same one-step native kernel and ordinary fine prior as
CMV2 Section 1. Its augmented posterior retains the actual tag
variables \(t\). Write \(\Pi_y^{\zeta}\) for this joint
posterior law conditional on a set of fixed fine link coordinates
with pinned values \(\zeta\). The conditioning leaves all
tag variables unobserved. In addition to the fine conditional
prior the posterior weight includes the full site frame
probabilities, bond prediction probabilities, and the
coarse noise likelihood for **all** output bonds. This is the
actual expression RG/Block.lean 27–74 and 109–130 at the
November pin c1bb5a5566b2bad9d593980d470439f815895317,
not a surrogate projected Gaussian posterior.
The noisy kernel ensures strictly positive likelihood for
every coarse field after summing the tags. The fine actual
prior is strictly positive against product probability Haar.
Hence conditional laws can be defined at arbitrary fine pins,
using positive normalizing integrals. The tag masses and
conditional distributions are measurable rather than necessarily
continuous in the fine input.

Consider two coarse configurations \(y,y'\) that agree
outside a coarse cube \(W\) of side \(v\). Join corresponding
changed coarse links by normalized geodesics in SU(2).
Each such path has length \(\ell_e\le\pi\) in the unit
quaternion metric. Leave the other links fixed. Use a common
parameter \(r\in[0,1]\) along these paths. In the fundamental
normalization, each output noise likelihood has variable factor
\(\exp(\rho\,\tau(y_eQ_e^{-1}))\), where
\(\tau=\operatorname{ReTr}/2\) and
\(\rho=\beta\,\mathrm{kernel.penalty}>0\) at this step.
The derivative of \(\tau\) along a unit-speed quaternion path
is bounded by 1. For each nonconstant path define the
normalized local score
\[
     A_e(F,t,r)=\ell_e^{-1}
       \frac{d}{dr}\tau(y_e(r)Q_e(F,t)^{-1}),\qquad |A_e|\le1 .
\]
The prediction \(Q_e(F,t)\) depends on the fine field and
the fixed current tag variables, independent of the observed
coarse path parameter.

For an event \(E\) on any unconstrained fine coordinates,
differentiate the normalized expectation under common fine
pins \(\zeta\) along this interpolation:
\[
 \frac d{dr}\Pi_{y(r)}^\zeta(E)
   =\rho\sum_{e\in W}\ell_e
             \operatorname{Cov}_{\Pi_{y(r)}^\zeta}
                                       ({\bf1}_E,A_e).            \tag{1}
\]
This is valid on the full augmented posterior because all
the tag mass factors are independent of \(r\) and the
noise normalizer is constant in \(y_e\).
For each finite regulator the likelihood and its path derivative
are bounded by integrable constants, and the denominator
remains positive along the compact path. Thus dominated
differentiation also applies at fixed pins. The formula includes
no derivative of a discontinuous frame-choice branch.

## 2. Required hereditary spatial estimate

Choose the near fine cube \(V_0\) of physical side
\(U=u a_{k+1}\) as in CMV2, enclosing the fine input and
tag-base region \(K_W\) of all varied coarse bonds, with
a common inner margin \(b>0\) on each axis.
For example the conservative deterministic input halo of
CMV1 can be used to specify such a near cube.
Cover by translated fine cubes \(V_j\) as in CMV2 and partition
the fine coordinates into disjoint sets \(T_j\subset V_j\)
with \(T_0=V_0\); assign any overlaps to other sets
by a fixed convention. The index set is centered and
has \(\lceil Lm/u\rceil\) entries per axis.

The following estimate is sufficient. With constants \(C\ge0\)
and physical decay length \(\lambda>0\), for every \(j\ne0\),
every coarse observation \(y\), every set of pinned fine
coordinates contained in a union of some *other* partition
pieces with index norms at least \(\|j\|_\infty\),
every compatible pin value \(\zeta\), every event \(E\) of
the piece \(T_j\), and every normalized score for an output
bond in \(W\), require
\[
  \left|\operatorname{Cov}_{\Pi_y^\zeta}({\bf1}_E,A_e)\right|
     \le C \exp\!\left[-\mathrm{dist}_{\rm phys}(T_j,K_W)/
                                                           \lambda\right].
                                                                    \tag{2}
\]
The same form suffices with per-bond distance to its own
input region. The exponential against the larger region
\(K_W\) then upper-bounds every term.
For the sequential coupling we need the estimate only on
common pins of previously sampled outer pieces, not all
possible sets of fine pins. The broader stated condition
makes the dependency clear. In particular \(E\) may be an
arbitrary measurable event of the physical link coordinates
in the piece, not just a gauge-invariant smooth observable.
Pinning fine link coordinates may break some gauge
symmetries, so a covariance estimate restricted to invariant
observables without pins is insufficient for this use.

Integrate (1). With common pins, the conditional posterior
fine marginal on \(T_j\) obeys the total variation probability
bound
\[
 \left\|\pi_y(F_{T_j}\in\cdot\mid\zeta)
              -\pi_{y'}(F_{T_j}\in\cdot\mid\zeta)\right\|_{\rm TV}
 \le D \exp[-\mathrm{dist}_{\rm phys}(T_j,K_W)/\lambda],
       \qquad D=4\pi\rho v^4 C .                               \tag{3}
\]
Indeed there are at most \(4v^4\) changed outgoing bonds,
each path length at most \(\pi\), and the estimate
holds uniformly over events. In (3) total variation is
the supremum over events, used by maximal coupling.
This is a bound on the conditional **fine** posterior,
not on the coarse conditional laws of R552an (5).

For use below, each nonempty outer piece is at distance
at least
\[
  \mathrm{dist}_{\rm phys}(T_j,K_W)
      \ge b+(\|j\|_\infty-2)_+ U                               \tag{4}
\]
from \(K_W\). To verify the periodic geometry, use a lift of
the central near cube to \([0,U)^4\) and its margin
\([b,U-b)^4\). A cube index \(j\) of norm \(r\) has some
axis displacement \(rU\) in one direction. The direct
distance of that interval to the central margin is at
least \((r-1)U+b\). If it is shorter by wrapping, with
\(M=\lceil Lm/u\rceil\) and period \(P>(M-1)U\)
the wrapped lower bound is at least
\((M-r-2)U+b\ge(r-2)U+b\) for \(r\le M/2\).
The same estimate holds for a negative index.
For \(r=1\) or an interval overlapping the central cube
by wrapping, the partition piece excludes \(V_0\);
therefore its distance from the inner margin is at least
\(b\) in some axis. This proves (4).

Let \(\tau_0=\min(1,U/\lambda)\). Then (3) implies
the uniform conditional TV bound
\[
         d_j\le D e^{-b/\lambda+2\tau_0}
                                      e^{-\tau_0\|j\|_\infty}.   \tag{5}
\]
Using \(\tau_0\) rather than \(U/\lambda\) in the prefactor
avoids losing the physical margin when the decay length is
much smaller than the fine cube side.

## 3. Construct a simultaneous coupling from outside in

CMV2's disagreement premise (5) can equivalently be
imposed on the disjoint covered pieces \(T_j\) instead of
their entire cubes. To check this weakening, observe
that \(G^c\), failure of exterior agreement outside
\(V_0=T_0\), is covered by the disagreement events of
\(T_j\), \(j\ne0\). The deterministic oscillation
telescope used in CMV2 (10) changes each partition piece
successively; its cost is bounded by the oscillation on
\(V_j\). Thus the same proof, constants and cube-base
count apply when these disagreement events concern pieces.
We use this weaker and convenient version.

Order all outer pieces in nonincreasing
\(\|j\|_\infty\), with any deterministic tie order.
Generate a paired sample of \(\pi_y,\pi_{y'}\) by
conditional sampling of a piece given the values already
sampled in each configuration. As long as the earlier
pieces are all matched exactly, these pins are common.
The two conditional laws of the next piece then admit a
maximal coupling with disagreement probability at most
the corresponding bound in (5). If an earlier mismatch
has occurred, choose any valid conditional coupling at
that stage. Finally sample the interior \(T_0\) under
any coupling of its conditional laws given the two
sampled exteriors. The marginals are the actual two
fine posterior laws, by conditional sampling of a
partition of the fine coordinates. For densities against
product Haar the maximal coupling may be implemented by
the common minimum of the two densities and a coupling
of the remaining normalized residuals; this provides a
measurable version.

For any fixed outer piece \(T_j\), its mismatch event
under this coupling requires a first mismatch at some
stage of index norm at least \(\|j\|_\infty\).
A union bound over these first mismatch possibilities
and the conditional bounds (5) gives
\[
 \begin{split}
  \mathbb P(F|_{T_j}\ne F'|_{T_j})
   &\le D e^{-b/\lambda+2\tau_0}
              \sum_{\|l\|_\infty\ge\|j\|_\infty}
                                      e^{-\tau_0\|l\|_\infty}\\
   &\le D e^{-b/\lambda+2\tau_0}K_{\tau_0/2}
                                e^{-(\tau_0/2)\|j\|_\infty}.
 \end{split}                                                     \tag{6}
\]
Here \(K_\nu=\sum_{l\in\mathbb Z^4}e^{-\nu\|l\|_\infty}\)
as in CMV2. No independent discrepancy assumption among
the pieces is used.
Thus the pointwise and averaged coupling hypotheses of
CMV2 follow with constants
\[
       \alpha=\tau_0/4,\qquad
       \delta=D e^{-b/\lambda+2\tau_0}K_{\tau_0/2}.               \tag{7}
\]
For fixed physical cube side and margin, if the posterior
decay length tends to zero, \(\tau_0\) eventually equals one.
A prefactor \(D\) growing slowly enough relative to
\(\exp(b/\lambda)\) would then provide a vanishing defect
from (7), without a physical-volume factor.

The hereditary conditioning in (2) is substantial.
For a simple finite control, take two distributions
on a pair of binary coordinates, uniform on ++,-- for
the first and uniform on +-, -+ for the second.
Both individual coordinate marginals are identical, but any
coupling must mismatch at least one of the two coordinates.
One cannot combine separate marginal maximal couplings of
each coordinate and preserve the joint law. Mixing each
distribution with the same small positive uniform component
keeps the marginal distances zero and the joint total
variation arbitrarily near one. This is why estimates of
unconditioned local posterior marginals, by themselves,
cannot construct the coupled exteriors in (6).

## Remaining target

A proof of a hereditary posterior score-to-event estimate
of the form (2) for the exact native noisy channel remains
open. It includes arbitrary observations, common pins on
many outer pieces, and general events in the target fine
piece. Averaged variations may be sufficient for the
coarse-update energy in CMV2 when its coarse defect is
zero, but replacing (2) by an averaged estimate requires
additional control of the interpolated observation path
and the revealed pin law. Such a replacement is not
inferred from an unconditioned variance of a score or
from a local-good-chart covariance estimate alone.
