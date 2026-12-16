# YM-R535r. Audit of the inhomogeneous ordinary-law bridge

## Verdict

The reflected completion and the product of good-window
contractions justify the annealed conditional covariance bound
for the ordinary hard-path pushforward, given the uniform
small-curvature inputs R516, R524 and R501 and the ordinary
joint curvature estimate R509 (4). Both arcs of the temporal
circle are needed. Time-window approximation of the exact
coarse prediction requires the local test and the retained
coarse data to have the precise support stated below.

**Conjectured.** Same-family paper audit. The numerical and
continuum consequences of the conditional estimate remain
outside this review.

## Evidence

### Rooted inhomogeneous slabs

Keep the first-lowest-parity rooted forest and use time
direction zero. In a slab from one even plane to the next,
fix the first temporal links by the odd site gauges.
The second temporal links at marked spatial roots are
the prescribed temporal coarse products of that slab.
The other products integrate with Haar. Both even
boundary planes use their own spatial straight-product
conditional Haar law, with the unmarked spatial gauge
freedom removed by their even rooted trees. The spatial
half weights are included on each endpoint. Every
remaining fine plaquette term is in the slab or one
of its boundary planes. Thus the exact conditional
weight, after integrating the slab interiors, is a cyclic
product of positive kernels between adjacent rooted plane
spaces. The individual kernels need not be equal or
self-adjoint. All endpoint comparisons below use only their
strictly positive densities and the Markov factorization
under a fixed terminal plane.

### Reflection as a completion of prescribed data

Let \(T_t(a)\) be a temporal coarse link in the window and
\(S_t(a)\) a spatial coarse link in direction \(\mu\).
A temporal plaquette has word
\[
          P=T_t(a)S_{t+1}(a)T_t(a+\hat\mu)^{-1}S_t(a)^{-1}.
\]
In the reflected slab the matching word is
\(T_t(a)^{-1}P^{-1}T_t(a)\). Spatial plaquettes are copied
on their respective planes. This is valid for
noncommuting temporal observations: no flatness,
identity condition or consistent time-independent gauge
choice is needed. Reflect the full \(2k\)-step window
including its endpoint spatial plaquettes to obtain a
\(4k\)-step period. If the \(>4k\)-period realization used
in R533 is invoked, take two copies of the reflected
period. Its coarse curvature threshold is unchanged at
both seams. The actual outer coarse observations on the
original torus may differ completely from the completion.

At fixed rooted endpoints, the conditional law in the
window uses exactly the interior slab factors. The
outside slab factors supply only an endpoint-dependent
multiplier and cancel. The completion therefore gives
the same short bridge. It has a global stationary center
from R516 and allows the R524 estimate at arbitrary
endpoint configurations. This transfers the local bridge
comparison of R533, not its homogeneous spectral
construction. The common midpoint law and the good
indicator are determined by the retained window data
and are independent of its two endpoint *fine* states.

### Markov contraction and the cyclic comparison

Fix a terminal state \(y\) for an open interval. Its
positive future factors determine the inhomogeneous
Markov transition kernels. In a good short window
\([j,j+2k]\) lying before or at that terminal plane,
condition also on the state \(z\) at \(j+2k\).
The midpoint law at fixed \(x\) at \(j\) is the
mixture over \(z\) of the short-window bridges; the
mixing weights are those of the chain already conditioned
on terminal \(y\). Every bridge is within \(\delta\)
of the same \(\mu_I\). The row diameter of the
transition from \(j\) to its midpoint is at most
\(2\delta\) within this terminal-conditioned chain.
Evolution from the midpoint to subsequent planes
contracts total variation without another conditioning
step. Hence one may compose these contractions for a
fixed terminal state across disjoint short windows,
counting each bad window as coefficient one. The
same argument holds for the time-reversed chain, whose
kernels follow from the same positive path law.

On the circle cut at the first marked plane. Conditioning
that plane at \(x\) gives the open bridge with duplicate
endpoint values \((x,x)\). To compare with \((x',x')\),
pass through the auxiliary open bridge \((x',x)\).
The first change uses the forward chain at fixed right
endpoint, and the second uses the reverse chain at fixed
left endpoint. Positive slab densities define the
auxiliary mixed-endpoint bridge even though its endpoints
are displayed as the same plane label in the original
circle. This proves the sum of the two arc contractions
for the change of the mean of the second mark. Center the
first mark and integrate to bound the conditional covariance.

Both arcs are necessary even in positive finite-state
chains. A two-state circle with constant-one kernels
along its long arc and a single positive kernel with
diagonal 1 and off-diagonal \(\varepsilon>0\) along the
short arc has endpoint sign covariance
\((1-\varepsilon)/(1+\varepsilon)\). The long-arc
transition alone cannot bound this covariance.

### Witnesses and the local predictor

Deterministic good-window candidates with spacing \(2k+1\)
share no endpoint plane. Choose one witness coarse
plaquette in each selected bad window, including
possible spatial plaquettes of either endpoint. The
witnesses are distinct coarse plaquettes. Fine
overlaps are permitted by the bounded-template overlap
already used in R509 (4). The fixed curvature
threshold turns its exponential moment into a factor
\(e^{-h\beta}\) per witness, since its positive
correction is at most \(O(1+\log\beta)\) per witness
uniformly in the original torus. The witness count
per window is \(O(V(k+1))\). Expanding the product
of the good/bad coefficients and paying those joint
probabilities is valid without independence. With
\(k\) proportional to \(\beta\) and \(\log V\le
\theta\beta\), this gives the stated exponentially
small expected product per window.

For the local prediction retain spatial coarse links
on both endpoint planes and all interior planes, and
temporal coarse links of every fully retained slab.
Require the plane test to be a fixed observable of
its interior fine plane, or have coarse-data dependence
contained in that local window as well. The rooted
representation and the bridge kernels then use only
the retained coarse constraints. The exact conditional
means at fixed retained data all lie in the interval
of bridge means over the fine endpoint states. The
conditional mean \(F_R\) over exterior coarse
completions lies in the same interval, so the two
arc estimates bound their absolute difference before
averaging over the retained data. This argument gives
time localization with the full transverse section.
An arbitrary dependence of a test on exterior coarse
values would invalidate this step.

The ordinary total covariance is
\[
 \mathbb E_{\bar\nu_\beta}\operatorname{Cov}_{\nu_W}(f,g)
        +\operatorname{Cov}_{\bar\nu_\beta}(F,G).
\]
The first signed term is bounded by its annealed
absolute comparison. In the R509 force application
the two scores must be supported in separated time
bands. A spatially separated pair with overlapping
time bands does not gain a spatial decay rate from
this proof.

## Not done / not checked

The audit concerns the first ordinary pushforward on
controlled finite transverse sections. It gives no
bound on the long-distance covariance of the coarse
predictors or on iteration through later induced laws.
No measurement or independent model-family review
was performed.
