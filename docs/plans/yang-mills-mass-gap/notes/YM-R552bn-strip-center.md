# YM-R552bn. A center cut in a thin observed strip

## Result

For the actual ordinary output, flipping a transverse cut
by the SU(2) center changes the observed marginal by
vanishing total variation on a sufficiently long, thin
corridor. All short cycles in the strip can be observed.
The proof uses the joint curvature tail, a smooth change
of the center cut by gauges, and independent last noises.
The rest of the lattice must allow room for those gauges.
This controls the odd response only.

## Labels

**Conjectured** for the proof pending review, conditional on
R552aw, R552ba and R552bm. **Source-claims** for the actual
history, final positive noise and gauge equivariance there.
No signed trial density or physical variance estimate is used.

## Evidence

### 1. The observation and the claim

Use \(s=\log(1/a_k)\to\infty\) and \(N>k\).
All dimensions below are in level-\(k\) sites. In a fitting
torus observe the entire induced rectangular strip
\[
         [0,n]\times\prod_{i=1}^3[0,w_i],\qquad 0\le w_i\le w .
\]
Use positive links with both endpoints in it. No periodic
shortcuts in this rectangle are allowed. Additional
observed links may be arbitrary except that they meet no
vertex of the strip at longitudinal positions \(1,\ldots,n-1\).
Thus the endpoints can be connected by additional observed
paths. Unobserved links may touch the strip everywhere.
The rectangle can use any lattice axis as the long axis.

Let \(\nu_{\rm obs}\) be the marginal of all these observations.
Let \(S_i\) multiply every longitudinal link between layers
\(i,i+1\) by \(-1\) in the strip and act trivially elsewhere.
Use \(0\le i<n\). Put
\[
 0\le b<1/8,\quad W=1+w\le C_0 s^b,\qquad
 l=\lceil s^{1/2-b}\rceil,\quad J=\lfloor n/(l+1)\rfloor .
\]
For any fixed \(\alpha>0\), \(n\ge e^{\alpha s}\), the claim is
\[
       {\rm TV}(\nu_{\rm obs},S_i\nu_{\rm obs})
                   \le \exp[-e^{\alpha s-o(s)}]                 \tag{1}
\]
for sufficiently large openings, in the sense made quantitative
in (6) below. The estimate is uniform in later cutoffs and
fitting issued periods with the side condition of R552bm.
A fixed positive physical length meets the growth assumption
with any \(\alpha<1\). The transverse physical widths shrink.
One can include more extensive data at the two ends, even
if they are highly correlated. Observing transverse links
from intermediate vertices into the exterior invalidates
the gauge argument.

Since the full output is gauge invariant, so is its marginal
under arbitrary vertex gauges on the observed graph. Each
\(S_i\) commutes with them. For the TV dual it suffices to
take \(|H|\le1\), gauge invariant, odd under \(S_i\), and
to bound \(|\nu_{\rm obs}H|\). Indeed first gauge average,
then take half the difference from the flipped test. The
product \(S_i S_j\) is a gauge on this graph, with value
\(-1\) strictly after the earlier cut up to the later one
and \(+1\) elsewhere. Hence the averaged odd test is odd
under every single cut. This uses both the exterior restriction
and centrality.

### 2. Many boxes with good predictors

Write \(b_0=\widehat\beta_k\asymp s\),
\(P=\exp[(\log\log b_0)^2]=s^{o(1)}\) and
\(z=\sqrt{P/b_0}\). The final penalty parameter satisfies
\(cs\le\rho\le Cs\) by `RG/History.Conv.band` 204–209,
`Transfer` 214–216 and R552ba `638dc9521` Section 2.
Here and below \(C,c\) may change at each occurrence.
Given the entire pre-noise data including the chosen
predictors \(A_e\), the output links are independent
with Haar densities proportional to
\(\exp(\rho\,{\rm ReTr}(U_e A_e^{-1})/2)\).
This is `RG/Block` 39–67 and R552bf Section 4.

Use \(J\) disjoint boxes of length \(l\) edges, starting
at \(j(l+1)\), \(0\le j<J\), with the full cross section.
Call one good if all its elementary predictor plaquettes
have chord at most \(5z\). The probability of fewer than
half good boxes obeys, for large \(s\),
\[
             \Pr(\# {\rm good}<J/2)\le e^{-cP^{1/2}J}.          \tag{2}
\]
For \(J=0\) there is nothing to prove. A bad box either has
an output plaquette of chord above \(z\), or one output
link at chord above \(z\) from its predictor. This follows
by telescoping a square with the bi-invariant metric.
For any \(m\) prescribed boxes the first type simultaneously
costs at most \((C(l+1)W^3 e^{-\xi})^m\) by a union bound
and distinct incident sites in R552aw `090d8caf3` (6)–(7),
where \(\xi\ge P^{1-o(1)}\). Use the full margins of
R552bm `f4fd9de34`. For the second type, conditioned on
the predictors the one-link probability is at most
\(C(1+\rho)^{3/2}e^{-\rho z^2/2}\) by R552bk (4) and
the quadratic chord formula. Independence on the disjoint
edges gives the corresponding \(m\)-th power with the
same count of possible locations per box. If over half
the boxes are bad, one type occurs at least \(J/4\) times.
Pay at most \(2^{J+1}\) choices, taking ceilings for the
subset size. Since \(P^{1/2}\gg\log s\), this proves (2).
No independence of output and predictor failures is used.

### 3. Spreading one cut inside a good box

Use local longitudinal coordinate \(t=0,\dots,l\). Choose
predictor frames \(h_x\) by ordered paths from a corner,
**longitudinal direction first**, then the transverse
coordinates in fixed order. For each positive link \(xy\)
in this box,
\[
                  d(h_x A_{xy}h_y^{-1},1)\le 15Wz .              \tag{3}
\]
Indeed the last appended step need only be moved through
later coordinates, all transverse, at most \(3w\) swaps.
Each costs the chord of a conjugated predictor plaquette.
No factor of \(l\) is present in (3).

Fix any purely imaginary unit quaternion \(I\), and let
\(r_t=\exp(I\pi t/l)\). Choose an internal longitudinal cut
\(t_0\to t_0+1\). Set \(\sigma_t=1\) up to \(t_0\) and
\(-1\) afterwards. Apply the cut and then the vertex gauge
\[
                   g_x=h_x^{-1}\sigma_t r_t h_x .
\]
This gauge is identity at both ends of the box since
\(r_l=-1\), and is set to identity outside. Call the
combined operation \(T_j\). On the observed graph it
changes only box links. Every odd averaged test satisfies
\(H(T_j U)=-H(U)\) on **every** configuration, for each
fixed choice of the predictor frames.

Write \(A'\) for the transformed predictor array on the box.
In the \(h\) frame the two \(\sigma\) signs exactly cancel
the cut sign, leaving \(r_t(h_x A_{xy}h_y^{-1})r_{t'}^{-1}\).
Thus \(d(A_{xy},A'_{xy})\le 30Wz+\pi/l\) by (3).
The conditional product law \(\mu_j\) on this box goes
under \(T_j\) to the same product form with centers \(A'\),
by Haar invariance and the Euclidean isometries of the
quaternions. For one noise centered at \(a\), its mean
quaternion is \(\lambda a\), \(|\lambda|\le1\), by axial
symmetry. Its KL relative to the same noise centered at
\(a'\) is exactly \(\rho\lambda(1-a\cdot a')\), by taking
the expectation of the log likelihood ratio. Therefore
\[
 \begin{split}
 {\rm KL}(\mu_j\Vert T_j\mu_j)
    &\le C\rho(l+1)W^3(l^{-2}+W^2 z^2)\\
    &\le C(sW^3/l+l W^5 P)
       \le B_s=C'(1+P)s^{1/2+4b}=o(s).                          \tag{4}
 \end{split}
\]
All products and transformed laws here condition on the
same original predictors. One does not require a symmetry
of the predictor distribution. For probabilities \(p,q\)
with these positive densities the affinity satisfies
\(\int\sqrt{pq}\ge e^{-{\rm KL}(p\Vert q)/2}\) by Jensen.
Cauchy–Schwarz on the difference of the square roots times
their sum gives TV at most the square root of one minus
the squared affinity. Consequently
\[
                {\rm TV}(\mu_j,T_j\mu_j)\le1-e^{-B_s}/2 .         \tag{5}
\]

### 4. Repetition at the conditional level

Keep the pre-noise data fixed. In the integral of \(H\)
replace \(\mu_j\) by \((\mu_j-T_j\mu_j)/2\) in every good
box. The integral is unchanged by oddness, successively
with every other box variable fixed. No involution of
the smoothed operation is necessary. These signed measures
have total variation **norm** equal to the probability
TV in (5). Since the observed noises have a product law
and the operations have disjoint supports, the conditional
expectation is at most \((1-e^{-B_s}/2)^{\# {\rm good}}\)
in modulus. With (2) this proves
\[
        {\rm TV}(\nu_{\rm obs}, S_i\nu_{\rm obs})
             \le e^{-c P^{1/2}J}+\exp[-J e^{-B_s}/4].            \tag{6}
\]
For \(n\ge e^{\alpha s}\), \(\log J\ge\alpha s-O(\log s)\)
and \(B_s=o(s)\). This gives (1) after absorbing a factor
two. No reflection argument on the strip itself is needed.

For example one may test a loop going once through the strip
and returning through the allowed external graph, multiplied
by an arbitrary bounded gauge-invariant even function of all
observations. A mixed statistic of this kind can involve
every transverse plaquette. If all observed cycles cross
the chosen cut evenly the sign can already be removed by
a vertex gauge, so the useful case has a return path.
The total variation argument avoids inferring a statement
about arbitrary odd tests from just one loop.

### Checks

Local paper checks with `F...` the matching note paths and
`S` the November source checkout.

```sh
git show 090d8caf3:$FAW | sed -n '22,59p;168,211p'
git show f4fd9de34:$FBM | sed -n '23,39p'
git show 64f7c9c9a:$FBK | sed -n '170,194p'
V=c1bb5a5566b2bad9d593980d470439f815895317
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/History '198,218p'
so YM/RG/Block '27,75p'
```

## Not done / not checked

**GAP:** no response bound in the center-even channel.
A short transverse plaquette and an adjoint trace survive
the cut. A strip of fixed positive transverse physical
width is outside (4). The claim concerns an observed
marginal and is neither a full twisted-action comparison
nor a mass estimate. No measurements.

## Resume here

Check the restriction on exterior attachments and whether
the same idea permits gauge-invariant tests of additional
data beyond a buffer. A useful negative control would show
why an arbitrary noncentral endpoint transformation cannot
replace the sign in this argument.
