# YM-GLUE6g. A finite one-sweep obstruction with open temporal products

## Result

At \(\beta=11949/5000\) two Wilson starts differing by \(10^{-6}\) radians at one link force expected one-sweep distance **above \(1.01\) times the input** for every coupling under the endpoint restriction below.
This holds for the round geodesic and the unit quaternion chord. The witness is an actual quotient-Lipschitz observable.
Allow arbitrary site gauges between the ends of a fifteen-link temporal interval, a common rotation on each set of endpoints and all temporal center flips.
The ordinary structural forward cone for this start class, even with a one-layer gauge halo, fits inside this interval.
Independently rotating the endpoints at different spatial positions is outside the proof. The full gauge quotient and longer sweeps remain open.

## Labels

**Conjectured** with independent same-family paper acceptance of §§1–5 at f953f506f. Section 6 records the scope clarification. **Source-claims** for the indicated GLUE6e and GLUE6f inputs, rederived or specified below. No numerical acquisition.

## Evidence

Source inspections from the repository root printed to the terminal. The inputs are GLUE6f §§3–4 at 79857f555, GLUE6e §4 at e6ee82e18 and the local extension test of GLUE6 §5. The new calculation is an inequality for the actual terminal law. It does not use a sampler velocity or any measured finding.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '75,146p' "$N/YM-GLUE6f-joint-posterior.md"
git show e6ee82e18:"$N/YM-GLUE6e-site-posterior.md" | tail -45
git show HEAD:"$N/YM-GLUE6-global-transport-clustering.md" | tail -42
git merge-base --is-ancestor 79857f555 HEAD
~~~

### 1. Start, group and supports

Take compatible rectangular tori with all periods divisible by four and at least 56. Use SU(2) unit quaternions and Wilson exponent \(\beta\) times the sum of the real parts of oriented plaquette products. Update each link once, direction zero first, then directions one through three. Within each direction use even then odd total anchor parity, with the exact conditional law and independent draws in a stage.

Write sites as \((t,x)\) with \(x\) transverse. All old links are one except certain direction-zero links at \(t=0\). Pick a transverse odd \(o\). At odd anchors within transverse graph distance four of \(o\) set
\[
 U_0(0,x)=(-1)^{\sum_{j=1}^3\lfloor x_j/2\rfloor} Q_{x\bmod 2}
\]
with \(Q_{o\bmod 2}=i\) and the other \(Q\)'s one, as in GLUE6e. Call the resulting link at \(o\) \(u_*\), which is \(i\) or \(-i\). The two starts are at \(s=0,\epsilon\) along the unit path changing just that link to \(u_*\cos s+1\sin s\), with \(\epsilon=10^{-6}\).

Let \(M\) be the six spatial neighbors of \(o\) and \(J\) their union of spatial neighbor sets. The 19 sites of \(J\) consist of \(o\), six axial and twelve diagonal sites at distance two. Let \(n_j\) count neighbors of \(j\) in \(M\), so \(\sum_{j\in J}n_j=36\). Write \(P=M\cup J\).

Choose 5000 spatial reference positions \(R\) separated by at least three in circular maximum distance and at maximum distance at least seven from \(o\). For example, take the grid \(\{0,3,\dots,51\}^3\), discard positions of circular maximum distance at most six from \(o\), and take the first 5000 remaining in lexicographic order. The wrap spacing is at least five, and at most \(5^3\) of the \(18^3\) positions are discarded.

For any \(a,b\ge0\) integers with \(a+b=14\), let
\[
        H_x=Y_{-a,x}Y_{-a+1,x}\cdots Y_{b,x}
\]
be the straight product of the fifteen new direction-zero links on the line at \(x\). Allow site gauges completely arbitrary except that their values on \(\{(-a,x):x\in P\cup R\}\) must be a common \(g_-\), and those on \(\{(b+1,x):x\in P\cup R\}\) a common \(g_+\). These two gauges may differ. Include arbitrary temporal layer signs as in GLUE6e §1. Call the resulting group \(K\). Every displayed product transforms by the same orthogonal map \(H\mapsto\sigma g_- H g_+^{-1}\). Write \(d_K\) for the minimum over \(K\) of the sum of the one-link distances, either geodesic or chord.

### 2. Direction-zero marginals

The first two stages factor over \(t\). The other stages leave these links unchanged and integrate to one. Stage one draws at each even anchor from the tilt with four-vector field \(\beta\) times the sum of the six old parallel neighbors at that time, since the old transverse pins are one. Stage two uses the same rule with the six new neighbors. Thus the direction-zero output at a spatial position uses just that position and possibly its six neighbors for random draws. The reference products are independent of one another and jointly independent of the 25 products on \(P\) for the whole input path. Their laws do not vary with \(s\). In checking the old pins of a reference one needs distance two, covered by the separation from the modified ball.

Write \(m_1,m_2\) for the real scalar means of a stage-one and stage-two link at an undisturbed time. These also apply on reference lines at time zero. We use the GLUE6f §3 bounds
\[
 m_1>0.895,\qquad m_2>0.815,\qquad c=m_1m_2>0.729=0.9^3 .             \tag{1}
\]
To recall their basis, \(m_1=A(6\beta)\) with \(A(r)\) the first coordinate mean at radial tilt \(r\). At stage two, with \(S\) the sum of six independent draws of stage one, \(m_2=E[A(\beta|S|)A(6\beta|S|)]\) by conditioning on the radius. One uses \(A(r)\ge1-3/(2r)\) and \(\Pr(|S|<4)\le 2^9e^{-6\beta}<1/1000\). Imaginary means vanish by conjugation symmetry.

At time zero, every even anchor of transverse distance at most three from \(o\) has zero field at \(s=0\) by cancellation of opposite neighbors. Each mark in \(M\) has field derivative \(\beta\) along the real axis. Therefore its ordinary quaternion mean derivative is \(\beta/4\) along that axis by the Haar second moment. For \(j\in J\), the six inputs are independent Haar at \(s=0\), with just \(n_j\) of them marked. The mean derivative is real by conjugation symmetry of these local input tilts to first order. Its value is
\[
        \frac{\beta n_j}{24}E[|S_0|A(\beta |S_0|)]>n_j/6 ,            \tag{2}
\]
where \(S_0\) sums six independent Haar quaternions. This is the two-stage mean response used in GLUE6f §4, before any reference multiplier. In detail the marked first-stage score is \(\beta\) times the sum of their real coordinates. Orthogonal invariance gives a factor \(1/4\) for the real-coordinate pairing, and symmetry of the six inputs gives a factor \(1/6\). The bound there is \(E[\beta |S_0| A(\beta|S_0|)]>(23/10)\beta-3/2+3/50>4\).

### 3. A clipped reference that pays its own Lipschitz cost

Identify quaternions with \(\mathbb R^4\). Put
\[
  Z=\frac1{5000}\sum_{x\in R}H_x,\quad EZ=\mu\,1,\quad
  C=\operatorname{proj}_{\overline B(0,1)}(2Z/\mu),\qquad
  f=\left\langle \sum_{x\in P} H_x,C\right\rangle .                   \tag{3}
\]
Here \(\mu\) is a fixed parameter of the observable given by the reference means, identical at both starts. By independence in time, each reference mean is \(c^7 m_i\) for one of the two stages. In particular \(\mu>0.815\cdot0.109>0.088\) since \(0.9^{21}>0.109\).

Projection onto the Euclidean unit ball is equivariant under orthogonal maps and nonexpansive. Thus \(f\) is \(K\)-invariant. Each link on a signal line has chord Lipschitz cost at most one, since the other factors in its product are isometries and \(|C|\le1\). Each link on a reference line costs at most
\[
                 \frac{25\cdot 2}{5000\mu}<1 .
\]
No link occurs on two lines. Telescoping and then aligning proves that \(f\) is one-Lipschitz for \(d_K\), also for geodesic distance since it dominates the chord. This step pays for the reference itself, which was unnecessary for the velocity pairing of GLUE6e.

The reference normalization loses little. With \(z=Z/\mu\),
\[
                1-\operatorname{Re} C \le |z-1|^2 .
\]
For \(|z|\le1/2\) this follows by expansion. Otherwise it reduces to \((2-1/|z|)\operatorname{Re} z\le |z|^2\), using \(2|z|-1\le|z|^2\). Independence of the unit reference products gives
\[
 E\,\operatorname{Re} C\ge1-\frac1{5000\mu^2}>0.97 .                  \tag{4}
\]
No independence among the signal lines is required.

### 4. A finite pair, with the derivative remainder paid

Write \(D\) for the real derivative of the expectation of the signal sum in (3). The quaternion derivative has no imaginary part. Outside layer zero the factors on each line are independent of layer zero and have scalar means. If \(a,b\) are both even, seven of the other times are even and seven are odd. Thus
\[
        D>(6\beta/4+6)c^7 > (3.58+6)0.109>1.044 .
\]
If both are odd the other times consist of six even and eight odd. At the odd times the lines through marks are in stage two, and the lines through \(J\) in stage one. Then
\[
        D>c^6[(6\beta/4)m_2^2+6m_1^2]
          >0.15[3.58(0.815)^2+6(0.895)^2]>1.044 ,
\]
using \(0.9^{18}>0.15\). Let \(G(s)\) be the expectation of \(f\). By (4) and independence,
\[
                        G'(0)>1.044\cdot0.97 .
\]

Only the six marked stage-one factors of the full history density depend directly on \(s\) at fixed outcomes. Write \(L\) for its logarithm. Each of those exponent derivatives and second derivatives has absolute value at most \(\beta\). The first log derivative is a sum of six independent centered scores, and each second log derivative term is the centered second exponent derivative minus the conditional variance of the first. Hence along the entire path
\[
 E_s[(L')^2]\le6\beta^2,\qquad E_s|L''|\le12\beta+6\beta^2 .
\]
As \(|f|\le25\), differentiation under the smooth compact density yields \(|G''|\le25(12\beta^2+12\beta)<2450\). Differentiating the clipping operation is unnecessary. It follows that
\[
 \frac{G(\epsilon)-G(0)}{\epsilon}
       >1.044\cdot0.97-\tfrac12(2450)10^{-6}>1.01 .                    \tag{5}
\]
Every coupling of the two true terminal laws therefore has expected \(d_K\) at least \(G(\epsilon)-G(0)>1.01\epsilon\). The raw input geodesic length is \(\epsilon\), and the input chord \(2\sin(\epsilon/2)\) is no larger. Common rescaling of the input and output convention cancels. This is a single actual pair for each torus, independent of how the draws are coupled.

### 5. Which local tests does this exclude?

Take \(a=b=7\). Even if all spatial sites can rotate independently at every vertex time from \(-6\) through \(7\), with arbitrary slice-constant rotations and temporal center flips elsewhere, the bound applies. More generally the only restriction used in (5) is on the two endpoint sets in §1.

For the ordinary structural forward cone of the changed link, through stages one and two only direction-zero links anchored at time zero can be reached. Stage three updates spatial links that can read those direction-zero links only at vertex times zero or one. Each of stages four through eight can enlarge the spatial-link time range by at most one at each end, since every pin is a plaquette partner. There are no further direction-zero updates. Thus all endpoints of the ordinary terminal cone lie in \([-5,6]\), even allowing the endpoints of the direction-zero edges. One further vertex layer on either side fits in \([-6,7]\).

Consequently an upper certificate with a terminal gauge restricted to that cone and halo and counting the **whole** adjusted sum cannot pass this one-sweep test, even if the history coupling is unrestricted. Any subgroup of \(K\) has pointwise cost at least \(d_K\). This is a restriction on allowable alignments. An assertion merely that differences outside a cone can be avoided is not by itself a restriction on the optimizing gauge.

### 6. Why the geometric radius-eight box is different

The reachability calculation in §5 uses the actual order of updates for this input class. A geometric envelope can permit more gauges than those needed to cover reachable endpoints. For instance, with eight unit-range stages, the GLUE4 §1 set \(F_l\) uses all link anchors within maximum distance eight. Allowing gauges on all endpoints of that link set reaches vertex times \([-8,9]\). The original GLUE7 radius prescription likewise permits at least that box even before enlarging the active history. Counting every incident link in a cost does not restrict these extra rotations.

There is an explicit failure of invariance. In (3) take all terminal links equal to one and \(a=b=7\). Then \(f=25\). Apply just the site gauge \(-1\) at \((-7,o)\). This is inside the radius-eight box. It negates precisely one of the 25 products, leaves all reference products alone and gives \(f=23\). The two configurations have distance zero modulo that box of gauges. Hence the witness does not descend to this quotient. Changing the split of the fifteen links cannot by itself fix the issue. At least one of the times \(-a,b+1\) is in \([-8,9]\) since \(a+b=14\). A sign at that endpoint on the line through \(o\) gives the same example. The conclusion is a limitation of this witness. It does not establish contraction for the larger box.

There is a separate metric limitation even with the endpoint restriction of §1. For raw unit-cost Hamming the input change costs one. The chord diameter is two, so \(f/2\) gives a one-Lipschitz test for the corresponding Hamming quotient. But the score bound from §4 gives
\[
 \tfrac12|G(\epsilon)-G(0)|\le (25/2)\sqrt6\,\beta\epsilon<10^{-4}.
\]
Thus this rescaled witness cannot rule out Hamming contraction. Neither GLUE4 nor GLUE7 is refuted by (5).

## Not done / not checked

**GAP:** the witness is generally changed by independent spatially varying rotations at its endpoint sites. It gives no obstruction to the full GLUE6 or GLUE6e quotient, larger gauge collars reaching those sites, different schedules, multiple sweeps, or raw Hamming contraction. It does not bound the gap of the physical transfer. No measurement or cross-family review is claimed.

## Resume here

The independent paper check covered the reference packing, temporal parity counts, derivative and remainder. For a further review, check the isolated endpoint flip in §6. An extension to fully free endpoint gauges must pay for spatial connectors or an equivariant replacement at both ends. A shared reference vector alone cannot align independent endpoint frames.
