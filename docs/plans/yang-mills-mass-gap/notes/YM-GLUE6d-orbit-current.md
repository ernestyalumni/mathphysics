# YM-GLUE6d. Averaging Wilson currents over time-slice gauges

## Result

For the ordered Wilson sweep the old direction-zero links enter only through the first heat-bath fields.
An effective gauge stabilizer kills the entire first derivative at some starts with noncommuting plaquette holonomies.
A mixed-score estimate gives an explicit neighborhood at \(\beta=11949/5000\) where every unit one-link tangent passes the quotient test.
With a single zero-field layer an exact time-slice sign average gives a product of binary total variations on the other layers.
An explicit trial norm still fails at the same coupling even after continuous SU(2) averaging on every slice.
A winding test detects a positive but exponentially small derivative. No uniform bound over starts is obtained.

## Labels

**Conjectured** pending independent paper review for the reductions, estimates and examples. **Source-claims** for the use of a uniform quotient bound in YM-GLUE6. No measurements.

## Evidence

I used the GLUE6a schedule and geodesic cost and GLUE6b trial I, especially (1)–(4) and the direction-zero marginal. The source inspection below printed to the terminal. The dependent branch also repairs section-reference punctuation in both inputs.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '28,46p;141,171p' "$N/YM-GLUE6a-local-transport.md"
sed -n '28,88p;102,146p' "$N/YM-GLUE6b-trial-current.md"
git merge-base --is-ancestor 8aa02f8b7 HEAD
~~~

### 1. The conditional current on an orbit

Consider a finite torus and the global GLUE6 geodesic quotient. For \(T\) sweeps let \(p(w)\) be the normalized density of the entire draw history against product Haar. Let \(V\) satisfy \(\dot p+\operatorname{div}(pV)=0\) in an input direction. For example use GLUE6b trial I throughout. For a closed subgroup \(K\) of the site gauge group, use the same gauge on all new links at all stages. At a fixed start form
\[
 p_K(w)=\int_K p(gw)\,dg,\qquad
 V_K(w)=\frac{\int_K p(gw)\,(g^{-1})_*V(gw)\,dg}{p_K(w)}.      \tag{1}
\]
This transports every velocity back to the frame at \(w\) before averaging. The weights are conditional on the orbit, including the density. Uniformly averaging the velocities alone would give the wrong equation in general.

These isometries preserve product Haar. Changing variables in the weak continuity equation gives \(\dot p_K+\operatorname{div}(p_K V_K)=0\). Every gauge-invariant terminal expectation is unchanged. Integrate out overwritten variables and condition the terminal velocities on the surviving outputs under \(p_K\) if desired. For \(J\) the supremum of the absolute directional derivative over invariant one-Lipschitz terminal tests,
\[
 J\le E_{p_K}\sum_{e\ {\rm terminal}} |(V_K)_e|
       \le E_p\sum_{e\ {\rm terminal}} |V_e|.                 \tag{2}
\]
Both the extra conditioning and enlargement of \(K\) can only decrease the integrated norm by Jensen and Haar invariance. An infinitesimal site gauge may be subtracted in the cost after averaging, with all changed links counted. Smooth invariant approximation and geodesic integration are as in GLUE6a §5. A finite change needs a bound along the path. We use global orbit operations and the full law here, without holding a gauge-dependent common exterior fixed.

### 2. Erasing old inputs before testing the stabilizer

Use direction zero as time, \(t\) modulo the period \(L\), and \(x\) transverse. The eight stages are ordered by direction then by parity of the sum of all four anchor coordinates. Use even tori large enough for GLUE6a. Stage one redraws even direction-zero links with independent fields
\[
 h_{tx}=\beta S_{tx},\qquad S_{tx}=\text{sum of the six parallel staples}.
\]
Stage two redraws the odd direction-zero links using these new even links and the old transverse links \(A\). It never uses the old odd parallel links again. No later factor uses any old direction-zero value. Consequently the entire history law factors through the effective start \(D=(h,A)\). We can allow the \(h\)'s to be independent ambient four-vectors in this formula. Realizability is needed only when applying a bound to actual Wilson starts. Gauge transformations act on \(h\) by the same left and right multiplications as on its output link. The law is covariant in \(D\).

Let \(K\) stabilize \(D\). Invariance gives for every invariant test \(f\)
\[
        D_\eta E_D f=D_{\Pi_K\eta} E_D f,\qquad
        \Pi_K\eta=\int_K g_*\eta\,dg .                        \tag{3}
\]
Here \(\eta=(\eta_h,\xi)\) gives field variations and transverse link velocities, the latter in a left-invariant frame. For trial I the same projection holds for the current in (1). The one-link Poisson solution commutes with orthogonal changes of quaternion frame by its sphere equation and uniqueness up to a constant. The propagated velocities are linear in \(\eta\). Thus at a stabilized start \(p_K=p\) and \(V_K=V[\Pi_K\eta]\). This also applies to the weighted rotation of GLUE6b (6) for its prescribed class, by covariance of the product and its logarithmic velocity. In particular constant conjugations kill the physical tangents at a central raw start, since quaternion link tangents there are imaginary and their adjoint averages vanish.

**Noncentral example.** Take \(A=1\) and zero fields \(h=0\). The stabilizer contains independent \(q_t\in SU(2)\) constant across each transverse slice. The action on \(\eta_{h,tx}\) is \(q_t\eta_{h,tx}q_{t+1}^{-1}\), with zero average even for a real variation. Transverse velocities transform by conjugation, also with zero average. Hence \(J=0\) and trial I after (1) is identically zero for every direction and every \(T\).

For periods divisible by four, realize this effective datum by choosing at odd anchors
\[
 U_0(t,x)=s(x)Q_{t,x\bmod 2},\qquad
 s(x)=(-1)^{\sum_{j=1}^3\lfloor x_j/2\rfloor}.
\]
The quaternions \(Q\) are arbitrary. The old even links are irrelevant. Opposite neighbors have equal parity vectors and opposite signs, so every first field vanishes. With even links one and \(Q_{0,\hat1}=i,\ Q_{0,\hat2}=j\), the two squares based at the origin in the \(0,1\) and \(0,2\) planes have holonomies \(-i,-j\) for time-first traversal. They do not commute. A common rotation cannot make them commute. The effective stabilizer is strictly more useful here than testing the raw configuration alone.

### 3. A neighborhood with a quantitative bound

Write \(D_\eta\) for the fixed ambient field direction and fixed left-frame transverse direction. For each event let \(a_e(\eta)=|\eta_{h,e}|\) at the first stage of the first sweep. At subsequent events let it be \(\beta\sum_r|\xi_r|\) over occurrences of old transverse pins in that event's six staples, zero after their erasure. Put \(a(\eta)^2=\sum_e a_e(\eta)^2\). For a physical unit one-link input direction, \(a(\eta)\le\sqrt{18}\,\beta\). Distinct link partners share at most one square, and at most eighteen partners read the link before overwrite, counting first-field reads.

Let \(S_\eta=D_\eta\log p_D\) at a fixed history. Each increment is the corresponding exponent derivative minus its one-link conditional mean. It has conditional variance at most \(a_e(\eta)^2\). In time order these are martingale differences, giving \(E S_\eta^2\le a(\eta)^2\). In a second direction \(u\), differentiating \(S_\eta\) gives centered mixed exponent derivatives minus conditional covariances. The mixed exponent at one event is bounded by \(a_e(u)a_e(\eta)/\beta\) for \(\beta>0\). This follows by the product rule for unit quaternions, including two derivatives on the same old pin in left frames. At the first stage the mixed exponent is zero in effective coordinates. Cauchy on the covariance terms and on \(E|S_u S_\eta|\) now gives
\[
 \int |D_u D_\eta p_D|\le(2+1/\beta)\,a(u)a(\eta).           \tag{4}
\]
For the centered mixed terms use conditional standard deviation at most the bound on the uncentered exponent derivative, then sum over events.

When \(\eta\) is supported on the reads of a single starting link, mark those events and all their descendants. Write \(m\) for the number of their terminal links. One may take \(m\le 4(16T+1)^4\) by propagation at most one anchor step per stage. For any fixed complementary history the mixed derivative integrates to zero over marked draws. Indeed the complementary marginal is independent of the \(\eta\) change for every nearby \(D\), even when \(u\) changes that marginal. Use a fixed support of allowed reads along the comparison path. Subtract the midpoint of the range of \(f\) with the complementary draws fixed. This range has length at most \(\pi m\). Thus (4) holds for the mixed derivative of the test expectation with extra factor \(\pi m/2\). There is no whole-torus oscillation cost.

Along a path from \(D_0\) to \(D\) write \(\delta=\int a(\dot D)\). Hold the coefficients of \(\eta\) fixed during this comparison, choosing them from the physical input at the **endpoint**. If (3) kills this direction at \(D_0\), then
\[
 J_D(\eta)\le\frac{\pi m}{2}(2+1/\beta)\,a(\eta)\,\delta.    \tag{5}
\]
This bounds the response by a mixed score. It does not assert the same bound for the particular triangular speed norm. Field interpolation and simultaneous shortest transverse geodesics give a computable \(\delta\). Alternatively, interpolate physical links. For root sum of squared link distances \(d_2\), this gives \(\delta\le18\beta d_2\), since the nonnegative read-incidence matrix has row and column sums at most eighteen, with the first-stage field speed bounded by the corresponding row sum of input speeds times \(\beta\). Only links read before erasure matter. A gauge may first align the starts. This is an extensive distance when errors are spread throughout the volume.

At \(T=1,\ \beta=11949/5000\), all unit directions have \(J<1/5\) within \(\delta\le10^{-8}\) of the effective example above. Indeed \(m\le334084,\ \pi/2<2,\ 2+1/\beta<5/2,\ \sqrt{18}\beta<11\), and \(2\cdot334084\cdot(5/2)\cdot11\cdot10^{-8}<1/5\). This includes physical \(d_2\le10^{-10}\) since \(18\beta<44\). The radius is intentionally conservative. For nearby one-link changes entirely within this neighborhood the same rate applies to finite geodesic transport. A geodesic between two distant center values is not covered just because its endpoints have a stabilizer.

### 4. A computable partial orbit at the target coupling

Use the gauge subgroup of independent center signs at the time slices. It acts on direction-zero links by layer signs \(\sigma_t\) with \(\prod_t\sigma_t=1\), and fixes transverse links. Suppose \(h_s=0\) on a whole layer \(s\). Change one odd direction-zero input there. Only the six corresponding first-stage field directions are affected, each of length \(\beta\). Put
\[
 B_t=\sum_x h_{tx}\cdot X_{tx},\qquad
 F_t^\pm(X_t)=e^{\pm B_t}/\prod_x Z(h_{tx}),\qquad
 \tau_t=\tfrac12\int|F_t^+-F_t^-|\,dX_t ,
\]
where \(X_t\) lists the first-stage draws at time \(t\). The factors after stage one transform covariantly and have unchanged density under these signs for fixed transverse starts. At a fixed history the posterior signs for \(t\ne s\) are therefore independent with means \(\tanh B_t\), and \(\sigma_s=\prod_{t\ne s}\sigma_t\). The averaged law has independent first-stage layers with densities \((F_t^++F_t^-)/2\) off \(s\) and Haar at \(s\).

In (1) the pulled-back trial I velocity at \(gw\) is exactly \(\sigma_s V(w)\). In fact the transformed effective fields are \(\sigma_t h_t\), but only the zero layer has an incoming variation. At other first-stage draws trial I is zero for any field, and later updates read no old direction-zero inputs. Linearity and covariance propagate this sign. Consequently
\[
 V_K(w)=V(w)\prod_{t\ne s}\tanh B_t,\qquad
 E_{p_K}\left|\prod_{t\ne s}\tanh B_t\right|=\prod_{t\ne s}\tau_t.       \tag{6}
\]
Only the multiplier factors this way. One cannot multiply an arbitrary terminal velocity norm by its mean without checking dependence.

There is also a direct score upper bound for every \(T\). The averaged score is \(\left(\sum_x\eta_{h,sx}\cdot X_{sx}\right)\prod_{t\ne s}\tanh B_t\), by the same sign computation. Given all other first-stage draws, the six affected draws are independent Haar. Realize later updates by independent seeds and keep those seeds fixed. Varying these six draws changes only their terminal descendants, so the test oscillation is at most \(\pi m\). Subtract a constant in this range chosen to have worst error at most \(\pi m/2\). The first factor is centered with variance \(6\beta^2/4\). It follows that
\[
 J\le \frac{\pi m\sqrt6\,\beta}{4}\prod_{t\ne s}\tau_t .       \tag{7}
\]
For any other layer one may use \(\tau_t\le\min(1,\|h_t\|_2)\). Interpolate between the two fields along the straight segment. The product score has variance at most \(4\|h_t\|_2^2\) by independence, and total variation pays half its absolute integral. Thus two zero layers already kill the specified direction for arbitrary transverse pins. More generally, at the target coupling with \(T=1\), twenty-four other layers of field norm at most \(1/2\) suffice for \(J<1/5\), since \(334084\cdot6\cdot2^{-24}<1/5\) and \(\pi/4<1,\sqrt6\,\beta<6\). This allows arbitrarily strong other layers. Such data occur by using the canceling construction on the weak layers and perturbing their old odd links slightly. Each layer norm includes all even spatial anchors. The test is not an estimate for typical large spatial volumes.

### 5. Failure of this partial average on another noncentral start

Take a hypercube of side \(L\ge56\) divisible by four, \(A=1\), and the noncommuting example of §2 on layer zero only. Put all direction-zero links on the other layers equal to one. Use trial I at \(T=1\) and a unit tangent of an old odd direction-zero link at \(t=0\). All six marked draws have the velocity (3) of GLUE6b with \(v=\beta d\). The other times on their lines have zero velocity. These facts hold also before multiplying by (6) under the averaged law, because the variation has no other direction-zero layer as a descendant during the first two stages.

On the six lines the resulting integrated speed is exactly
\[
                  \frac{16\beta}{3\pi}\prod_{t\ne0}\tau_t .   \tag{8}
\]
Indeed the marked speeds depend only on layer zero, independent of the multiplier under the averaged law. The same quantity lower bounds the cost after any infinitesimal gauge subtraction supported in the GLUE6a local region, by the open arcs of GLUE6b §3. Their endpoints are outside that support. Here (1) was a global sign average. The support restriction concerns only a subsequent subtraction in the speed cost. No unrestricted gauge minimum is asserted in (8).

Every other layer has \(L^3/2\) fields of length \(6\beta\). Using the square root overlap,
\[
 1-\tau_t=\int\min(F_t^+,F_t^-)
 \le\int\sqrt{F_t^+F_t^-}=Z(6\beta)^{-L^3/2}.
\]
Here the argument of \(Z\) denotes its radius. By pairing antipodes and the second Haar moment, \(Z(6\beta)\ge1+(6\beta)^2/8>2\) at the target. Therefore the product is at least \(1-(L-1)2^{-L^3/2}>1/2\), using \(2^L>2(L-1)\). Even half of \(16\beta/(3\pi)\) exceeds one at \(\beta=11949/5000\). This rejects that field norm at a realizable start after the time-slice **sign** average. The complete gauge group can still lower it. Unlike the untouched remote Haar in GLUE6b, the remote draws in this example are biased and enter the multiplier. No winding-angle independence argument is used.

### 6. Continuous slice averaging still leaves a direction

Keep the example of §5, choosing \(o=\hat 1\) at time zero so that its old link is imaginary and \(d=1\) is a legitimate unit tangent. Enlarge \(K\) in (1) to all independent slice rotations \(q_t\in SU(2)\). These preserve \(A=1\). Write \(a=6\beta\) and \(C_t=\sum_x X_{tx}\) for \(t\ne0\). The only factors in \(p(qw)\) that depend on \(q\) are proportional to
\[
            \prod_{t=1}^{L-1} \exp[a\operatorname{Re}(r_t C_t)],
            \qquad r_t=q_{t+1}^{-1}q_t,\quad q_L=q_0 .       \tag{9}
\]
This follows by cyclicity of real part and covariance of every later draw. The missing layer opens the ring. Under product Haar, \(q_0,r_{L-1},\ldots,r_1\) are independent Haar by successive right multiplication. Under the posterior, \(q_0\) remains Haar and the \(r_t\)'s are independent tilted variables with means
\[
       E[r_t\mid w]= A_1(a|C_t|)\,\bar C_t/|C_t|,
\]
where \(A_1(r)\) is the mean first coordinate under the unit-sphere tilt of parameter \(r\) and the value at \(C_t=0\) is zero.

As in §4 the pulled-back current is the same linear rule with \(d\) replaced by \(q_0^{-1}d q_1\). All nonzero first-stage velocities arise at zero field. Using \(q_1=q_0 r_{L-1}\cdots r_1\), the posterior mean input is
\[
       d_{\rm av}=\operatorname{Re}(d)
                    E[r_{L-1}\mid w]\cdots E[r_1\mid w].       \tag{10}
\]
The quaternion order matters. Thus imaginary tangents disappear, while a real tangent survives. Under \(p_K\) the norms \(|C_t|\) have their original independent laws, since the layer rotations preserve each norm. The first layer is still independent Haar. Consequently (8) for the enlarged group and \(d=1\) becomes exactly
\[
        \frac{16\beta}{3\pi}\left(E A_1(a|C_1|)\right)^{L-1}.   \tag{11}
\]
Here the expectation can use the sum of \(n=L^3/2\) independent draws tilted along the real axis with parameter \(a\). As before the marked lines have no other moving times, so local gauge subtraction still pays at least (11). The same score calculation as in (7) gives an upper bound for \(J\) by replacing its product with \(|\operatorname{Re}d|(E A_1(a|C_1|))^{L-1}\). These are different uses of (10).

For completeness, \(A_1(r)\ge1-3/(2r)\) for positive \(r\), by the gamma comparison in GLUE6b §5. Here \(a>14\), hence \(A_1(a)>5/6\). The real part of \(C_1\) has mean greater than \(5n/6\) and variance at most \(n\). By Chebyshev,
\(\Pr(|C_1|<n/2)\le9/n\). On its complement \(A_1(a|C_1|)\ge1-3/(an)\ge1-1/n\), and the mean coordinate is always nonnegative by pairing antipodes. The power in (11) is therefore at least
\[
                   (1-10/n)^{L-1}\ge1-10(L-1)/n>1-20/L^2 .
\]
This is greater than one half on the stated tori. Even the continuous slice average fails this particular trial norm at the target. Site-dependent rotations inside the slices are a larger group and could have a different effect.

### 7. The remaining real direction has a physical witness

On the same example a small part of this direction is visible even to the **full** gauge quotient. Test the sum of the real parts of the six straight winding products on the marked lines. This is invariant and one-Lipschitz for the sum metric because the lines are disjoint, and thus for the global quotient. No higher-stage transverse draws enter this expectation.

Write \(m_1=A_1(a)\). At other times a marked line has mean \(m_1\) at a stage-one anchor. At a stage-two anchor its mean is the real scalar
\[
 m_2= E[A_1(\beta |S|)\operatorname{Re}S/|S|],
\]
where \(S\) sums six independent stage-one quaternions tilted by \(a\) along the real axis. Imaginary parts vanish by conjugation symmetry. Relative to the six Haar variables their joint density is proportional to \(\exp(a\operatorname{Re}S)\). Pairing \(S,-S\) shows \(m_2>0\). Also \(m_2\le m_1\) by \(|S|\le6\) and monotonicity of \(A_1\), whose derivative is a variance.

The first two stages are independent across time layers. On layer zero each marked link has mean derivative \(\beta/4\) in the real direction by the Haar second moment. The others are unchanged. Taking products of the means gives the exact test derivative and therefore
\[
        J\ \ge\ (6\beta/4)\,m_1^{L/2-1}m_2^{L/2}>0 .          \tag{12}
\]
This explains why the real component cannot be removed altogether by enlarging the gauge average. It is a weak lower bound. Integrating the derivative of \((1-t^2)^{3/2}e^{at}\) on \([-1,1]\) gives \(3m_1=aE(1-t^2)\le2a(1-m_1)\) for the tilted real coordinate \(t\). Thus \(m_1\le2a/(2a+3)<10/11\) since \(a<15\). The right side of (12) is below \(4(10/11)^{55}<1\) by the binomial theorem and tends to zero with increasing side. It cannot reject contraction.

## Not done / not checked

**GAP:** no uniform control for general transverse data and large first-stage fields. Equation (5) is useful only for closeness to a stabilizer in the stated norm. Equation (7) covers particular input directions. The failed upper estimates (8) and (11) do not falsify a quotient rate. A vanishing tangent at a center start does not bound a finite center flip. No physical-scale contraction, transfer conclusion at the target, or continuum implication is established. This is a paper derivation awaiting review.

## Resume here

Check the old-input erasure, the mixed derivative centering at fixed unmarked histories, and the sign constraint in (6). Recheck the order in (10) and the alternating stage count in (12). For site-dependent gauges one must include later conditional factors that read old transverse pins. A first test would integrate all gauge rotations at a marked star with those factors present and check how much of the surviving real tangent in (11) remains.
