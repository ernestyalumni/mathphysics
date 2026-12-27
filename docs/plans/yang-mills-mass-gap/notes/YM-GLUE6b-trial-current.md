# YM-GLUE6b. Two exact Wilson currents and a one-sweep obstruction

## Result

A triangular current solves the full history continuity equation of YM-GLUE6a for any number of rounds.
On an explicit center-valued start, one sweep at \(\beta=11949/5000\) costs at least \(16\beta/(3\pi)\) on six direction-zero lines, even after the allowed local gauge subtraction.
An explicit second current moves common draws and eliminates that charge on all six lines at this start.
On different lines the second current still costs more than \(3\beta-9/4=4.9194\).
For either trial even unrestricted torus gauge subtraction, counting every link, retains at least half the respective lower bound.
These reject particular upper estimates. The global quotient coefficient and the multiround sign at that coupling remain open.

## Labels

**Conjectured** pending independent paper review for the currents, bounds and scope below. **Source-claims** for the use of the transport test from YM-GLUE6a and the clustering consequence in YM-GLUE6. No new measurement.

## Evidence

I used the sweep, conditional history, geodesic cost and signed test of YM-GLUE6a §§1, 5 at c1466b2b1. In that worktree I inspected the following text. Output was to the terminal.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show HEAD:"$N/YM-GLUE6a-local-transport.md" | tail -40
git merge-base --is-ancestor c1466b2b1 HEAD
```

The companion clarification to §5 distinguishes measurable integrable gauge subtraction in the inequality from uniformly enclosable choices in the grid argument. The calculations here are analytic.

### 1. Trial I, a smooth triangular current

At one update write the density relative to unit quaternion Haar as
\(p_h(X)=e^{h\cdot X}/Z(h)\), \(h=\beta S\), with \(S\) the sum of six oriented staples parallel to the active link. The parameter velocity \(v\) includes the derivative through **all** current pins. Set \(a=E_h(v\cdot X)\). Use the round metric of radius one. Define
\[
 -\Delta u=e^{h\cdot X}(v\cdot X-a),\qquad
 W(X;h,v)=e^{-h\cdot X}\nabla u(X).                         \tag{1}
\]
The right side is centered under Haar. Then
\[
 \partial_v p_h+\operatorname{div}(p_h W)=0,\qquad
 E_h[W(X)X^{-1}]=0.                                         \tag{2}
\]
For the second identity pair with any imaginary quaternion \(b\). The integral reduces to the derivative of \(u\) along \(bX\) integrated against Haar, divided by \(Z(h)\). Left multiplication preserves Haar. The zero mean refers to the Lie algebra velocity. The ordinary four-vector mean of \(W\) need not vanish.

Here is an explicit construction regular also at zero staple. For each homogeneous term \(P_m\) of degree \(m>0\) in the ambient Taylor expansion in \(X\) of the right side of (1), use
\[
 u_m=\sum_{d=m,m-2,\ldots\,;\ d\ge1}
 \frac{\Delta_{\mathbb R^4}^{(m-d)/2}P_m}
 {\prod_{j=d,d+2,\ldots,m}j(j+2)}\ \bigg|_{S^3}.
\]
Indeed \(-\Delta P_d=d(d+2)P_d-\Delta_{\mathbb R^4}P_d\) on the sphere, by radial separation. Telescoping leaves \(P_m\) up to its Haar constant. Sum the \(u_m\). For the sum of absolute monomial coefficients each ambient Laplacian costs at most \(j(j-1)\) at degree \(j\), covered by \(j(j+2)\). The number of summands and any fixed number of derivatives cost only polynomial factors in \(m\), while the exponential series has factorial decay on compact parameter sets. The same holds for parameter derivatives since \(a\) is a ratio of smooth compact integrals with positive denominator. Thus the series and needed derivatives converge uniformly there. In particular \(W=0\) if \(v=0\), and
\[
             W(X;0,v)=(v-X(X\cdot v))/3.                   \tag{3}
\]

Starting with the unit input velocity on the one changed link, propagate \(v=\beta\,dS\) by the product rule and assign (1) to each new draw. Unselected nodes have zero velocity by autonomy. For the conditional product density, apply the input derivative plus the sum of the coordinate divergences of weighted velocities. Terms differentiating the later factors through earlier pins combine with their direct input derivatives into \(\partial_v p_h\) at each event. The remaining terms are precisely \(\operatorname{div}(p_h W)\) there, because earlier velocities do not depend on later draws. This proves zero **unaveraged** residual \(r_V\) in GLUE6a (8) for each shared history, also for \(T>1\). The same argument permits a conditionally divergence-free extra velocity at an event, provided its effect is propagated through subsequent reads.

### 2. A realizable center start

Use tori with all periods multiples of four, large enough for GLUE6a. Write a site as \((t,x)\) with \(x\) in the other three directions. Direction zero is the first sweep direction. Put every transverse link equal to one and every direction-zero link equal to
\[
             s(x)=(-1)^{\sum_{j=1}^3\lfloor x_j/2\rfloor}.
\]
This is periodic and \(s(x+\hat j)=-s(x-\hat j)\). Change the link at \((0,o)\) for a transverse site \(o\) of odd parity, with any ambient unit tangent \(d\) there. Its input geodesic speed is one.

The first two stages update direction zero, even anchors first. With the transverse starts fixed these stages factor by \(t\), since every staple reads the parallel link at the same \(t\). All first-stage fields are zero at the displayed start. The first-stage draws are independent Haar, and exactly six have parameter velocity \(\beta d\), at \(t=0\) and
\[
                  x\in M=\{o\pm\hat j:1\le j\le3\}.
\]
A second-stage link has field \(\beta\) times the sum of its six freshly drawn neighbors at the same \(t\). All direction-zero links are terminal after stage two. Later transverse factors integrate to one when evaluating their joint marginal. We use this actual marginal, without conditioning on later transverse outcomes. In GLUE6a (9) the expectation over the shared draws restores precisely this unconditional law.

### 3. The line cost and its scope

For each \(x\) consider the straight product of direction-zero links at that \(x\). An open arc covering the selected portion with endpoints beyond the allowed gauge support has unchanged velocity under infinitesimal gauge subtraction. The endpoint terms vanish and internal terms telescope. Its speed is bounded above by the sum of adjusted link speeds on the arc by bi-invariance. We can cut the periodic line far outside the selected region. Different \(x\)'s have disjoint links. This uses the entire collar and the full round metric.

For trial I, on each line of \(M\) only time zero moves. Indeed all other times have zero incoming derivative throughout the first two stages. Thus the expected cost on these lines is at least
\[
 6\,\frac{\beta}{3}\,E\sqrt{1-(X\cdot d)^2}
       =\frac{16\beta}{3\pi}.                               \tag{4}
\]
Here \(X\) is Haar and \(t'=X\cdot d\) has density \(2\sqrt{1-t'^2}/\pi\) on \([-1,1]\). The integral is \(8/(3\pi)\).

More generally, for **any** current solving the unaveraged continuity equation at one sweep, the sum of the six raw expected speeds at the marked links is at least (4). Test each marginal by the one-Lipschitz latitude \(\arcsin(X\cdot d)\). Its derivative in expectation equals \(\beta E[t'\arcsin t']=8\beta/(9\pi)\), by integration by parts against this density. One may first use \(\arcsin((1-\epsilon)t')\) with gradient at most one and pass to the limit. If the total raw expected speed on the other links of these six direction-zero arcs is \(D\), the reverse triangle inequality gives
\[
    \text{locally adjusted cost}\ \ge\ 16\beta/(3\pi)-D.      \tag{5}
\]
This includes all exact currents leaving the other times on the marked lines unmoved, regardless of adaptations elsewhere. It does not cover every triangular current with a positive lower bound. A sufficient scope condition for \(D=0\) is that a zero incoming parameter velocity always produces zero output velocity and only the actual pins feed each update. At the benchmark a passing exact current needs \(D>16\beta/(3\pi)-1\). With only a gauge-averaged residual bound the raw marginal test need not hold.

For **unrestricted** infinitesimal gauges on the torus use the eigenangle \(\arccos\operatorname{Re}H\) of the winding product \(H\), which is conjugation invariant and one-Lipschitz. For trial I a remote even-stage draw on the same line, e.g. at \(t=4\), is Haar and independent of the other times on that line and of the time-zero velocity. This statement only conditions on the required time layers, after unused draws have been marginalized. Start the product at time zero. Given the moving segment and its derivative, the holonomy is Haar by the remote factor. Its velocity times its inverse is the Lie velocity of the segment. The absolute angle derivative is the absolute dot product of this velocity with the unit imaginary axis of \(H\), uniform on \(S^2\). Its conditional mean is half the speed, since the axial cosine is uniform on \([-1,1]\). The two singular endpoints have probability zero. This gives half of (4) for full-torus adjusted cost, counting every affected link. It uses independence of the trial velocity from a remote factor, which is not implied by an arbitrary exact continuity equation.

### 4. Trial II, moving a common draw

Keep the same start class of the changed link, with relative time zero and the same six transverse neighbors. The rule below also defines a current for noncentral starting configurations in this class. One can use trial I in other classes. Write \(X_0,X_1,X_2\) for the three successive direction-zero links on a marked line. Times zero and two use stage one and time one uses stage two. The first two stages factor over time even for arbitrary transverse pins. Generate the time-one layer before the time-two layer, keeping the order within each layer. This is a reordering of independent conditional factors given the start. It does not move a transverse update ahead of its parents. It is not a claim that the current is adapted to the printed eight stages.

Use trial I through times zero and one. On each marked line \(X_1\) is unmoved. Let \(U=X_0 X_1\), \(K=-U^{-1}\dot U\), with the dot here denoting the transported velocity. At \(X_2\), whose incoming field \(h\) has zero parameter velocity, assign instead
\[
                        V_2=e^{-h\cdot X_2}\, K X_2.          \tag{6}
\]
This is a density-adjusted Killing field. The conditional weighted current is \(K X_2/Z(h)\) with \(K\) fixed before \(X_2\), so its divergence vanishes. Use (1) with the changed pin velocities for every subsequent update. All required marked links and their time-one direction-zero neighbors lie in the selected set. For the rest of a sweep (and further rounds if used), the resulting current again solves the full continuity equation. It is smooth, including at \(h=0\).

The speed of \(U X_2\) is \(|\dot U|\,|1-e^{-h\cdot X_2}|\). Conditionally its expected value is
\[
 |\dot U|\,\frac{\int |e^{h\cdot X}-1|\,dX}{Z(h)}
    =|\dot U|\,E_h|\tanh(h\cdot X)|\le|\dot U|\tanh |h| ,
\]
by pairing \(X,-X\). At the center start it vanishes identically. Choose gauges at the two intermediate sites to remove the velocities on the first two edges of the segment. Recursively solve for the generator at the next endpoint with the initial generator zero. The remaining third speed is then the segment speed, because the two external endpoints are fixed. At the benchmark all three speeds can therefore be removed simultaneously on all marked lines. These sites have selected stars and are disjoint across marked lines. This subtraction can charge transverse links. Equation (6) can also generate new motion when its output is read, an effect quantified next.

### 5. The neighboring lines reject trial II

At the center start let \(J\) be the union of the six-neighbor sets of all \(x\in M\) in the transverse lattice. It includes \(o\), is disjoint from \(M\), and with \(n_j\) the number of marked neighbors of \(j\in J\),
\(\sum_{j\in J} n_j=36\) by counting ordered incidences. Denote the direction-zero links at \(j\) by \(Y_t\) and their raw velocities by \(V_t\). Only \(V_0,V_2\) can be nonzero on this line. Both outputs use stage two. The velocity times inverse of \(Y_0Y_1Y_2\) is
\[
     V_0Y_0^{-1}+\operatorname{Ad}_{Y_0Y_1}(V_2Y_2^{-1}).  \tag{7}
\]
Condition on the first two direction-zero time layers \(t=0,1\) and the stage-one draws at \(t=2\), with all later transverse draws integrated out. The incoming parameter velocity for \(Y_2\) is now fixed, including all corrections (6). Its conditional law is still the heat bath. Thus the second term of (7) has mean zero by (2). Jensen bounds the expected segment speed below by \(E|V_0|\). This is a reason to specify the current at the **neighbors**, since an additional conditional rotation there could change that mean.

To lower bound \(E|V_0|\) use the derivative of the ordinary quaternion mean. At time zero the six incoming neighbors \(X_i\) of \(j\) are independent Haar and \(S=\sum_i X_i\). Define \(A(r)\) as the normalized mean first coordinate for density proportional to \(e^{rX^{(1)}}\). The conditional mean of \(Y_0\) is \(A(\beta |S|) S/|S|\), extended by zero at \(S=0\). There is no direct old-link contribution at stage two in this layer. Each marked first-stage density contributes the score \(\beta\,d\cdot X_i\). The conditional mean formula and simultaneous orthogonal invariance of the six Haar vectors give
\[
 \begin{aligned}
 E|V_0| &\ge d\cdot E V_0
  =\beta \sum_{i\ {\rm marked\ neighbor}}
       E[(d\cdot Y_0)(d\cdot X_i)]\\
 &=\frac{\beta n_j}{24} E[|S| A(\beta |S|)] .
 \end{aligned}                                             \tag{8}
\]
Indeed each scalar product expectation in the first line is \(E[Y_0\cdot X_i]/4\), and the six vector inner products have equal mean with sum \(E[|S| A(\beta|S|)]\). The first equality for the mean derivative follows from the raw continuity equation or the two-stage marginal directly.

For \(r>0\) one has \(A(r)\ge 1-3/(2r)\). The deficit \(u=1-X^{(1)}\) has density proportional to \(u^{1/2}e^{-ru}(2-u)^{1/2}\) on \([0,2]\). Relative to the gamma density on the positive half-line the extra factor, extended by zero, is decreasing. Its covariance with \(u\) is nonpositive by taking two independent copies, so the deficit mean is at most \(3/(2r)\). Further,
\[
 E|S|^2=6,\qquad E|S|^4=36+4\binom62/4=51,\qquad
 E|S|\ge6^{3/2}/\sqrt{51}>2.
\]
Distinct cross products have zero covariance by centering and each has second moment \(1/4\). The lower bound follows from \(E|S|^2\le(E|S|)^{2/3}(E|S|^4)^{1/3}\) and \(216>204\). Summing (8) and applying the arc bound,
\[
 \text{local cost on }J\ \ge
 \frac{3\beta}{2} E[|S| A(\beta |S|)]
   >3\beta-9/4=24597/5000\quad(\beta=11949/5000).            \tag{9}
\]
All time-zero and time-two neighbors here fit within the initial selection radius three. No averaging over favorable external starts was used.

For unrestricted gauge subtraction, choose a remote **first-stage** time on each \(J\) line, for example \(t=5\) since its transverse parity is odd. In the early marginal that link is independent Haar, also independent of the segment and its velocity which use only times zero through two. No other times move on the line. The winding-angle argument in §3 now gives half of (9), still greater than one. In fact these winding observables have constant marginal distribution as the input varies, because the remote Haar link remains untouched. The expected **absolute** tangent speed can be large even when the derivative of every mean of that observable is zero. This is precisely why these estimates cannot lower bound optimal quotient transport.

## Not done / not checked

**GAP:** the obstruction in (5) imposes a cost on raw-exact fields with limited motion on the other times. The second obstruction uses (2) on the neighboring lines and the specified three-layer support. Neither is a theorem against all causal currents, anticipation, averaging the current over gauge fibers before taking norms, or a residual killed only after the terminal gauge average. For \(T>1\) the tested links are overwritten. No target upper contraction, continuum rate or stationary-response assertion follows. No measurements or independent review of this note.

## Resume here

Audit the product rule in (2), the reordering behind (6), and the conditioning in (7). To improve the trial, try a compensating conditional rotation at the neighboring stage-two outputs, or project the current over terminal gauge orbits before taking speed norms. Merely realigning the two displayed currents after the sweep cannot repair (4) and (9).
