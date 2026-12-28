# YM-SEED8. Exact buffer redraw and a retained obstruction at every fixed positive coupling

## Result

In the first SEED7 experiment one may exchange the retained inner fields, change the label, and redraw **both** buffers. The optimal stationary flip mass on these retained coordinates is their overlap with the exchanged law. The choice minimizing the two-run label product instead resamples the orientation with its exact conditional probabilities. The integrated test then compares two ordinary, unheated Wilson marginals, even at positive heat.

Let d be the distance in anchor layers between the retained inner and outer boundaries. There are \(d-1\) completely deleted layers. For \(0<\beta<2/9\) the resampled label product has expectation at most
\[
                    8n(9\beta/2)^{2d},\qquad n\le108s^3 ,
\]
where n counts the inner skin links. For **every fixed \(d\ge1,\ \beta>0\)** the best flip mass nevertheless tends to zero exponentially in \(s^3\). This second result allows any way of regenerating the hidden buffers after that prescribed retained exchange. Only retained, gauge-invariant measurements are used in its proof. The two statements concern different width schedules.

## Labels

**Conjectured** pending independent review. **Source-claims** for the cited earlier arguments. Paper only, without acquisition or formal verification. Three parallel same-family analyses contributed the orientation comparison, the small-coupling estimate and the reverse convolution construction.

## Evidence

SEED7 at b1ef6e976 supplies the true sign experiment. SEED3 §3 cancels row normalizers in a related four-entry statistic. R552cp and R552cq distinguish a raw cut from a conditional repair on a single spatial slice. Here all four-dimensional buffer links are integrated. The small-coupling comparison uses R136 (2) and the type of conditional estimate in GLUE6h. The convolution multipliers are those of R552ch §1.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show b1ef6e976:"$N/YM-SEED7-classifier.md" | grep -n '^###'
git show b1ef6e976:"$N/YM-R136-ball-transport.md" | head -21
git show b1ef6e976:"$N/YM-GLUE6h-framed-shells.md" | head -34
git show b1ef6e976:"$N/YM-R552ch-wilson-seam.md" | sed -n '25,53p'
~~~

### 1. Retained law, move and restoration

Use the ordinary periodic Wilson probability proportional to \(\prod_f e^{-\beta P_f}\) against product probability Haar, \(P_f=1-\operatorname{ReTr} U_f/2\). The sides are \(4s,8s,8s,8s\) with integer \(s\ge8\). Let \(B_k=[-k,s-1+k]^4\), taking all positive links by anchor. The one-anchor boundary is \(\partial_k\). Let \(X=\partial_i,\ Y=\partial_j\), \(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le j\le s\). There are no earlier neighbor pins.

For \(1\le d\le j-i\) split a complete field into
\[
 I=B_i,\qquad H=B_{i+d-1}\setminus B_i,\qquad
 O=B_{i+d-1}^{\,c},\qquad E=\partial_{i+d}\subset O .
\]
The same letters denote readings. I contains X, O contains Y. For a pair of fields keep \((I_+,O_+,I_-,O_-,J,z)\), integrating out \(H_+,H_-\). Here J is the independent fair label and z is the time-u noisy reading of \(X_J\) from SEED7, with \(z=X_J\) at zero. The retained involution exchanges \(I_+,I_-\) and toggles J, leaving both O and z fixed. In particular the entire noisy likelihood, or hard constraint, is unchanged.

For one field split the action into factors on I alone, O alone and the remaining product \(L(X,H,E)\). Include every remaining face once, also direct I–O faces at \(d=1\). The anchor range is one, so only X and E of the retained fields enter L. Put \(T(x,e)=\int L(x,h,e)\,dh\). Thus the one-field retained density has the form \(f(I)T(X,E)g(O)\), with normalization absorbed. The original joint law A of the two retained field pairs is the product of these densities. Denote the exchanged density by \(A'\). The odds are
\[
 \frac{A'}A=
 \frac{T(X_-,E_+)T(X_+,E_-)}
      {T(X_+,E_+)T(X_-,E_-)} .                                    \tag{1}
\]
The label and observation factors cancel, so these are also the odds in the experiment conditional on the retained two-point orbit. The same odds apply given the actual ordered Y readings and z since those data are invariant. The averaged mass calculations below integrate those observations back out.

After choosing the output orientation, for **each output copy** draw h independently with law
\[
                      L(X,h,E)\,dh/T(X,E) .                       \tag{2}
\]
Use the output inner reading and that copy's unchanged exterior. This is the disintegration of the Wilson field because observation factors are constant on the hidden fiber. An invariant retained transition followed by (2) is therefore stationary for the full conditional experiment. On rejection one can also keep the old hidden fields if the accept rule uses only retained variables. Independent restoration does not mean that buffers have their unconditional laws. A separately equilibrated interior at different pins would not implement (2).

### 2. Maximum flip mass and minimum label product

Any stationary move whose only changes to the retained variables are identity or the prescribed exchange has mean flip probability at most
\[
             \alpha_{\max}=\int\min(A,A')=1-\operatorname{TV}(A,A').
                                                                    \tag{3}
\]
Indeed the retained flip submeasure and its image are both dominated by the stationary law, even if the decision observes hidden links. Accepting with probability \(\min(1,A'/A)\) attains this bound with (2).

For the two independent runs from a common stationary start use the **conditional orientation refresh** (Barker rule), flipping with probability \(A'/(A+A')\). The mean flip probability and label product are
\[
 \alpha_{\rm B}=\int\frac{AA'}{A+A'},\qquad
 D=E[J_1J_2]=1-2\alpha_{\rm B}
          =\int\frac{(A-A')^2}{2(A+A')}.                          \tag{4}
\]
In fact the new conditional mean is \(J(A-A')/(A+A')\). Squaring and symmetrizing gives (4). This is the minimum label product among stationary transitions preserving this orbit, including transitions using the hidden state. The mean output label given the orbit is fixed by stationarity. Conditional Jensen bounds the square of the transition mean from below by the squared orbit mean, attained by the refresh. For \(A=A'\) a forced flip always succeeds and still gives label product one. Thus maximizing the flip mass alone can be misleading.

One has \(\operatorname{TV}^2\le D\le\operatorname{TV}\) by Cauchy–Schwarz and the pointwise bound on the normalized difference. No crossed plaquette involving H is read by these tests. Equation (3) remains an upper bound for that retained flip after projecting onto any smaller readings, using the overlap of the projected laws. This follows by monotonicity of TV.

Here is a sharper comparison to the actual unheated SEED4 loss. By (1) only X,E matter in the likelihood ratio. Condition on independent outer readings \(e,e'\) and let \(p,p'\) denote the conditional X densities. With \(m=(p+p')/2,\ v=(p-p')/(p+p')\), write \(g=E_m v^2\). Given these outer readings the quantity in (4) is
\[
 D_{e,e'}=E_{m\otimes m}\frac{(v-v')^2}{1-vv'},\qquad
            \frac{2g}{1+g}\le D_{e,e'}\le 2g-g^2 .                \tag{5}
\]
Here \(v'\) is the same function of the second draw. Indeed the two products are \(p(x)p'(x')\) and \(p'(x)p(x')\). For the lower bound use Cauchy–Schwarz with \(E(v-v')^2=2g\) and \(E[(v-v')^2(1-vv')]=2g+2g^2\). For the upper bound expand
\(1-D_{e,e'}=E[(1-v^2)(1-v'^2)/(1-vv')]\) in powers of \(vv'\). All integrated terms are squares and the first is \((1-g)^2\). The densities are strictly positive and continuous at the fixed regulator. Averaging gives
\[
               G(X;E)\le D\le 2G(X;E)-G(X;E)^2 .
\]
At \(d=j-i\), E is the original Y. Smaller d tests a closer outer reading. At zero heat \(D\le2\epsilon-\epsilon^2\), \(\epsilon=1/150000\), suffices by SEED7 (2) for the first optimal mean-affinity budget, also with the specified averaging over i,j. A large D for a **closer** reading does not refute the original test.

### 3. A finite-width bound for small coupling

Put \(\gamma=9\beta/2<1\). Conditional on any common fixed links and two different exterior assignments, a free link at anchor distance at least h from the exterior has chordal \(W_1\) between the marginals at most \(2\gamma^h\). To see this, each of the 18 co-plaquette incidences changes the conditional quaternion field by at most \(\beta\) times the chord displacement. R136 (2) gives conditional transport coefficient \(\beta/4\). If one common pinned quaternion lies inside the closed unit ball, the same bounds hold by norm submultiplicativity and linearity in each link, using conjugation on reversed links.

For precision, minimize expected sum of free-link distances over couplings of the two finite conditional laws. Compactness gives a minimum. Recoupling one link by conditional optimal transport with all others fixed cannot reduce this sum. Thus each expected distance is bounded above by its row applied to the other expected distances, including the pin distances. Conditional plans can be chosen measurably, or approximated by finite partitions of the compact sphere. Iteration stops a path at its first pin. Each step costs \(\gamma\) times a transition probability, pins with different values cost at most two, and a hit there requires at least h steps. Paths not yet stopped give vanishing remainder. The argument uses maximum distance in anchor coordinates, where a step changes each coordinate by at most one.

For fixed \(e,e'\), reveal X in the same order in both laws, comparing next-link densities a,b at a common prefix. The full exterior may be fixed since E shields the interior. The remaining distance to different pins is at least d, hence \(W_1(a,b)\le2\gamma^d\). Also
\[
                      {\rm Lip}\log(a/b)\le36\beta\gamma^{d-1}.
\]
In fact extend the unnormalized pinned integrals along the straight quaternion chord for the link being revealed. The log derivative is the expected incident field. Couple the other links with this common chord value fixed. The six staples have three partner links each, with expected distance at most \(2\gamma^{d-1}\), including the direct exterior case at \(d=1\). The normalizers for a,b are constant along the chord. This proves the stated bound.

The symmetric KL divergence of a,b is thus at most \(72\beta\gamma^{2d-1}\) by pairing the log ratio with \(a-b\). It dominates eight times the affinity loss by \((t-1)\log t\ge4(\sqrt t-1)^2\). Integrate the conditional affinities backwards along the common prefixes. With \(n=|X|\le108s^3\), this gives
\(F(p,p')\ge(1-9\beta\gamma^{2d-1})_+^n\).
The pair affinity in (4) is \(E_{e,e'}F(p,p')^2\), and D is at most twice its loss. Consequently
\[
                 D\le36n\beta\gamma^{2d-1}=8n\gamma^{2d}.           \tag{6}
\]
For the first threshold it suffices to take
\(d\ge\log(8n/(2\epsilon-\epsilon^2))/(2\log(1/\gamma))\)
rounded up within the available separation. This control does not apply at growing \(\beta\).

### 4. A retained test through d layers for every fixed positive coupling

We now show that for fixed \(d\ge1,\ \beta>0\), the overlap (3) tends to zero exponentially in \(s^3\), even with the entire middle removed. The constants may be poor. The construction transports a polynomial observable backward through d **electric convolutions** after compensating all unwanted local weights. Only the bottom and top tests are observed.

Use the positive time face of \(B_i\), calling its time zero in local coordinates. The parallel upper face is at time d. Center a spatial unit plaquette well inside these faces and let T now denote its normalized real trace on the upper face. We work in one field. Normalize every face weight to \(K(U)=e^{-\beta P(U)}/J_0(\beta)\), \(J_0(\beta)=\int e^{-\beta P}\), so \(e^{-2\beta}\le K\le e^{2\beta}\). The change is an overall constant. The following sets are spatial edge labels identified between consecutive times.

* Let \(L_{d-1}\) be the four edges of the chosen square. Recursively \(L_{k-1}\) contains \(L_k\) and all edges on spatial plaquettes touching \(L_k\), with no further enlargement.
* For \(0\le k<d\), let \(W_k\) be the product of spatial face weights touching \(L_k\) at time k. In \(W_0\) also include the backward temporal faces under \(L_0\). Let \(E_k\) be the upward temporal face weights over \(L_k\), multiplied together. No face is counted twice. Put \(W_d=1,\ R_0=1,\ R_{k+1}=R_k/(W_k E_k)\). If M counts all removed faces, \(e^{-2\beta M}\le R_k\le e^{2\beta M}\).
* Write \(x_k\) for the spatial links at time k. For each site-gauge-invariant polynomial \(P_k\) on \(L_k\) and bounded test f independent of the integration coordinates \(x_k(L_k)\), in the sense of not reading them, one has
\[
 E[R_k W_k^{-1}P_k(x_k) f]
        = E[R_{k+1}(C_k P_k)(x_{k+1}) f].                         \tag{7}
\]
Here \(C_k\) is the product of normalized K convolutions on the indicated edges.

Indeed after multiplying the true density by \(R_k/W_k\), these coordinates occur only in \(E_k\). The previous upward factors have already been removed for \(k>0\) since \(L_k\subseteq L_{k-1}\). In the product convolution the temporal links act by endpoint gauge transformations on the next layer. Central convolution is equivariant under left and right translations, so \(C_kP_k\) retains site invariance and those transformations drop out. This is a Haar integration identity, with no gauge-fixing Jacobian or independence assumption on temporal links. It also holds with untouched observations conditioned, by inserting any bounded function of them.

For each \(j=0,1,2\) start from \(P_d=T^j\). Going backward choose invariant polynomials with
\[
                  \|C_kP_k-W_{k+1}^{-1}P_{k+1}\|_\infty\le\delta .
\]
The target lives on \(L_k\). Approximate its inverse weight factor by an exponential Taylor polynomial in the sum of face prices, uniformly on the compact domain. Then invert \(C_k\) on the finitely many matrix coefficients involved. Each multiplier \(I_{l+1}(\beta)/I_1(\beta)\) is positive for \(\beta>0\). The inverse commutes with the gauge action on the finite representation blocks. This construction is finite, without a claim of numerical stability.

The three resulting lower observables \(F_j=W_0^{-1}P_0\) use only the retained lower spatial patch, the backward spatial layer and the joining temporal links. Iterating (7) yields
\[
        |E[F_j f]-E[R_d T^j f]|\le d\delta e^{2\beta M}              \tag{8}
\]
for \(|f|\le1\) reading the upper square or the other replica, also conditional on disjoint patch readings. Each substitution costs at most \(\delta\) times the corresponding deletion factor. All intermediate coordinates have disappeared from the observable on the left.

### 5. Exponential separation on the retained law

In the plus retained field measure \(Z=F_2-2F_1 T+F_0 T^2\). Under A its conditional mean in absolute value is at most \(4d\delta e^{2\beta M}\) by (8), since the ideal combination is zero. Under \(A'\) its lower patch comes from the minus copy and its upper square from the plus copy. The mean is at least
\[
 E[R_d^-(T_--T_+)^2]-4d\delta e^{2\beta M}
             \ge e^{-2\beta M-12\beta}/4-4d\delta e^{2\beta M}.
\]
For the lower bound condition on everything except one upper square link in the plus copy. Its conditional density dominates \(e^{-12\beta}\) times Haar by the six incident plaquettes. The Haar normalized trace has mean zero and second moment \(1/4\). The deletion factor belongs to the other copy. These estimates still hold given earlier pairs of patch readings if none reads any of the current integration coordinates or the chosen upper link, under either assignment. The averaging is over original fields, with label and observation marginalized.

Choose \(\delta=e^{-4\beta M-12\beta}/(64d)\), \(C=\max(1,\max_j\|F_j\|_\infty)\). The gap in conditional means is at least \(e^{-2\beta M-12\beta}/8\). Since \(|Z|\le4C\), the conditional TV distance on the retained patch readings is at least
\[
                            \tau=e^{-2\beta M-12\beta}/(64C)>0.
\]
The needed spatial anchors lie within max distance \(d+2\) of the square base, by the single enlargement per step. Choose centers at spacing \(2d+6\) away from corners with the indicated margin. There are \(N\ge c_d s^3\) for all sufficiently large s. All integrations for one comparison are then disjoint from the previous readings. This does not presume independent patches under either law.

At every common previous history conditional affinity is at most \(\sqrt{1-\tau^2}\). Integrating backwards and projecting the retained laws onto the plus patch readings gives
\[
               \alpha_{\max}\le {\cal A}(A,A')
                            \le \exp(-N\tau^2/2).                  \tag{9}
\]
The data-processing direction here is that projection increases affinity. Thus D tends to one by (3)–(4), including for a one-layer redraw. These observables survive separate consistent gauge transformations on the retained patches. More generally the projected obstruction applies to a stationary flip for which these readings have exactly the indicated exchange, even if hidden variables are regenerated differently.

For fixed d the estimates can be made uniform on compact subintervals of \(0<\beta<\infty\). First choose the smallest indicated tolerance over the interval. Choose Taylor degrees successively with the previously obtained uniform polynomial norm bound. The finite multipliers have strictly positive minima on that compact interval. This yields finite uniform C. The argument gives no useful rate in a growing d or in unbounded \(\beta\).

## Not done / not checked

**GAP:** Equation (6) is a small-coupling result. Equation (9) obstructs a particular retained assignment at fixed lattice separation, even after exact restoration. Neither determines the physical input at fixed L, where \(s=\lceil L/a_{\rm mesh}\rceil\) and the available separation grows. The other seven masks are outside these estimates. No failure of the physical gap follows from a low stationary flip rate at a closer retained cut.

For SEED2 use \(s=LM\) in the integer-length invocation, with the actual issued coupling, common success with all other costs and its matching, reconstruction, parity and divergence hypotheses. Eventual cutoff success at frequently returned outer volumes suffices. The fixed-parameter statements here involve no such return.

## Resume here

The sharp question about (3) concerns gauge-invariant correlations **between the retained patches**. Examine spatially smoothed curvature at growing separation as the bare coupling increases. A proof of small D at physical separation would still have to control all retained observables.
