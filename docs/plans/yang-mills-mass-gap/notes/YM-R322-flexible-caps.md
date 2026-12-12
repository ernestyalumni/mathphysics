# YM-R322 | A one-slice capacity bound using sums on straight stacks

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson law with probability Haar, coupling \(t\), even time period \(m\), spatial periods \(2m\) and \(V=(2m)^3\). Let \(X_0\) be the spatial field at time zero. As in YM-R300 (4) use a finite label \(A\) with positive priors \(\pi_a\) and smooth positive gauge-invariant likelihoods \(f_a\) on the full field having integral one under the Wilson probability \(\mu\) and pointwise mean \(\sum_a\pi_a f_a=1\). Write
\[
 \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
 \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}
\]
with the original all-link unit round metric and information in nats.

For integers \(b\ge2,\ m\ge4b\) take
\[
                               t\ge A_0 b^4                              \tag{1}
\]
with a sufficiently large absolute constant \(A_0\). Put \(\mathcal C=(X_{-b},X_b)\). The proposed estimate is
\[
 \boxed{\displaystyle
 I(A:X_0)\le I(X_0:\mathcal C)
            +C V b^{-3}\log t+C b^2 t^{-1}\bar E .}                    \tag{2}
\]
Consequently at \(\theta\ge C_0 b^2/t\),
\[
                \Gamma(\theta)\le 2K(b;m,t)+C V b^{-3}\log t .        \tag{3}
\]
Here \(K(b;m,t)\) is twice the log Wilson partition function at length \(b\) less the log partition function at length \(2b\), both at the original spatial sides \(2m\). Equations (2)–(3) extend YM-R318 to (1). The power of \(b\) in the temperature condition carries no logarithm.

If the separate periodic comparison \(K(b;b,t)\le C\log t\) holds for \(t\ge A_1 b^4,\ b\ge3\), the choice \(b=\lfloor c_1t^{1/4}\rfloor\) gives, for small enough fixed \(c_1>0\), sufficiently large \(t\) and \(m\ge4b\),
\[
 \boxed{\displaystyle
          \Gamma(\theta)/V\le C t^{-3/4}\log t
                       \qquad (\theta\ge C_2 t^{-1/2}) .}              \tag{4}
\]
This is a per-site estimate. It retains one factor of \(\log t\) from the entropy and the assumed cap price.

## Labels

**conjectured**. Paper extension of YM-R318. The new steps are a joint exponential moment for a deterministic set of faces, a choice of local witnesses and convex records that uses only sums along straight stacks, and a weighted curvature estimate using the time boundary. Equation (4) uses a separate periodic input. No measurement or formal replay.

## Evidence

### 1. A bound on every specified straight stack

For a plaquette \(p\) write \(d_p=|U_p-1|\) and \(c_p=d_p^2/2\). For **any fixed set** \(F\) of distinct unoriented plaquettes one has
\[
       \log\mathbb E_\mu\exp\!\left(\tfrac t4\sum_{p\in F}d_p^2\right)
                       \le C_* |F|\left(1+\frac{\log t}{m}\right).     \tag{5}
\]
Indeed assign \(t/2\) to the **union** of the four-dimensional unit cells incident to the faces of \(F\), \(t\) elsewhere, each cell contributing one quarter of its coefficient to each incident face. Every requested face has its whole coefficient lowered to \(t/2\), and all other coefficients can only decrease. If \(n\) distinct cells were used then \(n\le4|F|\). By the four-axis Hölder argument of YM-R318 Section 2 the altered integral divided by the original one is at most
\[
                   \left(\mathcal Z(t/2)/\mathcal Z(t)\right)^{n/(mV)} .
\]
For clarity, a slab perpendicular to any chosen axis has identical multiplication on its two transverse boundaries. Its electric kernel is a product of positive semidefinite dot-product exponential kernels followed by the commuting site-gauge projection. Hence each layer operator is positive semidefinite. Trace Hölder replaces the pattern by the geometric mean of patterns formed by repeating each whole layer. Repeat along all four axes. In temporal axial gauge a lower bound on \(\mathcal Z(t)\) comes from restricting the \((3m+1)V\) remaining links to chord \(t^{-1/2}\) from identity, and an upper bound on \(\mathcal Z(t/2)\) comes from keeping only the \(3(m-1)V\) open-chain temporal faces. Their ratio in log is at most \(C mV+6V\log t\), proving (5).

Take
\[
     w=\sqrt{M_0(1+\log t/m)/t},\qquad
                           b^2 w\le\varepsilon_* .                    \tag{6}
\]
First fix \(M_0\) large enough in terms of \(C_*\). Then (1) implies the required smallness in (6) by increasing \(A_0\). Indeed \((1+\log t/m)/t\) decreases for \(t>1\), and
\[
       b^4(1+\log t/m)/t
       \le A_0^{-1}\left(1+\frac{\log A_0+4\log b}{4b}\right).
\]
No upper bound on \(\log t/m\) is used. For any fixed list of at most \(3b\) distinct faces, Cauchy and (5) give
\[
 \begin{aligned}
    \Pr_\mu\left\{\sum_{p\in F} d_p>b w\right\}
        &\le \Pr_\mu\left\{\sum_{p\in F}d_p^2>b w^2/3\right\}\\
        &\le\exp\!\left(3 C_* b(1+\log t/m)-t b w^2/12\right)
          \le e^{-20b}.                                                \tag{7}
 \end{aligned}
\]
Here \(F\) may be a straight stack of parallel plaquettes. This is a joint estimate on their sum. It does not imply independence or any uniform smallness under a label, a cap, or a condition chosen from the face values.

### 2. Which straight stacks suffice for the geometry

Keep the spatial grid, temporal variables and conditioning of YM-R318 Sections 1 and 3. In brief use slab time \(j=0,\ldots,H=2b\), corresponding to original times \(-b,\ldots,b\). The spatial cap links are \(U^-_e,U^+_e\) for \(e=(x,y)\). The ordered temporal products from the bottom to level \(j\) are \(P_{x,j}\) with endpoint \(g_x=P_{x,H}\). The grid \(\mathcal P\) has coordinate spacings between \(b\) and \(2b\). Condition on
\[
            D=(\mathcal C,\mathcal G),\qquad
                        \mathcal G=(g_p)_{p\in\mathcal P}.
\]
Use the following deterministic families of lists.

* For each spatial edge keep the temporal faces above that edge at all \(H\) crossings.
* For each oriented positive spatial square keep its translates through all \(H+1\) levels, including the two cap squares. Use one positive orientation per coordinate pair.
* On both caps keep straight lists of spatial squares of fixed orientation translated by successive unit steps in either direction of a coordinate axis in the plane of the square. Take \(3b\) entries at every starting position.

Every list has distinct unoriented faces. In particular \(3b<2m\), and \(H+1\le3b\) with distinct levels. A shorter contiguous run on a cap costs at most the sum of one of the full lists. The first two families will also index the tests in Section 3.

For any spatial base site \(x\) use as a witness the event that all these lists beginning within spatial maximum-norm distance \(6b\) of \(x\) have chord sum at most \(bw\). There are at most \(C b^3\) such lists, so failure probability is at most \(C b^3 e^{-20b}\). The witness is tested in the proof for a single variable or stack at a time. It is never imposed globally or included in the conditioning on free variables.

To check its consequences, use the product linear hat weights \(\lambda_p(x)\) of the grid with the ordered cap paths \(U^\pm_{p x}\) from \(p\) to \(x\) in axis order, as in YM-R318 Section 3. The interpolated frame \(\widehat g_x\) is the quaternion normalization of
\[
                   s_x=\sum_p\lambda_p(x) (U^-_{p x})^{-1} g_p U^+_{p x},
\]
with identity assigned in case of zero. At anchors it equals the recorded \(g_p\). It depends only on \(D\). On the stated witness the telescope along the temporal faces of each edge gives
\[
 \begin{aligned}
   |g_x-U^-_e g_y(U^+_e)^{-1}|&\le bw,\\
   |P_{x,j}X^{\rm slab}_{j,e}P_{y,j}^{-1}-U^-_e|&\le bw
                          \quad (0\le j\le H).
 \end{aligned}
\]
The first inequality summed over a path of \(O(b)\) edges puts each transported grid value at distance \(C b^2 w\) from \(g_x\). For the change in this transported value from \(x\) to \(y\), sort the final signed step into the ordered path from \(p\). Commuting it through any later coordinate run costs one contiguous straight list of cap chords of length at most \(2b+1\). There are at most two such runs per cap. Cancellations are exact. Hence the transported values differ by at most \(C b w\) after the endpoint edge transports. This uses straight lists even if a run goes backward across a periodic seam, since face chords are invariant under conjugation and inversion.

The hat weight changes give another \(O(bw)\) by subtracting the common value \(g_x\) in their zero-sum difference, using the \(O(b^2w)\) errors and the \(O(1/b)\) slopes. All paths and all start points in this argument are within the chosen neighborhood for the incidences of a variable or an elementary square at the base. Both norms of the sums being normalized are at least \(1-C b^2 w\). Thus the conclusions of YM-R318 (8)–(9) hold with the new \(w\). In particular, writing \(r_x=\log(g_x\widehat g_x^{-1})\) on this event,
\[
  |\widehat g_x U^+_e\widehat g_y^{-1}-U^-_e|\le C b w,\qquad
  |r_x|\le C b^2 w,\qquad
  |r_x-\operatorname{Ad}_{U^-_e}r_y|\le C b w.                       \tag{8}
\]
These geometric consequences hold on the local witness. They are used to bound record probabilities. No claim of their validity throughout a record cell is needed.

### 3. Replace the individual-face tests by convex stack tests

Use the product coordinates \(Z\) of YM-R318 Section 4 with (6) here. For a regular temporal site \(x\) the cube is \(|r_x|_\infty\le K_1 b^2w\). Put \(B_x=r_x/\sqrt H\). Interior frames \(e^{-jr_x/H}P_{x,j}\) and top frame \(\widehat g_x\) turn its time links into \(\exp(B_x/\sqrt H)\). Anchors have \(B=0\). An irregular site uses complementary rectangular coordinates of \(g_x\widehat g_x^{-1}\), with that value on the last transformed crossing and identities on all earlier ones, using interior frames \(P_{x,j}\). Set \(B=0\) formally there. For a transformed spatial edge use the cube \(\widetilde X_{j,e}=\exp(a_{j,e})U^-_e\), \(|a_{j,e}|_\infty\le K_2 b w\), or the complementary chart. The bottom and top links are fixed. The top in these frames is \(\widehat g_x U^+_e\widehat g_y^{-1}\). The witness of Section 2 puts all relevant variables of the entire stack into the regular cubes for large fixed \(K_1,K_2\). This follows from (8), the partial temporal telescope, and \(j/H\le1\).

The coordinate changes and original energy comparison of YM-R318 (10)–(11) require only the smallness of \(b^2 w\) and the chosen charts. In particular, for \(\widehat f_a\) obtained by averaging the exterior of the slab at fixed caps, we still have
\[
  \sum_a\pi_a\int|\nabla_Z\sqrt{\widehat f_a}|^2d\mu\le C\bar E,\qquad
       \mathcal V=t S_{\rm slab}-\log J,\qquad
                         -\nabla^2\log J\succeq-C H I .              \tag{9}
\]
Here \(e^{-\mathcal V}\) is the unnormalized density at fixed \(D\) in each chart. The unused temporal products are independent Haar coordinates. To recall the energy point, choose an interior gauge with the original caps unchanged and the transformed time links right multiplied by \(\widehat g_x\) at the last crossing. Varying \(B_x\) then changes only the \(H\) time links there, at speed \(O(1/\sqrt H)\) each. Varying an irregular site changes just the last crossing. The other free variations act on their respective spatial links. The gauges preserve the free derivative norm, and exterior integration commutes with these derivatives at fixed caps.

Record all chart choices and use the temporal and spatial stacks in the first two families of Section 2. If a stack has an irregular participant in any of its faces, declare the entire stack bad. Otherwise let \(F_p(Z)\) be the quaternion face product minus one in the displayed frames, and let \(L_p(Z)\) be its affine Taylor approximation at the common layer \(U^-\) and identity time links. Use the actual fixed top increments after the expansion as in YM-R318 Section 5. The constant term on a spatial square is retained. Uniformly on the central cubes,
\[
       |F_p-L_p|\le C b^2w^2\le w,\qquad
       |(dF_p-dL_p)[\xi]|\le C b w\,\ell_p(\xi),\qquad
       |d^2F_p[\xi,\xi]|\le C\ell_p(\xi)^2,                           \tag{10}
\]
where \(\ell_p^2\) is the sum of the squared local spatial log variations and the squared site variations divided by \(H\) for the time links.

For a stack \(S\) with only regular participants declare it good just when
\[
                        \sum_{p\in S}|L_p|_1\le 12 b w               \tag{11}
\]
using the real coordinate first norm in dimension four. The success set is convex and polyhedral since this sum is the maximum over all choices of component signs of a linear combination of the affine functions. On failure record the sign of each component of each \(L_p\) in that stack. With those signs specified the failure inequality is affine, as are the individual sign conditions. A fixed tie rule suffices. No signs are recorded for success or for an automatic failure due to chart choices. In particular the number of possible supporting half-spaces of the success polytope never enters the information cost.

On the Section 2 witness, the sum of actual chords in a stack is at most \(b w\) and all participants are regular. By \(|q|_1\le2|q|\), (10) and \(|S|\le3b\), the left side of (11) is at most \(8 b w\). Thus bad stacks have unconditional probability at most \(C b^3e^{-20b}\) each. Conversely, throughout any cell with a good stack, (10)–(11) give
\[
                         \sum_{p\in S}|F_p|\le 15 b w .              \tag{12}
\]
This pointwise consequence for the **sum** is the only price control needed on that cell. In particular a single face could have chord much larger than \(w\).

Keep the same half-open blocks \(Q\) of vertices between the grid planes. Flag a block if some internal straight run of bottom faces parallel to a coordinate in its plane has chord sum greater than \(b w\). This is known from \(D\). It suffices to examine maximal runs, of length at most \(2b\), and their number is at most \(C b^3\) per block. A flag has probability at most \(C b^3 e^{-20b}\). Alternatively take the larger flag if any relevant bottom list of length \(3b\) beginning in the block fails.

Use fine coordinates \(\mathcal F\) consisting of all irregular variables, all free participants of **all faces** of every bad stack and every free site variable in flagged blocks. As in YM-R318 (13) take the three components
\[
              (\mathcal M B)_Q=|Q|^{-1/2}
                        \sum_{x\in Q}\operatorname{Ad}_{R_x}B_x ,
\]
with \(R_x\) the transport from the block's lower corner along ordered internal bottom paths. Record \(\Pi Z=(Z_{\mathcal F},\mathcal M B)\) in bins of width \(\Delta=t^{-4}\), shortened at endpoints as needed. These are linear restrictions with \(\|\Pi\|\le\sqrt2\). Altogether the record \(L\) has bounded convex polytope cells at fixed \(D\) and
\[
                         H(L\mid D)\le C V b^{-3}\log t .             \tag{13}
\]
Indeed there are \(O(Vb)\) chart and stack statuses on bounded alphabets with default outcomes. By subadditivity and \(h_2(p)\le C\sqrt p\) for the binary entropy, the expected cost of all statuses is \(O(V b^{5/2}e^{-10b})\). There are \(O(V)\) stacks. Each failed stack costs at most \(C b\) signs and involves at most \(C b\) variable coordinates. The expected number of all fine coordinates, including irregular ones and the sites of flagged blocks, is at most \(C V b^4 e^{-20b}\). Each binned scalar needs at most \(C\log t\) nats, including the \(O(V/b^3)\) means of size at most \(C b^{3/2}\). These bounds imply (13). No hypothesis of a globally good slab, conditional rarity, or stochastic independence of tests occurs here.

### 4. Curvature from the time boundary

Write \(\alpha_{j,e}\) for regular spatial log variations and \(\beta_x\) for regular \(B_x\) variations, padded by zero at irregular variables and fixed parameters. The full tangent \(\xi\) includes every irregular coordinate variation. Use
\[
 \begin{aligned}
       (G_-\beta)_e &=\beta_x-\operatorname{Ad}_{U^-_e}\beta_y,\\
       \mathcal Q(\xi)
         &=\sum_{j,e}\left|\alpha_{j+1,e}-\alpha_{j,e}
                                      +(G_-\beta)_e/\sqrt H\right|^2\\
         &=\sum_{j,e}|\alpha_{j+1,e}-\alpha_{j,e}|^2+\|G_-\beta\|^2 .
 \end{aligned}                                                       \tag{14}
\]
The zero variations at both time ends cancel the cross term. For a good temporal stack, orient faces as
\(\widetilde X_{j,e}\widetilde G_{y,j}\widetilde X_{j+1,e}^{-1}\widetilde G_{x,j}^{-1}\).
The displayed squares are then \(|dL_p[\xi]|^2\). By (10) the true price on a good face satisfies
\[
 d^2 c_p[\xi,\xi]\ge
       \tfrac12|dL_p[\xi]|^2-C(b^2w^2+|F_p|)\ell_p(\xi)^2 .          \tag{15}
\]
Drop the positive terms for spatial faces. We have \(\sum_{\rm good}\ell_p^2\le C\|\xi\|^2\), since regular time variables have squared weight \(1/H\) at each crossing.

The new estimate is
\[
        \sum_{\rm good}|F_p|\ell_p(\xi)^2
        \le C b^2 w\,\mathcal Q(\xi)+C w\|\xi\|^2 .                  \tag{16}
\]
Indeed, in a good stack (12) bounds the sum of the weights by \(15bw\). The spatial contribution to that stack is at most \(C b w\) times the sum of \(\max_j|\alpha_{j,e}|^2\) for at most four underlying spatial edges. The site contribution is at most \(C b w/H\) times the sum of \(|\beta_x|^2\) at the two ends for a temporal stack. Every spatial edge and every site is counted only a bounded number of times among these underlying sets. Finally
\[
           \max_j|\alpha_{j,e}|^2
                       \le H\sum_{j=0}^{H-1}|\alpha_{j+1,e}-\alpha_{j,e}|^2
\]
by summing from the bottom and using Cauchy. This proves (16) on all cells, with no spatial regularity assumption on these variations.

On bad stacks all free participants are in \(\mathcal F\). The total negative price curvature and the discarded formal squares of (14) there are bounded by \(C\|\xi_{\mathcal F}\|^2\) as in YM-R318 (17). Spatial coordinates have bounded incidence, regular time coordinates carry squared weight \(1/H\), and an irregular time coordinate affects just the last actual crossing and has zero formal variation. Actual first and second derivatives are uniformly bounded in the complementary charts. Thus, after (6), (9) and (15)–(16),
\[
 \nabla^2\mathcal V[\xi,\xi]\ge
      \tfrac t4\mathcal Q(\xi)-Ct\|\xi_{\mathcal F}\|^2
             -C\left(t(w+b^2w^2)+H\right)\|\xi\|^2.                 \tag{17}
\]
In particular \(C b^2 w\) in (16) has been absorbed in (14).

The coercivity argument YM-R318 (18) with the new block flags gives
\[
                  \|\xi\|^2\le C b^2(\mathcal Q(\xi)+\|\Pi\xi\|^2).  \tag{18}
\]
To check the only geometric change, sorting the last step of the bottom path in an unflagged block uses at most two contiguous internal straight runs. Thus \(|R_x U^-_e-R_y|\le C b w\). The ordinary variance bound on a block for \(\operatorname{Ad}_{R_x}\beta_x\), with its mean retained, gives a total site bound on the block by
\[
     |(\mathcal M\beta)_Q|^2+C b^2\sum_{e\subset Q}|(G_-\beta)_e|^2
                              +C b^4w^2\sum_{x\in Q}|\beta_x|^2 .
\]
Absorb the last term by (6). Site variables on flagged blocks are fine. The spatial bound follows by the time sum and all irregular coordinates are fine.

On the recorded polytope choose the midpoint vector \(z_0\) of the bins and let
\(\Psi=K_0 t\|\Pi Z-z_0\|^2\), with \(K_0\) a sufficiently large absolute constant. Since \(b^2 H/t\) is small in (1), (17)–(18) and (6) imply
\[
            \nabla^2(\mathcal V+\Psi)\succeq c t b^{-2} I,\qquad
                     |\nabla\Psi|^2\le C t^2 V b\,\Delta^2.          \tag{19}
\]
The latter follows from at most \(C V b\) rows of \(\Pi\) and its bounded operator norm. Both assertions hold throughout each positive-probability cell. The sign restrictions used to specify a failed stack produce only affine boundaries. They do not occur in the interior derivatives.

### 5. Paying the record and the caps

Write \(B_{\rm slab}\) for all free links between the two caps. At fixed \(D,L\) compare the true coordinate law \(\nu\propto e^{-\mathcal V}\) with \(\widetilde\nu\propto e^{-\mathcal V-\Psi}\) on the same polytope. The posterior coordinate laws \(\nu_a=\widehat f_a\nu/\nu(\widehat f_a)\) have weights \(\pi_a\nu(\widehat f_a)\). Their mean divergence to \(\widetilde\nu\) exceeds the conditional information by \(D(\nu\Vert\widetilde\nu)\). The reflecting convex-domain log-Sobolev inequality of YM-R318 (20), with (19) here and log derivative \(\nabla_Z\log\widehat f_a+\nabla\Psi\), gives after averaging
\[
    I(A:B_{\rm slab}\mid D,L)
      \le C\frac{b^2}{t}
          \left(4\sum_a\pi_a\int|\nabla_Z\sqrt{\widehat f_a}|^2d\mu
                        + t^2 V b\Delta^2\right)
      \le C\frac{b^2}{t}\bar E+C V b^3 t^{-7}
\]
by (9). The averaging is with the posterior weights on each cell and the stationary marginal of the record. In particular it allows a label concentrated almost entirely on failed stacks.

By the chain rule in YM-R318 (3), first charge \(I(X_0:\mathcal C)\), then \(I(A:\mathcal G\mid\mathcal C)\), then the slab given \(D\). The continuous grid term costs \(C V b^{-3}\log t+C t^{-4}\bar E\) by YM-R318 (4), using the last temporal link at each grid point. The slab cost is bounded by (13) and the preceding information bound. This gives (2), since \(b^3 t^{-7}\le C b^{-3}\) on (1). The ordinary positive transfer comparison YM-R318 (22) gives \(I(X_0:\mathcal C)\le2K(b;m,t)\), hence (3). None of those three quoted steps needs the earlier bound \(t\ge A b^4\log(2b)\). They use respectively the chain rule, the Wilson one-link conditional tilt at \(t\ge2\), and positivity on the original ring.

Finally the additional cap input for (4) is the periodic comparison at the same bare coupling proposed in YM-R320. If it holds, YM-R165 (1) gives
\[
                K(b;m,t)\le(2m/b-1)^3 K(b;b,t)
                                 \le C V b^{-3}\log t .
\]
Taking the stated \(b\) in (3) proves the conditional rate (4). In the running regime \(m=LM,\ t\asymp\log M\) of YM-R301 with fixed positive integer \(L\), the threshold \(C_2 t^{-1/2}\) is eventually below the smallest profile time \(m^2/(160^2tJ^2)\), \(J=\lceil4\log_{3/2}m\rceil\).

## Not done / not checked

GAP: This argument needs review, as do the inputs that it uses. The separate cap input enters only (4). The total capacity bound grows with the spatial volume on physical meshes. No upper bound on the larger compressed heat log return, no small physical profile, and no continuum seed, construction or mass gap follow.

## Resume here

Check especially the union in (5), the cap swap runs in (8), the polytope on failure of (11) and the time-boundary estimate (16). Each sum in (7) concerns a specified set under the original law. Adaptive locations would require paying for the selection. A further scale gain would need to exploit cancellations or a stronger representation of the curvature term in (15). Its present absolute-value charge already reaches \(C b^2/\sqrt t\) at weak coupling even when the straight stacks have typical sums.
