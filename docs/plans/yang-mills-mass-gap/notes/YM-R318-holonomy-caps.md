# YM-R318 | A one-slice capacity bound using sparse temporal holonomies

## Result

Use the periodic fundamental \(SU(2)\) Wilson measure \(\mu\) with probability Haar, time period \(m\) even, spatial periods \(2m\), \(V=(2m)^3\), and coupling \(t\). For a finite label \(A\) let its positive priors be \(\pi_a\), and take smooth positive site-gauge-invariant likelihoods \(f_a\) on the full field \(U\), with \(\int f_a\,d\mu=1,\ \sum_a\pi_a f_a=1\) pointwise. Write
\[
 \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
 \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}
\]
for the all-link unit round energy and single spatial observation of YM-R300 (4). Information is in nats.

Let \(b\ge2\) be an integer, \(m\ge4b\), and \(t\ge A_0 b^4\log(2b)\) with a sufficiently large absolute constant \(A_0\). Put \(\mathcal C=(X_{-b},X_b)\). The proposed finite estimate is
\[
 \boxed{\displaystyle
 I(A:X_0)\le I(X_0:\mathcal C)
       + C\,\frac{V\log t}{b^3}+C\,\frac{b^2}{t}\bar E .}            \tag{1}
\]
In particular at \(\theta\ge C_0 b^2/t\) with \(C_0\) sufficiently large,
\[
 \boxed{\displaystyle
    \Gamma(\theta)\le 2\log S_b+C\,\frac{V\log t}{b^3}
                    \le 2K(b;m,t)+C\,\frac{V\log t}{b^3}.}          \tag{2}
\]
Here \(T\) is the ordinary projected Wilson transfer on the original spatial torus, \(Z_j=\operatorname{Tr}T^j\), \(S_j=Z_j/\|T\|^j\) and \(K(b;m,t)=2\log Z_b-\log Z_{2b}\). The cap term is under the actual ring law. Equation (1) has no small-pressure hypothesis. A separate bound \(K(b;m,t)\le C V\log t/b^3\) would give that same order for the capacity.

The construction conditions on the exact two caps and exact temporal transports at a spatial grid of spacing comparable to \(b\). It pays for those continuous grid values even at arbitrarily fine precision. In the remaining slab it keeps three real averages per block to finite precision, together with an exceptional record. There are no lateral walls. The reference used to pay for the residual information lives on each resulting convex cell.

## Labels

**conjectured**. Paper argument for independent review. The one-link estimate and cap comparison are as in YM-R309. The elementary single-face exponential bound is the four-axis replication argument of YM-R177 and YM-R313. The use of a larger periodic pressure estimate is conditional. No simulation, numerical check or formal replay.

## Evidence

### 1. Conditioning on a spatial grid of temporal paths

Use time coordinates \(j=0,\ldots,H\) on the slab from \(-b\) to \(b\), with \(H=2b\). Its central time \(j=b\) is the original time zero. Denote the bottom and top spatial link lists by \(U^-,U^+\), the spatial links in the slab by \(X_{j,e}^{\rm slab}\), and the time links based at spatial site \(x\) by \(G_{x,j}\), oriented upward. Set
\[
   P_{x,0}=1,\quad P_{x,j+1}=P_{x,j}G_{x,j},
                      \qquad g_x=P_{x,H}.
\]
Use positive spatial edges \(e=(x,y)\), with the reverse edge assigned the inverse. Partition each spatial circle into intervals with lengths in \([b,2b]\) by distributing the remainder among \(\lfloor2m/b\rfloor\) intervals. Let \(\mathcal P\) be the product grid of their endpoints, with \(|\mathcal P|\le C V/b^3\). The disjoint blocks are products of the corresponding half-open intervals of vertices. Define
\[
        \mathcal G=(g_p)_{p\in\mathcal P},\qquad D=(\mathcal C,\mathcal G).
\]
All of \(D\) is held exact. Write \(B_{\rm slab}\) for all links in the slab except the caps. The chain rule gives
\[
 I(A:X_0)\le I(X_0:\mathcal C)+I(A:\mathcal G\mid\mathcal C)
                                      +I(A:B_{\rm slab}\mid D).      \tag{3}
\]
Indeed first enlarge the label by the caps, then enlarge the observation in the remaining conditional term by \(\mathcal G\) and the slab.

For each \(p\in\mathcal P\) let \(e_p\) be its last temporal link. All caps and previously revealed transports at other sites are functions of \(U_{\ne e_p}\). Collect these observations as \(W_p\). Adjoin the complement, recalling that \(W_p\) is a function of it, to get
\[
  I(g_p:A\mid W_p)\le
       I(g_p:U_{\ne e_p}\mid W_p)+I(g_p:A\mid U_{\ne e_p}).
\]
Replacing the law given \(W_p\) in the first term by Haar adds its own nonnegative mean divergence.
Given this complement, \(g_p\) is a fixed left translate of \(u_{e_p}\). The first term is at most \(C\log t\), by bounding the conditional divergence to Haar. Indeed a Wilson one-link conditional density is proportional to \(e^{v\cdot u}\) with \(|v|\le6t\). A chord ball of radius \((1+|v|)^{-1/2}\) at the maximizer gives a density bound \(C(1+t)^{3/2}\). For the second term use the one-link bound of YM-R309 (5) on \(u_{e_p}\). In detail a partition into chart cubes of width \(t^{-2}\) costs \(O(\log t)\) nats. With the complement fixed, the log density including the volume Jacobian oscillates by \(O(1/t)\) on each cube. The uniform interval log-Sobolev inequality, tensorization and bounded density perturbation give constant \(Ct^{-4}\) there. The chart can be a signed permutation of \((1,z)/\sqrt{1+|z|^2}\), \(z\in[-1,1]^3\), selected by the largest absolute component. These charts have bounded derivatives and inverse derivatives. Averaging the conditional entropies of \(f_a\) uses each \(e_p\) derivative once. Consequently
\[
        I(A:\mathcal G\mid\mathcal C)
              \le C V b^{-3}\log t+Ct^{-4}\bar E.                    \tag{4}
\]
No independence or fixed precision of these continuous transports was assumed.

### 2. Local price control and scales

For each elementary plaquette let \(c_p=1-\operatorname{Re}U_p=|U_p-1|^2/2\). Use
\[
                w=\sqrt{192\log t/t},\qquad b^2 w\le\varepsilon_* . \tag{5}
\]
Here \(\varepsilon_*\) will be an absolute sufficiently small number. This range follows by choosing \(A_0\) in the Result large. Indeed \(\log t/t\) decreases for \(t>e\), and at the lower endpoint \(b^4\log t/t\le C(1+\log A_0)/A_0\) uniformly for \(b\ge2\).

The only probabilistic input needed for the exceptional record is the unconditional single-face estimate
\[
             \mathbb E_\mu e^{t c_p/2}\le C t^{24/m},\qquad
             \Pr_\mu\{|U_p-1|>w\}\le C t^{-40}.                     \tag{6}
\]
Here are details to clarify the uniformity. Let \(\mathcal Z(t)\) be the full integral. Temporal axial gauge leaves \((3m+1)V\) links after \(m-1\) time layers are trivialized by successive site rotations. Put those remaining links within \(t^{-1/2}\) of identity to lower-bound \(\mathcal Z(t)\) by \(e^{-48mV}(ct^{-3/2})^{(3m+1)V}\). At \(t/2\) retain just the temporal faces on the trivialized crossings to upper-bound \(\mathcal Z(t/2)\) by \((Ct^{-3/2})^{3(m-1)V}\) by the open Haar integrals. Thus \(\log(\mathcal Z(t/2)/\mathcal Z(t))\le C mV+6V\log t\).

Assign coefficient \(s_v\) to each four-cell, contributing \(s_v/4\) on each of its plaquettes. With \(s_v\ge0\) the integral is at most \(\prod_v \mathcal Z(s_v)^{1/(mV)}\). In one direction each layer has matching spatial endpoint factors and a crossing kernel with nonnegative electric coefficients. It is positive semidefinite, by the tensor expansion of the exponential of each dot product, the commuting site projection and multiplication by the same spatial weights on the two sides. Each in-slice contribution is split between adjacent layers by the incident cells. Each layer meets its two ends in matching positions. For the corresponding endpoint multiplier \(A_j^{1/2}\), site projection \(P\), and crossing kernel \(E_j\), the operator is \(A_j^{1/2} P E_j P A_j^{1/2}\). Trace Hölder bounds the product trace by the geometric mean of the traces formed by repeating one layer throughout that direction. The bounded kernels are Hilbert–Schmidt and all periods are at least two. Repeat in each direction, retaining previous repetitions, to get the stated product bound. Setting \(s_v=t/2\) in the four cells incident to \(p\) and \(t\) elsewhere lowers its coefficient by \(t/2\) and can only lower other prices in the exponent of the action. Thus the first bound of (6) follows from the partition ratio raised to \(4/(mV)\). Since \(m\ge8\), the factor \(t^{24/m}\) is at most \(t^3\), and the tail with \(tw^2/4=48\log t\) gives the second bound of (6). In particular no upper restriction on \(t\) relative to \(m\) is needed here.

Call a spatial neighborhood regular for the following geometric calculation if every slab face in that neighborhood has chord at most \(w\). A neighborhood of spatial radius \(4b\) in the maximum norm, through the whole slab and including its caps, contains at most \(C b^4\) faces, including incident faces if needed. It fails with probability at most \(C b^4t^{-40}\). This is a local test under the stationary field law. Simultaneous regularity everywhere will not be assumed.

### 3. Interpolate a frame from the exact sparse transports

For each grid vertex \(p\), let \(\lambda_p(x)\) be the product of the three piecewise linear hat weights on the periodic grids. These functions are nonnegative, sum to one, and are cardinal at the grid vertices. At a site at most eight are positive and neighboring weights differ by at most \(C/b\). For any \(p\) active at \(x\) or one of its neighbors, choose the path from \(p\) to \(x\) changing coordinates in order \(1,2,3\), along the short lifts. These lifts are unique in the range used since each displacement is at most \(2b+1<m\). Denote the ordered cap products on that path by \(U^\pm_{p x}\). At fixed \(D\) set
\[
       g_x^p=(U^-_{p x})^{-1}g_p U^+_{p x},\quad
       s_x=\sum_p\lambda_p(x)g_x^p,\qquad
       \widehat g_x=s_x/|s_x|\quad(s_x\ne0).
\]
Use identity if \(s_x=0\). The sum is in real quaternion coordinates. At an anchor \(\widehat g_p=g_p\) exactly, even on exceptional data. The choice elsewhere is a measurable function of \(D\) alone. Its derivatives in \(D\) will never be used.

Here are pointwise estimates in a regular neighborhood. For \(e=(x,y)\), multiplying the temporal plaquettes on its vertical strip gives
\[
            |g_x-U^-_e g_y (U^+_e)^{-1}|\le H w .                   \tag{7}
\]
More generally the spatial link at level \(j\) transported by \(P_{x,j},P_{y,j}\) differs from \(U^-_e\) by at most \(jw\). These follow by telescoping the chord differences after successive parallel transports. Applying (7) along the chosen spatial paths gives \(|g_x^p-g_x|\le C bH w\).

For an anchor active at either end of \(e\), the path to \(x\) followed by \(e\) and the path to \(y\) differ on each cap by at most \(C b\) unit-square swaps and cancellations. Indeed move the last step through the later coordinate runs until it reaches its own run, where it appends or cancels. Each swap costs one face chord by bi-invariance. Thus
\[
 |g_x^p-U^-_e g_y^p(U^+_e)^{-1}|\le C b w .
\]
The same comparison for \(s_x,s_y\) has an extra term at most \((C/b)(C b H w)\). To see this, sum over the union of the two supports and subtract the same \(g_x\) from the transported vectors in the term with weights \(\lambda_p(x)-\lambda_p(y)\), whose sum is zero. The paths used are all in the indicated local neighborhoods. Both norms \(|s_x|,|s_y|\) are at least \(1-C b^2 w\), so normalization is uniformly Lipschitz here. We obtain
\[
 \begin{aligned}
    |g_x-\widehat g_x|&\le C b^2 w,\\
    |\widehat g_x U^+_e\widehat g_y^{-1}-U^-_e|&\le C b w .
 \end{aligned}                                                       \tag{8}
\]
Write \(v_x=g_x\widehat g_x^{-1}\) and \(r_x=\log v_x\) when in the small exponential chart. From (7)–(8), composition and inversion of unit quaternions, and the Lipschitz property of the log near identity,
\[
       |r_x|\le C b^2 w,\qquad
       |r_x-\operatorname{Ad}_{U^-_e}r_y|\le C b w.                 \tag{9}
\]
The second estimate follows first for the chord between \(v_x\) and \(U^-_e v_y(U^-_e)^{-1}\). It is important that this difference has one less power of \(b\) than the first bound. Equations (7)–(9) are witnesses for the frequency of the next record, with no claim that they persist for every field on the torus.

### 4. Product coordinates after redistributing the temporal transport

For a fixed small central chart use exact logarithmic coordinates. One can partition the rest of \(S^3\) into a fixed number of rectangular charts with uniformly bounded first and second derivatives of the link map and of its log volume density, away from null interfaces. For example start with the signed largest-component charts of Section 1. In the positive real one precompose the cube parameter with
\[
    z\longmapsto z+\zeta(|z|)(\tan |z|/|z|-1)z .
\]
Here \(\zeta=1\) on \([0,\rho]\), zero beyond \(2\rho\), smooth with derivative \(O(1/\rho)\), and \(\rho>0\) is small and fixed. The perturbation derivative has norm \(O(\rho^2)<1/2\). The map equals identity near the cube boundary and is a diffeomorphism onto that cube, for example by extending the perturbation by zero and using contraction for its inverse. The resulting central chart equals \(\exp z\) on \(|z|\le\rho\). Cutting its coordinates at the sides of a smaller cube gives rectangular charts for the complement. All later thresholds are taken inside this exponential part.

At each nonanchor site use the central cube
\[
               |r_x|_\infty\le K_1 b^2w
\]
for \(v_x\). Call the site regular in this chart and use the variable \(B_x=r_x/\sqrt H\). The anchor variables are fixed at \(B_p=0\). At an irregular site use the appropriate complementary chart for \(v_x\) without rescaling and set the **formal** \(B_x=0\) in all difference operators. The irregular chart coordinates are still variables of the law. Choose \(K_1\) a sufficiently large absolute constant for (9), and \(\varepsilon_*\) sufficiently small for all required cubes. Here a chart status is determined by actual variables. It need not coincide with the neighborhood test in Section 2.

At interior times take the spatial site frames
\[
   L_{x,j}=\begin{cases}
            \exp(-j r_x/H)P_{x,j}&\text{regular or anchor},\\
            P_{x,j}&\text{irregular}.
           \end{cases}
\]
Take \(L_{x,0}=1,\ L_{x,H}=\widehat g_x\) for computing the slab action. In this description the time links become
\[
       \widetilde G_{x,j}=
       \begin{cases}
       \exp(B_x/\sqrt H)&\text{regular or anchor, every }j,\\
       1&\text{irregular, }j<H-1,\\
       v_x&\text{irregular, }j=H-1 .
       \end{cases}                                                  \tag{10}
\]
Indeed \(P_{x,j}G_{x,j}=P_{x,j+1}\), and in the irregular case the last product with \(\widehat g_x^{-1}\) leaves \(v_x\). In the regular case each increment is \(r_x/H=B_x/\sqrt H\) in logarithmic coordinates, including the last. For \(e=(x,y)\) write
\[
            \widetilde X_{j,e}=L_{x,j}X_{j,e}^{\rm slab} L_{y,j}^{-1}.
\]
Use the central cube \(|a_{j,e}|_\infty\le K_2 b w\) with
\(\widetilde X_{j,e}=\exp(a_{j,e})U^-_e\)
for each interior spatial link, and the other charts of \(\widetilde X_{j,e}(U^-_e)^{-1}\) on its complement. On the top this test is on the fixed value \(\widehat g_x U^+_e \widehat g_y^{-1}\). The bottom has \(a_{0,e}=0\). Again use formal zero variations for the fixed caps and for any irregular link in the linear forms below. Irregular variable links keep their actual complementary coordinates in the nonlinear density.

On a regular neighborhood (7)–(9) show that all relevant sites and spatial links are in their central cubes for fixed sufficiently large \(K_1,K_2\). Indeed the two extra rotations of a spatial link transported to level zero differ after conjugation by \(U^-_e\) by \(O(bw)\), using (9) and \(j/H\le1\). The link before those rotations was already within \(jw\) of \(U^-_e\). This proves the claim also at the top by (8).

#### 4.1. Density and original energy

Conditional on the caps, the exterior of the open slab is independent of its interior. For the time links at each site the change to \(P_{x,1},\ldots,P_{x,H-1},g_x\) preserves product Haar by triangular multiplication. The anchor \(g_p\)'s are held fixed under conditioning on \(D\). Translation of the other \(g_x\)'s to \(v_x\) at fixed \(D\) preserves Haar, as do the spatial link rotations at fixed temporal variables. Thus before the one-link chart changes the conditional Haar factors for the free variables are
\[
 \prod_{x,\,0<j<H}dP_{x,j}\ \prod_{x\notin\mathcal P}dv_x\
              \prod_{e,\,0<j<H}d\widetilde X_{j,e}.
\]
The Wilson density multiplies this product. The unreported \(P_{x,j}\) carry independent probability Haar. In fact the slab action in (10) and the transformed spatial links ignores all these \(P_{x,j}\). Changing them with the transformed coordinates fixed is a gauge transformation identity at both caps. The likelihoods, after integrating the exterior at fixed caps, also ignore these variables.

Let \(Z\) denote the variable coordinates just described, including complementary coordinates. Conditional on \(D\) their density in each chart is proportional to \(e^{-\mathcal V}\), where
\[
                \mathcal V=t S_{\rm slab}-\log J .
\]
Here \(S_{\rm slab}\) sums the actual prices of slab faces, with cap-only prices optional, and \(J\) is just the product of the single-link chart Jacobians, including the constant scale factors of \(B_x\). In particular \( -\nabla^2\log J\succeq- C H I\), since the rescaling of the temporal coordinate costs a factor \(H\) in its second derivatives. The frame on the top cap is used only to compute slab prices. No rotation of the actual exterior law is required.

Write \(\widehat f_a\) for the conditional mean of \(f_a\) given the entire slab and caps. In each chart at fixed \(D\) it is a function of \(Z\), and
\[
    \sum_a\pi_a\int |\nabla_Z\sqrt{\widehat f_a}|^2\,d\mu
                                  \le C\bar E.                      \tag{11}
\]
To verify this, first use the independence of the exterior at fixed caps to commute its integration with free slab derivatives, then use Cauchy on each derivative of the square root. For the coordinate norm take a representative with the actual caps unchanged, the interior spatial links equal to \(\widetilde X_{j,e}\), and the temporal links as in (10) except for right multiplication by \(\widehat g_x\) on the last crossing. This representative has the prescribed full transport \(g_x\). Its interior frames \(L_{x,j}\) are identity. It is obtained from any other representative by interior gauges, under which the norm of the full free derivative of \(\widehat f_a\) is unchanged. In it a variation of \(B_x\) changes \(H\) original time links at derivative norm at most \(C/\sqrt H\) each, and **no** interior spatial links. An irregular site variation changes just the last time link. Each spatial coordinate changes just its own spatial link. These disjoint supports show that the derivative of the representative map has bounded operator norm into the original product metric. This proves (11) without differentiating the interpolated frame or counting a product of \(H\) unscaled derivatives.

### 5. A finite record whose cells are convex

At fixed \(D\) make a finite record \(L\) in the following order. Retain all the chart choices, including which complementary rectangle was used. The fixed top charts are known from \(D\).

For every slab face with only regular participants, let \(F_p(Z)=\widetilde U_p-1\) in real quaternion coordinates in the displayed frames. A temporal face counts both its temporal sites as participants. Regular participants include spatial links in central charts, including fixed top values when present. A noncentral fixed top link makes its incident slab faces bad and flags their free variables. Define \(L_p\) to be the affine Taylor approximation to \(F_p\) at the configuration with every spatial layer equal to \(U^-\) and every temporal link identity. Use the actual spatial log variables \(a_{j,e}\) and temporal increments \(B_x/\sqrt H\) as arguments. For the top edge use its fixed log increment **after** forming the affine approximation. A spatial face can have a nonzero constant term, including on the bottom. The temporal orientation will be specified in Section 6.

Record for each of the four components of \(L_p\) whether it lies below, in, or above \([-2w,2w]\). Call such a face good if all four components are in the interval. Faces with an irregular participant are always bad, with no affine test needed. Derivatives of the quaternion products in the increments are uniformly bounded on the central cubes. In particular throughout these cubes
\[
              |F_p-L_p|\le C b^2w^2\le w/2                         \tag{12}
\]
by choosing \(\varepsilon_*\) small enough in (5). Thus a good face has actual chord at most \(5w\) **everywhere on its cell**. Conversely a regular neighborhood in Section 2 forces the relevant charts to be central and the face to be good. The neighborhood is used only to bound the frequency of a bad outcome. There is no nonlinear neighborhood restriction in the record.

Flag a spatial block \(Q\) if any purely internal bottom plaquette has chord greater than \(w\), a test known from \(D\). Define a set \(\mathcal F\) of free coordinates consisting of

* all complementary chart variables,
* all free variables participating in a bad face, including the site variables for both ends of every bad temporal face,
* all free site variables in flagged blocks.

There is no subsequent propagation of these marks. Record the values of the coordinates in \(\mathcal F\) in scalar bins of width at most \(\Delta=t^{-4}\) cut from a fixed uniform mesh. Also record three real components per block to that same mesh. To define them let \(R_x\) denote the bottom spatial transport from the lower corner of \(Q\) to \(x\in Q\) along paths in coordinate order. Record
\[
              (\mathcal M B)_Q=|Q|^{-1/2}
                         \sum_{x\in Q}\operatorname{Ad}_{R_x}B_x . \tag{13}
\]
As before \(B_x=0\) formally at irregular sites and anchors. Conditional on \(D\) and the chart choices this is a linear map of norm at most one, by Cauchy and disjointness of the blocks. Put
\[
                \Pi Z=(Z_{\mathcal F},\mathcal M B).
\]
Its norm is at most \(\sqrt2\), and its number of rows is \(O(Vb)\). Conditional on \(D,L\), the allowed \(Z\) form a bounded convex polytope up to null interfaces, since all restrictions in this chart are rectangular or affine. Use a fixed tie rule, and ignore inequalities that are constant on the chart once their outcome is specified. Only positive probability cells matter.

The record satisfies
\[
                       H(L\mid D)\le C V b^{-3}\log t .              \tag{14}
\]
Indeed there are \(O(Vb)\) chart and face statuses, each from a bounded alphabet with a default outcome. For each individual chart or face status the unconditional probability of a nondefault outcome is at most \(C b^4 t^{-40}\) by (6) and the geometric witnesses. These tests need a spatial neighborhood of radius at most \(2b+2\le4b\). This estimate also covers faces at the seam between blocks and sites near the periodic coordinate cuts. Use subadditivity, conditioning reducing entropy and the binary entropy bound to get cost \(C V b^5 t^{-40}\log t\) for the statuses. A flagged block has probability at most \(C b^3 t^{-40}\). Counting all its sites and a bounded number of variables per bad face or noncentral chart gives
\(\mathbb E_\mu|\mathcal F|\le C V b^5t^{-40}\).
Given the statuses and \(D\), the list of coordinates to bin is determined. Each binned scalar costs at most \(C\log t\), since chart coordinates are bounded and (13) has size at most \(C b^{3/2}\). The \(O(V/b^3)\) block averages dominate the resulting bound. In particular the counts use neither independence among tests nor rare-event estimates under \(\mu(\cdot\mid D)\) or \(\mu(\cdot\mid A=a)\).

### 6. Pointwise curvature on each cell with a quadratic penalty

For a coordinate variation \(\xi\) write \(\alpha_{j,e}\) for regular spatial log variations, padded by zero at irregular links and both caps. Write \(\beta_x\) for regular \(B_x\) variations, padded by zero at irregular sites and anchors. The original vector \(\xi\) still contains every complementary coordinate variation. Define
\[
 \begin{aligned}
    (G_-\beta)_e&=\beta_x-\operatorname{Ad}_{U^-_e}\beta_y ,\\
    \mathcal Q(\xi)
       &=\sum_{j=0}^{H-1}\sum_e
          \left|\alpha_{j+1,e}-\alpha_{j,e}
                           +(G_-\beta)_e/\sqrt H\right|^2\\
       &=\sum_{j,e}|\alpha_{j+1,e}-\alpha_{j,e}|^2
                                      +\sum_e |(G_-\beta)_e|^2 .    \tag{15}
 \end{aligned}
\]
The cross term telescopes against the zero cap variations. This sum is over **all** crossings, even when a displayed summand is only formal.

For a good temporal face use the orientation
\[
   F_p=\widetilde X_{j,e}\widetilde G_{y,j}
              \widetilde X_{j+1,e}^{-1}\widetilde G_{x,j}^{-1}-1 .
\]
Then \(dL_p[\xi]=\alpha_{j,e}-\alpha_{j+1,e}-(G_-\beta)_e/\sqrt H\). For a good face of either orientation let \(\ell_p(\xi)^2\) be the local sum of squared spatial log variations and squared site variations divided by \(H\) for the temporal links. Taylor bounds give
\[
 |(dF_p-dL_p)[\xi]|\le C b w \ell_p(\xi),\qquad
 |d^2 F_p[\xi,\xi]|\le C\ell_p(\xi)^2 .
\]
Since its price is \(|F_p|^2/2\), on the full cell
\[
      d^2 c_p[\xi,\xi]\ge
         \tfrac12|dL_p[\xi]|^2-C(w+b^2w^2)\ell_p(\xi)^2.             \tag{16}
\]
We may drop the positive terms for good spatial faces. The sum of the \(\ell_p^2\) is at most \(C\|\xi\|^2\), as each regular site appears with squared weight \(1/H\) on at most \(6H\) temporal faces.

On bad faces use bounded first and second derivatives of the actual link maps and bounded face chords. For each spatial incidence charge a constant times the squared variation of that variable. For each regular site incidence charge \(C|\beta_x|^2/H\), and for each irregular site charge its actual coordinate variation squared times a constant only on the last crossing, by (10). The same charges cover the missing formal temporal squares of (15), since at irregular sites the formal term vanishes. All variables so charged are in \(\mathcal F\). The sum of these charges is at most \(C\|\xi_{\mathcal F}\|^2\) even when many neighboring tests fail. Including the Jacobian gives the pointwise lower estimate
\[
 \nabla^2\mathcal V[\xi,\xi]\ge
      \tfrac t2\mathcal Q(\xi)-Ct\|\xi_{\mathcal F}\|^2
         - C\big(t(w+b^2w^2)+H\big)\|\xi\|^2 .                    \tag{17}
\]

We also have
\[
              \|\xi\|^2\le C b^2\big(\mathcal Q(\xi)
                                      +\|\Pi\xi\|^2\big).           \tag{18}
\]
For the regular spatial variables this follows by summing forward from the bottom and using Cauchy. For regular site variables in any unflagged block put \(u_x=\operatorname{Ad}_{R_x}\beta_x\). For an internal edge the swap argument of Section 3 gives \(|R_x U^-_e-R_y|\le C b w\) entirely within that block. Hence
\[
            |u_x-u_y|\le |(G_-\beta)_e|+C b w|\beta_y|.
\]
The discrete block variance of \(u\) is bounded by \(C b^2\) times the sum of squared internal differences. This follows on a line by writing endpoint differences as a sum along the interval, applying Cauchy and averaging over pairs, then in three directions by tensorizing the uniform variance. Thus
\[
        \sum_{x\in Q}|\beta_x|^2
        \le |(\mathcal M\beta)_Q|^2
              + C b^2\sum_{e\subset Q}|(G_-\beta)_e|^2
              + C b^4 w^2\sum_{x\in Q}|\beta_x|^2 .
\]
Absorb the last term by (5). The site variables in flagged blocks and all remaining complementary coordinates are controlled directly by \(\xi_{\mathcal F}\). This proves (18) without needing a spatial gauge choice on the full torus.

Let \(\zeta_0\) be the vector of midpoints of all the recorded bins of \(\Pi Z\). For a fixed sufficiently large absolute constant \(K_0\) define
\[
                    \Psi(Z)=K_0t\|\Pi Z-\zeta_0\|^2.
\]
Equations (17)–(18) give on every such cell
\[
    \nabla^2(\mathcal V+\Psi)\succeq c\, t b^{-2} I,\qquad
    |\nabla\Psi|^2\le C t^2 V b\,\Delta^2.                            \tag{19}
\]
Indeed the penalty covers the negative \(\mathcal F\) term and leaves a positive multiple of \(t\|\Pi\xi\|^2\). The remaining loss relative to \(t b^{-2}\) is bounded by \(C(b^2w+b^4w^2+b^2 H/t)\), small for the chosen range. The gradient bound uses the row count, the operator norm of \(\Pi\) and the bin widths. It does not require that \(\Psi\) have small total oscillation in large volume.

### 7. Averaging over the posterior labels

Fix \(D,L\) in a cell of positive conditional probability. Let \(\nu\) be the true coordinate law with density proportional to \(e^{-\mathcal V}\), and \(\widetilde\nu\) the reference on the **same** polytope with density proportional to \(e^{-\mathcal V-\Psi}\). The conditional label law on coordinates is
\[
  \nu_a=\frac{\widehat f_a\,\nu}{\int \widehat f_a\,d\nu},\qquad
              \pi_{a\mid D,L}=\pi_a\int\widehat f_a\,d\nu.
\]
The mixture with these posterior weights is \(\nu\).

Fix the chart radius first, then \(K_1,K_2\) and the constants in (12), (16)–(18). Next take \(\varepsilon_*\) small, also ensuring \(K_1 b^2w\le\rho\), choose \(K_0\) larger than the required loss in (17), and last take \(A_0\) large.

We use the Neumann Bakry–Émery log-Sobolev inequality in relative Fisher form. For a potential smooth up to the boundary \(W\) with \(\nabla^2 W\succeq\kappa I\) on a bounded convex polytope, normalized law \(d\omega\propto e^{-W}dz\), and smooth positive normalized likelihood \(q\),
\[
            D(q\omega\Vert\omega)\le
              \frac1{2\kappa}\int|\nabla\log q|^2q\,d\omega.         \tag{20}
\]
One derivation on smooth convex domains uses the reflecting heat equation with generator \(\Delta-\nabla W\cdot\nabla\). Entropy decreases at the Fisher rate. Differentiating the Fisher information gives the negative of twice the integrated sum of the squared Hessian of the log density and the Hessian of \(W\) on its log gradient, with weight \(q\). The additional boundary term is minus twice the weighted integral of the outward second fundamental form on the tangential log gradient, nonpositive by convexity and the Neumann condition. Thus Fisher information decays at rate at least \(2\kappa\) and integrating to equilibrium proves (20). Positive smooth initial data need no boundary condition by strong continuity in the Neumann form domain and the maximum principle. To pass to a polytope with nonconstant affine inequalities \(l_i(z)<0\), exhaust its interior by \(\sum_i e^{n l_i(z)}<1\) for large \(n\). The level is regular since the convex defining function attains a smaller value inside. These are bounded smooth convex domains. In the present application all densities and derivatives extend smoothly on each closed chart as functions of that chart, so normalized integrations converge there. This argument gives no factor depending on dimension or shape.

The unused interior frames carry no label information by Section 4. At fixed \(D,L\), the average divergence of \(\nu_a\) to \(\widetilde\nu\) equals the conditional mutual information of the slab plus \(D(\nu\Vert\widetilde\nu)\). Apply (20) with \(\kappa=c t/b^2\) to each \(\nu_a\) relative to \(\widetilde\nu\). The log derivative is
\(\nabla_Z\log\widehat f_a+\nabla_Z\Psi\).
After averaging in \(D,L\) the posterior normalization cancels in the resulting estimate
\[
 \begin{aligned}
 I(A:B_{\rm slab}\mid D,L)
 &\le C\frac{b^2}{t}
     \left(\sum_a\pi_a\int \widehat f_a
                   |\nabla_Z\log\widehat f_a|^2\,d\mu
                      +t^2 V b\Delta^2\right)\\
 &\le C\frac{b^2}{t}\bar E+C V b^3 t^{-7}.                         \tag{21}
 \end{aligned}
\]
Here (11) controls the first term, using \(\widehat f_a|\nabla\log\widehat f_a|^2=4|\nabla\sqrt{\widehat f_a}|^2\). No derivative crosses a record boundary. No pointwise bound on the likelihood ratio of a label to the stationary law is needed. Since \(L\) is determined by the slab and \(D\), (14) pays for its revelation. The last term of (21) is bounded by \(C V/b^3\). Combining (3), (4), (14) and (21) proves the proposed estimate (1).

### 8. The cap price and the resulting scale

For clarity the transfer comparison in YM-R309 can be applied without any cut in the spatial torus. Write
\[
  \lambda=\|T\|,\qquad D_j(x)=T^j(x,x),\qquad
  \rho_j(dx)=D_j(x)\,dx/Z_j,\qquad
  L_j^{\rm tr}=\mathbb E_\mu\log T^j(X_0,X_j),
\]
where \(dx\) is probability Haar on spatial links. Put
\(C_j=L_j^{\rm tr}-L_m^{\rm tr}+(m-j)\log\lambda\).
Given both caps the central spatial density is
\(T^b(X_{-b},x)T^b(x,X_b)/T^{2b}(X_{-b},X_b)\).
Its mean log ratio to \(\rho_m\) gives
\[
                     I(X_0:\mathcal C)=\log S_m+2C_b-C_{2b}.       \tag{22}
\]
The positive semidefinite kernel is continuous and strictly positive. For a positive top eigenfunction \(\phi\), obtainable by compactness and taking the absolute value in the Rayleigh principle, compare the conditional density of \(X_{m-j}=y\) given \(X_0=x\) with a probability transition:
\[
       \frac{T^{m-j}(x,y)T^j(y,x)}{D_m(x)}
               \quad\text{and}\quad
       \frac{T^{m-j}(x,y)\phi(y)}{\lambda^{m-j}\phi(x)} .
\]
The mean log eigenfunction terms cancel by stationarity and symmetry gives \(C_j\) as the average divergence. Thus \(C_j\ge0\). Also \(T^b(x,y)\le\sqrt{D_b(x)D_b(y)}\) by positive semidefiniteness, whence
\[
            C_b\le\log(S_b/S_m)-D(\rho_m\Vert\rho_b)
                             \le \log(S_b/S_m).
\]
The normalized eigenvalues belong to \([0,1]\) and include one. Their \(j\)-th powers sum to \(S_j\) for \(j\ge2\) by the Hilbert–Schmidt kernel and the spectral theorem. Use \(1\le S_m\) in (22) and \(S_{2b}\le S_b\) in \(K=2\log S_b-\log S_{2b}\) to obtain (2).

Suppose the separate periodic pressure estimate in YM-R314 (2) holds with \(K_b(t)\le C\log t\) for \(b\ge3,\ t\ge A_1 b^4\log(2b)\). The normalization by the single-link factor in that comparison cancels on the strip and doubled strip. YM-R165 (1) at the same bare coupling then gives
\[
         K(b;m,t)\le (2m/b-1)^3 K_b(t)\le C V\log t/b^3.
\] Choosing \(b=\lfloor c_1(t/\log t)^{1/4}\rfloor\) with sufficiently small fixed \(c_1>0\) gives, whenever \(m\ge4b\) and for sufficiently large \(t\),
\[
               \frac{\Gamma(\theta)}{V}
                   \le C t^{-3/4}(\log t)^{7/4},
               \qquad \theta\ge C_2 (t\log t)^{-1/2}.                \tag{23}
\]
For \(b=\lfloor t^{1/4-\delta}\rfloor\), any fixed \(0<\delta<1/4\), the bound is \(C t^{-3/4+3\delta}\log t\) at \(\theta\ge C_2 t^{-1/2-2\delta}\) under the corresponding hypotheses. Both heat thresholds are eventually below \(m^2/(160^2tJ^2)\), \(J=\lceil4\log_{3/2}m\rceil\), in the running regime \(m=LM,\ t\asymp\log M\) of YM-R301, for fixed positive integer \(L\).

## Not done / not checked

GAP: This draft needs independent review. Equation (23) also requires the matching periodic pressure estimate. It controls the ensemble capacity per spatial site. The upper bound on total capacity at those physical meshes still grows with \(V\). It supplies no bound on the larger compressed heat return, no small physical information profile, and no construction, uniqueness, seed or physical mass gap.

## Resume here

The deterministic claims to challenge are the interpolation estimate (8), the unit-round energy comparison (11), the linear cell test (12), and the penalty estimate (19) including configurations with irregular temporal sites. A failure of a local price test can be common given a particular cap or a particular label. Only its stationary cost was estimated, with every such cell retained in (21). Further progress requires paying for the continuous caps, sparse transports and three block means through their actual slow information, or extending the small-curvature regime beyond \(b^2 w\ll1\).
