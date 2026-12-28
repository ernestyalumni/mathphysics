# YM-SEED71qe. Closing the free boundary current

## Result

Take the actual restored transverse patch of SEED71qb at \(s\ge\beta\), \(2\le k\le s/2\), with sufficiently large coupling. Now set \(r=\lfloor\beta^{1/4}\rfloor\) and \(\ell=\log(2r)\). The N links V left for last lie on \(t=2s\) in directions a,b perpendicular to j, with both transverse spatial coordinates in \([s/4,3s/4]\) and j coordinates in d consecutive levels of \(1,\ldots,k-1\). Suppose the maximum-distance diameter \(D_0-2\) of their tails is at most \(r/4\). For the original history h just before V and either \(A=S\) or the fixed decoder T, I obtain
\[
 \boxed{\displaystyle
 E\big(E[A\mid h,V]-E[A\mid h]\big)^2
 \ \le\ 2 I(A;V\mid h)
 \ \le\ C\,d^2 N\,\beta^{-1/2}
                       (1+D_0\ell/r)^2.}                           \tag{1}
\]
This prices the **whole** late gain including the six readings of SEED71qd. For diameter at most \(r/\ell\) the last factor is bounded. At one j level a full square of both orientations with side \(m=o(r/\sqrt\ell)\) has vanishing total gain. For instance \(m=\lfloor\beta^{1/5}\rfloor\) gives \(O(\beta^{-1/10})\).

The key ordinary estimate is independent of the patches. In the canonical coordinate tree frame on a local four-dimensional lift let \(L_e=g_xU_e g_y^{-1}\) and \(A'_e=\delta^{-1}\operatorname{Im} L_e\), where \(\delta=\beta^{-1/2}\). For any deterministic real link coefficients w within maximum distance \(C_0\beta^{1/3}\) of the root and with zero lattice divergence everywhere, I obtain
\[
           \boxed{\displaystyle
           \left\|\sum_e w_e A'_e\right\|_2\le C\sum_e |w_e|.}      \tag{2}
\]
Constants can depend on fixed \(C_0\). The probability norm is at the original periodic SU(2) Wilson law of SEED69, with no conditioning or change of weights. The boundary term needed for (1) can be closed through plane tree edges for which \(A'_e=0\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the small-rectangle score estimate, log convexity, parallel derivatives, chart comparison and actual history geometry. The PI checked the first normal bond, four-dimensional extension of the shifted frames and the small-rectangle bound. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R334-path-moment SEED60-rotation SEED69-common-frame SEED71b-connector SEED71p-averaged-frames SEED71q-stereographic SEED71qb-dense SEED71qd-six-readings
do
    git show 96c1fac5d:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A rectangular estimate on the same torus

The four periods are \(4s,8s,8s,8s\). Write \(J=\lfloor\beta^{1/3}\rfloor\) and \(m_*=\lfloor J^{1/3}\rfloor\). On any two axes put \(t=\max(l_1,l_2)\) for the two positive side lengths of an ordinary rectangle. Through \(t\le C_1 J\) we have
\[
            \|U_{\partial(l_1,l_2)}-1\|_2
                     \le C\delta\left(\sqrt t+t/\sqrt{m_*}\right). \tag{3}
\]
Here and below \(C_1\) can be an arbitrarily large fixed constant. Reversals, base changes and translations preserve the bound.

First let \(t\le m_*\). Apply SEED71b §2 in the order of axes starting with the two sides, using its own common frame just for this estimate. The proof for a square works with upper side bound t as follows.

* The signed face indicator has at most \(t^2\) entries. Its sum of point residuals has second norm at most \(Ct^2/\sqrt J\le C\sqrt t\) by the displaced SEED69 estimate as in SEED71b (4).
* Its projected squared flux is at most \(Ct\), since the boundary has four straight runs of total length at most \(4t\), and the lattice Green bound \(C(1+|x|)^{-2}\) sums uniformly along each run. The cutoff error in curl norm is at most \(Ct^2/\lfloor\beta^{1/12}\rfloor^4\le C\sqrt t\). The parallel score Hessian error in squared norm is at most \(C\beta^{-1}t^5\) by the weighted inverse-cube sum in SEED71b §2. Thus the scaled imaginary sum has second norm at most \(C\sqrt t\).
* The framed faces telescope in columns exactly as for a square. The quaternion product remainder about the sum of imaginary parts costs at most \(C\delta^2t^4\le C\delta\sqrt t\) by the fourth moments on elementary faces.

For \(t>m_*\) put \(a_i=\min(l_i,m_*)\). For the mean real part W, the first case gives \(W(a_1,a_2)\ge1-Cm_*/\beta>0\). R334 §1 on each axis of this very torus gives log convexity in the length, with value one at zero. Interpolating each shorter length between zero and the larger one as in SEED71b (6) gives
\[
 W(l_1,l_2)\ge W(a_1,a_2)^{l_1l_2/(a_1a_2)}
           \ge\exp[-Ct^2/(\beta m_*)].
\]
This proves (3) by the chord identity. All lengths fit well inside the periods for sufficiently large coupling.

### 2. A mean frame on four-dimensional vertices

Enclose the root o and the support endpoints of w in a vertex box of side \(b\asymp J\) for a suitable dyadic b. Work in the signed coordinate order defining \(g_x\). Use the shifted nested dyadic grid of SEED71p §2 in all four directions, intersected with the box. Its shift \(\omega\) is uniform modulo b in each direction and reduced modulo each smaller power of two. Take the coordinatewise minimum of each nonempty cell as its anchor. A common parent above the largest cells has anchor o, which can be interior. Write \(q_x^\omega\) for transport through the successive anchors by coordinate paths ending at x, and set
\[
 Q_x=E_\omega[q_x^\omega g_x^{-1}],\qquad
                  Y_{xy}=Q_x L_{xy}-Q_y .
\]
These are ordinary random quaternions after a finite deterministic path average, with \(|Q_x|\le1\).

Compress a descending path from the finest scales upward. At side u the child path has already been compressed to a coordinate path, and its joining segment is another coordinate path. Merging the two uses boundedly many swaps of runs of lengths at most \(C u\), followed by cancellations of immediate retracings. The second-norm price of a swap is bounded by (3), since multiplying by any unit paths preserves chord lengths. This argument includes signed runs from the interior root. Summing geometrically and then averaging gives
\[
                 \|1-Q_x\|_2\le C\delta(\sqrt b+b/\sqrt{m_*}).      \tag{4}
\]
For adjacent x,y, the probability over shifts that u is their largest separating side is at most \(1/u\). At that shift the paths coincide down to the common parent. Compress the two remaining parts starting there, appending the edge from x to y on one side. They end with the same coordinate path. The cost on that event is at most \(C\delta(\sqrt u+u/\sqrt{m_*})\) in ordinary second norm. Therefore
\[
       \|Y_{xy}\|_2\le C\delta\sum_{u\le b\ {\rm dyadic}}
                       (u^{-1/2}+m_*^{-1/2})\le C'\delta .         \tag{5}
\]
The factor \(1/u\) is used **before** taking a square in the shift average. The number of scales is \(O(\log(2\beta))\), absorbed by \(\sqrt{m_*}\).

Zero divergence implies \(\sum w_{xy}(Q_x-Q_y)=0\). In the quaternion algebra, with the order of factors fixed,
\[
 \sum w_e(L_e-1)
    =\sum w_e Y_e+\sum_{e=(x,y)}w_e(1-Q_x)(L_e-1).                  \tag{6}
\]
For the last product use \(p=\max(4,\log\beta)\), \(1/q=1/2-1/p\). SEED60 (1) on the canonical strips gives \(\|1-L_e\|_p\le C\delta\sqrt{pb}\) as in SEED69 (4). By \(|1-Q|\le2\) and (4),
\[
 \|1-Q_x\|_q\le 2^{2/p}
        [C\delta(\sqrt b+b/\sqrt{m_*})]^{1-2/p}
        \le C'\delta(\sqrt b+b/\sqrt{m_*}).
\]
The last step uses polynomial scales. Thus the second norm of each product divided by \(\delta\) is at most
\[
            C\delta\sqrt p\,(b+b^{3/2}/\sqrt{m_*})\le C' .
\]
Taking the scaled imaginary part of (6) and using (5) proves (2). This argument needs neither a choice of unit representative for Q nor an inverse of Q.

### 3. Closing the free annulus through the pinned plane

Use the SEED71qb §1 tree, ordered a,b,j,normal and rooted on the preceding j level at the transverse coordinates of an active tail. The plane tree paths use supplied links and every tree link has \(L_e=1\). The same local two-sided geometry holds through radius \(4r\), since the patch is internal transversely and \(r=o(s)\). Keep the precision matrix D, common shift B, stereographic X and scores Z of SEED71qb at our radius r. Every active stencil fits in the plateau of every active cochain. In particular the inverse bound \(\|D^{-1}\|\le C d^2\) is unchanged. The single supplied root level and all supplied j rails are important here.

For an active link e let a denote its unit cochain, multiplied at bond midpoints by the smooth cutoff of SEED71q §2, and put \(K=d_1^*d_1\). Let w agree with \(Ka\) on free off-plane bonds, zero elsewhere. This includes the first normal bonds leaving the plane in both directions. I claim
\[
 \|w\|_{\ell^1}\le C/r,\qquad
 {\rm supp}\,(d_0^*w)\subset\{\text{plane vertices}\},\qquad
 \|d_0^*w\|_{\ell^1}\le C/r^2 .                                   \tag{7}
\]
Here \(d_0\) is vertex-to-edge difference. The support assertion follows since every incident edge at a vertex off the plane retains its full \(Ka\) value, and \(d_0^*K=0\).

For the sizes, the uncut cochain is harmonic on these free links. Its amplitude and same-side differences on the cutoff annulus are \(O(r^{-3})\) and \(O(r^{-4})\), respectively. Every off-plane stencil lies on one closed half including its boundary tangential entries. In depth coordinates on that half the normal equation contains only tangential backward differences of
\(\partial_i a_n-\partial_n a_i\) for tangential i. On the first normal bond the normal forward difference uses tangential entries at depths 0 and 1. They still differ by \(O(r^{-4})\), since the Fourier multiplier changes by \(\alpha-1\) in SEED71q §2. The tangential equation at depth 1 uses normal entries at depths 0 and 1 on this same half. Neither equation differences normal entries across the interface.

Hence on **every** off-plane stencil the commutator is bounded by \(C r^{-5}\). Indeed a product difference gives one cutoff difference times a first cochain difference or two cutoff differences times the amplitude. In mixed terms the same rule holds on the translated lattice of the input component. For a tangential-plane output no such improvement is needed. The commutator has \(O(r^4)\) possible free entries and at most \(O(r^3)\) first normal bonds. Only the latter can contribute to the plane divergence. This proves (7).

The divergence sums to zero. Route its negative on the unique plane tree paths between the root and the indicated vertices, adding a real plane cochain c with \(d_0^*c=-d_0^*w\). Each path has length \(O(r)\) so that \(\|c\|_{\ell^1}\le C/r\). The added entries are supported on tree edges. Thus (2) gives
\[
       \left\|\sum w_l A'_l\right\|_2
        =\left\|\sum(w_l+c_l) A'_l\right\|_2\le C/r .               \tag{8}
\]
Only the ordinary residual pairing was changed. The derivative still uses the original a and never varies the added links.

### 4. Return to the actual signed prediction

The other terms in SEED71qb (5) have second norm at most \(C\delta(r+D_0\ell)\) at this r. To see that the scale change is allowed, take the auxiliary radius \(128r\), so \(4(128r)^3\le\beta\) eventually. The displaced SEED69 (15) with that radius bounds the fourth norm of each point residual by \(C/\sqrt r\). The cochain has first norm \(O(r)\), rotation fourth norms are \(O(\delta\sqrt r)\), and the signed auxiliary score term in SEED71qb §3 still costs \(C\delta r\). The four-link expansion on each dyadic shell of size t uses fourth chord norms at most \(C\delta\sqrt{t+D_0}\) and bounded first mass of the curl per shell. Summing gives the stated bound without assuming \(D_0\ell\le C r\). Combining with (8) yields for each active row
\[
                 \|Z_e-(D A')_e+B_e\|_2
                   \le C[r^{-1}+\delta(r+D_0\ell)].               \tag{9}
\]

Given the original h and A, the relative score of X against the common Gaussian \(N(D^{-1}B,D^{-1})\) is the conditional mean given \(h,A,X\) of
\[
                  R_0=DX-B+\nabla\log\rho(X)-M^{-\mathsf T} Z.
\]
Here \(\rho\) is product stereographic Haar density and M is the block rotation derivative of SEED71qb §4. Its proof uses only the original free directions and the pinned paths. It is unchanged by (8). The chart terms in second norm per row cost at most
\(C(\delta^2 D_0^{3/2}+\delta+\delta\sqrt{D_0})\) by the pole estimate and the absolute plane row sum in SEED71qd §4, hence at most \(C/r\). By (9), conditional Jensen, Gaussian logarithmic Sobolev after whitening and the information chain rule,
\[
          2 I(A;V\mid h)\le E\|D^{-1/2}R_0\|^2
                \le C d^2 N [r^{-1}+\delta(r+D_0\ell)]^2.
\]
Together with binary Pinsker this proves (1).

## Not done / not checked

**GAP:** The left side of (1) equals the sum of the original centered squared restoration gains within the terminal patch, by martingale orthogonality for any internal order. All earlier gains in the blind cut remain unbounded by this argument. The estimate requires the other local plane links already supplied, with both normal halves free. At the running cutoff keep \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with fixed physical side before the original outer returns. No estimate for the full sign, full cell or physical gap follows.

## Resume here

Apply (2) to the ordinary point kernel of SEED69, where the pairing already has zero divergence. Check the cutoff in its leading score before using any improved perimeter estimate.
