# YM-R345 | A slab record from rectangle bounds and averaged transports

## Result

Take the ordinary periodic fundamental \(SU(2)\) Wilson law \(\mu\) with coupling \(t\), even time period \(m\), spatial periods \(2m\), probability Haar and \(V_{\rm sp}=(2m)^3\). Write \(X_j\) for the spatial field at time \(j\). For the single-slice ensemble of YM-R300 (4), the finite label \(A\) has positive priors \(\pi_a\) and smooth positive gauge-invariant likelihoods \(f_a\) normalized under \(\mu\), with \(\sum_a\pi_a f_a=1\) pointwise. Use the original all-link unit round metric, nats and
\[
                \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
                \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}.
\]
Let \(2\le r\le b\le R\) be integers, \(L\) a sufficiently large fixed integer as in YM-R336 and \(A_0\) a sufficiently large absolute constant. The proposed range is
\[
              m\ge100 L R,\qquad t\ge A_0 R^2(\log(2R))^3 .          \tag{1}
\]
With \(\mathcal C_b=(X_{-b},X_b)\), we obtain on paper
\[
 \boxed{\displaystyle
  I(A:X_0)\le I(X_0:\mathcal C_b)
              + C V_{\rm sp}\left(\frac{\log t}{R^3}
                                          +\frac b{r^4}\right)
              + C\frac{r^2}{t}\bar E .}                              \tag{2}
\]
Here \(b\) is the slab radius, \(R\) the spatial patch scale and \(r\) the finest observation scale. Equation (2) has the form of YM-R343 (2) with a weaker temperature requirement. Consequences include the following.

* At \(r=b,\ R=\lceil b(\log t)^{1/3}\rceil\) under (1), including \(m\ge100L\lceil b(\log t)^{1/3}\rceil\), the conditional cost beyond the cap information is at most \(C V_{\rm sp}/b^3+C b^2\bar E/t\). In particular the temperature condition holds eventually for every fixed \(b=\lfloor t^a\rfloor,\ 0<a<1/2\).
* At \(R=b\) and \(r=\lfloor b/(\log t)^{1/4}\rfloor\ge2\), requiring \(b\ge2(\log t)^{1/4}\),
\[
      \Gamma(\theta)\le2K(b;m,t)+ C V_{\rm sp}\log t/b^3
                \quad\left(\theta\ge C_0 b^2/(t\sqrt{\log t})\right). \tag{3}
\]
As before, \(K(b;m,t)\) compares two log Wilson integrals of length \(b\) with one at length \(2b\), on unchanged spatial sides \(2m\) at the same \(t\).

The second term of (3) per site has order \(t^{-3/2}(\log t)^{11/2}\) at \(b=\lfloor c_0\sqrt t/(\log t)^{3/2}\rfloor\), with a sufficiently small fixed \(c_0>0\), for \(\theta\ge C_1(\log t)^{-7/2}\). If the separate periodic comparison proposed in YM-R346 gives \(K(b;m,t)\le C V_{\rm sp}\log t/b^3\) there, the same upper bound per site holds for the capacity. Equations (2) and (3) do not assume that additional periodic estimate. The transverse error control of YM-R341 alone does not supply it.

## Labels

**conjectured**. Paper argument for independent review. The probability input is YM-R338 (2), which uses YM-R330. The interpolation uses the mechanism of YM-R339 Sections 2–3, worked out here with two varying connections, nonzero initial discrepancy, open time and possibly failed normalizations. We use the deterministic slab chart of YM-R336, the smooth choices and posterior identities of YM-R335 and the common chart and observation argument of YM-R343. No periodic Coulomb continuation or handle condition is needed. No measurements or formal replay.

## Evidence

### 1. Scales and local witnesses

Write the slab at times \(0,\ldots,H=2b\), with fixed spatial caps \(U^-,U^+\). An edge \(i\) is free if temporal or interior spatial, and \(\mathcal B\) is the list of all free links. Use \(W_i\) for the comparison field repeating \(U^-\) at every level including the top, with identity temporal links. For a spatial site \(s\), let \(P_{s,j}\) be the product of temporal links from the bottom to level \(j\), and \(g_s=P_{s,H}\).

Use the spatial anchor grid with spacings in \([b,2b]\) from YM-R343 and the separate spatial patch grid of spacings in \([L R,2 L R]\). For YM-R336 Section 4 use the patch between the two neighboring grid vertices on every coordinate, enlarged by four sites at each end. Thus each side is between \(2LR\) and \(4LR+8\le5LR\), and lies within radius \(3LR\) of its vertex. Exchanges within this lift have sides at most \(5LR\) and fit the local witness. Use the unique short displacement lifts and a single fixed coordinate order for runs throughout. Every sphere net is fixed and finite. It is evaluated at the current quaternion. The centers \(c_p,V_i\) identified by the record stay fixed, including during chart differentiation. Set
\[
     \eta=\epsilon_0/R,\qquad
     \delta=\lambda b\eta,\qquad
     \tau=M\sqrt{\log t/t}.                                        \tag{4}
\]
Choose \(\epsilon_0\) sufficiently small for YM-R343 Section 1, then \(\lambda>0\) sufficiently small, \(M\) sufficiently large and finally \(A_0\) large enough. The last choice allows
\[
                    R\tau\log(2R)\le c_*                             \tag{5}
\]
for any fixed required small \(c_*>0\), since \(t/\log t\) is increasing and at the threshold in (1), \(R^2(\log t)(\log(2R))^2/t\le C(1+\log A_0)/A_0\). In particular \(C b\tau\le\delta\) can be imposed for any fixed constant \(C\) needed below.

For any specified link, anchor, vertex or patch, use a deterministic local witness centered at its spatial base, or the coarse grid vertex of the patch. Take a spatial box of maximum radius \(16 L R\) about that site and the full time slab, using consistent lifts by (1). Require every straight coordinate rectangle therein with positive integer sides \(p,q\le6 L R\), in either orientation, to have
\[
                        |U_{\partial\mathcal R}-1|\le\tau\sqrt{p q}.
                                                                         \tag{6}
\]
With \(M\) large enough the individual tail is at most \(C_L t^{-30}R^{-6}\) by YM-R338 (2) and \(R^6\le C t^3\). This applies in space and in mixed directions with temporal length at most \(2b<m\). The number of entries is at most \(C_L R^6\), by counting starting vertices and side lengths. Every side lies within its own period. YM-R338 (2) gives failure probability at most \(C t^{-30}\) for each such specified witness after increasing \(M\). This uses only \(R\le C\sqrt t\) and the unconditional ordinary periodic law. The bound also controls rectangles of \(W\), since the mixed ones for \(W\) have identity product and its spatial ones are those on the bottom. We use no simultaneous event over the whole physical torus.

### 2. Interpolate two fields on nested grids

Here is the deterministic estimate needed on a box. In at most four axes take a grid of parent cells of side lengths comparable to \(h\), with fixed aspect constants. In our applications \(h=b\) with lengths \(b\) through \(2b\), or \(h=L R\) with lengths \(2L R\) through \(5L R\). Subdivide each original interval of length \(m_i\) at level \(k\) by positions \(\lfloor j m_i/2^k\rfloor\), \(0\le j\le 2^k\), relative to its left endpoint. Retain distinct integer positions. These grids are nested and become the full lattice at \(K=\lceil\log_2(C h)\rceil\), taking \(C=2\) or 5 respectively. Before the last refinement, parent lengths and all positive child lengths are comparable to \(h_k=h/2^k\), with absolute constants. This follows from the floor and ceiling bounds, and from \(h_k\ge1/C\) when refinement is still needed. Some directions can already have unit edges.

For two link fields \(U,W\) write their ordered transports between vertices by signed coordinate runs as \(U_{v,z},W_{v,z}\). Assume the rectangle bound (6) for both throughout the box. At the current grid vertices let \(F_v\) be unit quaternion frames, and put
\[
       d_k=\max_{v,v'}\frac{|F_v U_{v,v'}-W_{v,v'} F_{v'}|}{|v'-v|}
\]
over its neighboring grid edges. The maximum can be restricted at every stage to descendants of one closed initial cell. For each new point \(z\) of a child grid take in a parent cell
\[
          B_v(z)=W_{v,z}^{-1}F_v U_{v,z},\qquad
                         Z(z)=\sum_v w_v(z) B_v(z),                  \tag{7}
\]
where \(v\) runs over the parent corners and \(w_v\) are the nonnegative multilinear interpolation weights. On a cell face only corners of that face occur, and the paths from those corners lie in the face. Thus the value is well-defined for shared boundaries. Old vertices retain their frames. For now define \(F_z=Z(z)/|Z(z)|\) on new vertices.

For corners \(v^-,v^+\) paired along a parent edge of length \(m\), comparison with that edge followed by the path from \(v^+\) gives
\[
           |B_{v^-}(z)-B_{v^+}(z)|\le m d_k+C h_k\tau .
\]
Moving the initial edge through the preceding runs costs at most three rectangular exchanges per field, each of sides bounded by \(C h_k\). Combination or cancellation in the same direction is exact. All rectangles are inside the parent cell. Connecting any two corners by paired edges and expanding the norm of the weighted sum of unit vectors gives
\[
                         |Z(z)|^2\ge1-C h_k^2(d_k+\tau)^2.            \tag{8}
\]
For a child edge \(z,z'\) in that cell of length \(s\), appending it to each ordered corner path and sorting the last step of runs gives
\[
              |B_v(z)U_{z,z'}-W_{z,z'}B_v(z')|\le C h_k\tau .
\]
The difference of the weights contributes at most \((s/m)(m d_k+C h_k\tau)\) in the changing direction, by pairing opposite corners with their common transverse weights. Those transverse weights sum to one. Thus the unnormalized discrepancy is at most \(s(d_k+C\tau)\), retaining coefficient one on \(d_k\). For nonzero vectors normalization costs a factor at most the inverse geometric mean of their norms, by expanding both squares. By (8),
\[
          d_{k+1}\le
             (d_k+C_1\tau)/(1-C_2 h_k^2(d_k+\tau)^2)                \tag{9}
\]
when the loss in the denominator is at most \(1/2\).

For sufficiently small \(h(d_0+\tau)\), (8) gives \(|Z|\ge3/4\) throughout, and
\[
                   d_k\le 2(d_0+C_1 k\tau),\qquad
                   d_K\le C(d_0+\tau\log(2h)).                      \tag{10}
\]
Nesting puts each child edge in a closed parent. Directions at unit length between old vertices need no change. Write \(\ell_i=C_2 h_i^2(d_i+\tau)^2\). Prove simultaneously \(d_j\le\prod_{i<j}(1-\ell_i)^{-1}(d_0+C_1j\tau)\) and \(\sum_{i<j}\ell_i\le(\log 2)/2\). Indeed on the inductive bounds the sum of the denominator losses up to any step is bounded by
\(C h^2\sum_{k\ge0}4^{-k}(d_0+(k+1)\tau)^2\le C' h^2(d_0+\tau)^2\).
Choose this small enough that the product of the inverse denominators is at most two, also ensuring the asserted lower bound in (8). Unrolling (9) proves the induction even when \(d_0\) is much larger than \(\tau\).

Apply this first in three dimensions to the bottom spatial patches of YM-R343 Section 1. In the lifted patch of side lengths between \(2 L R\) and \(5 L R\), set the initial corner frames equal to the ordered bottom transports from its lower corner. The comparison field in this application is identity. An ordered corner path followed by a full initial edge differs from the next path by sorting through at most two other runs, of lengths at most \(5 L R\). Thus \(d_0\le C\tau\) on the witness for this patch. Equation (10) supplies a bottom frame with edge errors at most \(C\tau\log(2L R)\le\eta\) by (5). Use this deterministic construction at fixed bottom cap, declaring a failed patch if any needed average has norm below \(3/4\) or if the final slope test fails. The failure probability is at most \(Ct^{-30}\) per patch. The frame here is used for the localization and the means, independent of the following construction on the whole slab.

### 3. Average the sparse temporal transports before drawing centers

For each lower corner \(p\) of a half-open anchor block \(B_p\) of spatial vertices, with \(b^3\le |B_p|\le8b^3\), form the ambient quaternion average
\[
               a_p=|B_p|^{-1}\sum_{s\in B_p}
                          U^-_{p,s} g_s (U^+_{p,s})^{-1}.            \tag{11}
\]
All paths on the fixed caps are ordered coordinate runs. On the local witness each summand differs from \(g_p\) by at most \(C b\tau\). Indeed moving the full vertical run past each of the at most three spatial runs uses a rectangle of height \(H=2b\) and width at most \(2b\). This bound uses the full rectangles, without summing the chords of unit-width strips. Hence \(|a_p|\ge3/4\) and \(\left|a_p/|a_p|-g_p\right|\le C b\tau\le\delta\) there.

Use a smooth nonnegative unit partition of squared amplitudes on the sphere at radius \(\delta\) as in YM-R335 (8), from a \(\delta/4\)-separated net. At \(|a_p|\ge3/4\) draw a symbol with these probabilities at \(a_p/|a_p|\), using its center \(c_p\). At \(|a_p|\le1/2\) use one special symbol with value one. Interpolate in between by multiplying the net amplitudes by \(\sin\vartheta(|a_p|)\) and using \(\cos\vartheta(|a_p|)\) for the special symbol, where \(\vartheta\) is smooth, zero through \(1/2\) and equal to \(\pi/2\) from \(3/4\). The net amplitudes vanish near zero before any normalization is needed. These draws are independent conditional on the field. On the witness every supported symbol now obeys
\[
                               |c_p-g_p|\le2\delta .                 \tag{12}
\]

The averaged choice is significant for derivatives. Given the caps, the \(g_s\)'s at different sites use disjoint original temporal links. Each individual product has squared Hilbert–Schmidt derivative at most \(C H\), including all its columns of tangent inputs. Multiplication by the two cap products is isometric. Thus
\[
                  \|d_{\mathcal B} a_p\|_{\rm HS}^2
                        \le C H/|B_p|\le C/b^2 .
\]
The sum of the squared free derivatives of the amplitudes of a single anchor is at most \(C/(b^2\delta^2)\) on **every** field. The direct product \(g_p\) has the bound \(C H/\delta^2\) for its sampled amplitudes. The latter cost can be too large after multiplication by \(b^2/t\) on the range (1).

The anchor entropy proof of YM-R343 Section 2 still works. Predict a neighboring anchor by transporting the preceding center along the two straight cap edges. The true transport discrepancy is bounded by \(C b\tau\) using one full rectangle. Equation (12) at the two anchors then puts the new center within \(C\delta\) of the prediction, except on a set of probability at most \(C t^{-30}\) under the original law, uniformly for supported choices. The witnesses may be taken in the single specified box for that pair, since both half-open blocks and the connecting path are within \(4b\) per coordinate. Count success by the center lying within \(C\delta\) of that predictor. This uses only the caps and revealed symbols and changes no history amplitude. The binary entropy of failure is averaged by concavity, and the full net has size at most \(C(R/(\lambda\epsilon_0 b))^3\). The separated net has only a bounded number of centers in this ball, and the special symbol adds at most one. Along a rooted spanning tree of the grid the first symbol costs \(C(1+\log(R/b))\) and each subsequent one costs at most \(C+C t^{-30}\log t\) by revealing the success bit and using the full alphabet only on failure. This uses unconditional failure probabilities averaged over the actual prior histories. As \(m\ge100 L R\), the total is at most \(C V_{\rm sp}/b^3\).

### 4. Interior frames, the top cap and normalization failures

Apply the four-dimensional interpolation of Section 2 with the original \(U\) on the slab and \(W\) from Section 1. The initial spatial grid is the anchor grid, and the initial time interval is the single interval of length \(H=2b\). At bottom corners use frames one and at top corners use the drawn \(c_p\). At each refinement, use the following conventions.

* Retain all old frames. The bottom stays one, since every active corner for a bottom point belongs to the bottom and the two transports there are identical.
* On the top use normalized (7) when \(|Z|\ge1/2\) and identity otherwise. Every contributing corner belongs to the top and its path is entirely on the top. The two transports for these paths are the original top and the repeated bottom cap. Thus at **every level** the entire top depends only on the caps and the recorded anchor symbols, even outside the witness. No interior normalization choice, free link value or derivative is needed to recover it at these fixed data.
* At each new interior vertex \(z=(s,j)\), compute (7) from the previously assigned corner frames. With probability \(\sin^2\vartheta(|Z|)\) use its unit normalization. With the remaining probability \(\cos^2\vartheta(|Z|)\) use the fallback frame \(P_{s,j}\) from the original temporal column. Record the branch. The draws at a level are independent given the field and previous choices. Each interior vertex is assigned just once.

At a shared face, (7) is intrinsic to that face, so the first assignment is unambiguous. The fallback is defined per vertex. For an interior gauge \(h\) equal to one on both caps, the transport \(U_{v,z}\) changes to \(h_v U_{v,z}h_z^{-1}\). The old frames change to \(F_v h_v^{-1}\) by induction, and \(W\) stays fixed. Therefore \(Z(z)\) changes to \(Z(z)h_z^{-1}\). Norms, branch probabilities and the branches at the fixed caps are unaffected. The fallback has the same covariance and each interior frame changes to \(F_z h_z^{-1}\). Thus
\[
                    A_i=F_x U_i F_y^{-1}\quad(i=(x,y))
\]
is invariant under interior gauges. With the top frame frozen by the recorded anchor symbols, this is a representative after the fixed top change used in YM-R335 Section 4.

To verify uniform local success, consider the initial cell containing a specified final edge or new vertex. The corner vertices are lifted consistently within that cell. A spatial parent edge at the bottom has zero discrepancy. A vertical parent edge has discrepancy at most \(2\delta\) by (12). For the top parent edge \((p,p')\) the discrepancy is
\[
                   |c_p U^+_{p,p'}-U^-_{p,p'}c_{p'}|
                          \le 4\delta+C b\tau
\]
by the corresponding full vertical rectangle. Consequently \(d_0\le C(\delta/b+\tau)\) on its witness. All reports needed for the corner centers use only their respective half-open blocks and cap paths. The descendants of the cell use only its own old frames, with the same property on common faces. The entire cell, its anchor averaging blocks and every path just used lie in the specified spatial neighborhood of radius \(16 L R\). The same statement holds when a cell crosses a coordinate seam, using the short consistent lifts. Thus the proof of (8)–(10) on this **single cell** applies by induction to every supported history there. All new averages have norm at least \(3/4\), so the normalized branch has probability one at interior vertices and is used on the top as well. Every final edge in the cell satisfies
\[
                       |A_i-W_i|\le C(\delta/b+\tau\log(2b))
                                      \le\eta                       \tag{13}
\]
by the choices of \(\lambda\) and the threshold in (5). In particular every specified fallback draw has probability at most \(C t^{-30}\), regardless of how many failures occur elsewhere. The same probability bound holds for a specified transformed top link outside the threshold \(\eta\).

#### 4.1. Free derivatives of the sequential choices

At fixed caps and a fixed branch history, normalizations used with positive probability have \(|Z|>1/2\). The top is fixed as proved above. A path product \(U_{v,z}\) involves \(O(b)\) distinct links and its squared Hilbert–Schmidt derivative is at most \(C b\). If the largest operator derivative norm of the old frames on a supported prefix is \(D_k\), then the derivative of (7) has norm at most \(D_k+C\sqrt b\), using the sum of the weights. The normalization has operator derivative at most 2 and the fallback derivative norm is at most \(C\sqrt b\). Therefore
\[
                    D_{k+1}\le2D_k+2C\sqrt b,\qquad
                    D_0=0,\qquad D_K\le C b^{3/2}.                  \tag{14}
\]
Here the interior depth is \(K=\lceil\log_2(2b)\rceil\). The same bound holds for the derivatives of \(Z\) and each transformed \(A_i\). No estimate of the derivative as a function of the discrete anchors is used.

For the branch at one vertex, the sum of the squared derivatives of its two amplitudes is at most \(C b^3\), and vanishes unless \(1/2<|Z|<3/4\). This interval is excluded by the witness on every supported prefix for that vertex. Differentiability of the entire history amplitude holds also for a vanishing average. On a specified normalized branch the amplitude vanishes identically for \(|Z|\le1/2\). Any product of amplitudes involving such a choice can be extended by zero across an undefined normalization. More precisely, at a first zero denominator all preceding choices in that fixed history have smooth frame functions locally, and the first singular normalization's own amplitude is zero on a neighborhood. At the nonzero switching thresholds every expression involving the normalization is smooth, with the stated cutoffs. The top switch is held fixed in all these derivatives. These conventions give smooth nonnegative amplitudes in the free variables for each complete record, including histories that are impossible at the given field.

### 5. Exceptional links, entropy and selection cost

The finite record \(D\) consists of the anchor symbols, the interior branch choices, and the free-link draws of YM-R335 Section 2. For the latter use the \(A_i\) constructed above and threshold \(\eta\). The default background \(V_i=W_i\) has amplitude one through chord \(\eta\) and zero from \(2\eta\) onwards, using the smooth cosine transition. The complementary sine amplitude is multiplied by a normalized net of radius \(\eta\) on \(A_i\), with the chosen center as \(V_i\) and an exceptional mark. At every field of positive draw probability, the resulting representative has \(|A_i-V_i|\le2\eta\) at every free link. The squared derivative sum for these choices at one link is bounded by
\[
                    C b^3\eta^{-2}{\bf1}_{|A_i-W_i|>\eta}
\]
by (14) and the net bound. Mark a top edge exceptional if its transformed value in the fixed top frame differs from the bottom by more than \(\eta\). Use the coarse patch tests of Section 2. Both are determined by the caps and the record. Form \(\mathcal F\) and all the mean maps of YM-R343 Section 1.1. In particular each face touching an exceptional free or top edge contributes all its free participants, and every failed patch contributes the free links based there.

With the stationary field and the actual draws we have
\[
         \mathbb E|\mathcal F|\le C V_{\rm sp} b t^{-30},
                       \qquad H(D\mid\mathcal C_b)\le C V_{\rm sp}/b^3 .
                                                                         \tag{15}
\]
For the first count a failed patch has at most \(C_L R^3 b\) links and there are at most \(C V_{\rm sp}/(L R)^3\) patches, each with failure probability at most \(C t^{-30}\). Edge incidence is bounded. For the entropy, besides the anchor estimate there are \(O(V_{\rm sp} b)\) vertices and links with unconditional nondefault probabilities at most \(C t^{-30}\) each by the local witnesses. Thus the added entropy is at most \(C V_{\rm sp} b t^{-30}\log t\) by subadditivity and the binary entropy estimate, with polynomial-size link alphabets. No rarity assertion is made conditional on a realized anchor history or on an ensemble label.

Let \(s_d\) be the nonnegative product of the successive amplitudes for record \(d\). These are functions of the original free links at fixed caps and satisfy \(\sum_d s_d^2=1\). They obey
\[
       \int\sum_d|d_{\mathcal B}s_d|^2\,d\mu
        \le C\frac{V_{\rm sp}}{b^3}\frac1{b^2\delta^2}
             +C V_{\rm sp} b^4(1+\eta^{-2})t^{-30}.                 \tag{16}
\]
For two consecutive stages \(a_j,c_{j,k}\) of normalized amplitudes the pointwise identity is
\[
          \sum_{j,k}|d(a_j c_{j,k})|^2
          =\sum_j|d a_j|^2+\sum_j a_j^2\sum_k|d c_{j,k}|^2 .
\]
The cross term vanishes because \(\sum_k c_{j,k}\,d c_{j,k}=0\). Iterate down the history, conditioning on the field for all draws. Zero-weight histories contribute no derivative of a nonnegative smooth amplitude at a zero. The first charge in (16) is the averaged anchor estimate in Section 3. For all remaining terms the derivative bounds of Section 4.1 and the free-link net bound are zero on the respective witnesses on supported prefixes. Averaging the prefix weights and then the stationary field proves (16), including dependence on previous choices.

It follows on (1) that
\[
                  \frac{r^2}{t}\int\sum_d|d_{\mathcal B}s_d|^2\,d\mu
                                       \le C V_{\rm sp}/b^3 .        \tag{17}
\]
Indeed \(r^2/(t b^2\delta^2)\le C r^2R^2/(t b^4)\le C\) by \(r\le b\le R\), \(R^2\le C t\). The second charge after division by \(V_{\rm sp}/b^3\) and multiplication by \(r^2/t\) is at most \(C b^7 r^2(1+R^2)t^{-31}\), uniformly bounded by the same scale restriction.

### 6. Conditional law and observation costs

We spell out why the altered record permits the information argument of YM-R343. The exterior is integrated at fixed **original** caps, yielding \(\widehat f_a\) and the free derivative inequality YM-R335 (5). Given both caps and record \(d\), rotate only the top frame by its constructed value before taking the slab chart. This is a fixed change of variables with no free-link derivative of that frame. It acts on the incident temporal links by right multiplication by the inverse frame and on the top spatial links by site rotations. All slab prices in these coordinates are unchanged. The corresponding interior-gauge representative \(A_i\) is close to \(V_i\) for every supported \(d\), independently of how the flags were selected. The chart therefore covers the positive support by YM-R336 and the strengthened scalar support of YM-R343 Section 1. The interior gauges leave all the \(s_d\) and \(\widehat f_a\) invariant. No hard success event occurs in the comparison law.

Specifically let \(\gamma_d\) be the unweighted prior chart measure of mass \(m_d\le1\), at these caps, before multiplying by \(p_d=s_d^2\). Let \(P_d=\Pr(D=d\mid\mathcal C_b)>0\). As in YM-R343 (15),
\[
         \nu=p_d\gamma_d/P_d,\qquad
         \omega=\gamma_d/m_d,\qquad
                      D_{\rm KL}(\nu\Vert\omega)
                       =\int\log(p_dm_d/P_d)\,d\nu\le-\log P_d .
\]
At the same fixed caps and record, let \(Y\) be the list (17) in YM-R343. It observes \(u_{\mathcal F}\) with independent scalar noise variance \(1/(K_0 t)\), then all successive linear means \(\mathcal M_s u\) at scales \(s\) from \(R\) to \(r\) by ceiling-halving, with independent scalar variances \(s^2/(K_0 t)\), stopping exactly at \(r\). Here \(K_0\) is the fixed large constant of that comparison. The background, fixed top and maps are held unchanged through every observation. The channel from \(u\) is identical under both laws. The hypotheses of YM-R343 (9) hold by the same patch tests, \(R\eta=\epsilon_0\) small and (1) here implying \(t\ge A R^2\) for large \(A\).

The initial observations of \(\mathcal F\) and the means at \(R\) cost at most \(C V_{\rm sp} R^{-3}\log t\) by (15) and the Gaussian scalar variance bound, since the means have at most \(C V_{\rm sp}/R^3\) rows with magnitude at most \(C R^2\) each. These are second-norm normalized sums, so the variance-to-noise ratio is at most \(C K_0tR^2\). Each costs at most \(\tfrac12\log(1+C K_0tR^2)=O(\log t)\). This uses (1) and does not need uniformly bounded averages in that normalization. At the finer stages YM-R343 (19)–(22) apply. In brief, the preceding comparison posterior has curvature \(c t/s_{\rm prev}^2\) on the same convex domain, the next mean map has norm at most one and the next noise variance is \(s^2/(K_0 t)\) with \(s_{\rm prev}\le2s\). Therefore the next output, centered by its comparison conditional predictor and divided by its noise standard deviation, has a conditional squared exponential moment bounded by \(e^{C d_s}\) for a fixed small exponent, where \(d_s\) is its row count. These output quantities are measurable through their respective stages, so the exponential moment iterates. Data processing bounds the divergence of the entire output law by \(-\log P_d\). The entropy inequality transfers the sum of squared prediction errors to the actual law at this one divergence cost. Gaussian comparison at the same noise covariance then bounds the actual label information of the refinements. The summed row count is at most \(C V_{\rm sp} b/r^4\), and the average divergence cost is at most \(H(D\mid\mathcal C_b)\) by (15). Hence
\[
         I(A:Y\mid\mathcal C_b,D)
             \le C V_{\rm sp}\left(\frac{\log t}{R^3}
                                               +\frac b{r^4}\right).
\]

The comparison posterior after the final observation has curvature \(ct/r^2\). On it the actual label likelihood is proportional to \(s_d^2\widehat f_a\). The convex-domain log-Sobolev estimate and posterior averaging YM-R343 (23) and YM-R335 (19)–(20) give
\[
      I(A:\mathcal B\mid\mathcal C_b,D,Y)
            \le C\frac{r^2}{t}
                    \left(\bar E+\int\sum_d|d_{\mathcal B}s_d|^2d\mu\right).
\]
For this step the fixed-record coordinate derivative still costs at most a constant times the original free derivative by taking the representative \(q(u_i)V_i\) in the chart. No derivative of the dyadically constructed representative is used in that coordinate comparison. Its derivatives were charged explicitly in (16) for the selection probabilities. The likelihood gradients are integrated with the true posterior weights, cancelling the normalizations of each observation density. These statements require neither the true posterior nor any conditional law given a witness to be uniformly log-concave.

Now use (15), (17) and the chain rule YM-R335 (6), with \(b^{-3}\le b/r^4\), to obtain (2). The transfer comparison \(I(X_0:\mathcal C_b)\le2K(b;m,t)\) from YM-R318 (22) gives (3). At the displayed endpoint choice of \(b\), \(b^2(\log(2b))^3\le C c_0^2 t\) for large \(t\), so (1) holds with small enough \(c_0\) and the stated circumference.

## Not done / not checked

GAP: This draft and the cited probabilistic and chart estimates require independent review. The larger temperature range applies to the conditional compression. Turning (3) into a numerical rate for \(\Gamma\) requires a cap estimate at the same length and coupling. Even the stated conditional rate with such an input leaves a diverging total upper bound on physical meshes. It does not bound the larger compressed heat log return, construct a continuum theory, identify a physical seed or prove a mass gap.

## Resume here

Challenge the unrolling of (9) for the nonzero coarse discrepancy, the derivative reduction in (11), the independence of the transformed top from every free variable at fixed record, and the exceptional derivative charge in (16). The local witnesses only estimate probabilities under the original Wilson law. A further scale improvement would have to control the dyadic link discrepancy in a weaker norm or use sharper rectangle estimates.
