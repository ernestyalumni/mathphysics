# YM-R177 | Opposite wall histories and the Wilson transfer cost

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson measure in four dimensions. At \(t\sim a\log M\), \(a>0\), take an even time period \(m=LM\) and three spatial periods \(2m\), with \(L\) fixed. Near each of the two opposite times retain the spatial grid walls and the temporal links on those walls in a collar of half-width \(q=\lceil M^\delta\rceil\), with \(0<\delta<1\) fixed. The wall spacing can grow as \(c_\delta(\log M)^{1/6}\). The discarded spatial interiors at the two central times can be reconstructed from the respective wall histories by separate probability kernels, with the **total** relative entropy error smaller than every inverse power of \(M\).

A small square-root law cost or a small mutual information of the two wall histories suffices for the physical six-percent test. Conversely a physical hit gives either wall test after a fixed enlargement. Neither smallness assertion is established. The retained fraction in each spatial layer tends to zero. The number of retained links throughout a collar can exceed that in one full spatial slice.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. We use the joint Wilson estimates of YM-R174 and the slab inequality of YM-R166, the transfer conventions of YM-R172, the information and swap comparisons of YM-R13 and YM-R135, and the growth theorems of YM-R134L and YM-R165. No measurement or assumption of physical clustering.

## Evidence

### 1. Geometry and joint moments

Use product probability Haar on positive links, with independent variables for opposite positive links on a period of two. Write \(c_p=1-\operatorname{Re}U_p\) in unit quaternions. The density is proportional to \(\exp(-t\sum_p c_p)\), with every unoriented elementary face counted once. The chord length satisfies \(|u-v|^2=2(1-\operatorname{Re}(uv^{-1}))\). We use \(t\ge1\).

For any set \(D\) of distinct elementary faces, in any periodic box of periods at least two, and any \(0<\gamma<1\),
\[
       \mathbb E\exp\left(\gamma t\sum_{p\in D}c_p\right)
                   \le \exp(C_\gamma|D|).                              \tag{1}
\]
Here and below constants are independent of the periods and \(t\) unless specified. To prove (1), write \(W\) for the number of four-cells and \(Z(t)\) for the full integral. Give each four-cell \(v\) a coefficient \(s_v\ge0\) and charge \(s_v/4\) on each of its 24 two-faces. There are four incidences at every face. The proof of YM-R166 (4) gives the inhomogeneous integral bound
\[
                       Z(\mathbf s)\le\prod_v Z(s_v)^{1/W}.
\]
Indeed, in a direction of period \(b\) each one-layer operator has matching endpoint factors on its two spatial faces of dimension three. The crossing weights are Wilson kernels with individual nonnegative coefficients. The tensor-power expansion of \(e^{s x\cdot y}\) and the commuting average over site gauges give a positive semidefinite operator, as in YM-R172. Trace Hölder bounds the product trace by the geometric mean of the traces obtained by repeating one layer \(b\) times. These traces exist since the kernels are Hilbert–Schmidt and \(b\ge2\). Repeat in the other directions, preserving the repetitions already imposed. This gives the displayed inequality with no divisibility requirement.

As in YM-R174, mark all cells incident to faces of \(D\), using at most \(4|D|\) marked cells. Set \(s_v=(1-\gamma)t\) there and \(t\) elsewhere. The coefficient drops by \(\gamma t\) on each selected face. For the physical application all periods are eventually at least three and \((\log t)/m\) is bounded, so YM-R174 (3) gives a self-contained bound with constants depending on a fixed upper bound on this ratio. For the wider uniform statement in (1) we use a further input. The ordinary total-action bound \(Z((1-\gamma)t)/Z(t)\le e^{C'_\gamma W}\) of YM-R83d now proves (1). Repeated faces with multiplicity at most two allow \(\gamma t/2\) in the sum with repetitions. We use the joint estimate even when the selected faces touch.

Choose an integer spacing parameter \(\ell\ge2\) with each spatial period \(N_i\ge2\ell\). On each circle choose \(\lfloor N_i/\ell\rfloor\) intervals, distributing the remaining steps among them. Each length \(l_i\) lies between \(\ell\) and \(R=2\ell\). Take all the grid planes through the interval endpoints. A wall vertex lies on at least one such plane. The interior of a cell consists of vertices strictly inside all three intervals. A column is an interior followed through a time interval. Retain the spatial edges with both endpoints on the walls and the temporal links at wall vertices. Each other spatial edge touches a unique interior. A plaquette involving any unretained variable belongs to just one column, since it lies in a unit coordinate square and distinct interiors are separated by the grid planes.

In a collar \([-q,q]\) translated to a chosen time, let \(W_0\) be the retained links, using all \(2q+1\) spatial layers and \(2q\) temporal steps. Use \(2q<m\). Let \(E\) be the unretained spatial edges at the two ends and \(C\) the unretained spatial edges at the central time. The full central slice consists of \(C\) and its wall part. Conditional on \(E,W_0\), the interior paths are independent across columns and independent of everything outside the collar. The law of \(C_i\) in column \(i\) depends only on \(E_i,W_0\). This follows by multiplying the original positive plaquette weights and integrating the independent Haar variables. No independence of the \(E_i\) given \(W_0\) is needed.

For a cell of lengths \(l_1,l_2,l_3\), put
\[
 N=l_1l_2l_3,\qquad v=\prod_j(l_j-1),\qquad
 k=\sum_j l_j\prod_{b\ne j}(l_b-1).
\]
There are \(v\) interior vertices and \(k\) spatial edges touching them. After summing over cells, the contribution of this cell to the count of retained links is
\[
           (2q+1)(3N-k)+2q(N-v).                                  \tag{2}
\]
This uses the disjoint half-open cells to count all vertices. In the equal-length case \(3N-k=3\ell(2\ell-1)\). The total is of order \(qV/\ell\) for spatial volume \(V\). A site gauge tree in the retained graph also leaves this order of independent loop coordinates.

### 2. Center-slice reconstruction in a single column

Fix a column and the walls. We compare bridges with two possible pairs of endpoints. Gauge-fix the interior spatial vertices in every time layer using their incoming edges along the first axis from the plane \(x=0\) in local cell coordinates. Each row is a tree rooted on the wall. Apply the corresponding transformations to the temporal links. The wall fields do not change. The transformation separates independent Haar site gauges at all free layers by triangular changes of variables. Endpoint gauges are obtained from the specified endpoint fields. The interior site gauges at the center can be restored by independent Haar sampling. This also follows directly by invariance under arbitrary changes of frame at interior vertices at each free time.

In these coordinates the crossing kernel between adjacent spatial configurations is
\[
 K_j(x,y)=\int \exp[-t E_g(x,y)]\,dg,\qquad
 E_g(x,y)=\tfrac12\sum_{e\in B}|x_e-(g y)_e|^2,                      \tag{3}
\]
where \(B\) consists of the \(k\) spatial edges of the column, \((g y)_e=g_{\rm tail} y_e g_{\rm head}^{-1}\), and the temporal links on the wall are fixed. The integral is over \(v\) interior temporal links. All spatial weights are single-layer factors. Factors depending only on the specified walls can be omitted. This gives a chain of strictly positive kernels, with \(e^{-2tk}\le K_j\le1\).

We record a bridge comparison that applies also when a transition is a whole slab. Given the walls, draw independent endpoint pairs \(e,e'\) from the law of \(E_i\) and independent conditional bridges with those endpoints. At each internal layer keep the unordered pair of spatial fields. One binary choice assigns the two fields to the two paths. Use any measurable ordering, with a fair extra label at a tie. Conditional on the unordered fields and the endpoint assignments, the product of spatial weights is independent of the assignments. The two possible edge weights are
\[
 A_j=K_j(x,y)K_j(x',y'),\qquad B_j=K_j(x,y')K_j(x',y).
\]
The two-by-two matrix has diagonal \(A_j\) and off-diagonal \(B_j\). Normalizing by its row sum preserves the bridge law. Put \(\rho_j=(A_j-B_j)/(A_j+B_j)\). Products of the normalized matrices multiply their second eigenvalues. If \(a,b\) are the products of the signed \(\rho_j\) on the two halves, including any endpoint signs, the magnitude of the center assignment bias is
\[
                        \left|\frac{a+b}{1+ab}\right|\le |a|+|b|.
\]
For opposite signs the left side is at most \(\max(|a|,|b|)\). For equal signs the denominator is at least one. Integrating this bound against the unordered-pair law bounds the total variation between the two center laws by the expectation of the sum of the two products of \(|\rho_j|\). Indeed, for any test in \([0,1]\) its difference on the two fields is multiplied by the assignment bias. This proof also works with intermediate layers already integrated out, keeping the same midpoint.

Write \(P_e\) for the original-coordinate center law at fixed walls, obtained from the tree law by the common kernel of independent Haar changes of frame. This kernel cannot increase total variation, and a two-sided bound on the ratio of the two tree laws persists under this push-forward. Against the same reference measure the ratio \(dP_e/dP_{e'}\) lies between \(e^{-8tk}\) and \(e^{8tk}\). In the path density only the two endpoint kernels can change, after omitting factors depending just on the endpoints. Normalization at most doubles the logarithmic bound, and marginalization preserves it. For this estimate use the original one-step kernels even if slabs were used to estimate the variation. With total variation normalized as half the \(L^1\) distance, Jensen's inequality in the second argument and the sum of the two directed divergences give
\[
        I(E_i;C_i\mid W_0)
             \le\mathbb E D(P_e\Vert P_{e'})
             \le 16tk\,\mathbb E\operatorname{TV}(P_e,P_{e'}).        \tag{4}
\]
Here the expectation includes the walls. Finally,
\[
              I(E;C\mid W_0)\le\sum_i I(E_i;C_i\mid W_0).             \tag{5}
\]
For example, compare the true conditional product law given \(E,W_0\) against the product of the conditional marginals given \(W_0\). Its expected divergence is the right side and exceeds the left side by the conditional divergence from independence among the \(C_i\).

### 3. Why a column forgets its ends

For each time layer of a cell there is a reference field \(z\) on \(B\), determined by the spatial wall links of that layer, with
\[
                  \sum_{e\in B}|x_e-z_e|^2
                     \le 4R^3 \sum_{p\text{ in the layer}}c_p .     \tag{6}
\]
Use identity on the fixed tree edges. For a link in either transverse direction use the path to \(x=0\), across on that plane and back. The parallel links on the path are fixed tree edges or known wall links. The comparison uses a strip of at most \(R\) elementary faces. For the last first-direction link of a row, the one entering \(x=l_1\), use the tree back to \(x=0\), the exterior route along \(y=0\), and the two exterior planes \(x=0,l_1\) to close the rectangle. This uses at most \(R^2\) faces. In each family a face occurs at most \(R\) times, by varying the strip endpoint or the second coordinate of the row. The distance along a filled loop is bounded by the sum of the face distances by cancellation of interior edges, invariance under conjugation and the triangle inequality. Squaring, applying Cauchy–Schwarz and summing gives (6).

Call a paired transition good when the total price of all faces of its unit-time cylinder, including both spatial layers, is at most \(bR^3/t\) in **each** of the two sampled paths, for a fixed large \(b\). The temporal links are those of the actual paths, which may be sampled conditionally after the spatial paths. For the deterministic inequality at a fixed unordered pair of spatial transitions it suffices that **some** pairing of the fields and some temporal links give such a witness. Good transitions satisfy
\[
                |\rho_j|\le 1-\exp(-C_b R^6).                     \tag{7}
\]
Indeed, the two upper fields have the same reference in (6), so their squared distance is at most \(16 bR^6/t\). At the first path's temporal links, replacing just its upper field by the second gives
\(t E_g(x,y')\le 2t E_g(x,y)+16bR^6\le18bR^6\).
Perturb each free temporal link in an angular ball of radius \(t^{-1/2}\) around this choice. Each transformed link changes by at most \(2t^{-1/2}\), so the resulting price times \(t\) is at most \(36bR^6+4k\). Each ball has Haar probability at least \(c t^{-3/2}\) by the class density \((2/\pi)\sin^2\theta\). This lower bounds the crossed kernel by
\(t^{-3v/2}\exp(-C_b'R^6)\).
Interchanging paths or keeping the original upper fields gives the same lower bound for all four entries.

For the common upper bound keep only the tree crossing terms of (3). Integration from the leaves gives \(K_j\le j(t)^v\), where \(j(t)=\int e^{-t(1-\operatorname{Re}z)}\,dz\le C t^{-3/2}\) by \(1-\cos\theta\ge 2\theta^2/\pi^2\). Thus the factors \(t^{-3v/2}\) cancel in comparing the two products. The lesser product divided by the greater is at least \(\exp(-C_b R^6)\), proving (7).

On a given half of \(q\) steps, having fewer than \(q/2\) good steps requires one of the two individual paths to have more than \(q/4\) high-price steps. The distinct faces of those cylinders have total price times \(t\) greater than \(b qR^3/8\), since each face occurs at most twice. Apply (1) to **all** faces of the half-column, a deterministic set of size at most \(C qR^3\). Each individual path after averaging endpoints and walls has the actual Wilson marginal on those faces. Choosing \(b\) large and using the union bound gives an exception probability at most \(2e^{-c qR^3}\). No independence between times or between the replicas after averaging the walls is used.

The orientation estimate in section 2 now gives
\[
 \mathbb E\operatorname{TV}(P_e,P_{e'})
       \le 2\exp[-q e^{-C_b R^6}/2]+4e^{-c qR^3}.                    \tag{8}
\]
The good-event criterion need not be invariant under arbitrary path reassignments. The quantity \(|\rho_j|\) is invariant, and (7) bounds its value whenever the realized pair provides a good witness. Thus we average the product bound over the original sampled paths, without conditioning the assignment chain on goodness.

Fix first the moment parameter, for example \(\gamma=1/2\) for the distinct faces, and its moment constant in the applicable range. Choose \(b\) large enough for the previous exponential Markov bound and fix the resulting \(C_b\). Set \(\ell=\lfloor c_\delta(\log M)^{1/6}\rfloor\), with \(c_\delta>0\) small enough that \(C_b(2c_\delta)^6<\delta/2\). For \(q=\lceil M^\delta\rceil\), (4), (5), (8) and \(\sum k\le3V\) give an error bounded by \(C t V\exp(-c M^{\delta/2})\) in \(I(E;C\mid W_0)\). This holds for arbitrary spatial periods admitting the tiling and any time period with room for the collar. In particular it is smaller than every inverse power for polynomial spatial volume and logarithmic coupling. The exact Markov separation also gives the plateau
\[
 I(U;W_0)\le I(U;W_0,C)
      \le I(U;W_0)+I(E;C\mid W_0)                                 \tag{9}
\]
for any observation \(U\) outside the open collar. This controls the extra information supplied by the full central slice once its walls are observed.

### 4. Returning to the physical cost

Now take time \(m=LM\) even, spatial periods \(2m\), and \(4q<m\). Write \(X,Y\) for the two entire slices at \(0,m/2\) and \(W_X,W_Y\) for the two wall histories. Denote their joint law by \(P\), and put
\[
  Q=P_{W_X,W_Y}\,P_{X\mid W_X}\,P_{Y\mid W_Y},\qquad
  \epsilon=I(E_X;C_X\mid W_X)+I(E_Y;C_Y\mid W_Y).
\]
Use disintegrations with the shared central wall variables included just once. Keeping the two outer endpoint pairs, compare the true conditionally independent reconstructions given those endpoints and walls with the two separate reconstructions in \(Q\). The divergence is exactly \(\epsilon\) before marginalizing those endpoints. In fact the expectation of the log ratio splits into the conditional divergence for the first center compared with its wall-only mixture, plus the corresponding term for the second center. The expectation in each term uses the true separate marginal of that collar. Thus \(D(P\Vert Q)\le\epsilon\). The marginal at each individual side is unchanged. Using the product of the two side marginals as reference gives
\[
      I(X;Y)\le I((W_X,X);(W_Y,Y))
              \le I(W_X;W_Y)+\epsilon.                            \tag{10}
\]

For a two-side law \(p\) define \(\mathcal A(p)\) as the affinity between two independent copies and their exchange of second sides. With density \(p\) on product coordinates this is
\(\operatorname{Tr}[(\sqrt p\,\sqrt p^{\,*})^2]\), using the pointwise square root as a kernel. Put \(k(p)=-\log\mathcal A(p)\). This is the cost of YM-R135. Applying separate probability kernels on the two sides increases the affinity, because the operation on the two copies commutes with exchange and Cauchy–Schwarz applies on each fiber. Also \(k(p)\le2I(p)\). Indeed the overlap of \(\sqrt p\) with the product of the square roots of the marginals is at least \(\exp(-I(p)/2)\) by Jensen and at most the largest singular value, whose fourth power is bounded by the sum of fourth powers.

Use the physical transfer \(T\) of YM-R172, \(Z_j=\operatorname{Tr}T^j\) at the same spatial sizes and coupling, \(\lambda_0=\|T\|\), \(S_j=Z_j/\lambda_0^j\). The density of the opposite slices is \(T^{m/2}(x,y)^2/Z_m\) so
\[
       k(P_{X,Y})=K_m=2\log Z_m-\log Z_{2m}.
\]
For any two probability laws \(p,p'\) the squared \(L^2\) distance between their square roots is at most \(D(p\Vert p')\), by Jensen. Apply this on two independent copies to \(P_{X,Y},Q_{X,Y}\). Exchange preserves the norm, so their affinities differ by at most \(2\sqrt{2\epsilon}\). Since \(Q_{X,Y}\) is a separate local reconstruction of the walls, we obtain two sufficient comparisons
\[
 \begin{aligned}
     e^{-K_m}&\ge e^{-k(P_{W_X,W_Y})}-2\sqrt{2\epsilon},\\
     K_m&\le 2I(W_X;W_Y)+2\epsilon.                               \tag{11}
 \end{aligned}
\]
Wall histories include fields away from the central time. In particular they are not given by separate deterministic maps of just \(X,Y\).

### 5. Reverse test and quantifiers

Set \(h=2q\), \(d=m/2-2q>0\). The four **full** end slices \(a,b,c,f\), in time order, have joint density
\[
      T^h(a,b) T^d(b,c) T^h(c,f) T^d(f,a)/Z_m .
\]
Given these end slices the two collars are independent bridges. For \(u(x)=\sqrt{T^d(x,x)}\), positive semidefiniteness gives \(T^d(x,y)\le u(x)u(y)\). Bounding both connecting factors gives a product majorant across the two endpoint pairs. Its integral is
\[
        \langle u,T^h u\rangle^2/Z_m
          \le (\lambda_0^h Z_d)^2/Z_m=S_d^2/S_m .
\]
Relative entropy to the normalized product majorant bounds mutual information from above. Thus with the notation \(K(d;m,t)\) of YM-R165,
\[
 \begin{aligned}
 k(P_{W_X,W_Y})&\le 2I(W_X;W_Y)
      \le 4\log S_d-2\log S_m \le 4K(d;m,t)\\
      &\le 4(2m/u_0-1)^3 K_{u_0}(t)
                    \qquad(1\le u_0\le d).                       \tag{12}
 \end{aligned}
\]
Here \(1\le S_{2d}\le S_d\) by the normalized nonnegative spectrum. The last line is the spatial comparison at the original coupling.

For \(M\to\infty\), \(t/\log M\to a>0\), fix the collar prescription above. For a test, require some fixed positive integer \(L\) for which the test holds frequently at \(m=LM\). We may require \(L\) even for the wall tests. The following frequency conditions are equivalent, with \(L\) allowed to differ between conditions.

* \(50 Z_m^2\le53 Z_{2m}\) on the physical strip.
* \(k(P_{W_X,W_Y})\le1/40\).
* \(I(W_X;W_Y)\le1/80\).

By (11) either wall condition gives \(K_m\le1/20\) eventually on its hits, sufficient for the six-percent condition. Conversely, at a six-percent hit \(m_0\ge512\) one has \(K_{m_0}\le\log(53/50)\) and \((1699/100)K_{m_0}\le99/100\) as in YM-R168. Take \(m=6j m_0\), \(u_0=m/3\), with \(j\) a sufficiently large fixed integer. Eventually \(u_0\le d\). YM-R134L gives \((1699/100)K_{u_0}\le(99/100)^{2j}\). The multiplier in (12) is fixed, so both wall tests follow. The choice of enlargement precedes the frequency assertion. With the same geometric separation, physical outside law and local reconstructions, the proof of sections 4 and 5 works for any other collar prescription with \(q=o(m)\) and \(\epsilon=o(1)\).

## Not done / not checked

GAP: no small physical wall cost or wall information has been obtained. The conditional estimate in (9) permits persistent information already present on the walls. Their number of layers grows, and (2) counts actual retained link variables. A reduced spatial fraction does not by itself reduce the total number below a time slice. These paper arguments prove no continuum statement or mass gap.

## Resume here

Seek a comparison for longer transitions with fixed walls before applying the two-path assignment argument. The main expense in (7) comes from crossing two independent fields in one temporal step.
