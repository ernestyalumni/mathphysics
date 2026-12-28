# YM-SEED20b. Moving the Wilson prediction through two ordered link lists

## Result

The squared cost surviving the jump of SEED20 is at most its incoming squared cost times the squared operator norm of a nonnegative matrix of **one-entry directional predictions**. Each entry uses the original Wilson law with just the two earlier prefixes and the shared history, followed by integration over all other free links. The matrix can be bounded by exchanging a single output entry between two replicas. The estimate permits arbitrary common interactions and has no separate count of the number of entries. It also permits a final projected label as a single entry.

For raw skins separated by at least two layers from each other and the earlier pin, tree entries can be made exactly zero. A quantitative check uses a positive walk matrix for \(\beta<2/9\). At growing coupling the remaining sufficient estimate (16) uses squared contrasts with an exact force-direction weight. The pointwise scale \(d^{-3}\) for the corresponding root mean square contrasts at distance proportional to d is sufficient with the indicated spatial tail, amplitude and incoming cost. We do not prove this scale for the running family.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19 and SEED20. A same-family collaborator contributed the two-list comparison, replica test and walk bound. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED20-jump SEED19-field SEED19b-interior R136-ball-transport
do
    git show 6b556145c:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A matrix of tests with the actual histories

Use SEED20 §1 throughout. Fix the earlier full skin R at h, a full intermediate J at \(h+w\), the full farther skin \(S_*\) at l, and \(d=l-h-w\ge1\). Use the same \(\mathcal E=(\mathcal D,R)\) with
\(\mathcal D=(t,B_Y,C,\sqrt t\,U+G)\), the same bracket \([z]=\tfrac12\int_0^T E[\sigma^2 z]\,dt\), and the **same** earlier field \(v_0\) of SEED19 (2). Write
\[
 \begin{split}
 H &= E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\\
 V &= [|H|^2]=B_{h,h+w},\qquad
 Y_0=[|E[H\mid\mathcal E,S]|^2]=B_{h,l}.
 \end{split}                                                        \tag{1}
\]
Thus \(E[H\mid\mathcal E]=0\). Here \(S=S_*\) for the doublings in SEED19. At \(l=D\) use \(S=(B_X,A)\), with the actual label \(A(X)\). One may alternatively sweep all of \(S_*=X\) and project the resulting conditional mean down to S by SEED20 (2). Its squared norm then decreases by \([|M_*-M|^2]\). \(Y_0\) is a number distinct from the outer skin Y.

Fix deterministic ordered lists \(J=(u_1,\ldots,u_m),\ S=(z_1,\ldots,z_n)\) of the readings. Use raw individual links except that in the directly projected case the final z may be the label. For each pair \((j,e)\) write
\[
       \mathcal C=(\mathcal E,u_{<j},z_{<e}),\qquad
       H_0=E[H\mid\mathcal C],\quad H_u=E[H\mid\mathcal C,u_j],
\]
and define \(H_z,H_{uz}\) by adjoining \(z_e\), or both entries, to \(\mathcal C\). Every entry of the matrix uses this particular pair of prefixes. No later sibling is held fixed. To simplify notation set \(u=u_j,\ z=z_e\) within this entry. Define
\[
 \begin{array}{ll}
 a_{je}=[|H_u-H_0|^2], & b_{je}=[|H_{uz}-H_u|^2],\\
 c_{je}=[|H_z-H_0|^2], & d_{je}=[|H_{uz}-H_z|^2].
 \end{array}                                                        \tag{2}
\]
Choose nonnegative \(r_{je}\) such that, for \(A_u=H_u-H_0\),
\[
       [|E[A_u\mid\mathcal C,z]|^2]\le r_{je}^2\, a_{je}.           \tag{3}
\]
One can use equality, with zero if \(a_{je}=0\). These are **integrated** ratios using the true history and the local prediction increment, even when a large response occurs at some prefix values. All conditional expectations here are the ordinary ones because the weight \(\sigma^2\) is already known given \(\mathcal E\). Orthogonality and the identity
\(H_z-H_0=E[A_u+H_{uz}-H_u\mid\mathcal C,z]\)
give
\[
          a+b=c+d_{je},\qquad
          \sqrt c\le r_{je}\sqrt a+\sqrt b .                       \tag{4}
\]
Subscripts on a,b,c are suppressed within this pair. The increment assigned to z can decrease as well as increase.

### 2. Transferring the cost without counting it twice

Write \(\mathsf R=(r_{je})\). Then
\[
       Y_0\le\min(1,\|\mathsf R\|_{2\to2}^2)\,V .                   \tag{5}
\]
Here is a stronger directional calculation proving (5). Initially reveal all u, then all z. Move \(z_1\) left across \(u_m,\ldots,u_1\), then move \(z_2\) in the same manner to just after \(z_1\), and so on. At each swap the two increments in the martingale of H are computed by (2), first in order u,z then in order z,u. Later increments are unchanged since their conditioning sigma-fields did not change. The initial z increments vanish because H is known given \(\mathcal E,J\). In symbols,
\[
 b_{me}=0,\quad b_{j-1,e}=c_{je}\ (j>1),\quad
 a_{j,e+1}=d_{je}\ (e<n),\quad
     \sum_j a_{j1}=V,\qquad\sum_e c_{1e}=Y_0 .                      \tag{6}
\]

Define the nonnegative numbers
\[
 \begin{split}
 G&=\sum_{j,e}(c_{je}-b_{je})_+,\qquad
 U_*=\sum_j\max_e a_{je},\\
 K_*&=\sum_e\left(\sum_j r_{je}\sqrt{a_{je}}\right)^2 .
 \end{split}
\]
Along a column e put \(t_j=r_{je}\sqrt{a_{je}}\). Starting at zero, each new square root is at most the previous one plus \(t_j\) by (4). Each **positive** increase of its square is therefore at most \(2t_j\sum_{i>j}t_i+t_j^2\). Summing gives
\[
 Y_0\le G\le K_*,\qquad
 \sum_{j,e}(b_{je}-c_{je})_+=G-Y_0 .
\]
Any increase of the horizontal cost on row j is a decrease of the vertical cost at that crossing. Thus
\[
    V\le U_*\le V+G-Y_0,\qquad
    K_*\le\|\mathsf R\|_{2\to2}^2 U_* .                             \tag{7}
\]
In the last step use the vector with entries \(\sqrt{\max_e a_{je}}\) and nonnegativity of the matrix. In particular
\[
       Y_0\le\min\{V,\ V+K_*-U_*\}
             \le V\min\{1,K_*/U_*\} .                               \tag{8}
\]
When \(U_*=0\) all costs vanish. For \(K_*<U_*\) the second inequality follows from \(V\le U_*\). This proves (5) while charging all possible returns of cost to a previously moved list. Independent fair binary pairs with one correlated partner per coordinate test the constant. Take \(E[z_j\mid u_j]=r u_j,\ |r|\le1\), pairs independent, and H a sum of the \(u_j\). With identical indexing, off-diagonal predictions vanish and each diagonal ratio is \(r^2\) in (3). The predicted fraction is exactly \(r^2\), for any list length.

### 3. A test using two copies of just the changing pair

At the true prefix \(\mathcal C\) take two independent draws \((u,z),(u',z')\) from its conditional pair distribution with density p. For raw entries the reference is product normalized Haar. For a label use its actual reference given the fixed raw prefix, obtained by integrating the untouched reference links and pushing forward the label. This reference is independent of u because J and the terminal skin are disjoint. Positivity of the Wilson weight gives a positive density on this support.

Put
\[
 \begin{split}
 L&=p(u,z)p(u',z'),\quad L^\times=p(u,z')p(u',z),\qquad
 \theta=\frac{L-L^\times}{L+L^\times},\\
 A(u)&=H_u-H_0,\qquad T(z)=E[A(u)\mid\mathcal C,z].
 \end{split}                                                        \tag{9}
\]
All other free links are integrated, with the same R and common prefixes in the four terms. The outside pins, Y noise and rounded readings continue to determine H. For raw pairs the conditional law of the interior at fixed R does not depend on the Y-side data. The matrix score, which uses \(v_0\), still can.

Writing \(\delta A=A(u)-A(u')\) and \(\delta T=T(z)-T(z')\), there is an exact signed identity
\[
             [|T|^2]=\tfrac12[\theta\,\delta A\cdot\delta T].
\]
Indeed without \(\theta\) the right side equals the left by centering and independence of replicas at fixed prefix. The dot product reverses sign on exchanging just z and z'. Its product with \(\theta\) is invariant. Symmetrizing the pair density in the two integrals gives equality. By Cauchy, using \([|\delta T|^2]=2[|T|^2]\), a valid choice for (3) is
\[
          r_{je}^2=\frac{[\theta^2|\delta A|^2]}{2a_{je}} .          \tag{10}
\]
Use zero at a zero denominator. This is at most one since \([|\delta A|^2]=2a_{je}\). Equivalently, if \(\widehat K\) uses \(r_{je}\sqrt{a_{je}}=\sqrt{[\theta^2|\delta A|^2]/2}\) in \(K_*\), then \(Y_0\le\widehat K\). This test involves a pair of entries and integrated common-prefix responses. It requires no swap of every coordinate on either surface. The remaining integrations can still be large.

### 4. Exact gauge zeros and a spatial threshold

Use two full raw lists with \(w,d\ge2\). Their vertex sets are disjoint from one another and from R, since anchors move by at most one to an endpoint. If one endpoint of the changing link is untouched by the preceding pins and by the other changing link, a gauge rotation there fixes the prefix and the other link. It acts by a transitive left or right multiplication on that changing link. Thus the conditional pair law factors with one Haar entry and (9) has \(\theta=0\). This argument is for the law of the two entries with every unobserved coordinate integrated. It does not assert that an individual completion has a vanishing staple. Nor does it force a zero when both endpoint frames are fixed by the prefix.

In particular order a spanning tree of each skin first, outward from a root, in each list separately. The surface graph is connected since its ordinary box boundary is connected and every additional vertex joins it. For a cube of side L, its anchor count is \(L^4-(L-2)^4\). The additional vertices consist of \(4L^3\) external positive tips and \((L-2)^4-(L-3)^4\) interior vertices with at least one coordinate one in coordinates \(0,\ldots,L-1\). Counting each such vertex once gives
\[
 \#\text{vertices}=L^4-(L-3)^4+4L^3,\qquad
 \#\text{edges}=4(L^4-(L-2)^4).
\]
The cube and adjacent layer fit without wrapping into each other. The first \(\#\text{vertices}-1\) entries have a fresh vertex when exposed. All corresponding rows or columns vanish. This pruning is exact but still leaves order \(L^3\) entries.

Here is a quantitative sufficient input at physical width. Let \(D_{je}\) be the max-distance of the two anchors in the torus, so \(D_{je}\ge d\) for raw J and S. Suppose for some \(b_0\ge0,\ \delta>0\) the dimensionless directional ratios in (3) obey
\[
 r_{je}\le b_0 d^{-3}(1+D_{je}/d)^{-3-\delta}.                     \tag{11}
\]
They can in particular be the force-weighted contrasts (10). For the \(k\)-th shell \(2^k d\le D_{je}<2^{k+1}d\), at most
\(32(2\cdot2^{k+1}d+1)^3\le4000\,2^{3k}d^3\)
links of the other skin are possible in either direction. Count eight facets, four directions and three transverse coordinates. The row and column sums each bound the corresponding Schur cost, giving
\[
     \|\mathsf R\|_{2\to2}\le
            \frac{4000 b_0}{1-2^{-\delta}} .                        \tag{12}
\]
This convenient constant is loose. When \(d\) itself is proportional to s there is a simpler alternative with the exact original link counts \(m,n\). A uniform bound \(r_{je}\le b_0 d^{-3}\) on the remaining entries gives
\(\|\mathsf R\|\le b_0\sqrt{m'n'}/d^3\)
where \(m',n'\) count the nonzero rows and columns. Neither estimate introduces a power of inverse spacing at fixed positive fraction \(d/s\). The amplitude and the incoming cost are still essential. The absolute values in this test may lose signed cancellations.

### 5. Check of the prefix and replica estimates on the Wilson law

For \(0<\beta<2/9\) use raw lists, any orders, \(w,d\ge1\), and \(\alpha=9\beta/2\). Let \(M\) be the nonnegative comparison matrix on **all** links strictly inward of R before either prefix is frozen. Its off-diagonal entries are \(\beta/4\) times the count of shared faces, and its diagonal vanishes. Let \(G_0=(I-M)^{-1}\), and let \(c_\beta\) be SEED19 (14). There are two bounds
\[
 \begin{array}{ll}
 r_{je}\le (G_0)_{u_j z_e}
       &\text{for the equality choice in (3)},\\
 r_{je}\le 8(G_0)_{u_j z_e}
       &\text{for the exchange choice (10)} .
 \end{array}                                                        \tag{13}
\]
In the first, at any prefix delete the frozen coordinates and call the new resolvent G. By the two first-hit matrices in SEED19 §4 with singleton indices, the centered prediction norm at that prefix is at most \(G_{uz}/\sqrt{G_{uu}G_{zz}}\). The denominator is at least one. Nonnegative walk summation gives \(G_{uz}\le(G_0)_{uz}\) after removing any vertices. This bound is independent of the prefix values, so it applies to the vector \(A(u)\) and the integrated norms in (3).

For the second bound, extend the four unnormalized integrals defining (9) along the straight chord from u to \(u'\). Use quaternion conjugation on reversed links. The extended pin has norm at most one. All one-link comparisons on the remaining free variables still have coefficients at most M by R136 (2), because every other factor in a staple has norm at most one. At the common interpolated u compare the two pins \(z,z'\). For any free link f a coupling minimizing total chord mismatch bounds the expected f mismatch by \((G_0)_{fz}|z-z'|\). Indeed recouple one coordinate given the others and iterate the resulting row inequalities to the first hit on z, as in SEED19 §4. All these paths occur in the larger walk sum. The same bound holds trivially for \(f=z\), and a common pin has zero discrepancy.

The derivative in the u chord direction of either log integral is its expected staple paired with \(u'-u\), times \(\beta\). Subtract these derivatives, telescope the three factors in each staple, and integrate the unit parameter interval. This gives
\[
 \left|\log\frac L{L^\times}\right|
       \le 4|u'-u|\,|z'-z|\sum_f M_{uf}(G_0)_{fz}
       \le16(G_0)_{uz}.                                             \tag{14}
\]
Here the sum equals \((G_0)_{uz}\) for distinct entries. The common normalization cancels. Since \(\theta=\tanh(\tfrac12\log(L/L^\times))\), (14) proves the second line of (13).

Entrywise domination by a nonnegative matrix implies operator norm domination by testing with coordinatewise absolute values. For the block of the full resolvent between J and the full farther skin, the Chebyshev walk estimate from SEED19 §4 gives
\[
     \|(G_0)_{JS_*}\|\le c_\beta(d)\|G_0\|
                     \le c_\beta(d)/(1-\alpha).
\]
The walk polynomial of degree \(d-1\) has zero block there because no step changes an anchor coordinate by more than one. Thus (5), even with the replica test, gives
\[
           Y_0\le \min\left(1,
                  \frac{64 c_\beta(d)^2}{(1-\alpha)^2}\right)V .      \tag{15}
\]
For the equality test replace 64 by one. At a compressed terminal this follows by the sweep on the full skin and projection. In particular if SEED19 (10) has \(a_h>0\), then \(V\le P_h J_\beta c_\beta(w-1)^2 W_h\) in that notation. These estimates check the finite test at increasing distances with no count of the area in (15). The direct bound of SEED19 is already available in this coupling range.

### 6. The common physical test

For each doubling in SEED19 (19) take a deterministic strict intermediate skin and use its own force H from (1). One possible choice of w is \(\lfloor h/2\rfloor\). Define
\[
       Z_q=\min\{V,\ V+\widehat K-U_*,
                    \|\mathsf R\|_{2\to2}^2 V,\ U_{\rm scal}\}_q
\]
using (7)–(10), any valid matrix from (3) and SEED20 (4). One may omit any of the upper estimates. The true \(B_{h_q,h_{q+1}}\le Z_q\). It suffices, in addition to the starting and observation conditions there, that
\[
          \sum_{q<K}(h_{q+1}/s)^3 (Z_q-W_{h_q}/7)_+=o(1).            \tag{16}
\]
For instance if \(V\le C_q W_{h_q}\), then the simple matrix test at that width is \(C_q\|\mathsf R\|^2\le1/7\). One cannot drop \(C_q\) or take it equal to one without proof. The force at J uses the earlier Poisson solution. It need not have the norm of the normalized prediction at J.

## Not done / not checked

**GAP:** Neither the required size of V nor the actual directional matrix estimate at the running coupling follows from the algebra. Equation (10) requires the true two-entry law with its prefixes. Integrating the rest is an interacting problem. A product of unconditioned fits for the two entries would change L in (9). For a fixed physical length and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), keep the same issued indices through all entries and take the cutoff and outer returns in the specified order. This leaves the other terms of SEED16 (15) separate. There is no continuum inference.

## Resume here

Look for a direct bound on (10) or the signed prediction in (3) when the other entries integrated out include a thick annulus. Tree zeros eliminate coordinate rotations without a gauge choice on the unconstrained interior. The remaining responses are conditional loop tests, with the actual force difference providing the weight.
