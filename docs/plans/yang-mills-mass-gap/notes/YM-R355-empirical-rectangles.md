# YM-R355 | Empirical Wilson rectangles at a square-root side length

## Result

Consider the ordinary periodic fundamental \(SU(2)\) Wilson law in four dimensions with probability Haar on each link, price \(1-\operatorname{Re} U_p\) per elementary face, and coupling \(t\). Use unit quaternions. A mark on a rectangle means the chord \(d=|U_{\partial\mathcal R}-1|\) of its straight coordinate boundary on the lift. Each side is at most its own period. Put
\[
        2\le b\le\sqrt t,\qquad \tau=\sqrt{\log t/t},\qquad
        \nu=
        \begin{cases}
             t^{-1/2}, & b\ge(\log t)^8,\\
             \tau,& b<(\log t)^8 .
        \end{cases}                                                   \tag{1}
\]
Fix \(P>0\). Constants may depend on \(P\), fixed aspect ratios and the fixed exponents in polynomial list sizes. All assertions hold for sufficiently large \(t\).

Use either of the following geometries.

* Take periods \(b\le N_i\le2b\), using a lifted fundamental box. List all straight rectangles, including those with both sides full periods.
* On a larger torus with all periods at least \(100 L b\), for fixed integer \(L\ge1\), use any deterministic polynomial-size list of rectangles of sides at most \(6 L b\) and of boxes in three or four coordinate axes of side lengths in \([b,5 L b]\). Here polynomial size means at most \(C t^a\) with fixed \(C,a\). Include any needed rectangles for the boxes below. A box of three axes lives at a fixed value of the fourth coordinate.

Subdivide each box as in YM-R339 and YM-R345. For interval lengths \(m_i\), the distinct positions relative to the lower corner at level \(k\) are \(\lfloor j m_i/2^k\rfloor\), \(0\le j\le2^k\). Write \(s_k=B/2^k\) where \(B=2b\) on the fundamental box, or a fixed upper bound comparable to \(b\) for the side lengths of the specified box. Refine for \(0\le k<K=\lceil\log_2 B\rceil\). For each parent cell \(Q\) at level \(k\), let \(e_Q\) be the maximum of the marks on rectangles in two axes with endpoints in the child grid of \(Q\), including parent endpoints, and remaining coordinates at any child grid positions of \(Q\). Include zero as a possible mark. Write \(|Q|\) for the product of its positive side lengths, \(W\) for that of the original box, and use the lift even at identified corners.

We propose that, simultaneously with probability at least \(1-t^{-P}\),
\[
 \begin{aligned}
     d&\le C_P s^{2/3}\tau &&\text{on the list, with \(s\) the larger side},\\
     \sum_{k<K}\left(\sum_{Q\ {\rm at}\ k}
                          \frac{|Q|}{W}\left(\frac{e_Q}{s_k}\right)^6
                     \right)^{1/6}
         &\le C_P\nu &&\text{on each box}.
 \end{aligned}                                                        \tag{2}
\]
The same sum with fifth powers and fifth roots has this bound. The second conclusion controls a spatial average at each scale. It does not force every link into a cube of radius \(C_P/\sqrt t\).

For geometry 1 alone, let \(H_i\) be the four based handles and set
\[
       \gamma=b^{-1}\max_{i<j}|H_iH_j-H_jH_i|,\qquad
       E_Q=e_Q/s_k+(s_k/b)\gamma,\qquad
       T_k=\left(\sum_{Q\ {\rm at}\ k}(|Q|/W) E_Q^5\right)^{1/5}.
\]
Then on the same event
\[
          \boxed{\displaystyle
              \gamma+\sum_{k<K} T_k\le C_P\nu .}                     \tag{3}
\]
In particular for any fixed sufficiently small chart threshold \(c_*>0\), the proposed deterministic test \(b(\gamma+\sum_k T_k)\le c_*\) of YM-R351 holds with this probability for \(b\ge b_*\) at \(t\ge A_P b^2\), by taking \(A_P\) large enough. This gives the probability input for that chart, subject to its deterministic continuation, angular and size hypotheses. All rectangle tests are unchanged by the sixteen choices of wrapping signs.

## Labels

**conjectured**. Paper argument for independent review. The inputs are the width-one and area bounds of YM-R330 and YM-R338, the Gaussian factorization and partial projection in those notes, and the averaged paths of YM-R347. The changes are a balanced product estimate and a simultaneous shift on disjoint intervals with the same transverse endpoints. The empirical estimate uses the original stationary law. We do not condition the probability on boundary fields or any recorded symbols. No measurements or formal replay.

## Evidence

### 1. A single projection cost for many increments

Choose either rectangle axis as time, of period \(n\), and the other as the direction of a transverse path. Use the temporal coordinates of YM-R338 Sections 1–3. The layers are \(Y_0,\ldots,Y_{n-1}\), with \(Y_n=Q_*\cdot Y_0\) for the integrated closing site field \(Q_*\). Their scalar density is proportional to
\[
           \prod_{j=0}^{n-1}K(Y_j,Y_{j+1}),\qquad
   K(X,Y)=\exp[-t(M(X)+M(Y))/2-t\|X-Y\|^2/2],
\]
where \(M\) is the transverse magnetic price. Over an interval of crossings \(I=[l,h)\subset[0,n)\), the rectangle chord is \(|H(Y_l)-H(Y_h)|\), with \(H\) the ordered transverse product. Left and right endpoint rotations preserve the chord, including when \(h=n\).

Use a scale \(1\le s\le C b\) with a fixed constant that may depend on \(L\) in geometry 2. Thus \(s\le C_L\sqrt t\) in all size estimates below, including (8). For a transverse run of length \(p\le C s\) with distinct endpoints, put \(D=\lceil s^{1/3}\rceil\). In the remaining two axes take offsets \(1\le u,v\le D\). Go \(u\) steps and \(v\) steps in these axes, take the \(p\)-step parallel run, then reverse the connectors in reverse order. Average the \(D^2\) products to obtain \(\overline H\). For a fixed signed real component let \(f\) be the extension to ambient link arrays by replacing each positive link by \(p_0(z)=2z/(1+|z|^2)\) and each negative one by its quaternion conjugate. All periods in the two offset directions exceed \(D\) for sufficiently large \(b\). A bounded range of \(b\) can be handled by YM-R338 (2) directly in (2), since then \(\nu=\tau\), the sizes are bounded, and the lists are polynomial. In the main rectangle estimate split a full transverse run into two positive pieces if needed. Each resulting comparison has distinct transverse endpoints. The two chords add as an upper bound by telescoping the transverse products at the two time layers.

As in YM-R347 (6), for the averaged path
\[
                \|\nabla f\|^2\le C s^{1/3},\qquad
                \|f''\|_{\rm HS}\le C s .                           \tag{4}
\]
Indeed each individual path uses distinct links, the parallel runs are disjoint over the offset pairs, and the connectors cost \(O(D)\) by convexity of squared norm. The parallel cost is \(O(p/D^2)\). The Hessian bound follows from the \(O(s^2)\) bounded blocks on one path and averaging. We will also use (4) for a single straight transverse run of length at most \(D\), without averaging. Every function here is invariant under transverse site rotations outside its two endpoints.

Define for a crossing
\[
       B_f(X,Y)=\mathbb E_G\left\langle
           \nabla f\big((X+Y)/2+G/(2\sqrt t)\big),X-Y
                              \right\rangle
\]
with a standard real ambient Gaussian \(G\). In one temporal chart of period \(n\), take disjoint intervals \(I_i\subset[0,n)\) of crossings with no chart cut in their interiors, each of length at most \(C s\), and fix one transverse function \(f\) for all of them. Write \(B_i=\sum_{j\in I_i}B_f(Y_j,Y_{j+1})\). For each subset \(J\) and signs \(\sigma_i\in\{-1,1\}\),
\[
  \mathbb E_t \exp\left(\lambda\sum_{i\in J}\sigma_i B_i\right)
      \le C(1+t)^3\exp\left(C\lambda^2 |J|s^{4/3}/t\right)
                   \qquad (|\lambda|s/t\le c).                     \tag{5}
\]
The prefactor occurs once.

To see this, at a crossing of an interval in \(J\) use the two midpoint transformations \(Z\mapsto Z\pm(\sigma_i\lambda/(2t))\nabla f(Z)\) on the ambient Gaussian factors \(K=F^*F\) of YM-R338. Use the square root Jacobian in each transformation. The bound in (4) ensures invertibility by contraction for small \(c\). As in YM-R338 (7), the scalar shifted kernel is at least \(K(X,Y)\) times
\[
            \exp\big(\sigma_i\lambda B_f(X,Y)
                         - C\lambda^2(s^{1/3}/t+s^2/t^2)\big).
\]
The Jacobian cost is absorbed since \(s^{5/3}\le C t\). Leave other crossings unchanged. All these shifted operators commute with the same projection averaging rotations outside the two transverse endpoints. On its range, each factors between two square roots of the restricted \(K\) with a contraction in between, by polar decomposition of the restricted \(F\) and unitarity of the ambient changes. Keep the full closing projection at the end of the product. Schatten Hölder on its \(2n\) square roots bounds the positive scalar integral by \({\rm Tr}(K^n P_*)\), where \(P_*\) averages all sites except those endpoints. In this **unshifted** trace, restoring the two missing rotations costs at most \(C(1+t)^3\) by YM-R330 (9)–(10). Multiplying the pointwise lower estimates and dividing by the ordinary partition integral proves (5). No independence among the intervals has been used.

### 2. The ordered midpoint error without a bound on total variation

We use YM-R330 or YM-R338 (2) on polynomially many width-one strips, including the subruns specified here. For any desired fixed failure exponent we may require, on one event and for all single crossings of every path used below,
\[
       |C_I|\le C_P\sqrt{|I|}\,\tau,\qquad
       C_I=\prod_{i\in I}X_i-\prod_{i\in I}Y_i ,                    \tag{6}
\]
where \(X_i,Y_i\) are the oriented quaternions of the path at the two layers and \(I\) is any consecutive subinterval of its steps. Indeed each subinterval splits into at most five straight pieces. Its product difference is at most the sum of the corresponding width-one chords, including negative directions and the closing crossing, as in YM-R338 (4). Use Cauchy on the at most five square roots. The lists remain polynomial because each original placement or mark uses at most \(D^2\) paths, \(O(s)\) crossings and \(O(s^2)\) subintervals per path and crossing. A bounded number of further families per path for the endpoint comparisons below has the same polynomial property. The number of sites elsewhere on the torus is immaterial.

For one path write \(A_i=(X_i+Y_i)/2,\ D_i=X_i-Y_i\). Let \(M_I\) be the average of the two products in (6), \(A_I\) the product of the \(A_i\), and
\[
         L_I=\sum_{i\in I} A_{I_{<i}}D_i A_{I_{>i}},\qquad
                  E_I'=M_I-A_I,\qquad F_I'=C_I-L_I .
\]
Empty products are one. On splitting \(I=J K'\) in order, exact multiplication gives
\[
 \begin{aligned}
     E_I'&=E_J'M_{K'}+A_J E_{K'}'+\tfrac14 C_J C_{K'},\\
     F_I'&=F_J'A_{K'}+A_J F_{K'}'+ C_J E_{K'}'+ E_J' C_{K'} .
 \end{aligned}
\]
Use a binary partition into halves differing in length by at most one. Both errors vanish at singletons. All \(M,A\) products have norm at most one. In the first recurrence the cross cost at a node of length \(j\) is at most \(C_P j\tau^2\), by (6). Each depth thus costs at most \(C_P |I|\tau^2\). The second recurrence now has cross cost at most \(C_P j^{3/2}\tau^3\log(2j)\) at that node. At each depth \(h\) having nonsingleton nodes the sum of \(j^{3/2}\) is at most \(C |I|^{3/2}2^{-h/2}\), by the maximum length bound and the sum of lengths. Hence
\[
      |E_I'|\le C_P |I|\tau^2\log(2|I|),\qquad
      |F_I'|\le C_P |I|^{3/2}\tau^3\log(2|I|).                     \tag{7}
\]
In particular \(|L_I|\le C_P\sqrt{|I|}\,\tau\), since \(|I|\le Cs\le C\sqrt t\). There is no assumption \(\sum_i|D_i|\le1\).

The Gaussian average of \(p_0(z+G_4/(2\sqrt t))\), with \(G_4\) a standard four-dimensional Gaussian, is \(\kappa_t(|z|)z\) by orthogonal equivariance. At \(z=A_i\) the radius is bounded below by \(1/2\), since \(|A_i|^2=1-|D_i|^2/4\) and \(|D_i|\le C_P\tau\). The bounded second derivative of \(p_0\) and centering of the perturbation give vector error \(O(1/t)\) relative to \(p_0(A_i)\). Dividing by \(|A_i|\ge1/2\) gives the same scalar error relative to \(2/(1+|A_i|^2)\), hence
\[
           \kappa_t(|A_i|)=1+O(|D_i|^2+t^{-1}).
\]
The derivative in direction \(D_i\) is exactly \(\kappa_t(|A_i|)D_i\), since \(D_i\) is orthogonal to \(A_i\). Independent perturbations on the distinct links of a single path therefore give its expected product derivative in the crossing direction as
\((\prod_{i\in I}\kappa_t(|A_i|)) L_I\), with \(I\) the whole path. Conjugation of a reversed edge acts orthogonally on the perturbation, and differentiation can be taken inside the finite product expectation by bounded derivatives. The product of scalars differs from one by at most \(C_P |I|\tau^2\). Using (7), then averaging the path estimates, proves
\[
 \begin{aligned}
 |B_f(X,Y)-f(X)+f(Y)| &\le C_P s^{3/2}\tau^3\log(2s),\\
 \left|B_i-f(Y_l)+f(Y_h)\right|
              &\le C_P s^{5/2}\tau^3\log(2s)
                  \le C_P s^{2/3}/\sqrt t
                       \qquad (I_i=[l,h)).                         \tag{8}
 \end{aligned}
\]
For the last inequality the ratio without constants is bounded by
\(C s^{11/6}(\log t)^{5/2}/t\le C t^{-1/12}(\log t)^{5/2}\).

### 3. Maximum and line order statistics

First use (5) with a single interval and \(\lambda=\sqrt{t\log t}/s^{2/3}\). This is admissible for all the scales since \(\lambda s/t=s^{1/3}\tau\) tends to zero uniformly. The positive and negative tails at \(C_P s^{2/3}\tau\) are bounded by any prescribed inverse power of \(t\) after increasing \(C_P\). Intersect over the four components and all placements, and with (8). This bounds the chord for the averaged paths. At each of the two endpoint layers the straight path differs from a displaced path by at most the sum of chords of two rectangles of sizes \(p\) by \(u\) and \(p\) by \(v\). Displace first by \(u\), then by \(v\) starting at the shifted site, keeping the existing connector in the second comparison. By YM-R338 (2) the cost is at most \(C_P \sqrt{pD}\,\tau\le C_P s^{2/3}\tau\) simultaneously on the enlarged list. For the first assertion in (2) choose \(s\) the larger original side, retaining it for both parts of any split. This proof also gives that bound with a fixed factor in the upper bound for the sides at scale \(s\).

Next fix a family of \(M\) disjoint intervals as in (5). All list sizes, including \(M\), are polynomial in \(t\). For one component order the \(M\) absolute values \(|B_i|\) decreasingly. If the \(j\)-th exceeds \(u_0\), some \(j\) intervals and choice of signs give a sum at least \(j u_0\). There are at most \((2eM/j)^j\) choices. Write \(a_j=\log(eM/j)+(\log t)/j\). Use (5) with \(\lambda=\sqrt{t a_j}/s^{2/3}\), admissible by \(a_j\le C\log t\). At \(u_0=C_P s^{2/3}\sqrt{a_j/t}\), the union probability is bounded by
\[
       C(1+t)^3(2eM/j)^j
                          \exp[-(C_P-C) j a_j] .
\]
Since \(ja_j\ge\log t\) and \(j\log(2eM/j)\le2ja_j\), take \(C_P-C-5\) larger than \(P\) plus the combined degree for the counts of families and ranks, with positive slack. With any desired polynomial failure bound, simultaneously for all ranks and the polynomial list of families, this yields
\[
       \sum_{i=1}^M |B_i|^6
             \le C_P\,s^4 t^{-3}\big(M+(\log t)^3\big).             \tag{9}
\]
Indeed \(\sum_{j\le M}\log^3(eM/j)\le CM\) by integral comparison, and \(\sum_{j\ge1}j^{-3}<\infty\). Summing over components and using (8) gives (9) also for the sixth powers of the norms of the differences of the averaged products, or of a single short path when using that choice in (4). The exponential estimates were taken in the original probability before intersecting with the strip event.

### 4. Pass to the cell averages

For \(b\ge(\log t)^8\) first consider \(s=s_k\le(\log t)^2\). Let \(\Lambda\) be the full product of child grid positions on this box, in its \(d_0=3\) or \(4\) active axes. Each coordinate has \(\asymp b/s\) positions with spacings \(\asymp s\), after removing repetitions, including in the cyclic sense for a fundamental box. Coincident lifted endpoints there have bounded multiplicity. The floor and ceiling lengths of a parent and each child in an axis give a bounded list of positive side lengths. Any pair of distinct child coordinates in one parent differs either by a child length or by the parent length. For a fixed level the marked rectangles therefore belong to a bounded list of shapes translated over \(\Lambda\), taking the lower of the two coordinates in each varying axis as base. For this enlargement use the original torus even if a rectangle exits the box. Each base on the lift belongs to at most \(2^{d_0}\) closed parents. The number of rectangles per parent is bounded.

Fix one shape and designate one of its axes as time. Hold the other coordinates fixed and group translations along this time line. The \(M_0\asymp b/s\) starts can be partitioned into a bounded number of colors so that the intervals in each are disjoint in their crossing sets. Indeed each interval of length at most \(C s\) intersects a bounded number of others by the spacing, so a deterministic greedy coloring of the grid before sampling suffices. On fine periodic levels \(N_i/2^k\ge1/2\) when \(s_k\ge1\), so any duplicated rounded positions have bounded multiplicity. On a cycle cut a color at the start of one of its intervals, so no such interval crosses the cut in its interior. For each color use a common temporal coordinate system with this cut. The transverse endpoints and the averaged function are fixed throughout that color. Apply (9) and sum over colors. Their additive terms need \(M_0\gtrsim(\log t)^3\), implied here by the stronger \(M_0\ge c(\log t)^6\). Thus the average along the line of the sixth powers of the averaged-product differences is at most \(C_P s^4/t^3\). Summing over the other coordinates gives this same average bound on the whole product grid.

To undo the averaging one must control the endpoint comparisons at this precision as well. For each fixed \(u,v\), each endpoint layer and each of its two comparison rectangles, the new placements are again translations over a fixed shift of \(\Lambda\). Use the **original transverse axis** of length \(p\) as time and the displacing direction of length \(u\) or \(v\) as the short transverse path. This is exactly the unsmeared case of (4) and (9). The new time axis is among the varying coordinates of \(\Lambda\), also in the three-dimensional setting. The extra offset direction need not vary in \(\Lambda\). Include in the polynomial list the width-one strips with time in the original transverse axis and short transverse direction either offset axis, over all subintervals needed inside \(u,v\le D\). Their bases include shifts of \(\Lambda\) by either endpoint of the original time segment and, for the second offset, by \(u\) units of the first. The line argument therefore yields the same sixth-power bound \(C_P s^4/t^3\) averaged over \(\Lambda\) for each endpoint comparison. Minkowski in the normalized sixth norm, including the average over \(D^2\) paths, proves
\[
           \left(|\Lambda|^{-1}\sum_{x\in\Lambda}d_x^6\right)^{1/6}
                            \le C_P s^{2/3}/\sqrt t                \tag{10}
\]
for the original straight shape. These uses involve at most polynomially many deterministic lines, shapes and offsets, so the common failure probability can be made at most \(t^{-P}\) including all previous events. The coloring and the cuts are fixed before applying the probability bounds. Changes of gauge for different lines do not change any final chord.

Now \(|Q|/W\asymp(s/b)^{d_0}\asymp|\Lambda|^{-1}\). Bound each maximum to the sixth power by the sum of the bounded list of sixth powers. The multiplicity and shape observations and (10) give
\[
       \left(\sum_Q (|Q|/W)(e_Q/s)^6\right)^{1/6}
                            \le C_P s^{-1/3}/\sqrt t .
\]
These contributions sum geometrically to \(C_P/\sqrt t\). For \(s>(\log t)^2\) use the maximum in (2), already proved. Its contributions sum to at most \(C_P\tau(\log t)^{-2/3}\le C_P/\sqrt t\). If \(b<(\log t)^8\), summing that maximum estimate over all levels gives \(C_P\tau\). This proves (2), including the fifth-power version by the probability weights on the cells.

A full pair of handles gives \(\gamma\le C_P b^{-1/3}\tau\le C_P\nu\). Since \(\sum_k s_k/b\) is bounded, (3) follows. For the large range of \(b\) take \(A_P\) sufficiently large, and for the smaller range use \(b\tau\le(\log t)^{17/2}/\sqrt t=o(1)\). This proves the stated deterministic threshold. Thus if the deterministic parts of YM-R351 hold, the complement of the union of the sixteen images there has probability at most \(t^{-P}\) for \(b\ge b_*\) and \(t\ge A_P b^2\) at sufficiently large \(t\). The handle angles at most \(0.53\pi\) suffice for the unshifted image by the same deterministic result. We have used neither a sign condition on an insertion nor a restriction of the Wilson law to a chart in proving the probability estimate.

### 5. Open interpolation consequence

For use on a slab, on a single open initial cell as above take two connections \(U,W'\) satisfying the two bounds (2) on their marks, with the same \(\nu,\tau\), and prescribed unit quaternion frames \(F_v\) at the initial corners. Put
\[
      d_0'=\max_{\text{initial edges }v,v'}
                 |F_v U_{v,v'}-W'_{v,v'} F_{v'}|/|v-v'| .
\]
Use the multilinear normalization of YM-R345 (7) in fixed coordinate order. If \(b d_0'\) is sufficiently small, all the normalizers have norm at least \(3/4\) and the final discrepancies \(\rho_e=|F_x U_e-W'_e F_y|\), \(e=(x,y)\), obey
\[
 \boxed{\displaystyle
      \max_e\rho_e\le C_P(d_0'+\tau),\qquad
      \left(b^{-d_0}\sum_{e}\rho_e^6\right)^{1/6}
                                      \le C_P(d_0'+\nu).}          \tag{11}
\]
Here \(d_0\) is the dimension of the cell and the sum includes its boundary edges. Neither the initial frames nor the comparison field need be independent of \(U\) for this deterministic implication.

To check (11) add the two maximum marks at a parent \(Q\), writing their sum as \(e'_Q\). Write \(d_{k,Q}\) for the maximum per-length discrepancy on its old edges, \(d_k\) for the level maximum, so \(d_k=d_0'\) initially. For a child edge in \(Q\) the paired-corner calculation of YM-R345 (7)–(9) gives the per-length bound
\[
     \beta_k(d_{k,Q}+C e'_Q/s_k),\qquad
     \beta_k=(1-C s_k^2(d_k+C_P\tau s_k^{-1/3})^2)^{-1} .           \tag{12}
\]
Indeed all the exchanges have endpoints in the designated grid of \(Q\). Along the changed coordinate the paired weights differ by the child length divided by the parent length, times the transverse weights of total mass one. This retains coefficient one on the old discrepancy. The normalizer loss is bounded using the squared spread of the unit corner values, with \(e'_Q\le C_P s_k^{2/3}\tau\). Inductively \(d_k\le 2(d_0'+C_P'\tau s_k^{-1/3})\) with the constant chosen for the geometric sum over previous increments. Under this bound the sum of denominator losses is at most \(C_P''(b^2(d_0')^2+b^{4/3}\tau^2)\). The latter term tends to zero uniformly. Choose the first sufficiently small, giving normalizers at least \(3/4\) and \(\prod_k\beta_k\le2\). Unrolling (12) proves the induction.

For a final edge fix any nested chain of containing cells \(Q_k\). All the child edges of a given cell, even those on its boundary, can be estimated in that cell. Active corner paths in a face stay in the face. Apply (12) successively to the maximum on each chosen descendant, obtaining
\[
                \rho_e\le 2d_0'+C\sum_{k<K}e'_{Q_k}/s_k .
\]
Each cell at scale \(s_k\) contains at most \(C s_k^{d_0}\) final edges. Minkowski and the second estimate of (2) give (11). A spatial field repeated across time with identity temporal links satisfies the mark estimates on a four-dimensional box if its spatial base satisfies them on the corresponding three-dimensional box with the same levels. Its mixed chords vanish, and summing the cell weights in time gives one in that coordinate. The top face of the interpolation also admits (11) in three dimensions on its own, using just the top fields and the initial top frames.

## Not done / not checked

GAP: The multiple-interval shift, the balanced recurrence and the passage to the translated grids require independent review. The chart implication depends on the separate deterministic arguments of YM-R351. A signed insertion of unbounded size would still require control on the discarded configurations. These are local estimates in bare parameters, with no physical mass gap or continuum construction inferred.

## Resume here

Audit (5) with the last crossing shifted and different signs on different intervals. For (10) check the common transverse endpoints within each color and the change of time axis for the endpoint comparisons. For (11) check that every edge in the nested chain can be estimated in its chosen parent.
