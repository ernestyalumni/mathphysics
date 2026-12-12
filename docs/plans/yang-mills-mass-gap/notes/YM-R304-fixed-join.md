# YM-R304 | A signed comparison at fixed positive smoothing

## Result

Use the ordinary fundamental \(SU(2)\) Wilson transfer \(T_t\) at coupling \(t\) on the spatial torus of sides \(n=4r\). Put \(V=n^3\), \(m=2r\), \(\ell=\lfloor t^{1/6}\rfloor\), and assume
\[
           t\ \text{sufficiently large},\qquad r\ge\ell\log(2+t).
\]
Use the free spatial link heat with unit round metrics and site projection. On invariant functions its nonnegative generator is \(H=-\sum_e\Delta_e\). Write
\[
    h=e^{-12s},\qquad R=T_t^r,\qquad A_s=e^{-sH/2}R e^{-sH/2},
       \qquad Z_j(s)={\rm Tr}\,A_s^j .
\]
There are absolute \(C<\infty,\ h_0>0\) such that throughout \(0<h\le h_0\)
\[
 \boxed{\displaystyle
      0\le K(s)=\log\frac{Z_2(s)^2}{Z_4(s)}
                 \le C\,\frac{Vh}{t^2\ell}.}                       \tag{1}
\]
In the same range the two laws of Section 1, on the **same** four arms with just their endpoint pairing changed, obey
\[
       D(P_+\Vert P_-)+D(P_-\Vert P_+)
                           \le C\,\frac{Vh}{t^2\ell}.               \tag{2}
\]
These are the laws on ordinary links with the auxiliary heat spins integrated out.

This removes the \(O(Vh^{5/4})\) term of YM-R292 (2). In particular the gain per spatial site holds at every fixed sufficiently large finite heat time. It also gives an absolute estimate \(K(s)=o(1)\) at such a time when \(r=o(t^{13/18})\) subject to the lower bound above. On the physical family \(t\asymp\log M,\ m=LM\), it only gives absolute vanishing for \(Vh=o(t^{13/6})\). This still requires \(s\) growing with \(M\). At \(s=0\) we have \(h=1\), outside the proof.

## Labels

**conjectured**. Paper deduction using the local endpoint estimates of YM-R292 (14), (18)–(20), (23), for each of its two endpoint laws. The spatial repetition behind those estimates is detailed in YM-R303. The expansion below uses the vertex deletion method of YM-R281 Section 3 and YM-R292 Section 9. No physical comparison between this smoothing and the unpinned stochastic heat of YM-R300 is assumed. No measurement or formal replay.

## Evidence

### 1. A single change of pairing

For one spatial configuration \(x\) at each end, let \(B(x,y)\) denote the kernel of the site-projected heat at time \(s\). In an integral over site spins it is the product of the single-link heat kernels \(k_s(x_e,g_i y_e g_j^{-1})\) over oriented edges \(e=(i,j)\), integrated in product probability Haar of \(g\). Write \(x_1,x_2\) for the two incoming fields at a join and \(y_1,y_2\) for the outgoing fields. Use
\[
     W_+= B(x_1,y_1)B(x_2,y_2),\qquad
     W_-= B(x_1,y_2)B(x_2,y_1),\qquad
     D=\log W_+-\log W_- .
\]
In the trace \({\rm Tr}((R\otimes R)W_\pm (R\otimes R)W_+)\) keep all four ordinary arms as link paths. Normalize to probabilities \(P_\pm\). The second join always pairs directly. Closing the paths gives normalizers \(Z_2(s)^2\) for \(P_+\) and \(Z_4(s)\) for \(P_-\). These laws are exactly the cases \(p=h\) and \(p=0\) of YM-R292 (13). They do not change the spatial periods. In particular
\[
 \begin{aligned}
      \mathbb E_+D&=K(s)+D(P_+\Vert P_-),\\
      \mathbb E_-D&=K(s)-D(P_-\Vert P_+).
 \end{aligned}                                                       \tag{3}
\]
In (3) the scalar \(D\) inside an expectation denotes the log ratio of the two weights. \(D(P\Vert Q)\) denotes relative entropy. Since \(A_s\) is self-adjoint, \(Z_4(s)\le Z_2(s)^2\). It suffices to bound \(|\mathbb E_\pm D|\) at the two endpoints. In particular only the direct law is needed for (1). For (2) take the difference of the two expectations, allowing twice the common bound.

The same intensity occurs in all four terms
\[
       D=\sum_{a,b=1}^2 (-1)^{a+b}\log B(x_a,y_b).                 \tag{4}
\]
We will subtract any term involving just one field before estimating its size.

### 2. Uniformly local coefficients, including their derivatives

Let \(E\) be the spatial edge set, \(\delta=e^{-3s}=h^{1/4}\). In the spin integral on \(F\subset E\) replace each link factor by \(1+w(k_s-1)\), with the arguments kept as above, and call the result \(B_F(w)\). We use the logarithm that is zero at \(w=0\). For nonempty \(S\subset E\) define
\[
       c_{j,S}(x,y)=\sum_{F\subset S}(-1)^{|S|-|F|}
                                      [w^j]\log B_F(w) .
\]
Then
\[
       \log B(x,y)=\sum_{j\ge4}\sum_S c_{j,S}(x,y).                 \tag{5}
\]
Only connected \(S\) with \(4\le |S|\le j\) occur. Each coefficient depends only on links in \(S\) and is invariant under the two site gauge groups acting on \(x\) and \(y\) independently.

We use charts about the identity \(x_e=\exp v_e,\ y_e=\exp u_e\) in unit quaternion coordinates, with the Lie algebra identified with imaginary quaternions. For each partial derivative of order zero through five in scalar chart coordinates, there are absolute constants \(C,D_0\) such that
\[
 \sup_{|v_e|,|u_e|\le\pi}|\partial^\alpha c_{j,S}|
                           \le C j\,2^j (D_0\delta)^j.              \tag{6}
\]
A chart here means a parametrization by the exponential. We take no inverse derivatives at length \(\pi\).

Here are details of these assertions. In the parametrization, independent complex perturbations of each scalar coordinate of size at most one leave the entries of every individual quaternion bounded by an absolute constant. In the heat series, the degree \(l\) zonal kernel on the unit three-sphere is
\((l+1)U_l(x\cdot y)\), where \(U_0=1,\ U_1(a)=2a,\ U_{l+1}(a)=2aU_l(a)-U_{l-1}(a)\). This follows by the \(SU(2)\) character formula for the irreducible representation of dimension \(l+1\), or by the radial sphere eigenfunction equation and the diagonal value \((l+1)^2\). Use the bilinear extension of the real dot product. The recursion bounds this polynomial in the perturbed arguments by \(C_1^{l+1}\). The multiplier is \(e^{-sl(l+2)}\). Summing from \(l=1\) gives \(|k_s-1|\le C_2\delta\) uniformly, including all real spin rotations, if \(s\) is sufficiently large.

For \(|w|\le (D_0\delta)^{-1}\), choose \(D_0\) large. Expand the product by the set of selected edges. A vertex of degree one kills a term by integrating its spin. This identity continues from real to complex charts by analyticity. Vertex-disjoint connected components have product weights. A retained component of size \(k\) has \(k\ge4\) since the spatial torus has no shorter simple cycles. It uses at most \(k\) vertices, and its absolute weight is at most \((C_2/D_0)^k\). At most \(6^{2k}\) connected \(k\)-edge sets meet one prescribed vertex, by walking along doubled edges from that vertex.

Apply this expansion also on each induced vertex subset of \(F\). Separating the possible component at a chosen vertex shows that the ratio of the integral to the integral after deleting that vertex differs from one by at most
\[
                   \sum_{k\ge4}6^{2k}(C_2/D_0)^k2^{k-1}<1/2 .
\]
The last factor pays for deleting the other vertices by induction, starting with the empty set. Thus the logarithm is analytic, by summing the principal logarithms of the deletion ratios on disks centered at one. Its absolute value is bounded by \(C|S|\) for \(F\subset S\) since only vertices incident to \(S\) need be removed. Cauchy's coefficient estimate in \(w\), and the Cauchy estimates in at most five perturbed scalar coordinates, give (6) after summing over \(F\subset S\). The same bounds apply at any real fields by choosing a logarithm of length at most \(\pi\) for each link.

Separate gauge invariance holds by a change of site spins in each \(B_F\). The alternating sum selects exactly the union \(S\) of the edges occurring in a term of the formal log, retaining repetitions in the degree \(j\). Such a term can only involve at most \(j\) distinct edges, and every nonempty selected set before taking the log has at least four edges. For disconnected \(S\) each \(\log B_F\) splits as a sum over the disjoint vertex components of \(S\), giving zero by inclusion and exclusion. Summing back over all supports gives \([w^j]\log B_E\). Choose \(h_0\) so the disk contains \(w=1\) in its interior and the estimates below converge. Evaluation at one gives (5) with the real logarithm by positivity on \([0,1]\).

For later use, after summing over all the supports at degree \(j\), the cost of (6) times any fixed polynomial in \(j\) is at most
\[
                          C V (1+j)^C (D_1\delta)^j .              \tag{7}
\]
Indeed there are at most \(V\sum_{k\le j} 6^{2k}\) candidate supports. We allow absolute constants to increase in different bounds. We can take \(D_1\delta\le1/2\). In particular degrees \(j\ge c\ell\), for any small fixed \(c>0\), cost at most \(C V h e^{-c'\ell}\) even with **no** field cancellation. This is bounded by \(C V h/(t^2\ell)\) because \(t<(\ell+1)^6\). All winding supports are covered by this tail.

### 3. Reducing arbitrary short supports to central face variables

Now let \(4\le j<c\ell\), taking \(c=1/10\) and \(t\) large enough that \(c\ell\ge5\). Fix \(S\). It fits in a spatial coordinate cube of side \(2j+3\) after unwrapping from one of its vertices. Use identical cubes in all four endpoint fields. Center each cube in the bottom of a patch of side \(\ell\) and depth \(\ell\) as in YM-R292 Section 6, with margins at least \(\ell/4\). The patches run inward along four distinct arms. All swap faces in each cube are bottom magnetic faces of the same patch. Its position and frame are not adjusted again for different coordinates. The assumptions ensure this choice for all large \(t\). Take the **same** tree and ordering for all the face tests of a given patch. All moment estimates in this and the next section hold under either \(P_+\) or \(P_-\), for any fixed moment order, with no joint independence assumption.

First gauge each full patch by the ordered tree of YM-R292. Denote the resulting bottom link and based face by \(\widehat U_e,\widehat U_f\), and let \(X_f=\sqrt t\,{\rm Im}\widehat U_f\), where the imaginary quaternion is a real three-vector. The inputs are
\[
     \|\widehat U_e-1\|_{L^p}\le C_p\ell/\sqrt t,\qquad
     \|\widehat U_f-1\|_{L^p}\le C_p/\sqrt t .                      \tag{8}
\]
Inside the short spatial cube use a second, ordered spatial tree from its lower corner, now in these hatted variables. This is a site gauge rotation on the endpoints of \(S\), which may be extended arbitrarily to the rest of the spatial layer. By the independent invariances it leaves \(c_{j,S}\) unchanged. On each chosen edge of \(S\), the resulting quaternion \(Q_e\) is the product in the **first** hatted variables around a based short loop. The loop consists of two tree paths and one edge. Choose a logarithm \(v_e\) of \(Q_e\) of length at most \(\pi\), with any fixed measurable choice at the antipode. We claim
\[
 \begin{aligned}
     \|\sqrt t\,v_e\|_{L^p}&\le C_p(1+j)^C,\\
     \sqrt t\,v_e&=Y_e+\eta_e,\qquad
       Y_e=\sum_f \sigma_{ef}X_f,\qquad
       \|\eta_e\|_{L^p}\le C_p(1+j)^C/\ell .                       \tag{9}
 \end{aligned}
\]
The coefficients are real, deterministic, the same in each copy, and have total absolute value at most \(C(1+j)^2\) per edge.

Indeed commuting the appended forward step back through the later coordinate directions turns the path to its tail followed by the step into the ordered path to its head. Each swap uses a face in this cube. Reverse traversal gives the inverse. One may use \(C(1+j)^2\) as a common upper bound on the number of faces. Products of conjugated faces control the chord by the sum of their chords. The geodesic distance is at most \(\pi/2\) times the chord on the unit sphere. This proves the first line of (9).

For the second line use the **additive** oriented face chain of the same swaps. For unit quaternions \(q_i\), telescoping once and then subtracting the first-order sum gives
\[
    \left|\prod_i q_i-1-\sum_i(q_i-1)\right|
                         \le \sum_{i<k}|q_i-1|\,|q_k-1|.
\]
Inversion negates the imaginary part. Hence the signed link sum around the loop is exactly the sum of the signed linear curls of the faces with multiplicities \(\sigma_{ef}\). Apply the last bound both around the loop and around each face, using (8) at order \(2p\). The error for the scaled imaginary part is at most \(C_p(1+j)^C\ell^2/\sqrt t\). Also \(|v_e-{\rm Im}\,Q_e|\le C|Q_e-1|^2\) globally by the sine formula, so this replacement costs at most \(C_p(1+j)^C/\sqrt t\) after scaling. Since \(\ell^3\le\sqrt t\), this proves (9). The use of the second tree controls the size of the loop. The linear sums still refer to the common first frame used for the curl projection.

### 4. Two arbitrary quadratic tests

For a scalar face and color index \(i\) in a given patch, write \(X_i=G_i+U_i\) in the notation of YM-R292. We record the inputs to make clear which joint bounds are being used. \(G=\Pi X\), where \(\Pi\) is the weighted projection onto curls of allowed link variations in the patch. Let \(h_i=\Pi(\delta_i/w_i)\) for the scalar point vector and face weight \(w_i\), and \(b_{ik}=\langle h_i,h_k\rangle_w\). In the normalized field law with unnormalized weight \(\Omega\), the local divergence-free variations \(\mathcal L_i\) of YM-R292 (19) give
\[
   -\mathcal L_i\log\Omega=G_i+O_{L^p}(\ell^{-1}),\quad
   \mathcal L_i G_k=b_{ik}+O_{L^p}(\ell^{-1}),\quad
   \mathcal L_i U_k=O_{L^p}(\ell^{-1}).                             \tag{10}
\]
All the displayed fields have bounded fixed moments. For each scalar bottom face index in the central subcube the input (23) there gives
\(\|U_i\|_{L^4}\le C\ell^{-1/4}\). Its proof has uniform constants at distance at least \(\ell/4\) from the sides, since the only point-dependent interior estimate uses that margin. We apply these bounds to individual coordinates. There is no estimate for a general unit vector in the growing patch hidden in (10).

Take \(i,k\) from one central subcube, and \(Z\) any product of two scalar \(X,G,U\) variables of a different patch. Variation in the first patch leaves \(Z\) unchanged, even though the log density includes the joins. Integration by parts against \(G_k Z\) gives the leading term \(b_{ik}\mathbb E Z\) for \(\mathbb E G_iG_k Z\). Against \(U_k Z\) it gives \(O(1/\ell)\) for \(\mathbb E G_i U_k Z\), and likewise for the reverse cross term. Therefore
\[
       \mathbb E X_iX_k Z=b_{ik}\mathbb E Z+
                              \mathbb E U_iU_k Z+O(1/\ell).         \tag{11}
\]
The errors use Hölder with bounded fixed moments. The same \(b_{ik}\) occurs for the two geometrically identical copies, independently of whether they are under the direct or switched law.

Write \(\Delta_x F=F(x_1)-F(x_2)\) and \(\Delta_y F=F(y_1)-F(y_2)\). For any four central indices, including different faces and repeated entries, (11) on the incoming difference and then on the outgoing difference gives
\[
 \begin{aligned}
  \mathbb E[(\Delta_x X_i X_k)(\Delta_y X_l X_b)]
      &=\mathbb E[(\Delta_x U_i U_k)(\Delta_y U_l U_b)]
                                                       +O(1/\ell)\\
      &=O(1/\ell).                                                 \tag{12}
 \end{aligned}
\]
Here each difference acts on the entire quadratic. The deterministic multiple cancels at each replacement. The last estimate is Hölder on the four residual coordinates. Expanding the deterministic sums in (9) gives (12) for the scalar \(Y\)'s with an extra fixed polynomial in \(j\). Replacing each \(Y\) by \(\sqrt t\,v\) costs \(C(1+j)^C/\ell\) more, by telescoping the four factors using (9). Thus the corresponding expectation for the unscaled logarithms is bounded by \(C(1+j)^C/(t^2\ell)\).

### 5. Mixed Taylor terms and summation

Write \(f(v,u)=c_{j,S}(\exp v,\exp u)\) on the two short trees, suppressing all links outside \(S\). Subtract \(f(v,0)+f(0,u)-f(0,0)\), which gives zero after (4). The remaining function vanishes on the axes. Moreover the derivative in the first variable at \(v=0\) vanishes for **each** other argument \(u\). A common conjugation of all first-field links preserves the coefficient and acts by the adjoint rotation on each first-coordinate three-vector. There is no nonzero fixed linear functional on this three-vector. The same holds in the second field. Consequently each surviving Taylor monomial at the origin through total degree four has degree exactly two in each field. This use of the two gauge actions separately is essential.

For any one such monomial, the combination in (4) is a product of an incoming quadratic difference and an outgoing quadratic difference. Its expectation has just been estimated. The absolute value of each coefficient is at most the right side of (6), up to an absolute factor. The number of degree-four terms is at most \(C(1+j)^4\). For the Taylor remainder along the line from \((0,0)\) to \((v,u)\), (6) with five derivatives gives a bound by
\[
           C j\,2^j(D_0\delta)^j
                    \left(\sum_{e\in S}(|v_e|+|u_e|)\right)^5.
\]
This is applied separately to all four pairs. Each fifth derivative after subtraction is bounded by at most four times the same supremum, so the bound also covers the subtracted remainder. By (9) its expectation is bounded by \(C(1+j)^C2^j(D_0\delta)^j t^{-5/2}\). The logarithm can be chosen on the entire group because only its value is used here, with a uniform forward Taylor estimate on the closed ball. It need not be differentiated as a function of the field.

Use \(t^{-5/2}\le t^{-2}/\ell\), (7) and the large-degree estimate in Section 2. We obtain
\[
        |\mathbb E_\pm D|
           \le \frac{C V}{t^2\ell}
                     \sum_{j\ge4}(1+j)^C(D_1\delta)^j
                        + C V h e^{-c'\ell}
           \le C'\frac{Vh}{t^2\ell}.
\]
This is (1) and (2) by (3). In particular the ordinary fields used for (1) are distributed according to two direct rings. No estimate on intermediate join intensities or on a derivative of their normalizing constant was used in this comparison.

## Not done / not checked

GAP: the input estimates on local projection and fourth moments are paper arguments. The volume factor in (1) remains, the convergence radius restricts \(h\), and this comparison does not control the unsmoothed transfer at the physical scale. It gives no construction, uniqueness or mass-gap conclusion.

## Resume here

A further improvement of (12) would also need to address the single-error terms in (9). For such a term keep its error as a local multiplier on one patch and first use (11) on the other difference. A new estimate on the spatial sum or on propagation through successive joins is needed to eliminate the volume cost.
