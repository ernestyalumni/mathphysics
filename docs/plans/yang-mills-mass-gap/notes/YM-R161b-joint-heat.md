# YM-R161b | The projected heat on independently growing Wilson tori

## Result

Use the fundamental \(SU(2)\) Wilson law of YM-R161. The torus has periods \(b,2b,2b,2b\), \(b\) even, \(W=8b^4\) sites, and probability proportional to \(e^{-tS}\) against product probability Haar. In unit quaternions
\[
             S=\sum_p c_p,\qquad c_p=1-\operatorname{Re}U_p
                         =\tfrac12|U_p-1|^2 .
\]
Count each elementary face once. For the pair \(\mathcal X\) of spatial link fields at times 0 and \(b/2\), put \(V_{\mathcal X}=\operatorname{Var}_t(\mathbb E_t[S\mid\mathcal X])\).

Take \(T\) and \(b\) independently sufficiently large, with
\(M=\lfloor T^{1/12}\rfloor\) and \(m=\min(b,M)\). The following bounds have absolute constants. For every \(t\in[T,2T]\),
\[
 \left|\frac{t}{W}\mathbb E_t S-\frac92\right|\le C/m,\qquad
 \frac{t^2}{W}\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
                           \ge\frac92-C/m.                         \tag{1}
\]
On the same interval,
\[
 \frac1T\int_T^{2T}
 \left(\left|\frac{t^2}{W}\operatorname{Var}_t S-\frac92\right|
                  +\frac{t^2}{W}V_{\mathcal X}(t)\right)\,dt\le C/m. \tag{2}
\]
In particular the coefficient \(9/2\) of the full heat is absent from the cut projection in this average, including when \(b\) grows arbitrarily slowly relative to \(T\). This strengthens the target in the task card. The upper statement on the projected heat is an integral estimate.

## Labels

**conjectured** in the ledger. Paper argument with three independent readings recorded in YM-R161r. No measurement or kernel replay. The proof develops the tree and score construction of YM-R161. It does not use its large-box hypothesis or the sharper candidate scores in YM-R158s.

## Evidence

We prove two facts on the extended interval \(T/2\le t\le4T\). Write \(F(t)=W^{-1}\log Z_b(t)\).

* The oscillation of \(F(t)+(9/2)\log(t/T)\) is at most \(C/m\).
* The second inequality of (1) holds on the extended interval.

The second fact gives a lower bound on the second derivative of the corrected pressure, enough to differentiate the comparison at the original error scale. The proof needs two different treatments of seams. A bounded number of global holonomies can carry an unbounded \(\log T\) contribution when \(b\) grows slowly.

### 1. Trees, swaps and the boundary determinant

An open rectangular site box \(B\) has coordinate ranges \(0,\ldots,N_i-1\), \(1\le i\le4\), with \(\ell\le N_i\le2\ell\). Tree transport from the origin gauges the tree links to one. Haar factors into vertex transports except at the origin, and internal chords. **Also translate every crossing link by the vertex transports at its two ends.** Conditional on the vertex transports these are separate Haar translations. Thus in the partition integral the vertex variables disappear entirely. For conditioning on physical links they can instead be retained. Let \(S_B\) be the sum of internal face prices. Write \(n_B\) for the site count, \(q_B=3n_B+O(\ell^3)\) for the chord count, \(d_B=3q_B\) and \(z_e\) for shortest quaternion logarithms of the chords. The maximum chord length is \(u=\max_e|z_e|\).

For the estimate on conditional variance use the ordinary tree of increasing coordinate paths \(1,2,3,4\). For a chord in direction \(i\), append that step to the path to its tail and move it left across steps in directions \(j>i\). There are \(O(\ell)\) swaps, without a repeated face on that path. A fixed \(ij\) face is used in at most \(C\ell^3\) such paths. Indeed its coordinates before \(j\) specify those of the tail, the tail coordinate in direction \(j\) has at most \(2\ell\) choices, and the coordinates after \(j\) are free. Here \(j\ge2\). The same argument works after permuting the order. Each swap changes the product by quaternion distance \(\sqrt{2c_p}\) in the ambient Euclidean metric. Geodesic distance is at most \(\pi/2\) times this distance. Thus for each ordinary chord
\[
 |z_e|^2\le C\ell\sum_{p\ {\rm used\ by}\ e} c_p,\qquad
              \sum_e |z_e|^2\le C\ell^4 S_B.                       \tag{3}
\]

For the pressure modify the tree only on the top \(x_4=N_4-1\). There use order \(1,2,4,3\), and below the top keep \(1,2,3,4\). These paths agree on prefixes, including the portion going up with \(x_3=0\). Every path to a boundary vertex stays in the boundary. The tree contains the four coordinate axes. For links wholly below the top or wholly in the top use the respective ordinary swap bounds. For a link entering the top, the only reordering exchanges the entire third and fourth runs at fixed \(x_1,x_2\). This costs \(O(\ell^2)\) distinct faces and each such face occurs for at most \(2\ell\) entering links, since only the third coordinate of the tail can vary. Consequently for the modified tree
\[
               u^2\le C\ell^2 S_B,\qquad |z|^2\le C\ell^4 S_B.     \tag{4}
\]

Let \(C_B z\) be the linearized face curl, with tree components set to zero. For either tree the quadratic part of \(S_B\) is
\[
 q(z)=\tfrac12 |C_Bz|^2=\tfrac12 z^{\mathsf T}Q_Bz,\qquad
                 c\ell^{-4}I\le Q_B\le C I .                       \tag{5}
\]
The lower bound follows by rescaling (3) or (4) at zero. The upper uses bounded incidence. The same rescaling gives \(u^2\le C\ell^2 q(z)\) for the pressure tree.

For the pressure tree let \(D\) consist of chords **contained in a boundary facet**, and let \(I\) denote the rest. Use \(d_D=O(\ell^3)\) for the scalar dimension and \(d_I=d_B-d_D\). Then
\[
                    \det Q_B/\det (Q_B)_{II}\ge1 .                  \tag{6}
\]
To see this, minimize the squared curl over \(I\). Here boundary faces mean those contained in a boundary facet. Every boundary face term is independent of \(I\). The boundary curl on \(D\) has full column rank. Indeed, a curl-free edge assignment there is a gradient. Construct potentials separately on bottom and top by summing along coordinate paths, which are interchangeable by elementary squares. Extend the bottom potential up all vertical columns over the boundary of the three-dimensional base. Vertical squares give the correct horizontal differences on the sides. The resulting values at the rim of the top differ from its potential by one constant since that rim is connected. Adjust that constant. This gives a potential on the whole boundary. Its differences vanish on the spanning boundary tree, so it is constant. The boundary curl Gram matrix is therefore positive definite with integer entries in the three copies of the ordinary incidence basis. Its determinant is at least one. The Schur complement dominates this matrix as a quadratic form, proving (6).

### 2. The open box with and without boundary restrictions

Throughout this step \(\ell\le4 M,\ T/4\le v\le4T\). Let
\[
 G_B(v)=h_0^{q_B}(2\pi/v)^{d_B/2}(\det Q_B)^{-1/2}
\]
with \(h_0\) the value of probability Haar density in logarithm coordinates at one. Denote the free integral by \(Z_B(v)\), and its restriction to \(|z_e|\le T^{-1/2}\) for every \(e\in D\) by \(Z_B^D(v)\). We claim
\[
 G_B(v)e^{-C\ell^3}\le Z_B^D(v)\le Z_B(v)\le G_B(v)e^{C\ell^3}.    \tag{7}
\]

The face products minus one have the vector expansion \(C_Bz+R\) in quaternion coordinates with \(\|R\|_2\le Cu|z|\) for \(u\) small. This follows from the second-order remainder on each face and bounded incidence. Equations (4) and (5) give
\[
             |S_B-q|\le C(\ell^2 u+\ell^4u^2)q .                   \tag{8}
\]
Let \(s=A\ell^4/T\) for a large absolute \(A\). When either \(S_B\le s\) or \(q\le s\), we have \(u\le C\sqrt A\,\ell^3/\sqrt T\). The relative error in (8) is at most \(C_A(\ell^5 T^{-1/2}+\ell^{10}T^{-1})\le\epsilon=C'_A/\ell\), since \(\ell^{12}\le 4^{12}T\). Take the lower thresholds on \(\ell,T\) large enough that \(\epsilon<1/2\).

For clarity the tail comparison needs two steps. For \(S_B>a\ell^{-6}\), with a sufficiently small constant \(a>0\), the integral is bounded by \(e^{-caT/\ell^6}\), negligible relative to \(G_B(v)\ge e^{-C\ell^4\log T}\) since \(T/(\ell^{10}\log T)\to\infty\) uniformly. For \(s<S_B\le a\ell^{-6}\), (4) gives \(u^2\le Ca\ell^{-4}\), and (8) gives \(|S_B-q|\le C(\sqrt a+a)q\). Choose \(a\) small so \(S_B\ge q/2\). Thus
\[
 e^{-v S_B}\le e^{-vs/2} e^{-v q/4}.
\]
Haar density is at most \(h_0^{q_B}\). Extending to the whole Euclidean space gives at most \(G_B(v)e^{-A\ell^4/8}4^{d_B/2}\), absorbed by choosing \(A\) large. On \(S_B\le s\) integrate with precision \(v(1-\epsilon)Q_B\). The log cost is \(O(d_B\epsilon)=O(\ell^3)\). This proves the upper bound.

For the lower bound impose the indicated boundary restrictions and \(q(z_I,0)\le s/4\). Since \(q(0,z_D)\le C\ell^3/T\), the inequality \(q(z)\le2q(z_I,0)+2q(0,z_D)\) puts the product region inside \(q\le s\). On it \(|z|^2\le C_A\ell^8/T\), so the Haar density factor relative to \(h_0^{q_B}\) is at least \(e^{-C|z|^2}\) by the formula \((\sin r/r)^2\) on each factor. Compare with precision \(v(1+\epsilon)Q_B\). Average at \(z_I\) and \(-z_I\) in this **symmetric quadratic** region, dropping the mixed term by \(\cosh\ge1\). At least half the unrestricted interior Gaussian mass remains by Markov's inequality, since the expected interior quadratic form is \(d_I/(2v(1+\epsilon))\) and \(A\) is large. The boundary exponent costs \(O(\ell^3)\). Boundary volume is at least \(c^{d_D}T^{-d_D/2}\), canceling the corresponding Gaussian power up to \(e^{O(d_D)}\) because \(v/T\) stays bounded above and below. The determinant ratio enters as the square root of (6). These estimates prove (7).

### 3. Many boxes and their seams

Suppose \(b\ge4M\). Partition the site circles as in YM-R161 section 1 with \(\ell=M\), using the same transverse intervals across each interface. A crossing link crosses the end of one interval in one direction. A patch is the set of these links for one such end and one fixed product of the three transverse intervals. Let \(D_*\) be the number of crossing links and \(J_*\) the number of patches, so \(D_*=O(W/\ell)\) and \(J_*=O(W/\ell^4)\).

On each rectangular transverse patch keep one elementary crossing face for each edge of a spanning tree of its sites. These faces cross in exactly one direction. They are distinct across all patches. Each uses two crossing links and two internal tangential links in the adjacent boundary facets. Conditional on the internal fields, integrate out crossing links from the leaves up. Each removed link contributes exactly
\[
           j(t)=\int e^{-t(1-\operatorname{Re}g)}\,dg
                                    \asymp t^{-3/2} .
\]
Haar invariance gives the equality, and \(\sin^2 r\,dr\) with \(1-\cos r\asymp r^2\) gives the comparison by integrating near zero and bounding the tail. Dropping the other external faces bounds \(Z_b(t)\) above by \(\prod_B Z_B(t)\,j(t)^{D_*-J_*}\).

Below, use \(Z_B^D(t)\) in each box and put **all** translated crossing links within distance \(T^{-1/2}\) of one. The \(O(W/\ell)\) external faces each cost \(O(1/T)\) by the triangle inequality. This includes a face crossing in two directions, whose four links all cross. Crossing-link mass is at least \((cT^{-3/2})^{D_*}\). By (7),
\[
 \log Z_b(t)=\sum_B\log G_B(t)-\tfrac32 D_*\log t+O(W/\ell).         \tag{9}
\]
Here \(J_*\log T=O(W/\ell)\) because \(\ell=M\). In fact \(\sum_B q_B+D_*=3W+\#\{\text{boxes}\}\), since each tree removes \(n_B-1\) links. The coefficient of \(-\log t\) divided by \(W\) is \(9/2+O(\ell^{-4})\). Subtract at \(T\) before replacing the coefficient, so only a bounded \(\log(t/T)\) multiplies the error.

### 4. One box and four unrestricted holonomies

If \(b<4M\), now take a single open box of all the sites, \(\ell=b\). Its seams are the wrapping links. There are \(D_*=20b^3\) of them and
\(q_B=3W+1-D_*\). The root wrapping link \(g_i\) in direction \(i\) sits at transverse coordinates zero. It is exactly the based coordinate holonomy since the tree includes the axes. Let
\[
 J(g)=\sum_{i<j}|g_i g_j-g_j g_i|^2,\qquad
 H(u)=\int_{SU(2)^4}e^{-uJ(g)}\,dg .
\]
The two products in each difference are transports along two full coordinate loops taken in the opposite orders. Interchange their runs, using the \(N_i N_j\) faces of the based plane once each, including wrapping faces. Cauchy gives \(|g_i g_j-g_j g_i|^2\le2N_i N_j\sum_{\rm plane} c_p\). The six plane face sets are disjoint, so \(J\le8b^2 S\).

Reserve a fraction \(1/b\) of the action for this bound. At \(t'=(1-1/b)t\ge T/4\) keep the internal faces and the single-wrap tree faces of section 3, one tree per direction on the **open** transverse grid rooted at \(g_i\). The two transverse links on each selected square are internal. Integrating out nonroot seam links gives
\[
            Z_b(t)\le Z_B(t') j(t')^{D_*-4}H(t/(8b^3)).              \tag{10}
\]
For a lower bound, restrict boundary chords as in (7) and every other wrapping link of direction \(i\) to within \(T^{-1/2}\) of \(g_i\). Haar masses of the translated balls are independent of their centers, so the four roots remain unrestricted. Single-wrap squares have price \(O(1/T)\), since the two tangential links lie on the boundary and the two wrapping links are near the same element. For a double wrap in \(i,j\) the price is at most \(|g_i g_j-g_j g_i|^2+16/T\), by approximating its four factors and squaring the distance. Each pair has \(W/(N_iN_j)\le4b^2\) such squares. Consequently
\[
       Z_b(t)\ge Z_B^D(t)e^{-Cb^3}(cT^{-3/2})^{D_*-4}H(4b^2t).      \tag{11}
\]

No asymptotic formula for \(H\) is needed. Write one quaternion on each hemisphere as \(\pm(\cos r,\sin r\,\omega)\), \(0\le r\le\pi/2\). Halve \(r\), keeping the sign and axis. This map is injective off null sets into the two caps. Its Haar Jacobian is \(1/(8\cos^2(r/2))\ge1/8\). It contracts each imaginary vector by a scalar at most \(1/\sqrt2\). The commutator difference is twice the cross product of the two imaginary vectors, so \(J\) contracts by at least a factor four in the sense \(J_{\rm new}\le J/4\). Changing variables in the caps gives \(H(4u)\ge2^{-12}H(u)\). Iteration and monotonicity imply that the two log factors in (10) and (11) differ from \(\log H(T)\) by \(O(\log(2b))\), uniformly even for very large \(T\).

Because \(\log G_B(t')-\log G_B(t)=O(W/b)\), we obtain
\[
 \log Z_b(t)=\log G_B(t)-\tfrac32(D_*-4)\log t+\log H(T)+O(b^3).     \tag{12}
\]
Crucially, \(\log H(T)\) stays in the formula. Since \(q_B+D_*-4=3W-3\), taking differences on the extended interval proves the asserted oscillation bound also in this regime. See YM-R81 and YM-R83d for earlier work on the periodic holonomy integral at fixed size. No fixed-size limiting error is used here.

### 5. Fluctuations away from the cuts

For this part only, in both regimes use a tiling with
\(\ell=\min(\lfloor b/4\rfloor,M)\asymp m\). Partition the two time half-circles separately so the cuts are at box starts. Return to the ordinary tree. Freeze all crossing links, vertex transports and **all** chords with either endpoint on the box boundary. Write \(I\) now for the remaining chord indices, counting three scalar directions each. No external face uses them. Holding the frozen variables fixed holds the original cut fields fixed as well.

We use a preliminary bound independent of pressure differentiation. Restricting every original link to a \(T^{-1/2}\) ball about one gives \(-\log Z_b(t)\le CW\log T\). Convexity from zero gives \(t\mathbb E_t S\le-\log Z_b(t)\). Translation invariance within each face orientation and positivity give \(\mathbb E_t c_p\le C\log T/T\). Thus (3) with at most \(C\ell\) swaps for each chord gives
\[
                        \mathbb E_t |z_e|^2\le C\ell^2\log T/T.     \tag{13}
\]

Use the invariant orthonormal derivatives \(L_i\) of YM-R161 section 4 in the unfrozen directions of each box. Set
\[
 D_i=L_iS_B,\quad H_{ri}=L_i D_r,\quad Q=(Q_B)_{II},\quad P=Q^{-1},
 \quad Y=PD,\quad B_1=\operatorname{div}Y=\operatorname{tr}(PH),
 \quad R_B=tD^{\mathsf T}PD-B_1 .
\]
These fields are global and smooth, with \(H=Q\) at all chords equal to one. There the gradient vanishes, so the first-order terms from differentiating the frame vanish. The letter \(H\) here denotes a matrix of derivatives, separate from the integral in section 4. Restricting the quadratic bound of (5) to the principal block gives \(\|P\|_{\rm op}\le C\ell^4\). By face locality,
\[
 \mathbb E_t\|H-Q\|_{\rm HS}^2
         \le C\sum_{e\ {\rm chord\ in}\ B}\mathbb E_t |z_e|^2
         \le C\ell^4\ell^2\log T/T .                                \tag{14}
\]
The sum includes the frozen chords of the box. Indeed an entry is a sum over common faces, each term differs from its identity value by at most a constant times the sum of the incident chord lengths, and each face contributes to a bounded number of entries.

Haar integration by parts gives \(\mathbb E_t[f R_B]=\mathbb E_t L_Y f\) with \(L_Y=\sum_i Y_i L_i\). The scores are centered given the other variables, hence centered given the two cuts. They are pairwise orthogonal as no other box score depends on these unfrozen variables. As in YM-R161 (5),
\[
 t\mathbb E_t[S R_B]=\mathbb E_t B_1,\qquad
 \mathbb E_t R_B^2=\mathbb E_t B_2,\qquad
                  B_2=2\operatorname{div}(P L_Y D)-L_Y B_1 .
\]
The second identity follows by differentiating \(R_B\) and then applying \(t\mathbb E_t D\cdot Z=\mathbb E_t\operatorname{div}Z\) to \(Z=P L_Y D\). Expand in the indicated order, summing repeated indices in \(I\).
\[
 B_2=2\operatorname{tr}((PH)^2)
             +2P_{ir}Y_j L_i H_{rj}-Y_a P_{ij} L_a H_{ji}.
\]
In expectation the last two terms equal
\[
       \frac2t P_{ir}P_{jq}\mathbb E_t L_q L_i H_{rj}
            -\frac1t P_{aq}P_{ij}\mathbb E_t L_q L_a H_{ji}.        \tag{15}
\]
This is one more application of the scalar Haar identity to each component of \(Y\). No derivatives have been interchanged. Fourth derivatives require all four indices on one common face, including repetitions, and are bounded. Each entry of \(P\) is bounded by its operator norm. Thus (15) costs at most \(C\ell^{12}/T\) per box.

The remaining expression has an exact cancellation.
\[
 \operatorname{tr}(PH)-\tfrac12\operatorname{tr}((PH)^2)
          =\tfrac{d_I}2-\tfrac12\operatorname{tr}((P(H-Q))^2).
\]
For any real matrix \(A\), \(|\operatorname{tr}(A^2)|\le\|A\|_{\rm HS}^2\). By (14) the expected loss is at most \(C\ell^4\ell^{10}\log T/T\), without assuming \(H\) symmetric. Apply the nonnegative square of
\(t(S-\mathbb E_t[S\mid\mathcal X])-\tfrac12\sum_B R_B\).
Since \(\sum_B d_I=9W+O(W/\ell)\), this gives
\[
 \begin{aligned}
  t^2\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
    &\ge\sum_B\mathbb E_t(B_1-B_2/4)\\
    &\ge W\left(\tfrac92-C(\ell^{-1}+\ell^{10}\log T/T)\right).
 \end{aligned}
\]
Now \(\ell\le T^{1/12}\). This proves the second part of (1) on the extended interval.

### 6. Taking a derivative without losing a square root

Let \(f=F+(9/2)\log(t/T)\). By total variance and the preceding lower bound, \(f''=\operatorname{Var}_t(S)/W-9/(2t^2)\ge-C/(m T^2)\). Hence \(f+Ct^2/(2m T^2)\) is convex for a fixed sufficiently large \(C\). Its oscillation is \(O(1/m)\) by (9) and (12). Secants of length \(T/4\) on either side of each \(t\in[T,2T]\) bound its derivative in absolute value by \(C'/(mT)\). Subtract the correction and use \(F'=-\mathbb E_t S/W\) to obtain (1).

Endpoint subtraction now gives
\[
 \frac T W\int_T^{2T}\operatorname{Var}_t S\,dt=\frac94+O(1/m).
\]
The full heat minus \(9W/(2t^2)\) has negative part at most \(CW/(mt^2)\) by (1), so its absolute value obeys the corresponding integrated bound. Also \(V_{\mathcal X}\) is the full variance less the expected conditional variance. Subtract the integrated lower bound in (1), and use \(t^2\le4T^2\). This proves (2).

## Not done / not checked

GAP: the squared Hilbert–Schmidt speed of the normalized half-period kernel is \(V_{\mathcal X}/4\) by YM-R161 section 5. Cauchy now bounds the length over \([T,2T]\) by \(C\sqrt{W/m}\). Even with this improvement the scale is at least of order \(b^{3/2}\), already larger than the entire angle range at large size. The estimate leaves the true length free to be much smaller. In particular (2) cannot pick out a prescribed endpoint, control an absolute signed response at a physical width or provide a mass gap. No priority claim.

## Resume here

The proof recovers the bulk degrees of freedom even for slowly growing periodic boxes. To address the remaining problem, control the interaction of the two cuts after eliminating the one-cut terms, or compare the signed responses of two periods before taking an absolute value.
