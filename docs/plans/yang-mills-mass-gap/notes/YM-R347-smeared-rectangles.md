# YM-R347 | Smeared transverse paths and the coverage scale of the maximum norm chart

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson probability with integer periods \(b\le N_i\le2b\), \(W=\prod_i N_i\), probability Haar on each positive link, coupling \(t>0\) and elementary face price \(1-\operatorname{Re}U_p\) in unit quaternions. Put \(L=\log t,\ \delta=\sqrt{L/t}\) for \(t\ge2\). A rectangle below is a straight coordinate rectangle on the periodic lift with each positive integer side at most its own period. Write \(d=|U_{\partial\mathcal R}-1|\) for its chord, and \(R\) for its larger side.

We propose that for each fixed \(A>0\), at sufficiently large \(t\) and
\[
             b_*\le b\le c_A\sqrt{t/\log t}                         \tag{1}
\]
with sufficiently small fixed \(c_A>0\), one event of probability at least \(1-t^{-A}\) gives **simultaneously** for all such rectangles
\[
                d\le C_A\left(R^{2/3}\delta+R^3\delta^3\right).     \tag{2}
\]
For the rectangle bound take \(b_*\) large enough that \(\lceil(2b)^{1/3}\rceil<b\). For chart coverage it also depends on the fixed \(\epsilon,\kappa\) below. The second term in (2) matters at the largest sizes. We do not obtain a uniform perimeter law.

On this event the field is covered by the sixteen wrapping sign translates of the injective chart
\[
 \begin{aligned}
 U_{x,i}&=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
  \sum_x v_{x,i}=0,\qquad D_1^*v=0,\qquad (D_1\xi)_{x,i}=\xi_x-\xi_{x+i},\\
 \max_i N_i|a_i|&<0.55\pi,\qquad b\,{\rm dist}(a,\mathcal C)<\kappa,\qquad
                                          b\|v\|_\infty<\epsilon .
 \end{aligned}                                                       \tag{3}
\]
Use imaginary quaternion coordinates, the set \(\mathcal C\) of collinear tuples including zero, Euclidean link lengths and the fixed small chart constants of YM-R339. When the four based handle angles are already at most \(0.53\pi\), the unshifted chart suffices. Thus the probability error for the handle cutoff in YM-R339 applies in the larger range (1).

Conversely, for these fixed chart constants and all sufficiently large \(b\), including \(b\ge4C_7\) in Section 6, at **every** \(t>0\) the probability of the union \(\mathcal U\) of these sixteen images satisfies
\[
          \boxed{\displaystyle
            \Pr_t(\mathcal U)\le
              \exp\!\left[-c W\exp(-C t/b^2)\right].}              \tag{4}
\]
In particular this probability tends to zero for \(t\le c' b^2\log b\) with \(c'>0\) small enough as \(b\to\infty\). This matches the order of the sufficient scale, up to constants, for this particular maximum norm chart. The obstruction does not rule out different gauges or coordinate domains.

## Labels

**conjectured**. Paper argument using the Gaussian midpoint shifts and rectangle estimate of YM-R338, and the dyadic construction, transverse continuation and deterministic inputs of YM-R339. The conditional obstruction is separate and uses only the one-link Wilson densities. No numerical work, formal replay or claim about a physical mass gap.

## Evidence

### 1. A family of paths with common endpoints

Call the direction of length \(\ell\) time and the transverse length \(r\), with \(R=\max(r,\ell)\). We allow either order of these lengths in the proof. For now assume \(r\) is strictly less than its period. Time length \(\ell\) may equal the time period \(n\). Use the temporal coordinates \(Y_0,\ldots,Y_{n-1},Q,\ Y_n=Q\cdot Y_0\) of YM-R338 Section 1. For the straight transverse path \(H\) from \(x\) to \(y\) the two endpoints are distinct, and \(d=|H(Y_0)-H(Y_\ell)|\).

Put \(D=\lceil R^{1/3}\rceil\). The remaining two transverse directions have periods strictly larger than \(D\) for large \(b_*\), since \(R\le2b\). For \(1\le u,v\le D\), take the following path from \(x\) to \(y\).

* Go \(u\) steps in the first remaining direction and \(v\) in the second.
* Take the \(r\) positive steps parallel to the original path.
* Go back \(v\) steps in the second remaining direction and \(u\) in the first, ending at \(y\).

Denote the ordered product by \(H_{uv}(X)\) and put \(\overline H(X)=D^{-2}\sum_{u,v}H_{uv}(X)\). Each path uses \(q=r+2u+2v\le C R\) distinct underlying positive links. The connectors at the two ends have distinct fixed coordinates in the original path direction, within a connector the axes differ, and the long run uses a different axis again. No individual run goes beyond its period. Across paths the \(r\)-step runs are disjoint from one another, since their ordered pairs of offsets are distinct mod the corresponding periods. Connectors in different paths may overlap. Every path transforms by the same left and right endpoint rotations. Their average need not have unit norm.

Let \(\mathcal E\) be the event on which the estimate in YM-R338 (2) holds for every rectangle in the box, at failure probability at most \(t^{-A}/2\). The list has at most \(C W b^2\le C't^3\) terms under (1), using \(c_A\le1,\ b^2\le t\) for large \(t\). This list includes both orientations, all bases and all periods, in particular every straight subinterval and each displaced connector comparison used below. Thus each chord for lengths \(p,q'\) on \(\mathcal E\) is bounded by \(C_A\sqrt{p q'}\,\delta\). In particular at both endpoint layers \(j=0,\ell\),
\[
       |H(Y_j)-\overline H(Y_j)|
          \le C_A \sqrt{rD}\,\delta\le C'_A R^{2/3}\delta .          \tag{5}
\]
For each path first displace the run by \(u\) and then by \(v\). These two comparisons close ordinary rectangles of sizes \(r\) by \(u\) and \(r\) by \(v\), with the existing connector common to both paths in the second comparison. Unit multiplication preserves the chord. This works at \(Y_n=Q\cdot Y_0\) since both paths have the same endpoints. Reversal or changing the starting corner of a rectangle also preserves its chord.

### 2. Energy and the shifted trace

Fix a signed real coordinate of \(\overline H\). Extend it to a smooth real function \(f\) on all transverse ambient arrays by replacing a positive link \(Z_e\) by \(p(Z_e)=2Z_e/(1+|Z_e|^2)\) and a negative link by \(\overline{p(Z_e)}\), quaternion conjugation. Take the component after averaging the ordered products. Just as in YM-R338 the extension respects every site rotation fixing \(x,y\). We have on the entire ambient space
\[
       \|\nabla f\|^2\le C(r/D^2+D)\le C' R^{1/3},
                  \qquad \|f''\|_{\rm HS}\le C R .                 \tag{6}
\]
Indeed \(|p|\le1\) and all required derivatives through order three are uniformly bounded. For one component of one path each link gradient block has bounded norm. On the disjoint parallel runs the sum of squares for the average is at most \(C D^2 r/D^4\). For the connectors use convexity of squared norm on the average of their full gradient arrays, each of squared norm at most \(C D\). This permits repeated use of identical edges by different paths. On each single path the \(q^2\) Hessian blocks have bounded norm, so the Hilbert–Schmidt estimate follows by the triangle inequality on the average.

For a crossing pair \(X,Y\) define
\[
       B_f(X,Y)=\mathbb E_G
          \left\langle\nabla f\left((X+Y)/2+G/(2\sqrt t)\right),
                                                     X-Y\right\rangle ,
\]
where \(G\) is a standard Gaussian on the transverse ambient space. We claim
\[
 \mathbb E_t\exp\!\left(s\sum_{j<\ell} B_f(Y_j,Y_{j+1})\right)
       \le C(1+t)^3 \exp\!\left(C_1 s^2\ell R^{1/3}/t\right)
                   \qquad (|s|R/t\le c_1).                         \tag{7}
\]
The expectation here is in the temporal coordinates of the original probability, without conditioning on \(\mathcal E\).

**Shifted-trace lemma.** For any smooth real \(f\) on the ambient layer invariant under site rotations off the two distinct endpoints, with \(\|\nabla f\|^2\le G_0\), \(\|f''\|_{\rm HS}\le H_0\) everywhere, the left side of (7) is bounded by
\[
 C(1+t)^3\exp\{C\ell s^2(G_0/t+H_0^2/t^2)\}
                   \quad\text{if } |s|H_0/t\le c .
\]
The argument below retains the two costs separately until substituting \(G_0=C R^{1/3}, H_0=C R\) from (6). Use the same Gaussian factor \(F\) for the unprojected kernel \(K=F^* F\), and the opposite midpoint transformations \(Z\mapsto Z\pm h\nabla f(Z)\) at \(h=s/(2t)\), each acting on functions with the square root of its Jacobian. The perturbations have Lipschitz constant less than \(1/2\) by the stated condition. The maps are invertible by contraction and implement unitary changes by the Jacobian formula. The shifted scalar kernel is positive and its ratio to the original is bounded below by
\[
       \exp\big(s B_f(X,Y)-C s^2 G_0/t-C s^2 H_0^2/t^2\big).
\]
The gradient square gives the first cost and the product of Jacobians \(\sqrt{\det(I-h^2 f''(Z)^2)}\) gives the second. This follows by Jensen at the Gaussian midpoint, bounding \(\log(1-z)\) below by \(-2z\) on the squared Hessian eigenvalues after scaling by \(h^2\). On the other hand the shifted operator factors between two square roots of the original kernel on the subspace invariant under rotations outside \(\{x,y\}\), with a contraction in between by polar decomposition. The only omitted rotations in this comparison are at \(x,y\), independent of the number of paths and of any connector overlaps. The cyclic integral is at most the unshifted one with those two rotations fixed at identity, by Schatten Hölder on the \(2n\) square roots with the closing projection retained. Restoring the two rotations costs at most \(C(1+t)^3\) by the one-site integral estimate of YM-R330. Multiplying the scalar lower bounds inside the cyclic integral proves the lemma. Substitution from (6) and \(R^{5/3}\le C t\) absorb the second cost into the first, giving (7) with the full closing transport also when \(\ell=n\).

### 3. Nonlinear remainder and all simultaneous comparisons

Use (7) and the event \(\mathcal E\) separately. First consider the deterministic crossing error on \(\mathcal E\). For a single path from Section 1, list the oriented quaternions at \(X=Y_j\) and \(Y=Y_{j+1}\) in order as \(X_i,Y_i\), \(1\le i\le q\). These are the link values or their conjugates according to the step direction. Put \(D_i=X_i-Y_i,\ D_*=\sum_i|D_i|\), and
\[
            \Delta=\max_I\left|\prod_{i\in I}X_i-
                                    \prod_{i\in I}Y_i\right|
\]
over all consecutive subintervals of the path. Each single difference is bounded by \(C_A\delta\) from a unit face. Each subinterval is a concatenation of at most five straight pieces. On each piece of length \(p\) the product difference is a width-one chord of length \(p\), including negative runs by reversal and a shift of base. The time transport is the same across each piece, including the last crossing as in YM-R338 (4). Telescoping the product differences and using \(\sum\sqrt p\le\sqrt{5q}\) gives
\[
        D_*\le C_A R\delta,\qquad \Delta\le C_A\sqrt R\,\delta,
                      \qquad \sum_i|D_i|^2\le C_A R\delta^2 .
\]
These are all consequences of the original rectangular list. A separate probability bound for an arbitrary bent loop is unnecessary. Choose \(c_A\) so \(D_*\le1\) since \(R\delta\le2c_A\).

For the signed component \(f_{uv}\) of this one path with the same extension, the ordered product estimate YM-R338 (10) gives
\[
 |B_{f_{uv}}(X,Y)-f_{uv}(X)+f_{uv}(Y)|
        \le C D_*\left(\Delta^2+\sum_i|D_i|^2+q/t\right)
        \le C'_A R^2\delta^3 .                                    \tag{8}
\]
Indeed for the ordered list write \(A_i=(X_i+Y_i)/2\), \(C_I=\prod_I X_i-\prod_I Y_i\), \(L_I=\sum_{j\in I}A_{I_{<j}}D_j A_{I_{>j}}\) with ordered products \(A_J\). The identity \(C_I-L_I=\frac14\sum_{j\in I} C_{I_{<j}}D_j L_{I_{>j}}\) holds for these exact entries. It gives \(\max_I|L_I|\le2\Delta\), hence error \(O(D_*\Delta^2)\). The midpoint derivative adds the factor \(\prod_i(1-|D_i|^2/8)^{-1}=1+O(\sum_i|D_i|^2)\) since \(A_i\cdot D_i=0\). Bounded derivatives of \(p\) through order three give the remaining \(O(qD_*/t)\) by Gaussian Taylor expansion separately at each link and telescoping. On a negative edge quaternion conjugation is a fixed real orthogonal linear map, commutes with \(p\), and sends the corresponding independent Gaussian perturbation to a standard one. The ambient directional derivative in \(X-Y\) transforms to the derivative in the list of \(D_i\)'s by the chain rule. In particular the ordered identity (11) of YM-R338 has the same sign on the difference of the two products. The error from replacing the expected midpoint derivative by its value at the deterministic midpoint sums over \(q\) distinct variables on this one path. No independence between paths is used. Linearity of \(f\mapsto B_f\) and the triangle inequality allow averaging (8). Summing over the crossings gives
\[
   \left|\sum_{j<\ell} B_f(Y_j,Y_{j+1})-
                              (f(Y_0)-f(Y_\ell))\right|
                   \le C_A \ell R^2\delta^3\le C_A R^3\delta^3 .    \tag{9}
\]

Next, in (7) set \(s=\sqrt{t L/(\ell R^{1/3})}\). Then
\[
          s R/t=R^{5/6}\delta/\sqrt\ell\le R\delta\le2 c_A,\qquad
                 s\sqrt{\ell R^{1/3}}\,\delta=L.
\]
Decrease \(c_A\) to fit the condition in (7). The probability that the crossing sum exceeds \(C_2\sqrt{\ell R^{1/3}}\,\delta\) is at most \(C(1+t)^3 t^{C_1-C_2}\). Both signs and all four real components are included by taking eight choices in advance. There are \(O(W b^2)\) candidate placements and lengths for the unsplit rectangles with distinct transverse endpoints. Taking \(C_2\) sufficiently large in terms of \(A\), the total failure probability is at most \(t^{-A}/2\). Intersect with \(\mathcal E\). The quaternion norm is at most twice the largest absolute component, and \(\sqrt{\ell R^{1/3}}\le R^{2/3}\). Thus (5), (9) and the bound on the crossing sums prove (2) for every rectangle with \(r\) strictly less than its period.

If \(r\) is a full period then \(x=y\) and the common connectors could repeat a link. In that case split that run into two positive pieces of lengths \(\lfloor r/2\rfloor,\lceil r/2\rceil\), **keeping the time length fixed**. The two resulting rectangles have distinct transverse endpoints separately and belong to the preceding list. Their oriented boundaries, with one moved to a common base by conjugation, give the original boundary by cancellation along the internal time run. Equivalently compare the ordered products of the two transverse pieces at the two time layers and telescope. This works with \(Y_n=Q\cdot Y_0\) when both sides wind, irrespective of which of the two lengths is larger after the split. The two values of \(\max(r',\ell)\) are at most the original \(R\), so the sum of their bounds costs at most twice the right-hand side of (2). This completes the simultaneous estimate.

### 4. Summable errors in the periodic frame

For the deterministic argument enlarge the constant in (2) into the single parameter \(\eta=C_A\delta\). Since \(R\le2b,\ b\delta\le c_A\le1\), we have \(R^3\delta^3=(\delta R^2/b)bR\delta^2\le 2c_A^2\delta R^2/b\), so the bound implies
\[
             d\le\eta\big(R^{2/3}+R^2/b\big).                      \tag{10}
\]
First fix the constants in the probability bounds independently of \(c_A\le1\), then shrink \(c_A\) to make \(b\eta\) sufficiently small. As in YM-R339 assume initially the based handles \(H_i\) have angles at most \(0.53\pi\). Put \(a_i^0=N_i^{-1}\log H_i,\ A_i^0=e^{a_i^0}\). At two full periods (10) gives \(|H_iH_j-H_jH_i|\le C b\eta\). The sinc and longest-vector estimates of YM-R339 (4) give
\[
   |a_i^0\times a_j^0|\le C\eta/b,\qquad
                     b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\eta}.
\]
The constant field \(A^0\) has rectangle chords at most \(C\eta R^2/b\). Hence for either field each exchange of two perpendicular runs of lengths at most \(C R\), each within its own period, costs at most \(C'\eta(R^{2/3}+R^2/b)\).

Use the nested grids of YM-R339 Section 2 with coordinates \(\lfloor j N_i/2^k\rfloor\), removing repetitions. Write
\[
 K=\lceil\log_2(2b)\rceil,\qquad
 R_k=2b/2^k,\qquad \phi_k=R_k^{-1/3}+R_k/b,\qquad 0\le k<K.
\]
At the \(k\)-th refinement the positive parent and child lengths are between \(c R_k\) and \(C R_k\). Indeed before rounding the lengths at the two levels are in \([R_k/4,R_k]\) by \(N_i\in[b,2b]\). A positive rounded gap differs by less than one and is at least one. Repetitions occur only when the mesh is below one and the distinct gaps are one. Thus for \(R_k\ge8\) the lower bound is \(R_k/8\), and for \(R_k<8\) positivity suffices. In particular every exchange in YM-R339 Section 3 costs at most \(C\eta R_k\phi_k\). For clarity, \(d_k\) there is the maximum discrepancy per unit length between the coarse link in the chosen frame and the constant link. The initial value is \(d_0=0\). Each child frame is the unit normalization of the multilinear weighted sum over the sixteen lifted parent corners of
\[
             A_{v,z}^{-1}P_v U_{v,z},
\]
where \(P_v\) is the corner frame, \(z\) the new point and both transports use ordered paths. In a paired difference along axis \(i\) the loss is at most \(m_i d_k+C\eta R_k\phi_k\), with \(m_i\) the parent length in that axis. Across a child edge of length \(h\) its weight change is exactly \(h/m_i\) times the transverse interpolation weight. The normalization costs at most the reciprocal of one minus a constant times the squared maximum corner difference. As in YM-R339 (5)–(7), these estimates give
\[
      d_{k+1}\le\frac{d_k+C_3\eta\phi_k}
                          {1-C_4 R_k^2(d_k+\eta\phi_k)^2}           \tag{11}
\]
when the denominator loss is at most \(1/2\). The paired calculation also applies with nonsplitting intervals and repeated vertex residues.

The sum \(\sum_{k<K}\phi_k\) is bounded by an absolute \(C_5\), since \(R_k\) runs down a geometric sequence to a value between one and two. Also \(\sum_{k<K} R_k^2\le C b^2\). Put \(A_0=2 C_3 C_5\). Under the bound \(d_j\le A_0\eta\) through step \(k\), the sum of all denominator losses through that step is at most \(C_6 b^2\eta^2\), with \(C_6\) depending only on the absolute constants. Take \(b\eta\) small enough to make this at most \(1/4\). The product of the inverse denominators is at most \(e^{1/2}<2\), since \(-\log(1-z)\le2z\) for \(0\le z\le1/2\). Iterating (11) from zero gives \(d_{k+1}\le 2 C_3 C_5\eta\), closing the induction. At unit edges this yields a periodic frame with
\[
           P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}}A_i^0,\qquad
                       \|u\|_\infty\le C\eta,\qquad P_0=1 .         \tag{12}
\]
The summability of the errors per unit length removes the factor \(\log(2b)\) from the earlier frame estimate.

### 5. A transverse representative on the same scale

Continue along \(e^{\sigma u_e}A_i^0,\ 0\le\sigma\le1\), as in YM-R339 Section 4. Up to a first possible exit through the angle or maximum norm bound, the counting estimate on the mean-zero gauge derivative gives
\[
                 |a-a^0|\le C\eta,\qquad
                                  \|v\|_2\le C\sqrt W\,\eta .
\]
The angle and scaled collinear distance thus stay strictly inside (3) by choosing \(b\eta\) small. For every rectangle of sides at most \(R\le b\), the ordinary additive circulation satisfies
\[
                      |\oint v|\le C\big(\eta R^{2/3}+R^2/b^2\big).
                                                                    \tag{13}
\]
Indeed the endpoints in (12) have the original chord bound (10), and \(\eta/b\le b^{-2}\). Replacing an ordered product of at most \(4R\) unit links within \(C/b\) of identity by its additive linearization costs \(O(R^2/b^2)\) as in YM-R339 (10). The constants sum to zero around the rectangle. The linear circulation of \(\sigma u\) equals \(\sigma\oint u\), which bounds the chord along the whole prescribed path. Gauge invariance gives that same chord for \(v,a\) on the path, and linearization again proves (13). This does not assume (2) for a changed probability.

For the ordinary forward curl \(d_{\rm ext}\) on link arrays and positive scalar Laplacian \(\Delta_{\rm lat}\) the constraint in (3) implies \(d_{\rm ext}^*d_{\rm ext}v=\Delta_{\rm lat}v\). The plane prefix sums of each curl component satisfy (13). The one-dimensional heat rows have mass one and first-difference norm in \(\ell^1\) bounded by \(C(1+s)^{-1/2}\), as shown by the Poisson shift in YM-R339 Section 5. For \(1\le s\le b^2/16\), take intervals of lengths between \(\lfloor\sqrt s\rfloor\) and twice that integer. Summation by parts on those intervals expresses the heat row as a sum of prefix indicators with total absolute coefficient \(O(s^{-1/2})\). Apply this in both directions of the plane and (13) with \(R\le 2\sqrt s\), then sum the other two heat rows as probabilities. This gives
\[
 \begin{aligned}
 \|e^{-s\Delta_{\rm lat}}d_{\rm ext}v\|_\infty
           &\le C\big(\eta(1+s)^{-2/3}+b^{-2}\big),\\
 \|d_{\rm ext}^* e^{-s\Delta_{\rm lat}}d_{\rm ext}v\|_\infty
          &\le C\big(\eta(1+s)^{-7/6}+b^{-2}(1+s)^{-1/2}\big).
 \end{aligned}
\]
For \(s\le1\) use the unit faces, and for the second bound split the time in half and apply one heat difference. Integrate the second estimate through \((\rho b)^2\) with \(0<\rho\le1/4,\ \rho b\ge1\). The exponent \(7/6>1\) is integrable. For the remaining heat term the row second norm is at most \(C(\rho b)^{-2}\) by the Fourier estimate in YM-R339 (12). Thus
\[
             \|v\|_\infty\le C\rho^{-2}\eta+C\eta+C\rho/b .
\]
With probability constants fixed in terms of \(A\), choose \(\rho\) small in terms of \(\epsilon\), shrink \(c_A\) for \(b\eta\) small in terms of \(\rho,\epsilon,\kappa\), then take \(b_*\) large with \(\rho b_*\ge1\) and finally \(t\) large, giving \(b\|v\|_\infty\le\epsilon/2\). This precludes an exit and the finite-dimensional flow reaches one by the same strict margins as in YM-R339. Undo the frame and pin the gauge. The injectivity in YM-R325 is a deterministic statement on this domain, unchanged by (1).

For general handles choose the wrapping signs so the four angles are at most \(\pi/2\). All rectangle chords on the periodic lift remain the same because their net winding is zero. This proves the claimed coverage. If \(w\) is the product of handle cutoffs of YM-R162 Section 1, then \(w>0\) already puts all the angles below \(0.53\pi\). The missing contribution to \(16\int w F\,d\Pr_t\) on the unshifted image is bounded by \(16t^{-A}\sup|F|\) for every bounded \(F\).

### 6. A direct obstruction to a wider maximum norm chart

Every field in (3) has
\[
          \max_p|U_p-1|\le 4\epsilon/b+C/b^2\le C_7/b=:\zeta .
\]
In fact replace each of the four links in a given face by its constant \(e^{a_i}\) or inverse after removing the gauge. Each change costs at most \(\epsilon/b\). The constant commutator has chord at most \(2|a_i||a_j|\le C/b^2\). Every wrapping sign translate has exactly the same face prices. The bound by \(\zeta\) thus holds on the union \(\mathcal U\).

We use a one-link estimate on \(S^3\) with probability Haar. For any density proportional to \(e^{\lambda z\cdot q}\) with \(z\) a fixed unit vector and \(\lambda\ge0\), every chord ball of radius \(0<\zeta\le1/4\) has complement probability at least
\[
                          c\exp(-C\lambda\zeta^2).                  \tag{14}
\]
The ball with largest probability can be taken at \(z\). It has the same Haar volume as any other ball, and its density values are at least the values outside it. At the mode the ball has angular radius \(2\arcsin(\zeta/2)\le2\zeta\). Write \(w_0=(1+\lambda)^{-1/2}\). After removing the factor \(e^\lambda\), the total integral is at most \(C w_0^3\) by the radial density proportional to \(\sin^2 r\) and \(1-\cos r\ge c r^2\) on \([0,\pi]\). In the annulus \(2\zeta+w_0/4\le r\le2\zeta+w_0/2\) we have \(r\le1\), Haar volume at least \(c w_0^3\), and \(e^{-\lambda(1-\cos r)}\ge c e^{-C\lambda\zeta^2}\) using \(\lambda w_0^2\le1\). This proves (14), including \(\lambda=0\).

Select positive direction-one links at all first coordinates and transverse coordinates in
\[
                    \{0,2,\ldots,2\lfloor N_i/2\rfloor-2\}
                                      \quad(i=2,3,4).
\]
There are at least \(cW\) such links. In each transverse cycle no two chosen coordinate values are adjacent, including the closing edge for odd lengths. A face has at most two direction-one links, and if two then their starting sites differ by a transverse step. Thus no face contains more than one selected link. Condition on all other links. The selected variables are independent and each has a density proportional to \(e^{t h\cdot q}\) with \(|h|\le6\), since the six incident prices involve it linearly in the real quaternion coordinates.

For each selected link take its positively based face with direction two. Having chord at most \(\zeta\) imposes a fixed chord cap on that link given the exterior. All other entries of the face are among the conditioned links. By (14), each cap has conditional probability at most \(1-c e^{-C t/b^2}\) for large \(b\). Multiplying these upper bounds and removing the conditioning gives (4). For \(t\le c' b^2\log b\) with \(C c'<4\), the exponent in (4) tends to minus infinity since \(W\ge b^4\). The obstruction uses no comparison between probabilities at different bare couplings.

## Not done / not checked

GAP: Independent checks of the shifted trace for the averaged path, the deterministic remainder on the common event, and the two summability estimates are needed. The conditional lower bound on a bad face concerns the support restriction of the particular chart. A small density of such faces or a chart using weaker norms may behave differently. Neither the coverage nor the obstruction gives a physical pressure estimate, continuum construction or mass-gap theorem by itself.

## Resume here

Audit the disjointness used only for the parallel runs in (6), the five-piece bound before (8), the full-period split after (9) and the no-loss coefficient in (11). Then check the different quantifiers in (1) and (4). Any larger range would have to address local exceptions or change the norm controlling the chart.
