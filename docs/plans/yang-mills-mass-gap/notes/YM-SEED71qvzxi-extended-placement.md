# YM-SEED71qvzxi. Placement beyond two thirds by local frames and low-frequency products

## Result

Use the ordinary isotropic fundamental SU(2) Wilson law on four integer periods \(b\le N_i\le 2b\), with unit quaternions, product probability Haar and action \(t\sum_f(1-\operatorname{Re}U_f)\). Fix \(0<\epsilon<1/12\) and a polynomial failure exponent \(P>0\). Put
\[
 \begin{gathered}
 L=\log t,\qquad \lambda=t^{-1/2},\qquad \tau=\lambda\sqrt L,\qquad
 t^{2/3}/L^2\le b\le t^{3/4-\epsilon},\\
 r=t^{1/2-\epsilon/4}/b,\qquad s_0=r^2,\qquad
 b'=\lfloor b/4\rfloor,\qquad s_{b'}=2\lceil 3b'/4\rceil .
 \end{gathered}                                                    \tag{1}
\]
Assume the smaller-width premise of R404 (14) at this same t. For a transverse triple B, product \(V_B\) and the fully projected transfer \(T_B\), this is
\[
 z_B(j)=\log\operatorname{Tr}(T_B/\|T_B\|)^j
       \le L^2 V_B/(b')^3\qquad (j,B_i\ge s_{b'}).                 \tag{2}
\]
Only \(B_i\in[b,2b]\) and \(j\ge b/2\) will be used. Under the source assumptions below, for all sufficiently large t, the original Wilson law gives the following placement with failure at most \(t^{-P}\). After one of the sixteen wrapping-sign operations there is a periodic representation
\[
 \begin{split}
 U'_{x,i}&=g_x e^{v_{x,i}} e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
       \qquad d^*v=0,\quad \sum_x v_{x,i}=0,\\
 \max_i N_i|a_i|&\le .54\pi,\qquad b\,\operatorname{dist}(a,\mathcal C)=o(1),\\
 \|v\|_\infty&\le C L\tau,\qquad
                   \|C_r v\|_\infty\le C L\tau r .
 \end{split}                                                       \tag{3}
\]
Here \(\mathcal C\) is the cone of collinear angular tuples, \(d\) the ordinary first difference and \(C_s\) the smooth scalar cutoff of R379 (8), equal to one through \(\rho=2s\), zero from \(4s\) on, with \(\rho^2=\sum_i|1-e^{\mathrm i p_i}|^2\). Constants may depend on the fixed exponents and source constants. Section 5 converts (3) to the augmented and sharp chart interiors.

## Labels

**Conjectured** pending independent review. **Source-claims** for the R374 small-torus input with its own pressure and R351 chart hypotheses, the R330 and R350 crossing estimates, the deterministic R379 grid and the R379–380 differential estimates. This is the placement part of a proposed larger induction. It supplies neither the needed integrated low curvature nor the smaller-width premise.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 19c482e7f "$N" | grep -E '/YM-R(330-|350-|351-|355-|373-|374-|379-|380-|404-)'
~~~

The changes to R404 §§4–5 are the detour scale, the jump threshold, a product-to-sum bound on short runs, the angular frame in the small test and the treatment of products in the moving frame. Useful uniform consequences of (1) are
\[
 \begin{split}
 t^{-1/4+3\epsilon/4}\le r&\le t^{-1/6-\epsilon/4}L^2,\qquad
        b r^3\ge t^{5\epsilon/4},\qquad 1/b\le\lambda,\\
        L^k\tau/r^2&=o(1),\qquad L^k b\tau r=o(1)
                                  \quad\text{for every fixed }k .
 \end{split}                                                       \tag{4}
\]
Every probabilistic assertion below allows arbitrarily large **fixed** polynomial success powers. Increase these first to pay all polynomial unions, then choose the small cube constant for R374. There are at most \(16t^3\) sites.

### 1. A rectangle bound with variable detour width

Take a small even \(m_0=2\lfloor c\sqrt t/2\rfloor\) as in R380 §1, with fixed c sufficiently small. We prove simultaneously on all straight coordinate rectangles in the lift with each side no longer than its period, n the larger side,
\[
              |U_{\partial\mathcal R}-1|
                          \le C\tau(\sqrt n+n r/L).                \tag{5}
\]
R374 (4) gives \(C\tau\sqrt n\) for \(n\le m_0\). Its size condition \(N_i\ge4m_0\) holds by (1).

Take \(n\ge m_0\). Choose one side as time, with period N. Divide its run into at most three positive pieces of lengths \(\ell\le\lfloor N/2\rfloor\). Divide a full transverse run into two to separate its endpoints. Products of the small boundaries, conjugated to cancel shared edges, pay the original chord by the triangle inequality. For any piece let p be its transverse length. Retain the original n in all the bounds. Trivialize the \(\ell\) temporal crossings, so the piece chord is the norm of the difference of the two straight transverse transports. We first compare the transports averaged over the detours in R404 §4.1 with
\[
                              D_*=\lceil\sqrt n\rceil .
\]
In particular \(2D_*<m_0\) and both unused transverse periods exceed \(2D_*\). Use a uniform offset \((u_1,u_2)\in\{1,\ldots,D_*\}^2\) in the other two transverse directions. Its monotone connector at step j has first coordinate \(\lfloor j u_1/(u_1+u_2)\rfloor\) and second coordinate j minus the first. Run p steps in parallel, then use the translated reverse connector. The links of each path are distinct, including across the two connectors since \(p\) is strictly shorter than its period.

For a real component f of this average use the ambient extension \(z\mapsto 2z/(1+|z|^2)\) on each entry, followed by conjugation for reversed links. As in R404 (15),
\[
              \sup|\nabla f|^2\le C L,\qquad
                          \sup\|f''\|_{\rm HS}^2\le C n .
\]
Indeed the maximum load of a connector link at positive depth j is \(C/j\) by counting the offsets at each fixed \(u_1+u_2\). The total at that depth is at most one per connector. The parallel loads cost \(p/D_*^2\) in squared sum. The second derivative uses the expected square of the intersection size of two independent paths, at most \(C(D_*^2+p^2/D_*^2)\) since the parallel runs coincide only at equal offsets.

For an aligned single crossing \(X,Y\), take the Gaussian midpoint directional derivative
\[
 B_f(X,Y)=E_G\langle\nabla f((X+Y)/2+G/(2\sqrt t)),X-Y\rangle
\]
with standard ambient normal G. R350 (2) at \(\pm\sqrt t\) gives \(|B_f|\le C\lambda L\) except with the prescribed small probability. Its proof in R350 §1 only requires \(\sup\|f''\|_{\rm HS}/\sqrt t\le1\) here, which follows from \(n/t=o(1)\). The shorter width restriction of R350 for its final fifth moment is unnecessary for this one-crossing estimate.


Give each connector step weight \(D_*\) and each parallel step weight one. For every interval I in a path, the difference of the ordered X and Y products has norm at most \(C\tau\sqrt{w_I}\) with \(w_I\) its total weight. R330 (3) gives this for a straight run and \(C\tau\) for each single link. Telescope the at most \(4D_*\) connector steps and use \(k\le 2\sqrt{kD_*}\) for their number k. The total weight per path is \(O(n)\).

Apply the two ordered midpoint identities of R404 §4.2 or R355 §2. On splitting an interval into halves, the mean-product error from the product of entrywise midpoints adds the two child errors with multipliers of norm at most one, plus one quarter of the ordered product of the two child differences. Its size is at most \(C w_I\tau^2 L\) by summing over levels. The error of the product difference from its first variation at the midpoints similarly adds the child errors and products of one child difference with the opposite mean error. This costs \(C w_I^{3/2}\tau^3L^2\), since the sum of \(3/2\) powers of weights at each depth is at most \(w_I^{3/2}\). The first variation has size at most \(C\tau\sqrt{w_I}\) since \(n\tau^2L^2=o(1)\). At a single midpoint the Gaussian-smoothed extension is a radial multiplier \(1+O(\tau^2)\) times the midpoint. Its derivative on the difference equals this multiplier times the difference by orthogonality. Independently smoothing the distinct links changes the variation by a relative factor \(1+O(n\tau^2)\) on each path. This proves
\[
            |f(X)-f(Y)|\le d_n=C(\lambda+n^{3/2}\lambda^3)L^4       \tag{6}
\]
on all the required crossings with the prescribed failure budget. In particular \(d_n=o(1)\). We have retained the second term even for \(n>t^{2/3}\).

For completeness keep the original denominator when propagating (6). With \(K_0,T,\Lambda\) the aligned step, projected transfer and top eigenvalue of R404 §4.3, the law on this arc is proportional to
\(T^{N-\ell}(Y_\ell,Y_0)\prod_{j<\ell}K_0(Y_j,Y_{j+1})\).
Delete the pairs violating (6) from \(K_0/\Lambda\). The result is a self-adjoint contraction H by absolute domination, since the top positive mode of \(K_0\) survives projection. Between f bins separated by \(q/2>0\), all powers of H of degree below \(q/(2d_n)\) vanish there. With \(S_\ell\) a sum of independent fair signs and \(\mathcal T_j\) the Chebyshev polynomial, \(H^\ell=E\mathcal T_{|S_\ell|}(H)\) by scalar calculus. The restricted operator norm is at most \(2e^{-q^2/(8\ell d_n^2)}\). Bound the positive closing kernel pointwise by the geometric mean of its diagonals, whose integral is \(\operatorname{Tr}T^{N-\ell}\). Thus the undeleted probability in this pair of bins is at most
\[
                 2\exp\big(z_B(N-\ell)-z_B(N)-q^2/(8\ell d_n^2)\big).
\]
Here \(N-\ell\ge b/2\), so (2) bounds the positive term by \(C L^2\). Use bins of width at most \(d_n\) and \(q=C' d_n L\sqrt n\ge4d_n\) for large t. The bound summed over the polynomial lists is smaller than every fixed inverse power for sufficiently large \(C'\). The actual probability of any deleted crossing was paid before applying this operator estimate. The resulting displacement divided by \(\tau n\) costs
\[
              C L^{9/2}(n^{-1/2}+n/t)=o(r/L)
\]
uniformly by \(m_0\lesssim n\le2b\) and (4).

Finally sort each connector as in R404 §4.4. At each binary merge sort two monotone runs by a rectangle exchange. The sum of square roots of lengths over all levels is \(O(D_*)\), by Cauchy at each depth and geometric summation. Each rectangle fits the short estimate. Sliding the parallel run to its original position costs two further rectangles, subdivided on their long side into lengths at most \(m_0\). The straightening charge divided by \(\tau n\) is at most
\[
                 C(D_*/n+m_0^{-1/2})=O(t^{-1/4})=o(r/L).
\]
These gauge-invariant comparisons apply on both endpoint layers. This proves (5) after the bounded subdivision of the original rectangle. The choice \(D_*\asymp\sqrt n\) is important at \(n\asymp m_0\).

### 2. The grid and conversion of short products to sums

Use wrapping signs, the based angular tuple \(a^0\), \(A_i^0=e^{a_i^0}\), and the periodic grid of R379 §§1–2. The maximum handle angle is at most \(.53\pi\). By (5) on both full periods the normalized handle commutator obeys
\[
 \gamma=b^{-1}\max_{i<j}|H_i H_j-H_j H_i|
             \le C\tau(b^{-1/2}+r/L),\qquad b\gamma=o(1).
\]
Then \(b\,\operatorname{dist}(a^0,\mathcal C)=o(1)\) by R379 (4). The constant-field rectangle bound \(C n^2\gamma/b\) obeys (5) too. On grid scales \(R_k=2b/2^k\), the discrepancy per length is at most \(C\tau(R_k^{-1/2}+r)\) by R404 (20). The numerator increments are \(C\tau(R_k^{-1/2}+r/L)\), and the summed denominator losses cost \(C\tau^2(b+b^2r^2)=o(1)\). This uses \(O(L)\) refinements.

Write the framed field as \(e^{u_{x,i}} A_i^0\). For \(1\le n\le n_0=\lceil1/s_0\rceil=o(m_0)\), the nested corner argument of R380 (5) gives, on every straight run in direction i,
\[
    \left|\left(\prod_{j=0}^{n-1} e^{u_{x+ji,i}}A_i^0\right)
                               (A_i^0)^{-n}-1\right|\le C\tau\sqrt n .
                                                                    \tag{7}
\]
Here \(x+ji\) denotes the site j steps along direction i. Indeed on all scales \(R_k\le C n_0\), \(r\le C R_k^{-1/2}\), so a bounded number of child edges or run exchanges at that scale costs \(C\tau\sqrt{R_k}\). Summing over the finer scales starting at the scale of the run proves (7), including on subintervals. In particular \(\|u\|_\infty\le C\tau\) in principal logarithms.

We avoid the \(n^2\tau^2\) linearization loss. Put \(q_j=\operatorname{Ad}((A_i^0)^j)u_{x+ji,i}\). For each subinterval I let \(E_I=\prod_{j\in I}e^{q_j}-1\). The bound \(|E_I|\le C\tau\sqrt{|I|}\) follows from (7) by a constant conjugation. For consecutive children \(J,K\), \(E_I=E_J+E_K+E_J E_K\). Split successively in halves. Each depth costs \(C\tau^2 n\) from the last product, and the singleton errors from \(e^{q_j}-1-q_j\) cost the same in total. Thus
\[
       \left|E_I-\sum_{j\in I}q_j\right|\le C\tau^2 |I| L .
\]
This is \(o(\tau\sqrt{|I|})\) uniformly since \(L\tau/r=o(1)\). Undo the deterministic rotations by partial summation on the vector sequence \(q_j\). Their total variation is \(O(n/b)\) and all twisted partial sums cost \(C\tau\sqrt n\). Consequently
\[
 \left|\sum_{j=0}^{n-1}u_{x+ji,i}\right|\le C\tau\sqrt n,\qquad
 \|C_s u\|_\infty\le C\tau\sqrt s\quad(s_0\le s\le 6r).             \tag{8}
\]
For the second estimate apply the R379 (10) line summation to blocks of length \(\lceil 1/s\rceil\). The summed first differences and sampled endpoint weights of the convolution kernel cost \(Cs\), and the partial sums cost \(C\tau/\sqrt{s}\).


### 3. Local transverse test in an angular frame

Write \(\Pi\) for the ordinary mean-zero co-closed projection on link arrays and \(K=(C_r-C_{s_0})\Pi\). We prove
\[
                              \|K u\|_\infty\le C\tau r .           \tag{9}
\]
Decompose K into a sum of \(K_s=(C_{s'}-C_s)\Pi\), doubling from \(s_0\) with \(s'=\min(2s,r)\). These frequencies lie in \(2s\le\rho\le8s\). With \(\operatorname{dist}\) the periodic distance, R379 (8)–(10) and R380 §3 give for each fixed positive integer J
\[
 |K_s(y)|+s^{-1}|\nabla K_s(y)|\le
 C_J s^4(1+s\operatorname{dist}(y,0))^{-J-6},\quad
 \|K\|_1\le C L,\quad
 \sum_y |K(y)|\operatorname{dist}(y,0)^\alpha
       \le C_\alpha s_0^{-\alpha}\quad(\alpha=1/2,1).
                                                                    \tag{10}
\]
The shell estimates use smooth symbols away from zero, with derivatives of order j bounded by \(C_j s^{-j}\), and \(m_0s_0\to\infty\).

In each lifted cube of side \(m_0\) centered at x require the existence of a local frame with transformed internal links \(e^{B_{y,i}}\), including the tangential boundary links. Require

* \(\|B\|_\infty\le C\tau\) and the K row at x on these B entries bounded by \(C\tau r\),
* for every internal straight run of length \(q\le n_0\) the product in this same frame within \(C\tau\sqrt q\) of the identity.

The failure indicator is measurable by compact projection of the good set. The test is gauge invariant and unaffected by wrapping signs by the lifted-cube argument of R380 §3. We check R374 (2) for \(t^A\) times this indicator, with A large enough for the specified failure exponent and all sites. Work on any reflected placement on the small torus \((2m_0)^4\) at fixed angular tuple \(a'\), with \(z=t S_{a'}(0)\). When \(z\ge128 A L\), the moment bound follows from \(t^A\le e^{z/128}\).

Otherwise write each positively traversed cube link in the comparison chart as \(e^{v'_e}A_i'\), with the deterministic constants \(A_i'\) possibly inverted for reversed axes. In that case the variable is the corresponding signed orthogonal transform of the small-chart entry, since \((e^v A)^{-1}=e^{-\operatorname{Ad}(A^{-1})v}A^{-1}\). The constant action formula of R374 §5 implies
\[
               \max_{ij}|A_i'A_j'-A_j'A_i'|\le C_A\tau/m_0^2 .
\]
Use local coordinates from a lower corner and set \(Q_y=\prod_{i=1}^4(A_i')^{y_i}\) in fixed order. These local site matrices need no periodic extension. Commuting one factor past at most \(4m_0\) others gives
\[
                   |Q_y A_i' Q_{y+i}^{-1}-1|\le C_A\tau/m_0 .
\]
On the event of entrywise size \(C\tau\) in the small chart the principal logarithms in this frame thus satisfy
\[
      B_{y,i}=\operatorname{Ad}(Q_y)v'_e+O_A(\tau/m_0).
\]
Indeed at zero deterministic error the identity is exact, and the principal logarithm is uniformly Lipschitz near one. The remainder costs \(O_A(L\tau/m_0)=o(\tau r)\) in the row.

For each shell of K of radius s, the coefficients testing the random entries here differ from R380 §3 only by restriction, permutation and deterministic orthogonal rotations of each entry. Their first norm is at most C and second norm at most \(C s^2\). The inverse-Laplacian norm squared on the small torus is at most \(Cs^2\) by the split at s in R380 (11), since \(m_0 s_0\to\infty\). Summing square roots over shells gives \(Cr\). Thus R380 (10) at this fixed angle pays both the entrywise and linear tests, with failure at most \(t^{-32 A-3}\) by choosing constants large. The unrotated small-chart straight products on a run of length \(q\le n_0\) differ from \((A_i')^q\) by at most \(C\tau\sqrt q\) with the same polynomial success after all unions. This is the straight-line concentration and bias calculation in R374 §5 before its rectangle comparison, valid through \(m_0\), also by reversing runs. After applying \(Q_y\) at the two endpoints the deterministic discrepancy costs \(C_A q\tau/m_0\le C_A\tau\sqrt q\). This verifies the extra product tests in the same local frame. R374 (2)–(3) now applies. Take the polynomial union over all centers on the original torus.

On this joint event let \(k_y\) be the relative frame of the grid to the local test, so
\[
                    e^{u_{y,i}} A_i^0=k_y e^{B_{y,i}}k_{y+i}^{-1}.
\]
For a straight segment of length \(q\le n_0\), (7) and the new local product test imply a difference of k values of at most \(C(\tau\sqrt q+q/b)\). Break longer coordinate runs into such pieces and use at most four directions inside the cube. With \(d_y=\operatorname{dist}(y,x)\),
\[
        |k_y-k_x|\le C\big[\tau(\sqrt{d_y}+d_y r)+d_y/b\big].
\]
In particular nearest-neighbor differences cost \(C\tau\). As in R380 (12) take \(\xi_y=\operatorname{Im}(k_y k_x^{-1})\) and \((d\xi)_{y,i}=\xi_y-\xi_{y+i}\). On each internal link one obtains
\[
 u_{y,i}+a_i^0=(d\xi)_{y,i}+\operatorname{Ad}(k_x)B_{y,i}
       +O\!\left(\tau^2(1+\sqrt{d_y}+d_y r)+\tau d_y/b\right).
\]
Indeed replacing \(k_{y+i}^{-1}\) by \(k_x^{-1}\) in the product with \(k_y-k_{y+i}\) costs the nearest-neighbor bound times the relative-frame estimate, and the B term has the same cost. Apply the row K at x. The summed remainder is at most
\[
             C\tau^2(L+1/r)+C\tau/(b r^2)=o(\tau r)
\]
by (4).

Here are the boundary terms explicitly. Put \(\eta_y=\xi_y+\sum_i(y_i-x_i)a_i^0\), so that \(d\eta=d\xi-a^0\) on internal links. Each \(K_s d=0\) on the torus. Restricting to internal links and summing by parts, only \(O(m_0^3)\) vertices on the cube boundary remain, each at distance at least \(m_0/3\). Their total charge is at most
\[
 C_J s(m_0s)^{-J}\big[\tau(\sqrt{m_0}+m_0r)+m_0/b\big].
\]
After summation this is \(O_J(\tau r (m_0s_0)^{2-J})\), since \(m_0 s_0 b\tau r\gtrsim\sqrt L\, b r^3\to\infty\).

The u terms omitted from the cube lie along rows in the direction of their own links, on intervals of the complement anchored at distance at least \(m_0/3\). Partition each interval into blocks of length \(\lceil1/s\rceil\) allowing a final short block. In a ball of radius D around x, \(O((1+sD)(1+D)^3)\) block endpoints occur, since each line has at most two intervals in the cut torus. Thus (10) on dyadic annuli from \(m_0/3\) bounds the sum of the absolute endpoint weights and all within-block first differences by \(C_J s(m_0s)^{-J}\). Multiply by \(C\tau/\sqrt s\) via (8) and partial summation. The sum of these omitted charges is \(O_J(\tau r (m_0s_0)^{-J})\). Taking, for instance, \(J=4\) proves (9). This proof uses a fixed number of derivatives of the smooth cutoff.


### 4. Products in the moving frame

Prescribe \(e^{\sigma u_{x,i}}A_i^0=G_x e^{v_{x,i}}A_i G_{x+i}^{-1}\) with \(A_i=e^{a_i}\), starting at \(G=1,v=0,a=a^0\). Use R380 (14), with the mean-zero gauge velocity \(\xi_g=G^{-1}\dot G\), slice velocity \(w=\dot v\), and angle velocity \(h=\dot a\). Thus
\[
  Y_{x,i}=\operatorname{Ad}(G_x^{-1})u_{x,i}
          =M_0(a)(\xi_g,w,h)_{x,i}+N_{x,i},\qquad
  M_0(a)(\xi_g,w,h)_{x,i}
       =(\xi_g)_x-\operatorname{Ad}(A_i)(\xi_g)_{x+i}+w_{x,i}+L_{a_i}h_i .
\]
Here \(L_a\) is the right-trivialized exponential differential and N the nonlinear remainder. Until possible first exit assume the angular cap and
\[
       V=\|v\|_\infty<K_0 L\tau,\qquad
              V_r+|a-a^0|<K_0 L\tau r,\qquad V_r=\|C_r v\|_\infty .
                                                                    \tag{11}
\]
We need the prescribed-source bounds
\[
           \|C_{s_0}Y\|_\infty+\|K Y\|_\infty\le C\tau r .          \tag{12}
\]
The constant here can be independent of the fixed bootstrap constant \(K_0\) once t is sufficiently large depending on it.

For \(R_x=\operatorname{Ad}(G_x^{-1})\), the endpoint identity gives
\[
 R_{x+i}=\operatorname{Ad}(A_i^{-1})\operatorname{Ad}(e^{-v_{x,i}})
           R_x\operatorname{Ad}(e^{\sigma u_{x,i}})\operatorname{Ad}(A_i^0).
\]
Thus \(\|\nabla R\|_\infty\le C_{K_0} L\tau\). Put \(R_l=C_r R\). The first moment bound of R379 (8) gives
\(\|R-R_l\|_\infty\le C_{K_0} L\tau/r\).
We claim
\[
 \|\nabla R_l\|_\infty\le
    C_{K_0}\left[b^{-1}+\tau\sqrt r+L\tau r+L^2\tau^2/r\right].
                                                                    \tag{13}
\]
Indeed the difference equation above has angle terms bounded by \(C/b\). Its first-order terms in the other variables are \(-\operatorname{ad}(v_{x,i})R_x\) and \(R_x\operatorname{ad}(\sigma u_{x,i})\), up to the two constant angular multipliers. Quadratic remainders cost \(C_{K_0}L^2\tau^2\). Applying \(C_r\), commute the site rotation through each linear term at cost \(C_{K_0}L^2\tau^2/r\) by the first moment. Use (8) for u and (11) for v. This proves (13).

Let \(J=C_{s_0}\) or \(K\). In \(J(Ru)\) replacing R by \(R_l\) costs at most \(C_{K_0}L^2\tau^2/r=o(\tau r)\). The low output and the multiplier \(R_l\) both have support through \(4r\), so
\[
             J(R_l u)=J(R_l C_{6r}u),\qquad
                              J C_{6r}u=J u .
\]
This follows directly from the triangle inequality for the vector of circular chords under frequency addition, also across the periodic seam. Move \(R_l\) through J. Both operators J act trivially on the color index and have first distance moment \(O(1/s_0)\). The commutator error is bounded by
\[
 C_{K_0}\frac{\tau\sqrt r}{r^2}
                 \left[b^{-1}+\tau\sqrt r+L\tau r+L^2\tau^2/r\right]
                                                      =o(\tau r).
\]
Indeed \(br^{5/2}\to\infty\) and the other terms use (4). The main term \(R_l J u\) has the required bound by (8)–(10). This proves (12).

For the unknowns put
\[
 \begin{split}
 X&=\|\xi_g\|_\infty,\qquad
 A_f=\|\nabla\xi_g\|_\infty+\|w\|_\infty+|h|,\\
 A_0&=\|C_{s_0}\nabla\xi_g\|_\infty+\|C_{s_0}w\|_\infty+|h|,
                       \qquad A_r=\|C_r w\|_\infty .
 \end{split}
\]
The key change to the remainder bound of R380 (15) is to smooth at r **first**. Since \(C_{s_0}C_r=C_{s_0}\),
\[
 \begin{split}
 X&\le C(b A_0+s_0^{-1}A_f),\qquad
                         \|N\|_\infty\le C V(A_f+X),\\
 \|C_{s_0}N\|_\infty+\|C_rN\|_\infty
       &\le C\big((V_r+V^2)X+r^{-1}V A_f\big).
 \end{split}                                                       \tag{14}
\]
In fact on the leading term \(-\operatorname{ad}(v_{x,i})\operatorname{Ad}(A_i)(\xi_g)_{x+i}\) commute the shifted velocity through \(C_r\) at cost \(C r^{-1} V\|\nabla\xi_g\|_\infty\), then use the bounded first norm of \(C_{s_0}\). The other terms cost \(C(V^2X+V A_f)\). The first line uses the mean-zero inverse-derivative multiplier estimate of R379 (14).

Apply R379 (13) to the full source and its \(C_{s_0}\) smoothing. For \(A_r\) use the band correction R380 (17), whose prescribed-source cost \(C\tau/(b s_0)\) is \(o(\tau r)\) by (4). Its hypothesis \(|a|=O(1/b)=o(s_0)\) holds. Equations (12) and (14) give
\[
 \begin{split}
 A_f&\le C L\big(\tau+V(A_f+X)\big),\\
 A_0+A_r&\le C L\big(\tau r+(V_r+V^2)X+r^{-1}V A_f\big).
 \end{split}
\]
With \(H=\max(A_f/\tau,(A_0+A_r)/(\tau r))\) we have \(X\le C\tau(br+r^{-2})H\). Therefore
\[
          H\le C_0 L+C_{K_0} L^2\tau(1+br+r^{-2})H .
\]
The second coefficient tends to zero by (4). The homogeneous differential has the same inequality with the first term absent, without using any bound on the prescribed-source rotation. It is invertible by equality of dimensions. Choose \(K_0>8 C_0\), then take t sufficiently large. Integrating through unit time keeps (11) strict, including its sum bound. The angle displacement times b is \(O(b L\tau r)=o(1)\), so the original \(.53\pi\) cap and collinearity estimate give the stated margins. Smooth local solvability and compactness inside the invertibility region at fixed geometry give continuation through one, as in R380 §5. Undo the grid frame and pin at zero by constant conjugation. This proves (3).

### 5. Interior of the extended charts

For the smooth split take the scalar multipliers \(A=\cos\vartheta(\rho/r),\ B'=\sin\vartheta(\rho/r)\) of SEED71qvzxh §1, with A supported through \(2r\), equal to one through r. Let \(\xi\) be the common independent centered Gaussian on the transition space \(r<\rho<2r\) of the slice with covariance \(D^{-1}\), D the ordinary positive Laplacian. Define
\[
       \lambda z=A v+\lambda B'\xi,\qquad
       \lambda y=B'v-\lambda A\xi .
\]
Each added Gaussian term has variance \(O(\lambda^2 r^2)\) per component, by the four-dimensional normalized inverse-square sum. Both multiplier first norms are bounded, and \(A C_r=A\). On the actual Wilson law times this one auxiliary law, with the same prescribed polynomial success after adjusting upstream exponents,
\[
  \lambda\|z\|_\infty\le C L\tau r=o(1/b),\qquad
  \lambda\|y\|_\infty\le C L\tau=o(r^2).
\]
The common Gaussian is used after pinning. These are deterministic bounds on its good event for any successful sign chart. For the sharp split of R404 the rectangular low projector costs at most \(CL^4\) by R379 §3 and leaves the same retained frequencies after \(C_r\) for its coordinate cutoff convention. Thus the unscaled low and high bounds are \(CL^5\tau r=o(1/b)\) and \(CL\tau(1+L^4r)=o(r^2)\) respectively. These estimates concern placement under the original law, independently of any probability conclusion inside a chart.

## Checks and limits

**GAP.** The larger scale requires an independent integrated-curvature and entropy argument. In particular the unmodified uniform mean bound of R404 (6) need not suffice there. The smaller-width hypothesis (2) must be supplied on the original periodic transfer. There is no physical thermal seed or continuum gap conclusion here.

The range in (1) overlaps the endpoint \(c t^{2/3}/L^{5/3}\) of SEED71qvzxh for every fixed \(c>0\) and sufficiently large t. The companion SEED71qvzxj addresses the smooth chart conditional on entry. Independent paper checks are limited to the new scale argument and its interfaces to the stated inputs.
