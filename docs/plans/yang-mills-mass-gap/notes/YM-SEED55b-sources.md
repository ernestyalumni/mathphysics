# YM-SEED55b. The second-order sources for a real Wilson probe

## Result

Let \(M=\lfloor\beta^{1/12}\rfloor\), with \(\beta\) sufficiently large, \(s\ge M,\ 1\le R\le M,\ C_0R\le d\le s\). For the real probe of SEED54c with the original unselected Wilson law,
\[
 \boxed{\displaystyle
 \|E[\cos H-E\cos H\mid\mathcal H_d]\|_2
 \le C\left[(R/d)^{16}+R^{16}/s^{12}
                  +\frac{R^8}{\beta\min(d,M)}\right].}             \tag{1}
\]
This includes prediction of the original spherical average by integration. At distances at least M the third term improves by a factor M over SEED54c. The grid cost still permits coherent accumulation.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED53, SEED54–54c and SEED55. The PI supplied the integrated source identity. An author-side reader checked the cubic quaternion expansion and derivative orders. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53-plane SEED53b-susceptibility SEED54c-cosine SEED55-centered
do
    git show c9b539d44:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Keep the two signed sources in their original law

Use SEED55 notation
\[
 a=(R/d)^8+R^8/s^6,\qquad b=R^4/\sqrt\beta,\qquad
 L=\min(d,M),\quad E_*=a+b,\qquad \mathcal P=a^2+b^2/L.
\]
The target is \(C\mathcal P\). If \(d<\sqrt M\), then \(b\le (R/d)^8\) and SEED54c suffices. Use \(d\ge\sqrt M\) below. We have \(b\le M^{-2}\) and may assume \(a\le1\) by boundedness.

All expectations refer to the ordinary periodic SU(2) Wilson field of SEED55. The centered real exterior test Y is bounded with \(\|Y\|_2\le1\). Write \(\delta=\beta^{-1/2}\), and \(H=F_n(h)\) with n the unit color and h the spatial probe cochain. Use \(v_T,v',v_B,w_B,e_B,Q,J,\mathcal D\) as in SEED54c and SEED55, with \(v_T,v'\) in place of the two near variations called b and \(b'\) in SEED54c. Write \(\partial\) and Z in color n unless specified. Set
\[
 \begin{split}
 W&=Z_{v_B-v_T}+F_n(e_B),\quad W'=Z_{v_B-v'}+F_n(e_B),\\
 J&=W+Q,\qquad H-Z_{v'}=W'+Q+\mathcal D,\\
 \Omega&=\partial_{v_T}H-c_R,\quad
 \Omega'=\partial_{v'}H-c_R,\qquad c_R=(\Pi h,h),\\
 A&=J(H-Z_{v'})+\partial_{v'}J
     = WW'+(W+W')Q+Q^2+J\mathcal D+\partial_{v'}Q .                \tag{2}
 \end{split}
\]
The last equality uses the exact parallel derivative zero on W. Integrate SEED54c (9) and insert the integrated (10) there. The product of damping kernels from t to the intermediate time and then to 1 is \(e^{-(1-t^2)c_R/2}\). The outer integral has length \(1-t\). Both initial data vanish since Y is centered and the other initial test is a sine. Thus
\[
 E[Y\cos H]=-\int_0^1 e^{-(1-t^2)c_R/2}
 E\!\left[Y\left(\mathcal D\sin(tH)
  +[t\Omega+(1-t)A]\cos(tH)-t(1-t)J\Omega'\sin(tH)\right)\right]dt.
                                                                    \tag{3}
\]
All terms are computed under the same exterior reading. In particular the weighted mixed products in A are signed.

SEED54c (5)–(8), using higher fixed moments in the local expansions, give
\[
 \|J\|_4\le CE_*,\qquad
 \|\mathcal D\|_4\le CR^5/\beta,\qquad
 \|\Omega\|_4+\|\Omega'\|_4\le CR^4/\beta,\qquad
 \|A\|_2\le CE_*^2 .
\]
Subtracting the means of \(\Omega,A\) in their cosine terms costs at most \(CE_*^4\) by SEED54c. Subtracting the mean of \(\mathcal D\) in the sine term costs \(CE_* b^2\) by SEED51. Terms \(J\Omega'\) and \(J\mathcal D\) cost at most \(CE_* b^2\) directly. These prices are \(O(\mathcal P)\) since \(b\le M^{-2}\) and \(a\le1\). Below we estimate the remaining terms as written, which also bounds their centered versions at these prices.

### 2. Local polynomial orders and unconditional remainders

A polynomial coefficient cost is a sum of absolute deterministic coefficients in products of components of actual framed faces, with the colors taken from a fixed orthonormal basis containing n. The radius of a term based at x is \(r_x=1+|x|_\infty\). We need the following decompositions in second norm,
\[
 \begin{array}{c|c|c|c}
   \text{source} &\text{degree retained}&
   \text{coefficient cost}&\text{remainder norm}\\ \hline
   \mathcal D&3& CR^5\delta^2& CR^6\delta^3\\
   \Omega&2& CR^4\delta^2& CR^5\delta^3\\
   \partial_{v'}Q&2& CR^5\delta^2& CR^6\delta^3 .
 \end{array}                                                       \tag{4}
\]
Constants throughout are uniform in n. Here is the expansion, including how to identify the same Q as in SEED54c.

For a canonical framed face U with scaled imaginary vector F use the exact equality
\[
 \operatorname{Re}U=1-\tfrac12\delta^2|F|^2
                             -\tfrac12(1-\operatorname{Re}U)^2 .
\]
The last term is \(O_{L^k}(\delta^4)\) for every fixed k by SEED4 (6). For P a product of \(O(r_x)\) such faces and inverses from the SEED53 (9) path swaps,
\[
 \begin{split}
 \operatorname{Im}P&=\delta A_1+\delta^2 A_2+O_{L^k}(r_x^3\delta^3),\\
 \operatorname{Ad}_P n&=n+2\delta A_1\times n
   +2\delta^2\{ A_2\times n + A_1\times(A_1\times n)\}
                                      +O_{L^k}(r_x^3\delta^3).       \tag{5}
 \end{split}
\]
Here \(A_1\) is the sum of the signed F's and \(A_2\) sums the ordered cross products of pairs of those signed vectors, each earlier factor paired with each later factor. To bound the errors telescope the product three times, leaving the unused prefix unitary in each remainder with three deviations. One or two deviations can be expanded by the face formula. The same argument on the product with n inserted and the inverse factors proves the second line, or use quaternion conjugation to identify its quadratic coefficient. Thus the coefficient costs at orders 1,2 are \(Cr_x,Cr_x^2\) respectively, including for large \(r_x\delta\).

In an action incidence the expression is \(\pm(\operatorname{Ad}_P n)\cdot F(p)\) as in SEED53 §3. Its linear-in-\(\delta\) correction is the same perpendicular quadratic used in Q. Its next term is cubic with cost \(Cr_x^2\delta^2\) and remainder \(C_k r_x^3\delta^3\). For the cube use the two three-face products of SEED53 §3. For either route write the three scaled imaginary vectors as \(G_l\), each a rotation of the original \(F_l\), with corresponding face quaternions \(Q_l\). For fixed moment order m, in their stated order
\[
 \begin{split}
 \delta^{-1}\operatorname{Im}(Q_1Q_2Q_3)
   ={}&\sum_l G_l+\delta\sum_{l<k}G_l\times G_k\\
     &+\delta^2\left(\operatorname{Im}(G_1G_2G_3)
               -\tfrac12\sum_l G_l\sum_{k\ne l}|F_k|^2\right)
                          +O_{L^m}(\delta^3) .                     \tag{6}
 \end{split}
\]
The triple product uses imaginary quaternions. Insert (5) to second order in the linear terms, first order in the cross products and zeroth order in the last parentheses. Use exact rotated factors in telescoping the replacements so that the error is at most \(C_k r_x^3\delta^3\). The zeroth terms of the route difference supply the cube derivative. The order-\(\delta\) terms give the identical perpendicular correction with the sign of SEED53 (8). Define Q by these terms with the signs in \(H-Z_{v_B}-F_n(e_B)\). The next terms have the required cubic form. Sum using
\[
               \sum_x r_x^j(|v(x)|+|w(x)|)\le CR^{3+j},
                               \qquad 1\le j\le3,                 \tag{7}
\]
from the first weighted estimate in SEED51 (2) inside radius \(C_1R\) and its \(CR^8r_x^{-9}\) decay beyond. This proves the first line of (4), also in fourth norm.

For a direct incidence in \(\partial_{v_T} H\), before its sign and coefficient use
\(n\cdot\operatorname{Im}[(\operatorname{Ad}_P n)U]\). Its constant is one and its first-order term vanishes. Formula (5) and the scalar face formula give a quadratic with cost \(Cr_x^2\delta^2\) and error at most \(C_k r_x^3\delta^3\). The parallel frame term is zero. Sum on the h support with \(\|h\|_1\le CR^2\) and \(\|v_T\|_\infty\le C\). This proves the second line.

In \(\partial_{v'}F_i(p)\) for \(i\perp n\) the same insertion projected onto i has zero constant term. Its first correction is linear in F with coefficient cost \(Cr_x\delta\). The exact frame term is the i component of \(2\delta B_{v'}(x)n\times F(p)\), where \(B_{v'}\) is the signed path sum of SEED54c. It obeys the same coefficient bound. The remaining error costs \(C_k r_x^2\delta^2\). Apply the product rule to the actual perpendicular factors in Q. All face locations arising from an incidence at x lie within its coordinate rectangle enlarged by boundedly many steps. With Q's local coefficient cost \(Cr_x\delta\) and (7) this proves the third line. No derivative of a Taylor remainder was taken.

### 3. Spatial truncation and the mixed terms

Keep the terms based at \(r_x\le K=\lfloor\min(2^{-16}d,M^2)\rfloor\). Every face read by these polynomials lies within \(2K\). The original probe incidences all fit by \(K\ge16R+64\). For the other two lines of (4) the coefficient tail costs
\[
       C\delta^2 \sum_{r_x>K}r_x^2(|v(x)|+|w(x)|)
                   \le C R^8\delta^2/K^3\le C b^2/L .              \tag{8}
\]
This bounds the dropped second norm by fixed face moments. The remainders in (4) are also at most \(Cb^2/L\), since \(L\delta\le1,\ R\ge1\). For each retained polynomial use SEED55 (1) with its degree and the indicated trigonometric function in (3). This prices these three sources at most
\(Cb^2(E_*^2+1/L)\le C'\mathcal P\). Centering retains the same estimate. In particular the cubic term is tested against a sine.

Write \(Q_0\) for the analogous truncation of Q. Its coefficient cost is at most \(Cb\). For the tail
\[
 \|Q-Q_0\|_4
   \le C\delta R^8/K^4
   \le C b[(R/d)^4+(R/M^2)^4]\le C'(a+b)/\sqrt L .                \tag{9}
\]
Indeed \(b\sqrt a\le (a+b^2L)/(2\sqrt L)\) by the arithmetic-geometric mean inequality, \(bL\le1\), and \(R\le M\). All constants allow the fixed truncation fractions. Also \(\|Q\|_4+\|Q_0\|_4\le Cb\). Replacing \(Q^2\) by \(Q_0^2\) against \(Y\cos(tH)\) costs at most \(Cb(a+b)/\sqrt L\) by (9). To reach \(\mathcal P\) for the purely local square we use the sharper last bound \(C[a/\sqrt L+b^2\sqrt L+b/M^4]\) in (9). Its product with b is \(O(\mathcal P)\), since \(b L^{3/2}\le1\). Now \(Q_0^2\) has degree four and total coefficient cost \(Cb^2\). SEED55 (1) gives the required price again.

For the other terms of A, SEED55 (5) supplies both \(\|W\|_8\) and \(\|W'\|_8\) at most \(C(a+b/d^2)\). Pay \(WW'\) directly at cost \(C\mathcal P\). Replacing Q by \(Q_0\) in the two mixed products costs at most
\[
            C(a+b/d^2)(a+b)/\sqrt L\le C'\mathcal P .
\]
Each remaining product has the perpendicular colors required in SEED55 (8), with total coefficient cost \(Cb\) after summation. That estimate includes the nonzero derivative on the distant frame and bounds both products by \(C\mathcal P\). These are estimates in a single Wilson field even if W and the exterior test overlap.

This accounts for every term of (3). The damping factor has modulus at most one. Duality in centered real tests proves (1).

### 4. Axial and absolute costs

Use the grid of SEED54c §5 with h now denoting spacing, \(N=m^3,\ mh\le s/2,\ h\in8\mathbb N,\ D=h/8\ge C_0R\), with its original facet, margin and variance assumptions. Define
\[
       x=(R/h)^{32},\qquad y=R^{16}/(\beta^2 h^2),\qquad
       u=R^{32}/s^{24},\qquad z_3=R^{16}/(\beta^2 M^2).
\]
For the original scalar drift Gram \(\mathcal B\), recondition both ends as in SEED53b (2). Equation (1) bounds its entries at grid distance k by \(C[x k^{-32}+y k^{-2}+u+z_3]\) for positive k, including either reflected orientation. Use \(k=1\) for the drift diagonal. Summing the entries in modulus and then their squares over shells with \(O(k^2)\) centers gives
\[
 \begin{split}
   \|\mathcal B\|_{\rm op}&\le C[x+m y+N(u+z_3)],\\
   \operatorname{tr}\mathcal B^2
        &\le C[N(x^2+y^2)+N^2(u+z_3)^2] .                         \tag{10}
 \end{split}
\]
As in SEED53b (4), the first line's right side bounds the axial excess per squared transverse coefficient norm with the exact local diagonal correction. In particular it keeps the constant grid direction.

Let W now denote the orthogonal projection onto the original scalar span in the true middle law and \(v_0>0\) a lower bound for its coefficient Gram. For endpoints at available distances \(k_\pm\ge D\), put \(k_*=\min(k_-,k_+)\). Each true arm on W has squared Hilbert–Schmidt norm bounded by
\[
 T_*=\frac{CN}{v_0}\left[
       (R/k_*)^{32}+u+\frac{R^{16}}{\beta^2\min(k_*,M)^2}\right].
\]
This uses (1) on each scalar at \(k_*\). Keep the SEED54c (13) notation for the finite repaired products and set
\[
 p=\min\{T_*,\sqrt{\operatorname{tr}\mathcal B^2}/v_0\}
               +(\eta_-+\eta_+)\sqrt{T_*}+\sqrt N\,\eta_-\eta_+ .
\]
By SEED53b (5)–(8), the first-mask sign cost still satisfies
\[
 G_{\rm sign}\le 3\zeta+
  \left(p+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                    +\rho\sqrt{d_\perp e_\perp}\right)^2
       +\alpha\operatorname{tr}E_{\rm G}
                     +\gamma\operatorname{tr}D_\alpha .           \tag{11}
\]
In particular the tracked price is absolute. For example let \(R\asymp M^{1/4},\ h\asymp M^{3/4},\ m\asymp M^7,\ s\ge4mh,\ k_*\ge M\) with the above geometry. Then \(N\asymp M^{21},\ x=O(M^{-16}),\ y=O(M^{-43/2}),\ z_3\asymp M^{-22},\ u=o(z_3)\). The normalized squared prediction operator bound is \(O(M^{-1})\) and the absolute squared overlap on W at zero arm error is \(O(M^{-2})\). The previous coherent expression \(NR^{16}/\beta^2\) grows like M here.

## Not done / not checked

**GAP:** The term \(Nz_3\) can still dominate for grids filling a large physical face. The selected scalar span leaves the rest of the common reading \(P-W\), the corner cost, the approximation errors and both trace tails in (11). Use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and the issued coupling at cutoff first, with the same outer returns afterward. This is a finite Wilson estimate and establishes no full physical seed or continuum gap.

## Resume here

For two unpaired local face residuals the estimate still uses the surface loss in the rank-three pressure bound of SEED54. Seek a sharper conditional prediction estimate on these smooth averages or a cancellation among their signed coefficients.
