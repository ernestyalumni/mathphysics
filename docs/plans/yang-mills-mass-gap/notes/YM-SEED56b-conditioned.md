# YM-SEED56b. Propagate the larger box through the conditioned Wilson test

## Result

Use the ordinary \(4s,8s,8s,8s\) periodic SU(2) Wilson torus and the real test H of SEED54c. For sufficiently large \(\beta\), let \(M=\lfloor\beta^{1/12}\rfloor,\ s\ge M,\ 1\le R\le M,\ C_0R\le d\le s\). Then
\[
 \boxed{\displaystyle
  \|E[\cos H-E\cos H\mid\mathcal H_d]\|_2
        \le C\left[(R/d)^{16}+R^{16}/s^{12}
                      +\frac{R^8}{\beta\min(d,M^2)}\right].}       \tag{1}
\]
The exterior \(\mathcal H_d\) consists of **all** raw links whose anchors have periodic maximum distance at least d from the patch center. The result applies also to the spherical average of this same probe. The length in the last denominator reaches order \(\beta^{1/6}\), retaining the original range of R.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED54c, SEED55, SEED55b and SEED56. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED53b-susceptibility SEED54c-cosine SEED55-centered SEED55b-sources SEED56-rectangles
do
    git show 2c5d74186:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The larger point variation

For \(d\le M\) this is SEED55b. Otherwise use
\[
 L=\min(d,M^2),\quad K=\lfloor 2^{-16}L\rfloor,\quad
 r=\lfloor 2^{-20} L\rfloor,\qquad
 a=(R/d)^8+R^8/s^6,\quad b=R^4/\sqrt\beta .
\]
In particular \(L^3\le\sqrt\beta,\ b\le M^{-2}\le 1/L\). We may assume \(a\le1\). The target is \(C\mathcal P\) with \(\mathcal P=a^2+b^2/L\). Enlarge the constants to ensure \(K\ge16R+64\), using \(d\ge C_0R,\ M^2\ge MR\).

Keep the original coordinate transports from the probe center. Write \(F_i(p)\) for the scaled face component in direction i and \(H=F_n(h)\) for the fixed-color spatial probe, where h is the time-zero 12-face cochain of SEED51. For a face within \(2K\), use the point potential \(v_p=\chi_r d_1^*A_4^{-1}\delta_p\) with cutoff centered at p. As in SEED55 (2),
\[
 \begin{split}
 F_i(p)&=Z_{v_p,i}+U_i(p)+\Delta_i(p),\qquad
      U_i(p)=F_i(\delta_p-d_1v_p),\\
 \|U_i(p)\|_k&\le C_k/\sqrt L,\qquad
             \|\Delta_i(p)\|_k\le C_k L^2/\sqrt\beta\le C_k/L        \tag{2}
 \end{split}
\]
for every fixed finite \(k\ge2\). The score Z is the scaled real action derivative in the indicated color. In detail, the point cutoff remainder cochain of SEED54b has counting second norm \(O(r^{-2})\) and first norm \(O(1)\). Use SEED56 (1) with \(\ell=16r\), which lies between a fixed positive multiple of M and \(M^2\) and fits inside s. This controls the vector with the local paths. The common rotation to the original frame preserves its norm. For the remaining relative transport there are \(O(r)\) links at radius \(O(K+r)\), changing the weighted vector by \(O_k(r(K+r)/\sqrt\beta)\) in moment norm. The cube and action remainders satisfy the same bound by SEED54b §1. This proves (2) before conditioning. There is no need to transfer the tree restriction to a pinned law.

In the derivative rule SEED55 (3) the deterministic pairings are still bounded and the scaled derivative errors are at most
\[
              C_k\frac{L\log(2L)+R^3}{\sqrt\beta}
                     \le C'_k/L .                                 \tag{3}
\]
Indeed \(L^3\le\sqrt\beta,\ LR^3\le M^5\). This includes the variation of the original frame along the entire path. All point variations still fit within \(3K\) and avoid both the raw exterior test and the distant incidence sets.

### 2. Centered and mixed tests

Let Y be any bounded real centered exterior test of second norm at most one. For a monomial P of degree j at most four in faces within \(2K\), use cosine at even j and sine at odd j, denoting these tests by \(\mathcal T_j\). Then
\[
          |E[Y P\mathcal T_j(tH)]|\le C[(a+b)^2+1/L]
                                    \qquad(|t|\le1).               \tag{4}
\]
This follows by the SEED55 §2 induction with (2)–(3). To make the dependencies explicit, in the one-residual sine equation the first term is \(O((a+b)/\sqrt L)\) and the deterministic derivative multiplies the SEED54c centered cosine estimate. In higher degrees two residuals cost \(O(1/L)\) by Hölder. The \(\Delta\) and insertion errors separately meet \(O(1/L)\). Integrating an ordinary score lowers the degree by one or two, with the parity of the differentiated trigonometric factor adjusted in the first case. The argument for centered P uses the same bounds and the SEED51 estimate for the sine at odd degree.

Let W be either distant score or the cutoff face term of SEED55 §3. That section gives
\(\|W\|_8\le C(a+b/d^2)\). In (7) there the point variation rotates the distant generator at speed bounded before scaling by the sum of the inverse-cube kernel over four monotone runs. This constant is independent of the enlarged radius. The scaled derivative still costs at most \(C(b/d+a/\sqrt\beta)\). Hence for mutually perpendicular \(i,j,n\) and local p,q,
\[
 \begin{split}
 b|E[Y W F_i(p)F_j(q)\cos(tH)]|
   &\le Cb[(a+b/d^2)/\sqrt L+b/d+a/\sqrt\beta]\\
   &\le C'\mathcal P .                                            \tag{5}
 \end{split}
\]
Use (2) on the first component, fourth and eighth moments as in SEED55 (8), and (3) on the other component and the exponential. Their leading derivatives vanish. This pays the common frame response even if W and Y have overlapping support.

### 3. The source truncation at the larger scale

Use the exact signed integral SEED55b (2)–(3) with the original near scores and field. Its cubic sine, quadratic cosine and derivative polynomial pieces have coefficient cost \(Cb^2\) in total. Their dropped second norms cost
\[
               C[R^8/(\beta K^3)+R^6/\beta^{3/2}]
                                                 \le C' b^2/L
\]
by SEED55b (4),(8), since \(K\asymp L\). The retained terms in (4) cost \(Cb^2[(a+b)^2+1/L]\le C'\mathcal P\). Mean subtractions and products with the higher-order errors cost at most \(C[(a+b)^4+(a+b)b^2]\le C'\mathcal P\). These estimates only need \(bL\le1\) and \(a\le1\).

The tail in the perpendicular quadratic Q needs a separate check. Write \(Q_0\) for its terms based within K. By the inverse ninth-power cochain decay and the first radial weight in SEED54c (6),
\[
    \|Q_0\|_4+\|Q\|_4\le Cb,\qquad
    \|Q-Q_0\|_4\le C b (R/L)^4.                                   \tag{6}
\]
The sufficient inequality \(b L^{3/2}\le1\) used in the last part of SEED55b (9) need not hold here. Instead,
\[
                         b^2(R/L)^4\le C\mathcal P .               \tag{7}
\]
For \(L\ge R^{4/3}\), use \((R/L)^4\le 1/L\). If \(L<R^{4/3}\), then \(L=d\) since \(R\le M\). The ratio of the left side to \((R/d)^{16}\) is \(d^{12}/(\beta R^4)\le R^{12}/\beta\le1\). This proves (7). It pays the entire cost of replacing \(Q^2\) by \(Q_0^2\) using (6). The quartic retained term now uses (4).

For the mixed products with W the tail costs \(C(a+b/d^2)b(R/L)^4\), bounded by \(C'\mathcal P\) by Young's inequality, (7) and \(R\le L\). The retained term uses (5) and the total coefficient bound \(Cb\). Two distant factors cost \(C(a+b/d^2)^2\le C'\mathcal P\) directly. This accounts for all the sources in the integrated formula. Its damping kernel is bounded by one. Take the supremum over Y to obtain (1).

### 4. What this pays on the middle surface

Use the original SEED55b grid and variance hypotheses, with h now denoting spacing and \(N=m^3,\ mh\le s/2,\ D=h/8\ge C_0R\). In SEED55b (10) one can use
\[
      x=(R/h)^{32},\quad y=R^{16}/(\beta^2 h^2),\quad
      u=R^{32}/s^{24},\quad z_4=R^{16}/(\beta^2 M^4).
\]
In fact recondition both scalar probes at a quarter of the separation as in SEED53b (2). The grid-distance-k upper bound on the drift covariance is \(C(xk^{-32}+yk^{-2}+u+z_4)\) for \(k\ge1\). Use the same bound with \(k=1\) for the diagonal by (1) with \(d=D\). This also holds after reflecting either probe. Summing shells gives
\[
 \|\mathcal B\|_{\rm op}\le C[x+my+N(u+z_4)],\qquad
 \operatorname{tr}\mathcal B^2\le C[N(x^2+y^2)+N^2(u+z_4)^2].        \tag{8}
\]
As before the first right side bounds the axial excess per squared transverse coefficient norm, with the exact diagonal correction of SEED53b (4).

Let W now stand for the projection onto the translated scalar span. With \(v_0>0\) the coefficient Gram lower bound and \(k_*\ge D\) the smaller endpoint distance, the squared Hilbert–Schmidt cost of each true arm on W is at most
\[
       T_*=\frac{CN}{v_0}\left[(R/k_*)^{32}+u+
                   \frac{R^{16}}{\beta^2\min(k_*,M^2)^2}\right].
\]
This uses (1) for each scalar. The absolute first-mask comparison remains
\[
 \begin{split}
 p&=\min(T_*,\sqrt{\operatorname{tr}\mathcal B^2}/v_0)
            +(\eta_-+\eta_+)\sqrt{T_*}+\sqrt N\,\eta_-\eta_+,\\
 G_{\rm sign}&\le3\zeta+
 \left(p+\|\sqrt{D_\alpha}(P-W)\sqrt{E_\gamma}\|_{\rm HS}
                 +\rho\sqrt{d_\perp e_\perp}\right)^2
          +\alpha\operatorname{tr}E_{\rm G}
                    +\gamma\operatorname{tr}D_\alpha .             \tag{9}
 \end{split}
\]
All filters, the common projection P and the two separate arm errors are unchanged from SEED55b (11). For example use \(R\asymp M^{1/4}, h\asymp M^{3/4}, m\asymp M^{23/3}, s\ge4mh,\ k_*\ge M^2\) respecting all integer and placement constraints. Then \(N\asymp M^{23}\), \(x=O(M^{-16})\), \(y=O(M^{-43/2})\), \(u=o(z_4)\) and \(Nz_4=O(M^{-1})\). Equation (8) gives normalized squared prediction \(O(M^{-1})\) and absolute squared overlap on W at zero arm error \(O(M^{-2})\). In this range the previous term \(NR^{16}/(\beta^2 M^2)\) would grow like M.

## Not done / not checked

**GAP:** The volume factor in \(Nz_4\) persists. The complementary common directions, the conditional corner, approximation errors and both spectral tails in (9) need separate control. Use the issued \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and coupling, cutoff first at fixed outer index and then the same outer returns. These estimates do not close the first mask or imply a continuum mass gap.

## Resume here

The second-order sources are still bounded by their total coefficient mass after the moment recursion. Test whether the two residual factors can be projected onto a common low-dimensional local field, calculating the signed quadratic coefficient before taking norms.
