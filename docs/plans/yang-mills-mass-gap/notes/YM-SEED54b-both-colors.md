# YM-SEED54b. Integrating both perpendicular colors with linear residuals

## Result

Use the SEED53 scalar patch at large \(\beta\) on the ordinary Wilson torus, \(M=\lfloor\beta^{1/12}\rfloor,\ s\ge M,\ 1\le R\le M,\ C_0 R\le d\le s\). For a single color n and the **complex** characteristic function, uniformly at \(|t|\le1\),
\[
 \left\|E[e^{itH_n}-E e^{itH_n}\mid\mathcal H_d]\right\|_2
      \le C\left[(R/d)^8+\frac{R^8}{s^6}
                    +\frac{R^4}{\sqrt\beta\min(d,M)}\right].       \tag{1}
\]
In particular this holds for prediction of the centered scalar L after taking the real part and spherical average. The estimate on the two perpendicular factors below includes their real and imaginary tests separately. It uses a fourth moment of the **unconditional** residuals at the same centers.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED53–53b and SEED54. The PI suggested paying the joint residual in the two colors. An author-side reader checked the local change of frame and the two derivative placements. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53-plane SEED53b-susceptibility SEED54-smooth
do
    git show da7f6073a:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Localize the linear residual before taking the fourth moment

Retain the notation of SEED53 for \(F_i(p),H_n=F_n(h),g_x\), the score \(Z_{a,i}\) and the raw exterior \(\mathcal H_d\). At \(d<\sqrt M\) SEED51 §4 gives (1) for the complex characteristic function by retaining both parts. Its \(R^4/\sqrt\beta\) term is then bounded by \((R/d)^8\). Otherwise take \(T,B\) as in SEED53 (2), and
\[
             r=\lfloor\min(d,M)/4096\rfloor,\qquad \ell=16r.
\]
In particular \(r\le T,\ c\sqrt M\le\ell\le M\). For a face p based within \(4T\) of the root set
\[
 a_p=\chi_r d_1^* A_4^{-1}\delta_p,\qquad
 w_p=\chi_r d_2 A_4^{-1}\delta_p,\qquad
 e_p=\delta_p-d_1 a_p-d_2^*w_p ,
\]
where the cutoff is centered at p. By the kernel estimate in SEED53 (4), both potentials have counting first norm at most \(Cr\), and \(\|d_1a_p\|_1\le C\log(2r)\). Since the uncut identity holds exactly, \(e_p\) is supported in the cutoff annulus enlarged by one incidence step. Only cutoff differences remain. Thus \(\|e_p\|_\infty\le Cr^{-4}\), \(\|e_p\|_1\le C\) and \(\|e_p\|_2\le Cr^{-2}\) in counting norms.

For the linear residual \(U_i(p)=F_i(p)-F_i(d_1a_p)\), I claim
\[
        \|U_i(p)\|_4+\|F_i(p)-Z_{a_p,i}\|_4\le C/\sqrt r .           \tag{2}
\]
Indeed the cube term paired with \(w_p\) costs at most \(Cr(T+r)/\sqrt\beta\) in fourth norm, by SEED51 (4) with eighth moments on the local factors. The difference \(F_i(d_1a_p)-Z_{a_p,i}\) has the same bound.

For the \(e_p\) term first frame each face by a coordinate path from the base of p inside a cube of side \(\ell\) centered there. The annulus with all path links lies strictly inside. SEED54 (1) gives fourth norm \(C/\sqrt r\) for the resulting **vector** sum. A common rotation by \(g_{x_p}\) preserves its vector norm even when random. To compare with the actual patch frames, each relative transport is a product of at most \(Cr\) globally framed links based within \(O(T+r)\). Its deviation costs \(Cr(T+r)/\sqrt\beta\) in eighth norm by SEED8b and telescoping. Pair with the scaled face in eighth norm, then use the counting first norm of \(e_p\). This proves (2), since \(r\le M,\ T\le\beta^{1/8}\).

### 2. Use each score only once

For orthogonal colors \(i,j,n\) and two such faces p,q abbreviate \(F_i=F_i(p),\ U_i=U_i(p),\ Z_i=Z_{a_p,i}\), and similarly with j,q. Write \(A_i=F_i(d_1a_p)-Z_i\). Then
\[
            F_i F_j= Z_i F_j+U_i Z_j+U_i U_j+A_i F_j+U_i A_j.
\]
The last three terms cost \(C/r\) in second norm by (2), the uniform single-face moments and the preceding bound for \(A_i\). For the first two multiply by \(e^{itH_n}\) and a bounded exterior test Y. Use SEED53 (3) on the displayed score. All varied anchors lie within \(4T+2r+O(1)<d\), so the derivative avoids Y. The leading insertions on the other factors vanish by orthogonality of the colors. In fourth norm the scaled derivative on \(F_j\) costs \(CT/\sqrt\beta\), on \(U_i\) at most \(C(T+r)\log(2r)/\sqrt\beta\) by the counting norm of its coefficients, and on \(H_n\) at most \(CR^3/\sqrt\beta\) by SEED51 (4). No score derivative occurs. Pairing these terms with the remaining factors and Y gives
\[
    \left\|E[F_i(p)F_j(q)e^{itH_n}\mid\mathcal H_d]\right\|_2
        \le C\left[\frac1r+
         \frac{(T+r)\log(2r)+R^3}{\sqrt\beta}\right]\le C/r .       \tag{3}
\]
This includes the projection of the joint score residual itself at the same order, since (2) applies to \(F_i-Z_i\) and \(F_j-Z_j\) before conditioning.

Use (3) in place of SEED53 (7) in the signed near estimate (11) there. This costs \(CR^4/(r\sqrt\beta)+CR^5/\beta\). The remaining cutoff, far variation and derivative terms are unchanged. In particular \(R^8/\beta\le R^4/(M\sqrt\beta)\) for \(R\le M\). Integrate the complex characteristic equation and center as in SEED53 §4 to obtain (1).

### 3. Price the scalar grid

Under the grid and variance assumptions of SEED53b put
\[
 x=(R/h)^{16},\qquad y=R^8/(\beta h^2),\qquad
 u=R^{16}/s^{12},\qquad z_2=R^8/(\beta M^2).
\]
Here h denotes grid spacing. Recondition both ends as in SEED53b (2). Distinct-center drift covariances at grid distance k are bounded in modulus by \(C(x k^{-16}+y k^{-2}+u+z_2)\). This holds also after reflecting either probe at its own center. For diagonal entries use \(k=1\) in the same upper bound. Consequently
\[
 \begin{split}
   \|B_{\rm drift}\|_{\rm op}&\le C[x+my+N(u+z_2)],\\
   \operatorname{tr}B_{\rm drift}^2
                 &\le C[N(x^2+y^2)+N^2(u+z_2)^2].                 \tag{4}
 \end{split}
\]
Use \(O(k^2)\) centers per shell, so the square of the \(k^{-2}\) term is summable. The first bound times the transverse squared coefficient norm also bounds the axial excess of SEED53b (4) with its exact local correction. The second bound divided by \(v^2\) pays the absolute squared overlap on the true scalar span at zero arm error by SEED53b (6). For finite arm errors keep (7)–(8) there with both tail charges. For example in the notation of SEED53c one can take \(N\asymp M^{23/2}, R\asymp M^{1/4}, h\asymp M^{3/4}, s\ge4mh\) and available arms of length at least M. Then \(Nz_2=O(M^{-1/2})\) and the second bound in (4) is \(O(M^{-1})\). The previous \(Nz\) with \(z=R^8/(\beta M)\) would be of order \(M^{1/2}\).

## Not done / not checked

**GAP:** This pays for a translated span and still permits coherent accumulation in \(Nz_2\). Large physical faces, the other common directions, approximation errors, the conditional corner and both spectral trace tails remain to be controlled. The issued family requires the cutoff first at fixed outer index and then the same outer returns. No complete first-mask or mass-gap claim follows.

## Resume here

The complex estimate keeps both quadratures of the perpendicular product. Check whether only its sine part is needed for the scalar problem and can use an additional integration by parts.
