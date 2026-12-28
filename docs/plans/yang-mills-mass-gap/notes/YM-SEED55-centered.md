# YM-SEED55. Centered Wilson face moments with a distant test

## Result

In the setting of SEED54c, put \(M=\lfloor\beta^{1/12}\rfloor\), take \(\beta\) sufficiently large, \(s\ge M,\ 1\le R\le M\) and \(\max(C_0R,\sqrt M)\le d\le s\). Use
\[
  L=\min(d,M),\quad K=\left\lfloor\min(2^{-16}d,M^2)\right\rfloor,
 \quad a=(R/d)^8+R^8/s^6,\quad b=R^4/\sqrt\beta,\quad E_*=a+b .
\]
Take \(C_0\) and the large-coupling threshold large enough that \(K\ge 16R+64\). Here L denotes a length. The real observable is \(\cos H\), where H is the fixed-color test of SEED54c. Let Y be a real bounded centered test of the whole raw exterior at distance d with \(\|Y\|_2\le1\).

Let P be a monomial of degree j in arbitrary unit-color components of actual framed faces within radius \(2K\). Use \(\mathcal T_j=\cos\) for even j and \(\mathcal T_j=\sin\) for odd j. Then
\[
    \boxed{\displaystyle
    |E[Y P\,\mathcal T_j(tH)]|\le C(E_*^2+1/L),
                 \qquad 0\le j\le4,\quad |t|\le1 .}                \tag{1}
\]
This also holds with P centered. Repeated factors and coincident faces are allowed. The constant is independent of their locations. Section 4 treats a mixed term containing a distant Wilson score. The distinction matters since that score can still use the near links in its frame.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED53, SEED54–54c. The PI suggested subtracting the scalar means in the two integrated equations. Two author-side readers checked the parallel Hessian improvement and the exterior frame derivative. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED53-plane SEED54-smooth SEED54b-both-colors SEED54c-cosine
do
    git show 563914bce:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Local scores with the original frames

Use the ordinary periodic SU(2) Wilson density proportional to \(e^{-\beta S}\) on sides \(4s,8s,8s,8s\), with \(S=\sum_p(1-\operatorname{Re}U_p)\). Write \(F(p)=\sqrt\beta\,\operatorname{Im}(g_x U_p g_x^{-1})\) with coordinate paths from the test center and \(F_i(p)=i\cdot F(p)\). For a real face cochain u write \(F_i(u)\) for the weighted sum. Use \(H=F_n(h)\), with h the SEED51 spatial 12-face cochain \(R^5 A_{\rm sp}^3\psi(\cdot/R)\) on the central time plane. For an edge cochain v and unit color i use \(D_{v,i}\) with left generator \(v(e)g_x^{-1}i g_x\), \(\partial_{v,i}=\beta^{-1/2}D_{v,i}\) and \(Z_{v,i}=\sqrt\beta D_{v,i}S\). Thus
\[
           E[Z_{v,i} W]=E[\partial_{v,i}W]
\]
by Haar integration by parts, also with a bounded multiplier using only unvaried links.

For each face p under consideration use
\[
 r=\lfloor 2^{-20}L\rfloor,\qquad
 v_p=\chi_r(\cdot-x_p)d_1^* A_4^{-1}\delta_p,\qquad
 U_i(p)=F_i(\delta_p-d_1v_p).
\]
The cutoff has the SEED53 convention. The support of every variation lies within \(3K\) of the center. For every fixed finite \(k\ge2\),
\[
 \begin{split}
 F_i(p)&=Z_{v_p,i}+U_i(p)+\Delta_i(p),\\
 \|U_i(p)\|_k&\le C_k L^{-1/2},\qquad
 \|\Delta_i(p)\|_k\le C_k L(K+L)/\sqrt\beta\le C_k/M^3.           \tag{2}
 \end{split}
\]
To check this version of SEED54b (2), the cutoff annulus cochain has counting second norm \(O(r^{-2})\) and first norm \(O(1)\). Use the **last moment conclusion** of SEED54 §3 with cube side \(16r\ge c\sqrt M\) and local coordinate paths from the base of p. The common root rotation preserves the vector norm. Each relative product back to the true frame involves \(O(r)\) globally framed links at radii \(O(K+L)\). Thus the frame, cube and action errors cost \(C_k L(K+L)/\sqrt\beta\) as in SEED54b §1, using the SEED4 (6) moments up to the necessary fixed orders. The bound uses the actual law before conditioning and \(K\le M^2,\ L\le M\). In particular it applies even if d exceeds every fixed power of M.

For any of the point variations above or the near variation
\[
        v'=\chi_{T'}d_1^*A_4^{-1}h,\qquad
        T'=\left\lfloor\lfloor d/128\rfloor/8\right\rfloor
\]
of SEED54c, one has
\[
 \partial_{v,i} F_j(u)=(i\cdot j)(d_1v,u)+\mathrm{err},\qquad
                          \|\mathrm{err}\|_k\le C_k/L             \tag{3}
\]
for u any single local face, any \(\delta_p-d_1v_p\), or h. Every displayed deterministic pairing has absolute value at most C.

Indeed \(\|v\|_\infty\le C\) and SEED51 (4) costs \(C_k/\sqrt\beta\) times the counting sum of \(|u|\) weighted by one plus root distance. This sum costs \(C(K+L)\log(2L)\) for the first two choices by SEED53 (4), and \(CR^3\) for h. Both suffice in (3). For the pairings use \(\|d_1v_p\|_{\ell^2}\le C\) and \(\|d_1v'\|_{\ell^2}\le C\). The latter follows from the bounded curl covariance \(\|\Pi h\|^2=(\Pi h,h)\) of SEED51 and the cutoff tail there. For \(u=h,\ v=v'\) use \((d_1v',h)=(\Pi h,h)\) exactly. For \(u=h,\ v=v_p\) use \(\|h\|_\infty\le C/R\) and the pointwise fourth-power decay of \(d_1v_p\) from SEED53 (4), summable on the three-dimensional plane. The pointwise bound holds on the cutoff band as well by the product rule.

### 2. Parity and a single unpaired residual

For clarity all averages in this section contain the same centered exterior test Y. In addition to (1) prove the identical bound when one chosen face factor in P is replaced by its U from (2), retaining the degree count. Write \(D_*=E_*^2+1/L\).

The ordinary degree zero bound is SEED54c (9)–(10) for \(\cos(tH)\). The base with one residual needs its own equation. With \(U=U_i(p)\) let
\(G_U(t)=E[Y U\sin(tH)]\). Insert \(H=Z_{v',n}+(H-Z_{v',n})\) in its derivative. Writing \(c_R=(\Pi h,h)\),
\[
 \begin{split}
 G_U'(t)+tc_R G_U(t)
  ={}& E[YU(H-Z_{v',n})\cos(tH)]\\
     &+ E[Y(\partial_{v',n} U)\cos(tH)]\\
     &-t E[YU(\partial_{v',n}H-c_R)\sin(tH)] .                     \tag{4}
 \end{split}
\]
The first term costs \(CE_*/\sqrt L\) by SEED54c (5) and (2). In the second, the bounded constant from (3) multiplies the degree zero bound and the remainder costs \(C/L\). The third costs \(C/L\) by (2)–(3). Thus \(G_U(0)=0\) gives \(|G_U(t)|\le CD_*\).

Proceed by degree. First prove the one-residual assertion at each degree at least two using the lower degrees. Expand an **ordinary** factor by (2). The product with two residuals costs \(C/L\) by Hölder with fixed moments. The term with \(\Delta\) costs at most that much. Integrate the score by parts. If it differentiates a face or U, the constant part of (3) multiplies a test of degree two less, with at most one residual. If it differentiates the trigonometric function the degree decreases by one and the parity switches. All errors in (3) cost \(C/L\) after Hölder. Next prove the ordinary assertion at this degree, including degree one. The same expansion now invokes the just-proved one-residual assertion at **equal** degree and ordinary assertions at lower degrees. This proves (1). All products against Y are estimated in second norm before pairing with Y. None of the variations differentiates Y.

For centered P subtract a bounded coefficient times the degree zero assertion for even j. For odd j each face vector is rotated by simultaneous root conjugation. A general cubic mean need not vanish. Instead apply the same degree induction with \(Y=1\) and \(t=0\) to odd **polynomials alone**, ignoring the trigonometric factor. A residual then costs \(C/\sqrt L\) by (2) alone. Each score differentiates a remaining face with (3) and removes two factors, with zero derivative on an empty product. Thus \(|EP|\le C/\sqrt L\) for odd j. Multiply by \(|E[Y\sin(tH)]|\le CE_*\) from SEED51 §4. This proves the centered version.

### 3. A sharper fourth and eighth norm for the distant factors

Write \(T=\lfloor d/128\rfloor,\ B=\lfloor s/10\rfloor,\ v_J=\chi_J d_1^*A_4^{-1}h\). In this section a distant factor means
\[
       W=Z_{v_B-v_T,n},\quad Z_{v_B-v',n},\quad
                       \text{or}\quad F_n(e_B)
\]
with \(e_B\) from SEED54c (2). For each of these choices,
\[
                 \|W\|_8\le C(a+b/d^2).                            \tag{5}
\]
For the face cochain use \(\|e_B\|_{\ell^1}\le CR^8/s^6\). For a score \(Z_{\alpha,n}\) use the parallel flow of SEED54c §2. Its real plaquette Hessian has **zero linear term in the framed link deviations' imaginary parts**. Each linear term at identity in the differentiated product has two parallel insertions and one imaginary vector. Cyclically moving the factors gives a real part proportional to that of the vector multiplied by \(n^2=-1\), hence zero. Real deviations from 1 are quadratic in the link distance. All terms with two or more deviations are bounded by a constant times the sum of squared deviations, since the factors are uniformly bounded. Thus, with \(r_x=1+|x|_\infty\),
\[
 \begin{split}
  \|Z_{\alpha,n}\|_8^2
   &\le7\|D_{\alpha,n}^2 S\|_4\\
   &\le C\left(\|d_1\alpha\|_{\ell^2}^2+
      \beta^{-1}\sum_p r_{x_p}^2
                  \left(\sum_{e\in p}|\alpha(e)|\right)^2\right)\\
   &\le C[(R/d)^{16}+R^{16}/(\beta d^{12})].
 \end{split}                                                       \tag{6}
\]
Use integration by parts on the seventh power of the score and Hölder for the first line. For the rest use SEED4 (6), the coordinate path bounds in eighth norm, and the same distant cochain estimates as in SEED54c (4). Taking the square root gives (5) since \(R\le d\).

The **point** variations in (2) are generally in a different color from n. Their derivatives of the distant factors obey
\[
     \|\partial_{v_p,i} W\|_4
           \le C \big[R^8/(d^5\sqrt\beta)+a/\sqrt\beta\big]
           \le C (b/d+a/\sqrt\beta).                              \tag{7}
\]
No raw link in the distant faces is touched, since \(3K+O(1)<T'\). The infinitesimal rotation of the coordinate frame before scaling has size at most
\[
           C\sup_{\rm paths}\sum_{e\ {\rm on\ path}}|v_p(e)|\le C .
\]
There are at most four monotone coordinate runs and the inverse-cube decay of the point potential is summable on each run. This proves the cochain bound for \(F_n(e_B)\). For the score, in raw coordinates only the generator \(g_x^{-1} n g_x\) at the distant tail is varied. Its derivative before scaling is bounded by the same path estimate. In the real trace a single imaginary insertion pairs with the imaginary face rotated to that tail. After the score scaling this has bounded fourth norm. Sum \(|\alpha|\) over the distant edges, at cost \(CR^8/d^5\), then include the derivative scaling \(\beta^{-1/2}\). This proves (7) with the original gauge geometry.

### 4. A local perpendicular pair times a distant factor

Let \(P=F_i(p)F_j(q)\) with p,q within \(2K\) and the three colors \(i,j,n\) mutually perpendicular. Then
\[
             b\, |E[Y W P\cos(tH)]|\le C(a^2+b^2/L).              \tag{8}
\]
Replace the first face factor by its point score using (2). The dropped product against Y costs \(C(a+b/d^2)/\sqrt L\) before the leading b, using the residual in fourth norm and the other face and W in eighth norms. For the score integration, derivatives on \(F_j(q)\) and H have zero leading part by (3). They cost \(C(a+b/d^2)/L\) using (5). The derivative on W costs (7). Thus the left side is bounded by
\[
        Cb[(a+b/d^2)/\sqrt L+b/d+a/\sqrt\beta]
                    \le C'(a^2+b^2/L).
\]
The same conclusion holds for sums of such products with total absolute coefficient at most \(Cb\), with that coefficient sum replacing the prefactor b. This calculation does not treat W as an unvaried pin.

## Not done / not checked

**GAP:** The bound is for specified finite-degree monomials with their prescribed parity, or the mixed product (8). It is not a bound on arbitrary functions of an increasing number of faces or on the full transfer. No continuum conclusion is claimed.

## Resume here

Use (1) on the local cubic sine, quadratic cosine and quartic cosine sources of SEED54c. Use (8) on the terms with a single distant factor. Pay all omitted coefficients before summing the grid.
