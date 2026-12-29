# YM-SEED71qvzxk. The Wilson thermal count through powers below three quarters

## Result

Use the four-dimensional ordinary periodic SU(2) Wilson integral at coupling t, face action \(1-\operatorname{Re}U_f\) in unit quaternions and product probability Haar. Write \(g\) for its logarithm and \(p_\infty\) for its limit per site at fixed coupling. With transverse periods \(B=(B_i)_{i=1}^3\) of volume \(V_B\), let \(T_B\) be the projected positive transfer. Put
\[
 z_B(h)=\log\operatorname{Tr}(T_B/\|T_B\|)^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h),\qquad L=\log t .
\]
Fix \(0<\delta<1/24\), \(b_*=\lfloor t^{3/4-\delta}\rfloor\) and \(s_b=2\lceil3b/4\rceil\). For all sufficiently large t, subject to the inputs below, the proposed simultaneous bounds are
\[
 \boxed{
 \begin{aligned}
 0\le z_B(h)/V_B\le K(h;B)/V_B
         &\le C_\delta L t^{-9/4+3\delta}
                                  && (h,B_i\ge s_{b_*}),\\
 0\le g(N)/\textstyle\prod_i N_i-p_\infty(t)
         &\le C_\delta L t^{-3+4\delta}
                                  && (N_i\ge s_{b_*}) .
 \end{aligned}}                                                     \tag{1}
\]
In particular the powers of t improve on SEED71qvzxh (1). The weighted count includes all multiplicities.

## Evidence and status

**Conjectured**, conditional on the following **Source-claims** and their hypotheses. This is a paper argument.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only f4ddb50ba "$N" | grep -E '/YM-(R(388|397|398)-|SEED71qvzx([hij])?-)'
~~~

Use the smaller widths of SEED71qvzxh §7, placement in SEED71qvzxi, integrated curvature in SEED71qvzxj, the information argument of R397 with the common auxiliary of SEED71qvzxh §6, and the transfer and all-axes arguments R388 (2) and R398 §§1–2. In particular the cited conditional chart estimates, small stationary torus and pressure comparisons remain part of the chain.

### 1. The induction

Fix t. Increase the integer b from \(\lceil\sqrt t\rceil\) to \(b_*\), maintaining
\[
   z_B(h)\le L^2 V_B/b^3\qquad (h,B_i\ge s_b).                      \tag{2}
\]
For \(b<t^{2/3}L^{-2}\) this is the intermediate estimate in SEED71qvzxh §7, since its range ends at \(\lfloor c\,t^{2/3} L^{-5/3}\rfloor\). At each subsequent b use (2) at \(\lfloor b/4\rfloor\), already available. This has exactly the periods required for the closing kernel in SEED71qvzxi §1.

Put \(r=t^{1/2-\delta/4}/b\), \(\lambda=t^{-1/2}\). In a torus of periods in \([b,2b]\) choose the chart thresholds as in SEED71qvzxj. Its scale conditions hold since \(t^{2/3} L^{-2}\ge t^{33/50}\) eventually.
By SEED71qvzxi (3) and §5, the true field with its **one common independent** transition Gaussian lies in an inner sign chart except with probability \(O(t^{-110})\). Indeed the two unscaled norms are \(O(L^{3/2}\lambda r)=o(1/b)\) and \(O(L^{3/2}\lambda)=o(r^2)\). The angular cap has the fixed margin and distance to the collinear cone times b tends to zero. The converse tail required on the support of cutoff derivatives is a separate estimate inside a specified chart at fixed angle. It follows from SEED71qvzxj (2) for any prescribed polynomial power. Integrating the estimate over one angle marginal costs at most one by injectivity before selection.

Thus SEED71qvzxh §6 applies. We give the scale checks to avoid extending a Hessian claim past its range. The determinant and injectivity bounds use the small parameter \(b\|v_{\rm low}\|_\infty+r^{-1}\|v_{\rm high}\|_\infty\), splitting the smooth chart as in SEED71qvzxh §1. The raw angular cutoff gradient costs \(Cb/\sqrt W\), \(W=\prod_i N_i\). The other gradients, including pin conjugation, are polynomial by the same inverse differential bound since \(b\le t,\ r^{-1}\le t\). Angle bins of side \(t^{-6}\) cost \(O(L)\) with oscillation \(O(W(t+b)t^{-6})=o(1)\). On the unscaled low and high product at fixed angles, the mixed second derivative has norm \(O(t r^2)\) and the full Hessian is at least
\[
                t(D\oplus D)-Ct(b^{-1}+d_* r^2+t^{-1})I .
\]
Indeed the ordinary scalar Laplacian D is unchanged by the orthogonal frequency rotation, and bounded-incidence action derivatives and R373 (5) give the error at the stated norm cutoffs.
For scales \(u\ge2/r\) only low observations have occurred. The marginal and high conditional curvature in SEED71qvzxj (2) and this mixed bound give the same \(Cu^2/t\) posterior log-Sobolev constant as in SEED71qvzxh §6. For \(u\le2/r\), \(b^{-1}+t^{-1}=o(r^2)\), so the additional observation precision and D give it directly, taking \(d_*\) small. The total number of observations down to a scale s is \(O((b/s)^4)\). The posterior comparison and fallback of that section therefore give
\[
 I(I:U)\le C[L+(b/s)^4]+C_E(s^2/t)\bar E,\qquad 1\le s\le b ,
\]
for the R397 ensemble, with the original label energy. The fallback error is bounded since \(W(t+L)t^{-100}=o(1)\).

For \(B_i\in[b,2b]\) use even ring lengths n starting at \(s_b\). Apply R388 (2), in the rectangular extension used in R398, with
\[
 \alpha=3/4,\quad J=\lceil8L/|\log\alpha|\rceil,\quad
 k_j=\left\lfloor (1-\alpha^{1/32})b\alpha^{j/32}/8\right\rfloor,
 \quad s=k_j/\sqrt{1440\sinh(2)C_E},\qquad 0\le j<J .
\]
The slice information is bounded by the full information by data processing. Enlarging \(C_E\) once, \(1\le s\le b\) since \(b t^{-1/4}\to\infty\). The resulting inequalities are
\[
             z_B(n)\le\alpha z_B(n-2 k_j)+C[L+(b/k_j)^4].
\]
All these lengths remain in \([b,2b]\) since \(\sum_j2k_j\le b/4\). The exponent of \(\alpha^j\) remaining in the power charge is \(1-4/32>0\). The last term costs \(O(t^{-8}tb^4)=o(1)\) using the crude finite-volume price. This proves \(z_B(s_b)\le C L\) with uniform C. Monotonicity and R398 §2 give
\[
         z_B(h)\le K(h;B)\le C L V_B/b^3,\qquad
           0\le g(N)/W-p_\infty(t)\le C L/b^4
\]
for the larger geometries of (2). Increasing the starting threshold on t once gives \(C L\le L^2\) and closes (2). The final b proves (1).

### 2. Effect on the matrix count

In SEED71qvzx take rational \(t=\beta\), \(B=(2m,2m,2m)\), \(V=(2m)^3\), \(\log m\asymp t\), and \(v=\lceil100tV\rceil\) bits of target accuracy. Use the initial length \(h=s_{b_*}\) and algorithmic cylinder length \(b_{\rm alg}=\lceil t^4\rceil\). Write \(F=z_B(h)\). In the logarithm of the work bound, the three costs are
\[
 \begin{split}
 b_{\rm alg}m^2\log(2+t+v+\log m)&=O(t^5m^2),\\
 F&\le C_\delta V L t^{-9/4+3\delta},\\
 h(F+v+\log m)/(b_{\rm alg}-h)&=O_\delta(V t^{-9/4-\delta}).
 \end{split}
\]
Consequently the bit bound for the powered count, apart from the polynomial in the rational input length, is
\[
                 \exp\big[O_\delta(V L t^{-9/4+3\delta})\big] .
\]
One can instead use a rational power strictly between the indicated power and \(3/4\) to choose the initial integer length by root comparisons, retaining the bound at the displayed \(\delta\).

## Not done

**GAP.** At the physical relation \(\log m\asymp t\), the estimate for \(K(m;B)\) grows with V. It does not prove a small absolute count, a threshold on the native regulator, or a continuum gap. No matrix contraction or lattice measurement was performed for this deduction.
