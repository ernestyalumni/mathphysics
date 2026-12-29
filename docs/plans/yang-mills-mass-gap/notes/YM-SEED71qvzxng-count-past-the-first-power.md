# YM-SEED71qvzxng. Wilson thermal counts beyond width equal to the coupling

## Result

Use the ordinary four-dimensional periodic SU(2) Wilson integral with unit quaternions, product probability Haar and price \(1-\operatorname{Re}U_f\) per face. At common coupling t write \(g(N)\) for its logarithm on four periods N and \(p_\infty(t)\) for its infinite-volume limit per site. At spatial periods B of volume \(V_B\), let \(T_B\) be the positive site-gauge-projected Wilson transfer. Write
\[
 U_B=T_B/\|T_B\|,\quad z_B(h)=\log\operatorname{Tr} U_B^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h).
\]
Here h and \(2h\) use the **same** t and B. Count positive eigenvalues with their multiplicities. Set
\[
 L=\log t,\quad \lambda=t^{-1/2},\quad
 b=\lfloor t^{4001/4000}\rfloor,\qquad s_b=2\lceil3b/4\rceil .
\]

**Conditional conclusion.** For all sufficiently large t, simultaneously on all integer periods in the indicated ranges,
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C V_B L\, t^{-3.00075}
                                           &&(h,B_i\ge s_b),\\
 0\le g(N)/|N|-p_\infty(t)&\le C L\, t^{-4.001}
                                           &&(N_i\ge s_b).
 \end{aligned}}                                                     \tag{1}
\]
The estimate of total K has an explicit factor \(V_B\). There is no upper bound on the periods. At the short end the new width b exceeds t by a growing power.

## Evidence and status

**Conjectured**, conditional on the following paper estimates and their antecedents. The cited **Source-claims** include the earlier R-series hypotheses. This is a mathematical comparison. No computation of a value of K is asserted.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 90065ed0c "$N" | grep -E '/YM-(R(374|388|398)-|SEED71qvzx(|k|m(a|d|ft|l)|n[a-f])-)'
~~~

* At \(D=\lfloor t^{.999}\rfloor\) use SEED71qvzxmd §1 and (1). This includes pressure on periods \([2D,4D]\) and coverage of a sharp chart on \((2D)^4\). All exponents are fixed before t increases.
* Use SEED71qvzxma, SEED71qvzxmft (9) and SEED71qvzxml (3) on the reference chart. The local comparison and reflection are SEED71qvzxnb and SEED71qvzxne. Only comparison-box events are transferred by the SEED71qvzxma appendix (A6).
* SEED71qvzxnd gives the global chart. SEED71qvzxnc and SEED71qvzxna give the signed fluctuation estimates for integration first above \(\lambda^{.01}\), then down to \(\lambda^{1.001}\). Use SEED71qvzxnf at this new width under the original Wilson law.
* R388 (2) and R398 §§1–2 are used as in SEED71qvzxk §1. The computational consequence uses the certificate of SEED71qvzx (1)–(2).

### 1. Reference probability and a reflected restriction

On \((2D)^4\), outside a set of probability \(O_P(t^{-P})\) for any prescribed fixed P, choose a covering sign chart as in SEED71qvzxmd §1. Its low cutoff is \(r_0=t^{-\gamma}\) with \(.499<\gamma<.4995\), and the differential and integration bounds on the unselected chart apply. In particular \(D\lambda r_0\to0\) by a power. In the frame of this chart write the links as \(e^{v_e}A_i,\ A_i=e^{a_i}\). Denote the positive scalar Laplacian by \(\Delta\), and use \(d_1\) for the lattice curl. The separate probabilistic conclusions needed are
\[
 \begin{split}
 v=d_1^*Y,\qquad Y=d_1\Delta^{-1}v,\qquad
              \|Y\|_\infty+\|v\|_\infty&\le C_P\lambda L,\\
 D^2\max_{i\ne j}|A_iA_j-A_jA_i|&\lesssim_L D\lambda r_0.
 \end{split}                                                       \tag{2}
\]
The subscript on \(C_P\) denotes dependence on the failure power.

For the first line, the field is co-closed with zero mean, so \(d_1^*d_1=\Delta\) on it. At fixed angle, SEED71qvzxmft (9) on the **joint** high and low law controls a component of \(Y\) with variance proxy
\(C\lambda^2(2D)^{-4}\sum_{p\ne0}\rho_p^{-4}=O(\lambda^2 L)\), where
\(\rho_p^2=\sum_i |1-e^{\mathrm i p_i}|^2\).
Apply the scalar tail on this polynomial list. The second line uses SEED71qvzxml **after** integrating its angle weight. For each of the sixteen charts the unnormalized mass is at most one by injectivity. Add the failures on all sign charts and the original uncovered probability. Hence these statements apply to the original periodic field. In this argument logarithmic losses, denoted by \(\lesssim_L\), permit a fixed power of L.

Apply SEED71qvzxne to (2). There is a preliminary power saving on the commutator since \(\gamma>.499\), so the deterministic comparison in that note applies. In each coordinate normal to a reflected pair, the two tangent planes are pinned. Given these links the two halves have identical independent laws in reflected coordinates. A measurable reading obtained in either half estimates the same angular plaquette up to a sign, a small relative error and an absolute error \(O_L(\lambda/D^2)\). A larger value forces large readings in both halves and forbids a common direction cell on the success event. The conditional collision lower bound in that note (10) controls the probability of both large readings by a fixed multiple of the failure probability. Thus, at the same polynomial success and with the same potential bound,
\[
                      \max_{i\ne j}|A_iA_j-A_jA_i|
                                       \lesssim_L\lambda/D^2 .      \tag{3}
\]
Here it is important that (3) holds for every successful representation in the prescribed coarse bounds. The witness with \(\|Y\|_\infty\le C_P\lambda L\) can be retained.

### 2. Local transfer, then a single gauge on the target

Take a torus with all four periods in \([b,2b]\). Eventually these are all at least \(4D\). On a closed lifted D-cube use the event of existence of the local data in SEED71qvzxnd (1), with \(X=\lambda/D^2\), fixed constants as in (2)–(3) and the chord tolerance from reflection. This is a local measurable event by compact projection, with non-strict bounds. It needs no data outside the cube. On \((2D)^4\) the global witness restricts to a local one. The signs are site changes in such a cube. For a reversed direction the link becomes
\[
         (e^{v_e} A_i)^{-1}
               =e^{-v_e}A_i^{-1}+O_L(\lambda/D).
\]
Use the oriented pullback of the face potential to keep the cochain identity exact on interior links. This handles each reflected version used in transfer.

Previous pressure on periods \(M_i\in[2D,4D]\) gives
\(0\le g(M)-p_\infty |M|\le C L\), and on larger periods supplies the same lower inequality. Hence (A5) in the SEED71qvzxma appendix is available. Its (A6) transfers the local failure to the target with any prescribed polynomial exponent by first choosing a sufficiently large fixed exponent in (2). Include the polynomial list of centers of SEED71qvzxnd by a union bound. The order of choices is allowed because the earlier pressure constant is fixed at D before the local test powers. This proves that all required local witnesses exist for the same array with failure at most \(t^{-60}\). They need not agree on overlaps or be sampled independently.

Set \(R=\lambda^{.01},\ r=\lambda^{1.001}\). Use the exact sharp cuts in \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|\) into \(S=[0,r), M=[r,R), H=[R,\infty)\) on the mean-zero slice. By SEED71qvzxnd (2),(12), for the signed field there is one actual chart at the target with
\[
 \begin{split}
   \max_i N_i|a_i|&\le.54\pi,\qquad b\,{\rm dist}(a,\mathcal C)=o(1),\\
   b\|v_S\|_\infty&=o(1),\qquad
   \|v_M\|_\infty=o(\lambda R L^{12}),\qquad
   \|v_H\|_\infty=o(R).
 \end{split}                                                       \tag{4}
\]
Here \(\mathcal C\) is the collinear cone. Indeed \(n\asymp b/D\), \(n^2\lambda=O(t^{-.4975})\), and the non-potential remainder costs \(O_L(n\lambda/D)=O_L(t^{-1.49775})\). The soft potential part costs \(O(\lambda L^5 r)\) and \(b\lambda r=O(t^{-.00025})\). These are strict margins. Thus the inner thresholds in SEED71qvzxnf (4) hold for any fixed sufficiently small positive chart constants at large t. This placement used the reference law and **no** count at the new width.

### 3. Signed response, information and renewal

Apply SEED71qvzxna with \(b^{-1}\asymp\lambda^{2+.0005}\), \(J=12\). Two comparisons in the Hessian suffice to see why the width can exceed t. The direct signed two-loop term bounded by SEED71qvzxnc at cutoff R and the signed one-loop trace after integrating M down to r have sizes relative to \(b^{-2}\) bounded by
\[
        O_L(b^2\lambda^4 R)=O_L(\lambda^{.009}),\qquad
        O_L(b^2\lambda^2 r^2)=O_L(\lambda^{.001}).
\]
The second comparison uses the mixed H and M contraction in SEED71qvzxna (27). The corrected intermediate score size there is \(\eta=b^{-1}R/r\), with \(\eta/(b^{-1}/\lambda)=\lambda^{.009}\). The other error bounds are in (6)–(27) of that note. These estimates are for the chart integral. They are separate from the thermal derivative with a seam insertion.

The curvature conclusions of that note (3) and its final fixed-angle tails apply on the same domains as SEED71qvzxnf. The former are used in the comparison posterior at fixed angle. The latter are needed for the gradients in sign selection, **before** conditioning on a retained record. They hold with failure at most \(t^{-60}\) for large t. Combine with (4). On every such torus the information bound for the original positive labels of R397 follows from SEED71qvzxnf (1),
\[
             I(I:U)\le C[L+(b/s)^4]+C_E(s^2/t)\bar E,\qquad
                            1\le s\le b ,
\]
with \(\bar E\) the mean square-root energy in the original round link metric.

For each spatial triple \(B_i\in[b,2b]\) start with \(h_0=s_b\) and \(\rho=3/4\). As in R398 §1 and SEED71qvzxk §1, use \(J_0=\lceil8L/|\log\rho|\rceil\) and
\[
     k_j=\lfloor(1-\rho^{1/32}) b\,\rho^{j/32}/8\rfloor,\quad
         h_{j+1}=h_j-2k_j,\quad s=k_j/\sqrt{1440\sinh(2) C_E}.
\]
Enlarge \(C_E\) once if needed. The smallest step grows at least as a constant times \(b t^{-1/4}\), and \(\sum 2k_j\le b/4\). All \(h_j\) are even in \([b,2b]\), and \(1\le s\le b\). By data processing the full information dominates the information on the chosen slice at the actual ring. R388 (2) gives
\[
  z_B(h_j)\le \rho z_B(h_{j+1})+C[L+(b/k_j)^4] .
\]
The weighted errors sum to \(O(L)\) since \(1-4/32>0\). The terminal error is \(O(t^{-8} t b^4)=o(1)\) by the finite-volume price. Thus \(z_B(s_b)\le C L\) for all these B. R398 §2 uses monotonicity of the normalized traces and the equality of the integral under axis permutations. It needs just this last comparison and \(s_b\le2b\) for its enlargement. Its geometric factors are \(V_B/b^3\) and \(|N|/b^4\). This proves (1).

### 4. What can be discarded from the weighted count

Choose the observation length m, fix B, and keep \(h=s_b<m\). Let \(E_i=-m\log\lambda_i(U_B)\), decreasing eigenvalue order starting at 1, with \(E_1=0\). Put \(F=z_B(h)\). For every energy cutoff A and every integer rank \(D_0\ge1\),
\[
 \begin{aligned}
 \log\#\{i:E_i\le A\}&\le F+(h/m)A &&(A\ge0),\\
 \sum_{E_i>A}e^{-E_i}&\le e^{F-(1-h/m)A},\\
 \sum_{i>D_0}e^{-E_i}&\le
            e^F\left(\frac{e^F}{D_0+1}\right)^{m/h-1}.
 \end{aligned}                                                     \tag{5}
\]
Indeed \(\sum_i e^{-(h/m) E_i}=e^F\), and the \((D_0+1)\)-st summand is at most its total divided by \(D_0+1\). Pad a finite spectrum with zero weights. All inequalities are uniform in multiplicities. In particular, given an upper enclosure \(\bar F\ge F\), the choice
\[
       \log D_0\ge \frac{m\bar F+h\,v\log2}{m-h}
\]
leaves at most \(2^{-v}\) excited weight in the omitted spectrum. Keeping \(i\le D_0\) in **both** traces changes K by between zero and \(2^{1-v}\). The upper bound follows by dropping the second log change. For the lower, introduce the omitted terms in decreasing order. When adding x to a sum A with square sum Q, the increment in \(2\log A-\log Q\) is nonnegative since \(Q\ge x A\).

At rational \(t=\beta,\ B_i=2m,\ \log m\asymp t,\ V=(2m)^3\), take \(v=\lceil100t V\rceil\). A sufficient log rank for (5) is \(O(V L t^{-3.00075})\), since \(hv/m\) is smaller. This is a bound for the sorted spectrum. To obtain a finite algorithm rather than assume this spectrum sorted and available, use SEED71qvzx with the same h and \(b_{\rm alg}=\lceil t^6\rceil\). In its log work bound
\[
  b_{\rm alg}m^2\log(2+t+v+\log m)=O(t^7m^2),\qquad
  F\le C V L t^{-3.00075},\qquad
  h(F+v+\log m)/(b_{\rm alg}-h)=O(V t^{-3.99975}).
\]
Consequently both the matrix-size bound of that construction and the total bit work for its thermal enclosures are bounded by
\[
                {\rm poly}(\operatorname{bits}(t),m)\,
                         \exp[O(V L\,t^{-3.00075})].                \tag{6}
\]
The constants in (1) are not required as algorithm inputs. The exponent in this **upper bound** still exceeds \(m^{3-\delta}\) for each fixed \(\delta>0\), when taken with a fixed positive prefactor.

## Scope

**GAP.** The threshold uses the total weighted count. For example at the original sufficient tolerance \(K\le.061\), a retained value below \(.061-2^{1-v}\) would suffice with the rank bound (5) and certified retained-spectrum errors also paid. Estimate (1) controls a density. The argument gives no small absolute value for the retained contribution, no bound of the needed size for the signed thermal response in the remaining interval, and no native-regulator sequence meeting the threshold. Continuum attachment and a mass gap remain separate. No large contraction or lattice run was made.
