# YM-SEED71qvzxno. High-coordinate and covariance errors for widths below the five-quarters power

## Result

Let t be the coupling of the four-dimensional periodic fundamental SU(2) Wilson law with probability Haar and price \(1-\operatorname{Re}U_f\) in unit quaternions. Fix \(1\le\alpha<5/4\). Use
\[
     L=\log t,\qquad b=\lfloor t^\alpha\rfloor,\qquad s_b=2\lceil3b/4\rceil .
\]
For three fixed spatial periods B write \(V_B\) for their product and \(U_B=T_B/\|T_B\|\) for the normalized positive transfer with the site-gauge projection. Put
\[
 z_B(h)=\log\operatorname{Tr} U_B^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h).
\]
Count all positive eigenvalues with multiplicities. Both powers have the same spatial periods and coupling.

**Conditional conclusion.** For all sufficiently large t the following bounds hold simultaneously, with no upper limit on the periods.
\[
 \boxed{\begin{aligned}
    0\le z_B(h)\le K(h;B)&\le C_\alpha V_B L\, t^{-3\alpha}
                                          &&(h,B_i\ge s_b),\\
    0\le g(N)/|N|-p_\infty(t)&\le C_\alpha L\,t^{-4\alpha}
                                          &&(N_i\ge s_b).
 \end{aligned}}                                                     \tag{1}
\]
Here g is the log integral in four periods N and \(p_\infty\) is its limiting value per site. In particular the density exponents can approach \(15/4\) and 5 respectively. The constants need not be bounded as \(\alpha\) increases.

**Conjectured**, conditional on the internal paper **Source-claims** of SEED71qvzxnk, NL, NM and NN and their antecedents. Here and below two- and three-letter suffixes abbreviate SEED71qvzx followed by the lowercase suffix.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only ac1d78032 "$N" | grep -E '/YM-(R(369|373|375|388|398)-|SEED71qvzx(|m(d|j)|n[a-hk-n])-)'
~~~

### 1. What the high integration requires

In the chart NA (2) and NK (3) take
\[
 \begin{gathered}
 \lambda=t^{-1/2},\qquad d=b^{-1}\asymp\lambda^{2+\sigma},
 \qquad\sigma=2\alpha-2,\quad\theta=d/\lambda,\quad J=12,\\
 0\le\sigma<1/2,\quad 0<\tau<(1-2\sigma)/8,\quad
 c=\sigma+\tau,\quad\zeta=\sigma+3\tau,\qquad
 r=\lambda^{1+c},\qquad R=\lambda^\zeta.
 \end{gathered}                                                     \tag{2}
\]
Thus \(\sigma<c<\zeta<1/2,\ 2c<\zeta+\sigma\). All strict power savings absorb fixed powers of L as in NM. We write \(V(x+y)\) for the scaled full potential, including the log Jacobian, in \(v=\lambda(x+y),\ x=z+m\). The co-closed mean-zero inputs z, m, y have frequencies in \(S=[0,r),M=[r,R),H=[R,\infty)\) respectively, using \(\rho_\infty\). Use the same angular cutoff, thresholds and product domain in NK (3).

Fix an allowed angle and x. Use the actual unselected conditional law in H. Write \(\Psi\) for the negative log integral over H and \(\Phi\) for that over H and M together. Set \(G=P_HD^{-1},\ A=G^{1/2}\) for the positive Laplacian D and use zero extensions. We use the following consequences of the proofs in NH §§2–4 under (2).

* The high Hessian is at least \(D|_H/2\). The high mean in maximum norm is \(O_L(\lambda)\), the centered linear moments have the D metric, and the high maximum is \(O_L(1)\) in every fixed probability moment. The bootstrap in NH §2 uses \(\lambda\ll R^2,\ \theta\ll R,\ d\lesssim\lambda^2\) and the inverse condition \(\lambda R\ll r\), all valid by (2). Fixed-degree integrations by parts have negligible boundary terms as in NA §1.
* NN §1 and (2) apply to the high integral with the indicated direct test polynomials. In particular NH (4) holds for the cubic with an outgoing G, and the remainder in the recursive score \(\mathcal U=V'_H-Dy\) satisfies NH (5). Only the coordinate gradient of the unscaled determinant through degree two and its Hessian through degree one with the stated error are needed for that remainder. The inputs of NN include no assertions about a selected chart.

Two direct estimates are needed in addition to NN. We first remove the loss from the inverse at one high covariance input. We then control the fourth-order inverse remainder in a single-coordinate determinant derivative. The two improvements are uniform in x. Bounds on random norms below use any fixed probability moment.

### 2. One more integration by parts on a cubic

For low unit h, let \(R_h\) be the difference between \(V'[h]\) and its polynomial through grade three, modulo constants in y. Grade counts the power of \(\lambda\) with the tuple \(a/\lambda^2\) frozen. We have \(\|\nabla_y R_h\|_2\lesssim_L\lambda^4\) by NH §3. Thus its standard deviation costs \(O_L(\lambda^4/R)\) by the high variance inequality. The parts of another input after its first grade have standard deviation \(O_L(\lambda^2/R)\), by the same estimate and rooted bounds. We prove
\[
  |\operatorname{Cov}(V'[h],V'[k])-
     \operatorname{Cov}(V'[h]-R_h,V'[k]-R_k)|
       \lesssim_L\lambda^5+\lambda^6/R^2 .                           \tag{3}
\]
Here k is any low unit vector. Only its leading cubic tested against \(R_h\), and the exchanged pair, require work.

With \(S_3\) the third action derivative at the origin, set \(f=S_3[k,x+y,x+y]/2\). By NN (3) for the Gaussian inverse \(\mathcal R\),
\[
   w=G\nabla\mathcal R f=G S_3[k](x+y/2),\qquad
   \operatorname{Cov}(f,R_h)=
        E_H(w\cdot\nabla R_h)-\operatorname{Cov}(w\cdot\mathcal U,R_h)
\]
up to the negligible boundary errors. The original coefficient multiplying f is \(\lambda\). We have \(\|w\|_2\lesssim_L1\). For the centered term this follows from
\[
                        \|G S_3[k] A\|_{\rm HS}\lesssim_L1 .
\]
Indeed for each frequency of k the two high lengths in the Fourier sum are comparable. Both are at least R and their difference in radius is at most \(2R\). The cubic vanishes on constants. Thus the square costs at most a constant times the normalized inverse-fourth sum, and \(\|k\|_2=1\). Apply the high linear moment bounds row by row. In the x part, both inputs have \(\rho\le2R\) and the local cubic gains R by smooth low restriction, as in NA (11). Thus \(R^{-2}R\|x\|_\infty\lesssim_L1\). In the high mean part \(\|E_H y\|_\infty/R^2\lesssim_L\lambda/R^2\) suffices.

By NH (3)–(4) every entry of \(G\mathcal U\) costs \(O_L(\lambda+\lambda^2/R^2)=O_L(\lambda)\) in any fixed moment. Thus
\[
       \|\nabla(w\cdot\mathcal U)\|_2
          \le \tfrac12\|S_3[k]G\mathcal U\|_2+
                 \|\nabla\mathcal U\|_{\rm op}\|w\|_2
          \lesssim_L\lambda
\]
in second probability norm. The first term uses locality and sums the squared weights of k against individual second moments. In the second, \(\nabla\mathcal U=V''_{HH}-D|_H\) costs \(O_L(\lambda)\) by the local action and the bounded Jacobian Hessian. Poincaré therefore bounds the last covariance by \(O_L(\lambda^5/R^2)\), while the joined term costs \(O_L(\lambda^4)\). Multiply by the initial \(\lambda\) and add the already controlled terms to obtain (3).

### 3. A determinant row for a single output

In the notation of MJ (3) and NM §3, \(P\) projects onto gauge gradients and constants. The complement matrix is \(I+\Delta\), with uniformly bounded inverse N. Let K stand for any kernel in the fixed list of MJ §1. We use
\[
   \sup_j\|e_j^* K\Delta^2\|\lesssim_L\lambda R,\qquad
   \sup_i\|\Delta^2Pe_i\|\lesssim_L\lambda^2                         \tag{4}
\]
in every fixed high conditional moment. Here \(e_i\) denotes a component unit vector. The second bound is the single-column convolution estimate of NH §3 applied with \(s=|a|+\|v\|_\infty\lesssim_L\lambda\).

To prove the first let Q select \(\rho\le 4R\), including constants. Dyadically split y into bands \(y_q\) of \(\rho_\infty\) scale q from R up. As in NM (5), at fixed x one has \(\|y_q\|_\infty\lesssim_L q\) in moments. This uses \(\|E_H y\|_\infty\lesssim_L\lambda\ll R\) and the inverse diagonal bound \(Cq^2\). Consequently
\[
    \|\Delta(I-Q)\|+\|(I-Q)\Delta\|\lesssim_L\lambda .
\]
Indeed each \(P\operatorname{ad}(\lambda y_q) B_0P\) costs \(O_L(\lambda)\) by R369 (7). The remaining order minus one pieces have coefficients of size \(O_L(\lambda R+d)\) and the \(C-I\) term of MJ costs \(O_L(\lambda^2)\) against an order-zero projection.
For the restriction on the left, the linear x multiplier has frequencies \(\rho\le 2R\), so output above \(4R\) forces input above \(2R\). The pure angular term has constant coefficients. The remaining pieces of \(B_{\rm ang}\) with nonconstant multipliers cost \(O_L(\lambda d)\) before the order minus one bound \(O(1/d)\). These observations give the same bound in the opposite order.

We next show \(\sup_j\|e_j^* K\Delta Q\|\lesssim_L\lambda R\). For all terms except \(y_q\) with \(q>16R\) this follows from MJ (4) with their actual diagonal sizes \(O_L(\lambda R+d+\lambda^2)\). For \(q>16R\), the row of \(KP\) before the multiplier \(P\operatorname{ad}(\lambda y_q)B_0P\) may be smoothly restricted to frequencies comparable to q by support. Its first norm costs \(O(1/q)\). The diagonal costs \(O_L(\lambda q)\), and \(B_0 P Q\) has row second norms \(O(R)\) by the normalized inverse-square sum. This gives the asserted row bound. Inserting \(I=Q+(I-Q)\) between the two factors of \(\Delta\) now gives (4), since \(\|\Delta\|\le C\) and \(\sup_j\|e_j^*K\Delta\|\lesssim_L\lambda\).

For one coordinate derivative of the log determinant, use
\[
           N=I-\Delta+\Delta^2-\Delta^3+\Delta^2 N\Delta^2 .
\]
Each marked matrix is a bounded sum of \(P e_i e_j^*K\) with smooth local coefficients. By (4) the final term costs \(O_L(\lambda^3 R)\) uniformly in the coordinate. In the first four terms expand the diagonal coefficients in \((v,a)\) through total ordinary degree three. Discarded terms cost \(O_L(\lambda^4)\). Indeed the absolute kernels form cycles with at most four factors, and one coordinate is fixed. Use the rooted sums in NA §2 and the moment bound on the maximum of v. The local one-link determinant satisfies the same estimate by Taylor. Thus for the scaled gradient, retaining the determinant through grade four, the price is
\[
               O_L(\lambda^4 R+\lambda^5).                          \tag{5}
\]
Terms with ordinary degree through three but higher weighted grade use \(a=O(\lambda^2)\). Projection to a low coordinate costs logarithms only. The action Taylor error at this grade is \(O_L(\lambda^5)\) by locality and the high maximum moments.

### 4. Middle integration and the soft remainder

By (5) and NN (2), the difference of \(\Psi'\) from its formal coefficients through grade three in maximum norm is \(O_L(\lambda^4 R)\), since \(\lambda\ll R^2\). For the general \(\Psi''\) the difference is \(O_L(\lambda^4)\) in operator norm. Indeed use (3), NN (2), and the original direct Hessian-mean estimate of NH §3, \(O_L(\lambda^4 R)\) after grade four. The coefficient identification is NA (10). In (13) there, keep the exact \(Q_a\), whose terms beyond grade three in this comparison cost \(O_L(d^2)\subset O_L(\lambda^4)\).

The general joint comparison NK (5) and middle Hessian follow since \(\lambda^4\ll\lambda^2 R^2\) and \(\lambda R/r\ll1\). For the middle law given z use \(\mu=Em,\ e=dR,\ \eta=e/r\). As in NM §2 the powers of NH (10) are \(c-\sigma,\ \zeta+\sigma-2c,\ \zeta-\sigma,\ \zeta-c\), all positive. The changes for the mean equation NA (21) are now simpler. In the last error of the first inequality there use
\[
     O_L(\lambda dR^2+\lambda^3R^3+\lambda^4 R+d^2R).
\]
The first two terms are from the third-grade changes in NA (14). The last is for keeping \(Q_a\) exact. After dividing by \(\theta r^2\) their four exponents are
\[
      2\zeta-2c,\quad 3\zeta-\sigma-2c,\quad
               1+\zeta-\sigma-2c,\quad 1+\sigma+\zeta-2c .
\]
They are strictly positive by (2), in particular \(1+\zeta-\sigma-2c=1-2\sigma+\tau\). The other terms have the margins of NM §2. The continuation gives \(\|\mu\|_\infty\ll\theta\). The variance estimate NA (26) follows as in NM, since now the mixed Hessian error \(O_L(\lambda^4)\) in NA (13) after division by \(\lambda\) is \(o(e)\), by \(1-\sigma-\zeta>0\).

We may therefore apply NM §3 in its general range to the **direct** determinant Hessian term. Use (6) there for the transverse v-Hessian, with its Taylor polynomial in \((v,a)\). In two soft slots, (3), NN (11), NL (1) and this joint estimate replace NM (7) by
\[
 \big| E(\Psi''-\mathcal P)[h,h]\big|
 \lesssim_L \lambda^4(R^2+r+d)+\lambda^2 dR+d^3
        +\lambda^5+\lambda^4 d/r+\lambda^6/R^2.                      \tag{6}
\]
Here \(\mathcal P\) is the explicit part of NA (13). NN includes the covariance and high expectation at the truncated polynomial inputs with the actual high measure. The grade-four coefficient with its true sign is the one of NA (10), and NL bounds its two-loop part on the whole soft space. All terms of (6) are small compared to \(d^2\), with exponents
\[
  2\zeta-2\sigma,\quad 1+c-2\sigma,\quad 2-\sigma,\quad
  \zeta-\sigma,\quad 2+\sigma,\quad 1-2\sigma,\quad
                     1-\sigma-c,\quad 2-2\zeta-2\sigma .
\]
This step uses \(c,\zeta<1/2\). The rest of NM §4 uses \(\zeta>\sigma,\ c>\sigma\) and applies unchanged. In particular the mixed middle and high contraction in NA (27) is needed even here. Thus \(\Phi''\asymp D|_S\) and all three half-cutoff probabilities at each fixed angle have superpolynomial decay. No good-event restriction was inserted in a signed expectation.

### 5. Transfer of the estimate and its use in the weighted count

The reference width used in NK §2 must now be chosen after \(\sigma\). Take
\[
    a_0=1-\frac{1/2-\sigma}{8},\qquad D_0=\lfloor t^{a_0}\rfloor .
\]
MD gives pressure and chart coverage at \(D_0\), since \(.9375\le a_0<1\). Its sharp reference cutoff \(r_0=t^{-\gamma}\) has \(a_0-1/2<\gamma<a_0/2\). These inequalities are precisely the margins needed in the full linear test, the integrated angular estimate and the preliminary reflected comparison in NG §1. Thus \(\|Y\|_\infty\le C_P\lambda L\) and the reference commutator is \(O_L(\lambda/D_0^2)\) with any required polynomial success. Use those proofs with \(a_0\) and that cutoff throughout. The prior pressure cost on \([2D_0,4D_0]^4\) is bounded by a fixed constant times L before the failure exponent is chosen.

For the target periods \(b\le N_i\le2b\), the transfer of local events in NK §2 applies since \(b/D_0\to\infty\) by a power. With the same definitions \(n\asymp b/D_0\) and \(\omega_0\asymp n\lambda/D_0\), one has
\[
        n^2\lambda,\ b\omega_0=O(t^{\,2\alpha-2a_0-1/2})
                             =O(t^{-3(1/2-\sigma)/4}) .
\]
The number of centers is polynomial. Fix the reference failure exponent to absorb it and the pressure cost in the MA appendix (A6). This places ND on the same original array outside failure \(t^{-60}\).

ND gives the estimate \(C\lambda L^5 q+O_L(\omega_0)\) for the low projection at each threshold \(q=r,R\). This suffices for (3) of NK with strict interior margins since \(b\lambda r\asymp\lambda^{c-\sigma}\ll1\) and \(d\ll\lambda R\). The high component is \(o(R)\) by the full sup estimate and \(\lambda/R\ll1\). The original-law and fixed-angle estimates now meet at the cutoffs in NK §§3–4. All numerical margins there and in NK §5 persist. In particular \(t^{-9+5\alpha}\), \(b^6 t^{-60}\) and \(t^{-7+4\alpha}\) vanish. Apply the information bound, even-ring renewal and all-axes extension there. This proves (1).

For \(B_i=2m,\ \log m\asymp t\), let \(E_i=-m\log\lambda_i(U_B)\) in increasing order, \(h=s_b\), and \(F=z_B(h)\). In particular the excited tail beyond rank D satisfies
\[
         \sum_{i>D}e^{-E_i}\le e^F
                      \left(e^F/(D+1)\right)^{m/h-1}.
\]
At \(v_0=\lceil100t V_B\rceil\) a sufficient log rank for tail at most \(2^{-v_0}\) is \(O_\alpha(V_B L t^{-3\alpha})\) by NG (5). For rational t the deterministic bit work of SEED71qvzx, with \(b_{\rm alg}=\lceil t^6\rceil\), is at most
\[
       {\rm poly}(\operatorname{bits}(t),m)\,
               \exp[O_\alpha(V_B L t^{-3\alpha})]                     \tag{7}
\]
for the thermal enclosures to this precision, using NK §6 and \(4\alpha<5\). One may use a slightly larger fixed rational exponent below \(5/4\) for h.

**GAP.** At a physical width with \(\log m\asymp t\), (1) bounds the density by \(O_\varepsilon((\log m)^{-15/4+\varepsilon})\) for every fixed \(\varepsilon>0\). Its upper bound on total weight still depends exponentially on a power of the spatial side. Even the reduced algorithm (7) can have prohibitive cost. The proof gives no value of the retained sum, no sufficiently small physical threshold, and no continuum mass gap. There was no numerical contraction.
