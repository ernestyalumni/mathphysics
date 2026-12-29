# YM-SEED71qvzxnu. A thermal count from the actual three-band law

## Statement

Use the periodic four-dimensional SU(2) Wilson integral with probability Haar and face price \(1-\operatorname{Re} U_f\) in unit quaternions. Let t denote coupling. At fixed spatial periods B, write \(V_B=\prod_{i=1}^3 B_i\) and \(U_B=T_B/\|T_B\|\) for the normalized positive transfer with site-gauge projection. Write
\[
   z_B(h)=\log\operatorname{Tr}U_B^h,\qquad
   K(h;B)=2z_B(h)-z_B(2h).
\]
Count every eigenvalue with multiplicity at this same coupling and spatial geometry. Let g be the log integral on the four periods N and \(p_\infty(t)\) its limiting value per site. Put
\[
       b=\lfloor t^\alpha\rfloor,\qquad s_b=2\lceil3b/4\rceil,\qquad L=\log t .
\]
The following are conditional conclusions for every **fixed** \(1\le\alpha<11/8\), for all sufficiently large t. The proof for \(1\le\alpha<4/3\) needs only the first of the two local integrations specified below.
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C_\alpha L\, V_B/b^3 &&(h,B_i\ge s_b),\\
 0\le g(N)/|N|-p_\infty(t)&\le C_\alpha L/b^4 &&(N_i\ge s_b).
 \end{aligned}}                                                    \tag{1}
\]
Here \(|N|\) denotes the product of periods. The bounds have no upper length restriction. The constants need not be uniform in the exponent.

**Conjectured**, conditional on internal paper **Source-claims**. Two-letter uppercase suffixes here stand for SEED71qvzx followed by the given lowercase letters. We use NP, NQ and NR for the first range, NS and NT in addition for the second range, and their antecedents. Essential earlier steps are the two-loop cancellation NC and NL, the chart estimates NA and NK, the information bound NF, the original-law comparison MD and NI, and the transfer and pressure arguments R388 and R398. Previous width exponents use a subset of these inputs. In particular NO covers the powers below \(5/4\) independently of NP–NT and NI.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 917df1149 "$N" | grep -E '/YM-(R(351|369|373|375|388|398)-|SEED71qvzx(|m(a|d|ft|j|l)|n[a-ik-t])-)'
~~~

### 1. The common inputs below the high band

Let \(\lambda=t^{-1/2},\ d=b^{-1}\asymp\lambda^{2+\sigma}\) where \(\sigma=2\alpha-2\). Put \(\theta=d/\lambda,\ R=\lambda^\zeta,\ r=\lambda^{1+c}\). In the first range use \(\sigma<2/3\) and \(0<3\tau<2/3-\sigma\). In the second use \(\sigma<3/4\) and \(0<3\tau<3/4-\sigma\). In both take
\[
    c=\sigma+\tau,\qquad \zeta=\sigma+3\tau .
\]
In particular \(2c<\zeta+\sigma,\ \lambda R/r=\lambda^{2\tau},\ \lambda/R\to0\). We write \(\ll\) for a strict power saving and permit fixed logarithmic powers in \(O_L\) estimates.

Use the ordinary product chart NK (3) with all twelve angle columns. On comparable periods \(b\le N_i\le2b\), write \(v=\lambda(z+m+y)\) in the ordinary co-closed mean-zero slice. In the maximum directional Fourier chord, S, M and H have respective ranges \([0,r),[r,R),[R,\infty)\). At each allowed angle a use the product of the three convex cuts
\[
        \|z\|_\infty<\epsilon\theta,\qquad
        \|m\|_\infty<R L^{12},\qquad
        \|\lambda y\|_\infty<c_*R .
\]
At \(x=z+m\) put \(V=tS_a(v)-j_a(v)\) with the full log Jacobian, \(\Psi=-\log\int e^{-V}dy,\ \Phi=-\log\int e^{-\Psi}dm\). Expectations \(E_H\) and E use these high and middle conditional laws respectively, at fixed angle. Use \(\mathcal P\) for the explicit part of NA (13), \(Q_a=S_a''(0)\) and D for the positive scalar Laplacian. Test the low Hessians in scaled variables.

The required conclusions of the high integration are
\[
\begin{aligned}
 V''|_H&\succeq D|_H/2,\qquad \Psi''|_M\asymp D|_M,\\
 |(\Psi''-Q_a)[h,h]|&\lesssim_L
                 \lambda R d_h+\lambda^2R^2
                         \quad(\|h\|_2=1,\ h\in S+M),\\
 \|P_M(\Psi''-\mathcal P)P_S\|&\ll\lambda dR,\\
 \|Em\|_\infty&\ll\theta,\qquad
 \|E(\Psi''-\mathcal P)\|_{S,S}=o(d^2),
\end{aligned}                                                       \tag{2}
\]
where \(d_h=\|D^{1/2}h\|_2\). The last norm is taken after averaging. In particular the two middle-law estimates do not require a pointwise soft curvature at each m.

In both ranges use the general error \(O_L(\lambda^4)\) after grade three in NP or NS, with NA (11),(13). Replace the \(\lambda^4 R^{-2}\) in the proof of NK (5) by this error. Then \(\lambda^4\ll\lambda^2 R^2\), so its second line, the second line of (2) here, and the joint lower and mixed inequalities NK (6) follow. This step does not require \(\lambda\ll R^2\). It precedes the middle mean continuation. The remaining low-law calculation uses \(e=dR,\ \eta=e/r\). The four ratios in NH (10) have respective powers
\[
                c-\sigma,\quad \zeta+\sigma-2c,\quad
                   \zeta-\sigma,\quad \zeta-c ,
\]
all strictly positive. In both cases the mixed precision of (2) suffices after division by \(\lambda\) in NA (25). We retain the middle covariance and third-moment estimates in NA (19)–(20) as checked in NP §6 or NS §4.

### 2. Signed comparison for the two ranges

**First range.** Apply NP §§1–6, in particular (15) and (16) there. They give the first four estimates of (2), including the mean continuation. In NP (19) use the quartic convention for the signed coefficient. Its low norm is \(O_L(1)\) by NQ (1) with \(u=\lambda x,\ \varepsilon=\lambda^2\). Use NR (1) for the discarded direct Hessian. Its hypothesis on the high score B is NP (4)–(5), and the middle hypothesis is now available. Thus
\[
 \|E(\Psi''-H_{\le4})\|_{S,S}
       \lesssim_L \lambda^5 R+\lambda^6/R+\lambda^6r/R^3 .           \tag{3}
\]
Here \(H_{\le4}\) is the formal scaled Hessian through grade four. Upon dividing by \(d^2\) the powers on the right are \(1+\zeta-2\sigma,\ 2-\zeta-2\sigma,\ 3+c-3\zeta-2\sigma\). All are positive since \(\zeta<2/3,\ c=\sigma+\tau,\ 3\tau<2/3-\sigma\).

**Second range.** Start with NS §§1–2. It gives the first three estimates of (2). In particular the first high mean bound at fixed x is now \(O_L(\lambda)\) by centering the quartic score term. While \(\|Em\|_\infty\le\epsilon\theta\), the middle and high centered tails and NS (5) give exactly the inputs of NT. The stronger case of NT (2), with the nonconstant transverse projector below R, supplies
\[
        \|E D_1\|_\infty\lesssim_L\lambda^5 R\ll\theta r^2,
\]
with \(D_1\) of NS (2) and exponent \(2+\zeta-\sigma-2c>0\) after division. Thus NS (3) and §4 close the mean continuation. This uses the joint bounds on the recursive errors after taking the actual high and middle moments. The mixed inequality was proved at fixed x before those bounds.

For NS (4) the high-score input of NR is available with \(b_1=O_L(\lambda)\) by NS (5). This is \(o(R)\) by a power, and NR §§1–4 otherwise need only \(d\lesssim\lambda^2\), the chart inverse and the preceding conditional bounds. Thus \(\|E D_2\|\lesssim_L\lambda^5R\). For the two formal terms use NQ (1) and (6) with \(n=4\) in the latter.
The negative signs in NS §6 are for the scaled negative log. No uniform smallness is required of the unaveraged \(D_2(x)\) relative to \(d^2\). This gives
\[
 \|E(\Psi''-H_{\le4})\|_{S,S}
   \lesssim_L\lambda^5 R+\lambda^{6+\sigma}/R+
                       \lambda^6r/R^3+\lambda^7/R^2+\lambda^6 .       \tag{4}
\]
The respective exponents after division are
\(1+\zeta-2\sigma,\ 2-\zeta-\sigma,\ 3+c-3\zeta-2\sigma,\ 3-2\zeta-2\sigma,\ 2-2\sigma\).
For the third use \(3-4\sigma-8\tau>0\). All are strictly positive.

**Both ranges.** The fourth-order difference from \(\mathcal P\) costs
\(O_L(\lambda^2 dR+\lambda^4(R^2+r+d)+d^3)\) by NP §8, in particular NL (1). Its powers after division are \(\zeta-\sigma,\ 2\zeta-2\sigma,\ 1+c-2\sigma,\ 2-\sigma,\ 2+\sigma\), all positive. This finishes (2).

### 3. The low Hessian and the unselected law

Apply the variance estimate NA (26) with the mixed precision in (2). The estimates used in (22)–(26) there need \(\lambda R\ll\eta,\ \eta^2\ll e,\ e\ll\theta^2,\ \eta\ll\theta\), checked in §1. The remaining error in the variance after multiplication by \(\lambda^2\) is \(C\epsilon^2 d^2+o(d^2)\). For the mean of \(\mathcal P\) apply the proof of NA (27). The terms \(\lambda^3R\theta\) and \(\lambda^3 R^{-1}\theta^3\) have powers \(\zeta-\sigma\) and \(2+\sigma-\zeta\) relative to \(d^2\).
The small terms depending on cutoff constants are bounded by \(C(\epsilon+\epsilon^2)d_h^2\) as in that proof, using the strict middle mean improvement for the middle factors.

In \(\Phi''[h,h]=E\Psi''[h,h]-{\rm Var}(\Psi'[h])\) the three remaining one-loop terms combine into
\[
 \lambda^2\left\{-j''_0(0)[h,h]+\tfrac12\operatorname{Tr}(G_* S_4[h,h])
        -\tfrac12\operatorname{Tr}(G_*S_3[h]G_*S_3[h])\right\},
          \qquad G_*=(P_H+P_M)D^{-1}.
\]
Here \(S_j\) are bare action derivatives at zero angle and field. The two mixed high and middle terms in the last trace come from the stationary quartic of NA (12), and the full Jacobian occurs just once. By NA §4 at the lower cutoff the bound is \(O_L(\lambda^2r^2)=o(d^2)\). Equations (3) or (4) and the fourth-order comparison in §2 replace the coarser remainder in NA §8. Hence \(\Phi''|_S\asymp D|_S\) by \(Q_a\asymp D\) after choosing the small constants.

Translation gives zero soft mean at fixed a. As in NA §8, the probability at fixed angle to exceed half any of the three cutoffs is bounded, with some fixed \(c_1>0\), by
\[
 C |N|\big[\exp(-c_1\theta^2/r^2)+
          \exp(-c_1 L^{24})+\exp(-c_1 R^2/\lambda^2)\big].
\]
It is smaller than any inverse power. This bound is on the unselected chart law. Coverage on the original Wilson probability is a separate step.

### 4. Coverage, information and renewal

Use the completed MD reference at \(D_0=\lfloor t^{.999}\rfloor\). The reference calculations in NK §2 through the transfer by the MA appendix are unchanged. In particular the co-closed potential has size \(C_P\lambda L\), and the angular commutators cost \(O_L(\lambda/D_0^2)\) after reflection. The simultaneous occurrence of the patches on the actual target array can have any fixed polynomial confidence. Indeed MD gives the reference pressure bound first. The MA appendix (A6) then takes the desired confidence by increasing the reference failure exponent. There are polynomially many patches and tests, and eventually \(b\ge4D_0\). This is the input event ND (1) required by NI.

Put \(n=\lceil128b/D_0\rceil\). We need a signed estimate on jumps in the periodic field here, since summing over \(n^2\) patches in absolute value need not work. The pressure hypothesis NI (6) for arbitrary periods at least \(2D_0\) follows from MD. We have
\[
   n^2/D_0=O(t^{2\alpha-2.997}),\qquad
          n\lambda=O(t^{\alpha-1.499}) .
\]
Both vanish by powers throughout the stated range. Use NI §§6–7 with the rectangle loss parameter there equal to one. It is distinct from the Fourier threshold r here. With failure at most \(t^{-60}\) this gives the geometry of ND in the actual law, with
\[
 v=d_1^*T_0+w,\qquad
      \|T_0\|_\infty\le C\lambda L,\qquad
      \|w\|_\infty\lesssim_L\lambda/D_0 .
\]
The specific single logarithm in the first bound follows from NI §6 and ND (12) with the original \(C_P\lambda L\) patch potentials. The variations of the gluing weights go into w. The obtained angles lie inside the region of NK §2.

Sharp restriction below \(q=r,R\) has maximum cost \(C\lambda L^5 q+O_L(\lambda/D_0)\) by the derivative bound in NK §2 and the rectangular first norms. Since
\[
        b\lambda r\asymp\lambda^{c-\sigma},\qquad
        b\lambda/D_0=O(n\lambda),\qquad (D_0R)^{-1}\ll1 ,
\]
the soft and middle parts are within their required margins. In particular \(5<12\) in the middle cutoff. The full maximum and \(\lambda\ll R\) place H inside its margin.

Apply NF with NK §§3–4. The deterministic inverse and injectivity estimates use the same small number \(\epsilon+\lambda R L^{12}/r+c_*\). Equations (2) and §3 above give NK (6) for both splits and the final curvature for the unobserved soft band. In the successive conditional entropy bounds a band of threshold \(\omega\) contributes an upper cost \(C/(t\omega^2)\) in unscaled gradients. The mixed bound in NK (6) cancels this loss on lifting the conditional squared amplitude. The strict observation schedule leaves the upper band untouched at that step. These are exactly the assumptions for the same NF argument. Under binning at \(t^{-9}\) the oscillation costs \(O(t^{-9+5\alpha})=o(1)\), and \(b^6t^{-60}=o(1)\) pays the selector and fallback. Thus NK (7) holds with a constant depending on the fixed powers.

Use R388 (2) and the even-length schedule NK §5 at \(h_0=s_b\). Its shortest step has order at least \(bt^{-1/4}\), the error sum is bounded by \(C_\alpha(L+\sum_{j\ge0}(3/4)^{7j/8})\) and the terminal cost \(O(t^{-7+4\alpha})\) vanishes. This proves \(z_B(s_b)\le C_\alpha L\) for all triples in \([b,2b]^3\). The separate convexity and monotonicity argument R398 §2 as applied in NK §5 now yields both conclusions in (1). This passage first bounds the extensive remainder on the corner boxes with lengths \(s_b,2b\), and then uses the secants one axis at a time. It never asserts monotonicity for a simultaneous enlargement of space and time.

### 5. Consequences for the matrix count

Use \(B=(2m,2m,2m)\), \(\log m\asymp t,\ h=s_b,\ F=z_B(h)\). In the list \(E_i=-m\log\lambda_i(U_B)\) sorted from the ground energy zero, the true tail at integer rank D obeys
\[
     \sum_{i>D}e^{-E_i}
     \le e^F\left(\frac{e^F}{D+1}\right)^{m/h-1}.
\]
Indeed \(\sum e^{-hE_i/m}=e^F\), and every tail entry to the same fractional power is at most its average bound \(e^F/(D+1)\). Hence at \(v_0=\lceil100t V_B\rceil\), choosing
\[
            \log D\ge\frac{m F+h v_0\log 2}{m-h}
\]
suffices for omitted weight at most \(2^{-v_0}\), and a sufficient log rank is \(O_\alpha(V_B L\, t^{-3\alpha})\). Pad by zero eigenvalues when necessary.

For rational t use SEED71qvzx (1)–(2) at that precision with \(b_{\rm alg}=\lceil t^7\rceil\). The three terms in its log work apart from polynomial factors have bounds
\[
          O(t^8m^2),\qquad O_\alpha(V_B L\,t^{-3\alpha}),
             \qquad O_\alpha(V_B t^{\alpha-6}).
\]
Since \(4\alpha<6\), the deterministic bit work and matrix side are at most
\[
       {\rm poly}(\operatorname{bits}(t),m)
            \exp\!\big[O_\alpha(V_B L\, t^{-3\alpha})\big].           \tag{5}
\]
Use a fixed rational exponent strictly between the desired exponent and its upper endpoint for h if necessary. This gives the same upper bound and does not require knowing F in advance.

**GAP.** For every fixed \(\delta>0\), the log work from (5) apart from input bit length, and K itself, have upper bounds \(O_\delta(V_B(\log m)^{-33/8+\delta})\). The shorter first argument gives \(4\) in place of \(33/8\). This is still much larger than an absolute tolerance on K at the physical volume. No small upper bound on the retained weighted count, acquisition of a physical seed, bound on the remaining signed interval or continuum gap is asserted. This is a paper estimate only.
