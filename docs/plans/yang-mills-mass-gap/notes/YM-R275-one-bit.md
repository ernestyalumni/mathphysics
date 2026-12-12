# YM-R275 | One fair-prior test and a nearly conserved row bit

## Result

Use the periodic fundamental \(SU(2)\) Wilson ring of YM-R264 and YM-R273, at even time period \(m=2r\), spatial periods \(2m\) and coupling \(t>0\). Put \(S_j={\rm Tr}(T/\lambda_0)^j\) for the projected transfer at that fixed spatial geometry and coupling. Use
\[
             K_m=2\log S_m-\log S_{2m},\qquad
             D_h=\log(S_m/S_{m+r}),\qquad L_2=\log 2 .
\]
The full ring probability is \(\mu\), its spatial marginal is \(\rho\) and the opposite pair law is \(\mathcal P\). Entropies use natural logs.

Use just one step of YM-R273 from 1 to \(r-1\), of length \(d=r-2\). With \(0<q<1,\ qd\ge2\) put
\[
         \theta=\frac{q^3 d^2}{2t Q_0},\qquad Q_0=63/25 .
\]
Choose **one maximizer with two equal priors** in Section 1 below. It gives a centered scalar function \(g\) of the full field, a posterior statistic \(R\) in \([0,1]\), and heat quantities
\[
 \begin{aligned}
  U_s&=\langle g,e^{-s\mathcal L}g\rangle,\qquad
  V_s=\langle g,(I+s\mathcal L)^{-1}g\rangle,\\
  H_R(s)&=\text{the compressed average log return in (3) below}.
 \end{aligned}
\]
Here \(\mathcal L\) is the full Wilson gradient generator in the site-invariant sector even under time reflection about zero. All temporal links are retained. Its form is \(\langle f,\mathcal L f\rangle=\int |df|^2d\mu\) in the product unit round link metrics of YM-R271 and YM-R273.

* For \(m\ge1028,\ q=1/256\), the pressure premise \(D_h\le1/50\) and **any one** of
\[
           H_R(\theta)\le1/200,\qquad U_{\theta/2}\le1/25000,\qquad
                       V_{100\theta}\le1/19600                      \tag{1}
\]
imply \(K_m<1/20\).
* Along failures \(K_m\ge1/20\) with \(D_h\to0\) and \(m\to\infty\), take \(q=1/4\). Then
\[
       \liminf H_R(\theta)\ge L_2/2,\qquad
       \liminf U_{\theta/2}>1/5,\qquad
       \liminf V_{\theta/L_2}\ge1/4 .                              \tag{2}
\]
These statements hold for every choice of the indicated maximizer. The estimates do not require uniform mixing of all binary functions.
* Section 6 tapers the cut weights and lets the penalty approach one. Set \(1-q=\min(1/2,\sqrt\eta+1/d)\) for \(\eta=1-e^{-2D_h}\) or a specified upper bound on that quantity tending to zero on the same meshes. For the same failures the new maximizing sign mean and the mean posterior differ by \(o(1)\) in \(L^2(\mu)\). For each fixed \(\tau>0\), at \(s=\tau m^2/t\) the tapered quantities satisfy
\[
    \liminf H_R(s)\ge (2/3)L_2,\qquad
    \liminf U_s\ge2/3,\qquad \liminf V_s\ge2/3 .
\]
The centered mean posterior loses a vanishing fraction of its variance. The statistic is specified by the fair-prior optimization without choosing any source sign from transfer rows.
* The same failures give a deterministic spatial bit, formed from finitely many transfer rows at each size, with limiting lower variance at least \(2/9\) in the zero-one convention. Its opposite mismatch is \(O(D_h)\) and its fractional equilibrium covariance loss under the full heat at any fixed multiple of \(m^2/t\) tends to zero. This bit need not be fair. A three-class example prohibits a general assertion of nearly perfect persistence for an exactly fair deterministic bit.

## Labels

**conjectured**. Paper argument using the transfer and pressure estimates of YM-R264, the finite propagation estimate used there from YM-R254 and the observation and optimizer estimates of YM-R271 and YM-R273. Section 4 constructs just the few sets needed for the test. No full partition classification is needed. No measurement or formal replay.

## Evidence

### 1. One fair prior, one scalar observation and one fair sampled bit

Let \(C_j\) denote the pair of spatial slices at times \(\pm j\), with \(C_0=X\) and \(C_r=Y\) the single endpoints. In the optimization of YM-R273 Section 4 use exactly two priors, both \(1/2\), and the even compactly supported weight there. The objective divided by \(d\) is the prior mean of the weighted sum of Gaussian output divergences divided by \(d\), minus \(q\) times the prior mean input divergence. Denote its maximum by \(B_*\). Use the same sector as in that note, including all spatial center sectors. A maximizer exists with likelihoods \(h_\pm=1\pm f\) smooth and strictly positive, \(\int f\,d\mu=0\). For \(1\le j\le r-1\) put
\[
 f_j=\mathbb E_\mu[f\mid C_j],\qquad
 \omega_j=\begin{cases}
       1/(2d)& j=1,r-1,\\
       1/d &1<j<r-1 ,
 \end{cases}
 \qquad g=\sum_j\omega_j f_j .
\]
All uses here have \(d\ge2\). This is a single list of functions on the original ring, independent of any later choice of the source label at \(X\).

Independently draw \(J\) with probabilities \(\omega_j\). Reveal only \(R=(1+f_J)/2\), without the time tag. Under the fair maximizing ensemble its conditional probability for the positive label is exactly \(R\), by conditioning first on \((J,C_J)\). The same is true after dropping \(J\), by the tower property. The heat return in the Result is
\[
 H_R(s)=\mathbb E\log
      \left\|\mathbb E[k_{s/2}(U,\cdot)\mid R]\right\|_{L^2(\mu)}^2,
                     \qquad U\sim\mu ,                              \tag{3}
\]
where \(k\) is the invariant even full-ring heat kernel. Both expectations use the independent draw of \(J\) in the observation law. This formula works for atoms of the posterior statistic as well.

There is also an exactly fair binary observation. Draw a sign independently of the label given the field, with conditional mean \(g\), or equivalently draw \(J\) independently and sample the positive sign with probability \((1+f_J)/2\). Its output law under \(\mu\) is fair, and its two conditional input densities are \(1\pm g\). Its heat return (3) is \(\log(1+U_s)\), since the squared norms of \(1\pm e^{-s\mathcal L/2}g\) are both \(1+U_s\). In particular \(U_s\) uses the conditional mean of the sign. It is not divided by the variance of that mean. The variance of the sampled sign is one.

For a source sign \(A\) drawn at \(X\) with fair marginal, independent of the rest given \(X\), the actual-label argument of YM-R273 gives
\[
                  I(A:Y)-q I(A:C_1)\le B_* .                        \tag{4}
\]
Indeed conditioning on \(A\) gives the two physical likelihoods at \(C_1\). They are invariant and reflection even by the projected endpoint kernels, also for a probabilistically assigned label by integrating its assignment against \(X\). The Markov property and Gaussian split lower bound the average output benefit divided by \(d\) by \(I(A:C_{r-1})\ge I(A:Y)\). No optimization over source signs is needed for the definition of \(B_*\).

Write
\[
 \varphi(x)=\tfrac12[(1+x)\log(1+x)+(1-x)\log(1-x)] ,
 \qquad
 S=\sum_j\omega_j\int\varphi(f_j)\,d\mu .
\]
Then \(S\) is the maximizing label's information in \(R\). Its prior mean square-root energy is
\[
                 \bar E=\tfrac14\int |df|^2/(1-f^2)\,d\mu .
\]
By the optimizer inequality YM-R273 (8), and the noisy observation version of YM-R271 (1),
\[
               B_*\le S-\theta\bar E\le H_R(\theta).
                                                                    \tag{5}
\]
The first inequality permits our smaller time since \(qd\ge2\). The second uses the actual pointwise prior mean likelihood one. It can be applied to this particular observation after fixing the optimizing family, with the same kernel for both labels.

### 2. Energy forces persistence of the sampled bit

From the series with nonnegative coefficients
\(\varphi(x)=\sum_{n\ge1}x^{2n}/[2n(2n-1)]\), obtained by integrating the series for \({\rm arctanh}\), we have \(\varphi(x)\le L_2 x^2\) for \(|x|\le1\). Set \(M_0=\langle f,g\rangle=\sum_j\omega_j\|f_j\|_2^2\). By Jensen \(\|g\|_2^2\le M_0\), and \(\|f\|_2^2\le1\). If \(B_*\ge b>0\), (5) implies
\[
                     b\le L_2 M_0-\tfrac{\theta}4\|df\|_2^2 .
                                                                    \tag{6}
\]
Thus for \(s=\theta/(2b)\),
\[
   V_s\ge\frac{M_0^2}{\|f\|_2^2+s\|df\|_2^2}
       \ge\frac{M_0^2}{2L_2 M_0/b-1}\ge (b/L_2)^2 .                \tag{7}
\]
This is weighted Cauchy followed by the nonnegativity of \((L_2 M_0/b-1)^2\).

There is a useful direct heat version. For \(x\ge0\) the derivative of \((1-e^{-x/2})^2\) is \(e^{-x/2}(1-e^{-x/2})\le1/4\), so the square is at most \(x/4\). Split \(M_0\) at \(e^{-s\mathcal L/2} f\), use the spectral estimate on the remainder and use (6). For \(0\le a=s L_2/\theta\le1\), \(\rho_*=b/L_2\), we get
\[
 \sqrt{U_s}\ge M_0-\sqrt{a M_0(M_0-\rho_*)}
        \ge \frac{\rho_*}2(1+\sqrt{1-a}).
                                                                    \tag{8}
\]
The last step uses \(z=2M_0/\rho_*-1\ge1\) and \(z-\sqrt{a(z^2-1)}\ge\sqrt{1-a}\), by squaring. At \(s=\theta/2\), since \(L_2<7/10\), this gives \(U_{\theta/2}>(81/100)(b/L_2)^2\). The heat and resolvent here use a single designated scalar field \(g\).

### 3. Finite pressure and the constants in (1)

Write \(Z_m={\rm Tr}\,T^m\), \(a(x)^2=T^m(x,x)/Z_m\), and let \(dx\) denote spatial probability Haar. Then \(d\rho(x)=a(x)^2 dx\), and with \(H(x)\) the unit vector in \(L^2(\rho)\) given by
\[
         H(x)(y)=\frac{T^r(x,y)}{\sqrt{Z_m}\,a(x)a(y)},\qquad
         F(x,y)=\langle H(x),H(y)\rangle ,
\]
the density of \(\mathcal P\) relative to \(\rho\otimes\rho\) is \(H(x)(y)^2\). These rows are site gauge invariant and \(0\le F\le1\). Put
\[
        b_0=\mathbb E_{\rho\otimes\rho} F,\quad
        c_0=\mathbb E_{\mathcal P}F,\quad
        \delta=1-e^{-2D_h},\quad u_0=1/S_m .
\]
By YM-R264 (1) and Section 2, \(b_0\le u_0,\ 1-c_0\le\delta\), and
\[
      D_h\le1/50,\quad K_m\ge1/20
          \quad\Longrightarrow\quad
          1-b_0>9/20,\qquad \delta<1/25 .                          \tag{9}
\]

Choose a sign by a random Gaussian hyperplane through the normalized rows. This may be done in finite-dimensional projections approaching the identity. The continuous row image is compact, so the projected norms tend to one uniformly. Choose the positive sign on ties. Once all projected norms are positive, Fubini shows that for almost every hyperplane the ties have slice measure zero. For two fixed unit vectors of inner product \(v\) the disagreement probability is \(\arccos(v)/\pi\) by the uniform angle on their span, with the degenerate cases by continuity. Therefore in the limit the expected product of signs is \(2\arcsin(v)/\pi\). The bounded sign correlations converge in both pair measures by dominated convergence. On \(0\le v\le1\),
\[
                1-\sqrt{1-v}\le\frac{2}{\pi}\arcsin(v)\le v .
\]
The upper bound is convexity. For the lower bound use the chord lower bound for \(\sin\) on \([0,\pi/4]\) at \(\arccos(v)/2\).

Consequently the limiting expected opposite covariance of the sign is at least \(1-\sqrt{\delta}-b_0>1/4\) under (9). Thus there is one deterministic finite-dimensional row sign \(B\) with opposite covariance above \(1/4\). To obtain the fair source in (4), assign it conditional mean
\[
            \mathbb E[A\mid X]=
           \frac{B(X)-\mathbb E B(X)}{1+|\mathbb E B(X)|}.
\]
This is in \([-1,1]\) and centered, and \(\mathbb E[A B(Y)]>1/8\). One could also take a deterministic fair split by the upper half of \(\mathbb E[B(Y)\mid X]\). Indeed, subtract a median before pairing with any centered sign assignment. The upper-half choice maximizes the integral pointwise after this subtraction. Ties may be split using a spatial plaquette trace, which has no atoms because the slice law is equivalent to Haar and a single free link in that plaquette is Haar under the reference. This split also preserves gauge invariance.

For a fair sign \(A\) and any sign \(B'\), the difference of the two conditional probabilities of \(B'=1\) given \(A\) is \(\mathbb E[A B']\). Binary divergence from a fixed prior is at least twice the squared difference of probabilities by its second derivative, at least four. Hence \(I(A:Y)\ge I(A:B(Y))\ge\mathbb E[A B(Y)]^2/2>1/128\). By (4),
\[
                  B_*>1/128-L_2/256>1/200 .
\]
Here \(L_2<7/10\) follows already from the first four exponential terms at \(7/10\). The bound \(m\ge1028\) gives \(qd\ge2\). Equations (5), (7) and (8) now prove (1) of this note, since \((1/(200 L_2))^2>1/19600\) and \((81/100)/19600>1/25000\).

One also gets a finite deterministic sign with slow heat motion, possibly different from \(B\). Write \(v\) for the variance of a sign and \(e\) for its opposite disagreement probability. The same random hyperplanes have limiting mean variance at least \(1-b_0>9/20\) and limiting mean \(e\le\sqrt\delta/2<1/10\). Thus some sign has \(v-4e>1/20\), so \(v>1/20\) and \(2e/v<19/40\). For the centered sign at zero the fractional equilibrium covariance loss under heat at \(m^2/(600t)\) is below \(19/40+1/50<1/2\) for \(m\ge16\), by the propagation estimate in Section 4.

### 4. A few row sets as the pressure change goes to zero

Assume \(K_m\ge1/20\) and \(0<\delta\le1/200\). At \(\delta=0\) the nonnegative transfer spectrum forces every positive eigenvalue to be at the top. Strict positivity and simplicity then give \(S_m=1\), excluding failure.

With \(x_i=(\lambda_i/\lambda_0)^m\) let \(n=\#\{i:x_i\ge1/2\}\), counted with multiplicity. The mean of \(\sqrt{x_i}\) with probabilities \(x_i/S_m\) is \(e^{-D_h}\). Jensen gives \(S_{2m}/S_m\ge1-\delta\). Thus
\[
 \left|\frac n{S_m}-1\right|\le 2\delta,\qquad n\ge2 .               \tag{10}
\]
Indeed \(|x_i-{\bf1}_{x_i\ge1/2}|\le2x_i(1-x_i)\), and \(S_m\ge e^{1/40}>41/40\).

The symmetric integral operator with rows \(H\) is conjugate to \(T^r/\sqrt{Z_m}\) by multiplication by \(a\). Its norm is \(\sqrt{u_0}\) and its square has kernel \(F\). In particular
\[
 \int F(w,x)^2\,d\rho(x)\le u_0,\qquad
 \iint F(w,x)^2\,d\rho(x)d\rho(w)=S_{2m}/S_m^2\ge (1-\delta)u_0 .
\]
The first bound applies the operator to the unit row \(H(w)\). Put
\[
 d_w=u_0-\int F(w,x)^2d\rho(x),\qquad
 e_w=\int F(w,x)(1-F(w,x))d\rho(x).
\]
Both are nonnegative. For \(d_w\) the upper bound \(\delta u_0\) on the mean uses the displayed lower bound on the integrated square obtained by Jensen. For \(e_w\) it also uses \(b_0\le u_0\). Call \(w\) regular if \(d_w+7e_w\le64\delta u_0\). The regular set has mass at least \(7/8\).

Take \(h=\lceil n/3\rceil\). We can select \(2h\) regular anchors \(w\) with pairwise \(F(w,w')\le1/2\). In fact each regular anchor excludes mass at most
\[
 \rho\{F(w,\cdot)>1/2\}\le u_0+3e_w\le(1+192\delta/7)u_0
\]
since \(1-z^2\le3z(1-z)\) above \(1/2\). Before each choice there are at most \(2h-1\le3n/4\) exclusions, the integer inequality following by the three residues of \(n\) modulo three. Their total mass is at most
\((3/4)(1+2\delta)(1+192\delta/7)<7/8\) by (10). This proves existence by successive choices, without an upper bound on \(n\).

The sets \(B_w=\{x:F(w,x)>7/8\}\) are disjoint because they have open Hilbert radius \(1/2\) in the row metric and their centers are at distance at least one. They satisfy
\[
        (1-64\delta)u_0\le \rho(B_w)\le(1+20\delta)u_0 .
\]
For the lower bound use \(z^2\le7z(1-z)\) below or at \(7/8\), and for the upper bound use \(1-z^2\le(15/7)z(1-z)\) above it. By (10) a union of \(k\) of these sets has mass between \((1-66\delta)k/n\) and \((1+23\delta)k/n\).

For \(1\le k\le n/2\) chosen anchors let \(P(x)=\max_w F(w,x)\) over them. Then
\[
 \mathbb E_\rho P(1-P)\le\sum_w e_w\le(64/7)\delta k/S_m<5\delta,\qquad
 \mathbb E_{\mathcal P}|P(X)-P(Y)|^2\le2\delta .
\]
The second inequality follows from the Lipschitz bound one in the row metric and \(1-c_0\le\delta\). If two values \(z,z'\) give different answers at threshold \(\lambda\in[1/2,1)\), then
\[
 1-\lambda\le z+z'-2zz'=(z-z')^2+z(1-z)+z'(1-z').
\]
This follows by minimizing \(z+z'-2zz'\) on the cut rectangle. Hence the disagreement probability of the threshold bit at \(7/8\) is at most \(96\delta\). At \(1/2\) it is at most \(23\delta\), using \(k/S_m\le(1+2\delta)/2\) before rounding.

In particular take \(k=\lfloor n/2\rfloor\) and \(B={\bf1}_{P>1/2}\). The high-threshold sets give the lower mass bound. The sum of the exclusion bounds gives the upper one. Thus
\[
 (1-66\delta)k/n\le \mathbb E_\rho B\le(1+30\delta)k/n,\quad
 v_B={\rm Var}_\rho B\ge2/9-33\delta,\quad
 \Pr_{\mathcal P}(B(X)\ne B(Y))\le23\delta .                        \tag{11}
\]
Here \(k/n\in[1/3,1/2]\) and \(p(1-p)\) is 1-Lipschitz. If \(n\) is even or tends to infinity, along the failures with \(\delta\to0\) one can adjust to exact fairness on a set of vanishing mass by the atomless tie rule of Section 3. This changes the mismatch by \(o(1)\).

For a general bounded invariant bit \(B\), put \(f_B=B(X)-\mathbb E_\rho B\),
\(D_B(s)=\langle f_B,(I-e^{-s\mathcal L})f_B\rangle\). This is the loss of equilibrium covariance after time \(s\), equivalently the loss of variance of the heat-smoothed function at time \(s/2\). As in YM-R264 (7),
\[
 D_B(s)\le\tfrac12\mathbb E_{\mathcal P}|B(X)-B(Y)|^2+
        \frac{e^{3ts(\cosh\kappa-1)}}{2\sinh(\kappa m/2)}v_B
                 \qquad(\kappa>0).                                \tag{12}
\]
Both endpoint functions are separately invariant and reflection even. Compute first in the ordinary full heat using translation invariance, the contraction \(I-e^{-s\mathcal L}\) on the difference and YM-R254 (6) on the cross term. The full heat agrees with the restricted heat on these inputs. Bounded measurable bits follow by spatial \(L^2\) approximation. At \(s=m^2/(600t),\ \kappa=10/m,\ m\ge16\), the coefficient on \(v_B\) is below \(1/50\) as in YM-R264. The first term is twice the mismatch for signs and half the mismatch for zero-one bits.

For \(1\le z\le m/2\), use \(\kappa=2z/m,\ s=m^2/(24zt)\), so \(3ts(\cosh\kappa-1)\le z/2\). By concavity and monotonicity of the spectral loss, the bit in (11) satisfies for every \(\tau>0\)
\[
 D_B(\tau m^2/t)\le\max(1,24\tau z)
       \left(\tfrac{23}2\delta+\frac{e^{-z/2}}{1-e^{-2z}}v_B\right).
                                                                    \tag{13}
\]
Take \(\bar\delta=\max(\delta,e^{-m/4})\) and \(z=2\log(1/\bar\delta)\) for large \(m\). Along the failures the fractional loss is \(O_\tau(\bar\delta\log(1/\bar\delta))\). This test concerns the selected row bit. A proof that some arbitrary bit moves does not suffice.

### 5. The asymmetric source and the fair prior

Take two disjoint groups of \(h=\lceil n/3\rceil\) anchors. Both groups have \(h\le n/2\). The unions of the corresponding \(7/8\) sets have masses \(p_+,p_-\) between \((1-66\delta)h/n\) and \((1+23\delta)h/n\). Trim both unions to mass \(p=\min(1/2,p_+,p_-)\) by the invariant atomless rule. Each loses at most \(89\delta h/n\le45\delta\) and \(p\ge1/3-22\delta\). The mismatch of each indicator rises by at most \(90\delta\) by the two equal marginals. For the three-valued statistic \(Z\) recording the two trimmed sets and their complement we obtain
\[
             e=\Pr_{\mathcal P}(Z(X)\ne Z(Y))\le372\delta .
\]
The bound is used as \(\delta\to0\).

Assign the source sign \(A\) deterministically by the two trimmed sets, and by an independent fair draw on the complement. It is fair. With \(h_2\) denoting binary entropy,
\[
 I(A:X)=2pL_2,\qquad I(A:X)-I(A:Y)
    \le H(Z(X)\mid Z(Y))\le h_2(e)+eL_2 .
\]
The first inequality uses the independent assignment given \(Z(X)\). For the second, code the error indicator and, on error, which of two other cells occurred. In (4) use \(I(A:C_1)\le I(A:X)\). This gives
\[
                B_*\ge (1-q)2pL_2-h_2(e)-eL_2 .                    \tag{14}
\]
One could make the source deterministic and fair by bisecting the complement. In that case \(I(A:Z(X))=2pL_2\) still gives \(I(A:Y)\ge2pL_2-h_2(e)-eL_2\), but the input upper bound is \(L_2\). The randomized assignment keeps the sharper coefficient in (14).

Taking \(q=1/4\) gives \(B_*\ge L_2/2-o(1)\). Apply (5), (7) and (8) at fixed \(b<L_2/2\) and then let \(b\uparrow L_2/2\). In (7) the resolvent at \(\theta/L_2\) is at least the one at \(\theta/(2b)\). In (8) the limiting lower bound for \(U_{\theta/2}\) is at least \(81/400>1/5\). This proves (2).

### 6. Tapering the cuts forces a vanishing energy cost

For this section only, modify the **cut** weights in Section 1. Retain the same even Gaussian amplitude weight within each cut. Number the levels \(j=0,\ldots,d\) in this step, so level \(j\) means \(C_{1+j}\) and cut \(i\) runs from \(i\) to \(i+1\). Put
\[
 n_i=\min(i+1,d-i),\quad W=\sum_{i=0}^{d-1}n_i
     =\lfloor(d+1)^2/4\rfloor\ge d^2/4,\quad
 w_i=n_i/W,\quad \omega_j=(w_{j-1}+w_j)/2
\]
with \(w_{-1}=w_d=0\). Then \(\max_i w_i\le2/d\). In the normalized objective replace the uniform cut average by \(\sum_i w_i\Phi_i\), where \(\Phi_i\) is the amplitude-averaged Gaussian output divergence at cut \(i\). Retain the penalty \(q\bar D\) for prior mean input divergence \(\bar D\). Use the new maximizer and these \(\omega_j\) for \(f,g,R,S,\bar E,U_s,V_s,H_R(s)\), using \(f_j=\mathbb E[f\mid C_{1+j}]\) in this numbering. Write \(B_{\rm tap}\) for the resulting maximum. The proof of (4) uses each Gaussian output separately, so (14) applies to \(B_{\rm tap}\) for every \(0<q<1\).

For one input law of finite divergence \(D\) let \(D_j\) be its divergence at level \(j\), \(D_{[i]}\) the divergence on the two levels and their crossing temporal links, and put
\[
 L_i=D_{[i]}-D_i,\qquad R_i=D_{[i]}-D_{i+1},\qquad J_i=(L_i+R_i)/2 .
\]
For **every** root level \(j\), the two-sided chain rule gives
\[
            D\ge D_j+\sum_{i<j}R_i+\sum_{i\ge j}L_i .              \tag{15}
\]
Project first to the segment with all its crossing variables. Under the reference the two branches at the root are independent given the root and Markov away from it. Reveal the root first and then cross successive edges outward on each branch. Each conditional divergence is at least the one conditioned just on the preceding level by convexity, because the reference prediction uses that level alone. This proves (15) without assuming the input is Markov. In particular \(\sum J_i\le D\) by averaging the two endpoint inequalities.

Now average (15) using \(\omega_j\). The coefficient of \(L_i\) is \(\sum_{j\le i}\omega_j\), and the coefficient of \(R_i\) is its complement. The smaller equals \(n_i^2/(2W)\) since the sum on the nearer side counts \(1+\cdots+(n_i-1)+n_i/2\), divided by \(W\). Consequently
\[
                 D-\sum_j\omega_jD_j\ge W\sum_i w_i^2 J_i .         \tag{16}
\]
The power two in (16) matches the score estimate. In the proof of YM-R273 (3) keep the adjusted signal derivatives and the Gaussian amplitude weight unchanged and multiply each **score** by \(w_i\) in Cauchy. The squared derivative factor stays at most \(tQ_0\) on unit tangents. By the single-cut calculation of YM-R273 (2) the integrated squared score at cut \(i\) before multiplying by \(w_i^2\) is at most \(4J_i\). Thus for the weighted first variation \(F_{\nu,w}\) of the Gaussian benefit,
\[
            \int |dF_{\nu,w}|^2d\nu\le4tQ_0\sum_iw_i^2 J_i .
\]
The fixed-mean maximizer argument of YM-R273 Section 4 applies verbatim with first variation \(F_{\nu,w}\) and positive penalty \(q\). Differentiating its normalized likelihoods and dropping the squared posterior mean derivative gives \(\bar E\le(4q^2)^{-1}\overline{\int |dF_{\nu,w}|^2d\nu}\). Here the overline averages over the two maximizing inputs. By (16), with \(\Delta=\bar D-S\),
\[
                  \bar E\le\frac{t Q_0}{q^2 W}\Delta .              \tag{17}
\]
Since the Gaussian output is a channel of its triple, \(\Phi_i\le D_{[i]}\le D\). Also \(\sum_iw_iD_{[i]}=\sum_j\omega_jD_j+\sum_iw_iJ_i\). Hence
\[
 B_{\rm tap}\le(1-q)\bar D,\qquad
 B_{\rm tap}\le S-q\bar D+2\bar D/d,\qquad 0\le\bar D\le L_2 .        \tag{18}
\]

Choose
\[
        1-q=\min(1/2,\sqrt{\delta}+1/d).
\]
An available upper bound on \(\delta\) tending to zero can replace \(\delta\) here. Along the failures \(h_2(e)+eL_2=O(\delta\log(1/\delta))=o(1-q)\). Equations (14) and (18) imply
\[
 \bar D\ge(2/3-o(1))L_2,\qquad
 0\le\Delta\le (1-q+2/d)L_2-B_{\rm tap}=o(1).
\]
Here \(\Delta=o(1)\) already follows by dropping the nonnegative \(B_{\rm tap}\) from the upper bound. It is the lower bound on \(B_{\rm tap}/(1-q)\) that ensures the separate lower bound on \(\bar D\). In particular \(s\bar E=o(1)\) at **every** fixed \(s=\tau m^2/t\), using \(W\ge d^2/4\) and \(m/d\to2\). The posterior observation still has information \(S\). At any positive heat time the observation inequality gives \(H_R(s)\ge S-s\bar E\), proving the tapered log return bound.

Furthermore \(\bar D=\int\varphi(f)d\mu\), \(\varphi''(x)=1/(1-x^2)\ge1\), and \(\varphi(x)\le L_2 x^2\). Thus
\[
 \|f\|_2^2\ge\bar D/L_2,\quad
 \|f-g\|_2^2\le\sum_j\omega_j\|f-f_j\|_2^2\le2\Delta,\quad
 \|df\|_2^2\le4\bar E .
\]
The middle estimate uses conditional Jensen with the quadratic remainder. By the triangle inequality for the square root of \(I-e^{-s\mathcal L}\),
\[
   0\le\|g\|_2^2-V_s\le\|g\|_2^2-U_s
                \le\left(\sqrt{2\Delta}+2\sqrt{s\bar E}\right)^2 .   \tag{19}
\]
This proves both tapered variance bounds and a vanishing fractional covariance loss for the centered posterior mean. The fair **sampled** sign also has the heat return \(\log(1+U_s)\). Its sampling noise need not vanish. Equations (17) and (19) concern the maximizing mean and the mean posterior, without a claim of almost perfect persistence for a sampled sign.

### 7. Quantifiers and two tests of necessity

At \(m=LM\) even and \(t\sim a_0\log M,\ a_0>0\), one can apply (1) at any fixed multiplier \(L\) on arbitrarily fine meshes satisfying both its pressure bound and one of its three heat bounds simultaneously. The pressure reduction of YM-R264 Section 3 needs \(4\mid m\) for its finite length list, and \(16\mid m\) for the local insertion option. Its auxiliary rings keep the spatial size and coupling fixed. The test on the optimizer uses only the original ring.

For the asymptotic version take an unbounded list of fixed multipliers \(L\), each with an unbounded set of qualifying meshes \(M\). Suppose
\[
          \lim_{L\to\infty}\limsup_{M\to\infty} D_h=0
\]
on these lists. Use the **same** lists for the second test, with the declared pressure input or bound in the Section 6 choice of penalty for the tapered tests. For example at any one fixed \(\tau>0\) it suffices for the iterated upper limit of the tapered \(U_{\tau m^2/t}\) to be strictly below \(2/3\), or for the iterated lower limit of \(\|g\|_2^2-U_{\tau m^2/t}\) to be strictly positive. One can instead use the analogous tapered resolvent or a log return strictly below \((2/3)L_2\). For the untapered test at \(q=1/4\), an iterated upper limit of \(U_{\theta/2}\) at most \(1/5\) suffices by (2). For the row construction, any positive lower fraction of motion contradicts (13), and it suffices to test the selected bit only on the trigger \(n\ge2,\ 0<\delta\le1/200\). At the trigger the section's construction uses (10) with \(n\ge2\) given, without requiring a prior failure.

Each such pair of hypotheses gives \(K_m<1/20\) on all sufficiently fine qualifying meshes at each sufficiently large selected \(L\). Otherwise one could choose increasingly large \(L\) with arbitrarily fine failures, then a diagonal sequence satisfying the stated asymptotic bounds. The mesh threshold can depend on the fixed multiplier. No uniformity over all input priors, all binary functions, or all representatives of the maximizing set is needed. Any single maximizer at the prescribed prior on each box suffices.

Here are two abstract positive transfers. Both use strictly positive kernels at every finite size. They test only the inference from transfer data.

**An odd number of persistent classes.** Use three equiprobable classes times an independent uniform circle coordinate. Write \(P\) for conditional averaging within each class and \(\Pi\) for full averaging. Take \(T=(1-m^{-2})P+m^{-2}\Pi\). Its nonzero eigenvalues are one and \(1-m^{-2}\) twice. Hence \(S_m\to3,\ K_m\to\log3,\ D_h\to0\). The opposite pair law approaches uniform choice of one common class and two independent circle coordinates in total variation, by the three-by-three kernel of \(T^r\). For a deterministic zero-one bit with within-class masses \(p_i\) the mismatch is
\[
                    \tfrac23\sum_{i=1}^3p_i(1-p_i)+o(1)
\]
uniformly over the bit. Vanishing mismatch forces its mass to approach the set of multiples of \(1/3\), giving maximal limiting variance \(2/9\). An asymptotically fair bit has mismatch at least \(1/6-o(1)\), since \(\sum_i p_i=3/2+o(1)\) and the concave sum is minimized at the boundary with at most one fractional coordinate. A fair sign chosen solely from the circle can be forgotten completely. This distinguishes an existential slow sign from a designated arbitrary test.

Even for a randomized fair source, \(I(A:Y)\le (2/3)L_2\), by data processing through the class of \(X\) and the same minimization for \(\sum_i h_2(p_i)\). This is approached by class probabilities \(1,1/2,0\). These examples explain the balanced-source coefficient in (14). They do not assert optimality of the heat estimates.

**Pressure cannot simply be dropped.** On \(N_m=\lceil e^m\rceil\) equiprobable independent signs take the product of the single-sign kernels \(1+e^{-1}xy\) relative to the uniform probability. Then \(S_j=(1+e^{-j})^{N_m}\), \(K_m\to2\), \(D_h\to1\). On the \(m\)-ring the pair law factors, with single-sign opposite correlation \(2e^{-m/2}/(1+e^{-m})\). The tensor products of constant and sign functions diagonalize the conditional expectation between slices, so its centered norm is that same quantity tending to zero. No bit of nonvanishing variance has vanishing mismatch. Neither abstract transfer is identified with a Wilson model.

## Not done / not checked

GAP: At physical running we still lack a bound on the half-period pressure change and a simultaneous estimate of one of these heat or motion quantities on the required boxes. The fair-prior maximizer is specified by a variational problem and can depend on the full law. No unconditional physical trace seed, continuum limit or mass gap follows here.

## Resume here

For the tapered optimizer test the pairing in (19) against one admissible divergence on the original ring. A fixed fraction of posterior covariance loss would suffice along the common small-pressure meshes. Check whether the Markov-root estimate (16) can also reduce the cost of controlling the finite length comparisons.
