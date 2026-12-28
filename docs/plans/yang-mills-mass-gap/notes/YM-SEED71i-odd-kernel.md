# YM-SEED71i. A finite degree window for the Wilson sign before conditional averaging

## Result

For each one-bit mask of SEED71, cancel the common even pressure in the true connector odds. The signed integrand on the local hidden orbit has a bounded polynomial expansion in the longitudinal shell links. For fixed \(0<\epsilon<1/8\), retain only degrees \(s+2n\) in the expansion with
\[
 \left\lfloor(1/4-\epsilon)s/\beta\right\rfloor<n
              \le\left\lceil(3/2+\epsilon)s/\beta\right\rceil .
\]
The powers here count the **nominal** degree of a factored polynomial, before expanding its lower powers or reducing on the spheres. Under the actual joint law the error in mean absolute value is at most \(C_\epsilon\exp(-c_\epsilon s/\beta)\) for large \(\beta,s\). The estimate survives conditional averaging with the true observed history.

Before that average, any approximation in the SEED71h small-degree range with the prescribed norm budget has absolute error at least \(1-o(1)\) when \(\beta,s/\beta\to\infty\), even with coefficients from the local hidden orbit. After averaging, the coefficients themselves depend on the observed longitudinal links. The remaining signed average is open. Section 5 gives its exact two-copy test and the extra requirement for the unclipped log odds.

## Labels

**Conjectured** pending independent review. **Source-claims** for the one-bit chart, conditional flips, normalized transfer comparison and SEED71h. The PI's signed pressure target motivated canceling the even term first. The PI emphasized the local orbit restriction, the count interpretation, the clipped odds distinction and the deleted layer disintegration. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps R552ch-wilson-seam SEED41e-odds SEED71-actual-pins SEED71c-sign SEED71d-blanket SEED71h-longitudinal
do
    git show 1a758cb2f:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The common pressure and the correct orbit

Keep the original periodic SU(2) Wilson law on sides \(4s,8s,8s,8s\), integer \(s\ge8\), density proportional to \(\exp(-\beta\sum c_f)\) against product probability Haar, \(c_f=1-\operatorname{Re}U_f\) in unit quaternions. Use one of the three one-bit spatial parities, active index j. Let P be the earlier pins, F the free links in the closed radius-one cell neighborhood, and \(D_\partial\) the distance-two links sharing a face with F. As in SEED71c–d use
\[
 K=S\kappa([K]),\quad S=\pm1,\quad B=(P,W,[K]),\quad
 Y=(B,D_\partial)=(Y_0,V),\quad m=E[S\mid Y],\quad
 \Lambda=2\operatorname{atanh}m .
\]
Here K is the straight connector, W the framed squares and short contact transports. S is fair given B. \(V=(V_e)\) lists the \(M=54s^2\) longitudinal shell links per level \(L_r\), \(x_j=r\) from 0 through \(s-1\), and \(Y_0\) keeps all remaining data in Y. In particular
\[
 |\Lambda|\le2\beta M,\qquad
 \tfrac12 E m^2\le I(S;D\mid B)=I(S;D_\partial\mid B)
                                      \le(\log2)E m^2.             \tag{1}
\]

Each e is on a first outside plane of the transverse box \([-s,2s-1]^3\), with both other transverse coordinates inside. Exactly one incident square touches F. It uses the parallel inward neighbor at r and the two transverse edges at r and \(r+1\). In any other square the outside coordinate persists or moves farther out. This includes the last level, where a transverse edge in the crossing square can be pinned. Thus for the crossing squares \(\Gamma_r\) of SEED71d §3 write
\[
 H_r=\beta M z_r,\qquad z_r=M^{-1}\sum_{e\in L_r} V_e\cdot X_e
            =1-M^{-1}\sum_{f\in\Gamma_r}c_f .
\]
Each unit staple \(X_e\) is read from \(U_F,Y_0\), with inversion absorbed by the quaternion inner product. The hidden flip \(T_r\) negates the free longitudinal links at r. It preserves Y, reverses S, and negates exactly the staples on that level among the \(X_e\).

Delete just these \(Ms\) face factors and denote expectation by \(E_0\). Given Y, the remaining factors involving F read only \(U_F,Y_0\). Indeed every external link of such a factor is in the sufficient shell, and all F interactions with V have been removed. The B constraint uses only \(U_F,P\). Disintegration therefore gives the same \(E_0\) law of \(U_F\) given Y as given \(Y_0\). The deleted law is invariant under every \(T_r\). At the observed \(V=v\), holding v as a parameter inside both integrals, put
\[
 C(v)=E_0[\prod_r\cosh H_r(v)\mid Y_0],\qquad
 A(v)=E_0[S\prod_r\sinh H_r(v)\mid Y_0].
\]
Averaging the restoring factor over the flips gives the two sign masses proportional to \(C(v)\pm A(v)\). Consequently
\[
 \begin{split}
 m&=A(v)/C(v),\qquad \Lambda=\log(1+m)-\log(1-m),\\
 Z&=([U_F]_{\langle T_r\rangle},Y_0),\qquad
 U=S\prod_r\tanh H_r=E[S\mid Z,V],\qquad m=E[U\mid Y].
 \end{split}                                                       \tag{2}
\]
Indeed the orbit weights in the original law are proportional to \(\prod e^{\pm H_r}\) at a representative. The posterior of the orbit itself has density \(\prod\cosh H_r/C(v)\) relative to the deleted orbit law at \(Y_0\). This density remains inside every conditional average below. Equation (2) cancels the common log pressure without expanding its numerator and denominator separately.

For later use put \(U_\infty=S\prod_r\operatorname{sgn} z_r\), with sign zero at zero. SEED71d (6) gives
\[
 E|U-U_\infty|\le 1-EU^2\le C s e^{-c\beta M}                       \tag{3}
\]
for sufficiently large \(\beta\). In \(U_\infty\) the two sign changes under each hidden flip cancel.

### 2. Why a low-degree truncation before averaging fails

Write \(a=(1+6\beta)^{-1}\). Let \(p=p(Z,V)\) be a polynomial of degree at most \(s+2b\) in V with \(0\le b\le as/10\) integer, with integrable supremum norm over all unit assignments of V at fixed Z. Then
\[
 \boxed{\displaystyle E|U-p|\ \ge\ 1-C s e^{-c\beta M}
                       -e^{-as/4} E\|p\|_{\infty,V}.}               \tag{4}
\]

The site gauge equal to \(-1\) on \(r+1\le x_j\le4s\) and \(+1\) elsewhere acts on F precisely by \(T_r\). Its return seam misses the local arc. It fixes Z, reverses S and negates just \(L_r\) in V. Thus in \(E[Sp]\) one can project p to its odd part in every layer, with no increase in the norm. This step relies on the **local** quotient in (2). The gauge need not preserve links at the remote seam, so arbitrary coefficients on the full lattice complement modulo the hidden flips are excluded.

Now condition on all lattice links off V. These fix S and Z. The V layers are independent at this conditioning because a square with two longitudinal edges has both on the same level. The SEED71h §§2–3 comparison applies to the projected polynomial. In brief, each link mean has norm at most \(e^{-a}\). Interpolate each layer law from a law with these means scaled by \(e^a\) to the original law, with mixture parameter t. Every surviving monomial has at least \(s-b\) linear layers. The resulting expectation has a factor \((1-t+t e^{-a})^{s-b}\), with residual degree at most b. Extrapolating the residual from \([0,1/2]\) to 1 costs at most \(6^b\), giving the bound \(e^{-as/4}\|p\|_{\infty,V}\) there. Finally \(E[Up]=E[Sp]\) by (2), and \(E|U-p|\ge E[U(U-p)]\). This proves (4).

The same conclusion holds with the last price replaced by \(e^{-as}\) times the expected sum of the factor norm budgets for the already charged contraction products of SEED71h §4 with Z-dependent parameters. This uses layer independence only after fixing all links off V. The obstruction concerns approximation of U in absolute error. It gives no lower bound for approximation of m by a visible polynomial.

### 3. Two Wilson estimates for the crossing costs

Let \(0<\epsilon<1/8\) be fixed. Write \(J(u)=\int e^{-u(1-\operatorname{Re}v)}\,dv\) for probability Haar. For all sufficiently large \(\beta,s\), outside probability \(C_\epsilon e^{-c_\epsilon Ms}\),
\[
 (1/4-\epsilon/4)s/\beta\le \sum_r(1-|z_r|)
       \le \sum_r(1-z_r)\le(3/2+\epsilon/4)s/\beta.                \tag{5}
\]
In addition for each fixed \(0<\gamma<1\),
\[
             \Pr(\max_r(1-z_r)>\gamma)\le s e^{-c_\gamma\beta M}    \tag{6}
\]
for sufficiently large \(\beta\).

For the upper bound use the simultaneous softening of SEED41e (3) with \((1-t)\beta\) in place of \(\beta/2\). For \(0<t<1\) and any n of these faces,
\[
 E\exp(t\beta\sum_{f}c_f)
   \le [J((1-t)\beta)/J(\beta)]^n\le(1-t)^{-3n/2}.                 \tag{7}
\]
All faces cross steps of the j transfer. The modified normalized convolution multipliers decrease by R428c K3a §1. With the same magnetic half weights and gauge projection the steps lie between zero and the original step in operator order. Their Schatten norms at exponent \(8s\) are bounded by that of the original step, so trace Hölder on the \(8s\) steps gives the first inequality. For the second, the Haar cost density is proportional to \(\sqrt{x(2-x)}\) on \([0,2]\). Rescale by \(1-t\) in the numerator. The same density gives \(u^{3/2}J(u)\to c_0>0\) by dominated convergence. Take small fixed t in (7) with \(n=Ms\), using \(-\tfrac32\log(1-t)=3t/2+O(t^2)\). Taking \(t=1/2\) on each level gives (6).

For the lower bound the poles \(X_e\) may be **any** unit vectors determined off V, even with extra randomness conditionally independent of V given that complement. Fix signs \(\sigma_r\) and put \(D_\sigma=\sum_{r,e\in L_r}(1-\sigma_r V_e\cdot X_e)\), with the sum over levels and their edges. Color V by transverse site parity. No two links of one color share a plaquette. Conditional on all links except one color, those links have independent Haar tilts \(e^{h\cdot v}/\int e^{h\cdot v}dv\) with \(|h|\le6\beta\). For any fixed unit pole w and \(t>0\),
\[
 E_h e^{-2t\beta(1-v\cdot w)}
       \le J((6+2t)\beta)/J(6\beta).
\]
At fixed field length the integral is maximal for h along w, by monotonicity of the spherical exponential integral in the length of \(h+2t\beta w\). Along this axis the expectation increases with field length by nonnegative covariance of two increasing functions of \(v\cdot w\).

Apply Cauchy–Schwarz between the two colors, integrating each squared factor conditionally as above. This yields
\[
            E e^{-t\beta D_\sigma}
             \le [J((6+2t)\beta)/J(6\beta)]^{Ms/2}.                \tag{8}
\]
The limiting log bound per face is \(-\tfrac34\log(1+t/3)=-t/4+O(t^2)\). First choose small positive t depending on \(\epsilon\), then take \(\beta\) large. The probability of \(D_\sigma<(1/4-\epsilon/4)Ms/\beta\) is at most \(e^{-c_\epsilon Ms}\). Minimizing over the \(2^s\) choices gives \(M\sum(1-|z_r|)\). The union cost is absorbed since \(M=54s^2\). This proves (5). Only the lower bound has been extended to arbitrary off-V poles.

### 4. The signed expansion and both tails

Define, with \(c_n=4^{-n}\binom{2n}{n}\) in this section,
\[
 U_b(Z,V)=S\Big(\prod_r z_r\Big)
       \sum_{\mathbf n\ge0,\ |\mathbf n|\le b}
               \prod_r c_{n_r}(1-z_r^2)^{n_r},\quad
 b_-=\lfloor(1/4-\epsilon)s/\beta\rfloor,\quad
 b_+=\lceil(3/2+\epsilon)s/\beta\rceil .                            \tag{9}
\]
This formula is independent of the representative of Z. It is odd in every V layer, has degree at most \(s+2b\), and is bounded in absolute value by 1 on the full layer domain. For nonzero \(z_r\) take auxiliary independent counts conditional on the z values with probabilities
\[
 \Pr(N_r=n\mid z)=|z_r|c_n(1-z_r^2)^n,\qquad
 E[w^{N_r}\mid z]=[1+(1-w)(1-z_r^2)/z_r^2]^{-1/2}.
\]
These are normalized by the binomial series, with the generating function on \(0\le w<(1-z_r^2)^{-1}\) and the constant case interpreted directly. Thus \(U_b=U_\infty\Pr(\sum N_r\le b\mid z)\). Zero z gives zero in (9) and in \(U_\infty\). Independence is solely a device for summing coefficients at a fixed field.

There are constants depending only on \(\epsilon\) for which
\[
 E|U_{b_-}| + E|U_\infty-U_{b_+}|
                   \le C_\epsilon e^{-c_\epsilon s/\beta}.        \tag{10}
\]
For the first term set \(w=e^{-t}\), \(p=1-w\). Weighted arithmetic–geometric mean gives
\[
             [(1-p)+p/|z_r|^2]^{-1/2}\le |z_r|^p
                                      \le e^{-p(1-|z_r|)}.
\]
Outside the lower exception in (5), the lower tail through \(b_-\) costs at most
\[
 \exp\{[t(1/4-\epsilon)-(1-e^{-t})(1/4-\epsilon/4)]s/\beta\}.
\]
This proves exponential decay for small fixed positive t, including the uniform version of the first term for arbitrary off-V poles.

For the upper tail choose \(w=e^t\). On \(1-z_r\le\gamma\) the log generating function is at most
\[
      (e^t-1)(1-z_r)\,[1+O(\gamma)]
\]
uniformly for \(0<t\le1\) and small \(\gamma\), by the displayed formula. Choose \(\gamma\), then t, so
\((e^t-1)[1+O(\gamma)](3/2+\epsilon/4)<t(3/2+\epsilon)\).
The upper tail beyond \(b_+\) has the required bound by (5)–(6). The exceptional probabilities in (3), (5), (6) can all be absorbed by enlarging the constants in (10).

### 5. A visible trial and the unpaid signed term

Use
\[
 \begin{split}
  T(Z,V)&=U_{b_+}-U_{b_-},\qquad R(Y)=E[T(Z,V)\mid Y],\\
  g(Y)&=2\int U_b(z,V)\,\mathcal L(Z\mid Y_0)(dz),\qquad
                    b=\lfloor as/10\rfloor .
 \end{split}                                                       \tag{11}
\]
Here z in the last integral is an orbit argument. The integral there freezes only the low part, using a fresh sample of the actual local orbit given \(Y_0\), independent of V at that conditioning. This produces a visible charged polynomial of degree at most \(s+2b\) and supremum at most 2. To apply (8) to its poles, first fix the full complement of V and draw this fresh sample using \(Y_0\) alone. Thus the selected links keep their conditional laws. Use any measurable representative of the sampled orbit. Since \(b\le b_-\), the uniform lower-tail estimate in (10) applies.

For \(\delta=C_\epsilon e^{-c_\epsilon s/\beta}\), increasing constants as necessary, we obtain
\[
 E|g|+E|U-T|+ E|m-R|\le\delta,\qquad
             |T|,|R|\le1,\qquad E|T|\ge1-\delta .                 \tag{12}
\]
In particular both the true projected low term and its frozen substitute are small by absolute estimates. There is no such substitution for T. Exactly
\[
 \left|E m^2-E R^2\right|\le2\delta,\qquad
 E R^2= E[T(Z_1,V)T(Z_2,V)],                                     \tag{13}
\]
where the two local orbits are drawn independently from their **common posterior given Y**, including the even tilt of (2). The visible layers are shared. This is a nonnegative mean of signed products. The mean of their absolute values is at least \(1-2\delta\) by (12). The degree in (9) supplies no degree bound on R after the posterior integration.

For the log odds this gives an explicit first remainder estimate
\[
 \begin{split}
 E|\Lambda-g| &\le C E|R|+2\beta M\,\Pr(|R|>1/4)
                                  +C(1+\beta M)\delta ,\\
 |E[m\Lambda]-E[R\Lambda]|&\le 2\beta M\delta .                    \tag{14}
 \end{split}
\]
Indeed on \(|R|\le1/4,\ |m-R|\le1/4\), \(|\Lambda|\le C|m|\). Apply (1) and Markov on the remaining set. For example \(E R^2=o(1/(\beta M))\) and \((1+\beta M)\delta=o(1)\) suffice for the requested approximation.

A sharper characterization avoids paying the extreme log odds everywhere. For any visible polynomial p within the degree budget, SEED71h and the sign of the odds give
\[
 2 E m^2 \le E[m\Lambda]\le E|\Lambda-p|
                     +e^{-as/4}E\|p\|_{\infty,V},\qquad
 E|\Lambda|\le C\sqrt{E[m\Lambda]}+2E[m\Lambda].                   \tag{15}
\]
For the last bound split at \(|m|=1/2\). Thus existence of an approximation with both prices vanishing forces \(E|\Lambda|\to0\). Conversely this suffices by (11)–(12) when \(s/\beta\to\infty\). When \(\beta M\delta\to0\), the equivalent signed condition is \(E[R\Lambda]\to0\).

For the sign information alone use \(\Lambda_L=\max(-L,\min(L,\Lambda))\) with any **fixed** \(L\ge2\). Then \(m\Lambda_L\ge2m^2\) and \(|\Lambda_L|\le C_L |m|\). Equations (1), (12)–(13) show that \(E R^2\to0\) is necessary and sufficient at \(s/\beta\to\infty\). This also suffices to approximate the clipped odds with g. The full pressure test is stronger in general. In an abstract fair binary experiment one can give \(\Lambda=\pm n\) probabilities \(1/(2n)\) each and zero otherwise, then draw S with mean \(\tanh(\Lambda/2)\). Information vanishes while \(E|\Lambda|=1\). This is a calibration of (15) only.

### 6. An equivalent signed integral without a pointwise denominator

One can also eliminate the v-dependent denominator from the absolute test. Let O be the raw links outside F and V, and \(\mathcal H_0=\sigma(Y_0,O)\). These are **not** the full complement used for layer independence in §2. Under the deleted law the conditional joint law of \(U_F,V\) at \(\mathcal H_0\) is
\[
           \pi_0(df)\,\prod_r \kappa_r(dv_r),\qquad
            \pi_0=\mathcal L_0(U_F\mid Y_0).
\]
The F specification reads no O beyond \(Y_0\), and every remaining face involving V uses one layer only. Restoring the faces gives the V density \(C(v)/D_0\) relative to \(\kappa=\prod\kappa_r\), with \(D_0=\int C\,d\kappa\). The conditional sign mean given \(\mathcal H_0,V\) is still m by the same F specification. With
\[
 A_T(v)=\int T(Z(f),v)\prod_r\cosh H_r(f,v_r)\,\pi_0(df),
\]
where \(Z(f)\) uses the fixed \(Y_0\), the conditional mean of T is likewise still R. Thus
\[
 \begin{split}
 E[m^2\mid\mathcal H_0]&=D_0^{-1}\int A^2/C\,d\kappa,\\
 E[|m|\mid\mathcal H_0]&=D_0^{-1}\int |A|\,d\kappa,\qquad
 E[|R|\mid\mathcal H_0]=D_0^{-1}\int |A_T|\,d\kappa,\\
 E\left[D_0^{-1}\int |A-A_T|\,d\kappa\right]&\le\delta .           \tag{16}
 \end{split}
\]
The last line is (12) with the **original** outer expectation. The denominator is common to all visible assignments at a given history. The absolute test on \(A_T\) tends to zero in that outer mean exactly when \(E R^2\) tends to zero, since \(|R|\le1\). Equivalently one can use the signed product kernel
\[
 \frac{A(v)}{D_0}=\int S(f)
  \prod_r \frac{\sinh H_r(f,v_r)}{d_r(f)}\ \pi(df),\quad
 d_r(f)=\int\cosh H_r(f,v_r)\,\kappa_r(dv_r),\quad
 d\pi=\frac{\prod_r d_r}{D_0}\,d\pi_0 .                             \tag{17}
\]
Each factor has \(L^1(\kappa_r)\) norm at most one. But putting the absolute value inside the f integral gives exactly \(E[|U|\mid\mathcal H_0]\) after v integration, by (2). Its ordinary average is at least \(1-C s e^{-c\beta M}\) by (3). This identifies the failure of that product bound with all layer normalizations paid.

## Not done / not checked

**GAP:** The Wilson estimate still needed for sign information is cancellation in (13) at the actual shared history. The before-average obstruction (4) does not imply that (13) stays positive. The separate unsigned part \(I(W,[K];D\mid P)\) and the full observations in all eight masks remain open.

Use the same \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and running coupling, first the cutoff at the fixed issued index and then the prescribed outer returns. The explicit remainders apply at finite parameters. The regime \(s/[(1+\beta)\log(2+s+\beta)]\to\infty\), \(\beta\to\infty\), suffices for all displayed error terms including \(\beta M\delta\) to vanish. Retain the prices where such growth is unavailable. No change of torus or thermal comparison, and no physical mass-gap conclusion, is used.

## Resume here

In (13) compare the two orbits at fixed V using the same even tilt in both draws. A useful upper estimate must distinguish the two signs of the relative crossing product while preserving their common normalizer. Controlling absolute tails outside the window again cannot do this.
