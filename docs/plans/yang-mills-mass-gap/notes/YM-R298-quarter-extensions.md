# YM-R298 | A rare bit and sharper bounds for the pinned bridge

## Result

Take the ordinary fundamental \(SU(2)\) Wilson ring with spatial sides \(2m\), time period \(m=2r\ge4\), coupling \(t>0\) and unit round link metrics. Write \(X_j\) for the spatial field at Euclidean time \(j\). At the same geometry and coupling use the equilibrium pin, the unpinned stationary stochastic heat and the projected transfer of YM-R294. In nats, write
\[
 \begin{split}
 d&=\lceil r/2\rceil,\qquad B=I(X_d:X_r\mid X_0),\qquad
 s=\tau m^2/t,\qquad I_s=I_{\rm slice}(s),\\
 Z_j&={\rm Tr}\,T^j,\qquad S_j=Z_j/\lambda_0^j,\qquad
 K_m=\log(Z_m^2/Z_{2m}),\qquad q=e^{-K_m},
 \end{split}
\]
where \(\lambda_0\) is the largest transfer eigenvalue. The spatial geometry in \(Z_{2m}\) is unchanged. The observation in \(I_s\) is the spatial orbit at Euclidean time zero before and after heat on **all** the links. There is no choice of a favorable pin, no fixed center sector and no asymptotic premise in the implication
\[
 \boxed{\qquad B\le1/800,\quad I_{m^2/t}\le1/50
                         \quad\Longrightarrow\quad K_m<1/20 .\qquad}          \tag{1}
\]
The new feature is a randomized bit determined by the leading transfer eigenfunction. It is used in the proof on a range of \(K_m\) and requires no extra measured input.

Two inequalities using just the opposite row hold at every even \(m\ge4\).
\[
 \begin{split}
  I_{m^2/t}+(64/5)B &\ge 1-e^{-K_m/2},\\
  I_{m^2/t}+22B &\ge -\log[(1+3e^{-K_m})/4].
 \end{split}                                                                \tag{2}
\]
For arbitrary \(B,\tau>0\) Section 3 gives an explicit \(P_*>0\) such that
\[
                  I_s\ge P_* K_m-h_2(P_*),                                  \tag{3}
\]
where \(h_2\) is binary entropy. For fixed \(\tau\), \(P_*\to1\) uniformly in the period as \(B\to0\). Even a bounded \(B\) and bounded \(I_s\) at fixed \(\tau\) imply bounded \(K_m\) independently of the spatial volume. The inequalities require neither a separate small spectral pressure change nor a common limit in the spatial size.

## Labels

**conjectured**. Finite paper deductions from YM-R294 and the Hilbert feature estimates of YM-R280. The optional second term in (9) also uses the relative Hodge propagation estimate in YM-R280 Section 6. The example in Section 7 is a finite alphabet transfer control. No measurement or formal verification.

## Evidence

### 1. The three laws of a pair

Use \(d\rho(x)=a(x)^2dx,\ a(x)^2=T^m(x,x)/Z_m\) with spatial probability Haar \(dx\). In \(L^2(\rho)\) define the positive semidefinite self-adjoint operator \(H\), its rows \(H_x\) and their Gram kernel \(G\) by
\[
  H(x,y)=\frac{T^r(x,y)}{\sqrt{Z_m}\,a(x)a(y)},\qquad
  H_x=H(x,\cdot),\qquad G(x,y)=\langle H_x,H_y\rangle .
\]
The operator is unitarily equivalent to \(T^r/\sqrt{Z_m}\). Its rows have norm one and \(0\le G\le1\). Use \(\mathbb E_0\) for independent arguments of law \(\rho\), \(\mathbb E_o\) for the opposite Euclidean pair \((X_0,X_r)\), and \(\mathbb E_s\) for the two observations at stochastic heat separation \(s>0\). All tests of the heat pair used below descend to the separate site orbits. In particular \(\mathbb E_0\) represents the product reference in this entropy comparison. The subscript zero denotes independence throughout.

The opposite density relative to \(\rho^2\) is the pointwise square \(H(x,y)^2\). The kernel of the operator square \(H^2\) is instead \(G(x,y)\). By YM-R294 (4)–(7),
\[
 \mathbb E_0 G^2={\rm Tr}\,H^4=q,\qquad
 \mathbb E_o[-\log G]\le B,\qquad
 \epsilon=1-\mathbb E_o G\le1-e^{-B}\le B .                         \tag{4}
\]
For odd \(r\) the affinity argument uses an inserted Gaussian midpoint of one transfer bond and conditional data processing toward \(X_d\). It does not require a spatial field at a half-integer time. The insertion makes no change to either observed stochastic heat variable.

### 2. A centered or uncentered heat estimate

For the resolvent at \(s/2\) put \(c=63\tau/25\) and define
\[
 {\cal C}={\cal C}_r(c)=
 \min_{\substack{p_i\ge0\\\sum_{i=0}^{r-1}p_i=1}}\,
      \max_{0\le i<r}\left[\left(\sum_{j\le i}p_j\right)^2+cr^2p_i^2\right] .
\]
The minimum exists, \(1\le{\cal C}\le1+c\) by the last cumulative weight and the uniform choice. For a real or separable Hilbert feature \(f\) of one spatial orbit write \(v=\mathbb E_\rho\|f\|^2>0,\ M=\mathbb E_o\langle f(x),f(y)\rangle\). The feature may include its constant component. If \(M>0\), then
\[
  \frac{\mathbb E_s\langle f(x),f(y)\rangle}{v}
     \ge \exp\left[-2{\cal C}\left((v/M)^2-1\right)\right].             \tag{5}
\]
A linear loss estimate valid also for \(M=0\) is
\[
              v-\mathbb E_s\langle f(x),f(y)\rangle
                              \le 4{\cal C}(v-M).                    \tag{6}
\]

Indeed write \(P\) for opposite conditional expectation and \(J\) for evaluation on the full ring at the observed slice. The ordinary unpinned gradient generator is \({\cal L}\ge0\). The variational proof of YM-R280 (9)–(11) uses exactly the displayed maximum for any probability weights, so the minimizing weights are admissible. Here \(st(63/25)/(4r^2)=c\). In the probability spectral measure of \(s{\cal L}\) at \(Jf\), dividing squared norms by \(v\) and summing feature components, let \(y=(1+x/2)^{-1}\). Then
\[
       \mathbb E y\ \ge\
       \frac{\|Pf\|_2^2}{\|Pf\|_2^2+{\cal C}(v-\|Pf\|_2^2)}
       \ \ge\ \frac1{1+{\cal C}((v/M)^2-1)}
\]
for \(M>0\), using Cauchy. The underlying operator comparison holds on constants with equality, so centering is optional. The observations are gauge invariant and even under reflection fixing the two endpoint slices. Translation exchanges the endpoints. Thus the sector calculation uses the ordinary heat on these inputs. The function \(y\mapsto\exp[-2(1/y-1)]\), extended by zero at zero, is increasing and convex on \([0,1]\) by differentiation. Jensen gives (5). Also \(1-e^{-x}\le2(1-y)\) for \(x\ge0\), and \(v-\|Pf\|_2^2\le2(v-M)\) by expanding \(\|f-Pf\|^2\). The first resolvent inequality now gives (6).

At \(\tau=1\) the following uniform constants will be used.
\[
              {\cal C}_r(63/25)\le16/5,\qquad
              {\cal C}_r(63/25)\le3\quad (m\ge24).                 \tag{7}
\]
At \(r=2\) choose weights \((8,7)/15\), giving maximum \(17973/5625\). At \(r=3\) choose \((36,33,31)/100\), giving maximum \(794887/250000\). At \(r\ge4\) use the sine weights of YM-R280 Section 4 with \(\eta=1/\sqrt c<2/3\), cumulative weights \(\sin((i+1)\eta/r)/\sin\eta\). The maximum is at most
\[
      \frac{1+\sin(\eta/(2r))}{\sin^2\eta}
         \le \left(1+\frac1{3r}\right)\frac{63}{25}\frac{189}{164}
\]
by \(\sin^2\eta\ge\eta^2(1-\eta^2/3)\). Use \(r\ge4\) and then \(r\ge12\).

### 3. An estimate without an upper cutoff on the pin information

Take \(f(x)=H_x\) without centering. Then \(v=1,\ M\ge e^{-B}\). In particular
\[
                  \mathbb E_s G\ge e^{-2{\cal C}(e^{2B}-1)} .       \tag{8}
\]
An optional second bound improves the dependence at large \(B\). Put
\[
 l=B+\log8,\qquad \kappa=2l/r,\qquad
 s_0=\frac{l}{3t(\cosh\kappa-1)},\qquad \gamma=\max(1,s/s_0).
\]
The relative error in YM-R280 (12) at \(s_0\) is
\[
        \frac{2e^l-1}{\cosh(2l)}\le4e^{-l}=e^{-B}/2 .
\]
Its loss comparison gives \(1-\mathbb E_{s_0}G\le(1-e^{-B})/(1-e^{-B}/2)\). For \(s\le s_0\) use monotonicity of the heat pairing. For \(s>s_0\) use Jensen on the heat spectral measure with the convex power \(s/s_0\). Thus \(\mathbb E_s G\ge(2e^B-1)^{-\gamma}\).

In (3) take
\[
  P_*=\max\left\{\exp[-4{\cal C}(e^{2B}-1)],\
                         (2e^B-1)^{-2\gamma}\right\}.                \tag{9}
\]
One may retain the first term alone. Indeed \(\mathbb E_s G^2\ge(\mathbb E_s G)^2\ge P_*\). Send each pair to a Bernoulli trial with success probability \(G^2\). Under independence this probability averages to \(q\). When \(q\le P_*\), data processing and monotonicity give \(I_s\ge {\rm kl}(P_*,q)\ge P_* K_m-h_2(P_*)\). Here \({\rm kl}\) is binary relative entropy. If \(q>P_*\), the right hand side of (3) is nonpositive. The case \(K_m=0\) is immediate.

For \(2l\le r\), the series bound \(\cosh\kappa-1\le(11/20)\kappa^2\) gives \(s/s_0\le(132/5)\tau l\). Also \(2e^B-1\le e^{2B}\). Hence the second term of (9) ensures
\[
             -\log P_* \le 4B\max(1,(132/5)\tau l).
\]
This is a quadratic bound in \(B\) at fixed \(\tau\) in this range.

### 4. Gibbs tests and the optimal envelope from one moment

For each \(\lambda>0\), apply the relative entropy variational inequality to the test \(\lambda(G-1)\). If \(A_\lambda\) is any concave majorant of
\[
                  h_\lambda(y)=\exp[\lambda(\sqrt y-1)],\qquad 0\le y\le1,
\]
then (4) and (6) give
\[
        I_s+4\lambda{\cal C}\epsilon
                   \ge -\log A_\lambda(q).                         \tag{10}
\]
The left side can instead be \(I_s+\lambda(1-\sqrt{P_*})\) by (8)–(9). In particular \(h_1\) itself is concave, so
\[
                   I_s\ge\sqrt{P_*}-e^{-K_m/2}.
\]
If \(I_s<\sqrt{P_*}\), this also gives \(K_m\le-2\log(\sqrt{P_*}-I_s)\).

For clarity the best majorant using only the mean \(q\) of \(G^2\) is explicit. For \(0<\lambda\le1\) it is \(h_\lambda\). For \(\lambda>1\) keep \(h_\lambda\) up to \(u\), then join to \((1,1)\) by a line, where
\[
        0<u<1/\lambda^2,\qquad h_\lambda(u)+(1-u)h_\lambda'(u)=1.
\]
Indeed \(h_\lambda''\) has the sign of \(\lambda\sqrt y-1\) in the interior. The left side of the tangent equation decreases from infinity to a value below one and then increases to one, by its derivative \((1-u)h_\lambda''(u)\). The tangent majorizes the concave portion, and convexity from the inflection point to one keeps the graph below this line. The joined function is concave. The bound on \(\mathbb E_0 h_\lambda(G^2)\) is sharp among arbitrary random variables \(G^2\in[0,1]\) of mean \(q\), by a constant below the joining point or a mixture of the two endpoints of the line above it. This optimization need not be sharp for the Wilson law.

For clean constants use \(\lambda=1\) and then the elementary majorization
\[
                   \exp[(12/7)(x-1)]\le(1+3x^2)/4,\qquad 0\le x\le1 .
\]
The right log minus the left log has critical points \(1/2,2/3\) and its minimum occurs at \(1/2\) or \(1\). At \(1/2\) use \(e^{6/7}>16/7\) from the cubic Taylor sum. Apply (10) with the resulting affine function of \(G^2\). Equation (7) gives (2), since \((12/7)(64/5)<22\).

For instance, the second line of (2) by itself suffices at \(I_{m^2/t}\le1/50,\ B\le1/1280\). On \(K_m\ge1/20\),
\[
 -\log[(1+3q)/4]\ge -\log(1-117/3200)>119/3200
                                  =1/50+22/1280 .
\]
Here \(1-q\ge1/20-(1/20)^2/2\), and the quadratic Taylor lower bound on \(-\log(1-x)\) gives the strict margin. At \(m\ge24\) use coefficient \(144/7\) in place of 22, permitting \(B\le1/1200\). The next section improves both tests.

### 5. A bit adapted to a leading mode

Put \(\alpha=1/S_m,\ p=1-\alpha\). The largest eigenvalue of \(H\) is \(\sqrt\alpha\), and the sum of the squares of all remaining eigenvalues is \(p\), since \(\|H\|_{\rm HS}^2=1\). In particular
\[
         \alpha^2\le q\le\min(\alpha,\alpha^2+p^2).                 \tag{11}
\]
Suppose first that \(p<1/2\). Choose a real nonnegative leading unit eigenfunction \(\psi\). Such a choice follows by replacing a maximizing eigenfunction by its modulus in the Rayleigh quotient of the nonnegative kernel. It is simple here since \(\alpha>p\). All eigenfunctions with nonzero eigenvalues are invariant under the spatial site gauges, by the kernel. Define
\[
     h(x)=\langle H_x,\psi\rangle=\sqrt\alpha\,\psi(x),\quad
     R_x=H_x-h(x)\psi,\quad
     g(x)=\|R_x\|^2=1-h(x)^2.
\]
Then \(0\le h,g\le1,\ \mathbb E_\rho g=p\). We claim
\[
 \begin{split}
 e_g=\mathbb E_\rho g(1-g)
   &\le \frac{\alpha^2\,\epsilon}
                    {(\alpha-p)(\sqrt\alpha-\sqrt p)^2},\\
 \tfrac12\mathbb E_o(g(x)-g(y))^2&\le\epsilon .                    \tag{12}
 \end{split}
\]

To prove the first line, let \(d\nu=\psi^2 d\rho\). In any real orthonormal basis of the row space take scalar components \(f_i(x)\) of \(H_x\) and let \(M_i\) multiply by \(f_i\). The components are bounded by one. Parseval in the kernel variables gives
\[
    \sum_i\|M_iH-HM_i\|_{\rm HS}^2
        =\mathbb E_o\|H_x-H_y\|^2=2\epsilon .
\]
Expand each commutator in a complete real eigenbasis for \(H\), including its nullspace. Keep the two orders with one index the leading mode and the other orthogonal to it. Since every remaining eigenvalue is at most \(\sqrt p\), these terms give at least
\[
      2(\sqrt\alpha-\sqrt p)^2
           \sum_i\big(\|f_i\psi\|_2^2-\langle f_i\psi,\psi\rangle^2\big)
        =2(\sqrt\alpha-\sqrt p)^2\,{\rm Var}_{\nu}(H_x).
\]
The vector variance uses the squared Hilbert norm. All component sums above are nonnegative sums of squared norms or squared matrix entries.

By the eigenfunction identity \(\mathbb E_\rho h R=0\). Hence
\[
 \begin{split}
 \|\mathbb E_\nu R\|^2
   &=\alpha^{-2}\|\mathbb E_\rho h(h-1)R\|^2\\
   &\le (p/\alpha^2)\mathbb E_\rho h^2(1-h)^2
    \le(p/\alpha)\mathbb E_\nu\|R\|^2 .
 \end{split}
\]
Use \({\rm Var}_\nu(H_x)\ge{\rm Var}_\nu(R_x)\) and \(e_g=\alpha\mathbb E_\nu\|R\|^2\) to prove the first line of (12). For the second, the vectors \(H_x-H_y,H_x+H_y\) are orthogonal. Their squared norms are \(2(1-G),2(1+G)\). The product of the absolute projections of the unit \(\psi\) onto the two normalized directions is at most \(1/2\) by Bessel. Thus \(|h(x)^2-h(y)^2|^2\le1-G^2\le2(1-G)\), also when one direction vanishes. Apply (4).

Use a bit at each observed orbit, with success probability \(g(x)\) and independent auxiliary coins conditional on the pair. This is a stochastic map of the observed pair into two bits. Use the identical map under the product of the marginals. Relative entropy cannot increase, including if the bits are then reduced to the event of joint success. Its two heat marginals have success probability \(p\). Write \(p_{11}=\mathbb E_s g(x)g(y)\) and \(v_g=p(1-p)-e_g\). For \(0\le\epsilon<v_g\), (5) on the centered feature \(g-p\) yields
\[
    p_{11}\ge p^2+v_g
       \exp\!\left[-2{\cal C}\left((1-\epsilon/v_g)^{-2}-1\right)\right] .
                                                                        \tag{13}
\]
Indeed (12) bounds the opposite loss of this feature by \(\epsilon\). For \(0<p<1\) data processing and the conditional expression for mutual information give
\[
                  I_s\ge p\,{\rm kl}(p_{11}/p,p).                    \tag{14}
\]
This keeps only the contribution from success of the first bit. In particular when \(p\to0\) and \((1+\tau)B=o(p)\), (12)–(14) give \(I_s\ge(1-o(1))p\log(1/p)\) along positive \(p\). This detects the information in a nearly deterministic rare event.

**Finite implication.** Suppose \(K_m\ge1/20,\ B\le1/800,\ \tau=1\). By (11),
\[
              p\ge1-e^{-1/40}>79/3200>1/41 .
\]
If \(p\ge1/30\), then \(1-q\ge29/450\), using \(1-q\ge2p(1-p)\) up to \(p=1/2\) and \(1-q\ge p\) after that. The second line of (2) gives
\[
               I_s\ge (3/4)(29/450)-22/800>1/50 .
\]
If \(p<1/30\), put \(x=\sqrt{p/\alpha}<1/\sqrt{29}<3/16\). The coefficient in (12) is \(1/[(1-x^2)(1-x)^2]<8/5\). Therefore
\[
       e_g\le1/500,\qquad
       v_g/p\ge 1-1/30-32/395=2099/2370,\qquad
       \epsilon/v_g\le120/2099 .
\]
Use \((32/5)[(2099/1979)^2-1]<4/5\) and \(e^{-4/5}>4/9\) in (13). The latter follows from the degree-five Taylor lower sum for \(e^{-4/5}\). With (7) we get
\[
               p_{11}/p>79/3200+(2099/2370)(4/9)>5/12 .
\]
Since binary entropy is at most \(\log 2\), (14) gives
\[
               I_s\ge p\left[(5/12)\log(1/p)-\log2\right]>1/50 .
\]
For the last strict inequality the function on the right increases up to \(1/30\), since for \(p\le1/16\) its derivative is at least \((2/3)\log2-5/12>0\). At \(p=1/41\) the bracket exceeds
\((13/12)\log2+(5/12)\log(5/4)>41/50\).
Here \(41>2^5(5/4)\), \(\log2>69/100\) by the first two terms of \(2\operatorname{arctanh}(1/3)\), and \(\log(5/4)>1/5\) by integrating \(1/x\). This proves (1).

### 6. A structural bound on the independent first moment

There is also a rank-independent estimate without the condition \(p<1/2\). Set \(b=\mathbb E_0 G,\ v=1-b\). Then
\[
   \sqrt q\ge\sqrt b-\sqrt{\epsilon v},\qquad
   v\ge\left(\frac{\sqrt{1+\epsilon-q}-\sqrt{\epsilon q}}{1+\epsilon}\right)^2 .
                                                                        \tag{15}
\]
Thus \(b-q=\mathbb E_0 G(1-G)\) tends to zero with \(B\), including for unequal sector weights. The first moment can be used via the Bernoulli trial with probability \(G\). Its reference success probability is \(b\), and (6) bounds its heat success probability below by \(1-4{\cal C}\epsilon\). When the latter is at least \(b\), this yields \(I_s\ge{\rm kl}(1-4{\cal C}\epsilon,b)\).

Here is a proof of (15). Write \(u=H1,\ \bar u=\int u\,d\rho\), and
\[
          L(z)=\int H(z,x)(1-G(z,x))\,d\rho(x).
\]
Then \(0\le L\le u,\ \|u\|^2=b\). Since every row of \(H\) has norm one, Cauchy gives \(q\ge\|u-L\|^2\). Also
\[
          \langle u,L\rangle^2\le
             \epsilon\int u(z)^2(1-(Hu)(z))\,d\rho(z).
\]
This follows by splitting \(1-G\) into two square roots in the double integral and using \(G1=H^2 1=Hu\). In the integral just displayed,
\[
 \begin{split}
 \langle u^2,H u\rangle
    &\ge\iint H(z,x)(u(z)u(x))^{3/2}\,d\rho(z)d\rho(x)\\
    &\ge\langle u,H u\rangle^{3/2}/\sqrt{\bar u}
     \ \ge\ b^3/\bar u^2\ \ge\ b^2 .
 \end{split}
\]
The steps are symmetry and arithmetic-geometric mean, Jensen in the probability with density \(H/\bar u\), Cauchy for the positive semidefinite form \(H\) with \(\langle1,Hu\rangle=b\), and \(\bar u^2\le b\). We have \(b>0\) here. Project \(u-L\) onto \(u/\sqrt b\) to obtain the first inequality in (15). Solving \(\sqrt{1-v}\le\sqrt q+\sqrt{\epsilon v}\) gives the second.

### 7. Unequal frozen sectors and a sharpness control

The bridge statistic alone cannot force a small pressure drop
\[
                    D_h=\log(S_m/S_{3m/2})
\]
in the class of strictly positive symmetric nonnegative-spectrum transfer kernels. Take \(n+1\) letters with counting measure. For a fixed even \(m\) let
\[
       T_\delta={\rm diag}(1,w^{1/m},\ldots,w^{1/m})
                            +\delta\,{\bf 1}{\bf 1}^*,\qquad 0<w\le1,\quad
                            \delta>0.
\]
The diagonal has \(n\) equal smaller entries when \(w<1\). The periodic law has probability proportional to the product of the consecutive entries around the ring. The matrix is positive definite and entrywise strictly positive. For probability reference on the letters multiply its kernel by \(n+1\) to keep the operator unchanged. This is a nearest-neighbor model along a ring.

As \(\delta\downarrow0\) at fixed \(m,n,w\), only constant fields survive, with probabilities proportional to \(1,w,\ldots,w\). The three-slice conditional information tends to zero by finite-alphabet entropy continuity. By continuity of the matrix eigenvalues and traces,
\[
 \begin{split}
  D_h&\longrightarrow\log\frac{1+nw}{1+nw^{3/2}},\\
  K_m&\longrightarrow\log\frac{(1+nw)^2}{1+nw^2}.
 \end{split}
\]
Already at \(n=1,\ w=1/4\) the first limit is \(\log(10/9)\). For \(w=n^{-2/3}\) and then \(n\to\infty\), \(D_h\) grows as \((\log n)/3+O(1)\) and \(K_m\) as \((2/3)\log n+o(1)\). The ratio \(D_h/K_m\) tends to \(1/2\), the general upper bound since \(S_{3m/2}\ge S_{2m}\ge1\). The same construction allows a growing sequence of even \(m\) by choosing \(\delta\) separately so that \(B\) and the errors in both limiting formulas are below \(1/n\). There is no uniform claim for fixed \(\delta\) as the period grows.

For a separate control use \(n=1,\ w=1\) with stationary continuous-time single-site heat-bath updates at rate one per site. The two labels are symmetric. Given a constant configuration, the probability of a flip at one update is \(\delta^2/[(1+\delta)^2+\delta^2]\). The probability of any departure from that constant field up to time \(s\) is at most \(ms\delta^2\), by the first flip rate. The initial probability of a nonconstant field tends to zero for any fixed \(m\). Thus a single observed letter has return information tending to \(\log2\) at fixed \(s\), while \(B\to0\) and \(K_m\to\log2\). One may again take a diagonal sequence with arbitrary finite \(m,s\) at each step. Hence the limiting ratio one in (3) cannot be increased in a general transfer setting admitting such local slow returns.

These examples use finite spins. They have neither the Wilson action nor its full round-gradient diffusion. They test an inference from transfer structure or from the limiting information of a frozen label. They do not disprove stronger claims using the specific Wilson geometry.

## Not done / not checked

GAP: the two hypotheses in (1) still need simultaneous upper estimates at a common physical multiplier and on the required fine meshes of the running coupling. In particular the bit argument is a lower test on a hypothetical failure. An upper estimate for the bit alone does not in general upper bound the return information in (1). No physical hit, infinite-volume limit, continuum construction, uniqueness or mass gap is proved.

## Resume here

Check the commutator and conditional bit calculation in (12)–(14) independently. For an upper bound on the pin use its equilibrium average on the actual open path. For the unpinned return keep the observable slice fixed while the whole periodic field evolves. If only order-one bounds are available first, (3) gives an absolute finite-volume reference bound before any smallness step.
