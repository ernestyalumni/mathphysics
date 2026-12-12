# YM-R242 | Closed rings of two periods suffice for the finite return tests

## Result

At one fixed spatial size and coupling, consider a return step from period \(2r\) to period \(2r+h\) in YM-R237 Section 5. Suppose the shorter cost \(K_r\le D\). A sufficient test for the same trace contraction uses only samples from ordinary periodic rings with periods \(2r\) and \(2r+h\), independent auxiliary randomness, and binary comparisons of the square root of the opposite-pair likelihood ratio on the first ring. In particular, the square-root boundary law of the open pair need not be sampled. Each comparison can have a positive margin and can use a smooth response in its transition interval.

The sufficient hypotheses are bounds on exact expectations of bounded statistics. At fixed physical multiplier with the common reference bound of YM-R237, the numbers of thresholds and copies per step can be held fixed as the lattice is refined. The copy bounds can be exponential in the reference cost at the final spatial size. The exact likelihood comparisons can themselves require difficult field integrations. No estimates of the proposed expectations at physical running are proved here.

## Labels

**conjectured**. Paper derivation for review, using YM-R223 Sections 2–4 and YM-R237 Sections 1, 4–5. The finite product construction is a conversion of sufficient conditions. It gives no sampling algorithm for exact Wilson laws, finite-sample decision rule or physical mass gap. No measurements or formal replay.

## Evidence

### 1. Ordinary ring laws and the overlap

Take the real symmetric, positive semidefinite transfer \(T\) with continuous strictly positive kernel on a compact metric slice space with full-support reference probability \(dx\), as in YM-R237. In the Wilson application use the spatially projected transfer with its two half weights. Write \(\lambda_0\) for the top eigenvalue, \(Z_j={\rm Tr}\,T^j\), \(S_j=Z_j/\lambda_0^j\), \(K_j=\log(Z_j^2/Z_{2j})\) for \(j\ge2\). Fix integers \(r\ge2,\ h\ge1\) and put \(z=\log S_{2r}\), \(z'=\log S_{2r+h}\). Thus \(0\le z'\le z\le K_r\le D\).

Use two ordinary pair laws
\[
 \begin{split}
 C(dx,dy)&=T^r(x,y)^2\,dx\,dy/Z_{2r},\\
 Q(dy,dv)&=T^h(y,v)T^{2r}(y,v)\,dy\,dv/Z_{2r+h}.
 \end{split}                                                       \tag{1}
\]
They are, respectively, the opposite slices on the first ring and the slices at separation \(h\) on the second ring. The square in \(C\) is pointwise. Let \(a(x)^2=T^{2r}(x,x)/Z_{2r}\), \(a>0\), and let \(d\mu(x)=a(x)^2dx\) be the common marginal of \(C\). Define
\[
  \ell(x,y)=\sqrt{\frac{dC}{d(\mu\otimes\mu)}(x,y)}
                =\frac{T^r(x,y)}{\sqrt{Z_{2r}}a(x)a(y)},\qquad
  d(x)=\int\ell(x,y)d\mu(y).
\]
Then \(\int\ell(x,y)^2d\mu(y)=1\), \(\int d(x)^2d\mu(x)\le e^{-z}\), the latter by \(\|T^r a\|_2^2\le\lambda_0^{2r}\). We use
\[
           C\{\ell>U\}\le e^{D/2}/U\qquad(U>0).                     \tag{2}
\]
Indeed \(\ell\) is a positive semidefinite kernel, so \(\ell(x,y)\le\sqrt{\ell(x,x)\ell(y,y)}\) by the two-point inequality. This inequality follows by continuity and approximation of point masses in the operator quadratic form. The mean of the diagonal under \(\mu\) is \(Z_r/\sqrt{Z_{2r}}=e^{K_r/2}\). Use Cauchy–Schwarz under \(C\), then Markov's inequality.

For the proof only introduce the positive finite measure
\[
   B_*(dy,dv)=a(y)T^h(y,v)a(v)\,dy\,dv/\lambda_0^h,\qquad
   \|f\|_*^2=\int f(y)f(v)\,dB_* .
\]
The form defines a seminorm bounded by \(\|f\|_{L^2(\mu)}\), using operator positivity and the norm of \(T^h\). Its monotonicity on nonnegative functions uses kernel positivity. In particular \(B_*\) has mass at most one. Its two marginal densities in \(\mu\) are the same function \(T^h a/(\lambda_0^h a)\) of second norm at most one. They need not be one.

The measure \(B_*\) equals the open pair probability of YM-R237 multiplied by \(\langle a,T^ha\rangle/\lambda_0^h\le1\). We target the starred quadratic form directly, so the implication below does not require recovering every unscaled return probability.

The overlap and the norm identity are
\[
 \begin{split}
 \Omega(y,v)&=\int\ell(x,y)\ell(x,v)d\mu(x)
               =\frac{T^{2r}(y,v)}{Z_{2r}a(y)a(v)}\in[0,1],\\
 Q&=e^{z-z'}\Omega B_*,\qquad
       \int\|\ell(x,\cdot)\|_*^2d\mu(x)=\int\Omega\,dB_*=e^{z'-z}.
 \end{split}                                                       \tag{3}
\]
These follow by direct multiplication. In particular \(Q\ge\Omega B_*\). The overlap can be small, so an unweighted closed pair cannot just replace \(B_*\) in a return upper bound.

### 2. Two lists of comparisons

For any \(0<b<c\), a comparison of \(\ell\) in this interval has mean zero when \(\ell\le b\), mean one when \(\ell\ge c\), and arbitrary mean in \([0,1]\) between them. Fix the comparison means and any deterministic approximations as Borel functions of the two input slices throughout. For example, writing \(\chi(u)=e^{-1/u}\) for \(u>0\) and zero otherwise, the response
\[
             \frac{\chi(\ell-b)}{\chi(\ell-b)+\chi(c-\ell)}
\]
is smooth in the scalar argument. Calls use independent randomness conditional on their inputs. One may use a deterministic comparison with an internal threshold instead. In fact a deterministic approximation accurate to strictly less than \((c-b)/2\) followed by comparison with the midpoint suffices. This requires accuracy on the inputs used, including pairs with coordinates obtained from different rings.

For the main list take
\[
 \begin{split}
 p&=65/64,\quad \theta=2(p-1)/p,\quad 0\le\eta\le2^{-10},\quad
 s=2^{-12},\quad u_0=2^{-10}e^{-D/2},\\
 u_j&=u_0(1+s)^j,\qquad
 J=\min\{j:u_j\ge 2^{22}e^{3D/2}\},\qquad R=u_J .
 \end{split}
\]
For \(1\le j<J\) let \(F_j(x,y)\) be the mean of a comparison in \([u_{j-1},u_j]\). Thus
\[
       \mathbf1_{\{\ell\ge u_j\}}\le F_j\le
                                      \mathbf1_{\{\ell>u_{j-1}\}} .
\]
Put \(a_j(x)=\int F_j(x,y)d\mu(y)\) and \(b_j^*(x)=\|F_j(x,\cdot)\|_*^2\). Our intermediate target is
\[
    \int [b_j^*(x)-e^\eta a_j(x)^{2/p}]_+\,d\mu(x)\le\delta,\qquad
                   \delta=2^{-68}e^{-4D}.                            \tag{4}
\]

For the second list set
\[
 \begin{split}
  \kappa&=\delta u_0^2/16,\qquad \epsilon=\delta\kappa/64,\qquad q_0=\epsilon/4,\quad v_0=\epsilon/4,\\
  q_i&=q_0(1+v_0)^i,\qquad
  I=\min\{i:q_i\ge16 e^{D/2}/\epsilon^2\},\qquad U=q_I .
 \end{split}
\]
Use comparison means \(G_i(x,y)\) on \([q_i,q_{i+1}]\) for \(0\le i<I\) and define the lower approximation
\[
              L(x,y)=\frac1{1+v_0}\sum_{i<I}(q_{i+1}-q_i)G_i(x,y).
\]
The prefactor matters when a response becomes positive just above the lower endpoint. On \(q_i\le\ell\le q_{i+1}\) this expression is at most \(q_{i+1}/(1+v_0)=q_i\) and at least \((q_i-q_0)/(1+v_0)\). Thus \(0\le L\le\min(\ell,U)\) and
\[
              0\le \ell-L\le q_0+2v_0\ell+(\ell-U)_+ .
\]
The end intervals follow from the zero and full sums. For the interior use \(1-(1+v_0)^{-2}\le2v_0\). Equation (2) gives \(\|(\ell-U)_+\|_{L^2(\mu\otimes\mu)}\le e^{D/4}/\sqrt U\le\epsilon/4\). Consequently
\[
                  \|\ell-L\|_{L^2(\mu\otimes\mu)}\le\epsilon.        \tag{5}
\]

### 3. Paying for a small overlap

Define
\[
 \begin{split}
 \Omega_0(y,v)&=\int L(x,y)L(x,v)d\mu(x),\\
 N&=\lceil U^2/\kappa\rceil,\qquad W=N/U^2,\qquad
 w_N(y,v)=\frac1{U^2}\sum_{k=0}^{N-1}(1-\Omega_0(y,v)/U^2)^k .
 \end{split}
\]
By the starting points and targets, \(I\ge1,\ J\ge3\). We have \(0\le\Omega_0\le\Omega\le1\le U^2\), \(0\le w_N\le W\) and \(1\le W\le 2/\kappa\). Put
\[
          b_j(x)=\int F_j(x,y)F_j(x,v)w_N(y,v)\,Q(dy,dv),\qquad
             c_N=\int w_N\,dQ .
\]
These functions use the two laws in (1) through \(\mu\), \(Q\), and the prescribed comparisons. The second quantity corrects for the total weight in a return comparison.

The error in replacing \(\Omega\) by \(\Omega_0\) is small **under the proof measure** \(B_*\). Let \(e(y)\) be the \(L^2(\mu(dx))\) norm of \(\ell(x,y)-L(x,y)\). Expanding the difference and using unit column norms of \(\ell\) and the column norm bound for \(L\) gives
\[
     0\le\Omega-\Omega_0\le e(y)+e(v),\qquad
       \int(\Omega-\Omega_0)dB_*\le2\epsilon .
\]
The last estimate uses the second-norm bound on the marginal densities of \(B_*\) and (5).

Put \(\xi=e^{z'-z}\le1\). Since \(\xi Q=\Omega B_*\) and \(\Omega w_N\ge 1-(1-\Omega_0/U^2)^N\), the positive part of \(b_j^*(x)-\xi b_j(x)\) is at most the integral under \(B_*\) of \(F_j(x,y)F_j(x,v)(1-\Omega_0/U^2)^N\). The support condition on \(F_j\) gives
\[
        \int F_j(x,y)F_j(x,v)d\mu(x)\le \Omega(y,v)/u_0^2 .
\]
Thus the small denominator is paid for by the overlap of the two rows. Using \(v(1-v)^N\le1/(N+1)\) for \(0\le v\le1\), we get
\[
 \begin{split}
 \int[b_j^*(x)-\xi b_j(x)]_+d\mu(x)
 &\le u_0^{-2}\int\Omega(1-\Omega_0/U^2)^N\,dB_*\\
 &\le u_0^{-2}\big(2\epsilon+U^2/(N+1)\big)
 \le \delta/8 .                                                    \tag{6}
 \end{split}
\]
In the second line split off \(\Omega-\Omega_0\), and use the mass bound on \(B_*\) for the remaining term. All inequalities also hold if \(\Omega_0=0\). No pointwise lower bound on \(\Omega\) is used.

We also need an **upper** estimate for the total weight. Since \(\Omega_0 w_N\le1\) and \(w_N\le W\), we have
\[
             \xi c_N=\int\Omega w_N\,dB_*
                            \le 1+2\epsilon W .
\]
Thus \(e^\eta[\xi c_N-1]_+\le\delta/8\), using \(e^\eta\le2\). The factor \(c_N\) is useful because \(\xi\) can be small in a successful contraction. Comparing \(b_j\) directly with the unweighted probability power could charge the factor \(1/\xi\) even for near-full sets. We will compare the two quantities with the same total weight, without dividing by a random estimate.

### 4. A bounded expectation on finitely many copies

Fix a main level \(j\). Draw one anchor \(x\sim\mu\). Keep it fixed for the following two experiments, repeated independently conditional on \(x\). Every new single slice can come from a fresh ring of period \(2r\). Every new pair from \(Q\) can come from a fresh ring of period \(2r+h\).

1. Draw \(y\sim\mu\) and return the bit with mean \(F_j(x,y)\). Its mean given \(x\) is \(a_j(x)\).
2. Draw \((y,v)\sim Q\) and independently choose \(k\) uniformly from \(0,\ldots,N-1\). Use fresh bits of means \(F_j(x,y)\) and \(F_j(x,v)\). Draw \(k\) additional independent anchors \(z_i\sim\mu\). At each one, generate independent bits with means \(L(z_i,y)/U\) and \(L(z_i,v)/U\) conditional on the three coordinates. Keep a weight bit equal to one precisely when **none** of the \(k\) pairs of extra bits are both one. Keep a return bit equal to the product of this weight bit and the two main bits.

To generate an \(L/U\) bit, choose a second-list index \(i\) with probability \((q_{i+1}-q_i)/((1+v_0)U)\), returning zero on the unused probability. For the selected index call its comparison once. Use independent choices for the two extra bits even though they use the same additional anchor. The probability that both are one given \(y,v\), after integrating over one additional anchor, is \(\Omega_0(y,v)/U^2\). Thus the conditional means of the weight and return bits given \(x\) are \(c_N/W\) and \(b_j(x)/W\), respectively, by the finite sum defining \(w_N\).

Take
\[
        n=\left\lceil \left(\frac{2W(1+e^\eta(1+2/p))}{\delta}\right)^2
              \right\rceil
\]
repetitions of each. Write \(\widehat A\) for the first experiment's bit fraction, and \(\widehat B,\widehat C\) for the return and weight fractions in the second. Use the statistic
\[
                  V_j=[\widehat B-e^\eta\widehat C\,\widehat A^{2/p}]_+
                         \in[0,1].
\]
Our sufficient hypothesis for the step is
\[
              \boxed{\quad\mathbb E V_j\le\delta/(2W)
                                  \quad(1\le j<J).\quad}             \tag{7}
\]
The expectation includes the anchor. The expected absolute errors of the three fractions from their conditional means are at most \(1/(2\sqrt n)\) each by the Bernoulli variance. Independence of the return and weight bits within one repetition is unnecessary. Using the Lipschitz constant \(2/p\) of the power on \([0,1]\), we find
\[
    \int [b_j(x)-e^\eta c_N a_j(x)^{2/p}]_+d\mu(x)
           \le W\mathbb E V_j+\frac{W(1+e^\eta(1+2/p))}{2\sqrt n}
           \le 3\delta/4 .
\]
Indeed the absolute difference of two products of numbers in \([0,1]\) is bounded by the sum of the absolute differences of the two factors. Finally,
\[
 \begin{split}
 [b_j^*-e^\eta a_j^{2/p}]_+
 &\le[b_j^*-\xi b_j]_+
      +\xi [b_j-e^\eta c_N a_j^{2/p}]_+ + e^\eta[\xi c_N-1]_+ .
 \end{split}
\]
Integrating and using (6) and the total weight estimate gives \(\delta/8+3\delta/4+\delta/8=\delta\), proving (4). This controls an integrated positive part even if excesses occur at different anchors for different levels. As a check, for a rank-one transfer \(\ell=1\) and responses depending only on the scalar argument are constant in the two inputs. Then \(b_j=c_N a_j^2\le e^\eta c_N a_j^{2/p}\), so the same absolute error estimate gives \(\mathbb E V_j\le\delta/(4W)\).

### 5. Trace contraction with margins

Here are the details adapting YM-R237 Section 5 to the transition intervals. For a row write \(A_x(u)=\mu\{y:\ell(x,y)>u\}\). Its moments of degrees zero and one are \(d(x)\) and \(1/2\). The scalar bound of YM-R223 (6), scaling to a row of mean one, gives
\[
     \int_0^\infty A_x(u)^{1/p}du\le C_p d(x)^{1-\theta},
              \qquad C_p=(2-p)^{-1/p}2^{-(p-1)/p}.
\]
Indeed Hölder bounds the left side by
\((d(x)+\lambda/2)^{1/p}((p-1)/((2-p)\lambda))^{(p-1)/p}\).
Use \(\lambda=2(p-1)d(x)/(2-p)\).

Write \(\Delta_j=u_{j+1}-u_j\). The function
\[
                u_2+\sum_{2\le j<J}\Delta_j F_j(x,y)+(\ell(x,y)-R)_+
\]
dominates the row. This charges the first two intervals outright. For the other levels
\[
    \Delta_j a_j(x)^{1/p}
       \le(1+s)^2\int_{u_{j-2}}^{u_{j-1}} A_x(u)^{1/p}du
                 \qquad(2\le j<J)
\]
since \(F_j\) vanishes below \(u_{j-1}\) and at its lower endpoint. These intervals are disjoint up to endpoints. Using (4), the second norm over \(x\) of the excess in \(\|F_j(x,\cdot)\|_*\) above \(e^{\eta/2}a_j(x)^{1/p}\) is at most \(\sqrt\delta\), because \([\sqrt b-\sqrt c]_+^2\le[b-c]_+\) for nonnegative \(b,c\).

Apply the seminorm triangle inequality at each anchor, then Minkowski in the anchors. Use (2) for the tail, (3) for the full norm, and \(\int d^{2(1-\theta)}d\mu\le e^{-(1-\theta)z}\) by concavity. This yields
\[
 e^{(z'-z)/2}
 \le (1+s)^2 e^{\eta/2} C_p e^{-(1-\theta)z/2}
               +(1+s)^2 u_0 + R\sqrt\delta+e^{D/4}/\sqrt R .
\]
Since \(2^{22}e^{3D/2}\le R<2^{23}e^{3D/2}\), each of the last two terms is at most \(2^{-11}e^{-D/2}\). We have \((1+s)^2\le 1+2^{-10}\), \(D\ge z\), and thus
\[
 \begin{split}
          z'&\le\theta z+2\log D_*,\\
       D_*&=(1+2^{-10})e^{\eta/2}C_p+(1+2^{-10})2^{-10}+2^{-10},\\
           \frac{2\log D_*}{1-\theta}
               &\le\frac{38109695}{2080899072}<\frac1{50}.
 \end{split}                                                       \tag{8}
\]
For the last line, the constant row gives \(C_p\ge1\), and \(\log(64/63)\le1/63,\ \log2\ge2/3\) give \(\log C_p=(64/65)\log(64/63)-(\log2)/65\le22/4095\le11/2016\). Taking out the first summand of \(D_*\) and using \(\log(1+x)\le x\) gives \(\log D_*\le11/2016+7/2048+2^{-20}\) as in YM-R223 (11). Equation (7) at \(j=1\) can be omitted because its interval was charged in full.

### 6. Sizes and physical quantifiers

The two lists have respectively \(J-1\) and \(I\) possible comparisons, where
\[
 \begin{split}
      J&\le 1+\frac{32\log2+2D}{\log(1+s)},\\
      I&\le 1+\frac{8}{\epsilon}
                          \log(64 e^{D/2}/\epsilon^3).
 \end{split}
\]
The latter uses \(\log(1+\epsilon/4)\ge\epsilon/8\). The smallest transition widths in the two lists are \(su_0\) and \(\epsilon^2/16\), respectively. All widths are positive at fixed \(D\). For midpoint decisions the respective absolute errors must be strictly below half the relevant width. Uniform sufficient levels are \(2^{-23}e^{-D/2}\) and \(\epsilon^2/32\), with strict inequalities. Almost everywhere under \(dx\,dy\) suffices since the pair inputs, including the cross-ring draws, are absolutely continuous with respect to this measure. The same chosen response for a given pair and level must be used throughout each expectation. These are statements about the scale of an absolute error in \(\ell\), without a bound on errors in the underlying transfer integrals.

One copy of the statistic at a main level uses at most \(1+nN\) first-ring draws, \(n\) second-ring draws and \(n(2N+1)\) binary comparisons, by counting the common anchor, at most \(N-1\) extra anchors per repetition and the three main calls. The additional discrete choices can be drawn directly from their prescribed distributions. Since \(\kappa=2^{-92}e^{-5D}\) and \(\epsilon=2^{-166}e^{-9D}\), one has
\[
 U<32e^{D/2}/\epsilon^2,\quad N\le1+1024e^D/(\epsilon^4\kappa),\quad
          1/\kappa\le W\le 2/\kappa .
\]
Thus \(I=O((1+D)e^{9D})\), \(N=O(e^{42D})\), \(n=O(e^{18D})\), with large absolute constants. Taking all main levels separately uses \(O((1+D)e^{60D})\) ring draws and comparisons per step. This count concerns the definition of the exact expectations. It does not count the work of evaluating one comparison, generating an exact ring law, or estimating a small expectation with controlled confidence.

As in YM-R237, let \(m=LM\) be even, \(u=b_0M\ge2\) integer, spatial sides \(2m\), \(L\ge2b_0>0\). Suppose the cost at time \(u\) and spatial sides \(2u\) is at most \(B\), with the same bare coupling \(t\sim a_0\log M\), \(a_0>0\). YM-R165 (1) gives \(K_r\le D=(2L/b_0-1)^3 B\) at final spatial size for all \(r\ge u\). Start at \(2r_0=2u\), use an even positive stride \(h\le H_*M\), and let \(k=\lfloor(m-2u)/h\rfloor\). Require (7) at \(2r_j=2u+jh\) for \(0\le j<k\). Iteration of (8), \(\log S_{2u}\le D\) and monotonicity then give
\[
               K_m\le 2\theta^kD+2(1-\theta^k)/50.
\]
At each fixed \(L\) the tests per step have bounds independent of \(M\). The step count has this property as well if \(h\ge cM\) with fixed \(c>0\). For the implication only its lower bound \(k\ge(L-2b_0)/H_*-1\) is needed. With fixed reference and stride constants and simultaneous hypotheses on arbitrarily fine meshes at each of arbitrarily large fixed multipliers, the first term is below \(1/100\) for a sufficiently large fixed multiplier. This gives \(K_m<1/20<\log(53/50)\) along its qualifying meshes.

## Not done / not checked

GAP: The common absolute reference bound and the estimates (7) have not been obtained on the physical Wilson sequence. The bands permit errors in the scalar likelihood comparison while preserving the implication. They do not show that this likelihood or its ordering can be computed from finitely many ordinary samples. In particular, \(\ell(x,y)\) involves a transfer kernel between specified slices and two one-slice density evaluations. No numerical feasibility or continuum conclusion is claimed.

## Resume here

Look for upper bounds on the expectations in (7) under ordinary periodic laws. Any replacement for the comparison inputs should be checked also on pairs drawn from different rings. Retain the conditional independence of the two calls that use a shared extra anchor.
