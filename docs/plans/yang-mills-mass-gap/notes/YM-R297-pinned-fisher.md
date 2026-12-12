# YM-R297 | Fisher information loss at a pinned cut

## Result

Use the ordinary fundamental \(SU(2)\) Wilson ring with time \(m=2r\ge4\), spatial sides \(2m\), \(V=(2m)^3\), and coupling \(t>0\). Write \(U=X_0,\ Y=X_r\) for opposite spatial slices, \(B_j=I(X_j:Y\mid U)\) and \(B_0=0\). The conditional information uses the true equilibrium pin. We observe one ordinary crossing at log amplitude \(s\in\mathbb R\), keeping the pin, and separately observe the two crossings next to \(U\) **without** the pin. The scores below are ordinary Euclidean gradients in the noisy observation. They use no heat dynamics of the Wilson field.

For \(0\le j\le r-2\) let \(F_j=G_j\cdot X_{j+1}\) be the forward spatial signal transported by the temporal layer at \(j\) into the frame of \(X_j\). At each amplitude use an independent standard real Gaussian \(N\), independent of the ring. Set
\[
 \begin{aligned}
    A_s&=\sqrt t\, e^s,\qquad C_s=\sqrt t\,e^{-s},\\
    Z_{j,s}&= A_s X_j+C_s F_j+N,\\
    J_j(s)&=\mathbb E|\nabla_z\log p(Y\mid U,Z_{j,s})|^2 .
 \end{aligned}
\]
The gradient is evaluated at the observed argument. With \(S_k={\rm Tr}(T/\lambda)^k\) for the projected transfer at fixed spatial geometry and \(\lambda=\|T\|_{\rm op}\), we have for \(0\le j<u<r\)
\[
 \boxed{\quad
       \int_{\mathbb R} J_j(s)\,ds
             =B_{j+1}-B_j
             \le\frac{\log(S_{m-2u}/S_m)}{u-j}.
       \quad}                                                       \tag{1}
\]
Thus \(B_{\lceil r/2\rceil}\) of YM-R294 equals a sum of exactly \(\lceil r/2\rceil\) integrals, over \(j=0,\ldots,\lceil r/2\rceil-1\).

Orient both crossings next to \(U\) outward and transport their next spatial slices to its frame, writing \(F_+,F_-\) for the two signals. Write \(Z_s^\pm=A_s(U,U)+C_s(F_+,F_-)+N\), now with independent noise in the two arms. Without observing \(U\) set \(J^\pm(s)=\mathbb E|\nabla_z\log p(Y\mid Z_s^\pm)|^2\). Then
\[
 \boxed{\quad
      \int_{\mathbb R} J^\pm(s)\,ds
         =I(Y:X_1,X_{m-1}\mid U)
         \ \in\ [B_1,2B_1].
       \quad}                                                       \tag{2}
\]
At \(m=LM,\ t\asymp\log M\), for fixed \(L>0\) and integral even periods, every one-link component in (1) on the indicated range through the quarter period, and in (2), has **integrated** expected squared score at most \(C(1+\log(1+t))/m=m^{-1+o(1)}\). This holds for the gradient of a posterior of any bounded test at the opposite slice as specified in Section 4. A total bound uniform in the volume does not follow, and a value at a prescribed amplitude cannot simply replace an amplitude integral.

## Labels

**conjectured**. Finite paper argument. We use the Wilson Markov tail of YM-R296 and the Gaussian interpolation of YM-R180 and YM-R283. Here a single pin gives an exact one-sided gain on every crossing. There is also equality for the two outward signals at the same slice. The sector control below is a different transfer model. No numerical measurements or formal verification.

## Evidence

### 1. A conditional Gaussian identity

Let \(P\) be an optional pin and let the variables on two sides of one selected crossing have a conditional density, relative to fixed product references or conditional reference measures at fixed \(P\), with factors
\[
        W_1(\xi,P)\,W_2(\zeta,P)\,\exp(t\,D(\xi,P)\cdot F(\zeta,P)).
\]
Here \(D,F\) are bounded real vector lists of the same dimension, and \(Y\) belongs to the second side. The applications have finite \(I(Y:F\mid P,D)\). For \(Z=A_sD+C_sF+N\), multiplication by the conditional Gaussian density cancels the cross term because \(A_s C_s=t\). The factors on the first and second sides acquire respectively
\[
         e^{A_s z\cdot D-A_s^2|D|^2/2},\qquad
         e^{C_s z\cdot F-C_s^2|F|^2/2}.
\]
The two sides are therefore independent given \(P,Z\). This is true even for a duplicated first signal and a deterministic one at fixed \(P\).

Differentiating the smooth Gaussian mixture densities in \(z\) and using that independence gives
\[
 \begin{aligned}
    \nabla_z\log p(Y\mid P,Z)
       &= C_s\big(\mathbb E[F\mid P,Z,Y]-\mathbb E[F\mid P,Z]\big),\\
    J(s)&=\mathbb E|\nabla_z\log p(Y\mid P,Z)|^2 .
 \end{aligned}                                                     \tag{3}
\]
Indeed the first signal has identical predictions in both densities, and the two \(-z\) terms cancel. The conditional expectations of \(F\) in (3) are also unchanged if \(D\) is added to their conditioning variables. In particular there is no loss by an inequality in this step.

By the chain rule and the same independence,
\[
          I(Y:Z\mid P)=I(Y:D\mid P)+I(Y:Z\mid P,D).
\]
For \(P,D\) fixed, subtract the known translate \(A_sD\). To verify the derivative, take \(c>0,\ W=cF+N\). Write \(f_y\) for the density given \(Y=y\), \(f\) for the mixture, and \(m_y(w),m(w)\) for the respective conditional means of \(F\) at \(W=w\). Then \(\partial_c f_y=-{\rm div}(f_y m_y)\), and \(\nabla\log(f_y/f)=c(m_y-m)\). The mean derivative of the denominator log in the entropy integral vanishes since \(\int\partial_c f=0\). Integration by parts in the remaining term gives
\[
        \frac{d}{dc}I(Y:W\mid P,D)
                 =c\,\mathbb E|m_Y(W)-m(W)|^2 .
\]
All conditioning variables, including \(P,D\), are averaged on the right. On compact positive \(c\) intervals, bounded signals give Gaussian tails times polynomial bounds for the derivatives of the densities, while the log ratios grow at most linearly in \(|w|\) by comparison with the standard Gaussian. This justifies the differentiation, integration by parts and conditional averaging in finite dimension. Applying \(d C_s/ds=-C_s\) gives
\[
           -\frac{d}{ds}I(Y:Z\mid P) = J(s).                       \tag{4}
\]

At \(s\to+\infty\) the second conditional information \(I(Y:Z\mid P,D)\) tends to zero, bounded by \(C_s^2\mathbb E|F|^2/2\) using the Gaussian noise alone as a comparison law. At \(s\to-\infty\) it tends to \(I(Y:F\mid P,D)\). Indeed after division by \(C_s\) the channel given \(P,D\) observes \(F+N/C_s\). Conditional data processing gives the upper bound. Lower semicontinuity gives the reverse limiting inequality since the joint laws converge weakly, as do the laws with \(Y,F\) made independent conditionally on \(P,D\) before adding that noise. For the latter statement sample \(P,D\) first and realize the independent conditional variables once, then let the same added noise vanish. The lower semicontinuity used here follows from the relative entropy supremum of \(\int f\,dP_1-\log\int e^f\,dP_2\) over bounded continuous \(f\). Indeed Jensen gives one direction, truncation of the log density gives equality for bounded measurable tests in the limit, and approximation in \(L^1(P_1+P_2)\) with the same bounds gives continuous tests on these metric spaces. Thus (4) integrates to
\[
                       \int_{\mathbb R}J(s)\,ds=I(Y:F\mid P,D).    \tag{5}
\]
Only the one-crossing marginal laws enter this calculation. No common process as \(s\) varies is assumed.

### 2. A pinned arc

The weight of a positive plaquette is \(\exp[-t(1-\operatorname{ReTr}U_f/2)]\), with probability Haar on the links. For an outward temporal layer \(G=(g_a)\) the spatial signal transforms as
\((G\cdot x)_{ab}=g_a x_{ab}g_b^{-1}\).
A single spatial slice consists of \(3V\) unit quaternions. Its electric interaction with the next slice equals a constant times \(\exp(t X_j\cdot F_j)\) in \(\mathbb R^{12V}\). The magnetic weights belong to individual sides of the cut.

Condition on \(P=U\). The temporal circle becomes a path starting and ending at the pin. At the selected crossing let the first side end at \(D=X_j\). Assign the temporal layer \(G_j\) to the other side together with \(X_{j+1}\) and the rest of the path through \(Y\). This gives precisely the factorization used above. For \(j=0\) the first side is fixed. Pinning has removed the alternate route around the ring.

The conditional information in (5) is
\[
            I(Y:F_j\mid U,X_j)
                =I(Y:X_{j+1}\mid U,X_j).
\]
To see this, include the pair \((X_{j+1},G_j)\) first. Given the two neighboring slices the temporal links have a law independent of all other slices, so adding \(G_j\) costs zero. Moreover \(F_j\) determines the site orbit of \(X_{j+1}\). Conditional on \(U,X_j,X_{j+1},G_j\) the prediction of \(Y\) depends on the last two variables only through that orbit. Indeed the remaining path uses projected kernels \(T^{r-j-1}(X_{j+1},Y)\) and \(T^r(Y,U)\), with \(r-j-1\ge1\). This gives the equality. The conditional chain rule and YM-R296 (6)–(8) now prove (1). In particular the exact value is
\[
 \int J_j(s)\,ds=g_{r-j-1}-g_{m-j-1},\qquad
   g_n=\mathbb E_m\log T^n(X_0,X_n)
       -\mathbb E_m\log T^{n+1}(X_0,X_{n+1})+\log\lambda .
\]
The index \(j=r-1\) is excluded because that next slice would be the target itself.

### 3. An unpinned two-sided observation

Apply (5) with no pin, putting \(D=(U,U)\), \(F=(F_+,F_-)\), and both temporal layers with the outside path from \(X_1\) to \(X_{m-1}\). For the negative arm invert the crossing links when pointing away from \(U\). The two electric interactions are exactly the two scalar products in \(tD\cdot F\). The first side contains only \(U\) with its ordinary spatial weight. Conditional on \(Z_s^\pm\) this side separates from the entire outside path. The Gaussian is a vector of \(24V\) independent real components, even though the first signal uses a duplicated slice.

As before, the transported signals give the two separate site orbits and nothing further about \(Y\) once those orbits and \(U\) are known. The integrated score is therefore \(I(Y:X_1,X_{m-1}\mid U)\). Given \(U,Y\), the two near slices \(X_1,X_{m-1}\) are independent by arc separation. Thus
\[
 I(Y:X_1,X_{m-1}\mid U)
        =2B_1-I(X_1:X_{m-1}\mid U),
\]
where time reversal gives the two equal terms. Dropping one observation gives the lower bound in (2). A single unpinned crossing would in general still have the other path around the circle. The cancellation leading to (3) requires the separation just proved.

### 4. What one local component measures

For a specified spatial link \(e\) write \(\nabla_{z_e}\) for the four real components of the observation at that link, in a specified arm when there are two. The squared norms of the score in (3) have equal expectations for all such positions by spatial translation and coordinate permutation, and by time reversal in the two-arm case. The spatial symmetry is translation and permutation of axes, the Gaussian is isotropic, and time reflection uses the inverse temporal layer. Inversion of a unit quaternion acts by an orthogonal map of its real coordinates, negating the three imaginary entries. The pin in (1) is averaged in this assertion. For \(m\ge16\), put \(u=\lfloor3r/4\rfloor\). In either experiment, through \(0\le j<\lceil r/2\rceil\) for the pinned experiment, we obtain from YM-R296 (11)
\[
 \begin{aligned}
  \int_{\mathbb R}\mathbb E|\nabla_{z_e}\log p(Y\mid P,Z)|^2\,ds
        &\le\frac{16}{3mV}\log(S_{m-2u}/S_m)\\
        &\le C\frac{1+\log(1+t)}m .                                \tag{6}
 \end{aligned}
\]
The divisors are \(3V\) and \(6V\), respectively. For the second inequality use YM-R296 Section 3. In the shifted convention \(Z_1\le1\), and the constant trial in the one-step Rayleigh quotient restricted to \(7V\) links at chord distance at most \((1+t)^{-1/2}\) from identity gives \(\lambda\ge e^{-48V}[c(1+t)^{-3/2}]^{7V}\) with an absolute \(c>0\). Thus \(\log(S_{m-2u}/S_m)\le\log S_1\le CV(1+\log(1+t))\). The paired conditional increments alone would not provide this absolute allowance. Here \(P\) is omitted in the unpinned experiment. The same estimates add over any deterministic set of links. They need no comparison of off-diagonal Fisher entries of different links.

For instance, for any measurable \(|f(P,Y)|\le1\) the derivative of its posterior mean in the observed link equals the posterior mean of \(f\) times the score **inside** that conditional expectation. Since the conditional score has zero mean, one can subtract the posterior mean of \(f\). Conditional Cauchy bounds the squared derivative by
\(\operatorname{Var}(f\mid P,Z)\mathbb E[|\nabla_{z_e}\log p(Y\mid P,Z)|^2\mid P,Z]\).
The variance is at most one, proving (6) for the squared derivative. More precisely, for event probability \(h=\Pr(Y\in E\mid P,Z)\),
\[
       \frac{|\nabla_{z_e}h|^2}{h(1-h)}
                  \le \mathbb E[|\nabla_{z_e}\log p(Y\mid P,Z)|^2
                                                  \mid P,Z] ,
\]
using the centered indicator and Cauchy, with the zero convention when the event is conditionally constant. The derivative energy of the square root of the full posterior density is one quarter of the score energy.

There is also an integrated local response bound. Let \(a_s(P,Z,Y)\) be a measurable test vector in the four coordinates of a chosen link, zero outside a bounded amplitude interval \(I\), with \(|a_s|\le1\). Formula (3) and Cauchy give
\[
 \begin{aligned}
 \left|\int_I C_s\,\mathbb E\left\langle a_s,\,
              F_e-\mathbb E[F_e\mid P,Z]\right\rangle ds\right|
       &\le \left(\frac{16|I|}{3mV}
                                 \log(S_{m-2u}/S_m)\right)^{1/2}.
 \end{aligned}                                                     \tag{7}
\]
The response has one specified link and can use the entire opposite slice. Its subtraction is conditional on the **whole noisy cut**. In (7) the test may depend on that cut too, but it may not inspect the unrevealed \(F_e\) directly. A local Wilson term with no posterior subtraction is outside this result.

For comparison with an ordinary endpoint gradient, put
\[
       D_{\rm end}=\mathbb E[F_+\mid U,Y]-\mathbb E[F_+\mid U].
\]
At fixed finite volume with \(j=0\) in the pinned experiment,
\[
 \begin{aligned}
      \lim_{s\to+\infty} J_0(s)/C_s^2 &=\mathbb E|D_{\rm end}|^2,\\
      \tfrac14\mathbb E|\nabla_U\log p(Y\mid U)|^2
                   &=t^2\,\mathbb E|\Pi_U D_{\rm end}|^2 .                   \tag{8}
 \end{aligned}
\]
The first equality follows from (3) after subtracting \(A_s U\) in the conditioning and letting the residual coefficient of \(F_+\) tend to zero. For example the conditional mean is a ratio of integrals against the tilt \(\exp(C_s z\cdot F_+-C_s^2|F_+|^2/2)\) evaluated at \(z=C_sF_++N\). These converge almost surely under a common choice of \(N\) and the means are bounded at this volume. The projection \(\Pi_U\) is onto the tangent planes at the individual unit quaternions. Differentiating the ordinary conditional density gives the second equality. Both adjacent electric layers contribute the same mean difference by time reflection, and the magnetic derivatives cancel by conditioning. This is the opposite conditional energy of YM-R266 (4). Bound (6) does not control this endpoint coefficient uniformly.

Indeed even in a bounded Gaussian signal experiment, take a single fair sign \(Y\), \(F\) consisting of \(N_0\) repetitions of \(Y\), and \(D\) in Section 1 constant. The integrated score is \(\log 2\), whereas the limit of \(J(s)/C_s^2\) is \(N_0\). This is only an observation example, with no claim of a transfer realization. It prevents deducing a dimension-independent endpoint comparison merely from (5) and boundedness of each entry.

### 5. A logarithmic-coupling sector control

Consider the two-state transfer on \(\{-1,1\}\) with counting reference and entries
\[
       T(x,y)=\frac{e^{t_m xy}}{2\cosh t_m},\qquad
             t_m=\tfrac12\log(m-1),\qquad 4\mid m .
\]
The flip probability is \(1/m\). The eigenvalues are \(1,\theta=1-2/m\), and
\(T^k(x,y)=(1+xy\theta^k)/2\). This is a smooth dependence on the coupling of a strictly positive finite transfer with positive spectrum. It uses scalar real crossing signals and no temporal rotations. Sections 1–3 apply with \(F_j=X_{j+1}\). We let \(m\) tend to infinity through multiples of four.

First \(B_{m/4}\) tends to a strictly positive constant. Indeed the conditional table of \((X_{m/4},Y)\) given \(U=x\) has entries proportional to
\[
               T^{m/4}(x,v)T^{m/4}(v,y)T^{m/2}(y,x).
\]
Its limiting entries are positive. Its middle matrix has limiting determinant \(e^{-1/2}>0\), since \(\theta^{m/4}\to e^{-1/2}\). The two diagonal rescalings preserve positive determinant, so the limiting conditional variables are dependent. Continuity of the finite information proves the assertion. On the other hand each integral in (1) through this quarter is \(O(1/m)\), since \(S_k=1+\theta^k\le2\) and (11) of YM-R296 applies with \(u=\lfloor3r/4\rfloor\). In particular at least a positive fraction of those integrals have size at least \(c/m\) for some absolute \(c>0\).

We check the first crossing separately. Given \(U=+1\), let \(p=\Pr(X_1=-1\mid U=+1)\), and \(p_y=\Pr(X_1=-1\mid U=+1,Y=y)\). Then
\[
          p=\frac{1-\theta^{m-1}}{m(1+\theta^m)},\qquad
          p_y=\frac{1-y\theta^{r-1}}{m(1+y\theta^r)} .
\]
All these numbers have order \(1/m\). In particular \(p_+/p\) has limit
\[
        \frac{1-e^{-1}}{1+e^{-1}}\,
                   \frac{1+e^{-2}}{1-e^{-2}}\ne1.
\]
The event \(Y=+1\) has probability bounded below given this pin. For \(z\to0\) and \(a\) in a fixed compact subset of \((0,\infty)\), binary divergence satisfies
\({\rm kl}(az,z)=z(a\log a+1-a)+O(z^2)\)
by Taylor expansion of the two complementary probabilities. Thus \(B_1\asymp 1/m\). Equations (1) and (2) both give integrated scores of this order.

In contrast the pinned first crossing at the **particular amplitude** \(s=0\) has
\[
                            J_0(0)\asymp \sqrt{\log m}/m .          \tag{9}
\]
To check (9), continue with \(U=+1\), set \(c=\sqrt{t_m}\), and subtract the known shift from the observation, leaving \(W=cX_1+N\). Write \(z=\Pr(X_1=-1\mid U=+1,W)\), \(z_y=\Pr(X_1=-1\mid U=+1,W,Y=y)\). The posterior odds satisfy
\[
             \frac{z_y}{1-z_y}
                      =a_y\frac{z}{1-z},\qquad
       a_y=\frac{p_y/(1-p_y)}{p/(1-p)} .
\]
All \(a_y\) and their reciprocals are bounded, and \(|a_+-1|\) is bounded below for large \(m\). Moreover \(\Pr(Y=+1\mid U=+1,W)\) is bounded below uniformly in \(W\), since it is a mixture of the two conditional probabilities given \(X_1\), both bounded below by the displayed transition formulas. It follows by \(z_y-z=(a_y-1)z(1-z)/(1+(a_y-1)z)\) that the expected squared score at the fixed pin is comparable to
\[
              c^2\,\mathbb E[z^2(1-z)^2\mid U=+1]
              =c^2 p\,\mathbb E[z(1-z)^2\mid U=+1,X_1=-1].
\]
Here the difference in conditional means of the scalar signal is twice the posterior probability difference. Given \(X_1=-1\) the log odds of \(z\) are
\[
         \log\frac{p}{1-p}+2c^2-2cN ,
\]
with the deterministic offset bounded since \(2c^2=\log(m-1)\). The function of the log odds equal to \(z(1-z)^2\) is positive, bounded below near zero, and integrable over the real line. The normal density of these log odds has supremum at most \(C/c\) and is at least \(c'/c\) on \([-1,1]\). Thus that last expectation is comparable to \(1/c\). The opposite pin is identical by symmetry. This proves (9).

Independent copies multiply transfer weights and add all the information and score quantities above. This gives extensive accumulation even with a genuine inverse-length gain for each integrated one-link score in a logarithmic-coupling model. It also rules out replacing the amplitude integral by its central value up to a universal constant in this class. It is not an example of the Wilson law.

## Not done / not checked

GAP: The integrated power in (6) applies after posterior subtraction, in a Gaussian observation. The signed pairing response of YM-R290 uses ordinary seam marks and a change of pairing on the other side. No upper estimate for that response follows here. Summing (1) across the quarter gives exactly the pinned information of YM-R294, whose small absolute value is open. The stationary full-field heat return in that test is also open. No physical mass gap is obtained.

## Resume here

For a pinned estimate, separate the loss \(g_{r-j-1}-g_{m-j-1}\) from the absolute pressure budget in (1). For a paired seam estimate, the missing step is to replace the cut-conditional subtraction in (7) by an admissible cancellation under the two pairing laws. Any passage to the endpoint in (8) must control how posterior energy is distributed over log amplitude.
