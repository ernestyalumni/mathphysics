# YM-SEED40. Edge variance under the actual fractional Wilson law

## Result

The loss of binary prediction in SEED39b controls a local conditional variance with an explicit scale. At each edge propose another transport uniformly in a chord cap of radius \(1/\beta\), forget the order of the two, and measure the variance of the posterior prediction given the unordered pair and all the other transports. For \(\beta\ge1\), the rate of loss is at least \(\beta/3\) times the sum of these conditional variances. The calculation uses the true density \(fh\) and preserves zero cost when the prediction is constant on a fiber.

For an unweighted choice of the updated edge, rejection in the associated Metropolis comparison tends to zero in mean at growing coupling, uniformly on the middle half of the interpolation. This does not imply the required variance bound. Section 6 identifies the precise summed comparison needed on the actual posterior. A separate control tests whether the graph, positive smoothing and good local comparisons alone could supply it.

## Labels

**Conjectured** pending independent review. **Source-claims** for K3a, SEED29 and SEED39b. The PI supplied the edge centering and exact extra square in (1). An internal reader corrected the Poisson integral estimate in §2. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps SEED29-parallel SEED39-cycles SEED39b-flow
do
    git show 4bc19228c:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. One edge of the actual prediction

Keep the three observed lists z in SEED39b at \(t\in[1/4,3/4]\), the original label triple D, \(f=f_t^++f_t^-\), \(h=h_t\), \(\rho=fh,\ w=\sqrt\rho\), and \(b=(f_t^+-f_t^-)/f\). Work at a fixed D of positive probability. All inner products use product probability Haar. Write \(P_u^e\) for the K3a semigroup on edge e alone, with positive generator \(L_e\). Use \(z'\) for a list differing only on e.

The dissipation \(-g_D'(t)=\sum_e D_e\) of SEED39b (4) splits by the additive generator. For any bounded \(c_e\) measurable in the other coordinates, \(d_e=b-c_e\), set
\[
 \begin{split}
 Q_e&=\langle wd_e,L_e(wd_e)\rangle
                   -\langle wd_e^2,L_e w\rangle\\
    &=\lim_{u\downarrow0}\frac1{2u}
          \int dz\,P_u^e(z,dz')w(z)w(z')|b(z')-b(z)|^2 ,\\
 D_e-2Q_e
    &=\lim_{u\downarrow0}\frac1{2u}\int dz\,P_u^e(z,dz')
       \left(\sqrt{f(z)h(z')}-\sqrt{f(z')h(z)}\right)^2
                                  |b(z')-b(z)|^2\ge0 .             \tag{1}
 \end{split}
\]
These follow by expanding the first square and symmetrizing the exact jump weight, as in SEED39b §3. The generator acts only in e and all derivatives there are bounded at fixed regulator, also for this choice of \(c_e\). In particular \(Q_e\) is independent of the centering, and both parts vanish on edges where b is constant at fixed other coordinates. Writing \(m_D=\int\rho b\), the signed correction from SEED39b (6) is exactly
\(2\kappa(g_D-m_D^2)-\sum_e Q_e\).

### 2. Small jumps in a fractional Wilson step

We first bound the jump form on the unit three-sphere. Use the radial construction of K3a §1. The normalized evaluation measure \(\mu_{r,T}\) of the equation \((\Delta-1)u=0\) in a four-dimensional ball of radius T, evaluated at \(r\xi\), has harmonic multipliers \(u_j(r)/u_j(T)\) in the notation of SEED39b. For \(s_0=r/T\) the ordinary harmonic Poisson kernel against probability Haar on directions \(\eta\) is
\[
          P_{s_0}(\xi,\eta)=\frac{1-s_0^2}{|s_0\xi-\eta|^4}.
\]
It has multipliers \(s_0^j\) by harmonic extension. We claim the lower bound of measures
\[
 \mu_{r,T}(\xi,d\eta)\ \ge\
   P_{s_0}(\xi,\eta)\left(1-\frac{T^2}{4}|s_0\xi-\eta|^2\right)_+
                                                        d\eta .    \tag{2}
\]

For nonnegative continuous boundary data let U be the ordinary harmonic solution and V the solution of \(-\Delta V=U\) with zero boundary. The massive solution lies between \(U-V\) and U. Indeed \(0\le u\le U\) by the maximum principle and \(-\Delta(U-u)=u\le U\). Normalizing evaluation by the massive solution for boundary one only increases the resulting positive measure. For harmonic degree j the multiplier of V is
\((T^2-r^2)s_0^j/[4(j+2)]\),
by applying the Euclidean Laplacian to \((T^2-r^2)\) times the homogeneous harmonic polynomial. Hence its kernel is
\[
   \frac{T^2-r^2}{4}\int_0^1 v P_{s_0v}(\xi,\eta)\,dv
          \ \le\ \frac{T^2-r^2}{4|s_0\xi-\eta|^2}.
\]
Indeed for \(\mathcal A(v)=|s_0v\xi-\eta|^2\) we have \(P_{s_0v}=(v/\mathcal A(v))'\). Integrate by parts and drop the nonnegative subtracted integral. These kernel identities extend from finite harmonic sums by uniform approximation. Combining the two lower bounds, zero and the signed difference, gives (2).

Partition \([\beta,2\beta]\) into intervals \([r,T]\). In the sum of the corresponding evaluation measures the lower density in (2) converges pointwise away from \(\eta=\xi\), for \(d=|\xi-\eta|\le1/\beta\), to
\[
       d^{-4}\int_\beta^{2\beta}\frac2r(1-r^2d^2/4)\,dr
       \ge (2\log 2-3/4)d^{-4}\ge \tfrac12 d^{-4}.                \tag{3}
\]
Here \(T^2|s_0\xi-\eta|^2=(T-r)^2+rT d^2\), and the positive part gives the same integral on this range. The factors tend to the displayed integrand after division by the radial interval length. The last bound uses \(\log2\ge2/3\).

For clarity, applying (3) to the weighted square in (1) is justified as follows. On a finite partition the summed generator \(\sum(I-\mu_{r,T})\) has nonnegative multipliers bounded above by \(L_j\) since \(1-x\le-\log x\) for positive x and the log ratios telescope. As in K3a extend the radial upper endpoint to infinity on a diagonal sequence, with mesh on \([\beta,2\beta]\) going to zero, giving convergence to \(L_j\) for each j. The multiplier bound yields convergence on smooth functions, also in each of the two terms defining \(Q_e\) using \(c_e=0\). Each finite jump integral has nonnegative integrand. Keep the displayed radial interval and use Fatou on the square, then (1). This gives
\[
 D_e\ \ge\ 2Q_e\ \ge\
    \frac12\int dz\int_{|z_e-z'_e|\le1/\beta}
     \frac{w(z)w(z')}{|z_e-z'_e|^4}|b(z')-b(z)|^2\,dz'_e .         \tag{4}
\]
The diagonal is null and the local integral is finite by smoothness of b.

### 3. A conditional variance for an unordered pair

Draw z under \(\rho\,dz\) and propose \(z'_e\) uniformly in the chord cap of radius \(\delta=1/\beta\) around \(z_e\). Write q for this symmetric one-edge proposal. Retain the other coordinates and the unordered pair of alternatives on e. The conditional probabilities of the original point are proportional to \(\rho(z),\rho(z')\). The expected conditional variance of b is
\[
 J_e=\frac12\int dz\,q(z,dz')
       \frac{\rho(z)\rho(z')}{\rho(z)+\rho(z')}\,|b(z')-b(z)|^2.     \tag{5}
\]
The factor one half comes from symmetrizing the ordered sampling law. The mass \(v_\delta\) of the Haar cap is at least \(\delta^3/6\) by the radial density in SEED36b. Since \(\rho\rho'/(\rho+\rho')\le ww'/2\), (4) implies
\[
 \boxed{\displaystyle D_e\ge 2Q_e\ge
                   2\beta^4 v_\delta J_e\ge(\beta/3)J_e.}         \tag{6}
\]
This is a variance under the actual conditional probabilities, with no ratio between the largest and smallest density on the whole sphere. For the corresponding Metropolis proposal, its Dirichlet form with the usual factor one half lies between \(J_e\) and \(2J_e\), since the minimum of the two densities lies between their product divided by their sum and twice that value.

For comparison let \(p_e\) be the normalized density of the edge given the other coordinates \(\hat z\), and let \(r_e=\inf p_e/\sup p_e\) on that fiber. Conditional Haar in (1) and the single-link spectral gap \(\kappa\) give
\[
        Q_e\ge \kappa\,E_{\hat z}\left[
              r_e\operatorname{Var}_{p_e}(b)\right].             \tag{7}
\]
Indeed bound the product of the two square roots of conditional densities below by \(\inf p_e\) and use
\(\operatorname{Var}_{p_e}(b)\le\sup p_e\,\operatorname{Var}_{\rm Haar}(b)\).
While valid, this estimate can lose the smallest density even where the test changes only between nearby likely states. Neither (6) nor (7) is itself a factorization of the total variance.

### 4. Actual mean rejection

For the Metropolis update in §3, a specified edge position e at a specified cut has rejection probability
\[
        E_{\rm orig}[\text{rejection at e}]
       \le C\beta^{-1/2}\big(1+\log\beta\big)^{3/2}                \tag{8}
\]
uniformly for \(1/4\le t\le3/4\). This averages over the actual labels, sign, transports and proposal. It is not a supremum over histories or a guarantee for a position chosen after looking at z.

In fact the rejection is half the integrated absolute difference between the two stationary ordered pair densities. The proposal can be realized by right multiplication by a Haar cap element V independent of z, so this is the mean, over V, of total variation from translating that coordinate. Before averaging out the original fields and sign, the e coordinate is independent of the other inserted variables and has density
\[
                p_{x,y}(u)=k_t(x,u)k_{1-t}(u,y)/k_1(x,y)
\]
from SEED39b (1). Keeping D while integrating over the original conditional latent law only decreases the averaged total variation. No new draw of another coordinate is made when comparing densities.

Uniformly in the indicated times,
\(\|k_t\|_2\le C\beta^{3/4}\) and \(\|\nabla k_t\|_2\le C\beta^{5/4}\).
For the squares of these norms sum \((j+1)^2 e^{-2tL_j}\) and the same terms times \(j(j+2)\), respectively. K3a (1) gives
\(L_j\ge c\sum_{i=1}^j\min(i/\beta,1)\ge c'\min(j^2/\beta,j)\).
Summing first a Gaussian bound to j of order β and then an exponential tail proves both estimates. Translating by V moves by geodesic distance at most \(2/\beta\). Differentiate along this translation in each factor and use Cauchy. The conditional total variation is at most
\[
    \min\{1,C\beta/k_1(x,y)\}
         \ \le\ \min\{1,C\beta^{-1/2}\exp(\beta c_f)\},
\]
since \(k_1(x,y)=\exp(-\beta c_f)/J(\beta)\) with
\(J(\beta)=\int e^{-\beta|u-1|^2/2}du\le C\beta^{-3/2}\)
by radial integration. The two path endpoints x,y here are the two path **products** on the original crossing face f. For each true sign the assigned copy is an original periodic Wilson field once data are averaged. Use \(\min(1,a)\le a^{1-\epsilon}\) and SEED29 §4,
\(E e^{(1-\epsilon)\beta c_f}\le\epsilon^{-3/2}\),
with \(\epsilon=1/(1+\log\beta)\) when \(\beta>1\). This proves (8), using the trivial bound at one.

### 5. The part lost at common estimates

Let \(\mathcal V_D=g_D-m_D^2\) be the variance under the true density. At fixed D subtract the average of b on a fiber only when evaluating the jump on that fiber. Summing these centered edge forms gives the exact signed correction
\[
                      B_D=2\kappa\mathcal V_D-\sum_e Q_e .          \tag{9}
\]
This follows by summing the two terms in (1) with the common centering of SEED39b, then using independence of the choice of \(c_e\). Replacing the second term of (9) by a product-Haar sum without the density weights has no justification. Even if the acceptance in (8) is good on average, the response can be concentrated where a single update has negligible effect.

### 6. A physical sufficient scale

For \(k=1,\ldots,H=\lfloor s/4\rfloor\), put
\(\mathcal J_k(t)=\mathbb E_D\sum_e J_e\)
using the observed label distribution at this cut. Write \(a_k=\mathbb E_D m_D^2\). Suppose for a positive number \(\gamma\), common at this regulator, and integrable errors \(u_k(t)\ge0\),
\[
 \mathcal J_k(t)\ge
      \gamma\{g_k(t)-a_k-u_k(t)\},\qquad 1/4\le t\le3/4 .          \tag{10}
\]
It suffices to check the actual posterior alone. For example a test of (10) can use the variance of a two-choice posterior given the other entries and the proposed unordered pair, averaged in (5). It must also include the global variance on the right. A full gap for all test functions would be stronger.

Combining (6) with SEED39b (2),(4), write \(c=\beta\gamma/3,\ r=e^{-c/2}\) and
\(\bar u_k=c(1-r)^{-1}\int_{1/4}^{3/4}e^{-c(3/4-t)}u_k(t)\,dt\).
The same scalar integration as in SEED39b gives
\[
        G(Q;D_{\rm shell})\le
               r^H+(1-r)\sum_{k=1}^H r^{k-1}(a_k+\bar u_k).       \tag{11}
\]
For constant labels and zero errors it would suffice to have
\[
     \gamma\ \ge\ \frac{6}{\beta H}
                         \log\frac{1}{2\epsilon_*-\epsilon_*^2},
                   \qquad \epsilon_*=\frac1{150000},
\]
at the issued cutoffs. This specifies the integrated target scale for the **sum** of the unordered-pair variances, with no division by the number of links. The statement uses the direct SEED4 first-mask criterion only.

## Not done / not checked

**GAP:** Equation (10) at this strength is unproved. The uniform-in-width bound (8) has no factor of the squared prediction change and cannot supply it. The physical width is \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) with cutoff first at each fixed issued outer index and then the same outer returns. This is a finite comparison on the unselected Wilson law. No other mask or continuum gap is settled.

## Resume here

Test (10) against a positive binary mixture on the actual crossing graphs. In particular one should distinguish the conditional variance of a single position from the global variance of a redundant sign, even when the one-position densities are uniformly comparable to Haar. Such a control must identify which non-Wilson choices of the central or end measures it makes.
