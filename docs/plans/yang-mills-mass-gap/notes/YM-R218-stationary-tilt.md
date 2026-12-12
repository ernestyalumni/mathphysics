# YM-R218 | A homogeneous perturbation of one stationary crossing

## Result

There is a pressure test for decay of the entire periodic transfer trace. It concerns one extra interaction \(b\) inserted identically at every temporal crossing of a spatial torus. The interaction can couple an entire spatial layer. Its gradient in any one spatial link of either argument is bounded by \(6t/\alpha\), with \(\alpha\) an adjustable time scale. The interaction is further restricted to a family of Gaussian averages in Section 2.

Let \(p(b)\) be the increase of log partition function per time step at the *same spatial size*, in the limit of arbitrarily long times. A sufficient test is \(p(b)\le\varepsilon/\alpha\) for that family. Alternatively one may bound a derivative of the pressure by the energy of the perturbation in **one** stationary crossing of the perturbed law. Both tests imply
\[
          \log S_{2r+2}
            \le \frac{\alpha}{2+\alpha}\log S_{2r}
                              +\frac{2\varepsilon}{2+\alpha}
                   \qquad (r\ge1).                                 \tag{1}
\]
Here \(S_j\) is the *unperturbed* normalized projected transfer trace. Iteration has a total error at most \(\varepsilon\), independent of the number of steps. The limiting price of the derivative test at \(\alpha=4\sqrt{tC}\) is at the scale of the logarithmic Sobolev inequality in YM-R215. We do not need it for arbitrary path likelihoods or for a time-dependent list of perturbations.

At running \(t\sim a_0\log M\), one common finite upper bound on the strip cost at one fixed reference physical width suffices together with this test at \(\alpha\) of order \(M\), with \(\varepsilon=1/80\). Both inputs are open. The pressure criterion is dual to one-step hypercontractivity up to the shift \(\alpha\mapsto\alpha+2\), as detailed in Section 4. Its achievement is a different formulation of the input. The derivative criterion restricts the range of equilibrium laws tested in the long-period entropy comparison. No strict separation in strength from that comparison is asserted.

## Labels

**conjectured**. Paper reduction using the observation and entropy argument in YM-R215 and the stationary repetition idea in YM-R217. The pressure variational formula is the usual eigenfunction change of measure. No measurement or formal replay.

## Evidence

### 1. Stationary pairs and entropy rates

Use the fundamental \(SU(2)\) Wilson field of YM-R215 at fixed \(t>0\) and fixed spatial torus with even periods at least four. Let \(\Omega\) be the spatial links with product probability Haar. Write \(D\) for its unprojected one-step kernel in YM-R215 (2), with strictly positive normalized ground function \(\psi_0\) and largest eigenvalue \(\lambda_0\). It includes the two spatial half-weights and the factor \(e^{t(x\cdot y-3V)}\). In this section work first with the **unprojected** stationary transition
\[
      P_0(x,dy)=\frac{D(x,y)\psi_0(y)}{\lambda_0\psi_0(x)}\,dy,
      \qquad \pi(dx)=\psi_0(x)^2dx,\qquad
                   \xi(dx,dy)=\pi(dx)P_0(x,dy).
\]
The right argument is the new spatial slice rotated by the temporal links of this crossing. The probability \(\xi\) is symmetric and invariant under simultaneous site rotations. The reference \(P_0\) has a continuous strictly positive density against \(\pi\), bounded above and below on the compact product at fixed size.

For a symmetric simultaneously invariant pair probability \(\nu\), let \(\eta\) be its common marginal. Use
\[
 H(\nu)=D_{\rm KL}(\eta\|\pi),\qquad
       e(\nu)=D_{\rm KL}(\nu\|\eta P_0),\qquad
       D_{\rm KL}(\nu\|\xi)=H(\nu)+e(\nu).
\]
In particular \(e\) is the relative entropy per step for repeating this pair as a stationary Markov chain. We do not require the pair law to factor. Finite \(e\) gives finite \(H\). Indeed \(D_{\rm KL}(\nu\|\eta\otimes\pi)\le e+\log\sup(dP_0/d\pi)\), and one can project onto the second marginal.

Take any continuous symmetric simultaneously invariant \(b(x,y)\) and let \(D_b=e^bD\) have largest eigenvalue \(\lambda_b\). Put \(p(b)=\log(\lambda_b/\lambda_0)\). A compact symmetric integral operator with strictly positive continuous kernel has a simple largest eigenvalue, a strictly positive continuous ground function and strict dominance in modulus. For example the absolute-value comparison is strict for a sign-changing maximizer of the magnitude of the quadratic form, and a nonnegative nonzero eigenfunction is strictly positive. This also precludes a negative eigenvalue of equal modulus. The ground function is invariant by simplicity. The kernel need not be positive semidefinite after perturbation.

Projection onto site invariants commutes with \(D_b\). Its product with \(D_b\) is precisely the transfer obtained by multiplying at every crossing by \(\exp b(x,h\cdot y)\) before integration of the temporal links. Thus
\[
             p(b)=\lim_{N\to\infty}\frac1N
                  \log\frac{Z_N(b)}{Z_N(0)}                         \tag{2}
\]
with periodic time length \(N\) at this fixed spatial size. The trace of each projected power for \(N\ge2\) exists by the Hilbert–Schmidt bound and its ratio to the top power tends to one, by square summability of the ratios and strict dominance. Projecting the interaction alone would give a different pressure.

Let \(P_b\) be the ground transform of \(D_b\), and \(\xi_b\) its symmetric equilibrium pair. Then
\[
    p(b)=\max_\nu\left(\int b\,d\nu-e(\nu)\right),\qquad
    e(\xi_b)=\left.\partial_s p(sb)\right|_{s=1}-p(b)
                                    \le p(2b)-2p(b).               \tag{3}
\]
Indeed with \(u=\psi_b/\psi_0>0\), the log transition ratio is \(b(x,y)-p(b)+\log u(y)-\log u(x)\). The last two terms cancel against equal marginals. The deficit in the maximum formula is \(D_{\rm KL}(\nu\|\eta P_b)\), zero only at \(\xi_b\) by uniqueness of the invariant probability of the strictly positive transition. This uniqueness follows also from its uniform minorization at fixed size. The derivative in (3) equals \(\int b\,d\xi_b\). For a direct proof, the optimizing pairs for \(sb\) converge weakly to \(\xi_b\) as \(s\to1\) by compactness, uniqueness and lower semicontinuity of \(e\). The latter follows from the continuous-test variational formula for relative entropy and weak continuity of \(\eta\mapsto\eta P_0\). Bounding the difference quotients by the two optimizing linear functionals gives the assertion. Convexity gives the last comparison.

### 2. A small class of perturbations

Use fresh Gaussian observations \(Z_s=A_s X+B_s Y+G\) of a single pair with \(A_s=\sqrt t\,e^s,\ B_s=\sqrt t\,e^{-s}\), writing \(\nu_s,\xi_s\) for observation laws. In what follows \(w=1/2\) on \([-1,1]\), zero elsewhere. Fix \(\alpha\ge1\) and put
\[
 \begin{split}
   \Phi(\nu)&=\int w(s)D_{\rm KL}(\nu_s\|\xi_s)\,ds,\\
   b_\nu(x,y)&=\frac1\alpha\int w(s)\,\mathbb E_G
          \log\frac{d\nu_s}{d\xi_s}(A_s x+B_s y+G)\,ds .
 \end{split}                                                       \tag{4}
\]
The class of pairs is that of Section 1. It includes singular pairs when defining (4). Each \(b_\nu\) is smooth by Gaussian convolution and invariant by equivariance. It is symmetric since exchange sends \(s\) to \(-s\). As in YM-R215, compactness and bounded shifts give a uniform linear-growth bound on the Gaussian log ratios, with constants allowed to depend on volume and coupling. Hence \(\Phi\) is bounded and weakly continuous.

The score of this log ratio in every observation block has Euclidean length at most \(2(A_s+B_s)\), by the posterior mean formula for unit quaternions. Thus the derivative in one spatial link of \(x\) has norm at most
\[
       \frac{2}{\alpha}\int w(s)A_s(A_s+B_s)\,ds
                  =\frac{2t}{\alpha}(1+\sinh(2)/2)<\frac{6t}{\alpha}.
\]
The same holds in \(y\). The derivative at a temporal site of \(b_\nu(x,h\cdot y)\) has norm at most \(36t/\alpha\) by the six incident links. The full time sum uses a spatial link twice. These estimates do not control the oscillation of the whole interaction uniformly in volume.

For every other pair \(\sigma\), \(\alpha\int b_\nu\,d\sigma\le\Phi(\sigma)\), with equality at \(\nu\), by the observation relative entropy identity. Thus
\[
 \boxed{\displaystyle
       \max_{\sigma}\{\Phi(\sigma)-\alpha e(\sigma)\}
                     =\alpha\max_\nu p(b_\nu) .}                   \tag{5}
\]
In detail, the left maximum exists by compactness and semicontinuity. It bounds each pressure on the right after the factor \(\alpha\), by (3). At a maximizer \(\nu\) on the left, the affine observation lower bound attains equality, so equality also holds in the pressure variational formula with \(b=b_\nu\). Thus **every** such maximizer satisfies
\[
                           \nu=\xi_{b_\nu}.                         \tag{6}
\]
The identity (5) includes the normalization against \(\xi_s\). It would fail if an arbitrary additive constant were allowed in (4).

The first sufficient hypothesis for (1) is
\[
                        p(b_\nu)\le\varepsilon/\alpha              \tag{7}
\]
for all the pairs in (4), with \(\varepsilon\ge0\). By (5) it actually suffices at the solutions of (6). This is a pressure inequality at small perturbation **gradient**. It is not obtained simply by Taylor expansion of (2) at zero.

### 3. An alternative derivative hypothesis

At a pair of finite \(e\) let \(J_s=\int|\nabla\log(d\nu_s/d\xi_s)|^2d\nu_s\) in the Euclidean observation coordinates. Then
\[
              H-e\le\Phi\le H+e,\qquad
                  \int_{\mathbb R}J_s\,ds\le 4e .                   \tag{8}
\]
The upper entropy estimate is data processing. The lower bound follows by adjoining the observation, under which the reference pair is conditionally independent because \(A_s B_s=t\). The sum of the divergences of the two projections \((X,Z_s),(Y,Z_s)\) is at most \(H+e+D_{\rm KL}(\nu_s\|\xi_s)\), by conditional relative entropy against a product. Each projection costs at least \(H\). For the Fisher estimate apply YM-R215 Section 2 directly to this pair. Each directional cost is exactly \(e\) by symmetry. Explicitly the observation score consists of two posterior mean differences multiplied by their amplitudes. Jensen after conditioning also on the other end bounds the integrated square of each term by the corresponding conditional KL, since the reference posterior mean did not change. The forward amplitude has log differential \(ds\) and the backward one \(-ds\). Squaring the sum costs at most twice the sum of those two costs.

Use spatial gradients in the product round metrics and denote by \(R_y\) the derivative along rotations of \(y\) by the site group with product unit round metrics. These are the same metrics as for temporal links in YM-R215 (3), so a unit speed site rotation moves each incident link at unit speed. Define
\[
 \mathcal E_\nu(b)=\big(\|d_x b\|_{L^2(\nu)}
                      +\|d_y b\|_{L^2(\nu)}\big)^2
                                      +\|R_y b\|_{L^2(\nu)}^2.
\]
This is an upper bound for the energy per step of the repeated interaction under a stationary law with pair \(\nu\). At each spatial slice two adjacent terms differentiate, and a temporal link occurs in just one term. Moving a derivative through a fixed gauge rotation preserves its length. The triangle inequality in \(L^2\) suffices, irrespective of the joint law of neighboring crossings.

As in YM-R215 Section 3, put \(L(s)=(e^s+e^{-s})^2+12e^{-2|s|}\). Then
\[
  \begin{split}
   Q&=\int w(s)^2 L(s)\,ds
       =1+\tfrac12\sinh(2)+3(1-e^{-2})<6,\\
   \mathcal E_\nu(b_\nu)&\le
         \frac{tQ}{\alpha^2}\int_{\mathbb R}J_s\,ds
                     \le \frac{4tQ}{\alpha^2}e(\nu).                \tag{9}
  \end{split}
\]
Indeed for the integrand in (4) before weighting, Gaussian Jensen and tangent projection bound the two spatial norms by \(A_s\sqrt{J_s},B_s\sqrt{J_s}\). The norm of the site derivative is bounded by \(\sqrt{12}\) times either spatial norm. For one choice use six incident links and two ends per link. For the other use also simultaneous invariance to differentiate the opposite argument. Apply the triangle inequality for \(\sqrt{\mathcal E_\nu}\) and Cauchy–Schwarz in \(s\).

Here is a second sufficient hypothesis for (1). Take \(C>0\), \(\alpha\ge\max(1,4\sqrt{tC})\). For the perturbations of (4) require
\[
      \left.\partial_s p(sb)\right|_{s=1}-p(b)
           \le \tfrac C2\mathcal E_{\xi_b}(b)
            \quad\text{whenever }H(\xi_b)>\varepsilon .           \tag{10}
\]
The bound with \(p(2b)-2p(b)\) in place of the left side is sufficient by (3). For either test we can further restrict to (6). In fact at a maximizer with \(H>\varepsilon\), (3), (9) and (10) would give \(e\le 2CtQe/\alpha^2\le3e/4\), impossible since zero rate singles out \(\xi\). Thus \(H\le\varepsilon\) at every maximizer. By (8) and \(\alpha\ge1\) the maximum in (5) is at most \(\varepsilon\). This gives (7).

For comparison, suppose on arbitrarily long time circles of this fixed spatial size the original periodic field law satisfies the invariant logarithmic Sobolev inequality of YM-R215 (3) with coefficient \(C\). It can have an additive defect \(o(N)\int F^2\) for circle length \(N\). For a fixed smooth symmetric invariant \(b\) use \(F^2\) proportional to \(\exp\sum_i b(x_i,h_i\cdot x_{i+1})\), normalized to integral one. Divide the inequality by \(N\). The entropy side tends to (3)'s derivative minus the pressure, and the energy side has upper limit at most \(C\mathcal E_{\xi_b}(b)/2\). Indeed (2) gives the normalizing term. The rotated pair marginal under this tilted periodic law converges against every continuous test to \(\xi_b\). Insert the test in one crossing, integrate its temporal links, and contract the resulting bounded kernel against the normalized remaining transfer power. That power tends to the top projector in Hilbert–Schmidt norm, by the argument for (2). The invariant ground weights permit rotation of the right argument back to the common frame in the limit. Apply this convergence also to the squared derivative norms and use the preceding triangle bound at finite \(N\). Thus the original long-period inequality would imply (10) even outside the class (4). We need no logarithmic Sobolev inequality for a modified field.

### 4. Returning to the projected trace

From (5), (7) and (8), for every pair of finite rate,
\[
                H\le (1+\alpha)e+\varepsilon.                     \tag{11}
\]
Let \(P\) be the ground transform of the gauge-projected unperturbed transfer, so \(P=P_0\Pi\) for the site average \(\Pi\). It is positive semidefinite by the exponential tensor series and commutation. Put
\[
 q=\frac{2(1+\alpha)}{2+\alpha}=1+d,\quad
 d=\frac{\alpha}{2+\alpha},\qquad q'=\frac{q}{q-1}.
\]
For an invariant positive bounded slice function \(f\) bounded away from zero, take the pair density \(f(x)f(y)/\langle f,Pf\rangle_\pi\) against \(\xi\). This is symmetric and simultaneously invariant. The Gibbs identity and (11) give
\[
 \begin{split}
  \log\langle f,Pf\rangle_\pi
     &=2\int\log f\,d\eta-H-e\\
     &\le 2\log\|f\|_q+2H/q-H-e
      \le 2\log\|f\|_q+\varepsilon/(1+\alpha) .
 \end{split}
\]
Here all slice norms are in \(\pi\). Use Cauchy–Schwarz for the positive semidefinite form to handle two different tests, positivity of the kernel to take absolute values, and gauge averaging on either side to drop invariance. Approximation and duality yield
\[
                   \|P f\|_{q'}\le
                  \exp(\varepsilon/(1+\alpha))\|f\|_q .           \tag{12}
\]
For \(f\) the row density of \(P^r\) starting at \(x\), both \(f\) and \(P f\) integrate to one. Interpolate at both ends to get
\[
            \|P f\|_2^2\le\|P f\|_{q'}^q
                \le e^{(1-d)\varepsilon}\|f\|_q^q
                \le e^{(1-d)\varepsilon}(\|f\|_2^2)^d .
\]
Integrate in \(x\), use concavity of the power \(d\), and identify the two squared Hilbert–Schmidt norms. This proves (1).

There is an informative converse, pointed out in the Opus review. For a symmetric simultaneously invariant \(\nu\) of finite rate use the slice test \(f=(d\eta/d\pi)^{1/q}\) in the quadratic form bound of (12). Its \(q\)-norm is one and it is invariant since \(\eta,\pi\) are. The relative entropy test for \(f(x)f(y)\) against \(\xi\) gives
\[
 H+e\ge 2H/q-\log\langle f,P f\rangle_\pi
             \ge 2H/q-\varepsilon/(1+\alpha) .
\]
For rigor truncate \(f\) to \([1/j,j]\) first. There is convergence in \(L^q(\pi)\) by domination and convergence of the logs in \(L^1(\eta)\) because \(H<\infty\). The quadratic forms converge by (12). This is exactly (11). Conversely (11) implies the pressure bound (7) **with \(\alpha+2\) in place of \(\alpha\) throughout (4)–(7)**, since then
\[
 \Phi-(\alpha+2)e\le H-(\alpha+1)e\le\varepsilon .
\]
Thus (11) and (12) are equivalent at the given parameter, and (7) is sandwiched between versions of the same test at parameters two apart where defined. This does not imply the same equivalence for the trace recurrence (1) or the derivative criterion (10).

### 5. Reference scale

Take integers \(m=LM\) even and \(u=b_0 M\ge2\), with \(L>b_0\ge1\). At one common coupling \(t\) take the hypothesis (7) or (10) at spatial sides \(2m\), and let \(K_u\le B\) be the strip bound at spatial sides \(2u\). As in YM-R215 (10), for \(2r=2\lceil u/2\rceil\), YM-R165 (1) gives
\[
            \log S_{2r}\le (2m/u-1)^3B .
\]
Since \(S_j=\operatorname{Tr}(P^j)\ge1\) by positivity of the spectrum and the unit eigenvalue, it follows that
\[
          K_m=2\log S_m-\log S_{2m}
             \le 2 d^{(m-2r)/2}(2L/b_0-1)^3 B +2\varepsilon .     \tag{13}
\]
Suppose \(t\sim a_0\log M\) with \(a_0>0\), \(\alpha\le A M\), \(\varepsilon=1/80\), and fixed \(A,B,b_0\). For arbitrarily large integers \(L\), require simultaneous hits at arbitrarily large \(M\) for that \(L\). Use \(d^k\le\exp(-2k/(\alpha+2))\). For each such \(L\) the upper limit of \(d^{(m-2r)/2}\) on the hits is at most \(\exp(-(L-b_0)/A)\). Thus a single sufficiently large fixed \(L\) gives \(K_m<1/20<\log(53/50)\) at arbitrarily fine hits. Using (10) one can take \(C\le A_0 M^2/t\) with \(A_0\) fixed and choose \(\alpha=\max(1,4\sqrt{tC})\).

## Not done / not checked

GAP: there is no estimate here on (7) or (10) at physical running. Individual gradients are small, but correlations over a whole spatial layer could make the pressure large. Even the elementary bound \(p(b)\le\sup b\) has no such scale control. A transfer gap controls a quadratic form near the constant function. The variational maximum in (5) includes measures far from the reference, with potentially very large likelihood ratios. A local second derivative calculation at zero would need additional uniform control along the tilt. Neither reference cost nor continuum construction nor mass gap follows unconditionally.

## Resume here

Compare direct estimates of (12) for actual transfer rows with entropy rates at the equilibria in (6). Test pressure comparisons that charge the reference through a smaller spatial box, with an error independent of the number of crossings. A bound on the pressure itself at scale \(\varepsilon/\alpha\) would already suffice without the derivative test.
