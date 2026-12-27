# YM-PAIR1c. Actual chain messages, an obstruction and a finite uniform reduction

For a finite chain of S³ spins with nearest-neighbor interaction beta times their Euclidean inner product and arbitrary onsite linear fields, the incoming endpoint message is obtained by products of
\[
 (T_b w)(x)=\int_{S^3}e^{\beta x\cdot y+b\cdot y}w(y)\,d\sigma(y).
\]
This note gives a quantitative reduction of all such messages to a finite, bounded-field suffix problem at fixed beta, \(0<\beta\le12/5\). It also shows that the covariance bound \(I/4\) and gap 3 for a linear tilt in PAIR1 need not survive an actual incoming message. The finite reduction has an error budget for testing the genuine pair prediction odds at an edge of a chain. A uniform bound below one on those odds for arbitrary chains is open.

**Status:** analytic, pending independent review. Uses the tilt formulas and covariance comparison of PAIR1 at a7a30b89f. The sharper two-step diameter bound in §2 is from the Astra analytic chain lane, independently derived here. The binary endpoint reduction in §4 is the PI's proposal using GLUE6v (2570dc8ff). No numerical measurement, finite cover or GPU run.

## 1. Obstruction to retaining the linear-tilt covariance and gap

Let n be a fixed unit vector and put \(t=n\cdot y\). Use an actual terminal spin with field \(a n\) to send the message \(w_a(y)=Z(|\beta y+a n|)\). Write \(Z\) and \(A=(\log Z)'\) as in PAIR1. Taylor expansion of the smooth vector function \(\log Z(|v|)\) at \(\beta y\) gives uniformly in y as a tends to zero,
\[
 \log w_a(y)=\log Z(\beta)+a A(\beta)t
  +\frac{a^2}{2}\left[\frac{A(\beta)}{\beta}
       +\left(A'(\beta)-\frac{A(\beta)}{\beta}\right)t^2\right]
  +O(|a|^3).                                                       \tag{1}
\]
Choose the receiving onsite field \(-a A(\beta)n\), absorbing the linear term. This is a real two-spin chain with its terminal spin integrated out. Let \(c=(A'(\beta)-A(\beta)/\beta)/2<0\), by strict decrease of \(A(r)/r\) for r>0. The resulting y density is proportional to \(1+c a^2t^2+O(|a|^3)\), after removing a scalar constant.

For any fixed unit \(e\perp n\), the observable \(s=e\cdot y\) has mean zero by rotational symmetry. Using the Haar moments \(E s^2=E t^2=1/4\) and \(E s^2t^2=1/24\) and normalizing the density gives
\[
 \operatorname{Var}(s)
   =\frac14+\frac{A(\beta)/\beta-A'(\beta)}{96}a^2+O(|a|^3)
   >\frac14                                                       \tag{2}
\]
for sufficiently small nonzero a. Its spherical gradient squared is \(1-s^2\), so its Rayleigh quotient is \((1-\operatorname{Var}(s))/\operatorname{Var}(s)<3\). These are explicit failures of the linear-tilt covariance and spectral estimates for a genuine chain marginal. The same failure occurs for a conditional spin in a longer chain, by fixing its other neighbor and subtracting the resulting linear field from its onsite field.

The quadratic non-affine term in (1) has oscillation \(|c|a^2+O(|a|^3)\) even after optimizing a further affine subtraction. For the lower bound, average the residual at n and -n and compare to the average at e and -e. The linear term cancels. The upper bound uses the displayed quadratic expansion. Linear-message replacement alone therefore has a real second-order error.

## 2. Uniform truncation of the past

For strictly positive functions on a compact sphere define the scale-invariant distance \(d_H(w,v)=\operatorname{osc}\log(w/v)\). Every incoming message of the form \(\int e^{\beta x\cdot y}\lambda(dy)\) with probability \(\lambda\) satisfies \(\operatorname{osc}\log w\le2\beta\). Pinned boundary and constant messages also satisfy this. Onsite factors enter through the field in \(T_b\).

For a positive kernel K let Delta bound the absolute crossed log difference \(\log K(x,z)+\log K(x',z')-\log K(x,z')-\log K(x',z)\). Then
\[
 d_H(Kw,Kv)\le\tanh(\Delta/4)d_H(w,v).                              \tag{3}
\]
For a direct proof interpolate \(w_s=v\exp(s\log(w/v))\). The derivative of \(\log(Kw_s)(x)\) is the mean of \(\log(w/v)\) under the normalized row tilted by \(w_s\). Two rows have density ratio between bounds a and b with \(b/a\le e^\Delta\). Their TV distance is at most \((1-a)(b-1)/(b-a)\), by the secant majorant of the convex positive part function under the denominator row. For fixed \(r=b/a\) this is at most \((\sqrt r-1)/(\sqrt r+1)\), since \(1/a+ra\ge2\sqrt r\). The equality-ratio case gives zero. Bound the derivative difference by TV times \(d_H\), integrate in s, and take the oscillation. A transfer is also nonexpansive by positivity.

In two successive transfers, after integrating the middle spin, the kernel from z to x is \(K_b(x,z)=Z(|b+\beta x+\beta z|)\), up to an onsite factor on z, which cancels from the crossed difference. The Hessian \(D^2\log Z(|v|)\) is the covariance of a linear spherical tilt, hence at most \(I/4\) by PAIR1. This alone gives \(\Delta\le\beta^2\) by integrating the mixed derivative along the two straight chords. A sharper diameter follows as in the Astra lane. Put \(F(v)=\log Z(|v|)\) and \(\phi(s)=\log Z(\sqrt s)\). F is convex as a log moment generating function. The function phi is increasing, concave, and zero at zero, by the decreasing quotient \(A(r)/r\). Write the four field vectors in a crossed comparison as \(m\pm(a+c)\) and \(m\pm(a-c)\), where \(a=\beta(x-x')/2\), \(c=\beta(z-z')/2\) and m is the common midpoint. Convexity gives the lower bound \(2F(m)\) on either symmetric sum. Concavity of phi gives
\[
 F(m+a+c)+F(m-a-c)
 \le 2\phi(|m|^2+|a+c|^2)
 \le 2F(m)+2F(a+c).
\]
The last inequality follows from subadditivity of a nonnegative concave increasing function zero at zero. Since \(|a+c|\le2\beta\), exchanging the endpoints of z bounds the opposite crossed sign too. Thus \(\Delta\le2\log Z(2\beta)\).

For \(\beta\le12/5\), the positive series \(Z(2\beta)=\sum_{j\ge0}(\beta^2)^j/[j!(j+1)!]\) is bounded by the series at \(29/5\) in place of \(\beta^2\). Its first five terms are bounded above by 1, 2.9, 2.81, 1.36, and .40. Each later ratio is at most 1/5, so the tail is below .10. In particular \(Z(2\beta)<9\). Equation (3) now gives the uniform two-transfer contraction
\[
 d_H(T_b T_c w,T_b T_c v)\le\frac45 d_H(w,v)                        \tag{4}
\]
for all onsite fields b,c. Every other transfer is nonexpansive. Discard any prefix preceding the last \(2m\) transferred spins, and use the constant incoming message in its place. The resulting outgoing message differs in distance d_H by at most
\[
                             2\beta(4/5)^m .                       \tag{5}
\]
The onsite fields in that suffix are the actual ones. A finite chain shorter than the suffix is used directly, with its free or pinned terminal start.

## 3. Uniform replacement of a very large field

Let the current incoming message have log oscillation at most \(2\beta\). For field \(b=M n\), \(M>0\) and unit n, let \(\nu\) be the law proportional to \(e^{M n\cdot y}w(y)d\sigma(y)\) at this transfer. For \(0<\delta\le1\), compare the outside of the chordal delta-cap at n to the inner delta/2-cap. Their dot products with n satisfy \(n\cdot y\le1-\delta^2/2\) and \(n\cdot y\ge1-\delta^2/8\), respectively. Let \(C(r)>0\) be Haar measure of the chordal radius-r cap. Then
\[
 \nu\{|y-n|>\delta\}\le
          p:=\frac{e^{2\beta}}{C(\delta/2)}e^{-3M\delta^2/8}.        \tag{6}
\]
For p<1 the next outgoing message, up to scale, divided by the pinned message \(w_{\rm pin}(x)=e^{\beta x\cdot n}\) is \(E_\nu e^{\beta x\cdot(y-n)}\). This lies between \((1-p)e^{-\beta\delta}\) and \(e^{\beta\delta}+p e^{2\beta}\). Hence
\[
 d_H(T_b w,w_{\rm pin})
 \le 2\beta\delta+\log(1+p e^{2\beta})-\log(1-p).                    \tag{7}
\]
Choose delta small and M large to make this uniformly small. Subsequent transfers cannot enlarge the error. In a suffix containing a field larger than M take the one closest to the output and replace its outgoing message by the pinned message, discarding preceding inputs. All remaining fields are then bounded by M.

The same cap argument treats a very large field at an endpoint of an integrated adjacent pair. Conditional on the opposite spin x, its row on y is obtained by tilting \(\nu\) by \(e^{\beta x\cdot y}\). Every such row dominates a common probability law, namely \(\nu\) restricted to the delta-cap and normalized, times
\[
          \alpha=\frac{(1-p)e^{-\beta\delta}}
                            {e^{\beta\delta}+p e^{2\beta}}>0 .      \tag{8}
\]
The normalized likelihood ratio on the cap is bounded below by \(e^{-\beta\delta}\) divided by the denominator, and the cap has \(\nu\)-mass at least \(1-p\). A mixture flag of probability alpha, independent of x under any prior, selects the common part. For centered f(x), conditional prediction from y and the flag has variance at most \((1-\alpha)E f(x)^2\), because the common part contributes zero and Jensen bounds the other conditional prediction using the same prior of x. Forgetting the flag cannot increase predicted variance. Squared maximal correlation is at most \(1-\alpha\) for any prior on the opposite spin, and the corresponding odds at most \((1-\alpha)/\alpha\), arbitrarily small uniformly as M increases by choosing delta small first. The other endpoint's field and incoming message may be arbitrary.

## 4. Exact reduction to two atoms on each boundary of a fixed suffix

For the adjacent edge after integrating two disjoint chain components, the unnormalized law is
\[
 p_{\sigma,\tau}(x,y)=e^{b\cdot x+d\cdot y+\beta x\cdot y}
       \left[\int K_L(x,u)\sigma(du)\right]
       \left[\int K_R(y,v)\tau(dv)\right].                          \tag{9}
\]
Here \(K_L,K_R\) are fixed positive continuous kernels from incoming boundary spins through the respective finite suffixes, retaining actual onsite fields. The fields b,d belong to the two edge endpoints. This factorization uses the lack of another path joining the two components. At fixed left sigma, varying right tau over probabilities gives the convex hull of the normalized laws from \(\tau=\delta_v\), since actual mixture weights are proportional to the positive partition function \(C_\sigma(v)\) times \(\tau(dv)\), and every mixture is attained by division by that partition function and renormalization. Also \(X\mid Y\) is common to these components. The two-exterior interval criterion of GLUE6v §2 therefore gives the exact supremum of actual edge odds over tau by restricting tau to at most two atoms.

For completeness, given f(X), write \(m_v,a_v,r_v\) for the mean and variance of its predictor and its mean residual variance under each component. The odds for mixture alpha are the supremum of \((E_\alpha a_v+\operatorname{Var}_\alpha m_v)/E_\alpha r_v\) over tests. An upper bound t for all two-component mixtures requires \(J_v=t r_v-a_v\ge0\) and \(|m_v-m_{v'}|\le\sqrt{J_v}+\sqrt{J_{v'}}\) by minimizing over binary weights. The intervals centered at \(m_v\) with radius \(\sqrt{J_v}\) meet pairwise. Their common point bounds the variance of \(m_v\) under any mixture by \(E_\alpha J_v\).

Exchange the order of the double supremum and, for each fixed binary right tau, apply the argument in reverse using the common conditional \(Y\mid X\). The exact supremum over arbitrary input probabilities to these fixed suffix kernels equals the supremum with at most two atoms on each boundary. Uniform positive continuous densities on compact spheres give a uniformly positive denominator on Haar-mean-zero unit tests, so the supremum over the compact binary parameters is attained. All arbitrary incoming probabilities may form a larger class than that attainable from earlier onsite fields. A failure in that enlarged class need not occur in actual chains.

## 5. A finite parameter reduction and actual-odds error budget

Fix beta and desired error \(\eta>0\). Choose a positive integer m so that (5) for each message is at most \(\eta/8\), for example \(m\ge\log(16\beta/\eta)/\log(5/4)\). For arbitrary unbounded onsite fields choose delta and a bound B so that (7) for larger fields is at most \(\eta/8\). For each incoming message, either its suffix fields are all bounded by B and (5) permits truncation, or a large field permits a pinned replacement by (7). The retained list has length at most 2m and fields in the compact four-dimensional ball of radius B. The two edge endpoint fields can also be bounded once a desired odds cutoff is fixed, by (8). For ordinary fixed spatial-color Wilson columns with temporal interactions and fixed outside spatial links, the onsite field norm is already at most \(6\beta\), including boundary temporal staples. In that setting take B=6 beta and omit the large-field resets.

The distance between two onsite factors with fields b,b' is at most \(2|b-b'|\). A perturbation in a suffix field followed by j subsequent transfers costs at most \(2|b-b'|(4/5)^{\lfloor j/2\rfloor}\) after (4). Telescoping all field approximations of Euclidean size at most zeta costs at most \(20\zeta\) per incoming message, with another \(4\zeta\) in total for the two edge fields. Choose \(\zeta=\eta/176\) so that the combined field-net error on both sides and the edge is at most \(\eta/4\). A Cartesian grid of maximum spacing zeta in the cube [-B,B]^4 has at most \(N_B=(\lceil 2B/\zeta\rceil+1)^4\) points and covers the field ball with Euclidean mesh zeta. There are at most \((2m+1)^2 N_B^{4m+2}\) choices of bounded suffix field lists and endpoint fields.

Approximation of a boundary pin n by a chordal mesh xi costs at most \(2\beta\xi\). If using the binary-input enlargement of §4, each boundary has two atom directions and a mixing weight. The normalized incoming boundary message \(\int e^{\beta x\cdot u}\lambda(du)\) changes by log distance at most \(2\beta\xi\) on moving both atom directions by chord at most xi. An absolute binary mixing-weight error h costs at most \(\log[(1+2e^{2\beta}h)/(1-2e^{2\beta}h)]\) if \(2e^{2\beta}h<1\), by the pointwise relative weight error. A maximal xi-separated set on the unit sphere gives a chordal net with at most \((1+2/\xi)^4\) members by Euclidean ball packing in four dimensions. Multiply the field-list count by at most \(((1+2/\xi)^8(\lceil 1/h\rceil+1))^2\) for the two binary boundaries. A constant start is accounted for separately. Choose xi,h so that the total boundary error on both sides is at most \(\eta/4\). In the ordinary free/pinned chain construction the boundary beyond a truncated suffix is replaced by the constant with the error (5). The binary enlargement is an exact supremum reduction if one instead retains arbitrary boundary probabilities to that suffix. For that use, absorb the first boundary bond into the incoming boundary message before applying the boundary-net distortion estimate, leaving the remaining fixed onsite fields in the suffix transfers.

Let \(\mu_0\) be the approximating law of an integrated open-chain edge and \(\mu\) its true law. The incoming messages on both sides and the two endpoint field errors contribute to the log oscillation of the unnormalized joint density ratio, bounded by eta under the above allocations. Rescale that ratio to lie between 1 and \(e^\eta\), with common normalizer Z. For any real f(y), use the infimum over constant centers in its variance and over all measurable g(x) in its prediction residual:
\[
 \begin{split}
  \operatorname{Var}_\mu f &\le e^\eta Z^{-1}\operatorname{Var}_{\mu_0} f,\\
  E_\mu[\operatorname{Var}_\mu(f\mid x)]
     &=\inf_g E_\mu[(f-g(x))^2]\\
     &\ge Z^{-1}E_{\mu_0}[\operatorname{Var}_{\mu_0}(f\mid x)] .
 \end{split}
\]
With actual joint odds \(q=\rho^2/(1-\rho^2)\), total variance gives \(1+q=\sup_f\operatorname{Var} f/E\operatorname{Var}(f\mid x)\) over nonconstant square-integrable f. Taking the supremum and reversing the argument proves the two-sided stability
\[
                 |\log(1+q_\mu)-\log(1+q_{\mu_0})|\le\eta.          \tag{10}
\]
Thus if the finite tests give \(\max q_{\mu_0}\le Q_0\) with \(e^\eta(1+Q_0)<2\), the strict odds bound transfers to the approximated actual pairs. Both measures are equivalent with bounded density ratios, preserving the test space and optimizing over the true prediction in each law.

For example eta=.01 permits m=40 at beta at most 2.4, since \((4/5)^{10}<.11\), and the field mesh specified above is .01/176. Even for the physical onsite bound \(B=6\beta\), the elementary rectangular net is astronomically large. No completed or computationally efficient finite cover is claimed. The bounds identify a finite parameter domain and approximation budget. The obstruction (2) shows why the PAIR1 linear-tilt covariance proof alone cannot be iterated unchanged. Sharper message control, a uniform finite-family odds certificate, overlapping-rectangle geometry and continuum passage are separate open estimates. The stronger actual two-spin bound already in R133/R136 (d7ffb3e7) and its provenance documented in PAIR1 (post-freeze addendum 6b14e8c93) do not imply unchanged covariance for integrated one-spin messages.
