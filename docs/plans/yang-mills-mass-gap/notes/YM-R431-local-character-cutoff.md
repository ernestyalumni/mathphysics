# YM-R431. Character-cutoff error for local Wilson correlation readings

## Result

There is a support-sensitive bound on the absolute error of inserting the same bounded word in the original periodic SU(2) Wilson network and in a finite rational character approximation. Away from the word support, four conditionally independent boundary links give four factors of character suppression. In the bound, only faces touching the word support need fewer factors. On each fixed physical torus, logarithmic twice-spin cutoff and logarithmic coefficient bit precision suffice to make the regulator error vanish if the bare coupling grows at most logarithmically and the word height grows at most polynomially. This supplies error bars for the regulator stage of a local tensor calculation.

## Labels

**Conjectured** under the program's review convention. This note gives a paper proof, including the needed positivity and four-link conditioning. There is no new measurement.

## Evidence

### 1. Positive interpolation and the deleted face

Use a rectangular periodic four-dimensional lattice with all axes of length at least three and all positive links distinct. Use probability Haar throughout, and let \(N\) be the total number of faces. Set \(d_i=i+1\), with \(i\) the twice-spin, and write the normalized Wilson face weight
\[
 f(U)=e^{\beta\operatorname{ReTr}(U)/2}/c(\beta)
     =\sum_{i\ge0} d_i a_i(\beta)\chi_i(U),\qquad
 a_i(\beta)=I_{i+1}(\beta)/I_1(\beta),\qquad
 c(\beta)=\int e^{\beta\operatorname{ReTr}(U)/2}\,dU .
\]
At \(\beta=0\), \(a_0=c=1\), and \(a_i=0\) for \(i>0\). The eigenvalues \(a_i\) are the normalized convolution eigenvalues from the Haar character integral in YM-R131. The positive Bessel series implies absolute uniform convergence. Choose rational retained coefficients \(0\le \tilde a_i\le a_i\) with \(\tilde a_0=1\), \(\tilde a_i=0\) above \(K\), and retained errors at most \(1/Q\). Define
\[
 \begin{split}
 F&=\sum_i d_i\tilde a_i\chi_i,\qquad f_z=(1-z)f+zF,\quad 0\le z\le1,\\
 A&=\sum_{i>K}d_i^2 a_i,\qquad R=Q^{-1}\sum_{1\le i\le K}d_i^2,\qquad
 \eta=e^\beta c(\beta)(A+R).
 \end{split}
 \tag{1}
\]
Use the assumption \(\eta<1\). Every \(f_z\) is strictly positive by \(|F/f-1|\le\eta\), and has nonnegative Fourier coefficients because it is their convex interpolation.

For a face \(P\) define
\[
 N_i(P,z)=\int d_i\chi_i(U_P)\prod_{P'\ne P} f_z(U_{P'})\,dU .
\]
Choosing either axis of \(P\) as time, this is \(\operatorname{Tr}(B_iT^{p-1})\) on the gauge-invariant slice for time period \(p\). As in the transfer construction of YM-R129, \(T=hDh\) with \(h\) the square root of the slice weight and \(D\) the product of temporal convolutions. Integrating time links inserts the projection onto spatial-gauge invariants. The convolution at the one marked link in \(B_i\) is the orthogonal projector onto spin \(i/2\), with kernel \(d_i\chi_i\), and the other factors and gauge projection are unchanged. Both operators are positive on the physical slice. Positive sandwiching gives \(N_i(P,z)\ge0\). Trace class follows from \(\sum_i d_i^2 a_i<\infty\) and bounded slice multiplication. The coefficient at \(i=0\) is fixed at one, so the ordinary unmarked partition function obeys
\[
 Z(z)\ge N_0(P,z)>0 .
 \tag{2}
\]
The measure defining \(N_0\) has a positive density and no marked-face factor. Equation (2) uses the full trace over gauge-invariant states.

### 2. Conditional boundary integrals

Let \(W\) be a bounded complex function supported on a set of links \(S\). Denote by \(N_i^W(P,z)\) the same integrals with \(W\) inserted. Put \(m_P=4-|\partial P\cap S|\). For sides at least three, no other plaquette contains two boundary links of \(P\). Adjacent links determine the same unit square by their directions and shared vertex. Opposite parallel links could belong to a second such square only if the transverse coordinate wraps after two lattice steps. In the deleted-face measure, the \(m_P\) unobserved boundary links are therefore independent given the other links. The conditioning holds \(W\) fixed. Each selected link appears once in each of five remaining face factors.

With the original Wilson factors the conditional law on each selected link is a quaternion tilt of radius at most \(5\beta\). The five half-traces appearing in the conditional weight are linear in that unit quaternion, each with a coefficient of Euclidean norm one. A unitary matrix in representation \(i\) under a radius-\(b\) tilt has expectation of operator norm \(a_i(b)\). The tilt in a general direction is a left or right translate of the central tilt, and unitarity handles inverse links. The ratios \(I_{j+1}(b)/I_j(b)\) lie in \([0,1]\) and increase in \(b\): tilt the first-coordinate law on the sphere of dimension \(2j+1\), whose logarithmic normalization derivative is the ratio and second derivative is its variance. Multiplication of these ratios gives \(a_i(b)\le a_{K+1}(5\beta)\) when \(b\le5\beta\) and \(i>K\).

Changing the five factors to \(f_z\) reweights the original tilt by a function \(g\) with \((1-\eta)^5\le g\le(1+\eta)^5\). From \(\mathbb E[g\rho_i]=\mathbb E[\rho_i]+\mathbb E[(g-1)\rho_i]\) and \(\|\rho_i\|=1\), a uniform bound for the norm of its normalized average is
\[
 b=\min\left\{1,\frac{a_{K+1}(5\beta)+(1+\eta)^5-1}{(1-\eta)^5}\right\}.
\]
Conditionally integrate the selected representation matrices in their order inside the trace of \(U_P\). Unitarity bounds the fixed matrices in that trace. Thus
\[
 |N_i^W(P,z)|\le \|W\|_\infty\,N_0(P,z)\,d_i^2
       \begin{cases}b^{m_P},&i>K,\\1,&i\le K.\end{cases}
 \tag{3}
\]
Use \(b^0=1\). This takes the absolute value after the conditional character average. Taking it before that average would lose the factors \(b\).

### 3. Absolute error in normalized readings

Put \(\tau_m=A b^m+R\). Differentiating the product integral for \(\mathbb E_z W\) marks one face at a time. The absolute derivative of its numerator, divided by \(Z(z)\), costs at most \(\|W\|_\infty\tau_{m_P}\) per face by (2)–(3) and the nonnegative coefficient differences \(a_i-\tilde a_i\). The denominator term costs at most \(\|W\|_\infty\tau_4\) per face by the same calculation with no word. The derivative of the normalized reading therefore has a bound uniform in \(z\). Integration gives
\[
 \left|\mathbb E_F W-\mathbb E_f W\right|
 \le \|W\|_\infty
 \left[2N\tau_4+
     \sum_{P:\,\partial P\cap S\ne\varnothing}(\tau_{m_P}-\tau_4)\right].
 \tag{4}
\]
The same bound holds with \(\inf_{c\in\mathbb C}\|W-c\|_\infty\) by subtracting a constant. There are at most \(\min(N,6|S|)\) faces in the correction. A uniform estimate for all bounded observables is \(N(\tau_0+\tau_4)\|W\|_\infty\); the smaller \(\tau_{m_P}\) term tracks the actual support. The face signs of a numerator with \(W\) need not agree.

As hand checks, a constant insertion has zero error after subtracting the constant. At \(K=0\), \(\beta=0\), the law is already Haar and (1) gives zero error. If the support is a single link, exactly six plaquette faces have one of the four integrations unavailable. Equation (4) requires at most \(6A(b^3-b^4)\) above the unmarked-budget term. There is no extra charge for faces merely near that link.

For fixed paired correlators in the local stencil of YM-R91 or YM-R105, (4) applies to the actual bounded lattice function at each reading and the same function in the finite network. Multiply the corresponding errors by the absolute stencil coefficients and sum. A finite collection of polarized readings can be enclosed entrywise and assembled as an operator-norm error. The transfer normalization, the raw periodic stencil, and the eventual continuum matching are separate. The result changes the face regulator only. Any rounding of \(W\) and every contraction error require their own bounds.

### 4. Fixed physical period and cutoff growth

Measure \(a\) in a fixed length unit, put \(l=\log(1/a)\), and fix the physical sidelengths of the torus. Suppose \(\beta(a)\le B l\) with \(B>0\), so \(N=O(a^{-4})\). Let \(\|W_a\|_\infty=O(a^{-r})\), with \(r\ge0\). For positive \(\beta\), comparison term by term in the Bessel series gives
\[
 a_i(\beta)=\frac{I_{i+1}(\beta)}{I_1(\beta)}
          \le \frac{(\beta/2)^i}{(i+1)!}
          \le\left(\frac{e\beta}{2i}\right)^i,\qquad i\ge1.
\]
Use \(K=\lceil k l\rceil\), \(k>eB/2\), and a rounding grid with \(Q\ge a^{-D}\). Define \(\nu=k\log(2k/(eB))>0\). For \(i>K\) each coefficient is at most \((eB/(2k))^i\), hence \(A=O(l^2a^\nu)\) after summing the geometric tail weighted by \((i+1)^2\). Also \(R=O(l^3 a^D)\), and \(\eta\le e^{2\beta}(A+R)\). In particular these choices give (4) with error \(o(1)\) whenever
\[
                 \min(\nu,D)>\max(2B,4+r).
 \tag{5}
\]
This uses only \(b\le1\). It improves the sufficient exponent from the direct pointwise product bound, which would pay \(2B\) in addition to the volume and observable-height exponents. The positive Taylor construction in YM-R22 already has logarithmic degree for the partition comparison. The change here is the support-sensitive error for normalized insertions and the direct spin restriction.

A support-sensitive choice is also possible. If \(k>5eB/2\), let \(\nu_5=k\log(2k/(5eB))\) and \(\sigma=\min(\nu_5,\nu-2B,D-2B)>0\). Then \(b=O(l^3a^\sigma)\) by (1) and the one-link estimate. If \(|S|=O(a^{-u})\), use \(u_*=\min(u,4)\). The bound in (4) tends to zero if \(D>4+r\), \(\nu+4\sigma>4+r\), and \(\nu>u_*+r\). Indeed the three costs are \(2NR\), \(2NAb^4\), and at most \(\min(N,6|S|)A\), before multiplication by the word height. These are sufficient conditions, with no optimality claim.

The retained dimension of a single electric link before gauge projection is \((K+1)(K+2)(2K+3)/6=O(l^3)\). This also bounds the dimension for one face character expansion crossing its own link slot. A spatial network cut can intersect a growing number of slots and is not bounded in rank by this single-slot estimate. Coefficients can be represented using \(O(l)\) bits by choosing a dyadic \(Q\) within a constant factor of \(a^{-D}\). To find the rational lower approximation one can bound each coefficient to width at most half the target spacing, then round the lower endpoint down on the finer half-spacing grid, avoiding an exact floor decision at a grid boundary.

## Not done / not checked

GAP: No tensor contraction error for these three- or four-time Wilson readings has been enclosed on the isotropic returning family. The growth assumptions in (5) have to be verified for the actual tuning and the actual renormalized word. This argument takes \(a\to0\) at fixed physical periods first. Passing to the outer returned volume and establishing a uniform sign or spectral statement remain separate.

## Resume here

First review the deletion positivity and the support-dependent quotient derivative. Then register a finite calibration with one bounded plaquette insertion and a distinct two-plaquette polarized entry. Compare exact and approximate expectations using two independent small-volume evaluations. Check the effect of replacing all local factors before assigning larger contractions. Coordinate the interpretation of a finite periodic sign with the three-time and four-time spectral criteria.
