# YM-R201r | Review of tilted spectra, residual curvature and the spatial separator

## Result

Three readings support the ordered comparison of weighted sphere eigenvalues, the residual curvature estimate \(173t^2/8\), and the resulting conditional finite-width test for the four-dimensional periodic \(SU(2)\) law. The separator is for the **spatial** fields on the two end slices. The estimate \(K_m<1/20\) at \(0<t\le7/20\), even \(m\ge96\), uses YM-R198 with every prefix in the indicated class. It is a fixed-coupling conclusion. A later theorem with a separate minimum width keeps that requirement.

## Labels

**conjectured**. Paper review. Imports include YM-R190 Sections 3–5, the integrated weighted Bochner estimate of YM-R192, and the information bound of YM-R198. YM-R211 records the earlier first-gap result and matching. YM-R212 separately checks selected algebraic inequalities. This review does not attribute the full analysis to that finite algebra check.

## Evidence

### 1. Operators at the poles

The spherical cap cutoff has energy \(O(\delta)\) on smooth bounded tests in dimension three. The radial form after the unitary change of weight therefore uses the closure of compactly supported coefficients, including at angular degree zero. The two half-interval Hardy estimates control the inverse-square term. For \(a=\ell+1\ge1\), \(q=\sin^a\theta\,e^{cr\cos\theta}\), \(w=q'/q\), the graph norm of \(Q=\partial_\theta-w\) is equivalent to \(H^1_0\) after adding the norm of the function. In the adjoint domain the product \(qz\) has zero endpoint limits since its derivative \(-qh\) is integrable and a nonzero limit forces a nonintegrable square. The rescaled integral bound for \(z/\theta\) has \(L^2\) factor \(\int_0^1 u^{a-1/2}du\). The reflected calculation at the other end gives \(wz\in L^2\), \(z'\in L^2\), zero traces, and exactly \(H^1_0\) also for \(Q^*\). This rules out a spurious state from a different endpoint condition.

Expansion gives coefficients \(a(a-1)\), \(a(a+1)\) and linear cosine terms \(-(2a+1)cr\), \(-(2a-1)cr\) in the two products. Only \(Q\) has a kernel. Removal of its single zero mode permits the comparison \(j\mapsto j-1\) in the next angular sector. For nonzero tilt and \(c<1/2\) the remainder is positive on the unit sphere of each fixed finite-dimensional eigenspace sum, with strictly positive minimum. The initial radial sector with \(c=1/2\) passes to the next sector with \(b=1/2\), so every nonconstant label gains strictly. Summing \(2\ell+1\) over \(\ell\le n\) gives \((n+1)^2\). The revised proof counts all labels at or below any given Haar value to justify strictness after sorting. The ground-state comparison for \(b=3/2\) uses \(5/4\) in front of \(\csc^2\theta\) and \(7/64\) in front of \(r^2\sin^2\theta\). Their two geometric means give \(\sqrt{35}\,r/8\). The resulting first-gap bound alone gives no logarithmic Sobolev inequality.

### 2. Full quadratic form and the conditional derivative

For a residual coordinate, a second derivative of the logarithm of a tilt integral is \(-\gamma c\) plus a nonnegative variance. The minus one quarter of this Hessian in the correction keeps the sign of \(c\). The square of the sum of six gradients costs six times the sum of squares. Hence \(l_i=c_i/4+z_i^2/96\) is admissible at \(t^2\le4/27\). The coefficient \(\gamma\ge0\) must remain outside the entire route expression until the upper bracket is nonnegative. The residual velocities can vanish in any subset of coordinates, including every prefix used later.

With \(a_0=11/12\) the weighted Cauchy denominator stays positive even at \(r=6\). The two square completions cost \(4/(9b_0)+z_i^2/(36\delta)\). In YM-R201 (9) the denominator \(156-26c+c^2\) is positive, and the last polynomial after multiplication is \(84-58c+(31+c)c^2/3\). For \(0\le c\le6\), \(58^2-4\cdot84\cdot31/3<0\), and negative \(c\ge-4\) also gives strict positivity. Each \(P_i\le3E_i\), so the final upper bracket in (8) is nonnegative before using \(t^2/4\). Summing gives \((108-4\cdot43/8)/4=173/8\). Also \(24/173<4/27\).

In a unit free residual direction the variance of the conditional log derivative is at most \(108t^2/4\). Conditional variance of the test costs \(1/3\) times its conditional gradient energy by the sphere result. Thus the covariance contribution to the derivative of the conditional mean is bounded by \(3t\) times the square root of the conditional energy in the selected variables. Adding the direct derivative and squaring yields the coefficient \(1+9t^2\), verifying (10). The supplementary entropy comparison uses the conditional logarithmic Sobolev estimate from YM-R192 with the joint pointwise improvement in YM-R201. Opus asked whether gradient commutation was required. The exponential moment in YM-R190 Section 5 follows directly from the conditional logarithmic Sobolev inequality applied to \(e^{zh/2}\), with bounded \(|dh|\). It requires no gradient commutation estimate. The variance proof does not use this entropy descent.

### 3. Separation, constants and obstruction

All selected spatial links at zero have their six route arguments in the list. The spatial routes use other residual links at zero. The two temporal routes use residual crossings and the two adjacent parallel translates. Conditional independence of the selected links therefore gives the Markov separation after revealing the list. This answers the scope objection in the Opus reading. Including crossing links in the endpoint could leave undisclosed selected temporal variables. In the stated application the endpoints are exactly the spatial slices of YM-R198. Each spatial time parity has \(3V/4\) selected spatial links and \(V/4\) selected temporal links based at that time. The list thus has \(9V/4+3V/2+3V/2=21V/4\) links and radius one.

At \(t=7/20\) one finds \(3-173t^2/8=1123/3200\) and \(C=1/3+6728/1123<19/3\). The moment and hyperbolic cosine estimates give \(H_t<5\), \(\kappa>53/100\), so \(10N(H_t-1)\le1680m^3\). At 96 it suffices that \(e^{24.38}>20\cdot1680\cdot96^3\), which follows from \(e^3>20\) and \(e^{0.38}>1.38\). The logarithmic derivative thereafter is \(3/m-53/200<0\). This checks the width and the strict target with the imported bound.

Finally the central signs give opposite faces in each transverse pair, hence zero staple sums. On the indicated tangent subspace the rows have 18 entries of modulus one and each column occurs six times. The price is at least \((18-6/4)t^2/4\) in some direction. This obstructs the strict pointwise criterion at \(t^2\ge8/11\). Neither sharpness of \(173/8\) nor failure of an integrated entropy estimate follows.

### 4. Reading record

SHA-256 identifiers below refer to the submitted mathematical text and the full replies. The revised endpoint wording, sorting proof, range inclusion and source attributions address the review issues.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R201 | Grok 4.7 | 52d73da7f9a49ba732daf7819f23e1ec04e8970aaedceec7834802eeefab0b9b | e9b09d73b421cf443a6cae4c8b417168f9e703206483b9ef9cc39b4893c3446e |
| R201 | Kimi K3.1 Pro | 52d73da7f9a49ba732daf7819f23e1ec04e8970aaedceec7834802eeefab0b9b | e4a066bc8feaf494c00bb09c2d0e101c7ad226336f6aeade93e9967c00f52b4c |
| R201 | Opus 5.5 | 52d73da7f9a49ba732daf7819f23e1ec04e8970aaedceec7834802eeefab0b9b | 5c64ab303bd96d93bb7c116148bacd82af86f6af5712989cf34f113e5ea9c813 |

## Not done / not checked

GAP: the running-coupling problem is open. The paper arguments do not bound the probability-weighted effect of the bad configurations or establish uniform entropy control at large \(t\). No physical seed or mass gap is obtained.

## Resume here

Use the all-tilt one-spin variance and covariance bounds separately when integrating conditional distributions. A nonperturbative estimate needs a way to retain favorable large tilts without imposing them at every configuration.
