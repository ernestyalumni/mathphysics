# YM-R435. Registered exact GPU control on a noncollapsed \(2^3\) gauge slice

## Task and scope

Compute absolute \(\mathbb Z_2\) transfer trace and local projector insertion data on the noncollapsed periodic \(2\times2\times2\) spatial slice. Use exact modular XOR convolutions on the desktop and laptop GPUs and an independently authored integer CPU reduction. This extends the geometry of R413 and the thermal insertion control of R432. It is a finite-group calibration of the input quantities in R434. No continuum estimate is the target.

## Geometry and normalization

Use vertex-major positive links with bit axes \(x,y,z\), including distinct positive bonds that join the same pair of vertices at length two. A plaquette in the \(ab\) plane at \(v\) has the XOR mask of \((v,a),(v\oplus2^a,b),(v\oplus2^b,a),(v,b)\). There are exactly 24 links and 24 indexed spatial plaquettes. The physical character basis is the space of even-degree masks of dimension \(17\), with three center bits from the coordinate seams. Plaquette boundaries span the 14-dimensional neutral subspace. Enumerate an independently constructed basis of that subspace, and use a fundamental length-two winding loop along each axis at fixed transverse coordinates to represent the eight cosets. Changing the neutral coordinate basis must preserve all scalar records.

Use negative plaquette weight \(1/2\) in space and \(1/3\) in time, with unit positive weights. Normalize away the one-link electric constant. For a mask \(x\) in a fixed charge sector and a neutral mask \(u\), define integers
\[
 d_x=2^{24-|x|},\qquad
 m_u=[u]\prod_P(3+X_{\partial P})
\]
in the group algebra of the neutral masks. Thus \(M_{xy}=m_{x\oplus y}\) is the integer-scaled spatial multiplication and \(D=\operatorname{diag}(d_x)\) the integer-scaled electric convolution. The symmetric scaled transfer is \(A=D^{1/2}M D^{1/2}\), and the normalized physical transfer is \(A/2^{72}\). The square root is symbolic when needed. Its norm after normalization is at most one, since both electric and spatial factors are contractions. For the spatially free control replace the entire integer \(M\) by \(4^{24}I\). Include the collapsed \((1,1,2)\) control of R432 using the same indexed geometry and scale \(2^{3E}\) for \(E\) spatial links.

Fix \(w\) as the \(xy\) plaquette boundary at the all-zero vertex in the noncollapsed geometry. In the collapsed geometry use the \(xz\) face at that vertex to ensure a nonzero boundary. \(P_0\) keeps masks which are zero on all links of \(\partial P\). \(W\) shifts the electric mask by \(w\), the multiplication by the corresponding local plaquette. \(P_+=(I+W)/2\) is a physical projection and commutes with center flux. For \(V=P_+P_0\), \(V^*V=P_0/2\) because the shift changes every selected link. In particular \(P_0\) and \(P_+\) are not commuting projections.

## Stage I, required

For \(p=1,2\) compare the full sector traces. Also compute the period-two repeated compression \(\operatorname{Tr}[(P_0 A P_0)^2]\), the original-state rejected numerator \(\operatorname{Tr}[(I-P_0)A^2]\), and the marked plaquette trace \(\operatorname{Tr}(W A^2)\). These are raw integers in the common scale. The cutoff trace, rejected numerator, and marked plaquette are separate records.

Let \(N_s=2^{14}\) for a noncollapsed sector. Form \(m^2=(m_u^2)_u\) pointwise, and denote XOR convolution by \(*\). The required diagonal data are
\[
 \begin{split}
 Z_1&=m_0\sum_x d_x,\qquad Z_2=\langle d,m^2*d\rangle,\\
 \widehat Z_2&=\langle d^0,m^2*d^0\rangle,\quad d_x^0=\mathbf1_{P_0}(x)d_x,\\
 T_{\rm reject,0}&=\langle d-d^0,m^2*d\rangle .
 \end{split}
\]
For the marked trace use
\[
 \operatorname{Tr}(W A^2)
 =\sum_x \sqrt{d_xd_{x\oplus w}}\,
       \big[h_w*d\big](x),\qquad h_w(u)=m_um_{u\oplus w}.
\]
The square-root coefficient is an exact power of two since \(w\) has an even number of links. A Walsh–Hadamard transform diagonalizes each XOR convolution. Use GPU modular arithmetic with reproducible reductions and the independent CPU implementation over exact integers for the whole of Stage I.

Use these odd primes in this order:
\(998244353,1004535809,469762049,167772161,754974721,1224736769,2013265921,1811939329,2113929217,1000000007,1000000009\).
Verify primality and distinctness in the reducer, and verify that the modulus product exceeds \(2^{305}\). This exceeds the full trace bound \(2^{17}2^{72p}\) at every \(p\le4\). The signed marked trace has absolute value at most this same bound by \(\|W\|=1\). In the present magnetic convolution every coefficient and every term of the marked formula is nonnegative, so reconstruct its representative in the nonnegative range.

### Frozen decisions

- Every center sector has dimension 16,384 in the noncollapsed fixture and dimension four in the collapsed fixture. Summing the eight sectors must reproduce the full scalar records. The normalized collapsed \(Z_1,Z_2\) reproduce the pinned R432 evidence.
- The spatially free fixture factorizes as the electric histogram and has zero marked trace for every nonzero \(w\). In the interacting fixture the marked trace is strictly positive, all sector traces are strictly positive, and a nontrivial \(P_0\) loss appears in every sector with omitted electric currents. Check coordinate permutations by transforming the patch as well as the flux when comparing patch-dependent records.
- The exact rejected fractions are \(\epsilon_0=T_{\rm reject,0}/Z_2\) and \(\epsilon_+=(1-\operatorname{Tr}(W A^2)/Z_2)/2\). Allow a sector with no retained states in the collapsed control, where the trace-loss inequality is trivial. Check (1) of R434 using \(\widehat Z_2\) and \(\epsilon_0\). Also check the ordered overlapping certificate in R434, with true compressed trace \(\widehat Z_2/4\), original thermal joint rejection \(d_2=1-(1-\epsilon_0)/2\), and the sequential quantum union bound. Compare as exact rational inequalities. Passing these finite identities does not require any requested seed-sized cost.
- All GPU Stage I residues must agree with the independently authored CPU integers modulo every prime, byte for byte after canonical reduction. Reject an omitted periodic plaquette, omitted sector, and perturbed residue. No tolerance or subset skipping is allowed. Seal independently authored code and expected decisions before any computation.

## Stage II, separately gated fourth-power pilot

Use only the first prime and a fixed difference sample \(v\in\{0,w,w\oplus w'\}\) on the noncollapsed slice, with \(w'\) the translated \(xy\) plaquette at the adjacent \(z\)-coordinate. Independently compute the same contributions by direct finite convolution. The identity for the full exact power is
\[
 \operatorname{Tr}A^4=\sum_{v,x}d_xd_{x\oplus v}
       \big[(m_um_{u\oplus v})*d\big](x)^2 .
\]
Use rows for both the uncompressed and \(P_0\)-compressed case. Record throughput and memory after the sample. If a single-prime full-spectrum extrapolation for both cases on one GPU is at most eight minutes and less than 768 MiB device allocation, run the full difference sum at that prime, with independent full computation or report it as an unverified timing pilot. Otherwise stop this stage with the arithmetic sample and resource bound. Expanding the full fourth-period residue computation to eleven primes requires its own claim and an independently frozen full reader. No pure arithmetic pilot is a fourth-period seed value.

## Resources and outputs

The design board allocates no hardware until both readers and the output schema are frozen. Then sample the machines and claim at most short, prioritized desktop and laptop GPU slices in the shared coordination record. The desktop CPU or Mac mini may run the independent reader if available. Release each resource immediately after its stage. Evidence should distinguish exact Stage I integers, Stage II matching sample residues, and a full independent fourth-period trace if obtained. Summarize wall times and the registered controls without publishing machine addresses or private paths.

## Boundaries

This experiment removes two collapsed dimensions in the finite-group instrumentation. It still uses \(\mathbb Z_2\), a small finite volume, and a special commuting electric patch and one noncommuting control. It resolves neither an SU(2) spatial contraction nor the weak-coupling continuum regime.
