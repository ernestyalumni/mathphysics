# YM-SEED48. A total angular cutoff with one price for the full Wilson prediction

## Result

Project the square root of the true conditional Wilson density on the chords of the middle skin. Normalize separately at **every fixed complement**, including the tree and both ends. If c is the number of chords, a total harmonic degree of
\[
       M=\left\lceil 2\sqrt{12\beta}\,
                  (c\log 3+19\log(1/\delta))\right\rceil
\]
loses at most \(\delta\) in squared amplitude, simultaneously at all those pins. The estimate sums whole tensor subspaces. There is no \(\log c\) in the average degree needed at fixed error.

One correction using the true arm posteriors gives a signed kernel of rank at most
\[
                         2^{c+1}\binom{2M+3c}{3c}
\]
within \(4\delta\) in integrated absolute error of the full endpoint law. Evaluating the original binary prediction on its positive part costs at most \(12\delta\) in absolute error. The bound has no multiplier for the number of endpoint reveals. It is uniform in width and coupling with the displayed cutoff. The retained matrix may still be very large and transmit low angular modes.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED6, SEED44–47b. The PI's review of SEED47b gave the conditional one-face score comparison. Two author-side readers checked the angular and conditional affinity estimates, including the color mixture and tree restriction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED44-reveals SEED45-separator SEED46-heat-tail SEED47-intermediate SEED47b-shared-face
do
    git show cf8ecb209:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The pins and the projected density

Use the original unselected pure SU(2) Wilson field on periodic sides \(4s,8s,8s,8s\), integer \(s\ge8,\ \beta\ge1\). The action per face f is \(\beta(1-\operatorname{ReTr}U_f/2)\). Use probability Haar. Take the SEED44 ends \(X=S_0,Y=S_s\), the links \(Z=S_{\lfloor s/4\rfloor}\) at the intervening boundary anchors, and their respective laws \(\mu,\nu,\pi\). In particular \(X\perp Y\mid Z\). The three skins have disjoint vertex sets. On the connected graph Z choose a spanning tree as in SEED6 §6. Write C for its c cotree links. The complete remaining raw field o includes the Z tree. Let
\[
             \psi_o(q)=\sqrt{dP(C\mid o)/dq},\qquad q\in SU(2)^c .
\]
Each coordinate is a unit three-sphere. Give the space of spherical harmonics of degree n label n (spin \(n/2\)). Let \(\Pi_M\) project in product Haar onto all tensors with sum of labels at most M. Write
\[
 \widehat\psi_o=\Pi_M\psi_o/\|\Pi_M\psi_o\|_2,\qquad
         P^*(do,dq)=P(do)\widehat\psi_o(q)^2\,dq .                 \tag{1}
\]
The constant coefficient is positive. The amplitude can change sign after projection. Its square is the density. The complement and all endpoint marginals, **including the entire joint law of X,Y**, are unchanged. We will only use (1) to predict an end from the separator, never its unchanged two-end marginal as a truncation estimate. We do not assume conditional independence at fixed Z under (1).

### 2. A single unobserved link

When every other link is fixed the amplitude in this link is proportional to \(\exp(\kappa\cos t/2)\), after a rotation, \(0\le\kappa\le6\beta\), where t is geodesic angle from the pole. Each of the six incident faces is linear in its unit quaternion. For squared harmonic mass, interpreted as a probability distribution of the label n of this normalized amplitude, we have for \(k\ge1\) integer
\[
          \Pr(n\ge k)\le
       2\exp\!\left[-\min\{(k+1)^2/(12\beta),\,k+1\}\right].       \tag{2}
\]
Indeed the radial eigenfunctions are \(\sin((n+1)t)/\sin t\), by the spherical radial Laplacian and sine orthogonality in the Haar radial measure. Thus use ordinary Fourier mass of
\(g(t)=\sin t\,\exp(\kappa\cos t/2)\) on the full circle, retaining frequencies of absolute value at least \(k+1\). The two shifts \(t\mapsto t\pm iy\), \(0<y\le1\), and Parseval give a bound
\[
  2 e^{-2(k+1)y+\kappa(\cosh y-1)}
   \left(1+\sinh^2y\,
      \frac{\int e^{\kappa\cos t}\,dt}
           {\int \sin^2t\, e^{\kappa\cos t}\,dt}\right).
\]
Each shift controls one sign of frequency, since g is entire and periodic. The ratio is at most \(\kappa+2\) by integrating the derivative of \(\sin t\cos t\,e^{\kappa\cos t}\). For \(b=\kappa+2\), the logarithm of the parenthesis is at most \(2b\log\cosh y\le b y^2\) by \((1+x)^b\ge1+bx\). Since \(\cosh y-1\le(11/20)y^2\) by its series, the positive exponent is at most \(12\beta y^2\). Choose \(y=\min(1,(k+1)/(12\beta))\). This proves (2) without a power of the coupling in front.

For the single mode of SEED47b, \(l=\lceil4096\sqrt\beta\rceil\), project this one link through degree \(r=\lfloor(l-3)/2\rfloor\). The omitted mass is at most \(2e^{-2048}\) since \(r+2\ge2048\sqrt\beta\). The square of the normalized projection has degrees at most \(2r\), by polynomial multiplication on the sphere. The rotated face cosine \(\cos(l\vartheta)\) has only degrees \(l,l-2\) by the difference of the two radial characters divided by two. Face multiplication and inversion are isometries. The projected expectation vanishes. For unit amplitudes of inner product a, the integrated absolute difference of their squares is at most \(2\sqrt{1-a^2}\) by Cauchy–Schwarz. Thus
\[
    |E[\cos(l\vartheta)\mid\text{all other links}]|
                              \le 2\sqrt2\, e^{-1024}.              \tag{3}
\]
For the centered and scaled \(\phi\) the bound doubles, also given any subreading of the other links. No conditioning here observes the chosen link through heat. This rules out the order-one single cosine in that example.

### 3. Total degree over a whole cut

For each o the probabilities of multi-labels \(\mathbf n\) are the squared norms of the corresponding orthogonal projections of \(\psi_o\). Use the graph on C joining two links that share a plaquette. Each vertex has degree at most 18. Color greedily with 19 colors.

For a color class D, summing all labels outside D gives its **marginal** distribution in this probability space. By Parseval in the remaining coordinates this is a mixture, with the true law of the remaining links at o, of the label laws obtained by first fixing those links. Given them, no plaquette contains two links of D, so the normalized amplitude on D factors into single-link amplitudes. The harmonic labels there are conditionally independent in this mixture. No independence between different colors is required.

Set \(b_0=\sqrt{12\beta}\). For \(x\ge1\), (2) gives \(\Pr(n/b_0>x)\le2e^{-x}\). Hence \(E\exp(n/(2b_0))\le e^{1/2}+2e^{-1/2}<3\). For each color this bounds the exponential moment of the sum at that same exponent by \(3^{|D|}\). Hölder over all colors gives
\[
 E_{\mathbf n}\exp\left(\frac{\sum n_i}{38 b_0}\right)
                      \le3^{c/19}.
\]
Markov's inequality at M in the statement yields for \(0<\delta<1\)
\[
 \|(I-\Pi_M)\psi_o\|_2^2\le\delta,\qquad
       \int |\widehat\psi_o|\,\psi_o\ge
                  \langle\widehat\psi_o,\psi_o\rangle
                                  \ge\sqrt{1-\delta}.              \tag{4}
\]
This holds for every o. In particular any Borel conditioning on the complement preserves the affinity lower bound after averaging over the common conditional law of o.

### 4. Pay the conditional normalizer under the true law

One may use no prefix and the two whole ends, or fix the true SEED44 prefixes H,K and take the two fresh squares W,V. Call the respective outcomes A,B. Let \(T_u\) be product round heat of time \(u\ge0\) from Z, with \(T_0=Z\). Write \(p,p^*\) for the true and projected densities of \(T_u\), \(a,b\) for the true conditional laws of A,B given this reading, and \(a^*,b^*\) for the two analogs under (1). All include the same pins. Write \(\|\cdot\|_1\) for total absolute mass, twice TV on differences of probabilities.

Affinities can only increase when the same reading is made and the other information forgotten, by conditional Cauchy–Schwarz. In particular with \(F_z\) the affinity of \(a_z,a_z^*\),
\[
     1-\delta\le\left(\int\sqrt{p p^*}\,F_z\,dz\right)^2
                    \le\int p F_z^2\,dz .
\]
Here and below z denotes the reading. The kernels may be filled in arbitrarily by probability laws on a zero set of \(p^*\). By the square-root bound used for (3) we obtain
\[
       \int p\|a-a^*\|_1^2\le4\delta,\qquad
       \int p\|b-b^*\|_1^2\le4\delta .                             \tag{5}
\]
This is an estimate under p with both conditionals normalized by their own marginals. It uses no lower bound on \(p^*/p\).

Define a signed comparison by
\[
 \begin{split}
 R_u&=\int p\,a\otimes b,\qquad
 C_u=\int p\,[a\otimes b^*+a^*\otimes b-a^*\otimes b^*],\\
 R_u-C_u&=\int p\,(a-a^*)\otimes(b-b^*),\qquad
                    \boxed{\|R_u-C_u\|_1\le4\delta.}               \tag{6}
 \end{split}
\]
The last step is Cauchy–Schwarz using (5). The two marginals of \(C_u\) are exact. For example the first term uses the true joint law of A and the noisy reading, with B drawn from its projected conditional law. This procedure needs no true joint draw of A and B given a noisy reading. Only at zero time do we use that \(R_0\) itself is the original joint law by Wilson separation. Neither the noisy product mixture nor its signed comparison needs a Markov property under (1).

### 5. Size of the retained space

For every bounded real test f of A, the projected numerator \(p^*(z)a_z^*(f)\) has total chord degree at most \(2M\). Indeed square the projected amplitude and integrate the other fields, holding the tree fixed. The integral has that same degree bound. The heat on the tree commutes with the chord projections and the heat on each chord is diagonal in its label. The same assertions hold for B and for \(p^*\).

The simultaneous site gauges on the middle vertices preserve (1). Under such a gauge change the conditional density transforms by the corresponding left and right rotations in each chord, together with the change of o. Projection commutes with the rotations and the conditional norm does too. The gauge action preserves the full Wilson law and leaves the observed ends fixed. The heat channel is equivariant. Consequently the three numerators, including the denominator \(p^*\), are invariant under those gauges. They are continuous, by the compact positive finite-regulator density and the nonzero projection norm. Fixing the tree to the identity leaves polynomials of total degree at most \(2M\) in c tree-framed chord quaternions. The rotations used to fix a tree use only its own links. This argument does not require that the tree variables were themselves truncated.

The dimension of this polynomial space is bounded by
\[
                       r_M=2^c\binom{2M+3c}{3c}.                   \tag{7}
\]
For each quaternion eliminate the square of the fourth coordinate by its norm equation, then count monomials in the remaining \(3c\) variables. The denominator is nonzero almost everywhere even at time zero. On the tree section it is a nonnegative polynomial of nonzero integral, hence has null zero set by analyticity. Equivalently use iterated trigonometric coordinates and one-variable zero sets. Haar tree fixing preserves the conditional product Haar of the framed chords.

Use the space of these ratios with common denominator \(p^*\) that are in \(L^2(p)\), pulled back to all readings. It contains the constant and every bounded-test predictor \(a^*(f), b^*(g)\), and has dimension at most \(r_M\). The restriction to square-integrable ratios avoids an inverse-density assumption. In (6) first group \(a\otimes b^*\) and then \(a^*\otimes(b-b^*)\). Expanding the starred side of each in a basis of the space gives rank at most \(2r_M\) for the bilinear form on bounded endpoint tests. One can use a basis of the span of bounded predictors themselves. Integrating against each basis function defines signed measures on the ends by the kernels in (6).

### 6. An absolute first-mask test

Take the full ends without prefixes and \(u=0\). Then \(R_0=P_{XY}\). Put \(Q=\mu\otimes\nu,\ r=dP_{XY}/dQ,\ \widetilde r=(dC_0/dQ)_+\). Absolute continuity follows from the finite Haar densities and (6). Since \(r\ge0\),
\(\int |r-\widetilde r|dQ\le4\delta\). Do not renormalize the positive part. For any nonnegative input h define
\[
 {\cal G}(h)=\int \frac{(h(x,y)-h(x,y'))^2}
                          {2(h(x,y)+h(x,y'))}\,
                          d\mu(x)d\nu(y)d\nu(y')
\]
with zero at a zero denominator. Each coordinate slope of the integrand in its two arguments has magnitude at most \(3/2\), by writing it as \((a+b)/2-2ab/(a+b)\) and extending by continuity. Therefore
\[
           \boxed{|G(X;Y)-{\cal G}(\widetilde r)|\le12\delta.}      \tag{8}
\]
The rank statement concerns \(C_0\) before applying the pointwise positive part. For example take \(\delta=10^{-8}\). A retained value at most \(13\cdot10^{-6}\) then gives \(G\le2\epsilon-\epsilon^2\) at \(\epsilon=1/150000\). This uses the first-mask prediction test of SEED44 only.

There is also a signed version without any positive part. For the true hit test F of SEED44, \(|F|\le3/4\), use (9)–(10) there to obtain
\[
 p_n G\le\frac{283}{220}\Delta_n+
 \frac{64}{55}\left[(C_0-Q)F-\tfrac14 C_0 F^2+4\delta\right].     \tag{9}
\]
Indeed \(|F-F^2/4|\le1\). This keeps the original clipping, laws used to define F, and the full subtraction. Equations (8)–(9) each pay the approximation once.

## Not done / not checked

**GAP:** The degree estimate gives no attenuation of the retained coefficients across a physical annulus. The coefficient integrals still depend on the true Wilson field and (1) requires conditional normalization. The rank bound grows exponentially in the number of chords and does not certify a small tensor bond dimension. There is no numerical evaluation of (8) or (9). Use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and the issued coupling with cutoff first and the same outer return as SEED2. This is one mask only. No continuum gap follows.

## Resume here

Test the part of the retained coefficient matrix that survives propagation from both ends. A useful additional bound would distinguish the total angular size on the middle skin from the overlap transmitted by the two Wilson annuli.
