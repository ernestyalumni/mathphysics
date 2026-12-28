# YM-SEED52. Spatial localization of the actual Wilson boundary drift

## Result

The possible coherent error of SEED51 can be localized in spatial frequency. Use an open \(m^3\) grid of translates of a single centered scalar patch, and let \(\varepsilon\) bound the second norm of the boundary prediction of one patch. For any coefficients a, zero-pad them to side \(2m\) and use the unitary discrete Fourier transform. The squared prediction of the combination from the whole common exterior is at most
\[
      8\varepsilon^2\sum_p|\widehat a(p)|^2
          \prod_{i=1}^3 \min\{m,\,8/|\sin(\pi p_i/(2m))|\}.         \tag{1}
\]
At a zero sine use m. There is no assumption on signs of off-diagonal covariances. The large factor \(N=m^3\) in the uniform row bound can occur in this estimate only near the simultaneous zero frequency. Partial coherence near a coordinate plane also has to be paid. The result uses the three coordinate reflections of the original torus.

## Labels

**Conjectured** pending independent review. **Source-claims** for GLUE6ja, SEED50 and SEED51. The PI gave the split into local innovations and boundary drifts. Two author-side readers checked the reflection and taper arguments, including the opposite seam caution. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 16638c57b:"$N/YM-GLUE6ja-static-chessboard-odds.md" | sed -n '48,85p'
for f in SEED50-middle-interface SEED51-prediction SEED51b-decrement
do
    git show 16638c57b:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Which linear space and which measurements

Work on the same unselected \(4s,8s,8s,8s\) SU(2) Wilson torus with \(\beta\ge1\). Center the SEED51 scalar L by its true expectation. Put translated copies \(f_j=L_j-EL_j\) on the common upper time facet, \(j\in\{0,\ldots,m-1\}^3\), at grid spacing h, a multiple of 8, \(m\ge2,\ mh\le s/2\). Use identical orientations and a margin of at least \(h/2\) inside the unexpanded spatial cube. The patches lie in the upper tangents of SEED50 and are in the common reading I. Their linear span differs in general from the span of the ordered innovations of SEED51b.

Take \(D=h/8\ge C_0R\) large enough to contain each spatial probe and its paths with room to spare. Use raw anchor boxes of maximum radius strictly less than D around the centers. Write \(\mathcal H_j\) for the exterior of box j and \(\mathcal H\) for the common exterior, the links outside all boxes. Write
\[
    b_j=E[f_j\mid\mathcal H_j],\quad e_j=f_j-b_j,\quad
    \varepsilon=C[(R/D)^8+R^8/s^6+R^4/\sqrt\beta].
\]
Here C is the uniform constant of SEED51 (1), so \(\|b_j\|_2\le\varepsilon\). The finite Wilson interaction uses anchors of mutual maximum distance at most one. Thus \(b_j\) has a version reading only the exterior boundary layer of its own box, since all factors disjoint from its interior cancel from the conditional density. These are exact spatial translates of the same local function. Their links, including both endpoints, are within \(D+1\le h/4\) of the centers in each direction.

Given \(\mathcal H\) the boxes are independent, with the same individual conditional expectations as above. Consequently, for \(f(a)=\sum_j a_j f_j\), any \(\mathcal R\subset\mathcal H\) and complex a,
\[
 \begin{split}
   \|E[f(a)\mid\mathcal R]\|_2^2
       &\le \left\|\sum_j a_j b_j\right\|_2^2=a^*B a,\\
   \|f(a)\|_2^2&=v\|a\|^2+a^*B a,\qquad
   B_{jl}=E[\overline b_j b_l],\qquad
   v=E|e_j|^2=\operatorname{Var}L-\|b_j\|_2^2 .                    \tag{2}
 \end{split}
\]
The first line is equality for the common exterior. In the variance regime of SEED51 and with \(\varepsilon\) small enough, \(v\ge v_0>0\) uniformly. In particular (2) applies to either arm skin at distance at least D. All conditional expectations in (2) concern one stationary field. No spatial reflection is applied to a law with a boundary already pinned.

### 2. One axis, including functions without reflection symmetry

Let T translate by h along one spatial axis and let \(\Theta\) be the linear site reflection about coordinate zero acting on link functions. Positive links reflected to the negative orientation are inverted. Let F be any bounded complex function supported on links with both endpoints in the slab \([-h/4,h/4]\) on that axis. Other coordinates are unrestricted. For any function H supported in this slab set
\[
             S_H(j)=E[\overline{\Theta H}\,T^j H],
                          \qquad 1\le j\le m .
\]
This is real nonnegative by site reflection positivity about \(jh/2\). Both here and below the planes are at integral sites and the reflected slabs fit within the two closed halves. Indeed the opposite plane is \(4s\) away and \(mh\le s/2\). The positivity follows by integrating the two halves independently at fixed tangential boundary links, as in GLUE6ja §2, with complex conjugation on the reflected half.

The sequence is convex. For \(2\le j\le m-1\) the second difference at j equals
\[
            E[\overline{\Theta(H-TH)}\,T^{j-1}(H-TH)]\ge0 .
\]
Use \(\Theta T=T^{-1}\Theta\), stationarity and the plane at \((j-1)h/2\). The two positive slabs now have centers at \((j-1)h,jh\), entirely on the same side. The norm bound \(0\le S_H(j)\le\|H\|_2^2\) and convexity give total variation at most \(2\|H\|_2^2\) over this interval.

Put \(c_j=E[\overline F\,T^j F]\). For each j the form
\((G,H)\mapsto E[\overline{\Theta G}\,T^j H]\)
is Hermitian positive semidefinite on the slab space. Evaluate its off-diagonal entry at \((\Theta F,F)\) by complex polarization. Since \(\sum_{\omega=1,-1,i,-i}\|\Theta F+\omega F\|_2^2=8\|F\|_2^2\),
\[
    \sum_{j=1}^{m-1}|c_{j+1}-c_j|\le 4\|F\|_2^2,\qquad
                     |c_j|\le\|F\|_2^2 .                           \tag{3}
\]
Multiplying by \(1-j/m\) on \(1\le j<m\), and extending by zero on either side, gives total variation at most \(7\|F\|_2^2\). The two jumps cost at most two units and the weight change at most one. Multiplication of the Fourier sum by \(1-e^{it}\) therefore bounds its modulus by \(7\|F\|_2^2\). It follows that
\[
 \frac1m\left\|\sum_{j=0}^{m-1}e^{ijt} T^jF\right\|_2^2
       \le W_m(t)\|F\|_2^2,\qquad
       W_m(t)=\min\{m,\,8/|\sin(t/2)|\}.                           \tag{4}
\]
In detail the left side is \(c_0+2\operatorname{Re}\sum_{j=1}^{m-1}(1-j/m)c_je^{ijt}\), and the alternative bound m is Cauchy–Schwarz. This proves the estimate for non-even F without a sign assumption on \(c_j\).

For a function odd about its center in this axis one can replace \(W_m\) by 2. In that case \(c_j=-S_F(j)\le0\). The nonnegative value of the left side at zero bounds the sum of the absolute off-diagonal terms by \(c_0\). This refinement requires oddness, which has not been imposed on the scalar probe.

### 3. From a plane wave to an open-grid inequality

Apply (4) successively to the three axes, starting with the boundary function at the origin. Transverse translations do not enlarge the support in the next axis. With \(c(z)=E[\overline b_0 b_z]\) defined by translating the local function, we obtain
\[
 0\le H_m(t):=\sum_{|z_i|<m}
       c(z)e^{it\cdot z}\prod_i(1-|z_i|/m)
     \le\varepsilon^2\prod_i W_m(t_i).
\]
This is the variance of the normalized rectangular Fourier sum. We now remove the taper in the covariance **as a quadratic form**.

The line matrix \(A_{jl}=1-|j-l|/m\), \(0\le j,l<m\), satisfies \(A\succeq\frac12{\bf 1}{\bf 1}^*\). Indeed choose a uniform cut from the m gaps just before positions \(0,\ldots,m-1\). A is the mean of the matrices for belonging to the same side. For each cut the two squared side sums dominate half the squared total. Tensoring gives \(A^{\otimes3}\succeq{\bf 1}{\bf 1}^*/8\) with the constant vector now on the cube. Entrywise multiplication by the positive Gram matrix B preserves this order, by tensoring Gram vectors. Thus
\[
            B\preceq 8(B\circ A^{\otimes3}).
\]
The tapered matrix is the compression to the open grid of a circulant of side \(2m\), using zero coefficients at displacement m in any coordinate. Its eigenvalues are \(H_m(\pi p/m)\) up to the harmless sign convention for frequencies. No difference of two original indices aliases. This proves (1) for \(a^*Ba\), hence for the actual prediction in (2). The Fourier diagonalization is of the auxiliary circulant only. The Wilson torus and the observed patches have not been resized.

### 4. Scope of the exceptional directions

Order the one-axis frequencies by increasing absolute distance to zero modulo \(2m\). The product in (1) is largest on the downward-closed sets of triples in those ranks. To force a uniform bound on a chosen subspace, impose zero Fourier coefficients on every triple where the product exceeds H. These equations apply to the **zero extension of the original coefficients**. On their kernel the ratio of squared predicted norm to squared original norm is at most
\[
                       \frac{8\varepsilon^2 H}{v+8\varepsilon^2 H}.
\]
Its codimension is exactly the number of bad triples among the first m ranks in each direction. In one dimension the first m distinct frequency rows restricted to the m sites form a Vandermonde basis. Each later row is a combination of these earlier rows. Tensor the expansion and use downward closure. The remaining bad triples in the basis are linearly independent. This argument does not require a freely chosen bandlimited vector to be supported on the original box.

A direct extension by reflections normal to \(e_1+e_2\) fails on this torus. For instance the map \((x_1,x_2)\mapsto(-x_2,-x_1)\) fixes the plane of sum zero and translates the opposite plane of sum \(4s\) by the half-period \((4s,4s)\). Take a tangential plaquette trace on that opposite plane in directions 3 and time, and subtract its translate there. This nonzero real function belongs to the closed half and is negated by the map. Its reflected quadratic form is strictly negative by full support. Thus the elementary site proof cannot give a radial momentum envelope through this reflection.

## Not done / not checked

**GAP:** The estimate controls spatial combinations of one translated observable under the original Wilson law. The low-frequency sets, especially the coherent spatial mean, can still cost volume. The conclusion does not cover the whole common interface or the nonlinear martingale innovation span. At fixed physical width keep the issued cutoffs and original outer returns. No other masks or continuum conclusion follow.

## Resume here

Use the product envelope on localized differences within spatial blocks and quantify the remaining contribution to the two-sided Gram test.
