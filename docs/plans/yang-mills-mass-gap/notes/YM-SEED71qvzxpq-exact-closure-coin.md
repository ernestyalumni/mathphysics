# YM-SEED71qvzxpq. Exact draws of the closure bit from a positive approximation at the time cuts

## Result

Use the ordinary periodic SU(2) lattice with spatial cube of side \(2m\), \(V=(2m)^3\), probability Haar, face price \(1-\operatorname{Re}U_f\) on unit quaternions, rational \(t=\beta\ge1\) and spatial transfer T with the magnetic weight split in half and the site projection. Write
\[
     Z_i=\operatorname{Tr} T^i,\quad M_i=Z_i/\|T\|^i,\qquad H=Z_{2m}/Z_m^2.
\]
Choose integer \(2\le h<b,\ b+2\le m\). There is a randomized algorithm that returns an **exact Bernoulli bit** of probability
\[
                           \boxed{\quad H/(1+H).\quad}             \tag{1}
\]
The same construction returns an exact ordinary m-ring, a joined \(2m\)-ring, or a bridge with arbitrary fixed endpoint slices at a prescribed integer length from 1 through \(2m\). A continuous sample is a draw by lazy random bit streams, with finite expected cost for decisions and requested finite coordinate accuracy. The bit in (1) needs no continuous output. Repeated uses with the same deterministic preprocessing and fresh independent random bits are independent.

Put \(F=\log M_h\). The expected bit cost for (1), including preprocessing, is bounded by a polynomial in \(m,t,\operatorname{bits}(t)\) times
\[
              \exp\left\{C\left[
                b m^2\log(2+m(1+t))+F+\frac{h\,tV}{b-h}
                            \right]\right\}.                       \tag{2}
\]
The stopping rule needs no prior bound on F or any mixing-time estimate. The algorithm uses a finite-rank **pointwise** approximation on an auxiliary grid, exact grid sums with possibly signed coefficients and a bounded rejection correction to the original Wilson law. It supplies the bit and the full field starting with uniform random bits. For a pinned bridge in the bit model use rational unit endpoints or allow the cost and availability of evaluating the supplied endpoints as in §5.

The success criterion \(H\ge17/18\) becomes a single Bernoulli mean at least \(17/35\). No assertion about the location of the actual mean relative to this threshold is made here. The cost on large spatial boxes can still be prohibitive.

**Conjectured** paper argument pending independent review. This combines the short-grid comparison in PO §4 with the deterministic conditional selection of SEED71qvzx §§3–6. The finite constructions are spelled out below. Only the optional rate estimates use PL, OL or OH. The PI independently checked the positive padding argument.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 7cba91d42 "$N" | grep -E 'YM-(R388|SEED71qvzx(-|oh-|ol-|pl-|po-|pp-))'
~~~

## 1. A finite positive transfer

Use the common grid and positive Taylor polynomials of PO §4.1. On each spatial link take equal Haar cells in Hopf coordinates and rational unit representatives. For each temporal link use a product of two independent such variables, the second inverted. Use \(O(\delta^{-2})\) radial parameter intervals and \(O(\delta^{-1})\) intervals per angle, \(\delta=1/[C(1+t)mV]\). The representative is within \(O(\delta)\) of every unit quaternion in its cell. Positive rational Taylor factors are
\[
 P_s(z)=\frac{\sum_{k=0}^D [s(1+z)]^k/k!}
                 {\sum_{k=0}^D (2s)^k/k!},
 \quad s=t,\ t/2,\qquad D=\lceil C(t+\log(2mV))\rceil,
\]
with a binary-length upper bound for the logarithm allowed. Write \(G\) for the one-step grid kernel against the grid's probability masses w on spatial slices. It is strictly positive as a function and positive semidefinite as an operator. Indeed the electric polynomials have nonnegative coefficients in each link dot product. Independent site averages over the two temporal arrays give two copies of the same averaged electric feature by simultaneous gauge invariance. Identical magnetic halves multiply both sides.

For clarity choose constants to ensure both bounds below. They follow from the uniform Poisson tail and the diameter estimate in PO. For a one-step kernel lift G as a constant on spatial cells. For a field density lift every label, including temporal pairs, as a constant on its product of Haar cells. Denote the true and lifted unnormalized densities on these augmented coordinates by W and \(W_g\). We have
\[
 e^{-\eta/m} T(x,y)\le G(x,y)\le e^{\eta/m}T(x,y),
 \qquad e^{-2\eta}\le W/W_g\le e^{2\eta},\qquad \eta=1/100 .        \tag{3}
\]
Here the total length is at most \(2m\), including for the pair of rings. For the first comparison use the face bound before integrating the temporal variables. These estimates hold also at arbitrary fixed pins, with any representatives within the indicated distance at those pins. The same grid works for all periods in use. Pushing forward the temporal products gives exactly the ordinary reference measure. In §4, \(W_g\) as a function of the lifted variables includes the polynomial factors and **no extra cell mass**, because the base measure is the continuous Haar reference already.

Put \(\nu=\|G\|\), \(M_j^g=\operatorname{Tr}(G/\nu)^j\). Testing pointwise comparison on the nonnegative top states, using the cellwise lift on the common space, gives \(e^{-\eta/m}\le\nu/\|T\|\le e^{\eta/m}\). Ring integration then gives \(M_j^g\le e^{2j\eta/m} M_j\) for \(j\le2m\). Also
\[
             e^{-12tV}\le G(x,y)\le1,\qquad
       e^{-12tV}\le\nu\le1,\qquad \operatorname{Tr}G\le1 .          \tag{4}
\]
The lower bound follows directly since \(P_s(z)\ge e^{-2s}\). Thus \(\log M_h\le12tV\) by the analogous elementary bounds on T.

## 2. Selecting the sections

All compositions in this section use the probability weights w. Let
\[
        Z=\operatorname{Tr}G^b,\quad K=G^b/Z,\qquad
                         \tau=2^{-\lceil200tV\rceil}.
\]
Find grid pins X with
\[
  A=K(\cdot,X)K(X,X)^{-1}K(X,\cdot),\qquad
  R=K-A\succeq0,\qquad \operatorname{Tr} R\le\tau.                  \tag{5}
\]
For completeness, from an empty list add at each step a point x of positive residual diagonal with
\[
              R^2(x,x)/R(x,x)\ \ge\ \operatorname{Tr}R^2/
                                                 \operatorname{Tr}R .
\]
Select successive links of x by maximizing this ratio with numerator and denominator separately averaged over the remaining links. The parent ratio is a weighted average of child ratios, with weights proportional to their denominators times the link masses. Zero denominators have zero numerator by positivity. Each selected pivot makes the new principal matrix invertible. The Schur update subtracts \(R(\cdot,x)R(x,\cdot)/R(x,x)\), leaves a positive residual and reduces the trace by exactly the selected ratio.

Put \(d=\lceil M_h^g(2M_h^g/\tau)^{h/(b-h)}\rceil\). The eigenvalue mass of K beyond d is at most \(\tau/2\). Indeed for the ordered eigenvalues \(v_i\) of \(G/\nu\), \(v_{d+1}^h\le M_h^g/d\), and
\(\sum_{i>d}v_i^b/M_b^g\le M_h^g(M_h^g/d)^{(b-h)/h}\).
Since \(0\preceq R\preceq K\), while its trace exceeds \(\tau\) at least half that trace is in the first d eigenvalues. Thus the selected ratio is at least \(\operatorname{Tr}R/(4d)\). The number k of pins is at most \(1+\lceil4d\log(1/\tau)\rceil\), giving
\[
                   \log k\le F+O\left(
                   \frac{h\,tV}{b-h}+\log(2+tV)\right).             \tag{6}
\]
Only the rational stopping test (5) is used. Neither the actual d nor F needs to be computed.

## 3. Pointwise positive approximation between cuts

One can bound the error **relative at every pair of pins**, regardless of how far into the tails those pins fall. For \(s\ge2\), put \(P=G/\nu\) and let \(\phi\) be its nonnegative unit top state. Since \(\sup P(x,y)\le e^{12tV}\), we have \(\|\phi\|_\infty\le e^{12tV}\), hence \(\langle1,\phi\rangle\ge e^{-12tV}\). Therefore
\[
    P^s(x,y)\ge e^{-24tV}\langle1,P^{s-2}1\rangle\ge e^{-48tV}.     \tag{7}
\]
The first inequality uses the two exterior steps, and the second uses positivity of the spectrum. This includes \(s=2\).

Define \(J_{b+2}=G(ZA)G\). Its error as a kernel is bounded in absolute value by \(Z\tau\), since every G row has \(L^2(w)\) norm at most one and \(\|R\|\le\tau\). Now \(Z\le\nu^{b-1}\operatorname{Tr}G\le\nu^{b-1}\). Dividing by (7) times \(\nu^{b+2}\) gives relative error at most \(\tau e^{84tV}\). Thus for \(b+2\le s\le2b+3\), put
\[
 J_s=J_{b+2}G^{s-b-2}
      =G^{b+1}(\cdot,X)\,[G^b(X,X)]^{-1}G^{s-1}(X,\cdot).
\]
By entrywise positivity of every appended G the same relative bound holds. In particular
\[
                  e^{-\eta/m}G^s\le J_s\le e^{\eta/m}G^s            \tag{8}
\]
pointwise. For the printed constants, \(200\log2-84>50\) and \(2e^{-50tV}\le\eta/m\). This proof uses strict positivity of \(J_s\) as a kernel. It does not ascribe nonnegative entries to the inverse matrix in its representation.

## 4. Exact closure by rejection

For a target length \(j\in[b+2,2m]\) take \(\lfloor j/(b+2)\rfloor\) blocks each of length \(b+2\), adding the remainder to the last. For a shorter pinned bridge use the exact short grid law. On a ring let
\[
        \mathcal Z_j=\operatorname{Tr}(J_{s_1}\cdots J_{s_k})
\]
for the chosen lengths, using k here for their number. For a bridge use the corresponding matrix entry at the fixed grid pins. These constants are positive rational numbers. For two independent m-rings use \(\mathcal Z_m^2\).

First consider a prescribed topology. Draw the spatial grid slices at the cuts with density proportional to the cyclic product of \(J_s\), or the product along the pinned path. Conditional on these slices, fill the intervening slabs independently with the **exact grid Wilson bridges** of the indicated lengths, including their temporal pairs. Their normalization uses \(G^s\), not the low-rank approximation. Then lift the labels by independent uniforms in the corresponding parameter cells. Relative to the augmented product Haar reference the resulting probability has density
\[
           q_j=\frac{W_g}{\mathcal Z_j}
                    \prod_{\rm blocks}\frac{J_s(x,y)}{G^s(x,y)}.    \tag{9}
\]
Each endpoint receives its correct magnetic halves. A fixed spatial pin in a bridge contributes only a constant there. The ratio of the desired unnormalized density to \(\mathcal Z_j q_j\) is
\[
          R_{\rm acc}=\frac{W}{W_g}
                    \prod_{\rm blocks}\frac{G^s(x,y)}{J_s(x,y)} .
\]
For a pair multiply across both rings. By (3) and (8), \(e^{-4\eta}\le R_{\rm acc}\le e^{4\eta}\) in **either** topology, since the total number of blocks is at most \(2m\). Accept with probability \(R_{\rm acc}/2\). The conditional output given acceptance has the true Wilson law. The lower acceptance bound \(e^{-4\eta}/2\) holds on every attempt. For a shorter pinned bridge there is no ratio of block factors, and the same bounds hold with the exact grid entry in place of \(\mathcal Z_j\).

To draw the bit, at each attempt first choose the joined topology with probability
\[
                \frac{\mathcal Z_{2m}}{\mathcal Z_{2m}+\mathcal Z_m^2}
\]
and the two separate rings otherwise. Generate the fields and perform the same correction on the selected topology. **Restart also the topology on every rejection.** The two one-attempt acceptance masses are exactly
\[
 \frac{Z_{2m}}{2(\mathcal Z_{2m}+\mathcal Z_m^2)},\qquad
 \frac{Z_m^2}{2(\mathcal Z_{2m}+\mathcal Z_m^2)} .
\]
This proves (1). A separate run with the topology fixed gives a draw directly from that topology regardless of its prior mass in this experiment. The two length-m rings in the separate output are independent. No estimate of either continuous normalizer occurs in the algorithm.

## 5. Exact implementation and costs

All computations on the proposal are rational.

1. Compute the trace and pivot tests in (5) by the formulas for \(R(x,x)\) and \(R^2(x,x)\) in SEED71qvzx (11). To see the required widths directly, let \(W_1=K(\cdot,X), W_2=K^2(\cdot,X), L=K(X,X)^{-1}\). The terms of \(R^2\) are \(K^2\), the two signed products of \(W_1,W_2\) with L, and \(W_1 L K^2(X,X)L W_1^*\). Fixing or summing the spatial coordinates of a diagonal argument thus requires at most two cylinders of combined length \(3b\), or a single cylinder. G is local on the grid before the temporal sums. Sweep in a spatial direction retaining a constant number of planes including the wrap. Each has \(O(bm^2)\) grid labels. The cost per summand is bounded by the exponential of \(O(bm^2\log(2+m(1+t)))\) times polynomial input factors.
2. At a free cut the two adjacent sections in the product (9) are contracted by summing their product over w on that slice. For example the sum with a prefix of its spatial labels fixed is a partially pinned composition of \(G^{s-1}(X,\cdot)\) and \(G^{b+1}(\cdot,X)\), of length \(s+b\le3b+3\). A cut with all labels already fixed uses the corresponding two section values. At the endpoints of a pinned bridge retain only the required endpoint values. Multiply the resulting matrices and take a trace on a ring, including the one-block case. In particular every conditional sum when drawing the grid cuts one label at a time is computable by short slabs. Despite possible signs in the matrix products, each complete conditional sum is strictly positive by (8). The weights of every already fixed label may be retained in the joint mass or canceled when forming the conditional probabilities. After choosing the cuts, short bridge sampling and the precise ratios in (9) use the same sweep with arbitrary individual labels pinned.
3. The alphabet is polynomial in \(m,t\). For each primitive type, all rational entries have a common denominator of polynomial bit length, obtained for example by multiplying their denominators over the polynomial number of local assignments. The number of factors in a slab, and the logarithm of the number of terms in the sum, are polynomial in \(m,t\). Hence all short contractions have polynomial bit lengths, with a common denominator at a given size. Take the inverse matrices from the original selected Gram matrix by exact rational elimination. Minors after clearing the common denominator have bit size polynomial also in the number of selected pins from (6). This permits a common denominator for each inverse. Products of at most \(O(m)\) matrices can use products of the common denominators and logarithmic carry costs in the rank per summation. Thus even cancellation in a signed expression for a small positive probability has only polynomial **in rank** bit overhead. Rational discrete sampling uses integer tickets and rejection below the next power of two, with expected at most two attempts.
4. Draws of the lifted continuous variables can be represented by independent binary streams for the uniforms in each parameter cell. The only comparison involving their exact values during generation is the acceptance decision. All ratios of grid quantities can be formed exactly. Evaluate \(W/W_g\) by nested enclosures of its logarithm and exponentiation, or by direct positive interval arithmetic. For precision \(2^{-k}\) in acceptance probability it suffices to evaluate the uniforms to \(O(k+\log(2+mVt))\) bits with a suitable absolute multiplier. Indeed the coordinate map has a uniform square-root modulus, and the accumulated face log sensitivity is \(O(mtV)\). The grid rational probabilities and their products have the polynomial bit costs of step 3. Their logarithms can for example be evaluated by binary scaling and the series for the logarithm through the inverse hyperbolic tangent on a compact subinterval of \((-1,1)\). Square roots by bisection and trigonometric and exponential series on bounded intervals with range reduction suffice for the remaining operations. The mathematical log of the final correction is uniformly bounded. The bit cost of each refinement is polynomial in k and the preceding bit parameters.
5. Compare that enclosed probability to the binary stream of an independent uniform random number. Conditional on all proposal data, the probability of requiring precision beyond k bits is at most \(C2^{-k}\) by the length of the unresolved interval, with equality events null. This pays every fixed polynomial refinement cost in expectation. The number of restarted attempts is bounded in expectation by \(2e^{4\eta}\). The accepted continuous field is represented by the retained streams, including any bits already revealed. Extra digits are generated when requested. The bit alone is an ordinary finite output almost surely. For pinned-end input one can approximate each external unit quaternion to \(O(\delta)\) and take any nearby grid representative by searching a polynomial list to a fixed relaxed tolerance. This avoids deciding exact cell membership on a boundary. Use the true pin in the acceptance probability. For oracles for pins add their evaluation cost at each refinement. A finite expectation requires summability of those costs against the geometric tail, for example polynomial growth in requested precision. With rational pins it is polynomial in their input bit lengths.

Combining (6) and these bounds gives (2). A prescribed bound on runtime can be used with an explicit probability of inconclusive output. In general one must not identify the distribution conditional on a deadline with the exact law of the unlimited procedure.

## 6. What the rate does and does not imply

Fix \(\log m\asymp t\to\infty\) and polynomial input bit lengths. For instance \(b=\lfloor\sqrt m\rfloor\) makes the two explicit terms besides F in the exponent (2) negligible compared with \(V/t^A\) for any fixed A and fixed polynomial h. The actual procedure depends on b. The shorter width h is only for proving the rank bound.

* PL (6) at \(h=\lceil t^{1/200}\rceil\) suffices for \(O(V t^{-1/200}\log t)\) log expected work.
* OL (1) with \(h=\lceil t^\alpha\rceil,\ 0<\alpha<1/26\) gives \(O_\alpha(V t^{-3\alpha})\) log expected work.
* Under OH (1) and its paper hypotheses the same algorithm has log expected work \(O_A(V/t^A)\) for each fixed positive A by choosing a sufficiently large fixed exponent in that bound.

For independent copies of the bit, let \(\bar X\) be their mean. With n copies, an interval of radius \(\sqrt{\log(2/\xi)/(2n)}\) has failure probability at most \(\xi\) by Hoeffding. A lower endpoint at least \(17/35\) gives the specified probabilistic test for \(H\ge17/18\). It is also possible to evaluate the grid surrogate normalizers deterministically. Equations (3) and (8) bracket each true normalizer by its surrogate times \(e^{\pm4\eta}\). Reducing the initial cell and factor errors and increasing the integer stopping precision as needed tightens this bracket. The main added property here is the availability of exact independent samples of the topology and of the continuous fields.

The algorithm does not prove that this Bernoulli probability reaches \(17/35\) on any physical sequence. In particular an exact sampling law does not turn finite statistical evidence into a uniform inequality for the continuum limit.
