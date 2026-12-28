# YM-SEED71h. Which longitudinal tests can see the sign?

## Result

On the actual one-bit Wilson masks let \(Y=(B,D_\partial)\), \(m=E[S\mid Y]\), and \(\Lambda=\log[(1+m)/(1-m)]\) as in SEED71c–f. Group the longitudinal shell edges at \(0\le x_j<s\) into s layers. The coefficients of a test g may depend arbitrarily on all other data in Y. Put
\[
           a=(1+6\beta)^{-1},\qquad \rho=e^{-a}.
\]
For a real polynomial in the quaternion entries of these layers, with total degree at most \(s+2b,\ 0\le b<s\) integer,
\[
   |E[Sg]|\le
     \min\left(1,6^b\left(\frac{2\rho}{1+\rho}\right)^{s-b}\right)
                                   E\|g\|_{\infty,\mathrm{layers}}. \tag{1}
\]
In particular \(b\le as/10\) gives \(\exp(-as/4)\) suppression with no coefficient count. Total degree below s gives zero. A different estimate for fixed-spin contractions has no upper degree cutoff but pays a norm for the spin blocks. These are correlations in the original unmodified law. Neither estimate gives a representation of the actual signed log odds in a controlled norm.

## Labels

**Conjectured** pending independent review. **Source-claims** for the earlier chart and one-link Fourier bound. The PI supplied the explicit half-space gauge, visible orbit law, and the identity-pin exponential-moment argument. Compare R98 §1 and SEED71c §2 for scalar conditional transport. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R98-time-columns-hamiltonian SEED4-first-mask SEED71-actual-pins SEED71c-sign SEED71d-blanket SEED71f-restoration
do
    git show c9a1e1ca4:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Independent visible flips

Keep the finite periodic SU(2) geometry, \(s\ge8\), actual \(\beta\ge0\), and the original coupling and pin law. Use x for the active coordinate \(x_j\). Write \(L_r\) for the \(54s^2\) positive j links of \(D_\partial\) at \(x=r,\ 0\le r<s\), with transverse coordinates on the six first outside planes of SEED71d §2. Let \(Y_0\) contain B and all \(D_\partial\) links except these s layers.

Apply the site sign \(-1\) on \(x\in[r+1,4s]\) and \(+1\) elsewhere. The second seam misses the entire observed arc \([-2s,3s]\) of the \(8s\) circle. The first seam misses P. The two P components receive opposite signs, so the same-component transports and framed squares stay fixed while K changes sign. Hence this gauge fixes \(Y_0\), negates exactly \(L_r\) among observed layers and sends \(S\mapsto-S\). These transformations preserve the actual Wilson measure.

Choose a measurable representative of each layer modulo simultaneous negation, for example using the first nonzero component of its first link, and let \(\xi_r\) be the sign with respect to that representative. Given \(Y_0\) and the representatives, the \(\xi_r\) are independent fair signs by the gauge action. Both m and \(\Lambda\) transform by the product character \(\prod_r\xi_r\). The magnitude of the remaining orbit coefficient is unknown. Both sign masses are positive and \(|\Lambda|\le2\beta(54s^2)\), by SEED71d (5) and the bounded flip cost there.

Write \(P_o g\) for the average of g over the \(2^s\) layer flips weighted by their product of signs. Then
\[
             E[Sg]=E[m g]=E[S P_o g],\qquad
              E[\Lambda g]=E[\Lambda P_o g].                     \tag{2}
\]
The projection does not increase the supremum over layer assignments at fixed \(Y_0\). It kills any term missing a layer. A surviving monomial must have odd degree in every layer, proving the assertion below degree s. This is an exact selection rule even if a test uses all the transverse links.

### 2. Layer independence with the correct conditioning

For the next integration condition on the complement \(\mathcal H\) of the union of all \(L_r\) in the entire lattice. Both \(S,Y_0\) are measurable there. Every plaquette containing two j edges has them on the same level. Thus the conditional law factors over r, with layer laws \(\mu_r\) that may depend on hidden links. Within a layer the spins still interact.

Fixing all other links gives the tilt \(k_h(u)\propto e^{h\cdot u}\), \(|h|\le6\beta\), against probability Haar. The operator of this translated central density on degree n spherical harmonics of \(S^3\) gives the mean of a pure harmonic by evaluating at the pole and multiplying by \(I_{n+1}(|h|)/I_1(|h|)\). Indeed the matrix coefficients in dimension \(n+1\) span that space, and the central convolution multiplier follows from Haar polar integration as in R98. At zero field all positive degrees have zero mean. R98 §1 gives
\[
      I_{n+1}(|h|)/I_1(|h|)\le \rho^n\qquad(n\ge1).               \tag{3}
\]
In particular the individual link means under \(\mu_r\) have norm at most \(\rho\), by mixing the degree-one result.

### 3. Multilinear terms and a degree margin

All calculations in this section first fix \(\mathcal H\). Let f denote \(P_o g\) as a function of the layers. If it is homogeneous linear in the whole collection of coordinates in each layer separately, its expectation is its value on the individual means by layer independence. Scale out \(\rho\) per layer. Each rescaled mean is in the convex hull of the quaternion sphere. They can all be realized as means by taking products of two-point laws at antipodes. Thus the bound is \(\rho^s\|g\|_{\infty,\mathrm{layers}}\), even when the sum over routes through these layers is arbitrary.

More generally let \(\nu_r\) be such a law with the individual means under \(\mu_r\) divided by \(\rho\). For \(0\le t\le1\) put
\[
    F(t)=\int f\,\prod_r[(1-t)d\nu_r+t\,d\mu_r],
                     \qquad h(t)=1-t+t\rho .
\]
This is an auxiliary polynomial comparison at fixed original pins. No assumption about the action at intermediate t is made. Each surviving monomial has at most b layers of degree greater than one, since each such layer costs at least two extra degrees. On a linear layer its integral contributes the factor \(h(t)\). On every remaining layer the integral is affine in t regardless of the degree there. Consequently
\[
                     F(t)=h(t)^{s-b}P(t),\qquad \deg P\le b.
\]
This factorization holds after summing with all signs. On \([0,1/2]\), \(|P|\le(2/(1+\rho))^{s-b}\|g\|_{\infty,\mathrm{layers}}\). Extrapolating to 1 costs at most \(T_b(3)\le6^b\), where \(T_b(\cos\theta)=\cos(b\theta)\). Indeed rescale by \(x=4t-1\). A polynomial bounded by one on \([-1,1]\) exceeding \(T_b(3)\) in magnitude at 3 could be scaled down to agree with \(T_b\) there. Its difference with \(T_b\) would have a root in each of the b intervals between successive extrema, as well as at 3. For \(b=0\) the comparison is immediate.

Since \(h(1)=\rho\), this proves (1) after multiplying by S and averaging. The elementary bound \(2\rho/(1+\rho)\le e^{-a/2}\) and \(\log6<2\) give the stated margin for \(b\le as/10\). The same proof applies when every surviving monomial has at most b nonlinear layers, even with no total degree cap on those exceptional layers. It does not require the same exceptional layers for all monomials.

### 4. Fixed spin and operator products

Consider one test with prescribed harmonic degree \(n_e\ge0\) in each longitudinal variable separately. Holding all other variables fixed, its dependence on e belongs to that pure space, with the zero function allowed. By (2) one needs odd \(\sum_{e\in L_r}n_e\) in every layer. The graph of co-plaquette neighbors within a layer is bipartite by transverse site parity, since the periods are even. Choose the heavier of the two classes in each layer with weights \(n_e\), omitting zero weights. The resulting edge set J contains no shared plaquette and
\[
            w=\sum_{e\in J} n_e\ge
                        \max\left(s,\tfrac12\sum_e n_e\right).
\]
Condition on all links off J. The selected tilts are independent and their poles are determined off J. Integrating one after another therefore gives exactly the product of the scalar multipliers times evaluation of the tensor at the poles. Consequently
\[
                    |E[Sg]|\le e^{-a w} E\|g\|_{\infty,J}.        \tag{4}
\]
The supremum here keeps every other link fixed. This gains from large spins and from dense supports. Applying (4) by triangle to a long expansion requires paying the norm sum.

One can also treat products of matrix contractions without counting internal index routes. For example at each layer take a block diagonal matrix whose blocks are contractions of norm at most one for every input. In each block require pure degrees on that layer, with odd total, allowing different choices in different blocks. All parameters may use \(Y_0\). Interleave arbitrary \(Y_0\)-dependent compatible contractions and evaluate a matrix element between unit vectors determined by \(Y_0\). Under \(\mathcal H\) the expectation of the product in layer order is the product of the layer means, since each random layer occurs just once. By the one-layer argument of (4) every block mean has operator norm at most \(\rho\), evaluating the **entire** block at the poles. The direct sum has the same bound. Thus this test has \(|E[Sg]|\le\rho^s\). This uses the operator normalization of the chosen factors. A bound on the final scalar alone does not provide those norms.

### 5. A limitation at actual conditional pins

For each r choose one edge \(e_r\in L_r\). Consider the bounded layer-odd polynomial
\[
                f(U)=\prod_{r=0}^{s-1}
                    p(\operatorname{Re}U_{e_r}),\qquad
                p(x)=(3x-x^3)/2 .
\]
It has degree three per layer. Pin every link in \(\mathcal H\) to identity in the positive conditional density. At these pins a layer has \(M=54s^2\) spins, the six first-outside planes of SEED71d. The longitudinal plaquette terms containing them give, up to constants, the price
\[
  \beta\!\sum_{y\sim z}(1-U_y\cdot U_z)
       +\beta\!\sum_y d_{\rm out}(y)(1-\operatorname{Re}U_y).
\]
Here internal nearest-neighbor bonds are counted once. Both normal neighbors of every site lie off the selected layer, so \(d_{\rm out}\ge2\). The two outside planes of the time interval are distinct and nonadjacent for \(s\ge8\). Plaquettes with transverse direction in any of the three axes give exactly these bonds because their other links are identity.

One may take the cubic on the layer **average** instead, replacing its argument by \(X=M^{-1}\sum_y\operatorname{Re}U_y\). To see the obstruction for this choice, multiply the layer weight by \(\exp[\beta M(1-X)]\). In the numerator drop the nonnegative pair costs and use the remaining field at least \(\beta\), giving at most \((C\beta^{-3/2})^M\) for \(\beta\ge1\) by SEED71 §2. Restrict the denominator to all spins in the chord ball of radius \(\beta^{-1/2}\) around identity. The cost is \(O(M)\) there and the product Haar volume is at least \((c\beta^{-3/2})^M\). Hence
\[
 \Pr\{1-X>C_0/\beta+t\mid\mathcal H=\mathbf1\}
          \le e^{-\beta Mt}\quad(t\ge0),\qquad
 E[(1-X)^2\mid\mathcal H=\mathbf1]\le C/\beta^2 .
\]
Since \(|p|\le1\) on \([-1,1]\) and \(1-p(x)=(1-x)^2(2+x)/2\), the product of these layer-average cubics has conditional expectation at least \(1-C's/\beta^2\). For the individual-edge version one can instead pin all links outside just the \(e_r\) to identity. Then the same argument with one spin applies to each of the independent tilts of strength \(6\beta\).

Thus when \(\beta\ll s\ll\beta^2\) even the whole-layer conditional averaging method cannot supply uniform suppression for the bounded degree-three-per-layer class. In particular one may take \(s=\lfloor\beta^{3/2}\rfloor\). The conditional integrals are continuous in the pins and the marginal has full support, so the example persists to any slightly weakened bound on a positive-probability neighborhood at each cutoff. This says nothing about the probability of such a neighborhood along the return. The particular unframed cubics need not correlate with S in the unconditioned law.

There is a related caution about optimizing the test **after** seeing the hidden complement. Take the single edge per level and let \(A_r\) be its three-link companion through the inward transverse neighbor on the first outside plane. It is measurable in \(\mathcal H\), since the parallel edge shifted inward is in F. Use the polynomial \(p(U_{e_r}\cdot A_r)\) at each level with the directions selected at these pins. In the actual unconditional law the arguments are elementary real plaquette parts. SEED4 (6) and the same cubic identity give
\[
 E\left[1-\prod_r p(U_{e_r}\cdot A_r)\right]\le Cs/\beta^2
\]
by telescoping bounded factors. So even an average of pointwise optimal conditional norms for such cubics can be near one. These directions require hidden data. The test class of (1) permits coefficients depending only on \(Y_0\), and the visible sign projection there must precede integration over hidden variables.

### 6. The approximation target

For a real g obeying (1) with \(b\le as/10\), the actual signed pressure obeys
\[
  E m^2\le \tfrac12 E[m\Lambda]
      \le\tfrac12 e^{-as/4}E\|g\|_{\infty,\mathrm{layers}}
                         +\tfrac12 E|\Lambda-g| .                  \tag{5}
\]
Use \(\Lambda=2\operatorname{artanh}m\), \(|m|\le1\) and (2). Replacing the pressure target by m itself removes both factors \(1/2\) on the right. In particular for \(s/[(1+\beta)\log(s+\beta)]\to\infty\), a polynomial supremum in \(s,\beta\) and vanishing ordinary mean absolute approximation error would suffice for the bit. Terms of longitudinal degree below s cost exactly zero in the signed pairing regardless of the size of their integrable coefficients. Bounds from (4) can be combined by linearity if their weighted sum is paid.

## Not done / not checked

**GAP:** No approximation of the actual conditional log odds with the stated cost has been obtained. The angular bound in SEED71g controls one newly restored transverse link. It does not bound the total longitudinal degree of its history dependence. The unsigned chart information also remains open. All tests here concern the stated finite Wilson law, with cutoff first at each issued index followed by the prescribed outer returns. No gap follows.

## Resume here

Estimate the part of the signed pressure missed by the near-minimal degree range in (5). A useful expansion must pay the charged components that cross every longitudinal level and must keep their true signs.
