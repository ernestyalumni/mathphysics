# YM-R143 addendum. Commuting winding limits

## Result

If the three based spatial commutators and the three time-transport differences converge to zero in probability, the winding comparison improves from \(k/d^2\) to \(\max\{1,k/d\}\) in the lower limit.
For the fundamental representation of \(\mathrm{SU}(d)\), the resulting constant is \(d^2\).
This uses a common diagonal basis at each limiting commuting triple and requires no distributional hypothesis on the space of flat connections.
The constants concern a lower bound for finite-volume partition ratios along a sequence.

## Labels

**Conjectured under the program's truth standard.** This is a paper argument. No kernel verification of the addendum or human expert acceptance is claimed. The compactness step is qualitative.

## Evidence

### The six assumptions

Use the ordinary four-dimensional periodic Wilson law in a compact matrix group \(H\), at any sequence of nonnegative couplings and positive integer half periods \(m\). Write \(N=2m\),
\[
 X=Z_\beta(m,N,N,N),\qquad Y=Z_\beta(2m,N,N,N).
\]
All parameters except the group and representations may vary along the sequence. Fix a continuous unitary probe representation \(\rho\) of dimension \(d\), with a central element of \(H\) acting as a primitive scalar of order \(z\). The action and probe representations may coincide. For different representations require the center element to be central in the group defining the action, so the seam change of variables below applies.

Under the **long-box** law, take spatial windings \(U_1,U_2,U_3\) based at one vertex on the first time slice. Let \(V_i=C U'_i C^{-1}\) be the corresponding windings at time \(m\), brought back by the same temporal path \(C\) from that vertex. In the next formulas use their matrices in the probe representation. Set \(D(A,B)=\|A-B\|_{\mathrm F}/\sqrt d\). The only convergence assumptions are
\[
 D(U_iU_j,U_jU_i)\longrightarrow0 \quad (i<j),\qquad
 D(U_i,V_i)\longrightarrow0 \quad (1\le i\le3)                         \tag{A}
\]
in probability. By bi-invariance, the first three distances are the distances of the group commutators to the identity. No choice of limiting gauge or of a coupling between different regulators is required.

### Finite comparison

For clarity the required finite comparison is recalled here. Write \(dx\) for slice Haar and \(L=T^m\) for the \(m\)-step Wilson transfer. The projected one-step kernel is positive semidefinite at \(\beta\ge0\). Before the temporal average it is the product of the two half weights with one-link exponential Gram kernels, evaluated on one unrotated and one rotated slice. Simultaneous gauge invariance makes the temporal Haar average equal to averaging independent rotations of both arguments of the underlying Gram kernel. Powers under convolution preserve positivity. Thus \(|L(x,y)|^2\le L(x,x)L(y,y)\). The short-box first-slice law is \(L(x,x)\,dx/X\). The long-box law of the two slices is \(|L(x,y)|^2\,dx\,dy/Y\) by splitting the periodic integral into its two arcs. In particular \(X^2/Y\ge1\).

Index the \(k=z^3\) words by \(a\in\{0,\ldots,z-1\}^3\) and set
\[
 W_a(U)=U_1^{a_1}U_2^{a_2}U_3^{a_3},\qquad
 G(U)_{ab}=\frac1d\operatorname{tr}\big(W_a(U)^*W_b(U)\big).
\]
Changing one spatial seam on all time slices by the center element preserves every plaquette and product Haar. Its action multiplies the winding in that direction by the primitive phase. Hence the expectation of \(G\) under the short-box law is the identity. In particular the expected overlap of two independent short-box copies is \(k\). For
\[
 F(U,V)=\operatorname{tr}\big(G(U)G(V)\big)\ge0
\]
nonnegativity follows from the Gram factorization, and the common conjugation leaves the midpoint Gram matrix unchanged. Testing the two-point kernel inequality just given yields
\[
 \frac{X^2}{Y}\ge\frac1k\mathbf E_{\rm long} F(U,V).                  \tag{B}
\]
The longer derivation is in `YM-R143-winding-strip-obstruction.md`, equations (2) and (3). Neither a strip assumption nor a convergence theorem enters (B).

### Joint diagonalization and the rank

First consider a point of zero defect in (A). There \(V_i=U_i\), and the \(U_i\) commute. Since they are normal, choose a simultaneous orthonormal eigenbasis. Explicitly, diagonalize \(U_1\), then \(U_2\) on each invariant eigenspace of \(U_1\), then \(U_3\) on each resulting common eigenspace. All the restrictions remain unitary. This argument is pointwise and needs no measurable choice of bases nearby.

Let \(u_{ir}\) be the eigenvalue of \(U_i\) on eigenvector \(r\). In that basis all words are diagonal, so their normalized matrix columns reduce to the \(d\times k\) array
\[
 Q_{ra}=d^{-1/2}\prod_{i=1}^3 u_{ir}^{a_i}.
\]
Consequently \(G=Q^*Q\) has trace \(k\) and rank at most \(\min(d,k)\). If its nonzero eigenvalues are \(\lambda_1,\ldots,\lambda_s\), then
\[
 F(U,U)=\sum_{j=1}^s\lambda_j^2
       \ \ge\ \frac{(\sum_j\lambda_j)^2}{s}
       \ \ge\ \frac{k^2}{\min(d,k)}.                                 \tag{C}
\]
The ambient dimension \(d^2\) of vectorized matrices has disappeared because all columns lie in a *single* diagonal subspace.

A second computation expands the other Gram matrix. With \(p_z(w)=z^{-1}\sum_{a=0}^{z-1}w^a\),
\[
 \frac{F(U,U)}{k}
 =\frac1k\operatorname{tr}((QQ^*)^2)
 =\frac{k}{d^2}\sum_{r,s=1}^d\prod_{i=1}^3
       |p_z(u_{ir}\overline{u_{is}})|^2 .                              \tag{D}
\]
The \(d\) diagonal terms alone give \(k/d\). When \(z=d\) and \(H=\mathrm{SU}(d)\) in the fundamental representation, equality occurs in this pointwise test at \(U_2=U_3=I\), \(U_1=\lambda\operatorname{diag}(1,\omega,\ldots,\omega^{d-1})\), with \(\omega\) primitive of order \(d\) and \(\lambda^d=(-1)^{d-1}\). The determinant is one and every off-diagonal term vanishes. This example makes no assertion that the Wilson law concentrates there.

### Passing to the limit

On the fixed compact space \(\mathrm U(d)^6\) let \(h\) be the maximum of the six distances in (A). Both \(h\) and \(F\) are continuous. For each \(\eta>0\) there is \(b>0\) such that \(h\le b\) implies
\[
 F\ge k^2/\min(d,k)-\eta .
\]
Otherwise a sequence with defects tending to zero and a fixed shortfall has a converging subsequence contradicting (C). By the finite union bound, the long-box probability of \(h\le b\) tends to one. Use \(F\ge0\) on the complement, apply (B), then send \(\eta\) to zero. This gives
\[
 \boxed{\displaystyle \liminf\frac{X^2}{Y}\ge
             \max\{1,k/d\}.}                                          \tag{E}
\]
The probability estimate works unchanged along a common regulator filter. There is no convergence claim for the individual holonomies.

For \(d=z=2\) this gives 4. In fact (D) becomes \(4(1+\prod_{i=1}^3\cos^2\theta_i)\) for eigenvalues \(e^{\pm i\theta_i}\). The fundamental \(\mathrm{SU}(3)\) constant is 9. The respective lower limits for \(2\log X-\log Y\) are at least \(\log4\) and \(\log9\). In each case the six-percent upper strip is eventually impossible along any sequence satisfying (A).

### Noncyclic centers

A single scalar character on a finite center sees only its cyclic image. Counting the entire center in \(z\) can give an incorrect constant. For a finite central subgroup \(C_0\), choose finitely many continuous probe representations \(\rho_s\) with dimensions \(d_s\), each acting on \(C_0\) by a scalar character \(\chi_s\). Let \(\mathcal C\) be the subgroup of the character group generated by those characters. Assume (A) in every selected representation. It suffices that the same six group defects tend to the identity in probability in the group topology, by continuity.

For each \(\gamma\in\mathcal C\) choose integers \(r_s(\gamma)\) with \(\gamma=\prod_s\chi_s^{r_s(\gamma)}\). For \(a\in\mathcal C^3\), take the word
\[
 W_a(U)=\bigotimes_s
 \left(\rho_s(U_1)^{r_s(a_1)}
       \rho_s(U_2)^{r_s(a_2)}
       \rho_s(U_3)^{r_s(a_3)}\right).
\]
Here \(U_i\) denote the group holonomies. A twist by \(g\in C_0\) in direction \(i\) multiplies the whole word by \(a_i(g)\). Any two distinct labels are distinguished by some direction and some \(g\). The short-box cancellation therefore works with \(k=|\mathcal C|^3\). At zero defect, diagonalize the triple separately in each factor. The tensor product of these bases diagonalizes all the words in dimension \(D=\prod_s d_s\). Applying the same compactness proof on the finite product of the matrix spaces gives
\[
 \liminf X^2/Y\ge\max\{1,|\mathcal C|^3/D\}.
\]
For \(\mathrm{SU}(2)\times\mathrm{SU}(2)\) the two separate fundamental probes distinguish four central characters. The tensor construction has 64 labels and dimension 4, giving 16. A single sign character distinguishes only two phases.

### A sufficient price condition

For the same representation as the action, suppose every plaquette expectation on the long box is at most \(\varepsilon\) in Wilson price. The commutator is the boundary of the \(N\)-by-\(N\) spatial rectangle before periodic identification. Sliding one path across that rectangle uses \(N^2\) plaquettes, with repetitions allowed. The transported difference uses \(Nm\) plaquettes. The product inequality and the \(L^2\) triangle inequality give squared-distance expectations at most \(2N^4\varepsilon\) and \(2N^2m^2\varepsilon\), respectively. Hence \(m^4\varepsilon\to0\) suffices for (A). Any other argument showing the six convergences gives (E) directly.

## Not done / not checked

No convergence in (A) is deduced for a physical scaling trajectory. The compactness proof supplies no quantitative modulus at finite defects. The equality example checks only (C) and (D). The ratio itself might be strictly larger. This addendum proves no symmetry breaking, spectrum, continuum uniqueness or physical mass gap.

## Resume here

Check (A) through the price of the three full spatial rectangles and the three half-time rectangles. If using a different probe representation, establish convergence of its defects before applying the corresponding constant.
