# YM-R448. Local tensor constraints for the 64-twist Fourier coefficients

## Scope

For fundamental Wilson \(SU(2)\) on an indexed periodic four-dimensional product lattice, the 64-twist average is a single contraction with a binary face field and one parity check per cube. A second character-expansion representation uses one binary variable per dual link. Each signed Fourier numerator has the same local tensors as the average, with a prescribed binary plaquette offset. These formulas give two concrete ways to supply the input observables in YM-R447. They leave the relative contraction error and the physical-scale seed to be established.

Review status: author derivation, pending a different model family's source review. The finite \(\mathbb Z_2\) identity below is the normalized periodic version of Wegner duality, used as a control.

## Definitions and two representations

Write \(N=\prod_{\mu=0}^3L_\mu\), use normalized Haar on links, and take all cellular chain groups and cochain groups in this note over \(\mathbb F_2\). Use indexed cells even when an axis has length one. Write \(\delta\) for coboundary and \(\partial\) for boundary. Let \(Z[\alpha]\) use the face factor \(w((-1)^{\alpha_p}U_p)\) with \(w(U)=\exp(\beta\operatorname{Tr}(U)/2)\). An exact face cochain can be removed by changing the signs of the link integration variables. Thus \(Z[\alpha]\) depends only on the class of the cocycle \(\alpha\) in \(H^2\). The 64 stacks in YM-R447 are representatives, dual under evaluation to the six coordinate two-tori.

For a homology class \(h\in H_2\), choose a cellular two-cycle \(p_h\) representing it. Define
\[
 F_h=\frac1{64}\sum_{\alpha\ {\rm classes}} (-1)^{\langle\alpha,p_h\rangle}Z[\alpha],\qquad
 \bar Z=F_0,\qquad r_h=F_h/F_0.
\]
The first representation is
\[
 F_h=2^{-(3N+3)}
 \sum_{\alpha\in C^2}
 \left(\prod_{\sigma\in C_3\ {\rm cells}}\mathbf 1_{(\delta\alpha)_\sigma=0}\right)
 (-1)^{\langle\alpha,p_h\rangle}
 \int \prod_{p} w((-1)^{\alpha_p}U_p)\,dU.
 \tag{1}
\]
Indeed, the cellular four-torus has \(b_1=4,\ b_2=6\), and \(\operatorname{rank}\delta_0=N-1\). Therefore \(\dim\ker\delta_1=N+3\), \(\dim\operatorname{im}\delta_1=3N-3\), and \(\dim\ker\delta_2=3N+3\). Every class receives the same weight. The average in (1) has nonnegative integrand and local constraints. When \(h\ne0\), the sign is a product over the chosen two-cycle. The underlying equality to a center-constrained \(SO(3)\) formulation was already used by de Forcrand and Jahn, *Comparison of SO(3) and SU(2) Lattice Gauge Theory*, arXiv:hep-lat/0211004, Section 2.1, equations (8)–(13).

For the second representation, expand each Wilson face in characters with coefficients \(w_i\) and twice-spin \(i\ge0\). Write
\[
 W(\mathbf i)=\left(\prod_{p} w_{i_p}\right)\int\prod_p \chi_{i_p/2}(U_p)\,dU,\qquad
 p(\mathbf i)=\sum_p (i_p\bmod 2)p .
\]
Absolute uniform convergence on any fixed finite lattice follows from the factorial decay of the Wilson coefficients and \(|\chi_{i/2}|\le i+1\). A center sign change at a link shows \(W(\mathbf i)=0\) unless \(\partial p(\mathbf i)=0\), including when repeated incidences cancel. Character orthogonality on the six twist bits then gives
\[
 F_h=\sum_{\mathbf i:\,[p(\mathbf i)]=h} W(\mathbf i)
     =2^{-(N+3)}\sum_{c\in C_3}\sum_{\mathbf i}
             W(\mathbf i)\prod_p
             \mathbf 1_{(i_p\bmod2)=(p_h+\partial c)_p}.
 \tag{2}
\]
In the first sum, cycle support is understood, or equivalently retained by the vanishing of the other weights. The second sum uses that a solvable system \(\partial c=p(\mathbf i)+p_h\) has exactly \(2^{N+3}\) solutions. Here \(\dim\ker\partial_3=(N-1)+b_3=N+3\). By duality \(c\) is a dual link field and each indicated constraint is a dual plaquette coboundary with offset \(p_h^*\). The tensors on the non-Abelian links keep their magnetic indices or intertwiners unchanged. Neither (2) nor positivity of the Wilson transfer warrants an assumption that every individually integrated spin-foam weight is nonnegative.

The ordinary partition function uses the same character sum without the homology projection. Thus (1) or (2) and the ordinary contraction suffice for the coarser YM-R447 initialization by \(R=Z[0]/F_0-1\). The 63 other values may also be computed with (2) if that loses too much accuracy. A single local representation does not bound its bond dimension after blocking or prove a useful contraction cost at weak coupling.

## Exact Abelian normalization control

Use the action \(w(u)=c_0+c_1u\) on \(\mathbb Z_2\) with normalized counting Haar. The electric character expansion gives \(W(\mathbf i)=c_0^{6N-|p|}c_1^{|p|}\) on binary cycle support. Denote the normalized dual partition with a background face cochain \(\eta\) by \(Z^*_\eta(a_0,a_1)\); its actual two face weights are \(a_0\pm a_1\). Equation (2) is exactly
\[
 F_h(c_0,c_1)=2^{-(3N+3)}
 Z^*_{p_h^*}(c_0+c_1,c_0-c_1).
 \tag{3}
\]
To check the factor, the right action assigns weights \(2c_0\) and \(2c_1\). Its link average is \(2^{-4N}\), while (2) assigns \(2^{-(N+3)}\) to its binary cube sum. The normalizations also give \(F_0(c_0,0)=c_0^{6N}\) and \(F_h(c_0,0)=0\) for \(h\ne0\). A coordinate loop plane \(ij\) in the original lattice maps to the seam for the complementary pair in the dual. The natural half-cell translation shifts its seam location and leaves the partition invariant. The sum of the mapped stacks represents the sum of the original homology bits. This is the four-dimensional asymmetry test for the permutation of the six bits.

Reference for the established dual-lattice interpretation and finite periodic topological sectors: F. J. Wegner, *Duality in Generalized Ising Models*, arXiv:1411.5815, Sections 5–6.

## Open work

Verify the factors in (1)–(3) on length-one and mixed-size boxes, and quantify how much the two-observable initialization loses compared with resolving all six modes. For \(SU(2)\), compare a separately controlled representation cutoff and a contraction bound with the same finite-volume seed threshold. Critical, infinite-volume and spatial continuum estimates are additional problems.
