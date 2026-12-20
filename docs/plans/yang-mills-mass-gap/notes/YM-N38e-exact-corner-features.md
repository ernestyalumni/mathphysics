# YM-N38e. Exact quaternion coefficients and complete degree-two corner Gram

## Result

The three-face open SU(2) corner's 47 electric states have a basis of real polynomials with 1,838 nonzero integer monomials in total. The accompanying files contain every coefficient, exact Haar norm, 3,384 upper-triangular magnetic Gram entries at spatial beta 0, 1/10 and 1/2, and six transfer traces. The calculation uses temporal Taylor degree two and spatial half-weight degree one. It defines a reusable input for a cubature or GPU contraction.

## Labels

Derived formula and exact CPU verification. The independent rank and conditional-row review recorded in YM-N38d covers the 47-state count. Cross-family verification of this coefficient construction and its Gram is a separate check.

## Evidence

The three edge paths on the outer triangle join vertices 1 to 2, 1 to 3, and 2 to 3. Their group matrices in the tree gauge of N35B are the inverses of q1, q2, q3 respectively. The three radial matrices are identities. Path order is 01,02,03,12,13,23. A six-digit label in lexicographic order gives the six twice-spins n in {0,1,2}. The label determines the electric coefficient C_s, the product of nine link eigenvalues given in YM-N38. Each outer path carries two equal link labels.

**Invariant tensor.** Realize the spin n/2 space as the symmetric subspace of n fundamental two-dimensional slots. The dimensions are n+1. At a vertex place (n_a+n_b-n_c)/2 copies of the alternating tensor epsilon between each ordered pair of paths a<b, with epsilon_01=1. Allocate the slots consecutively in lexicographic pair order. The trivalent rules guarantee nonnegative counts and consume every slot. Symmetrize slots within each path. This tensor is nonzero: when evaluated on the symmetric powers of three spinors, its polynomial is a product of powers of their pairwise determinants, which does not vanish identically. It spans the unique local singlet. Denote its squared norm by v_s at that vertex; it depends on all three local labels.

On an oriented edge use the fundamental propagator g epsilon for each slot, transforming as a two-index tensor under its endpoint gauges. It preserves norm. Symmetrization commutes with the tensor power of g epsilon, and the two equal symmetric projectors on an edge combine to one since the projector is idempotent. A label-two edge therefore needs just the average of its straight and crossed slot connections. Write m for the number of such edges and sum over all 2^m switch settings.

For one switch setting the strand diagram is a disjoint union of cycles. Traversing an edge backward replaces g epsilon by its transpose, -g^{-1} epsilon; this follows from g epsilon g^T=epsilon. Traversing a vertex pair backward replaces epsilon by -epsilon. The two consecutive epsilon matrices per edge and vertex contribute -I. Each cycle is consequently a signed fundamental character of a word in the path matrices and their inverses. An empty group word on a nonempty cycle evaluates to two. The totally empty diagram evaluates to one. This gives the exact sign convention used by features.py. Quaternion multiplication expands Re tr in integer monomials (the fundamental trace itself is twice the scalar component). The integer sum before division by 2^m has a signed coefficient gcd G, chosen so the first coefficient of the quotient is positive. The exported raw feature F_s equals this sum divided by G, a primitive integer polynomial. Each chord appears homogeneously with degree equal to its own twice-spin. The homogeneous form is kept even on the unit sphere.

**Independent normalization inside the primary calculation.** On a vertex with unsymmetrized epsilon tensor B and orthogonal symmetrizer P, compute ||PB||²=<B,PB> by summing binary magnetic indices and the at most eight local slot permutations. This calculation uses no quaternion-polynomial coefficients. Integrate the contracted normalized-group matrices on the six independent reduced paths before fixing the gauge. Schur orthogonality gives 1/(n_e+1) per path and leaves the squared norms of the vertex tensors. Thus the primitive raw norm is

    N_s = (2^m/G)^2 product_vertices v_s / product_paths (n_e+1).

For example the last state, 222222, has N_s=4/9, while 000111 has N_s=1/4. Distinct labels are orthogonal because at least one path carries inequivalent irreducibles. In the primitive convention the normalized electric kernel is exactly sum_s (C_s/N_s) F_s(x)F_s(y). Its positive magnetic transfer has features h F_s and the same coefficients. When using the raw Gram, failing to divide by N_s changes the operator.

**Exact contraction.** For one chord enumerate the 15 exponent vectors of total degree at most two in its four coordinates. For m=x+y, weight h_one=A+Bq_0, and raw moments H_k=integral q^k, form

    W_xy = A² H_m + 2AB H_(m+e0) + B² H_(m+2e0).

Odd moments vanish. For even m use the product of odd integers below each exponent divided by 4·6·...·(2+|m|), with both empty products one. This is exact through the required degree six. A common integer denominator exists for W at each registered coupling. Apply its sparse integer numerator consecutively along the three chord axes to one raw feature, then take the coefficient dot product against every other raw feature. Dividing by the cubed common denominator gives S_ij. This operation represents a Kronecker product of three 15 by 15 matrices and requires no dense cubature grid. Contraction after including each diagonal C_s/N_s gives the traces of hDh and its square.

**Controls.** At Haar the complete Gram equals the separate diagonal norm calculation. Both positive couplings pass strict S-S0>0 and (1+beta)^6 S0-S>0 by exact fraction-free leading principal minors. Strict positivity follows analytically since equality would force a nonzero continuous polynomial to be supported on the null set where h is extremal. Computing both triangles independently also verifies symmetry. At all three couplings the scaled fundamental 8 by 8 block agrees with the previously independently reduced N35D fixtures. The 7 by 7 vacuum and single-face block agrees with N38's separate spin-character fusion formula. Scale and sign for these comparisons come from the raw identity-field value divided by the character dimension. All six traces are positive, with both Haar traces exactly one.

In ledger/evidence/YM-N38e run python3 -B features.py and python3 -B gram.py. The second command reads the N35D exact control from the source repository via git show. Registration a38882aab and both sources 94d18b5a9 preceded acquisition. The exported fixture bd986b8d4 comprises 112121 bytes. The exponent field in features.csv is a twelve-character string, including leading zeroes. The six-character labels in states.csv also include leading zeroes. The 47-state transfer coefficient for state i is C_i divided by the positive norm2 field. The primitive coefficients are all real; a zero imaginary column is present for the common N39 interchange format. Gram rows are upper-triangular in state indices i<=j; the beta field is an exact rational string.

## Unchecked

A replay using the shared coefficient table checks magnetic integration and leaves the primary construction to a separate audit. A direct feature check can place rational unit quaternions such as signed permutations of (1,2,2,4)/5 on the three chords; these generate nonscalar matrix and orientation tests. Build Sym^n(g epsilon) on symmetric two-slot matrices, contract the four binary vertex tensors directly, and compare primitive-scaled values, including signs across multiple points. No claim of an ordinary-Wilson angle follows from these polynomial Gram entries alone.
