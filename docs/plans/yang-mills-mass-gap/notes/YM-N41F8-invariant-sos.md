# N41F8 — General invariant sum-of-squares lift using the reduced product map

**Status.** A prospective alternate uniform certificate after F5r/F5d, for the known finite-cutoff signed moment polynomials. The formula is a specialization of standard sum-of-squares Gram feasibility. It uses F4's total-color center representation and the independently verified pure cap-one F7 product map. No numerical semidefinite search or physical sign is claimed here.

## 1. Positivity in the center-product coordinates

Let \(X_{R,\mu}(x)\) denote the exact total-center ancestor value functions of F4 (R is ordinary integer total color here, and the magnetic weight is zero). Write \(X_R\) for their multiplicity vector. Their componentwise conjugates are again in the same total-color, zero-weight subspace:

\[
 \overline{X_R}=J_R X_R .
\]

This follows either from the real structure on each irreducible integer color and the invariant weight-zero subspace, or directly by conjugating the original matrix functions and applying the exact F4 forward/inverse maps. The finite matrix J_R must be computed and checked in the actual coefficient convention, with \(J_R\overline{J_R}=I\). It is in general not safe to replace it by an identity matrix or by the singlet pairing of the value-side metric.

For any Hermitian positive semidefinite matrix \(Q_R\) of size \(m_R\), define the invariant polynomial

\[
 \mathcal P_{\{Q_R\}}(x)=
 \sum_R(2R+1)\int_{SU(2)}
   X_R(sxs^{-1})^* Q_R X_R(sxs^{-1})\,ds .                \tag{1}
\]

Each integrand is nonnegative; consequently (1) is nonnegative on the entire product group. Inserting the exact conjugate map, its bilinear center-pair coefficients before Haar projection are the entries of \(J_R^T Q_R\). Indeed \((\overline X)^T=X^T J_R^T\), so transpose, not adjoint, is the appropriate matrix in this expression. The F7 sparse reduced product map already includes the dimension \(2R+1\) and the final invariant projection. Thus it maps these coefficients directly to the invariant Fourier vector of (1). No full raw pair matrix or stereographic chart expansion is required for a Gram certificate.

Conversely, take a positive semidefinite full Gram form on the original matrix-function space and the invariant polynomial it represents. Averaging the Gram over common conjugation preserves positivity and this polynomial. In a unitary total-color basis Schur's lemma reduces it to a direct sum \(I_{2R+1}\otimes Q_R'\) with \(Q_R'\succeq0\). Haar projection of any one center component of that block, multiplied by \(2R+1\), equals the entire block contribution. In a rational nonorthonormal total-color convention one changes basis by the verified metric and adjusts the multiplicity forms accordingly (positive congruence). Hence (1) parametrizes the invariant full-degree PSD Gram class when all Hermitian multiplicity matrices are allowed, with correct metrics. Restricting to real rational symmetric matrices is a potentially smaller candidate class, and a failed search there is not a class obstruction. With complex Hermitian matrices the independent real variable counts are \(\sum_Rm_R^2\); with the real symmetric restriction they are \(\sum_Rm_R(m_R+1)/2\).

The rational representation-label dimension identities of F5 are special null polynomials in this larger affine Gram problem. A dual witness against the diagonal-shift class F5d does not obstruct the general representation (1).

## 2. Exact polynomial equality and rational certificates

For a target directed signed lower polynomial, independently compute its exact invariant Fourier vector \(p\). For any choice of Hermitian coefficients, (1) defines a rational-linear map \(L\) to the real/imaginary components of the Fourier coefficient table. In cap one it can be built using the established 731 logical ordered center-product columns (with 99 output keys) and verified conjugation maps. Real and imaginary components are treated separately, imposing the Hermitian symmetry constraints in the parameter basis. In cap two the number of ordered center pairs is 96,068, and the output space has 1359 invariant keys. These are structural dimensions, not observed solver performance.

A rigorous certificate consists of exact rational matrices with

\[
 L(q)=p,\qquad Q_R\succeq0\quad\hbox{for every }R.
\]

A numerical optimization program may search for a candidate (one possible objective is a common lower eigenvalue margin) but is not a proof. Fix exact independent pivot rows and columns of L; first check p is in its image. If a numerical candidate exists with strict positive-definite margin, round only the free coordinates to exact rationals, then solve the independent equality system for the pivot coordinates exactly. This produces a rational point of the required affine space. Continuity in finite dimension means sufficiently accurate rounding of a strictly feasible solution preserves positivity. Check all polynomial coefficient equalities and the strict positivity of every corrected Hermitian block by a directed rational congruence, or for complex Hermitian Q by the equivalent real block matrix with diagonal Re Q and off-diagonals minus/plus Im Q. Strict feasibility is a sufficient mechanism for a finite exact certificate; difficulties with singular PSD faces are not a rejection of polynomial positivity.

For cap-one calibration, use the five known-positive hybrid lower polynomials and the two previously verified rational negative witnesses, with exactly the same finite coefficient-error allocation as the Bernstein calculation. Check the linear mean square, orientation-odd invariant terms and coefficient-side conjugation against independent F2 and F7 tables. A second verifier must independently reconstruct L and p, and check rational matrix positivity, including a mutation of the conjugation map. The existing strict Bernstein proof has no dependency on the success of this Gram search. A known-positive signed polynomial may fail to admit a Gram within this degree. Higher algebraic degree introduces additional functions and a different cone.

The method is a possible independent route for a subset of the cap-two signs, after the true uniform coefficient arrays and their directed rounding/tail errors are available. The full higher-spin and physical-scale conclusions continue to require their separate estimates.

