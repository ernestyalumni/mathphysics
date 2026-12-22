# N41F4 — Total ancestor color compression before quadratic contraction

**Status.** Paper reduction and prospective implementation design. Dependencies: the equivariant common-frame corner kernel N41, E2c color-metric discussion 8b3489204, the open-ancestor coefficient construction 414e62633, F1 exact basis conversion c3ef9d3c1, and the F2 direct cap-one all-coefficient regression 327cf60c. Standard tensor product, Schur and Clebsch--Gordan facts are used here. Closed-index elimination in gauge tensor networks was developed in the spin-foam literature and in Yosprakob, PTEP 2024 073B05, DOI 10.1093/ptep/ptae091. The present reduction concerns the particular open-ancestor quadratic row-moment coefficient tensors. No cap-two uniform coefficient or sign calculation has been performed.

## 1. Invariance of the coefficient tensor before evaluating ancestors

At integer rim cutoff K, let

\[
 \mathcal A_K=\bigotimes_{i=1}^3
       \bigoplus_{n=0}^K \operatorname{End}(V_{n/2}).
\]

Identify the scalar functions of the three ancestor quaternions x with matrix coefficient basis vectors in the dual of \(\mathcal A_K\). This uses exactly the original three ancestor matrix labels, including the representation n. The dimension is \(N_K=(\sum_{n=0}^K(n+1)^2)^3\). These functions are linearly independent on the product Haar space by Peter--Weyl orthogonality, including n=0.

The corner kernel \(H_K(x,g,Y)\) is the integral over its two nonshared radial frames of the product of three rim characters, with the shared g retained. For any \(s\in SU(2)\), simultaneous proper conjugation of x, g and all Y leaves the value unchanged. To verify this, conjugate the two nonshared frames by s inside their central laws. The individual rim arguments are then conjugated, and each character is central. This works for the exact finite spin polynomial, even when algebraic coefficient grids are regarded as signed measures instead of positive laws. In particular when H is expanded as

\[
 H_K(x,g,Y)=\sum_I X_I(x)h_I(g,Y)
\]

with linearly independent X_I, the coefficient vector h transforms contragrediently to the X_I under simultaneous conjugation of g and Y. This last assertion uses linear independence in the three ancestor arguments. Invariance of the **evaluated quadratic polynomial alone** would not imply invariance of a raw pair coefficient tensor, because multiplication of ancestor polynomials has a kernel.

The five unnormalized raw moments Z,U,V,U0,V0 are bilinear in H, with their prescribed independent or common variables. All their pair-coefficient tensors lie in the invariant subspace

\[
 (\mathcal A_K\otimes\mathcal A_K)^{SU(2)}.             \tag{1}
\]

Indeed the joint laws of the frame and output samples are invariant under common conjugation. The added common Haar rotation r for U0,V0 is replaced by \(srs^{-1}\) in the change of variables, preserving the exact shared rotation. The above equivariance of h then proves (1) before multiplication of the ancestor functions. The moment M similarly uses an invariant linear coefficient. The algebra involves bilinear coefficient pairs, with no extra complex conjugation introduced. Z,U,V are symmetric by exchange of the copies. The same symmetry holds for U0,V0 by exchanging the copies and substituting \(Y\mapsto rYr^{-1}\), \(r\mapsto r^{-1}\) in the corresponding integral; the central product magnetic law is invariant. It is permissible to ignore the symmetry for a first implementation.

## 2. A single zero magnetic weight per total color

Use ordinary integer color spins \(r_i,R\) in this note, not their twice-spin labels. Under conjugation,

\[
 \bigoplus_{n=0}^K \operatorname{End}(V_{n/2})
  \cong \bigoplus_{r=0}^K V_r\otimes \mathbb C^{K+1-r}.
\]

The multiplicity is the number of n in r,...,K. Couple the three local colors through an intermediate ordinary angular momentum \(\ell\), then to total color R. Thus

\[
 \mathcal A_K\cong\bigoplus_{R=0}^{3K}V_R\otimes\mathbb C^{m_R},
\]
\[
 m_R=\sum_{\substack{0\le r_1,r_2,r_3\le K\\
       |r_1-r_2|\le\ell\le r_1+r_2\\
       |\ell-r_3|\le R\le\ell+r_3}}
       \prod_{i=1}^3(K+1-r_i).                         \tag{2}
\]

The label \(\mu=1,\ldots,m_R\) retains all three original n labels, all three r labels, and the intermediate \(\ell\). Choose a definite exact color-forward and coefficient-dual convention at each coupling. Under common conjugation the paired coefficients in (1) satisfy

\[
 C_{R,m,\mu;\,S,m',\nu}=0\quad(R\ne S\text{ or }m'\ne-m),
\]
\[
 C_{R,m,\mu;\,R,-m,\nu}=\gamma_{R,m} B_{R,\mu\nu}.     \tag{3}
\]

Here \(\gamma_{R,m}\) is the known invariant singlet coefficient in the **coefficient** representation. In an orthonormal Wigner basis it is proportional to \((-1)^{R-m}\). For a nonorthonormal rational E0 convention the coefficient-dual metric, rather than the function-value metric, supplies the weights; the overall factor can be fixed by a specific invariant-vector normalization. Equation (3) follows from Schur's lemma: the invariant in \(V_R\otimes V_S\) is zero unless R=S, and is one-dimensional then. All these colors are integer, so the magnetic weight m=0 exists and its singlet coefficient is nonzero. For clarity, in a twice-spin/position notation total label 2R has positions A=0,...,2R, and m=0 corresponds to **position A=R**. Therefore

\[
 B_{R,\mu\nu}=\frac{C_{R,0,\mu;\,R,0,\nu}}{\gamma_{R,0}}.       \tag{4}
\]

Only the center magnetic weight of each total color need be generated and paired. One does not approximate the other weights by the central one; (3) reconstructs their exact invariant metric factors. The invariant linear moment M has only total R=0, with its multiplicity preserved.

## 3. Exact dimension and potential workload reductions

Equation (2) gives the following exact combinatorial sizes, before further zero or symmetry exploitation.

| K | Original rows N_K | Central-weight rows \(\sum_R m_R\) | Same-color entries \(\sum_R m_R^2\) | Symmetric upper-triangle entries |
|---:|---:|---:|---:|---:|
| 1 | 125 | 45 | 731 | 388 |
| 2 | 2744 | 630 | 96068 | 48349 |
| 3 | 27000 | 4624 | 3940980 | 1972802 |

For K=1, m_R=(15,21,8,1). For K=2, m_R=(99,204,183,99,36,8,1). For K=3, m_R=(421,1008,1164,960,603,303,120,36,8,1). These counts can be checked by the independent identity \(\sum_R (2R+1)m_R=N_K\). The cap-two full square would have 7,529,536 entries per raw pair matrix; the reduced same-color full square has 96,068, a factor above 78. This compares representation-index counts only. No proportional runtime improvement has yet been measured. The recoupling transforms and support sizes retain their own costs.

The center-weight subspace can be selected before generating open H. In one rim the matrix coefficient with row p and column q has ordinary conjugation weight q-p (up to the common convention sign). Its weight multiplicity at k is \(\sum_{n=|k|}^K(n+1-|k|)\), so the number of original three-rim ancestor rows with total weight zero is the constant Laurent coefficient
\[
 [z^0]\left(\sum_{k=-K}^K
       \frac{(K-|k|+1)(K-|k|+2)}{2}\,z^k\right)^3
     =\sum_Rm_R .
\]
Equality follows because every integer total color contributes exactly one zero-weight basis vector per multiplicity. This is a second way to verify 45,630,4624. The color change of basis restricts to an invertible map on this subspace. Consequently the 630 original weight-zero rows at cap two suffice for the proposed invariant reconstruction, if the exact map and (1) are retained. For the original open-H generator these are simply a deterministic row-selection rule; do not discard terms solely on the grounds of an evaluated scalar polynomial identity.

For a CUDA implementation, first transform open-H ancestor rows by the complete coefficient-dual map for the three local colors and the total-color coupling. Process only the terms feeding m=0, using magnetic-weight addition to reject the others. Keep output-chord and shared-frame functions of each surviving row unchanged. The ordinary pair contraction then needs only the multiplicity square for each common total R. PH's independent output projection commutes with this linear ancestor transformation. The five raw matrices can be contracted by the already validated modular axis operations restricted to these rows, with independently certified denominators/numerator bounds and admissible primes. Apply the invariant metric reconstruction (3) before or within the product of ancestor matrix coefficients and final singlet map. The resulting invariant Fourier coefficient list remains the same length as in F2; no intermediate full N_K-by-N_K matrix is necessary.

## 4. Direct projection of the central-weight products

One can avoid even the explicit reconstruction (3) in the product-to-singlet map. Let \(\mathscr P\) Haar-average the common conjugation action on the coefficient tensor. In an orthonormal magnetic basis the projector onto the singlet in \(V_R\otimes V_R\) is the rank-one projector with normalized vector \((2R+1)^{-1/2}\sum_m(-1)^{R-m}e_m\otimes e_{-m}\). Hence its matrix entry at the pair \((0,0)\) of ordinary magnetic weights is exactly \(1/(2R+1)\). This entry is unchanged by the diagonal rescalings to rational magnetic bases (each weight space of one irreducible is one-dimensional); it is also independent of the choice of singlet normalization. The projection acts as identity on the multiplicity tensor. Thus the invariant coefficient tensor is precisely

\[
 C=\mathscr P\left[\sum_{R,\mu,\nu}
   (2R+1) C_{R,0,\mu;R,0,\nu}\,
      e_{R,0,\mu}\otimes e_{R,0,\nu}\right].             \tag{5}
\]

The multiplication of the corresponding ancestor functions into a quadratic polynomial is equivariant under common conjugation. It commutes with their respective Haar-invariant projections. If \(X_{R,0,\mu}\) are the exact center-weight ancestor functions, therefore the desired invariant row moment polynomial is obtained by taking its existing product-and-singlet extraction on

\[
 \sum_{R,\mu,\nu}(2R+1) C_{R,0,\mu;R,0,\nu}
             X_{R,0,\mu}(x) X_{R,0,\nu}(x),
\]
with no reconstruction of the other magnetic pairs. The factor \(2R+1\) is essential. For example, in a spin-one Cartesian basis the conjugation average of a single component square is one third of the invariant sum of squares. This is an exact consequence of the full Haar projection, which must still be implemented with the correct coefficient-side dual. It does not justify using a Euclidean metric in the nonorthonormal rational basis.

A useful regression is to compute the same polynomial independently by (3) and (5) at cap one, then compare with the old F2 coefficients. This also checks the diagonal entry of the coefficient-side Haar projector directly. The same formula can be used to build a sparse linear map from the reduced same-color pair entries to the complete list of invariant Fourier coefficients.

## 5. Prospective regression gates

Before any physical higher-cap use, independently derive the exact total-color transformation and its dual from the previously checked E0 binomial maps. Verify complete representation dimensions by (2) and direct enumeration of irreducible tensor dimensions, the nonzero central singlet component, and the finite invariant coefficients after conjugating a noncentral test rotation. Use both an invariant pair fixture and a noninvariant coefficient with a vanishing evaluated polynomial (for example an antisymmetric tensor), to distinguish the stronger statement (1) from mere evaluated polynomial invariance. Mutating the coefficient metric or treating position A=0 as magnetic zero must change a chosen control.

Then at the already solved K=1 physical grid, compare the complete reduced coefficient matrix reconstruction to the old full-coefficient pair calculation, and compare all 594 final Fourier/converted polynomial fields and prior orientation and highest-pair controls against the sealed F2 result. At K=2, first test the new row support/transform on frozen capacity fixtures before acquiring the six full uniform raw moment polynomials. These prospective tests are separate from the registered current open-H block capacity study; they require new source/decision freezes and an independent reader. The exact all-ancestor moment sign, omission of higher spins and the native physical-scale gap remain separate goals.


## 6. Exact rational torus projection control for the restricted export

To independently check an exported sum of only zero-total-weight original ancestor rows, let \(f(\theta)\) denote the complete fixed-ancestor H (or PH) coefficient array at ancestors conjugated by a diagonal SU(2) element, while leaving g and output coefficient indices fixed. Use \(\theta\) as the corresponding ordinary conjugation angle. Since every K-truncated original ancestor coefficient has ordinary weight of modulus at most K, each component is a Laurent polynomial in \(e^{i\theta}\) with exponents from \(-3K\) to \(3K\). The desired evaluation of the restricted open-row array is exactly its weight-zero component. The full fixed-ancestor exporter can supply the values even though it does not expose the open rows.

Put \(D=3K\). Choose \(D+1\) distinct rational unit-quaternion diagonal rotations with distinct rational ordinary cosines \(c_j=\cos\theta_j\); for example choose distinct nonnegative rational tangent-half-angle parameters in a sufficiently short interval for the original SU(2) phase, including identity. Their cosines and sines, and those of the ordinary doubled angles, are rational. Form the symmetric value \(g(c_j)=(f(\theta_j)+f(-\theta_j))/2\). It is the evaluation of a degree-at-most-D polynomial \(g(c)\), since the symmetric Fourier modes are \(\cos(k\theta)=T_k(c)\), the Chebyshev polynomials.

Let \(\ell_j(c)\) be the rational Lagrange basis at the \(c_j\), and define

\[
 \omega_j=\sum_{a=0}^{\lfloor D/2\rfloor}
       [c^{2a}]\ell_j(c)\,\binom{2a}{a}/4^a .
\]

These exact rational weights integrate every polynomial of degree at most D against the arcsine law of \(\cos\theta\) for uniform \(\theta\). Therefore the weight-zero coefficient array is exactly

\[
 \sum_{j=0}^{D}\omega_j\,\frac{f(\theta_j)+f(-\theta_j)}2 .
\]

The node at identity needs only one evaluation. The weights need not be positive; this is an exact coefficient-selection identity, not a substitute probability distribution. At cap two this requires thirteen ordinary fixed-ancestor evaluations from a complete independent block exporter. Every included quaternion and weight can be frozen exactly before data. Check the identity first on monomial Fourier fixtures and the already independently verified open-block tables. The arithmetic combination can then validate additional selected cap-two zero-row blocks without asking the independent exporter to retain the full ancestor row labels. This alone does not certify every individual open coefficient or a uniform signed inequality.

