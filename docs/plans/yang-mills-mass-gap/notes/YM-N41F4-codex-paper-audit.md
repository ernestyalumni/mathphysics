# N41F4 total ancestor color — independent paper review

**REVIEW accept**, for the conditional representation-theoretic reductions at `8f6e5f794` and the direct central-product Haar projection at `3ac27a2f1`. Same-model-family independent paper calculation. No physical coefficient contraction ran for this review.

## 1. Coefficient covariance and the central magnetic position

Write the independent product Peter–Weyl ancestor entry functions as the column \(X(x)\) and the corresponding coefficient column as \(h(z)\), \(z=(g,Y)\). The actual common-frame kernel satisfies \(H(x,z)=X(x)^\mathsf T h(z)\). If \(X(sxs^{-1})=D(s)X(x)\), invariance of the kernel under the simultaneous conjugation gives
\[
 h(szs^{-1})=D(s)^{-\mathsf T}h(z).
\]
This equality of coefficients uses independence of the basis functions, not equality only after multiplying ancestor entries. Thus the coefficient columns transform contragrediently. For each pair moment, the actual joint law of the g,Y variables and any added common Haar rotation is invariant under simultaneous conjugation. This proves invariance of its pre-multiplication bilinear coefficient tensor. Changing the common rotation to \(srs^{-1}\), where applicable, is permitted by Haar. No Hermitian pair is introduced. Exchange of the two replicas also preserves the stated raw moments.

For total ordinary color R, put \(t=2R\) and use the E0 averaged symmetric basis with weights \(A=0,\ldots,t\). Its diagonal metric is \(g_A=1/\binom tA\). In the function-value representation the invariant singlet column for the opposite-weight pair is
\[
 I_A=(-1)^A\binom tA,\qquad (A,t-A).
\]
Its metric norm squared is \(\sum_A I_A^2 g_Ag_{t-A}=t+1\). Hence in the corresponding coefficient-dual convention the normalized invariant covector is
\[
 J_A=\frac{(-1)^A}{(t+1)\binom tA}.
\]
Indeed \(\sum_A I_AJ_A=1\). This explicitly verifies the ratio in (3)–(4):
\[
 \frac{\gamma_{R,A-R}}{\gamma_{R,0}}
   =(-1)^{A-R}\frac{\binom{2R}{R}}{\binom{2R}{A}}.
\]
One must take the actual metric normalization of the coupled basis or the equivalent dual map if the basis scale varies. Center magnetic weight is position \(A=R\), not position zero.

The coefficient-side Haar projection is the rank-one map \(J I^\mathsf T\) on the invariant channel (times identity on the multiplicity tensor). Its center-pair diagonal entry is \(J_R I_R=1/(2R+1)\). Hence multiplying each retained central pair by \(2R+1\) and then applying the invariant projection reconstructs the exact invariant pair tensor, proving (5). This projector diagonal is unchanged under a diagonal rescaling of the magnetic basis. The multiplication of ancestor functions is equivariant, so it commutes with the Haar projections in the pair and polynomial function spaces. The established invariant extraction may therefore be applied to the weighted central products directly, without generating the other magnetic rows. The multiplicity labels and coefficient-side normalization must remain intact.

As independent controls, for R=1 the central pair has positions (1,1), with projector diagonal 1/3. The pair of positions (0,0) has nonzero total magnetic weight and projects to zero. Also an antisymmetric pair of a weight-one and a weight-zero function has exactly zero product polynomial but is not invariant (its total weight is one). Thus scalar polynomial equality or invariance alone cannot justify the raw tensor invariance premise.

## 2. Independent dimension count

An independent direct count enumerates weights \(q-p\) of each original matrix entry \((n,p,q)\), including all n from zero to K. Convolve the resulting one-ancestor integer weight counts three times. If \(w_s\) is the resulting weight-s count, then \(m_R=w_R-w_{R+1}\), because each integral color has one copy of each magnetic weight in its range. This determines the multiplicities without using the intermediate-spin summation of (2).

The independent vectors and aggregate dimensions are

| K | \(m_R\), starting at R=0 | Original rows | Zero-weight rows | Pair square | Symmetric upper |
|---|---|---:|---:|---:|---:|
| 1 | 15,21,8,1 | 125 | 45 | 731 | 388 |
| 2 | 99,204,183,99,36,8,1 | 2744 | 630 | 96068 | 48349 |
| 3 | 421,1008,1164,960,603,303,120,36,8,1 | 27000 | 4624 | 3940980 | 1972802 |

Here original rows are \(\sum_R(2R+1)m_R\), zero-weight rows are \(w_0=\sum_R m_R\), and pair counts are \(\sum_Rm_R^2\) and \(\sum_Rm_R(m_R+1)/2\). These exactly match all proposed counts. Selecting original rows of total weight zero **before** open-H generation is valid because the exact local and total recouplings preserve the total magnetic grading. The complete transformation on the selected subspace is invertible onto the collection of central-weight color/multiplicity components.

The algebra does not show a proportional wall-time gain. A cap-one regression comparing both reconstruction forms (3) and (5) to the sealed 594 coefficients, with an explicit coefficient-dual mutation and center-position mutation, is the correct next finite control. A cap-two selected block capacity run and this paper review do not establish the full physical coefficient signs or a continuum mass bound.
