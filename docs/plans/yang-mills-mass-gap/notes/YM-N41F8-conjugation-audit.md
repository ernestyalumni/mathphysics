# N41F8 independent audit — exact total-center reality and a bounded affine-Gram test

## Result

**Accept and sharpen** the invariant Gram lift at a87adfc4d. In the
specific rational E0/F4 value basis, the conjugate map is exactly
\((-1)^R I\) on the multiplicity space at ordinary total color \(R\).
It is unnecessary to admit imaginary off-diagonal Gram coefficients:
their contribution cancels pointwise and the real part of a Hermitian
positive semidefinite Gram is positive semidefinite. Thus the 388 real
symmetric cap-one parameters describe the entire invariant full-degree
PSD Gram class, not merely a smaller candidate subclass in this
convention. Exact verification of the existing cap-one F4 map confirms
all predicted signs. A bounded feasibility design using the F7
projection is supplied; no physical array or numerical solver was
used for that design.

## Labels

Independent same-family source review, with the new general conjugation
derivation **conjectured** pending cross-family review. The cap-one map
check is **recomputed** in this exact independent reader, against the
previously independently reproduced pure algebra F4 maps. Source
claims for E0's rational recoupling convention, F4 Sections 2–4 and
F7's exact product map registration. F8 is a specialization of
standard invariant Gram averaging and affine sum-of-squares feasibility.

## Evidence

### 1. E0 conjugation reversal in the exact value convention

Use twice-spin labels throughout this derivation (so the center of
even total label T is position A=T/2). The raw monomial-basis matrix
elements on SU(2) have
\[
 \overline{D^n_{ij}}=(-1)^{i+j}D^n_{n-i,n-j}.
\]
Indeed coefficient conjugation of the fundamental matrix is a
constant signed index reversal; its symmetric power acts on the
unnormalized monomial vectors by the same signed reversals. The
monomial-basis norm is \(g_{n,i}=1/\binom n i\), symmetric under
\(i\mapsto n-i\).

For the E0 rational embedding of a coupled twice-spin r into n,m,
write \(k=(n+m-r)/2\) and \(C_{r,a}(i,j)\) for the coefficient of
position (i,j) in its a-th column. The exact highest vector is
\[
 (X_0Y_1-X_1Y_0)^k X_0^{n-k}Y_0^{m-k}.
\]
Simultaneously exchange subscripts 0 and 1. The determinant factor
gains \((-1)^k\), and the remaining factors become the lowest
monomial. The normalization of the lowering ladder used in the
actual source gives exactly that lowest monomial times the same
determinant: the common lowering operator annihilates the determinant,
and its r applications on the residual monomial give r! times
the lowest monomial, divided by r! in the column convention.
Reflection interchanges raising and lowering, whose normalized
coefficients in this symmetric-power basis are interchanged under
position reversal. Hence for every magnetic position
\[
 C_{r,a}(i,j)=(-1)^k C_{r,r-a}(n-i,m-j).                  \tag{1}
\]
The metric-dual coefficient
\(C_{r,a}(i,j) g_{n,i}g_{m,j}/(\mathrm{normscale}\,g_{r,a})\)
has the same reversal, because all three binomial norms are
symmetric. This uses the actual E0 monomial convention; no
orthonormal-square-root factors are substituted.

### 2. Conjugation through local colors and both couplings

In the actual E0 local color inverse (called color_inverse), the
color value function is built from D^n_{ij} with coefficient
\[
  C^\vee_{r,a}(i,n-j)(-1)^j \binom n j,\qquad
                        i-j+r/2=a ,
\]
where r is even and appears in n,n. After conjugating D and
relabelling \((i',j')=(n-i,n-j)\), its coefficient relative to
the reversed color position \(r-a\) uses (1) with
\(k=n-r/2\). The phase relative to the original \( (-1)^{j'}\)
is
\[
 (-1)^{n-i'+k-j'}
   =(-1)^{2n-r+a}=(-1)^a,
\]
where the new selection relation is
\(i'-j'=r/2-a\). Thus
\[
                 \overline{X_{n,r,a}}=(-1)^a X_{n,r,r-a}.
                                                               \tag{2}
\]

For the next coupling, suppose two even-color value functions have
(2) and their coupled value of total twice-color T is their linear
combination with the rational dual coefficients at position A.
Write \(k=(r+s-T)/2\). In the conjugated product relabel positions
by \(i'=r-i\), \(j'=s-j\); since r,s are even the phases
\((-1)^{i+j}\) and \((-1)^{i'+j'}\) coincide. The reversal of the
metric-dual coefficient contributes another \((-1)^k\). The reversed
selection condition is \(i'+j'=k+T-A\), giving total phase
\((-1)^{2k+T-A}=(-1)^A\). Thus (2) also holds for the first
coupling, and then for the second. All original representation
labels, local colors and intermediate color are unchanged.
For the F4 total value convention one has exactly
\[
 \overline{X_{\mathbf n,\mathbf r,\ell,T,A}}
           =(-1)^A X_{\mathbf n,\mathbf r,\ell,T,T-A}.    \tag{3}
\]
This is a general finite-cutoff identity with the same rational
map convention. At A=T/2 it reduces to
\[
                    J_T=(-1)^{T/2}I .                  \tag{4}
\]
Equivalently in the ordinary-spin labels of F8 it is
\(J_R=(-1)^R I\). A Euclidean-metric substitution in the
tensor map is still impermissible; (4) is the conjugation map,
not the bilinear singlet metric.

### 3. Consequence for all invariant Hermitian Grams

For center multiplicity vector X_R, every value is real if R is
even and purely imaginary if R is odd, also after common
conjugation of the ancestor arguments. This follows from (4)
pointwise. Therefore each center quadratic form with Hermitian
\(Q_R=A_R+iB_R\), real symmetric A_R and real antisymmetric B_R,
satisfies
\[
 X_R^*Q_R X_R=(-1)^R X_R^T A_R X_R.
\]
The antisymmetric term cancels on every triple, not merely after
Haar averaging. For real v one has
\(v^T A_R v=v^*Q_R v\ge0\) if \(Q_R\succeq0\); extending
this real symmetric form to complex vectors preserves
positive semidefiniteness. Replacing Q_R by its real part
does not change the represented polynomial or nonnegative
definiteness. The same applies to positive definiteness.

The F8 full invariant PSD equivalence is valid. For a full
positive Gram on the finite invariant function space, average
over common conjugation. This preserves its represented
invariant polynomial and positive semidefiniteness (average
of positive congruences). In an orthonormal Haar representation
basis the averaged form belongs to the commutant, decomposing
by Schur into magnetic identities times arbitrary multiplicity
forms. Orthogonality follows from Haar unitarity, even with
several equivalent irreducibles. By irreducible Schur averaging,
the center contribution averaged and multiplied by 2R+1
equals the entire magnetic contribution. The F4 rational center
functions and the corresponding unitary center functions
span the same multiplicity space at each R with invertible
linear change of basis. Transfer the multiplicity form by
positive congruence. No rational normalization of the full
magnetic identity is used in the rational value convention.
This proves the converse for all invariant polynomials
represented by the original degree Gram, including singular
PSD forms. The forward direction is the positive integral
in F8 (1).

Equation (4) significantly simplifies this converse's
feasibility variables: the real symmetric forms suffice for
the full invariant degree class in the F4 convention.
Cap one requires precisely
\(15\cdot16/2+21\cdot22/2+8\cdot9/2+1=388\)
real coefficients. Their map to invariant Fourier coefficients
is the already verified F7 ordered-center pair columns
multiplied by \((-1)^R\), with the two ordered columns added
for each off-diagonal symmetric coefficient. The factor 2R+1
was already included exactly once in F7's averaged product.
The expression for general J in F8 was \(J_R^\mathsf{T}Q_R\),
consistent with (4). In particular no sign from the value-side
or coefficient-side magnetic metric is substituted for (4).
The known failure of the diagonal-shift subclass in F5d is
consistent with possible feasibility of this larger affine
cone.

### 4. Exact cap-one map result

At freeze fd39f9bee the independent reader and its registration
specified the predicted full-table conjugations and identity
mutation counts before execution. The reader imports neither
F4 source nor any physical reduced moment table. It enumerated
both raw and total representation bases and composed the sealed
sparse F4 maps in both directions, each with 691 entries.
All 250 map compositions, 125 raw-to-total and 125 total-to-raw
conjugation relations passed exactly. All 45 central signs
matched (4), with counts (15,21,8,1). Replacing J by the positive
identity on all center spaces fails exactly 22 center-value
equalities (odd ordinary colors 1 and 3).

Input map SHA-256 values were the registered
c2e356a41bd1ded8ec1d2899930955b21a6f4f5bfb0e4e1c9c74f1597039e380 and
e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a.
Report SHA-256
dd3572ae24c4f00d440a620099939812920ec5dc33248a96bed55c50fcaebae0.
The one authorized pure algebra replay returned exit zero in
0.09 s, 19,552 KiB maximum RSS, using the registered 60 s/512 MiB
bound after fresh resource sample and claim. CPU released.
Inputs, report and logs retained privately. This is a same-family
exact replay; the algebraic proof and any subsequent certificate
still merit cross-family review.

### 5. Exact affine repair and a finite PSD search bound

Let \(\mathscr L\) be the signed symmetric-column map just
described; it has 388 columns and 99 logical Fourier rows.
The seven directed target vectors p must be formed with the
same finite coefficient error allocation and mean square as
the F5r exact directed polynomials. One can reconstruct these
directly in the reduced representation: the squared linear
mean is a bilinear product in the R=0 block, constants lie in
its identity label, and the other supplied center pair
coefficients pass through the F7 map. Each such real bilinear
center form is realized by a real symmetric, possibly indefinite,
Gram using the sign (4) and symmetric part. Hence the exact
target should lie in the affine image; this can be checked
directly before any optimization and audited by the independent
original-basis directed polynomial reconstruction.

There is a useful finite a priori box for any PSD candidate.
Let \(G_R\) be the Haar Gram of the center value vector X_R,
computed by pulling the original Peter–Weyl inner product
through the exact inverse map. At cap one the original norm
squared of an ancestor matrix coefficient is \(1/d_{\bf n}\),
where \(d_{\bf n}=\prod_i(n_i+1)\), with orthogonal distinct
indices. Thus G_R is real rational SPD and invertible (the
center functions are linearly independent). For a representation
of p, Haar expectation over the three ancestor quaternions is
\[
 p_0=\int p=\sum_R(2R+1)\operatorname{Tr}(G_R Q_R).
\]
Here p_0 is the constant Fourier coefficient. If p_0<0 no PSD
representation exists. If p_0=0 all PSD blocks are zero, so a
nonzero target is impossible. For p_0>0 and PSD blocks,
\(G_R\succeq \|G_R^{-1}\|_\infty^{-1}I\) gives
\[
             \|Q_R\|_{\max}\le\operatorname{Tr}Q_R
                \le B_R=\frac{p_0\|G_R^{-1}\|_\infty}{2R+1}.
                                                               \tag{5}
\]
The matrix infinity norm is the maximum absolute row sum;
its upper bound on the symmetric spectral norm justifies
the displayed inverse lower bound. This puts every PSD
solution in a rational finite box; it does not restrict the
feasible class. Search over scaled real H_R=Q_R/B_R to keep
entries in [-1,1].

For exact repair, pick independent pivot rows and columns
by rational row elimination of the scaled map, and let
E be its nonsingular rank-size pivot submatrix. First test
the complete target for consistency using the fixed elimination,
including all zero/nonpivot rows. Round only the numerical
free coordinates to rational values, solve for the pivot
coordinates exactly using E, and verify all equations including
nonpivot rows. Equivalently, the affine residual can be
eliminated by an exact pivot correction -E^{-1}r on the
independent rows. This is a finite-dimensional exact residual
repair, with no numerical tolerance in the final equality
test. At a strictly feasible point sufficiently fine rounding
of the free coordinates preserves strict positive definiteness:
the correction converges to zero by continuity of the fixed
linear inverse; the minimal eigenvalue is continuous in
matrix entries. A bound on the absolute row-sum norm of the
exact correction also bounds its spectral norm, if a separate
positivity margin is certified. Direct exact LDL of the final
rational blocks suffices without such a separate margin estimate.
A singular feasible face may require a different exact strategy.

## Not done / not checked

No physical coefficient array, candidate optimization, residual
repair run, or cap-two/full-spin sign inference. The registered
search in the companion F8 feasibility design is optional and
requires separate candidate and independent-verifier source freezes
and dispatch. A failure of that finite strict-feasibility search
is unresolved for the complete PSD class, even though the
real symmetric parameter reduction here is exact. Only the
diagonal-shift subclass has the independent negative witnesses
of F5d. The pure map check does not test numerical feasibility.
The mass-gap issue remains open.
