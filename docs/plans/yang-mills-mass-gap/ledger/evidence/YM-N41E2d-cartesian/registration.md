# Independent full physical cap-two Cartesian oracle

**Prospective bounded two-stage design.** Use the fixed E2d physical
rational fixture \(x_{12}=(1,2,2,4)/5,x_{13}=(2,1,-4,2)/5,
x_{23}=(2,-4,2,1)/5\), isotropic coupling \(11949/5000\), and
the lower-floor rational grid20 normalized central coefficients through
twice-spin 16 as prescribed by D0c and physical-cap2-registration.md.
Regenerate these coefficients independently from the 49-term positive
factored Bessel series and the geometric omitted-tail enclosure. The
comparison target is exactly six rationals in moments.csv, header
moment,re_num,re_den,im_num,im_den, labels M,Z,U,V,U0,V0 in that
order, zero imaginary parts. Do not open a cap-two spin-generated H,
PH, raw moments or device outputs during source construction. Freeze
and review this source before any independent calculation.

## 1. Direct Cartesian construction after both nonshared frames

The actual full three-rim H before the nonshared radial integration uses
\[
 p_2(q)=1-3\alpha_2^2+4\alpha_1^2q_0+12\alpha_2^2q_0^2=F(q_0).
\]
This is the original rim polynomial, prior to any nonshared frame
convolution. At fixed shared frame \(g\) and three \(Y\) variables, put
\[
 A=x_{12}Y_{12}^{-1}g^{-1},\quad B=x_{13}Y_{13}^{-1}g^{-1},
 \quad K=gY_{23}^{-1}g^{-1},\quad Tn=x_{23}nK .
\]
The quaternions \(A,B,K\) are unit and \(T\) is an orthogonal real linear
map on four components. By the actual orientation in N41,
\[
 H_g=E_{n_2,n_3}F(A\cdot n_2)F(B\cdot n_3)F((Tn_2)\cdot n_3).
\]
The dot product is Cartesian. Thus integrating \(n_3\) can use the
general central pair moments from the E1 independent computation,
with quadratic \(F\) and actual temporal central law now used for
\(n_3\). Equivalently derive them again by expanding vector powers on
\(S^2\) conditional on the scalar component. This yields a polynomial
\(G(b,c,d)\) where \(b=B_0,c=(Tn_2)_0,d=B\cdot Tn_2\).
The total degree in \(c,d\) is at most two.

Set \(t=T^Te_0,\ s=T^TB\). The second radial integral consists of powers
of the three scalar forms \(A\cdot n_2,t\cdot n_2,s\cdot n_2\), total
degree at most four. To integrate any such power, expand all scalar
and vector contributions. If the vector count is even, sum products
of vector dot products over all pairings, divided by
\(3\cdot5\cdots(R+1)\) for vector count \(R\), and multiply by the
central scalar moment of
\(n_0^{D-R}(1-n_0^2)^{R/2}\) for total degree \(D\).
Odd vector count vanishes. This gives a polynomial in six scalar
invariants \(a,b,t_0,s_0,k,\ell\) with the tensor dot list
\[
 a=A_0,\quad b=B_0,\quad k=A\cdot t,\quad \ell=A\cdot s,
 \qquad A\cdot A=t\cdot t=s\cdot s=1,\quad t\cdot s=b .
\]
Use right multiplication by \(g^{-1}\) as an orthogonal change in
the dot products. The needed actual scalar invariants simplify to
\[
\begin{aligned}
 a&=(x_{12}Y_{12}^{-1}g^{-1})_0,\\
 b&=(x_{13}Y_{13}^{-1}g^{-1})_0,\\
 t_0&=(x_{23}gY_{23}^{-1}g^{-1})_0,\\
 s_0&=(x_{13}Y_{13}^{-1})\cdot(x_{23}gY_{23}^{-1}),\\
 k&=(x_{23}x_{12}Y_{12}^{-1}Y_{23}^{-1}g^{-1})_0,\\
 \ell&=(x_{13}Y_{13}^{-1})\cdot(x_{23}x_{12}Y_{12}^{-1}Y_{23}^{-1}).
\end{aligned}
\]
All formulas are polynomial in the original \(Y,g\); the expression
for \(\ell\) is independent of \(g\). Their respective ancestor
denominators divide \(5,5,5,25,25,125\). The source expands the small
six-variable rational polynomial exactly, checks its predicted separate
degree limits after these substitutions, clears the denominators of all
its scaled terms, and expands the actual \(Y,g\) polynomial using
integer coefficients only. No spin basis exporter or projected spin
arrays are consumed. Reduce each quaternion's scalar square using
\(q_0^2=1-q_1^2-q_2^2-q_3^2\), with the other terms left as
Cartesian monomials. Packed 4-bit coordinate exponents are safe under
the separate total-degree limits of 2 on each Y and 8 on g, checked
symbolically before expansion. All canonical reduced monomial groups
have scalar exponent 0 or 1, giving 14,14,14,285 possible basis
elements, hence at most 782040 H coefficients.

Controls before generating the full polynomial: use three fixed
quaternion tuples, including noncentral rational configurations, and
compute the two radial averages directly in \(n_2,n_3\) through
Cartesian polynomial expansion and central monomial integration.
Compare their exact values with the six-scalar reduced expression.
After assembly, integrating the entire H polynomial in three
independent Haar output chords must give the constant one for every
shared \(g\) as a polynomial identity. This follows from the
normalized original \(p_2\), even at the signed rational coefficient
specialization. It tests the packed polynomial expansion and Haar
normalization, not just one scalar output. Archive the complete
integer H coefficient table in its own basis, denominator, support,
immutable grid, fixture, manifest and SHA-256. Do not read a primary
spin H or PH for this control.

## 2. Integer Gram axes and independent common conjugation

The reduced Cartesian monomial spaces use their true nonorthogonal
moment Gram matrices. For each axis, compute its coefficient mean
vector, and its Gram matrix of central monomial moments, exactly.
Clear denominators separately and apply the sparse integer matrix
along that tensor axis. The maximum required central scalar degree is
16 on the shared \(g\) axis, and four on each Y. This contracts M,Z,U,V
in the actual shared-frame laws; \(Z\) uses independent magnetic Y
copies, \(V\) the same shared frame, \(U\) independent shared frames.
A missing Gram multiplier would give the wrong norm in this
nonorthogonal Cartesian basis.

For the projected moments, the one common Haar conjugation is the
projection onto the rotation-invariant subspace of the tensor product
of the three degree-two output polynomial spaces. All outputs transform
under a single proper rotation of their vector parts. The complete
invariant basis of 99 polynomials from the D0d invariant-chart argument
uses scalar coordinates \(a_i=Y_{i0}\), pair products
\(p_{ij}=\boldsymbol Y_i\cdot\boldsymbol Y_j\) on vector parts, and
\(\omega=\det(\boldsymbol Y_1,\boldsymbol Y_2,\boldsymbol Y_3)\).
Use monomials \(a_1^{k_1}a_2^{k_2}a_3^{k_3}
p_{12}^{e_{12}}p_{13}^{e_{13}}p_{23}^{e_{23}}\omega^h\) with
\(h\in\{0,1\}\) and \(k_i+h+\sum_{j\ne i}e_{ij}\le2\).
Ordinary Euclidean rotation invariants are generated by scalar pair
contractions and oriented triple products. Same-vector pairs become
\(1-a_i^2\); \(\omega^2\) is the same three-vector Gram determinant.
These relations preserve the separate degree bounds. This gives the
99 monomials (85 with \(h=0\),14 with \(h=1\)). Independence follows
on the open set with all three scalar coordinates strictly internal
and positive definite vector Gram, considering both orientations and
then ordinary polynomial independence in its six open variables.
This is the same invariant algebra as D0d, used here on the output
rather than the ancestor coordinates.

Let columns of \(P\) be these polynomials in the full reduced
Cartesian output basis and \(W_H\) the product Haar Gram. The exact
Haar orthogonal projection coordinates of each H column are
\[
       (P^T W_H P)^{-1}P^T W_H H.
\]
The Gram is positive definite by independence. Both Haar and the
actual product central magnetic measure are invariant under the
proper common conjugation, so their group-average projections agree
as linear maps. In particular the above Haar projection is precisely
the group average and must be used on the entire triple at once.
This identity also holds for the signed central rational specialization
by representing its rounded central moments with a conjugation-invariant
signed density and using linear invariance of its integrals.
Construct the invariant Gram and cross map internally by exact Haar
moment contraction of the Cartesian polynomials. Solve the single
99-dimensional rational Gram inverse, use a common integer denominator,
and check the exact projected normal equations for all columns. Check
the simple common rotation controls \(E_R(Rv)_1=0\), the squared and
two-vector products divided by three, and the oriented three-vector
coordinate product \((Rv_1)_1(Rv_2)_2(Rv_3)_3\) whose average is
\(\omega/6\). These controls test the proper-rotation orientation and
the shared rather than separate color projection.

Obtain U0,V0 as the corresponding raw squared norms of the projected
H, not a separately rotated magnetic channel: U0 is the norm of its
shared-frame average and V0 the average of its norm. Use the actual
magnetic invariant Gram \(P^T W_\lambda P\) with the exact physical
grid coefficients. No primary spin matrices, exported H/PH or
precomputed projection are used. Archive the six exact moments and
a receipt tying them to the independent H seal and exact projection
normal equations. The common conjugation route avoids directly
expanding a degree-12 quaternion rotation polynomial, but is an exact
projection onto its complete invariant target rather than an
approximation of the rotation integral.

## 3. Resource bounds, source freeze and decisions

The assembly may occupy all 782040 coefficients; packed integer
exponents and denominator-cleared Python integers avoid storing large
Fraction objects for each tensor entry. For the Gram contraction use
sparse local rows, one exact integer work tensor at a time, and the
small 99-by-285 projected tensor. The shared Gram can involve dozens
of nonzero entries per row; the direct contraction cost is still
substantial. Wall time and peak memory are unmeasured. Use two
sequential bounded stages on the Mac mini, one niced CPU each,
600-second wall and 2 GiB address-space cap per stage. Python standard
library only. The primary worktree source is cloned or copied
verbatim into an isolated external-volume scratch on the authorized
machine and checked by SHA-256 before launching. Use a fresh monitor
sample and explicit resource claim/release. Actual local source/output
locations belong only in private coordination files and receipts.

    nice -n 19 python3 -B full_cartesian_cap2.py generate NEW_H_DIRECTORY
    nice -n 19 python3 -B full_cartesian_cap2.py moments SEALED_H_DIRECTORY NEW_RESULT_DIRECTORY

The outer machine launcher must enforce the registered caps using its
available process-time and memory limits. Stop and preserve any failed
or timed-out stage and its stdout/stderr, no unregistered reruns. The
first stage's raw coefficients and manifest must be sealed before the
second stage. The calculation is an independent fixed-fixture oracle.
Compare its complete six exact fractions, after its own seal, to the
separately sealed spin/CUDA cap-two result under the same coefficient
grid. Require exact rational agreement. A successful run validates
this one full-rim fixed physical cap-two rational scalar contraction.
The rounded-physical interval allowance, actual omitted-rim bound,
uniform input-row cover and connected full-spin sign need separate
proofs. No physical mass-gap or uniform contraction inference follows.
