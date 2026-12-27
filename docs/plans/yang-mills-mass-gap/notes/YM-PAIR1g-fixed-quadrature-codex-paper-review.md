# YM-PAIR1g. Independent audit of fixed directed disk quadrature and inertia

Reviewed e3c7f7018b4323fa146bc8506d0b164a3ce0dda5,
YM-PAIR1g-fixed-quadrature-certificate-design.md, Sections 1–8.
**ACCEPT** for the prospective analytic design and stated
scalar and rounding budgets. The complex reciprocal
polynomial bound, degree-100 positive quadrature comparison,
weighted Gram enclosure and finite-cap inertia comparison
are valid with the directed checks specified below.
No code, field calculation, quadrature, or spectral run was
performed for this review. Actual shared tables, numerical
enclosures and node receipts are still required.

## 1. Central-cap error

The exact marginal weights and probability-Haar normalization
make the full operator \(S\) a conditional expectation after
the two marginal square-root isometries. Hence \(\|S\|=1\)
and the second singular value is the actual maximal correlation.
The degree \(j\) addition kernel is
\((j+1)U_j(x\cdot y)\), with diagonal \((j+1)^2\).
The normalized central expansion and its scalar coefficient
series are as in the reviewed one-node design.

For \(j\ge11\), \((k+j+1)!\ge(j+1)!(j+2)^k\), so the
positive scalar series is bounded by the exponential factor
\(\exp(36/[25(j+2)])\) times \((6/5)^j/(j+1)!\).
That factor is at most \(325/289<9/8\) using
\(e^v\le(1-v)^{-1}\). For the terms after including
the addition-kernel absolute bound \(|U_j|\le j+1\),
\[
 \frac{(j+2)^2(6/5)^{j+1}/(j+2)!}
      {(j+1)^2(6/5)^j/(j+1)!}
 =\frac{(6/5)(j+2)}{(j+1)^2}
 \le13/120<1/9 .
\]
The first omitted addition-kernel bound thus costs at
most \(12(9/8)^2\,12(6/5)^{11}/11!\) relative to the
pointwise true kernel, using \(K\ge e^{-\beta}\) and
\(e^\beta<12\). The latter follows by bounding the
positive series of \(e^{4/5}\) through degree four and
its geometric tail by \(9/4\), then cubing.

For each retained degree \(0\le j\le10\), the first omitted
scalar term has \(k=13\), and the tail factor is below two
since its next successive ratio is at most
\((36/25)/(14\cdot15)<1/2\). This gives the stated
uniform coefficient bound with \(13!14!\) in the
denominator. The actual sum of squared degree
multiplicities in the cap is \(506\).

As an independent rational check, \((6/5)^{11}<8\),
so the omitted-degree charge is below \(1458/11!<
1/27000\), since \(11!=39916800>1458\cdot27000\).
The sum of retained-coefficient charges is bounded by
\(24\cdot506\cdot8\cdot200/(13!14!)<2\cdot10^{-8}\),
using \((36/25)^{13}<(3/2)^{13}<200\) and
\(13!14!>(11!)^2>10^{15}\). Their total is strictly
below \(1/25000\).

Let \(\widehat S\) denote the cap using the rational
coefficients and the true weights. The error satisfies
\(|(S-\widehat S)f|\le\epsilon_0 S|f|\) pointwise,
so its operator norm is at most \(\epsilon_0=1/25000\).
Singular values differ by at most that quantity by
the singular-value variational characterization.
This is an additive error paid once on the ordered
union of blocks. The exact marginal denominators
are essential in this comparison.

## 2. Uniform reciprocal polynomial on the complex ellipse

For the complex field in source Section 2, the
normalized sphere moment series has the same radial
power-series expression as for a real field: each
homogeneous moment polynomial agrees on all real
coordinates, hence identically over complex coordinates.
The exponential series is absolutely locally uniformly
convergent. The bilinear square of the complex field
is \(a^2+\beta^2+2a\beta s\).

Writing \(w=e^{\xi+i\theta}\), the two complex angular
coordinates of the field are
\(\cosh\xi\cos\theta+i\sinh\xi\sin\theta\) and
\(\cosh\xi\sin\theta-i\sinh\xi\cos\theta\).
Thus its imaginary norm is exactly
\(\beta|\sinh\xi|\), independent of the real shift
\(a e_1\). Over the specified annulus this is bounded
by \(112/75<3/2\).
The alternating cosine tail gives the strict lower
bound by the polynomial
\(1-q^2/2+q^4/24-q^6/720\), which is decreasing
on \([0,3/2]\) by differentiation. Its value at
\(3/2\) is \(359/5120>1/16\).
Consequently the real part of the moment integral
exceeds \((1/16)E_{\sigma}\exp(\operatorname{Re}h\cdot X)\).
The latter expectation is at least one by Jensen and
the zero Haar mean. The reciprocal is analytic in
a neighborhood of the closed annulus, by compactness
and the positive real-part bound, with modulus less
than 16 there.

Let \(R=9/5\). Laurent coefficients of the composed
reciprocal have absolute value at most \(16R^{-|k|}\)
by the Cauchy coefficient estimate on the outer and
inner circles. They are symmetric under \(k\mapsto-k\)
since \(s(w)=s(w^{-1})\); the restriction to the unit
circle is the Chebyshev series. Truncating at degree
44 yields uniform real-interval absolute error at most
\(32\sum_{k=45}^{\infty}R^{-k}=40(5/9)^{44}\).
This degree-44 polynomial exists without evaluating
any of its coefficients, and its denominator is the
true analytic normalizer under the field length bound.

The real argument of the positive normalizer series is
\(z_*=(|d+\beta x|)^2/4<20\). At \(z=20\), the first
five positive terms are bounded by
\(1,10,34,56,56\). The next term is below \(38\)
and all subsequent term ratios below \(1/2\), giving
a total below \(157+76=233<512\).
The source's more precise partial-sum-plus-tail expression
is also below this bound: the ratio from term 17 to
18 onward is at most \(20/(18\cdot19)<1/16\), so its
remaining bound \((16/15)T_{17}\) is less than the
corresponding \(2T_5(1/2)^{12}\) geometric tail.
Thus the relative reciprocal error bound of
\(512\cdot40(5/9)^{44}\) is valid. Indeed
\((5/9)^4=625/6561<12/125<1/10\); bounding one
of the eleven powers by \(12/125\) and the others by
\(1/10\) gives a bound below \(1.96608\cdot10^{-7}\).

For the numerator Taylor degree 36, converting the
absolute remainder to relative error costs at most
\(e^{2|b|}|b|^{37}/37!\). Since \(e<11/4\) and
\((11/4)^4<60\), \(e^{13}<10^6\).
One has \(6.4^5<11000\) and \(6.4^2<41\), so
\[
 6.4^{37}<41(11000)^7
            =798974011\cdot10^{21}<8\cdot10^{29}.
\]
Also \(20!>2.43\cdot10^{18}\),
\(21\cdots30\ge630^5>9.92\cdot10^{13}\) by pairing
opposite factors, and \(31\cdots37\ge31\cdot32^6>
3.328\cdot10^{10}\). Their product exceeds
\(8\cdot10^{42}\), proving the stated relative
bound \(1/10^7\) after multiplication by \(10^6\).
The reciprocal and numerator relative bounds combine
to less than \(4\cdot10^{-7}\), including their
cross product. Both approximants are positive on the
real disk. Composition with the linear coordinate
of the denominator axis gives total degree at most
\(44+36=80\) in the fixed Cartesian disk coordinates.
This proof includes the constant denominator case
\(a=0\) and neither assumes nor requires rational
axis directions.

## 3. Exact quadrature and Loewner comparison

Under probability Haar on \(S^3\), the projection
onto the first two coordinates is uniform probability
area on the unit disk. In squared radial coordinate
\(z\) and angle \(\theta\), it has measure
\(dz\,d\theta/(2\pi)\). A Cartesian monomial of total
degree at most 100 is a finite angular trigonometric
sum of frequencies bounded in absolute value by its
degree, times the corresponding radial power. The
102-point angular rule integrates each such frequency
exactly because no nonzero integer frequency of
absolute value at most 100 is a multiple of 102.
Its nonvanishing zero frequency has even total degree
and becomes a polynomial in \(z\) of degree at most
50. The 26-point Gauss-Legendre rule on \([0,1]\)
is exact through degree 51. Both rules are positive
and normalized, so their combined 2652 nodes give
the asserted exact Cartesian polynomial integration.

At fixed transverse frequency \(m\), every
degree-cap test is \((1-z)^{m/2}\) times a polynomial
whose degree is at most \(10-m\). The absolute square
has total Cartesian degree at most 20, including for
complex coefficients. Multiplication by the positive
degree-80 weight approximant is exact under the
disk rule. If \(H\) is this common approximate-weight
form, then both
\((1-\delta)G\preceq H\preceq(1+\delta)G\) and
\((1-\delta)Q\preceq H\preceq(1+\delta)Q\).
Eliminating \(H\) gives the stated two-sided Loewner
comparison with \(\kappa=(1+\delta)/(1-\delta)\).
At \(\delta<4\cdot10^{-7}\) one has \(\kappa<1+10^{-6}\).
This is a form-level proof independent of test basis
coefficients and requires no quadrature convergence
assumption or computation of the reciprocal polynomial.
The numerical weights evaluated in the actual disk
rule must be the true weights enclosed by the
separately directed scalar procedure.

## 4. Orthonormal features and shared moments

The normalization in Section 4 is the reciprocal of
the Jacobi square norm
\[
 \frac{(k+m)!(k+\ell)!}
 {(2k+m+\ell+1)k!(k+m+\ell)!}
\]
in weight \(z^\ell(1-z)^m\,dz\).
The angle factors \(a_\ell\) are orthonormal with
uniform angular probability. Multiplying by
\(e^{im\varphi}\) gives normalized sphere harmonics:
substitution in the separated sphere Laplacian and
Jacobi equation yields eigenvalue \(-j(j+2)\);
the angular powers give the needed smoothness at
the two endpoint circles. Orthogonality and the
dimension count verify the basis through the cap.
The block dimensions for \(m=0,\ldots,10\) are
\(66,55,45,36,28,21,15,10,6,3,1\),
with each \(m>0\) block duplicated by \(m<0\).
Their sum is 286, sum of squares 12298 and total
multiplicity 506. Thus 6292 upper-triangle entries
and the claimed full singular list are correct.

The \(m=0\) basis \(\chi_\alpha\) through degree 20
spans the ordinary disk polynomials of that degree.
It has dimension 231. Each same-block product of
two features is a polynomial through degree 20
and its expansion coefficients are its exact
orthogonal moments against these \(\chi_\alpha\).
A product of the two angular sine/cosine factors
has at most two absolute frequencies, with only the
corresponding single real angular type per nonzero
frequency (the zero sine term vanishes). There
are at most eleven radial degrees at each frequency,
so the bound of 22 coefficients per entry follows.
The binomial Jacobi formula and disk monomial moments
give exact rational coefficients after factoring
the square-root normalizations. The polar
decomposition of the weighted feature maps gives
the Gram singular matrix stated in the source,
and expansion of products then yields exactly
\(Q_{ab}=\sum_\alpha c_{ab\alpha}\mu_\alpha\).

For each feature of sphere degree \(j\), its
pointwise absolute value is at most \(j+1\)
by the full degree-\(j\) reproducing kernel diagonal
and the fact that the transverse phase has modulus one.
Thus \(\|c_{ab,\cdot}\|_2=\|\psi_a\psi_b\|_2\le11\).
For any unit block coefficient vector, \(\|f\|_2=1\)
and its pointwise magnitude is at most \(\sqrt{506}\)
by the full harmonic sum through the cap degree.
Parseval in the disk basis gives
\(\||f|^2\|_2\le\sqrt{506}\) for the corresponding
quadratic-test coefficient vector. These norm bounds
include complex block tests. Discrete orthonormality
of the \(\chi\) basis holds exactly since its products
have degree at most 40.

## 5. Directed scalar tables and true weight inputs

The radial weights in Section 5 are those of ordinary
Gauss-Legendre on \([-1,1]\) divided by two, giving
\(1/[(1-t^2)P'_{26}(t)^2]\) on \([0,1]\).
The 26 disjoint sign-changing root intervals account
for every root by the polynomial degree and certify
simplicity. Independent rational angle and square-root
enclosures, with exact symmetries, are sufficient
to construct all fixed tables; finite signed polynomial
evaluation requires the stipulated directed precision
checks. Binary64 rounding of a normal exact
\(B_{\alpha i}\) costs at most
\(21\lambda_i\,2^{-53}<2^{-47}\lambda_i\), by
the degree-20 reproducing bound. The actual table
acceptance must compare both certified interval
endpoints to the \(2^{-47}\lambda_i\) radius using
a rigorous lower bound on \(\lambda_i\).
For coefficients the relative \(2^{-50}\) check on
each nonzero and exact zeros is the substantive
requirement. A nonzero whose sign or relative bound
is unresolved cannot be replaced by zero.

The degree-18 Taylor series for \(e^{t/16}\),
\(|t/16|\le2/5\), has absolute remainder at most
the first omitted absolute term times \(50/49\),
since all subsequent ratios are at most \(1/50\).
Four squarings give \(e^t\), using positive
enclosures and enclosing rounding. For the denominator
the positive series through \(k=32\) has remainder
bounded by its \(k=33\) absolute term times \(50/49\),
since \(20/(34\cdot35)<1/50\). The dot product
expression for its squared-radius variable is exact
with rational field coordinates and enclosed node
coordinates. Its interval may be intersected with
\([0,20]\) by the proven uniform domain bound.
Positivity permits enclosing the reciprocal and true
weight quotient. The two center inequalities in the
source are precisely sufficient for the stated
relative error \(2^{-48}\) for every true weight.

For real fields \(W\ge e^{-6.4}/512>2^{-19}\) and
\(W\le e^{6.4}<1024\), since
\(e^{6.4}<(11/4)^6(5/3)<8^3(5/3)<1024\).
Thus the power-of-two bound \(U\) after capping the
interval endpoints by this uniform upper bound
satisfies \(2^{-19}<U\le1024\). The field-specific
bound need only enclose the true discrete weights;
the continuous-to-discrete comparison has already
been obtained in Section 3.

## 6. Balanced-dot and Gram-radius arithmetic

Use round-to-nearest binary64, unit roundoff \(u=2^{-53}\),
and the prescribed elementary products and balanced
addition tree. Padding the 2652-term moment dot takes
12 levels of addition after one product, giving
\(\gamma_{13}<2^{-49}\). The dense coefficient count
231 would take eight levels after its product, giving
\(\gamma_9<2^{-49}\); the sparse count is smaller.
The bound \(\gamma_d=du/(1-du)\) follows by repeated
relative scalar rounding applied to each input term
and its ancestors, independent of cancellation.
With gradual underflow, a possible absolute
\(2^{-1074}\) error per elementary operation, amplified
by at most the stated small factors along the trees,
has aggregate below \(2^{-1000}\).
There are fewer than \(2^{14}\) operations in either
tree, so this bound has ample room.
The table and weight input magnitudes exclude overflow
in these contractions. A flush-to-zero path, uncontrolled
dot order, reduced precision, or missing interval
center check would need a different proof.

For the moment input error, set \(s=2^{-49}\).
The table radius is \(4s\lambda_i\), the input weight
relative radius is \(2s\), and the discrete norm
\(\sum_i\lambda_i|\chi_\alpha(p_i)|\le1\) by
Cauchy-Schwarz and exact discrete orthonormality.
Consequently the error from the two input centers
is at most \(U[4s(1+2s)+2s]\).
The sum of absolute exact center products is at
most \(U(1+4s)(1+2s)\), so including the balanced
rounding charge gives the bound
\(U(7s+14s^2+8s^3)\) plus the underflow charge.
Since \(s<1/32\), this is strictly below \(8sU\)
with the underflow contribution included using
\(U>2^{-19}\). Hence the moment error \(U2^{-46}\)
is valid. Discrete orthonormality also gives
\(\|\mu\|_2\le(\sum_i\lambda_iW_i^2)^{1/2}\le U\)
and
\(\|\widehat\mu-\mu\|_2\le\sqrt{231}U2^{-46}\),
so \(\|\widehat\mu\|_2\le(1+2^{-40})U\).

In the first matrix comparison the moments alone are
perturbed while the product coefficients are exact.
For a unit block coefficient vector the squared
test coefficient norm is at most \(\sqrt{506}\),
so the quadratic form error is at most
\(343 U2^{-46}\), since \(506\cdot231=116886<343^2\).
In the second comparison the moment centers are
fixed and both coefficient rounding and the center
dot contribute. Their relative factors combine to
less than \(2^{-48}\); Cauchy-Schwarz bounds the
absolute dot by \(\|c_{ab,\cdot}\|_2\|\widehat\mu\|_2\).
Each entry's charge is therefore at most
\(11(1+2^{-40})U2^{-48}+2^{-1000}\).
Mirroring one computed triangle creates a symmetric
matrix, whose operator error is bounded by its
maximum absolute row sum, the block size at most 66
times the entry charge.

The two matrix charges sum to at most
\[
 U[343\,2^{-46}
        +726(1+2^{-40})2^{-48}+66\,2^{-981}]<U2^{-36},
\]
using \(U>2^{-19}\) to divide the underflow term.
Multiplying by \(2^{46}\) leaves less than
\(343+182+1<1024\). Thus the proposed radius has
substantial headroom.

Adding the exact radius to each diagonal, or rounding
each such sum upward, makes the stored symmetric
matrix an upper bound on the true discrete Gram.
The exact positive rule integrates the unweighted
feature Gram, so that Gram is positive definite
because the weights are positive. The upper Gram
inherits positive definiteness independently of any
proposed Cholesky computation. Combined with the
positive quadrature comparison this gives
\(G_X\preceq\kappa X,\ G_Y\preceq\kappa Y\).
The feature matrices or square roots factor through
the corresponding upper square roots with operator
norm at most \(\sqrt\kappa\) on each side
(by the quadratic-form domination). Therefore the
actual cap singular values at every rank in each
block are bounded by \(\kappa\) times the corresponding
upper-block singular values. The same comparison
survives their ordered union and multiplicities.

## 7. Directed squared-singular and inertia budget

The exact scalar bound
\((1+10^{-6})(9847/20000)+1/25000
 =0.49239049235<0.4924\) is correct.
Thus a count of at most one upper singular value
strictly greater than \(t_*=9847/20000\) suffices.
Threshold equality would still satisfy the desired
outer singular bound, though the proposed strict
inertia test can return unresolved there.

For one block, \(D X D\) is positive semidefinite.
The squared singular eigenvalues of
\(X^{1/2}D Y^{1/2}\) equal those of
\((D X D)^{1/2}Y(D X D)^{1/2}\) including zeros,
by the equality of the spectra of \(AB\) and \(BA\)
for the corresponding square products.
For an arbitrary finite dyadic Cholesky proposal \(L\),
a certified row-sum norm \(r_Y\) of \(Y-LL^T\)
therefore bounds the perturbation of these eigenvalues
by \(B_X r_Y\), where \(B_X\) bounds \(\|D X D\|\).
The replaced symmetric matrix has the same eigenvalues
as \(L^T D X D L\), whether or not \(L\) is invertible.
The additional matrix-center radius \(r_A\) bounds
the eigenvalue change on replacing this latter matrix
by \(A_0\). The interval product-radius formula in
Section 7 is the entrywise triangle inequality on
the two input perturbations, their cross product,
and the center product rounding. It requires outward
summation, actual rational-coefficient enclosures for
\(D\), and the proved dot-order/underflow bound.
Mirroring one enclosed triangle is legitimate for
an exact symmetric product.

For \(\eta\) an upper bound on \(r_A+B_X r_Y\),
the ordered eigenvalue perturbation bound implies
each true upper squared singular eigenvalue
\(>t_*^2\) corresponds to an ordered eigenvalue of
\(A_0\) strictly above \(\tau=t_*^2-\eta\).
Use this threshold as an exact rational, or round its
value downward in any stored arithmetic; upward
rounding could lose the required implication.
The registered computation budget \(\eta\le10^{-6}\)
leaves \(\tau>0\). This is a prospective gate, not an
assertion that every node will meet the budget.

The proposed eigenvectors \(V\) are an exact dyadic
matrix. A certified norm
\(\|V^TV-I\|_\infty<1\) implies \(V^TV\) positive
definite by symmetry and the row-sum bound, so \(V\)
is invertible. For the exact symmetric
\(H=V^T(\tau I-A_0)V\), a directed proof of strict
row diagonal dominance with known diagonal signs
ensures the entire homotopy from the diagonal part
to \(H\) stays nonsingular, by the maximum-coordinate
argument for a null vector. Its inertia is constant
along this symmetric homotopy. Congruence by \(V\)
preserves inertia. The negative-sign count on the
diagonal consequently equals the number of eigenvalues
of \(A_0\) strictly greater than \(\tau\).
It upper bounds the number of relevant true squared
singular eigenvalues, including the multiplicities
of both transverse angular frequencies. The \(m=0\)
block can have at most one negative sign, while each
\(m>0\) block must have zero. This proves the strict
half node threshold if all certificates succeed.

No bound on the conditioning or accuracy of a
floating Cholesky or eigensolver proposal has been
assumed. Failure of a directed product, residual
budget, finite check, invertibility test, or strict
dominance test leaves the node unresolved under this
design. In particular unsuccessful inertia or near
threshold equality cannot be silently counted as
a favorable sign.

## 8. Scope and implementation controls

The shared table has \(2652\cdot231=612612\)
entries; the sparse coefficient bound is
\(6292\cdot22=138424\). Each is field-independent.
At 1551 fields there are \(2\cdot2652\cdot1551
=8226504\) true scalar weight intervals. The
claimed multiplication counts and matrix size
bounds follow from the block dimensions and
both sides of each field pair. They are operation
counts, without a measured resource or success
guarantee.

The mathematical acceptance is conditional on the
future implementation verifying every directed table
and input enclosure and using its registered
arithmetic order. The proposed independent checks
on basis/product coefficients, exact moments,
corrupted tables, multiplicity-aware inertia, and
deliberately poor numerical proposals appropriately
test these dependencies. No table generation or
node acquisition was undertaken for this audit.
The independent rational geometry cover has
already passed separately; the rigorous vertex
spectral values and the physical exposure step
remain open.
