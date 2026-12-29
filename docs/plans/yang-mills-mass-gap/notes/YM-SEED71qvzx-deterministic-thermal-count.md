# YM-SEED71qvzx. A deterministic weighted count from spatial contractions

## Result

Take the fundamental SU(2) Wilson transfer T on the spatial cube of side \(2m\), with probability Haar on all \(3N\) spatial links, \(N=(2m)^3\). Average over the site gauges. One may further project onto the sector invariant under translation by m in a specified spatial direction. Keep the same sector, spatial size and coupling throughout. Use
\[
  Z_j=\operatorname{Tr}T^j,\quad \lambda=\|T\|,\quad
  M_j=Z_j/\lambda^j=1+S_j,\quad K_j=2\log Z_j-\log Z_{2j}.
\]
Let \(\beta>0\) be rational, \(2\le h<b\le m\) integers and
\[
   \varepsilon=2^{-v},\quad v\ge1\ \text{integer},\qquad
   B=2+\lceil\beta\rceil+v+\lceil\log_2(2m)\rceil .
\]
There is a deterministic algorithm with **no cylinder or sampling oracle** that encloses both \(K_m\) and \(\log M_m\) in rational intervals of length at most \(\varepsilon\). It also resolves the entire sorted list of normalized thermal probabilities in summed absolute error at most \(\varepsilon\). Write \(F=\log M_h,\ p=m/b\). Using the input bit length of the rational coupling, the algorithm takes at most
\[
 \boxed{\displaystyle
  \operatorname{poly}(m,B,\operatorname{bits}(\beta))\,
       \exp\left\{C\left[bm^2\log B+
                  F+\frac{h}{b-h}(F+v+\log m)\right]\right\}}         \tag{1}
\]
bit operations, for absolute C. The algorithm needs no supplied bound on F.

More precisely the selected matrix side k obeys
\[
 k\le C M_h\big(CpM_h^2/\varepsilon\big)^{h/(b-h)}
                  \log(CpM_h^2/\varepsilon).                        \tag{2}
\]
The factor \(bm^2\) in (1) comes from sweeping a cylinder across **space**. No step contracts a general table on an entire spatial slice. The selected directions are chosen by preserving a ratio of conditional averages. This selection uses at most three consecutive short cylinders, including the comparisons among all children. The matrix entries, comparisons and rank choices admit exact rational arithmetic.

On \(\log m\asymp\beta\to\infty\) one can even take \(v=\lceil100\beta N\rceil\) with \(b=\lceil\beta^4\rceil\). Under just SEED71qvzl (3) the logarithm of the cost, apart from polynomial input factors, is \(O(N\beta^{-1/12}\log\beta)\). On the stronger input chain of R404 (3) it is
\[
                  O\big(N\beta^{-2}\log^{22}\beta\big).              \tag{3}
\]
At this accuracy the finite operator also suffices in trace norm for the **whole signed response** of SEED71qvzl (2). The algorithm in (1) is for the ordinary thermal end of the response. Evaluating a general inserted semigroup can require additional work.

All these rates can still be prohibitively expensive. The physical task is to prove a sufficiently small value along the appropriate regulator returns. The algorithm does not establish such a value.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer conventions, rank comparisons used in the asymptotic costs and downstream signed and thermal implications. The finite algorithm is independent of the short-period entropy conjectures. Parallel readers checked the moment construction, selection, spectral inequalities and cost estimates. All checks here are on paper.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzf-spectral-cubature SEED71qvzl-short-cylinder SEED71qvzsa-uniform-vacuum SEED71qvzw-independent-cycle-matrices R354-square-pressure R404-frequency-ceiling
do
    git show 551b630aa:"$N/YM-$f.md" | grep -n '^#'
done
~~~

SEED71qvzf §6 has the positive electric polynomial and a spatial sweep for one temporal layer. SEED71qvzl constructs a low-rank approximation assuming cylinder entries. SEED71qvzsa makes a longer approximation relative but still uses either random inputs or global maximization. Here we discretize the *short* cylinders with exact polynomial moments and charge a deterministic search. SEED71qvzw gives a different estimate using independent draws.

### 1. Exact rational Haar moments with positive weights

For each integer \(r\ge1\) there is a polynomial-time construction in r of a finite probability on rational unit quaternions integrating exactly every polynomial of total degree at most r against Haar. Both its cardinality and bit lengths are polynomial in r.

To see this, let H be that polynomial space on the sphere with Haar second norm. It has dimension \(D\le2(r+1)^3\) by reducing the last coordinate to exponent at most one. These reduced monomials of total degree at most r are independent. Indeed, at the two possible last coordinates above an interior point of the first three coordinates, sum and difference give two vanishing polynomials on an open ball. Thus these are a rational basis. In an orthonormal basis the sum of the squared values is constant by rotation invariance and equals D by integration. In particular
\[
              \|f\|_\infty\le\sqrt D\|f\|_2 .
\]
On a unit speed great circle, f has frequencies at most r. Each Fourier coefficient is bounded by \(\|f\|_\infty\), so the derivative is at most \(r(r+1)\|f\|_\infty\).

Use the measure-preserving parametrization
\[
 (\sqrt u\cos 2\pi a,\sqrt u\sin 2\pi a,
             \sqrt{1-u}\cos2\pi d,\sqrt{1-u}\sin2\pi d)
\]
of surface probability from the unit cube. This follows from the surface element, with coordinate singularities on a null set. Divide each axis into L equal intervals. At every cell midpoint choose a rational unit quaternion within \(1/L\) of the displayed value. For instance, reflect and permute to put a coordinate known to be at least \(1/4\) in the last position, and round the bounded stereographic parameters \(y=x_{1:3}/(1+x_4)\). The inverse has entries \(2y/(1+|y|^2)\) and \((1-|y|^2)/(1+|y|^2)\). Bisection for square roots and Taylor bounds on bounded intervals for the angles give polynomial cost in L. One can obtain \(\pi\) by integrating \(4/(1+x^2)\) on \([0,1]\) with a polynomial number of subintervals. Map the entire cell to that point, with uniform grid law \(\nu\). The geodesic distance moved is at most \(100/\sqrt L\) by the square-root modulus, the angle derivatives and the chord comparison.

The Gram error on H and the mean errors obey
\[
 \begin{split}
 |\nu(fg)-\langle f,g\rangle|
           &\le 200L^{-1/2}r(r+1)D\|f\|_2\|g\|_2,\\
 |\nu(f)-\int f|&\le100L^{-1/2}r(r+1)\sqrt D\|f\|_2.
 \end{split}
\]
Use \(L=(1000r(r+1)D)^2\). Solve \(\nu(g f)=\int f\) for all \(f\in H\) with \(g\in H\).

The Gram lower bound is \(4/5\). Hence \(\|g-1\|_\infty\le\sqrt D\|g-1\|_2\le1/8\). The corrected law \(g\nu\) is positive with total mass one. In the reduced basis this entire solve is rational. An odd coordinate power has zero integral. For even exponents \(2k_i\), putting \(K=\sum_i k_i\), polar integration of a product of four standard Gaussian moments gives
\[
       \int\prod_i x_i^{2k_i}=\frac{\prod_i(2k_i-1)!!}{2^K(K+1)!}.
\]
All denominators before the solve can be cleared with polynomial bit length since there are only polynomially many powers and nodes of polynomial bit length. Determinant bounds give polynomial bit length also for the solve.

Optionally reduce the support to at most D nodes. As long as more remain, take a rational dependence of a dependent set of at most \(D+1\) node columns in the moment system. Clear denominators in the dependence. Its positive and negative entries both occur because of the constant moment. Subtract a nonnegative multiple from the weight vector until a weight first becomes zero. Keep only the positive entries. This preserves every required moment. Dependence coefficients of polynomial bit length can be chosen using minors of the original columns at each step. A common weight denominator need only be multiplied by the magnitude of the eliminating coefficient, so its bit length grows polynomially overall. In particular the number of spin labels used in the contractions can be \(O((1+r)^3)\).

### 2. A polynomial transfer on the original space

For \(0\le u\le\beta\) replace each local factor \(e^{-u(1-z)}\),
\(-1\le z\le1\), by
\[
               L_u(z)=e^{-2u}\sum_{j=0}^l\frac{[u(1+z)]^j}{j!},
             \qquad l=64B .
\]
The ratio to the original factor is between \(1-\theta\) and 1, with
\[
     \theta=e^{-l+2(\mathrm e-1)\beta},
       \qquad \rho=9N\theta\le\varepsilon/(128m).                   \tag{4}
\]
The exponential tail follows by weighting every term in the omitted sum by \(e^{j-l}\). The final inequality follows from \(128m\cdot9N=9216m^4\) and the choice of l.

Write \(T=aDa\), where a is the magnetic half weight and D the projected product of the electric kernels, as in SEED71qvzf §1. Use \(u=\beta/2\) on the two sets of \(3N\) magnetic factors and \(u=\beta\) on the \(3N\) electric factors to obtain \(\widetilde T=\widetilde a\widetilde D\widetilde a\). The unchanged projection averages over independent site gauges and the optional half translation. It commutes with the electric operators since their kernels depend on link dot products with the same polynomial on each link. The magnetic factors are invariant. Thus \(\widetilde T\) is a positive semidefinite kernel, and
\[
   (1-\rho)T(x,y)\le\widetilde T(x,y)\le T(x,y),\qquad
                         0\preceq\widetilde D\preceq D.             \tag{5}
\]

For the operator inequality use the tensor powers of \((1,x_e)\) at each electric bond. Truncation removes positive semidefinite terms, also after the commuting projection. For the pointwise inequality use (4) inside the positive average. The ordered eigenvalues with zeros appended satisfy
\[
        \widetilde\lambda_i\le\lambda_i(T),\qquad
        \widetilde\lambda\ge(1-\rho)\lambda,\qquad
      (1-\rho)^j Z_j\le \widetilde Z_j\le Z_j \quad(j\ge1\text{ integer}).          \tag{6}
\]
Indeed \(Y=a\widetilde D a\preceq T\) and
\(\widetilde T=VYV\) with the multiplier \(V=\widetilde a/a\)
between zero and one. The positive eigenvalues of \(VYV\) coincide
with those of \(Y^{1/2}V^2Y^{1/2}\preceq Y\). This gives the first
claim without asserting an operator order between the two magnetic
congruences. Test (5) on the nonnegative top state for the second.
For the last multiply the kernels around a ring of length j and
integrate. In particular \(\widetilde M_h\le (1-\rho)^{-h} M_h\le2M_h\).

Use the rule of §1 with \(r=12l\) on **every** SU(2) variable.
The site gauge at one time boundary occurs in six electric factors,
so polynomial degree \(6l\) there suffices. Each spatial link at
one end occurs in at most four magnetic factors and one electric
factor. With the end fixed as the spatial argument of a kernel,
the degree on that link is at most \(5l\). Products of two such
rows in the integrated spatial argument have degree at most \(10l\)
per link, independently of length. The translation merely relabels
the arguments.

Consequently the finite product rule represents the exact nonzero
spectrum of the continuous polynomial operator. For example, restrict
the tensor product of the single-link polynomial spaces of degree
\(5l\) to the grid. The restriction is isometric because products
are integrated exactly. The kernel lies in the tensor square of that
space, annihilates its orthogonal complement and acts by the same
matrix on the restricted space. The grid operator also vanishes on
the complement there. Exactness on polynomials suffices, even if
the site rotations do not preserve the grid.

Strip the common factor \(c_0=e^{-12\beta N}\) from
\(\widetilde T\), obtaining the rational positive kernel \(T_0\) on
a weighted finite space with probability weights w. The exponent
counts \(6N\) magnetic half factors and \(3N\) full electric factors.
Write all kernels against w. Composition uses the weights at the
intermediate points, traces use them at the diagonal, and all matrix
operations on pointwise kernel values can be performed without taking
square roots of w. The tilded eigenvalues and traces are restored by
multiplying by \(c_0\) and \(c_0^j\), respectively.

### 3. A deterministic selection inequality

On the finite space put
\[
   K=T_0^b/\operatorname{Tr}T_0^b,\quad \sigma=\|K\|=1/\widetilde M_b,
    \quad \alpha=\operatorname{Tr}K^2\in[\sigma^2,\sigma],
    \qquad \tau=\frac{\varepsilon\alpha}{64p}.
\]
Here K denotes a kernel, whereas \(K_j\) denotes the log cost.
With a list X of points define
\[
   G=K(X,X),\quad W(x)=K(x,X),\quad
   A=W G^{-1} W^*,\quad R=K-A.                                      \tag{7}
\]
For an empty list set \(A=0\). The columns of W are kernel sections.

Both \(A,R\) are positive semidefinite by orthogonal projection
of the kernel features. Stop when \(s=\operatorname{Tr}R\le\tau\).
Otherwise select a point x with
\[
       R(x,x)>0,\qquad
       \frac{R^2(x,x)}{R(x,x)}\ge\frac{\operatorname{Tr}R^2}{s}.
                                                                    \tag{8}
\]
Here \(R^2\) is the operator square. The selection is possible
since the left side averages to the right with weights \(w(x)R(x,x)/s\).
If \(R(x,x)=0\), positivity also gives \(R^2(x,x)=0\).
Implement (8) by specifying the coordinates of x one at a time.
For a prefix take the ratio of the two averages over its remaining
product weights. The parent ratio is a weighted average of child
ratios with weights proportional to the child denominators times
the next grid masses. Take a maximizing child with positive
denominator. No extremum over complete slices is needed.

The new G is invertible by its positive Schur complement.
The residual update subtracts the kernel
\(R(\cdot,x)R(x,\cdot)/R(x,x)\) from R. In particular s falls
by the left side of (8). If the tail of the spectrum of K past
index d is at most \(\tau/2\) in sum, the same holds for R by
\(R\preceq K\). While \(s>\tau\), at least \(s/2\) is in the
first d eigenvalues of R, so (8) is at least \(s/(4d)\). Starting
from \(s=1\), the selection ends within
\[
                  \lceil4d\log(1/\tau)\rceil
\]
points. This uses no lower estimate on the smallest selected pivot.

For \(u_i=\widetilde\lambda_i/\widetilde\lambda\) the ordered eigenvalues
of K are \(u_i^b/\widetilde M_b\). Hence for any d
\[
       \sum_{i>d}\frac{u_i^b}{\widetilde M_b}
       \le\frac{\widetilde M_h}{\widetilde M_b}
                      \left(\frac{\widetilde M_h}{d}\right)^{(b-h)/h}.
\]
Use \(u_i^h\le\widetilde M_h/i\). Since
\(\alpha=\widetilde M_{2b}/\widetilde M_b^2\), a sufficient d is
\[
 d=\left\lceil\widetilde M_h
        \left(\frac{128p\,\widetilde M_h^2}{\varepsilon}\right)^{h/(b-h)}
          \right\rceil .
\]
Indeed \(\widetilde M_b\le\widetilde M_h\) and \(\widetilde M_{2b}\ge1\).
Together with (6), \(\alpha\ge\widetilde M_h^{-2}\) and the stopping
bound this proves (2). No calculation of d enters the stopping rule.

### 4. What the finite spectrum certifies

Obtain the positive eigenvalues \(a_i\) of A, counted with
multiplicity, as the generalized eigenvalues of the symmetric
definite pencil
\[
                         (K^2(X,X),G).
\]
Indeed \(W^*W=K^2(X,X)\). Invertibility of G implies independence of
the W columns since evaluation on X gives G. Let \(a_i=0\) beyond
the selected rank. Use as a comparison list
\[
             \xi_i=\widetilde Z_b^{1/b}a_i^{1/b},\qquad
                    0\le\xi_i\le\widetilde\lambda_i\le\lambda_i(T).
\]
The common factor drops out of all requested outputs.

For every integer \(b\le j\le2m\), set \(z=j/b\). The missing
weight is bounded by
\[
 \begin{split}
 0\le 1-\sum_i\xi_i^j/Z_j
       &\le j\rho+\frac{z\tau}{\sigma}\le\varepsilon/16,\\
 0\le 1-(\xi_1/\lambda)^j
       &\le j\rho+\frac{z\tau}{\sigma}\le\varepsilon/16 .           \tag{9}
 \end{split}
\]
For the first line (6) pays \(j\rho\). The list at power b after
normalizing by \(\widetilde Z_b\) loses a total at most \(\tau\)
by (7). Raising every entry to the power z costs at most
\(z\sigma^{z-1}\tau\), while the uncompressed sum is at least
\(\sigma^z\). The second line uses (6) on the top eigenvalue and
the same argument on the first entry alone. The last inequality
uses \(z\le2p\) and \(\alpha\le\sigma\).

Consequently with
\[
 \widehat K_m=2\log\sum_i a_i^p-\log\sum_i a_i^{2p},\qquad
 \widehat M_m=\sum_i(a_i/a_1)^p
\]
both log costs have errors at most
\(2[-\log(1-\varepsilon/16)]\le\varepsilon/4\).
Here one uses the one-sided losses in (9). In particular the
\(\ell^1\) error between the normalized lists of jth powers is
at most \(\varepsilon/8\), by first dividing both unnormalized
lists by \(Z_j\) and then normalizing the second.

A further consequence concerns counts at individual energies. Scaling
a weight list by its own top element gives the physical energies
\(E_i=m\log(\lambda/\lambda_i(T))\) and the approximate energies
\(\widehat E_i=p\log(a_1/a_i)\). An absent eigenvalue has infinite
energy. The normalized one-step ratios admit the bound
\[
  \left| e^{-E_i/m}- e^{-\widehat E_i/m}\right|
           \le \rho+\left(\frac{\tau}{\sigma}\right)^{1/b}.
\]
Indeed \(\|T-\widetilde T\|\le\rho\lambda\) by the pointwise bound
tested on absolute values. Use ordered eigenvalues and (6) to
control the normalized one-step change by \(\rho\). Apply the same
argument at power b to K and A using \(\|K-A\|\le\tau\). Finally
use the scalar Hölder continuity of the bth root.

For the low window there is a better estimate. For any \(E_*>0\)
put \(a_*=b\rho+\tau/\sigma\le3\varepsilon/(128p)\).
If \(a_*e^{E_*/p}<1\), then whenever
\(\min(E_i,\widehat E_i)\le E_*\),
\[
       |E_i-\widehat E_i|\le -p\log(1-a_* e^{E_*/p}).               \tag{10}
\]
Indeed first take the bth power of the one-step comparison with
\(\widetilde T\) at cost \(b\rho\), then add the error \(\tau/\sigma\).
The larger powered ratio is at least \(e^{-E_*/p}\). Thus (10)
brackets low-energy counts by two shifted thresholds while preserving
multiplicities. A threshold coincident with a true eigenvalue may still
need its own decision margin.

### 5. How to pay all queries

For (7)–(8) use \(K^2(x,y)=T_0^{2b}(x,y)/(\operatorname{Tr}T_0^b)^2\),
\(W_2(x)=K^2(x,X)\) and \(J=K^2(X,X)\). Expanding gives
\[
 \begin{split}
 R(x,x)&=K(x,x)-W(x)G^{-1}W(x)^*,\\
 R^2(x,x)&=K^2(x,x)-2W_2(x)G^{-1}W(x)^*
             +W(x)G^{-1}J G^{-1}W(x)^* .                            \tag{11}
 \end{split}
\]

Every required average in (11) is over a product measure with
some spatial links of x fixed. The coefficients are ordinary matrix
entries known from the selected points. In each remaining summand
there is a cylinder of length b or \(2b\), or a pair of cylinders
whose combined length is at most \(3b\) and whose common end is x.
Identify the common end, sum its free coordinates once, and keep
the fixed ones pinned. Empty prefixes give all needed traces.
Thus it is enough to charge the contractions with arbitrary partial
pins at that spatial slice. A denominator such as
\((\operatorname{Tr}T_0^b)^2\) is computed separately. The spatial
output in the pencil requires only lengths b and \(2b\).

The summands before the matrix combinations in (11) are finite
spin sums. Each step uses the spatial labels, the site-gauge
labels for that step, and at most one binary half-translation choice.
For the optional translation, enumerate the at most \(2^{3b}\)
strings of these choices. Sweep in a spatial direction perpendicular
to the shift. The spatial square factors and the electric factors
involve labels only in one plane or two adjacent planes in the sweep.
The other two spatial directions, the time layers and, when necessary,
the two cylinders fit in one plane with at most \(C bm^2\) labels.
Keeping the first plane for periodic closure, sum over each new plane
against the previous one. Assign each fixed weight once. All point
pins restrict the ranges of the corresponding labels. The number
of operations is bounded by
\[
         \operatorname{poly}(m,B)\exp(C bm^2\log B)                 \tag{12}
\]
per summand. The conditional choices in §3 scan polynomially many
child labels at each of the \(3N\) positions. All summand counts,
chosen pairs and updates require only polynomially many such calls in
\(m,B,k\).

### 6. Bit and rounding costs

After stripping \(c_0\) all local values are rational. The local
tables have polynomial size in B since each interaction has bounded
arity. Their entries have polynomial bit length in B and the input
length by §1 and the sums through l. Clear one common denominator for
the local tables. A partial sweep uses at most \(C b N\) factors
per term and sums at most \(B^{C b N}\) terms. Thus it admits a
common denominator given by a corresponding power of the local
denominator, with numerator bit lengths polynomial in the input
length, m and B. This argument applies also to the final sums over
any translation choices. Shared normalizers are then rational of
polynomial bit length.

Use the original selected entries to form every G and J. Recompute
inverses if needed. Clearing matrix denominators and bounding minors
by the determinant expansion gives polynomial bit length in
\(m,B,k,\operatorname{bits}(\beta)\). Gaussian elimination can use
ratios of such minors through the Schur complements. Hence (11),
all sign comparisons and the stopping rule are exact within this
bit cost per operation. There is no conditioning assumption on G.

For the outputs, \(J-tG\) at rational t has positive inertia equal
to the number of \(a_i>t\) since \(G>0\). Use exact symmetric
elimination, with a two-by-two off-diagonal pivot if all remaining
diagonal entries are zero and an off-diagonal entry is nonzero. A
vanishing remaining block contributes only zeros. Congruence and
the same minor bounds give polynomial bit cost. Bisection on
\([0,1]\) then brackets the entire ordered list with multiplicities.
The smallest eigenvalue is at least \(2^{-P}\) for a computable
polynomial bit bound P. Indeed \(\det J/\det G>0\) is the product
of the eigenvalues, each at most one, and the determinant ratio has
the stated bit bound.

Compute log eigenvalues and hence log weights at the desired powers
to error at most \(\varepsilon/256\) on each powered entry. The
loss factor in the precision is at most \(2m\). For instance one can
bound rational powers by integer powering and bisection of a bth root,
then take logarithms after binary scaling into \([1,2]\) via the series
for \(2\operatorname{atanh}((x-1)/(x+1))\). All absolute bit precision
requirements are polynomial by the preceding lower bound. Positive
sums preserve the relative bounds. In particular enclose each of
\(\log\sum a_i^p,\log\sum a_i^{2p},p\log a_1\) to error at most
\(\varepsilon/64\). Adding the §4 errors fits intervals of length
\(\varepsilon\), and normalizing similarly gives the stated total
list error with zeros beyond k. This completes the finite algorithm.
Combining the polynomial costs, (12) and (2) gives (1).

### 7. Cost on a physical return and control of the signed response

Assume \(m\ge\beta\to\infty,\ \log m\asymp\beta\).
With \(b=\lceil\beta^4\rceil,\ v=\lceil100\beta N\rceil\), one has
\(\log B=O(\log m)\) and \(bm^2\log B=o(N\beta^{-A})\) for each
fixed A. The growth in b is small relative to the target physical
time. For \(h=\lceil20\beta^{1/4}\rceil\), SEED71qvzl (3) gives
\(F=O(N\beta^{-1/12}\log\beta)\). The other term involving h in (1)
is \(O(N\beta^{-11/4})\). This proves the first claimed rate.

On the separate R354 (2) hypothesis, \(h=\lceil\sqrt\beta\rceil\)
gives cost logarithm \(O(N\beta^{-3/2}\log\beta)\) apart from the
polynomial factors. On R404 (3) take
\(a=\lfloor\beta^{2/3}/\log^7\beta\rfloor,\ h=2\lceil3a/4\rceil\)
to get (3). Here \(hv/(b-h)=O(N\beta^{-7/3})\). For these two uses
bound F by \(K_h\) of the full transfer. Restricting to the even
sector at fixed spatial side can only decrease F. For fixed final
precision one can instead take \(b=2h\) in all three comparisons.

The same spectral construction can be read on the continuous space.
Use the selected polynomial kernel sections in (7), extended by their
actual polynomial values, and put
\[
                      \widehat C=\widetilde Z_b^p A^p .
\]
All required Gram products are exact by §2. We prove, with the above
high precision,
\[
                  \|T^m-\widehat C\|_1
                                   \le\lambda^m e^{-40\beta N},     \tag{13}
\]
where this norm is trace norm. For the first approximation (5),
\[
    \|T-\widetilde T\|_1
       \le \|T-Y\|_1+\|Y-VYV\|_1
       \le3\rho Z_1 .
\]
The positive semidefinite difference \(T-Y\) has trace bounded from
the pointwise diagonal comparison. For the second term telescope the
two multipliers, each within \(\rho\) of identity. Since \(Z_1\le1\)
and \(\lambda\ge e^{-12\beta N}\) by the raw pointwise bounds, the
error of the mth powers divided by \(\lambda^m\) is at most
\(3m\rho e^{12\beta N}\) by telescoping.

The remaining error after the same division is at most
\[
  \sigma^{-p}\|K^p-A^p\|_1
                \le C p\,\sigma^{-1}\operatorname{Tr}R\le C\varepsilon .
\]
Here \(A/\sigma,K/\sigma\) are contractions. The fractional power
argument in SEED71qvzsa §6 holds in trace norm for their difference.
Indeed, for exponent \(1+a,\ 0<a<1\), integrate
\(x^2/(y+x)\) against \(y^{a-1}dy\), dividing by the integral
of \(1/(y+1)\) with that weight. For \(y\le1\) use
\(x-y+y^2/(y+x)\) and the resolvent identity. For \(y\ge1\)
telescope the two x factors and the resolvent. The integrand
difference has trace norm at most \(6/(1+y)\) times the original
trace norm difference, and integer powers telescope as usual.
This proves (13), since \(2^{-100\beta N}\) absorbs the displayed
losses.

For sufficiently large \(\beta\) the right side in (13) is at most
\(\lambda^m\beta^{-140N}\). The argument of SEED71qvzl (2) now applies
with the same \(K_C(t)\) and \(\widehat C\) from these sections.
It compares the entire signed derivative in integrated absolute
error, including the interior of the small-time window. The value
of that integral for the approximating operator is a separate issue.

## Not done

**GAP.** The procedure supplies an enclosure at one specified regulator.
The complexity bound is asymptotic and still enormous. There has been
no evaluation of a passing physical count. To infer a continuum gap
by this program one must still obtain thermal bounds on the requisite
ordered physical returns and apply the attachment with its source
and reconstruction hypotheses.
