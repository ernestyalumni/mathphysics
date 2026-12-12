# YM-R145 | A full Wilson purity test from correlations across two layers

## Result

On one torus weaken the electric plaquettes on two distinct time steps. The squared angular speed of a normalized transfer kernel equals the connected correlation of these two plaquette sums when their strengths are equal.
For any \(m\ge2\), a bound on the integral of this speed implies the full cost bound \(K_m\le q\) by (5). No slab kernel or partition ratio is required as input.
The signed test \(F\le q/2\) in (6) uses the exact rank-one overlap, and is implied by (5). When that signed integral is accessible, it gives the stronger uncorrected test. Both can fail at arbitrarily small \(K_m\).
Finitely many ordinary cut-torus moments can strengthen the test for even \(m\).
The angle threshold is sharp for the class of finite positive transfer matrices of unbounded rank. The binary threshold needs a rank restriction.
A second construction uses two copies with direct and crossed time links. Its full angle has cosine \(e^{-K_m}\).
The cutoff-uniform physical correlation estimate remains open.

## Labels

**conjectured** for the finite paper proofs, including the two appendices `ledger/evidence/YM-R145/moments.md` and `ledger/evidence/YM-R145/replicas.md`. The algebraic examples concern transfer matrices. They do not assert that the bounds are attained on a four-dimensional Wilson torus.

## Evidence

### 1. A single-copy observable

Let \(m\ge2\) be an integer, \(B=2m\), and fix the spatial torus \((\mathbb Z/B)^3\). At one common bare coupling \(\beta\ge0\), let \(Z_j\) denote the ordinary Wilson integral for time period \(j\) on this **same** spatial torus. Every positive link has its own normalized Haar variable in a compact matrix group with a fixed unitary representation of dimension \(d\). Use the price \(P(U)=1-\Re\operatorname{Tr}(U)/d\) in that representation, one plaquette per base and unoriented coordinate plane, and the weight \(e^{-\beta\sum P}\). Define
\[
                       K_m=2\log Z_m-\log Z_{2m}.
\]

In the period-\(m\) torus choose layers \(A\) and \(B'\) in that cyclic order, with \(a,b\) ordinary steps in the two gaps, so \(a+b=m-2\), \(a,b\ge0\). For near-opposite layers take \(a=\lfloor(m-2)/2\rfloor,\ b=m-2-a\). Write \(H_A,H_{B'}\) for the sums of prices of time-space plaquettes on those layers. Each is a sum of \(3B^3\) prices in \([0,2]\). For \(s,t\in[0,1]\), at the two chosen steps give those plaquettes respective strengths \(s\beta,t\beta\). All other plaquettes, including all spatial plaquettes, keep strength \(\beta\). Let \(\mathcal Z(s,t)\) be this integral and \(\mathbb E_{s,t}\) its normalized expectation. The observable of interest is
\[
 c(s,t)=\beta^2\operatorname{Cov}_{s,t}(H_A,H_{B'}),\qquad
                 g(s)=c(s,s).                                     \tag{1}
\]
No endpoint variables are conditioned on. The center subtraction uses that same modified torus in both factors. We will prove \(g(s)\ge0\), including at \(m=2\).

### 2. The Gram formula and its normalization

Let \(\nu\) be spatial product Haar measure. For neighboring spatial configurations \(X,Y\), let \(V(X)\) be the spatial sum of prices, \(w(X)=e^{-\beta V(X)/2}\), and
\[
 T_s(X,Y)=w(X)w(Y)\int e^{-s\beta H(X,g.Y)}\,dg,\quad
 H(X,Y)=\sum_{x,i}P(X_i(x)Y_i(x)^{-1}),\quad
 (g.Y)_i(x)=g(x)Y_i(x)g(x+e_i)^{-1}.
\]
Here \(dg\) is probability Haar for one time link per spatial site. Inside the integral the plaquette word is \(X_i(x)g(x+e_i)Y_i(x)^{-1}g(x)^{-1}\). Composing time steps integrates every time link once and supplies both spatial half weights at each slice. The operators are self-adjoint, Hilbert–Schmidt and positive semidefinite. Indeed \(\Re\operatorname{Tr}(UV^*)/d\) is a real Gram kernel, so exponentiation with a nonnegative coefficient preserves positivity by the power series. The link products and endpoint weights preserve it as well. The simultaneous gauge invariance of the resulting kernel makes the one-sided gauge average equal to the double average with independent gauges, preserving positivity. This argument averages over the site gauges. For fixed time links the electric kernel can even fail to be symmetric. The angle proof requires the positivity of \(T\) for the spectral powers and the endpoint spectrum. Intermediate \(T_s\) need only the symmetry, differentiability and integrability used below. Every integrated Wilson kernel here is strictly positive pointwise. Write \(T=T_1\). In particular \(T_0=w\otimes w\) has rank one.

Use the real Hilbert–Schmidt space of operators on \(L^2(\nu)\) and define
\[
 X_s=T^{a/2}T_s T^{b/2},\qquad
 n_s=\frac{X_s}{\|X_s\|_2},\qquad
 \mathcal Z(s,t)=\langle X_s,X_t\rangle_2
                 =\operatorname{Tr}(T_s T^a T_t T^b).              \tag{2}
\]
Fractional powers use the nonnegative spectral calculus, and a zeroth power is the identity. The inner-product identity follows by multiplying \(X_s^* X_t\) and using cyclicity on a trace-class product. The trace is the integral around the indicated cycle, by grouping it into two Hilbert–Schmidt kernels and integrating their product. At \(m=2\) we have \(a=b=0\). The two layers share both spatial slices, but each has its own time links, and the trace is precisely the integral of \(T_s(X,Y)T_t(Y,X)\). The two distinct couplings multiply **different** plaquette sums. There is no mixed derivative of the log weight. The case \(m=1\) would lack two distinct layers.

Differentiation of the bounded finite-volume integrals gives \(\partial_s\partial_t\log\mathcal Z(s,t)=c(s,t)\). The factors \(\|X_s\|_2,\|X_t\|_2\) depend on only one argument each. Thus the same mixed derivative applies to \(\log\langle n_s,n_t\rangle_2\). On the diagonal \(\langle n_s,n_s\rangle_2=1\) and \(\langle n_s',n_s\rangle_2=0\), so
\[
                        g(s)=\|n'_s\|_2^2\ge0.                    \tag{3}
\]
All derivatives exist in Hilbert–Schmidt norm by the bounded plaquette prices and the bounded flanking powers in (2). The formula concerns the connected **total** correlation between the two layers. It does not impose a sign on the individual summands or every off-diagonal \(c(s,t)\).

At zero strength the chosen layer's time links are independent Haar, even conditional on all remaining variables. Let \(d_0\) be the dimension of the invariant subspace in the representation. Since a spatial edge has distinct endpoints, each of its two time links averages to the orthogonal projection onto that subspace. All representation matrices act there as the identity. Thus the conditional mean of the electric sum is the constant \(3B^3(1-d_0/d)\). Consequently \(c(0,t)=c(s,0)=0\) and \(g(0)=0\).

### 3. The threshold for any rank

The endpoint \(n_0\) is a rank-one unit vector in this operator space. Its two factors are normalizations of \(T^{a/2}w\) and \(T^{b/2}w\). The other endpoint is \(n_1=T^{m/2}/\sqrt{Z_m}\). Let \(r=\langle n_0,n_1\rangle_2>0\). The angle satisfies
\[
            \arccos r\ \le\ \ell=\int_0^1\sqrt{g(s)}\,ds .          \tag{4}
\]
In fact, with \(u(s)=\langle n_0,n_s\rangle_2\), subtract \(u(s)n_s\) from \(n_0\) when pairing with \(n'_s\) to get \(|u'|\le\sqrt{1-u^2}\,\|n'_s\|_2\). Apply this to the derivative of \(\arccos((1-\eta)u(s))\) and let \(\eta\downarrow0\).

Order the nonnegative eigenvalues of \(T\) by decreasing size and put \(p_i=\lambda_i^m/Z_m\), so \(\sum_i p_i=1\). The largest singular value of \(n_1\) is \(\sqrt{p_1}\). Its inner product with any unit rank-one operator is at most \(\sqrt{p_1}\) by Cauchy. Therefore
\[
       e^{-K_m}=\frac{Z_{2m}}{Z_m^2}=\sum_i p_i^2
          \ \ge\ p_1^2\ \ge\ r^4 .
\]
For any \(q>0\),
\[
 \boxed{\quad \ell\le\arccos(e^{-q/4})\quad\Longrightarrow\quad K_m\le q.\quad}   \tag{5}
\]
One can replace \(\ell\) by the upper bound \((\int_0^1g(s)\,ds)^{1/2}\). No assertion \(r\ge\cos\ell\) for arbitrarily large \(\ell\) is used. Only lengths below \(\pi/2\) are needed in (5).

### 4. A signed alternative and the scale of the remaining estimate

The exact rank-one overlap is available from local action observables alone. Define
\[
 \begin{split}
 F &=\int_0^1\int_0^1 c(s,t)\,ds\,dt\\
   &=\log\frac{\mathcal Z(1,1)\mathcal Z(0,0)}
                   {\mathcal Z(0,1)^2}=-2\log r\ge0\\
   &=2\beta\int_0^1
       \big(\mathbb E_{0,t} H_{B'}-\mathbb E_{t,t} H_{B'}\big)\,dt . \tag{6}
 \end{split}
\]
The first identity follows by integrating the mixed derivative and symmetry of (2). For the last integrate the derivative of \(\log\mathcal Z(t,t)-2\log\mathcal Z(0,t)\) and use equality of the two first derivatives on the diagonal. Thus \(K_m\le2F\). A proof of \(F\le q/2\) would suffice. Upper bounds on both means separately need not control the cancellation in their difference.

For \(\ell<\pi/2\), the exact ordering is
\[
             K_m\le 2F=-4\log r\le -4\log\cos\ell .
\]
Thus (5) implies \(F\le q/2\), and the latter needs just the signed first-moment difference in (6). For examples separating the tests, see `notes/YM-R145r-review-record.md`. This comparison concerns the raw path only. The cut rotations of YM-R145b change the endpoint vectors used to bound the same singular values.

More explicitly let \(h_D(x)\) be the sum of the three mixed prices at site \(x\) of layer \(D\). Spatial translations give
\[
 g(s)=\beta^2 B^3\sum_{z\in(\mathbb Z/B)^3}
                 \operatorname{Cov}_{s,s}(h_A(0),h_{B'}(z)).
 \tag{7}
\]
The signed sum is at zero spatial momentum. A sufficient average bound on the integrated sum in (7), including the \(\beta^2\) factor, is \(B^{-3}\arccos(e^{-q/4})^2\). Equivalently the spatially averaged covariance including \(\beta^2\) needs scale \(B^{-6}\) with that coefficient. This is a quantitative target, without a proof that it holds.

For a deterministic quadrature error bound, put \(M=6B^3\). Differentiating \(c\) in either argument gives \(-\beta^3\) times the expectation of a product of three centered sums, one repeated. Each partial derivative is bounded by \(\beta^3 M^3\) in absolute value. Thus a uniform \(j\)-by-\(j\) midpoint average approximates \(F\) to error at most \(\beta^3M^3/(2j)\) since the average distance to a cell midpoint in each coordinate is \(1/(4j)\). The same bound applies to the \(j\)-point midpoint average of \(g\) for \(\int g\), using \(|g'|\le2\beta^3 M^3\). The resulting number of cells for a fixed absolute tolerance may be impractical. These bounds control parameter discretization only. They do not estimate any Gibbs average.

### 5. Is the binary answer sharp?

If the positive rank of \(T\) is at most \(D\ge2\), Cauchy gives
\[
       \sum_i p_i^2\ge p_1^2+\frac{(1-p_1)^2}{D-1}.
\]
The right side increases on \(p_1\ge1/D\). For \(\ell\le\arccos(1/\sqrt D)\) this yields the bound \(\cos^4\ell+\sin^4\ell/(D-1)\). For \(D=2\) and \(0<q<\log 2\), a sufficient threshold is
\[
               \ell\le\tfrac12\arcsin\sqrt{2(1-e^{-q})}.
\]
For unrestricted rank, \(\sum_{i>1}p_i^2\le(1-p_1)^2\), so adding the entire squared tail as a **lower** bound would be an error.

Here is a positive transfer family attaining these statements. On \(D\) states let \(T_s(x,y)=\exp(s\gamma\,\mathbf1_{x=y})\), \(\gamma>0\), with counting measure. Its two eigenvalues are \(e^{s\gamma}+D-1\) on constants and \(e^{s\gamma}-1\) on the orthogonal complement of dimension \(D-1\). Write \(z_s\) for their smaller-to-larger ratio. In the orthonormal basis of the two normalized projection matrices, \(n_s\) lies at angle
\[
            \arctan(\sqrt{D-1}\ z_1^{(m-2)/2} z_s).
\]
This angle increases from zero, so its final value equals \(\ell\). The associated purity is exactly \(\cos^4\ell+\sin^4\ell/(D-1)\). At any fixed \(0<\ell<\pi/2\) choose \(D-1>\tan^2\ell\) and then \(z_1=(\tan^2\ell/(D-1))^{1/m}\), realized by a unique \(\gamma>0\). Sending \(D\to\infty\) proves sharpness of the rank-free angle estimate in this class. The two-state example attains the binary threshold. No such two-state reduction was assumed for Wilson fields.

At small \(q\), the squared thresholds expand as \(q/2-q^2/24+O(q^3)\) for unrestricted rank and \(q/2+q^2/12+O(q^3)\) for binary rank. Expand the two costs \(-4\log\cos\ell=2\ell^2+\ell^4/3+O(\ell^6)\) and \(-\log(\cos^4\ell+\sin^4\ell)=2\ell^2-2\ell^4/3+O(\ell^6)\) and invert. Thus even the binary improvement in squared threshold starts only at second order.

### 6. Two further tests and the physical quantifiers

For even \(m\), choose even \(a,b\) with \(a+b=m-2\) and difference at most two. The first appendix shows that a finite matrix \(C\) of moments from the cut torus improves the upper bound to
\[
                K_m\le 2F-\log\operatorname{Tr}((CC^\top)^2).       \tag{8}
\]
Use **the same gaps** for \(F\) and \(C\) in (8). If \(m=4k\), one choice is \(a=2k-2,\ b=2k\), replacing the odd balanced gaps in §1. For \(m=4k+2\), take \(a=b=2k\). A complete basis recovers the exact cost. The second appendix gives an alternative path which requires no spectral rank approximation, using correlations of gauge-invariant plaquette sums on two copies.

For the interface in YM-R56, fix a positive integer physical \(L\) before the original ordered filter, take \(m=L\) times the mesh denominator, and use the common coupling of that regulator. Require the chosen test with \(q=1/45\) and \(\beta\ge0\) frequently in the original order, with period index outside and mesh index inside. Thus arbitrarily large period indices must each admit arbitrarily far mesh indices satisfying the test. If using (8), require even \(m\) on those indices. Relabeling the axes of the box preserves the isotropic action and product Haar, so each choice of the short direction has the same cost. The original period and continuum attachment hypotheses would still be needed. No substitutions of other couplings or outer-period geometries have been made.

### 7. Source inspection

For the standard transfer and target see `notes/YM-R54-unequal-wilson-transfer.md` and `notes/YM-R56-original-wilson-seed-to-band.md`. The period and mesh order is stated in `notes/YM-O09-claude-series-review.md` at line 34. The earlier YM-R28 covariance uses pinned endpoints and an interior interpolation. Equations (1)–(7) here use unconditioned expectations with two modified **steps** of a single torus. The open-strip input of YM-R57 instead uses a partition ratio involving a variable dressing. The packet is `tasks/YM-R145.md`. Inspection of these background statements from the plan folder used

```sh
sed -n '1,15p' notes/YM-R54-unequal-wilson-transfer.md
sed -n '1,24p' notes/YM-R56-original-wilson-seed-to-band.md
sed -n '34p' notes/YM-O09-claude-series-review.md
sed -n '1,44p' notes/YM-R28-boundary-covariance.md
sed -n '1,31p' notes/YM-R57-one-open-ratio.md
```

The proofs above are analytic. No additional numerical output is used.

## Not done / not checked

**GAP:** No sufficiently small uniform bound on the signed layer correlations has been proved along the physical regulators. No rank bound is available for the Wilson transfer that would justify using the binary threshold. There is no simulation, formal certificate, or conclusion about a physical mass gap.

## Resume here

Compare the signed criterion here with the variational criterion in `notes/YM-R145b-cut-rotations.md`. Establish a uniform bound on at least one of the relevant observables before using any threshold.
