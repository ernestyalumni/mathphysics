# YM-R552aa. How many earlier translates suffice for the cumulative test?

## Result

For the returned filtered vector, restrict the R552z probe at
\(n=2^k\) to translates of depths \(0,\ldots,\lfloor n l_k\rfloor\).
If \(\sum_k l_k^2=\infty\), a fixed share is always possible at
arbitrarily late such depths. No edge regularity is needed.
Thus the cumulative test on these short probes still characterizes
the edge with threshold slack. If the sum is finite, an explicit
gapped positive transfer example has summable best shares.
The worst-case criterion concerns the temporal span of one mark.

## Labels

**Conjectured** for the paper theorem and construction, pending
independent review. **Source-claims** for the native interpretation
and the separated Gram test of R552z. No measurement or proof checker.

## Evidence

### 1. A dyadic schedule from ordinary Grams

Take the nonzero returned vector \(v=(1-X)v_f\) of R552y, with
\(X=e^{-tH_{\rm OS}}\), a fixed physical step \(t>0\), and
\(M_j=\langle v,X^jv\rangle\). Write \(\rho\in(0,1]\) for the
upper support of its heat measure. None of the \(M_j\) vanish.
For a probe \(p\) put
\[
 A_n(p)=\frac{|\langle p,X^nv\rangle|^2}{\|p\|^2 M_{2n}},\qquad
 B_n(p)=\frac{|\langle p,X^{n+1}v\rangle|}
              {|\langle p,X^nv\rangle|}.
\]
Count only nonzero overlaps. Given \(0\le l_k\le1\) at \(n=2^k\)
use the span
\[
                 \mathcal P_{d}=\operatorname{span}
              \{v,Xv,\ldots,X^d v\},\qquad d=\lfloor n l_k\rfloor .
\]
If \(\sum l_k^2=\infty\), then for every \(0<q<1\),
\[
 \boxed{\quad
 \rho\le q\quad\Longleftrightarrow\quad
 \text{for every }q<b<1\text{ there are arbitrarily late }k
 \text{ with some }p\in\mathcal P_d,\ A_n(p)>1/8,\ B_n(p)<b .
 \quad}                                                         \tag{1}
\]
In particular \(l_k=1/\sqrt{k\log(k+1)}\), capped at one, works.
The probes use sublinear depth in this example. The cross readings
and normalization still involve long delays.

For a construction put
\[
 Q_n=\frac{M_0 M_{4n}}{M_{2n}^2},\qquad
 R^{2n}=16\,M_{4n}/M_{2n},\qquad
 d_*=\min\left(n,\left\lceil
       \sqrt{\tfrac n2\log(1024 Q_n)}\right\rceil\right).
\]
No upper bound on \(\rho\) is used. For a binomial random variable
\(J\) with \(2n\) trials of probability \(1/2\), take
\[
 P(x)=R^n\mathbb E\!\left[
    \mathbf1_{\{|J-n|\le d_*\}}
          T_{|J-n|}(2x/R-1)\right],
\]
where \(T_j(\cos u)=\cos(ju)\). With the indicator removed this
is \(x^n\) by the binomial expansion of \(\cos^{2n}(u/2)\) and
polynomial continuation. On \([0,R]\) the error is at most
\(2R^n e^{-d_*^2/n}\), or zero when \(d_*=n\). Indeed
\(\mathbb E e^{s(J-n)}=\cosh^{2n}(s/2)\le e^{ns^2/4}\)
and one optimizes both exponential tails. Above \(R\), all
Chebyshev terms are nonnegative by the hyperbolic cosine formula,
so \(0\le P(x)\le x^n\). The squared error in the heat measure
divided by \(M_{2n}\) is therefore at most
\[
 64 Q_n e^{-2d_*^2/n}+\frac{M_{4n}}{R^{2n}M_{2n}}\le1/8           \tag{2}
\]
when \(d_*<n\), and zero otherwise. This also handles \(R>1\).
For \(p=P(X)v\), the squared distance to its span gives
\(A_n(p)\ge7/8\).

Let \(a_j=j^{-1}\log(M_j/M_0)\). These numbers increase to
\(\log\rho\) by the moment root argument, using any positive mass
above a fixed point below \(\rho\). Thus
\[
 \frac{\log Q_n}{n}=4(a_{4n}-a_{2n}),\qquad
              \sum_{k\ge1}(d_*(2^k)/2^k)^2<\infty.               \tag{3}
\]
The ceiling and constant in (2) cost a summable geometric series.
Consequently the set of \(k\) for which \(d_*>\lfloor n l_k\rfloor\)
has finite sum of \(l_k^2\). On the remaining unbounded set,
\[
 |B_n(p)-\rho|\le
       \frac{\|(X-\rho)X^nv\|}{\sqrt{M_{2n}A_n(p)}}\longrightarrow0 .
\]
This uses concentration under \(x^{2n}\) as in R552y Section 4
and works for **any** moving probes with shares bounded below.
It proves both directions of (1). Alternatively the sufficient
direction follows from R552z (5), with unboundedly many payments
of \(1/8\) at fixed depths and zero elsewhere. For that application
choose a threshold strictly between the returned ratio bound and
the desired final threshold when allowing finite errors.

All data for (1) are separated ordinary Grams. Hold the polynomial
fixed at each chosen finite depth, expand it into time translates
of the same filtered mark, use the conjugate reflection and common
rounding, take the cutoff limit at fixed fitting issued period
and then the same outer return as R552y. One can use any finite
collection of successful depths in that order, then increase the
collection. Equation (3) concerns the returned data. It gives no
uniform moving-support approximation before return. Large signed
coefficients can make the test poorly conditioned. Instead of the
formula for \(P\), the best projection can be sought in the Gram
quotient of the first \(d+1\) translates. A verified witness needs
both overlaps and the norm, with errors on the same combination.
The automatic share does **not** prove \(B_n(p)<b\) for any
particular \(b<1\).

### 2. The converse construction

Suppose now \(\sum l_k^2<\infty\). We construct one abstract
positive transfer with a fixed bounded local mark and a positive
gap. Even **without** the ratio test,
\[
 \sum_{k\ge1}\ \sum_{2^k\le n<2^{k+1}}
                   \sup_{p\in\mathcal P_{\lfloor n l_k\rfloor}}
                       A_n(p)<\infty .                           \tag{4}
\]
This is a statement about the returned temporal Krylov spaces.
We give the infinite operator proof and its realization by finite
ordinary rings. The construction uses no Wilson spectral premise.

Choose positive \(u_k\) such that
\[
 \sum u_k\le1,\quad 2^{-1/4}\le u_{k+1}/u_k\le2^{1/4},\quad
 u_k\ge c k^{-2},\qquad l_k/\sqrt{u_k}\to0.
\]
Indeed take \(b_j\to\infty\) slowly enough that
\(\sum b_j l_j^2<\infty\), by successive tails bounded by \(2^{-r}\)
on which the step weight starts at \(r\).
Convolve \(b_jl_j^2+j^{-2}\) with \(2^{-|k-j|/4}\) over \(j\ge1\)
and rescale by a positive constant. Fix a small constant \(\eta>0\)
specified below. Put
\[
 L_k=\eta 2^k\sqrt{u_k},\quad V_i=\sum_{j\ge1}u_j
             \mathbf1_{\{|i|\le L_j\}},\qquad W_k=\sum_{j>k}u_j .
\]
In particular \(L_{k+h}\ge2^{7h/8}L_k\) for \(h\ge0\).
On \(\ell^2(\mathbb Z)\) take the nonnegative bounded operator
\[
 (Hf)_i=f_i-\tfrac12(f_{i-1}+f_{i+1})+V_i f_i,\qquad 0\le H\le3I .
\]
Let \(w_s=e^{-sH}e_0\), where \(e_0\) is the unit coordinate
at zero. We prove, with fixed positive constants and all large \(k\),
uniformly for \(2^k\le n<2^{k+1}\),
\[
 \begin{split}
 \|w_n\|&\ge\exp[-n(W_k+u_k/4)],\\
 \|\mathbf1_{\{|i|\le L_k/4\}} w_n\|
      &\le C\exp(-c n u_k)\|w_n\| .
 \end{split}                                                    \tag{5}
\]
Thus the late state has exponentially little relative norm within
a radius much larger than the allowed polynomial degree.

### 3. Proof of the two walk estimates

Use the rate-one continuous-time walk \(S_s\) on the integers with
independent right and left Poisson clocks of rate \(1/2\).
The kernel of \(e^{-sH}\) counts paths with weight
\(\exp(-\int_0^s V_{S_r}\,dr)\), by conditioning on the first
infinitesimal time increment and uniqueness of the bounded
generator equation. Its total mass from zero is \(\|w_s\|_1\).

**Lower bound.** Change the two rates to \(e^{\pm h}/2\), where
\(\sinh h=v=A\eta\sqrt{u_k}\), first choosing \(A\) large and
then \(\eta\) small. Here \(v\) denotes the drift in this paragraph.
For large \(k\), \(0<v\le1\). The log density relative to the old
path law through time \(n\) is \(hS_n-n(\cosh h-1)\), so its
expected value under the changed law is at most \(nv^2\).
For any \(R\ge0\), under this new law,
\[
 \mathbb E_v\int_0^n\mathbf1_{\{|S_s|\le R\}}\,ds
                         \le 2R/v+C/v^2.                         \tag{6}
\]
After \(2R/v\) one can bound the probability by \(e^{-cv^2s}\).
Indeed the centered log moment at argument \(-b\) is
\(s[\cosh(h-b)-\cosh h+b\sinh h]\le Cs b^2\) for \(0\le b\le1\),
so use a small fixed multiple of \(v\) and the deviation \(vs/2\).

The outer steps of the potential cost at most \(n W_k\).
The remaining expected potential integral is at most
\[
 \sum_{j\le k} u_j(2L_j/v+C/v^2)
                  \le C_1 n u_k/A+C_2/(A^2\eta^2 u_k).
\]
Here \(u_{k-i} L_{k-i}\le u_k L_k 2^{-5i/8}\).
Choose \(A\) so \(C_1/A<1/32\), then \(\eta\) so
\(A^2\eta^2<1/32\). The last term is \(o(nu_k)\) since
\(n u_k^2\to\infty\). Jensen applied to the path weight times
the reciprocal change of law gives
\(\|w_n\|_1\ge e^{-n(W_k+u_k/8)}\) eventually. Under the original
walk the total mass outside \([-4n,4n]\) is at most
\(2e^{-4n+n(\cosh1-1)}\), by the exponential moment at \(\pm1\).
The same upper bound holds with killing. Cauchy–Schwarz on the
remaining interval proves the first line of (5), since
\(\log n=o(nu_k)\).

**Small central component.** Write \(P_k\) for restriction to
\(|i|\le L_k/4\), and \(s=\theta n\) for a small fixed
\(0<\theta<1\). We show
\[
              \|P_k e^{-sH}\|_{2\to2}
                       \le C e^{-s(W_k+u_k)}.                    \tag{7}
\]
Bound row and column sums separately. Paths remaining in
\([-L_k,L_k]\) pay at least \(s(W_k+u_k)\) in the exponent.
For a maximum absolute position in \((L_j,L_{j+1}]\), \(j\ge k\),
they pay at least \(sW_j\). Their unweighted mass from a fixed
central start, summed over all terminals, is at most
\[
                2\exp[-c\min(L_j^2/s,L_j)] .
\]
This follows by the exponential maximal inequality for the free
walk at parameter a small multiple of \(\min(1,L_j/s)\), using
displacement at least \(3L_j/4\). Explicitly the positive martingale
\(\exp(b(S_r-S_0)-r(\cosh b-1))\) stopped at the crossing gives
the upper tail, and use \(-b\) for the lower tail. For the other
sum start at any site and require the **end** to be central. Any
such path in the shell has a displacement at least \(3L_j/4\)
from its endpoint at some earlier time. The free reversed increments
\(S_s-S_{s-r}\) have the free increment law without conditioning on
the endpoint. Dropping the endpoint condition after this implication
gives the same bound.

For \(j=k+i\), the saving in killing cost relative to the central
term is at most
\[
 s(W_k+u_k-W_j)\le C\theta n u_k 2^{i/4}.
\]
On the other hand
\(\min(L_j^2/s,L_j)\ge c_0\eta^2 n u_k 2^{7i/8}/\theta\)
for large \(k\), since \(L_k\le s\) eventually and \(n<2^{k+1}\).
Choose \(\theta\) sufficiently small after \(\eta\). The residual
shell factors are bounded by \(\exp(-c' n u_k 2^{7i/8})\) times
two and have bounded sum. This proves the claimed row and column
bounds, hence (7) by Cauchy–Schwarz.

Finally log convexity of \(\|w_r\|\) and \(\|w_0\|=1\) give
\[
 \|w_{n-s}\|/\|w_n\|\le\|w_n\|^{-s/n}
                 \le e^{s(W_k+u_k/4)} .
\]
Apply (7) to \(w_{n-s}\) to conclude (5).

### 4. Arbitrary signed combinations at unit time steps

Set \(X=e^{-4I-H}\) on this sector, take the physical step to be
one, and take \(v=F(X)e_0\) with \(F(x)=x(1-x)\), including one
step of initial delay. On \([e^{-7},e^{-4}]\), \(F\) is bounded
above and bounded away from zero. The first line of (5) implies
\(\|w_n\|^{1/n}\to1\), so the heat edge of \(v\) is \(e^{-4}\).

A polynomial in \(X\) has no exact finite propagation. To pay for
large coefficients, the spectral measure of \(X\) at \(e_0\)
satisfies
\[
 \left\|\sum_{j=0}^D a_j X^j e_0\right\|=1
            \quad\Longrightarrow\quad
             \sum |a_j|\le C^{D+1}.                              \tag{8}
\]
Here is a proof. No polynomial of degree \(m\) with leading
coefficient one in \(H\) has norm below \(2^{-m}\) on \(e_0\),
because the coordinate at \(m\) has that magnitude by the unique
shortest walk. This gives infinite spectral support, also for \(X\)
by injectivity of \(x\mapsto e^{-4-x}\). For the monic orthogonal
polynomial of degree \(m\) in \(X\), all roots lie in
\([e^{-7},e^{-4}]\). Indeed if fewer than \(m\) sign changes
occurred in the interval, multiplying by the factors of those
changes would contradict orthogonality by integration against the
positive measure of infinite support. The coefficients are real
by the real Gram construction. Write its roots as \(e^{-4-h_i}\).
At each \(h\in[0,3]\) its absolute value at \(e^{-4-h}\) is
at least \(e^{-7m}\prod|h-h_i|\) by the mean value theorem.
Its norm on \(e_0\) is therefore at least \((e^{-7}/2)^m\).
The sum of absolute monomial coefficients is at most \(2^m\)
by the root factorization. Expand an arbitrary unit polynomial
vector in the resulting orthonormal basis. Each expansion
coefficient has modulus at most one. Summing proves (8).

For any unit probe \(p\in\mathcal P_D\) apply (8) to the polynomial
vector \(F(X)p\) of degree at most \(D+4\) after normalization.
The free-walk exponential tail at time \(j\) gives
\(\|(1-P_k)X^j e_0\|\le 2\exp[-L_k/4+j(\cosh1-1)]\)
by the \(\ell^1\) bound. Thus
\[
       \|(1-P_k)F(X)p\|\le C'\exp[-L_k/4+C''(D+4)] .
\]
For \(D=\lfloor n l_k\rfloor\) we have \(D=o(L_k)\) throughout
the dyadic interval. Move \(F\) onto the probe in the overlap and
use (5). This yields uniformly
\[
 \frac{|\langle p,X^n v\rangle|}{\|X^n v\|}
 =\frac{|\langle F(X)p,w_n\rangle|}{\|F(X)w_n\|}
 \le C(e^{-c n u_k}+e^{-c L_k}).
\]
Both terms are summable even over all integers \(n\), since
\(u_k\ge c k^{-2}\). This proves (4) with no coefficient stability
hypothesis.

### 5. Realization by positive periodic transfer matrices

Here are finite regulators for exactly these returned word Grams.
For integer periods \(P\to\infty\), restrict to sites
\(-P,\ldots,P\) and a binary sign. In the odd sign sector take
\(H_o=4I+H^{(P)}\), the principal restriction of the preceding
operator plus four. In the even sector let \(\phi_i\) be proportional
to \((2+|i|)^{-1}\) on the interval with unit norm. Let \(L_\phi\)
have neighbor entries \(-1/2\), diagonal
\(\sum_{j\sim i}\phi_j/(2\phi_i)\) using only interval neighbors,
and all other entries zero. Set
\[
             H_e=I-\phi\phi^*+L_\phi .
\]
Indeed the form of \(L_\phi\) sums
\(\frac12\phi_i\phi_j|f_i/\phi_i-f_j/\phi_j|^2\) over unordered
edges. Thus \(\phi\) is the sole ground direction of \(H_e\) and
the gap is at least one. The diagonal of \(H_e\) is at most
\(1+3/2\), strictly below that of \(H_o\).

In the original sign basis equal-sign blocks are
\((H_e+H_o)/2\) and opposite-sign blocks \((H_e-H_o)/2\).
All off-diagonal entries of the full matrix are strictly negative,
since the two neighbor entries cancel in the difference leaving
the negative rank-one contribution. Subtracting the Hamiltonian
from a large scalar identity and expanding the exponential proves
strict entrywise positivity of each positive-time transfer. The
transfer also has positive spectrum. Take \(a=1/N\) and the
ordinary trace around the ring of these time steps. The trace
excess above one is at most \(2(2P+1)e^{-P}\).
Use the fixed bounded mark
\(\operatorname{sign}\,\mathbf1_{\{i=0\}}\), where
\(\operatorname{sign}\) denotes the binary coordinate. Acting on
the even ground vector it produces \(\phi_0 e_0\) in the odd
sector, with \(\phi_0\) tending to a strictly positive constant.
Delay by one unit and filter by \(1-\tau_1\).

For any fixed finite list of integer delays the semigroup identity
makes the inner limit exact. In the outer limit replace the long
empty arc by the ground projection. The trace error for a fixed
support of length \(b\) is bounded by a fixed mark norm factor
times \(2(2P+1)e^{-(P-b)}\), with the normalizer tending to one.
On the remaining finite arcs the odd matrix elements converge to
the stated infinite operator by polynomial approximation on the
common bounded spectral interval and finite propagation of powers
of \(H\). Thus the returned two-word Grams are those used above
up to a common positive scalar. These examples concern abstract
reflection-positive rings. They do not impose a Wilson action,
a spatial continuum representation or Lorentz covariance.

### Source record

Relevant readings from the repository root were R552z (1)–(5),
R552t Section 5 for the earlier positive-ring test, and R254 for
comparison with its different Chebyshev filter. The source text
is the output of the following commands.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show fee709671:$N/YM-R552z-spatial-probes.md | sed -n '31,82p;128,145p'
git show 31ff58946:$N/YM-R552t-far-slice.md | sed -n '253,278p'
git show fee709671:$N/YM-R254-spectral-filter.md | grep -n -i Chebyshev
```

## Not done / not checked

**GAP:** The Wilson probe ratio and uniform physical sign remain
open. The converse is for one mark's temporal span after return.
It does not rule out spatial probes, extra marks, adaptive sampling
outside the allowed time span, or additional physical restrictions
on spectral thickness. The example has a gap by construction.
No independent audit, measurement or computational cost estimate.

## Resume here

Review (2) above the rescaling point and the telescoping weight in
(3) independently of the converse. Then check the two directions of
the shell estimate (7), the cost of signed coefficients in (8), and
the finite-ring embedding. A separate possible refinement is to
distinguish the necessary coefficient precision for these probes
from their time depth, using the original reflected Gram errors.
