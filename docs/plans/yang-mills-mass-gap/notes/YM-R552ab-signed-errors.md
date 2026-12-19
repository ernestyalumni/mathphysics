# YM-R552ab. Returned error for signed temporal probes

## Result

An interval check on the ordinary readings certifies a contribution
to R552z or a violation of a proposed returned rate. Repeated
delays can be combined before charging errors. The R552aa construction
has at most exponential amplification of relative moment errors in
its degree. In a gapped example, shortening to order \(n/\log n\)
while retaining a fixed share really costs exponential amplification
in that scale for a componentwise error budget. This last statement
concerns the error model, with no claim of a statistical lower bound.

## Labels

**Conjectured** for the paper bounds pending independent review.
**Source-claims** for the separated return, R552z cumulative criterion
and R552aa walk estimates. All error envelopes below are inputs.

## Evidence

### 1. One finite calculation and exactly what it buys

Take the ordinary unselected future word combination \(f\) with
the delays, reflection, lifts, margins and parity of R552y.
Set \(X=e^{-tH_{\rm OS}}\), \(v=(1-X)v_f\) after return and
\[
 m_j=\langle v_f,X^j v_f\rangle,\qquad
 M_j=m_j-2m_{j+1}+m_{j+2}=\langle v,X^jv\rangle .
\]
Treat the autocorrelation of any fixed complex combination as
one real reading, with the conjugate on the reflected half.
Take cutoff first at a fixed fitting period, then the common
issued outer return. Fix **finitely many** indices for the
following check. Suppose the unfiltered returned entries have
centers \(\widehat m_j\) and radii \(\delta_j\). Sufficient radii
are the sum of an error on the finite ordinary reading, its deviation
from the cutoff limit at this period, and the deviation of that
limit from the specified outer return. Merely knowing that these
limits exist supplies no such finite numbers. If working with
filtered entries directly, use their own envelopes instead.

For a polynomial \(P(x)=\sum_{j=0}^d p_j x^j\) put
\(Z=(1-x)P,\ Y=(1-x)x^n\), and write a bar for conjugating
coefficients only. For each polynomial \(L\) form
\[
 \widehat I(L)=\sum_j L_j\widehat m_j,\qquad
 e(L)=\sum_j |L_j|\delta_j .
\]
This bounds the absolute error by the triangle inequality. For
a real polynomial this is the exact worst error in an independent
interval box. With a justified joint error set use its support
function in the desired real direction, or take the supremum
over phases to bound a complex modulus. Form the following
polynomials **before** applying these operations,
\[
 L_G=\bar Z Z,\quad L_D=Y^2,\quad L_U=\bar Z Y,\quad
 L_V=x\bar Z Y,\quad L_b=(x-b)\bar Z Z.                           \tag{1}
\]
For filtered moments drop the factor \(1-x\) in both \(Z,Y\).
These give the norm squares of \(P(X)v,X^nv\), the overlaps
with \(X^nv,X^{n+1}v\) and the signed Rayleigh test, respectively.
In particular (1) combines all coefficients on the same diagonal
of constant total delay. A common additive error in every unfiltered
entry cancels identically by the double zero at one, and so does
any affine error in the delay index.

Let
\[
 U^-=(|\widehat I(L_U)|-e(L_U))_+,\quad
 V^+=|\widehat I(L_V)|+e(L_V),\quad
 G^+=\widehat I(L_G)+e(L_G),\quad D^+=\widehat I(L_D)+e(L_D).
\]
If \(U^->0\) and \(V^+\le b U^-\), \(0<b<1\), the returned
probe share is at least \((U^-)^2/(G^+D^+)\) with drop at \(b\).
Both upper denominators are then positive by consistency.
Nonsummable such payments over distinct depths suffice for heat
edge at most \(b\), using R552z with arbitrarily small extra slack
on the drop and a fixed loss factor on the shares when passing
back to finite readings for each finite collection. One payment
alone does not suffice. In the other direction,
\[
                  \widehat I(L_b)>e(L_b)                         \tag{2}
\]
refutes edge at most \(b\) on this returned cyclic space. Indeed
the integral of \((x-b)|P(x)|^2\) in the filtered measure is then
strictly positive. A single such paid witness suffices to exclude
that rate, without excluding all positive gaps. For the R105
three-delay test use a single \(1-x\) in the unfiltered integrand
of (2) in place of \((1-x)^2\).

Joint coverage must include whichever probe is selected. If the
coefficients are rounded, one may simply certify the polynomial
with those exact rounded coefficients. There is no need to prove
that it is optimal. A strict interval witness for an individual
combination extends neither to all other combinations nor to a
different return.

### 2. Relative precision and a degree bound

Assume \(v\ne0\) and componentwise **filtered** errors bounded
by \(\epsilon M_j\) relative to the true entries on the used list.
These are positive. A computable sufficient check with symmetric
radii is \(\delta_j\le\epsilon(\widehat M_j-\delta_j)\)
at each positive lower endpoint. Define
\[
 G=\|P(X)v\|^2>0,\quad D=M_{2n},\qquad
 \kappa(P)=G^{-1/2}\sum_j |p_j|\sqrt{M_{2j}}\ge1 .
\]
Cauchy–Schwarz gives \(M_{i+j}\le\sqrt{M_{2i}M_{2j}}\) and
\(M_{i+j+1}\le M_{i+j}\). Thus the absolute errors in \(G,D,U,V\)
are bounded respectively by
\[
        \epsilon\kappa^2 G,\quad \epsilon D,\quad
        \epsilon\kappa\sqrt{GD},\quad \epsilon\kappa\sqrt{GD}.    \tag{3}
\]
For example, if the true normalized overlap is at least \(c>0\)
and the ratio at most \(b-\gamma\), \(0<\gamma<b\), then
\(2\epsilon\kappa(1+b)<c\gamma\) ensures that the conservative
interval test for the drop succeeds. Each endpoint can lose twice
the radius starting from the true value. The certified share is
at least
\[
 \frac{(c-2\epsilon\kappa)^2}
      {(1+2\epsilon\kappa^2)(1+2\epsilon)} .
\]
These are sensitivity estimates. Use Section 1 directly when the
unknown true margins are unavailable.

For the R552aa Chebyshev choice, \(d=d_*(n)<n\),
\(Q=M_0M_{4n}/M_{2n}^2\), \(R^{2n}=16 M_{4n}/M_{2n}\), one has
\[
             \kappa(P)\le
      \frac{4\sqrt Q\,7^d}{1-1/\sqrt8}\le C(7e)^d .               \tag{4}
\]
Indeed log convexity gives
\(\sqrt{M_{2j}}\le\sqrt{M_0}\,R^j\) for \(j\le n\), since
\(R^{2n}\ge M_{2n}/M_0\). The coefficient sum of \(T_j(2x-1)\)
in absolute value is at most \(7^j\), by the recurrence with
multiplier \(4x-2\) and the previous two polynomials. The binomial
weights sum to at most one. Hence the numerator of \(\kappa\)
is at most \(\sqrt{M_0}R^n7^d\), and the reverse triangle inequality
with R552aa (2) bounds its denominator below by
\((1-1/\sqrt8)\sqrt D\). Finally \(\log Q\le2d^2/n\).
If \(d_*=n\) use the exact monomial, with \(\kappa=1\).
Large relative error in the differences defining \(M_j\) may still
arise from small absolute errors in the unfiltered table. Equation
(4) does not control that conversion.

### 3. Why signed compression can require exponential precision

Here is a control for the **independent interval** budget, even
with like delays combined. Use R552aa Sections 2–5 with
\(u_k=c_0/(k+20)^2\), \(c_0>0\) small. The required neighboring
ratios and summability hold. The proof of (5) there needs only these
properties and the lower bound of order \(k^{-2}\). At \(n=2^k\)
write \(L=L_k=\eta n\sqrt{u_k}\asymp n/\log n\).
The returned filtered mark is \(v=F(X)e_0\), up to a fixed scalar,
\(X=e^{-4I-H}\), \(F(x)=x(1-x)\), with \(0\le H\le3I\).
Normalize away that scalar. We show both of the following.

* There are real probes of degree \(O(L)\) and share at least \(7/8\).
* At every fixed degree budget \(d\le C_0 L\), any real probe
  with a fixed positive lower share has
  \[
             \frac{\sum_j |[x^j]P^2|M_j}{G}\ge e^{c L} .          \tag{5}
  \]
  The left side is the exact relative box amplification for \(G\)
  on the filtered entries. The constant \(c>0\) may depend on
  \(C_0\) and the construction.

For existence, recall \(w_s=e^{-sH}e_0\) and
\(W_k=\sum_{j>k}u_j\). For \(r=1,2\) one has
\[
         \log\|w_{rn}\|=-rn W_k+O(nu_k).                         \tag{6}
\]
The lower bound follows from R552aa (5) at \(k,k+1\), respectively.
For the upper bound, start the free walk at zero. A maximum
position in absolute value at most \(L_k\) pays at least \(rn W_k\)
in killing cost. For the shell \((L_{k+i},L_{k+i+1}]\) the saving
is at most \(C n u_k 2^{i/4}\) as in R552aa Section 3.
The probability costs at least \(c n u_k 2^{7i/8}\) in the negative
log, up to an additive \(\log 2\), by the same exponential maximal
bound with time \(rn\). For all sufficiently large \(i\) the second
exponent dominates by at least a factor two. The finitely many
remaining shells each lose at most \(O(nu_k)\) in the exponent.
Summing gives (6), since the positive vector's norm is bounded by
its total mass. The filter is bounded above and away from zero
on \([e^{-7},e^{-4}]\), so
\(M_{2rn}\asymp e^{-8rn}\|w_{rn}\|^2\).
The linear terms in (6) cancel in \(\log Q\), giving
\(\log Q=O(nu_k)\). Thus R552aa gives \(d_*=O(n\sqrt{u_k})=O(L)\)
and the asserted share. Its ratio tends to \(e^{-4}\).

For necessity normalize \(G=1\). Write \(P_k\) for spatial
restriction to \(|i|\le L/4\) in the auxiliary walk. By R552aa
(5), a fixed positive lower share forces
\[
             \|(1-P_k)F(X)P(X)v\|\ge c_1>0                       \tag{7}
\]
eventually. Indeed move the filter of the late vector onto the
probe, as in R552aa Section 4. The normalized late vector is
\(F(X)w_n/\|F(X)w_n\|\). The central part contributes at most
\(C e^{-c n u_k}\) after dividing by \(\|w_n\|\).
On the other hand \(F(X)P(X)v=F(X)^2P(X)e_0\).
For \(0\le j\le C_0 L+4\) the free-walk bound with a small fixed
parameter \(b>0\) gives
\[
 \|(1-P_k)X^j e_0\|
     \le 2e^{-4j}\exp[-b L/4+j(\cosh b-1)]
     \le 2e^{-4j}e^{-c_2 L} .
\]
Choose \(b\) after \(C_0\), using \(\cosh b-1=O(b^2)\).
Expand the fixed filter square. Inequality (7) now implies
\(\sum_j |p_j|e^{-4j}\ge c_3 e^{c_2 L}\).

Put \(r=e^{-4}\). The moment root at this edge yields
\(M_j\ge r^j e^{-o(L)}\) uniformly for \(j\le2d\), by bounding
\(M_j/r^j\) from below at \(\lceil2C_0L\rceil\). Therefore
\[
 \begin{aligned}
 \sum_j |[x^j]P^2|M_j
 &\ge e^{-o(L)}\max_{|z|=r}|P(z)|^2\\
 &\ge e^{-o(L)}\sum_j |p_j|^2r^{2j}
 \ge \frac{e^{-o(L)}}{d+1}\left(\sum_j |p_j|r^j\right)^2 .
 \end{aligned}
\]
The middle inequality integrates around the circle. This proves
(5). In particular a bounded relative budget for the norm based
on independent moment boxes of common relative radius requires
that radius to be exponentially small in \(L\). This is a
lower bound on the box calculation for real probes. Perturbed
entries attaining all adverse signs may violate moment positivity.
It gives no lower bound for a joint spectral fit, a correlated
estimator or the true Wilson return errors.

### 4. A limit of finite upper certificates

Without an additional restriction on the admissible spectra, even
many accurate two-sided entries with **strict** room cannot prove
an upper edge below one. For a compatible unfiltered finite positive
spectral measure with strict slack in finitely many inequalities
on its moments, add an atom of sufficiently small positive weight
at any \(x\in(b,1)\). Every listed moment changes by at most that
weight and the filtered measure gains positive mass since
\((1-x)^2>0\). If total mass is fixed and nonzero, use a sufficiently
small convex mixture with the same total mass instead. This is
a moment control, without a claim of Wilson realizability. It
explains why Section 1 requires a repeated lower certificate for
the upper sign, while (2) can refute a rate with one paid test.

### Source record

The relevant readings are R552aa (1)–(5) and its spatial tail
argument, R552z (1)–(5) and R552y Section 2. The text is available
from the repository root with the following commands.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show 6822032bb:$N/YM-R552aa-temporal-depth.md | sed -n '41,100p;153,168p;285,314p'
git show fee709671:$N/YM-R552z-spatial-probes.md | sed -n '31,82p;128,145p'
git show f80446c98:$N/YM-R552y-marked-cuts.md | sed -n '113,152p'
```

## Not done / not checked

**GAP:** No quantitative Wilson cutoff or outer error, no
nonsummable payments and no physical rate. The independent-box
example addresses the cost of an error bound, with no inference
about required sample size. No runs or independent proof audit.

## Resume here

Check the exact grouping of errors for (1), the norm denominator
in (4), the shell estimate at twice the time in (6) and the
real-polynomial restriction in (5). For a data application use
a simultaneous error set for the actual estimator and pay the
two mathematical returns separately.
