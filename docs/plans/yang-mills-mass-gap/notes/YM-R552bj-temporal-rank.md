# YM-R552bj. A temporal rank obstruction from reflection positivity

## Result

For two separated sets of temporal pins, prediction of a
bounded central time difference vanishes against tests of
subexponential nuclear norm in the product of the marginal
laws and bounded norm in the actual joint law. A nonvanishing
prediction requires exponential separation rank for bounded
accurate predictors. This statement uses the prescribed returns.
It gives no rank bound on the actual predictor and no estimate
for a whole surrounding shell.

## Labels

**Conjectured** for the paper argument pending review.
**Source-claims** as in R552ai, R552am and R552bf. This
uses ordinary reflection positivity and the local seed
construction. It does not assume a physical mass gap,
weak variance, the lower gas comparison or tail triviality.

## Evidence

### 1. Geometry, two norms and statement

Use the ordinary output \(Y_k\) and
\(\mathcal L=\limsup_h\limsup_N\) of R552be `031b46619`,
with cutoff returned first at each issued period and then
the same outer sequence. Use integer time in schedule
units. Take a real invariant bounded central primitive
\(|U|\le1\) in \(|t|\le L\), and observations \(P,F\) in
\(t\le-L-8D\) and \(t\ge L+8D\), for integers \(L\ge1,D\ge8\).
These letters stand for past and future data. Include
bond endpoints in the regions. Require that the entire
backward expansion to the fine field adds at most one unit
on each side, which holds at all sufficiently fine openings
by R552ac (7). One can instead include a larger fixed halo
in the margins. At each \(D,k\) the admitted sets are fixed
finite windows with eventual fit, including every indicated
shift. Their spatial extent can grow with \(D,k\).
The functions can vary with the regulators. Let
\[
      S=\tau_{-2},\qquad \Delta=1-S,\qquad w=\Delta U.
\]
For a test \(H(P,F)\) write \(J(H)=\|H\|_{L^2(\nu_{PF})}\)
under the actual joint law and let \(K(H)\) be the sum of
the singular values of its kernel between the two marginal
\(L^2\) spaces. For finite rank \(d\),
\[
   H=\sum_{i=1}^d s_i a_i(P)b_i(F),\qquad
   K(H)=\sum_i s_i\le\sqrt d\,\|H\|_{L^2(\nu_P\otimes\nu_F)} ,     \tag{1}
\]
where both lists are orthonormal in their own spaces and
\(s_i\ge0\). Conjugation may be included in the factors.
This follows by orthonormalizing the two spans and taking
an ordinary singular value decomposition. Any product
representation can also be charged the sum of products of
the two marginal norms. The product and joint laws have
positive bounded densities with bounded inverses at each
fixed regulator by the last-step noise. There is no use of
a uniform inverse bound.

For fixed integers \(1\le p\le M\le D/8\), with \(J(H)\le j\)
and \(K(H)\le K\), the claim is
\[
 \mathcal L\sup_{U,H}|\mathbb E_\nu[wH]|
       \le 2j\sqrt{\frac p{M+1}}
              +2^{M+1}(2p/D)^p K .                              \tag{2}
\]
The admissible bounds \(j,K\) are fixed through both returns.
The proof below covers finite rank of any size and absolutely
summable singular expansions. All expectations are ordinary
finite-volume expectations before those returns.

### 2. Spectral filter on the ordinary translation

Use the **unitary** \(S\) of the finite probability space,
distinct from a positive transfer contraction. Define
\[
 B=(2-S-S^{-1})/4,\qquad
 Q(B)=\sum_{i=p}^M {M\choose i} B^i(1-B)^{M-i}.
\]
Then \(0\le B\le1\) and \(\Delta^*\Delta=4B\).
For \(0\le x\le1\), \(0\le1-Q(x)\le1\) and
\[
 x(1-Q(x))=\sum_{i=0}^{p-1}\frac{i+1}{M+1}
   {M+1\choose i+1} x^{i+1}(1-x)^{M-i}\le \frac p{M+1}.
\]
Thus the ordinary \(L^2\) norm of
\(\Delta(1-Q(B))U\) is at most \(2\sqrt{p/(M+1)}\).
Cauchy–Schwarz against the **joint** \(H\) pays the first
term in (2). This filtering precedes product decomposition.

Since \(B=-S^{-1}\Delta^2/4\) and both \(B,1-B\)
have Laurent coefficient sum of absolute values one,
\[
   \Delta Q(B)=\Delta^{2p+1} R(S),\qquad
   {\rm supp}\,R\subset[-M,M],\qquad
                    \|R\|_{\ell^1}\le 2^M4^{-p}.                \tag{3}
\]
Indeed factor \(B^p\) out of every summand. No inverse
translation derivative has been applied.

### 3. Moving the differences to the two sides

First bound the expectation of \(\Delta Q(B)U\) against
a single product of marginal unit vectors \(a(P)b(F)\).
At the regulator take the supremum also over these products
and the primitives. Bounded factors suffice by truncation,
since for fixed \(M\) the filtered primitive is bounded
and ordinary Cauchy–Schwarz uses only the two marginal
norms. The factors may be gauge averaged separately by
invariance, since the endpoint sets are disjoint from each
other and the central mark. This can only lower the norms.

For \(n=2p+1\), \(V=S^{-1}\), \(\delta=1-V\), stationarity
moves \(S^s\Delta^n\) onto the product as \(V^s\delta^n\)
in the bilinear expectation. Expand
\[
   V^s\delta^n(ab)=\sum_{i=0}^n {n\choose i}
          (V^s\delta^i a)(V^{s+i}\delta^{n-i} b).               \tag{4}
\]
The two commuting terms in the product rule are
\(\delta\otimes1\) and \(V\otimes\delta\).
For \(|s|\le M\), all shifts here have magnitude at most
\(2(M+2p+1)\le D\) in time. One side has \(m\ge p+1\)
differences. The other side times \(U\) has ordinary norm
at most \(2^p\), even for dependent data.

Use the plane at \(L+3D\) for the higher future factor,
or at \(-L-3D\) for the higher past factor and reverse time.
Every expanded term is strictly separated at this cut.
Orient all higher differences outward by
\((1-V)^m=(-1)^m V^m(1-V^{-1})^m\) when needed.
The new base is one of the shifts already counted.
Move this base \(2D\) time units toward the cut to make a
new base \(A\), still strictly on its side with the halo.
After fine conditional pullback the higher factor therefore
has the form, up to sign,
\[
                  \tau_{2D}(1-\tau_2)^m A
\]
in outward coordinates, writing \(A\) also for its pullback.
This uses the full seed separation and aligned covariance
of R552bf `41682e861` Section 4. Pull back the opposite product
as a whole. Its reflected norm is bounded by \(2^p\) by
conditional Jensen and ordinary Cauchy–Schwarz. Disjoint
seeds give the exact fine pairing. Reflection positivity
bounds it by the product of reflected norms.

For clarity, select near maximizers of the single-product
supremum and take subsequences for the iterated upper limit.
At fixed opening and \(D\), retain the Gram entries of each
base and all forward translates, first whenever fitting at
the issued period, then on the same outer return. Ordinary
norms at most one uniformly bound all entries, even when
the finite tests do not have a common supremum bound.
Each finite minor eventually fits. As in R552am Section 3,
translation symmetry makes the shift \(T\) symmetric on
the Gram quotient. Bounded forward powers on each finite
sum and log convexity of the squared norms imply contraction.
Thus \(X=T^2\) is a positive contraction and the higher
reflected norm in the limit is at most
\[
   \|X^D(1-X)^m A\|\le \max_{0\le x\le1} x^D(1-x)^p
                     \le (p/D)^p .
\]
The maximum occurs at \(D/(D+p)\). This step would be
unjustified by simply assuming a zero-temperature spectral
formula on the original torus.

Pay \(2^p(p/D)^p\) per term of (4), then the binomial sum
\(2^{2p+1}\) and (3). This gives the returned single-product
bound \(2^{M+1}(2p/D)^p\). At the regulator the single-product
supremum multiplies \(K(H)\), so neither rank nor number
of possible tests enters a diagonal passage. Infinite sums
converge in joint \(L^1\) by ordinary Cauchy–Schwarz and
agree with the product-law expansion by equivalence of
the finite measures. This proves (2).

### 4. A necessary cost of persistent prediction

Fix \(0<\theta<1/2\) and put
\[
   \gamma=2^{-4/\theta},\qquad M=\lfloor\gamma D\rfloor,
                  \qquad p=\lceil\theta M\rceil .
\]
For large \(D\), \(2^{M+1}(2p/D)^p\le
2^{M+1}(2\gamma)^p\le 2^{1-2M}\).
Use (2) first at fixed \(D,k\), then let \(D\) grow.
A further opening limit at fixed \(D\) is also allowed
when the bounds are uniform in those openings. For bounded
\(j\) and \(\log^+ K=o(D)\) this gives at most
\(2j\sqrt\theta\) in the limit, hence zero.

Suppose instead \(h=\mathbb E[w\mid P,F]\) has norm at
least \(c>0\) along cofinal returns for arbitrarily large
\(D\). At those regulators let \(J(H-h)\le c/4\).
Then \(J(H)\le3\), and
\[
                |\mathbb E[wH]|\ge 3c^2/4 .
\]
Choose \(\theta\) so \(6\sqrt\theta<c^2/4\). For large
\(D\) the low term is below \(c^2/3\). On sufficiently
late returns the single-product supremum is at most
\(2^{2-2M}\), allowing slack at each fixed \(D,k\).
Consequently \(K(H)\ge (c^2/3)2^{2M-2}\) there.
Here cofinal means arbitrarily late periods and arbitrarily
late cutoffs at each of them, with the cost bound applied
after the respective thresholds. A positive iterated
limsup supplies such a \(c\) after decreasing it.

If \(|H|\le C\), (1) forces rank at least
\(c^4 2^{4M-4}/(9C^2)\). The exact predictor itself is
bounded by two. For a tensor contraction splitting past
inputs from future inputs, summing cut indices of dimensions
\(\chi_i\) gives rank at most \(\prod_i\chi_i\) provided
the resulting separate factors are square integrable.
Hence persistent prediction with bounded accurate output
requires \(\sum_i\log\chi_i=\Omega(D)\).
A growing number of cut edges may already pay this.
A low-rank numerator divided by a nonconstant denominator
does not automatically give low rank of the prediction.

### 5. Conditional use

If for every fixed tolerance the conditional means above
admit joint \(L^2\) approximations with bounded joint norm
and subexponential nuclear cost uniformly over primitives,
their returned norms vanish as \(D\to\infty\). Indeed test
against the approximate conjugate and charge at most twice
the tolerance by Cauchy–Schwarz. In R552be (2) one may then
pin both temporal ends with a buffer proportional to the
radius, subject to the same geometry. Total variance costs
only the squared prediction norm as an extra defect.
This yields the same difference estimate and conditional
positive-energy conclusion there. It leaves the variance
premise open. Pins along lateral walls close in time to
the central support are outside the argument.

### Checks

Read the following in the local paper session with `N`
the program notes directory and the variables denoting
the corresponding note paths under it.

```sh
git show 031b46619:$FBE | sed -n '23,123p'
git show 2de472b3f:$FAI | sed -n '61,78p'
git show 2de472b3f:$FAM | sed -n '187,216p'
git show 41682e861:$FBF | sed -n '209,256p'
git show 59215fed2:$FBH | sed -n '132,166p'
```

## Not done / not checked

**GAP:** no verification of low cost, weak block variance
or a continuum spectral bound. No measurement. A bounded
joint error alone gives no uniform product norm estimate.

## Resume here

Try a trace bound on prediction of one temporal end from
the two fine reflection planes, keeping the opposite seam.
It could control the filtered signed bilinear form in trace
norm and remove the rank assumption on the test.
