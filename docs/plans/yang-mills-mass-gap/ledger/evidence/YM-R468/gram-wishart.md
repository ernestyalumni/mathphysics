# R468a invariant Gaussian Gram reader

Use Python 3.10 or later. The reader takes no data files and emits the
330 registered upper-triangular rows.

```sh
python3 -I -B gram_wishart.py > gram-wishart.rows
```

The output uses reduced fraction strings and omits the denominator
when it is one. Each integral is divided by the squared plain Gaussian
integral for its coordinate dimension.

## Invariant moment and form calculation

For \(G=X^T X\) with unit-variance Gaussian coordinates and a Gram
polynomial \(F\), integrate \(X_{ai}\) by parts in \(X_{aj}F\)
and sum over a. For a monomial, this yields
\[
 \mathbb E[G_{ij}F]=d\,\delta_{ij}\mathbb E[F]+
 \sum_{\text{factors }G_{kl}\text{ of }F}
 \mathbb E[(\delta_{ik}G_{jl}+\delta_{il}G_{jk})F/G_{kl}].
\]
The quotient in the formula denotes removal of one monomial factor.
It involves no numerical division by a Gram coordinate. The
implementation caches these integer moments. The squared trial
Gaussian contributes a factor \((2\alpha)^{-m}\) for a Gram monomial
of degree m.

For \(P(G)e^{-\alpha\operatorname{tr}G/2}\), the derivative in
\(X_{ai}\) is the same Gaussian times \(\sum_j X_{aj}C_{ij}(P)\).
The diagonal coefficient is \(2\partial_{ii}P-\alpha P\) and
the off-diagonal coefficient is the derivative with respect to the
single stored symmetric entry. Thus contracting two gradients uses
\(G_{jk}\) and the Gram coefficient matrices alone.

The odd calculation in dimension three uses \(\delta=\det X\).
The product rule supplies the even gradient contraction times
\(\det G\), the two cross terms
\(\det G(P\operatorname{tr}C(Q)+Q\operatorname{tr}C(P))\),
and \(PQ\operatorname{tr}\operatorname{adj}G\). Here
\(\nabla\delta=\delta X^{-T}\) at full rank and the resulting Gram
identity is polynomial. The overlap and potential use the odd
density factor \(\det G\).

Multiplying the dimension-three Gram density by \(\det G\) shifts its
determinant exponent to that of dimension five. The required change
in Gaussian normalization is the dimension-three IBP moment of
\(\det G\). In unit-variance coordinates it is six, so the shifted
mass is \(6/(2\alpha)^3=3/(4\alpha^3)\). The reader checks this factor
and compares every odd entry computed by the product rule with its
dimension-five entry times this factor. It also verifies the scalar
and traceless Gaussian normalizations and their zero mixed forms
before emitting rows.
