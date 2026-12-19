# YM-N33u. Exact all-vertex conditional partitions on the center cube

## Statement

For the specified outgoing-link vertex updates of the
ordinary open SU(2) unit four-cube, the good center pins
and the uniform ij bad center pins of N33 admit a complete
classification of the relative conditional partitions.
Only three genuinely distinct multi-spin radial formulas
are needed besides the common full root partitions in N33s.
This provides exact conditional controls and replica-effort
estimates for every vertex of the finite cube. No numerical
run or physical gap claim. Independent review is required.

## 1. Definitions and count

Use the relative cost
\[
 F_-(q)=\tfrac12|q_i+q_j-q_k-q_l|^2+|q_k-q_l|^2
\]
of N33, with the two "bad" axes \(i,j\) in the negative
face orientation, and the two "good" axes \(k,l\) the
spectators. At an update only available outgoing directions
are integrated over SU(2); set all unavailable directions
to 1. Let \(A_v^{\rm rel}(\beta)=\int e^{-\beta F_-(q)}\)
over that product Haar. Its minimum cost is zero for each
vertex as proved in N33r. For the all-positive center
field use the ordinary positive complete-graph cost
\(F_+(q)=\tfrac12\sum_{a<b}|q_a-q_b|^2\).
Write
\[
  F(t)=e^{-t}\frac{2I_1(t)}t,\qquad
  p(a)=\frac2\pi a^2\sqrt{1-a^2/4},\quad 0\le a\le2,
\]
with \(F(0)=1\). Denote the full root partitions of
N33s by \(A_+(\beta),A_-(\beta)\).

The relative cost is invariant under simultaneous
left multiplication of all four quaternions. A
change of variables using any one quaternion as
the common multiplier preserves product Haar.
Consequently a three-outgoing-direction partition,
with the fourth fixed to 1, is exactly the
corresponding four-outgoing-direction partition,
for either sign pattern. On the unit four-cube each
availability set occurs at exactly one vertex.

## 2. Exact reduced formulas for smaller bad stars

If precisely the two bad directions are available,
the cost is \(\tfrac12|q_i+q_j-2|^2\).
Set \(a=|q_i+q_j|\). The pair-sum direction is
uniform and its radius has density \(p(a)\).
Hence
\[
 B(\beta)=\int_0^2 p(a)
         e^{-\beta(a^2+4)/2}
                   \frac{2I_1(2\beta a)}{2\beta a}\,da .        \tag{1}
\]

If one bad and one good direction are available,
by relabeling \(q_i,q_k\) the exact cost is
\(\tfrac12|q_i-q_k|^2+|q_k-1|^2\).
For fixed \(q_k\), the translated \(q_iq_k^{-1}\)
is independent Haar. The expenditures of the
two terms are therefore independent in the
unnormalized product integral, giving exactly
\(F(\beta)F(2\beta)\).

If both good directions are available, the
cost is
\(\tfrac12|2-q_k-q_l|^2+|q_k-q_l|^2\).
Writing \(b=|q_k+q_l|\) and \(\phi\) for
its angle to the real identity, use
\(|q_k-q_l|^2=4-b^2\) to express it as
\(6-b^2/2-2b\cos\phi\). Thus
\[
 G(\beta)=\int_0^2 p(b)
         e^{-6\beta+\beta b^2/2}
                   \frac{2I_1(2\beta b)}{2\beta b}\,db .        \tag{2}
\]
Exactly the same \(G\) occurs for any two
available axes at the all-positive center
field: the other two axes are fixed to 1,
and the cost is
\(\tfrac12|q_a-q_b|^2+|q_a-1|^2+|q_b-1|^2\),
also equal to \(6-b^2/2-2b\cos\phi\).

With just one bad direction available, the
cost is \(1-\Re q\) and its partition is
\(F(\beta)\). With just one good direction
it is \(3(1-\Re q)\), partition \(F(3\beta)\).
The latter also holds for any single active
direction under the good center pins.
An empty active set has partition one.

These observations give the complete table.

| Available axes | Number of vertices | Bad field relative partition | Good field relative partition | Bad field unshifted affected minimum cost |
|---|---:|---|---|---:|
| All four | 1 | \(A_-\) | \(A_+\) | 2 |
| Any three | 4 | \(A_-\) | \(A_+\) | 2 |
| Both bad | 1 | \(B\) | \(G\) | 2 |
| One bad, one good | 4 | \(F(\beta)F(2\beta)\) | \(G\) | 2 |
| Both good | 1 | \(G\) | \(G\) | 0 |
| One bad | 2 | \(F(\beta)\) | \(F(3\beta)\) | 2 |
| One good | 2 | \(F(3\beta)\) | \(F(3\beta)\) | 0 |
| Empty | 1 | \(1\) | \(1\) | 0 |

The last column is two precisely when the affected
plaquette set includes its one negative ij face.
This happens if and only if at least one
available outgoing direction is bad. It follows
that twelve vertices have unshifted partition
\(e^{-2\beta}A_v^{\rm rel}\) in the
N32b affected-plaquette convention, whereas
the other four have partition \(A_v^{\rm rel}\).
The good center field has minimum affected
cost zero at every vertex.

## 3. Leading constants and useful corrections

For \(F(t)\) the angular Laplace estimate of
N33s gives
\[
               F(t)=\sqrt{2/\pi}\,t^{-3/2}
                         [1-3/(8t)+O(t^{-2})] .
\]
Consequently the mixed pair has constant
\(2^{-1/2}/\pi\) and power 3, with first
relative correction \(-9/(16\beta)\).
The single bad and good stars have power
\(3/2\), constants respectively
\(\sqrt{2/\pi}\) and
\(\sqrt{2/\pi}\,3^{-3/2}\), and first
relative corrections \(-3/(8\beta)\)
and \(-1/(8\beta)\).

For (1) extract the angular exponential.
The remaining exponent is exactly
\(-\beta(2-a)^2/2\).
Put \(a=2-X/\sqrt\beta\).
The radial-density Jacobian has asymptotic
\((8/\pi)\beta^{-3/4}\sqrt X\,dX\).
The angular prefactor contributes
\(\sqrt{2/\pi}\beta^{-3/2}/8\).
The resulting leading constant is
\[
 C_B=\frac{\sqrt{2/\pi}}{\pi}
                  \int_0^\infty\sqrt X e^{-X^2/2}\,dX
             =2^{1/4}\Gamma(3/4)/\pi^{3/2}.
\]
The common amplitude after extraction
is \(S(X/\sqrt\beta)K(2\beta a)\)
with \(S,K\) as defined in N33s. Thus
with \(\epsilon=\beta^{-1/2}\),
it has first correction \(-3X\epsilon/8\)
and second
\((-X^2/128-3/32)\epsilon^2\).
Under the normalized leading \(X\) law,
\(\mathbb EX=\sqrt2\Gamma(5/4)/\Gamma(3/4)\)
and \(\mathbb EX^2=3/2\). Hence
\[
 B(\beta)=C_B\beta^{-9/4}
 \left[1-\frac{3\sqrt2\,\Gamma(5/4)}
                    {8\Gamma(3/4)\sqrt\beta}
             -\frac{27}{256\beta}+O(\beta^{-3/2})\right].        \tag{3}
\]
The asymptotic power is the three quadratic
plus three quartic local directions. There
is an independent log-coordinate check:
\(q_i=\exp(y+x),q_j=\exp(y-x)\) scaled
with \(x=\beta^{-1/4}X,y=\beta^{-1/2}Y\)
gives limiting action
\(|X|^4/2+2|Y|^2\), Haar density
\((2\pi^2)^{-2}\), and Jacobian eight.
Its integral has the same constant \(C_B\).

For (2) put \(b=2-Y/\beta\).
The extracted exponent is exactly
\(-4Y+Y^2/(2\beta)\).
The radial Jacobian is
\((8/\pi)\beta^{-3/2}\sqrt Y\),
and the same angular prefactor contributes
another \(\beta^{-3/2}\).
The constant is
\(\sqrt{2/\pi}\pi^{-1}
 \int_0^\infty\sqrt Y e^{-4Y}dY
=2^{-7/2}/\pi\).
The common amplitude and exponent give
first coefficient
\(-3Y/8-3/32+Y^2/2\).
Using Gamma shape \(3/2\), rate 4,
with \(\mathbb EY=3/8\),
\(\mathbb EY^2=15/64\), its mean is
\(-15/128\). Thus
\[
       G(\beta)=\frac{2^{-7/2}}\pi\beta^{-3}
                   [1-15/(128\beta)+O(\beta^{-2})].            \tag{4}
\]
At the good two-spin star the local
quadratic matrix has diagonal 3 and
off-diagonal -1, determinant 8 per color;
the six-dimensional Gaussian with
Haar density \((2\pi^2)^{-2}\) gives
exactly this leading constant.

The expansions (3)--(4) use rigorous
uniform remainders on radii at least one,
as in N33s. Outside that range the
extracted exponents are at most
\(-\beta/2\) and \(-7\beta/2\),
respectively. On the remaining region
the \(B\) exponent is exactly
\(-X^2/2\), whereas for \(G\)
\(0\le Y\le\beta\) and its exact
exponent is at most \(-7Y/2\).
Use the uniform Taylor remainders
for \(S,K\) of N33s, together with
the corresponding positive exponential
remainder for \(G\), dominated by
these integrable exponentials and
polynomial weights. This proves the
displayed orders without an uncontrolled
small-radius expansion.

For reference the relative power table is

| Bad-field class | \(\alpha\) in \(C\beta^{-\alpha}\) |
|---|---:|
| Full or any three | 15/4 |
| Both bad | 9/4 |
| Mixed or both good | 3 |
| Single active | 3/2 |
| Empty | 0 |

At the good field the full or any three
have power \(9/2\), any two have
power 3, single active power \(3/2\),
and empty zero.

## 4. Conditional variance and computational implications

For every nonempty star the same Laplace
ratio argument as N33s implies that
\(\beta F_v^{\rm rel}\) under the
normalized pinned conditional converges
to a unit-rate Gamma variable with the
displayed shape \(\alpha_v\), using
the respective good or bad pin.
Thus \(\beta^2\operatorname{Var}(F_v^{\rm rel})
\to\alpha_v\). The constant additive
pin shift has no effect on this variance.

For the positive reciprocal expansion of
N32b, retaining a fixed nonzero fraction
of a conditional variance at a fixed
pin requires replica order of order
\(\beta^{\alpha_v}\) after maximum-weight
normalization. In the raw affected-plaquette
convention the order on the twelve
negative-affected vertices is
\(e^{2\beta}\beta^{\alpha_v}\), and
on the remaining four it stays polynomial.
All constants are specified by the table
and (1)--(4), together with N33s.
This is an exact finite pin-dependent
stress test for reciprocal truncation
and local convex Hessian approximations.
A global contraction over arbitrary
pinned exterior fields must still
control the conditional partition
and its reciprocal for those fields.
Neither the rarity of the bad exact
pins nor these local polynomial scales
provides a physical variance or
mass-gap estimate.
