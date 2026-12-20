# YM-N35r. Scoped audit of the original-period conditional-angle certificates

## Verdict and dependence

REVIEW accept, same-family paper audit of
N35 at ea6ba8fc79dec058d7c933583991dc3bbd275101.
I checked the dependence on R552bp at
c151818d2223b193dcd244f518a3b748d9fd45d7,
in particular its bounded common-terminal
test, original Wilson return arc, two-slice
normalization and positive-duration kernels.
The review covers the conditional operator,
trace words, finite-tag tail, tensorization,
Hellinger stability and binary controls.
A different model family's independent
review remains needed. No numerical
measurement, model call or Lean replay.

No blocking correction was identified.
The finite and conditional results remain
exactly that: a uniform physical-stride
estimate of one of the upper certificates
is a separate open input.

## 1. Conditional projection difference and kernel

R552bp Section 1 permits a bounded real
or complex test \(f(B,V)\) at a common
terminal slice, with \(t=a+2\ge3\).
Its Section 3 puts both ancestral-prediction
kernels on the **same original physical
period**, with the exact positive return
arc. All durations connecting the four
slices are positive when the stated fitting
condition holds. Condition on the early
slice \(B=b\); the ordinary bridge on the
ring then factors at the nearer ancestor
\(U_1\). In particular the Markov composition
\(L_{2,b}=C_b L_{1,b}\) is a composition
of conditional expectations, both using
their actual conditional marginal spaces.
It implies \(0\le K_{2,b}\le K_{1,b}\le I\).
Both prediction operators preserve the
constant and their adjoints do so as well,
by the tower property.

Write \(f_0=Q_b f\), with the constant
removed in its actual terminal marginal.
Then \(D_{j,b}=\|f_0\|^2-\|L_{j,b}f_0\|^2\).
Subtracting \((1+q)D_{1,b}\) gives exactly
\(\langle f_0,(M_b^0-qI)f_0\rangle\).
Since \(M_b=(1+q)K_1-K_2\ge qK_1\ge0\)
and has constant eigenvalue \(q\), the
positive restriction has the claimed
upper edge interpretation. The integrated
defect is multiplied by at most
\(\|f\|_\infty^2\), even for complex tests
varying with the pin and regulator. This
follows from \(\|Q_b f\|^2\) being the
centered variance, bounded by the uncentered
second moment.

For the conditional pair law given \(b\)
the actual Haar density is
\(A_j(x)T_j(x,y)R(y)/Z_b\).
Its two marginals are \(A_j H_j/Z_b\) and
\(F R/Z_b\). Dividing by their product
gives precisely \(\ell_j=Z_b T_j/(H_j F)\).
Integrating its two terminal copies
against the first marginal gives N35's
kernel
\[
 g_j(y,y')=\frac{Z_b}{F(y)F(y')}
             \int \frac{A_j(x)}{H_j(x)}
                              T_j(x,y)T_j(x,y')\,dx.
\]
At a fixed regulator the compact positive
continuous kernels have positive minima
in these denominators. Thus their HS
norms are finite and the Gram operators
are positive trace class. The statement
does not assert uniform finite lower
denominator bounds on later regulators.

For each cyclic word of \(m\) Gram
operators, multiply the above \(m\)
kernels and the \(m\) actual terminal
marginals. Each interior \(y_i\) is
in exactly two denominators \(F\); its
own marginal removes one and leaves
\(R(y_i)/F(y_i)\). Every \(Z_b\) cancels.
The resulting positive word integral is
precisely N35 (2). For \(m=1\) the
same formula follows directly from
\(\|L_j\|_{\rm HS}^2\). For \(m\ge2\)
the product trace formula follows by
cyclic integration of the continuous
Hilbert--Schmidt kernels (or by their
finite-rank approximations in the
Hilbert--Schmidt norm). The outer pin
does not cancel: its density on the
ordinary period is \(Z_b/\int Z_b\).
This is the critical normalization
needed in a numerical contraction.

## 2. Threshold and moment upper estimates

For \(x>q\), the derivative of
\((x-q)x^{-m}\) vanishes at
\(x=mq/(m-1)\), where its maximum is
\(q^{1-m}(m-1)^{m-1}/m^m\).
Thus the bound on the largest centered
positive eigenvalue excess holds by
its single eigenvalue contribution to
the nonnegative trace. Removing the
constant eigenvalue \(q\) from
\(\operatorname{Tr}M^m\) subtracts
exactly \(q^m\). At every fixed regulator
all these traces are finite, and at
this finite regulator the compact
pin domain and positive kernel
denominators also bound their integrals.
The stated word expansion does not
need commutativity. Summing absolute
coefficients gives \((2+q)^m\), so the
directed-error warning has the right
constant and direction.

For the threshold polynomial, \(p_n(0)=0\)
and \(p_n(x)\ge0\) for all \(x\ge0\),
with monotonicity for \(x\ge q\)
from the hyperbolic cosine formula.
Thus \(p_n(M^0)\) is trace class and
its trace is nonnegative. When the
centered top eigenvalue reaches
\(q+\eta\), its polynomial value is
at least \(p_n(q+\eta)\). This gives
N35 (4) by partitioning the pin
events and taking their probability.
The factor \(1+q\) is conservative:
since the spectrum of \(M\) is in
\([0,1+q]\), its actual excess over
\(q\) is at most one. Replacing the
factor \(1+q\) by one would also
be valid, though the stated bound
is already correct.

## 3. Finite tags and omitted mass

The indicator tag vectors \(e_l\) are
orthonormal relative to the actual
terminal measure. Because
\(L_j e_l=p_{j,l}/\sqrt{w_l}\), N35 (5)
is the exact compression of \(K_j\).
It preserves the constant represented
by \((\sqrt w_l)_l\). Positivity of the
centered matrix of \((1+q)K_1-K_2\)
follows by the original operator
order; no symmetry repair of an
approximate matrix is implicit.

The omitted trace in (6) is the
squared Hilbert--Schmidt norm of
\(L_1(I-P_A)\). For each ancestor
point this projects the terminal
density \(\ell_1(x,\cdot)\) in its
actual \(L^2(\nu_b)\) norm. The
displayed integral is consequently
exact and nonnegative. The centered
tag subspace and omitted subspace
are orthogonal because the tag
projection contains constants.
For a centered unit vector \(f=f_A+f_\perp\),
apply the triangle inequality to
\(\sqrt{M^0} f\). The tag component
has squared norm at most
\(\alpha_b\|f_A\|^2\).
On the omitted component use the
upper Loewner bound by
\((1+q)K_1\), then bound the
compressed positive operator norm
by its omitted trace \(u_b\).
Cauchy--Schwarz on the two component
norms gives the bound
\(\alpha_b+(1+q)u_b\) exactly.
This verifies (7) also for any
finite orthogonal projection
containing the constant. Testing
only the retained matrix would
omit the possibly slow modes
and cannot justify this inequality.

## 4. Noncommuting tensorization and Hellinger transfer

For the stated conditional product law,
\(L_j\) and \(K_j\) are tensor products
on the actual product marginal spaces.
Expanding \(I-\otimes_i K_{2,i}\)
into its telescoping sum gives each
summand with earlier positive
\(K_{2,\cdot}\) factors and the local
\(I-K_{2,i}\). Apply the local order
estimate to this summand, then replace
each earlier factor by \(K_{1,\cdot}\)
using their order. These replacements
act on different tensor factors,
and so tensor positivity is
sufficient. The \(d_i\) summands
are bounded by \(d_i I\) as required.
Summing restores the \(K_1\)
telescoping form in (8).
There is no implicit local
commutation of \(K_{1,i},K_{2,i}\).

For two laws on the common pin,
ancestor and terminal coordinates,
the conditional squared-loss mean
is the infimum of
\(\int|f-g|^2\,dP_*\) over
predictors measurable in the pin
and specified ancestor. A bounded
conditional mean supplies a
minimizer with \(|g|\le M\);
this also holds for complex tests.
Using a common dominating measure,
\[
 \big|\|(f-g)\sqrt{dP_*}\|_2-
          \|(f-g)\sqrt{dQ_*}\|_2\big|
           \le 2M \|\sqrt{dP_*}-\sqrt{dQ_*}\|_2 .
\]
Take each law's minimizer in the
other law (bounded versions on
their exceptional null sets can be
chosen arbitrarily). This gives the
stated difference of infimum
residual norms. Insert the reference
weak variance inequality and use
\(\sqrt{x+y}\le\sqrt x+\sqrt y\)
to obtain the displayed
\((2+2A_0)H+\sqrt{\delta_0}\) factor.
For \(X,Y\ge0\), the inequality
\[
   (A_0 X+Y)^2\le(1+q)X^2+
              \frac{1+q}{q-q_0}Y^2
\]
follows from Young's inequality
with spare coefficient \(q-q_0>0\).
This verifies (9), including the
normalization of the additional
defect.

The KL implication follows since
the affinity
\(\int\sqrt{dP_*dQ_*}\ge
 e^{-D(P_*\Vert Q_*)/2}\)
by Jensen, so
\(H^2=2-2\,\mathrm{affinity}\le
D(P_*\Vert Q_*)\).
With a common pin marginal, the
squared Hellinger norm is exactly
the pin average of the conditional
norms by Fubini. With differing
pin marginals the same proof
compares the complete joint laws.
The required reference closeness
is a total, normalized bound;
small specific entropy by itself
does not suffice. The reference
law must still be constructed and
its error and product hypothesis
proved at the intended returned
physical regulators.

## 5. Binary controls, plus an exact product check

For the unpinned stationary binary
chain, the centered conditional
singular value for a lag \(j\) is
\(r^j\). Thus
\(M=(1+q)r^2-r^4\) on the sign.
At \(q=1/2,r=1/2\) this is \(5/16\);
at \(r=3/4\) it is \(135/256\)
with excess \(7/256\).
Retaining only the fast coordinate
in a product indeed sees \(5/16\)
while omitting the slow sign.
The latter is an actual centered
eigenfunction, so the warning
about a tag omission is exact.

An additional direct product check:
for unpinned independent binary
coordinates with squared correlations
\(z_i=r_i^2\), the terminal Walsh
subset \(S\ne\varnothing\) has
\(K_1\) value \(x_S=\prod_{i\in S}z_i\)
and \(K_2\) value \(x_S^2\).
Consequently its centered excess
before taking the positive part is
\[
         (1+q)x_S-x_S^2-q=(1-x_S)(x_S-q).
\]
Thus for \(0\le z_i<1\) the exact
product zero-defect criterion is
\(z_i\le q\) for every \(i\).
This verifies the sharp threshold
including the equality case. The
global moment bound can still have
a contribution \(N\) at equal local
threshold, independent of moment
order, even though the actual excess
is zero. With soft coordinates the
largest excess may occur on a
multi-site subset, so a one-site
eigenvalue is only a lower witness
for the full product upper edge.

For the literal finite binary ring,
multiply its three arcs
\(T_s(b,x)T_{t-s}(x,y)T_{P-t}(y,b)\)
and normalize by \(T_P(b,b)\).
Expanding the three factors and
summing signs gives
\[
 \begin{split}
  E[X_s\mid b]&=b(r^s+r^{P-s})/(1+r^P),\\
  E[X_sX_t\mid b]&=(r^{t-s}+r^{P-t+s})/(1+r^P).
 \end{split}
\]
This independent calculation retains
the same closing arc and matches N35.
The two binary centered spaces are
one-dimensional, so their Gram
eigenvalue is the square of the
normalized correlation with the
positive variance denominators
printed there. Taking both \(t\)
and \(P-t\) large at fixed lag \(j\)
sends the means to zero and the mixed
moment to \(r^j\), correctly recovering
the unpinned controls.

For independent literal-period
coordinates at fixed common pin vector,
each product Walsh subset instead
has exact \(M\) eigenvalue
\((1+q)\prod_{i\in S} k_{1,i}
-\prod_{i\in S}k_{2,i}\).
This is a straightforward additional
check for the proposed rational
product fixtures, including their
constant \(q\) and finite-tag omitted
traces before any tensor truncation.

The reviewed certificates and these
controls are finite or explicitly
conditional. They reduce the needed
R552bp weak two-slice comparison to
upper bounds, but no physical
returned SU(2) upper certificate,
reference-law construction, or
continuum proof is implied.
