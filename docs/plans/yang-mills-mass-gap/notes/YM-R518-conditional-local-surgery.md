# YM-R518. Joint conditional tails by a local reset at the constrained saddle

## Result

On the exact straight factor-two SU(2) Wilson fiber, assume the
uniform constrained energy excess of R516 (3) at a coarse field
with sufficiently small plaquette angles. Write
\(y_e=\log(U_e U^*_e(W)^{-1})\) on the free links. For every
nonempty deterministic set \(S\) and every \(0<r\le\pi\), the
conditional probability that all \(|y_e|\ge r\) on \(S\) satisfies
\[
 \nu_{W,\beta}\{|y_e|\ge r\ \text{for every }e\in S\}
          \le \exp\{C |S|-c\beta r^2 |S|\}.                 \tag{1}
\]
In fact the same proof gives
\(\mathbb E_{\nu_{W,\beta}}\exp(c\beta\sum_{e\in S}|y_e|^2)
 \le \exp(C|S|)\).
Both constants are independent of the torus sizes, coarse winding
holonomies, and set positions. The normalization comparison is
performed inside one of a sequence of deterministic neighborhoods
of \(S\), conditionally on its exterior.

## Labels

**Conjectured.** Conditional paper derivation from R516 (3), the
rooted Haar disintegration of R483, and the finite range and
bounded local derivatives of the Wilson plaquette action.
Constants below may depend on the fixed lattice dimension and
the uniform small-curvature threshold of R516.

## Evidence

### 1. Conditional energy comparison on a finite region

Fix \(W\) in the R516 small-curvature class, and take logarithms
at its exact constrained minimizer. Denote the action in these
coordinates by \(H(y)=H_W(e^y U^*)\), with the prescribed links
held throughout. The chart is the product of the principal
radius-\(\pi\) balls. Its null cuts and the arbitrary choice of
logarithm there do not affect the probability. The exponentials
and action extend smoothly in Euclidean logarithm coordinates
through the closed balls for the bounds below.

Let \(Q\) be any nonempty set of free links, and fix the
exterior logarithms \(z\). Let \(\partial Q\) contain those
exterior free links that share a plaquette with a link of \(Q\).
For inside logarithms \(u\), write
\[
       A=\sum_{e\in Q}|u_e|^2,\qquad
       B=\sum_{b\in\partial Q}|z_b|^2.
\]
R516 (3), applied with the exterior set to the saddle,
gives
\[
        m A\le H(u,0)-H(0,0)\le M A                      \tag{2}
\]
with \(m>0\), uniformly in \(Q\) and \(W\). For the mixed
difference, integrate the mixed derivative of \(H(su,tz)\)
over \(0\le s,t\le1\). Only inside-exterior pairs sharing a
plaquette contribute. Each Hessian block is bounded on this
product chart, with a bounded number of such blocks in each
row and column. Consequently
\[
 |H(u,z)-H(0,z)-H(u,0)+H(0,0)|
                         \le K\sqrt{A B}.                 \tag{3}
\]
The Hessian bound uses local derivatives and does not require a
small exterior field. The sparsity and the bound survive any
periodic seam and any value of a prescribed coarse link.

Let \(\kappa=K^2/m\) and \(D=M+m/4\). Young's inequality,
\(K\sqrt{A B}\le (m/4)A+\kappa B\), gives both one-sided
comparisons at the same exterior \(z\),
\[
 \frac{3m}{4}A-\kappa B
 \ \le H(u,z)-H(0,z)
 \ \le D A+\kappa B.                                    \tag{4}
\]
The use of \(H(0,z)\) as a subtraction leaves the conditional
probability unchanged. It holds the actual exterior fixed
on both sides of each comparison.

### 2. Conditional normalization on \(Q\)

Given the exterior and \(W\), the inside density is proportional
to \(e^{-\beta H(u,z)}\prod_{e\in Q} j(u_e)\), where
\(j(u)=(2\pi^2)^{-1}(\sin |u|/|u|)^2\). It extends at zero
by continuity. For \(\beta\ge1\), the ball \(|u|\le
\beta^{-1/2}\) lies inside the unit ball, where \(j\) has a
strictly positive lower bound. Use the upper energy bound in
(4) on the product of these balls to obtain
\[
 Z_Q(z)\ge e^{-\beta H(0,z)-\beta\kappa B}
                       (k_0\beta^{-3/2})^{|Q|},          \tag{5}
\]
for a positive \(k_0\) independent of \(Q,W,z,\beta\).
The factor \(e^{-D|Q|}\) from the inside quadratic term is
included in \(k_0^{|Q|}\).

Choose a fixed \(\eta>0\) such that \(2\kappa\eta\le m/4\).
If \(\kappa=0\) any fixed \(\eta>0\) suffices.
For \(a\ge0\) consider the event \(A\ge a\), \(B\le\eta A\).
At this exterior \(B\) is a number. Dividing the numerator
bound from the lower energy inequality in (4) by (5)
introduces two factors \(e^{+\beta\kappa B}\), one from each
side of the comparison. Their combined exponent can be paid
on the event because
\[
          -\beta (3m/4)A+2\beta\kappa B
                              \le -\beta (m/2)A.
\]
Keep a factor \(e^{-\beta m a/4}\) and bound the remaining
inside integral by a product Gaussian integral over
\(\mathbb R^3\). The global upper bound on \(j\) gives a
factor \((k_1\beta^{-3/2})^{|Q|}\). It cancels the powers
of \(\beta\) in (5) exactly. Thus for every exterior \(z\),
\[
   \nu_{W,\beta}\{A\ge a,\ B\le\eta A\mid z\}
                 \le \exp(C_0|Q|-\beta m a/4).           \tag{6}
\]
Integrating the exterior proves the same estimate without
conditioning on \(z\). No partition factor from the exterior
or full lattice entered the ratio.

### 3. The first boundary with small relative energy

Measure link distance by the periodic \(\ell^1\) distance of
their base sites plus one if the link directions differ.
Choose an integer \(R\ge1\) at least the interaction range.
For \(j\ge0\) set
\[
 Q_j=\{e\text{ free}:d(e,S)\le jR\},\quad
 A_j=\sum_{e\in Q_j}|y_e|^2,\quad B_j=A_{j+1}-A_j .
\]
Then \(Q_0=S\), the actual interaction boundary of \(Q_j\)
is included in its next shell, and
\(|Q_j|\le C_d(1+j)^d |S|\) for fixed \(R\). These statements
hold on rectangular tori because balls cannot have more
links than their unrestricted lifts. Eventually the shells
are empty. For each configuration there is a first index
\(j\) with \(B_j\le\eta A_j\). If it is the first such index,
then \(A_j\ge(1+\eta)^j A_0\) from the failed tests on
the preceding shells.

Write \(n=|S|\), \(\delta=1+\eta\) and \(a_0=m/4\). On
\(\beta A_0\ge t n\), the event of first good index \(j\)
is contained in
\[
    \{\beta A_j\ge\delta^j t n,\quad
             \text{energy on }\partial Q_j\le\eta A_j\}.
\]
Apply (6) to this deterministic \(Q_j\), dropping the
earlier failed tests when bounding its probability. Its
contribution is at most
\[
          \exp\{C_0 C_d (1+j)^d n- a_0\delta^j t n\}.
\]
Since \(\sup_{j\ge0}(1+j)^d/\delta^j<\infty\), there is a
fixed \(T\ge1\) such that the positive term is at most
\((a_0/2)\delta^j t n\) whenever \(t\ge T\).
Summing over all \(j\ge0\) now gives
\[
       \nu_{W,\beta}\{\beta A_0\ge t n\}
                         \le C_1 e^{-a_0 t n/2},\qquad t\ge T. \tag{7}
\]
Indeed \(\delta^j\ge1+\eta j\) makes the sum at most
\(e^{-a_0 t n/2}/(1-e^{-a_0 \eta t n/2})\).
The summation does not introduce a volume factor.

For \(0<c<a_0/2\), integrate the tail in (7) for the
exponential moment of \(\beta A_0\), splitting at \(T n\).
The part below \(T n\), including the constant term, is
bounded by \(e^{cT n}\). The remaining part is at most
\(C_1 c\, e^{-(a_0/2-c)Tn}/(a_0/2-c)\).
Absorb their sum into \(e^{C n}\). Markov's inequality
gives (1) because the joint-radius event implies
\(A_0\ge n r^2\). For \(0\le\beta<1\), the moment is
bounded by \(e^{c\pi^2 n}\) using the chart diameter,
which also gives (1) after enlarging \(C\).
The constants in the joint moment estimate require no
adjustment as the fixed radius \(r\) decreases.

## Not done / not checked

The proof assumes one hard conditional fiber and a
uniform global energy excess about its exact saddle.
It does not establish that an ordinary coarse field on
an arbitrarily large torus lies in the global
small-curvature class. From (1) alone there is no
transfer comparison or continuum inference. The
derivation is paper-only and awaits an independent
proof review.
