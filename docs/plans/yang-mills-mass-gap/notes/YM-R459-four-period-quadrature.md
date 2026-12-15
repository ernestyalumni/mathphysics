# YM-R459. Directed four-period quadrature for transfer purity

Let \\(T\\) be positive compact, with \\(\operatorname{Tr}T<\infty\\).
Rescale by one common positive scalar and denote the resulting
eigenvalues in a sector by \\(x_i\\). For fixed \\(h>0\\), take
the four moments of the positive measure
\[
 \nu=\sum_i x_i^h\delta_{x_i^h},\qquad
 m_j=\int y^j\,d\nu=\operatorname{Tr}_{e}T^{(j+1)h},
 \quad j=0,1,2,3.
\]
The last expression uses the rescaled transfer and requires a finite
first moment. The target numerator at period \\(8h\\) is
\\(\int y^7d\nu\\). Positive integer h suffices for the
calibration below. A verified spectral enclosure
\\(0\le y\le M\\) follows from \\(m_3\le M^4\\).

For arbitrary nonnegative nodes \\(a,b\\), let \\(P_-\\) be the
remainder of \\(y^7\\) modulo \\((y-a)^2(y-b)^2\\).
The confluent Hermite error formula, with the fourth derivative of
\\(y^7\\) nonnegative on the positive axis, gives \\(P_-\le y^7\\)
for every \\(y\ge0\\). It includes coinciding nodes.
For \\(0\le c\le M\\), use the remainder \\(P_+\\) modulo
\\(y(y-c)^2(y-M)\\). The same error now gives \\(P_+\ge y^7\\)
over \\([0,M]\\). Hence both certified numerators are linear in
the four trace inputs. The construction uses classical Gauss and
Gauss–Lobatto quadrature
(NIST DLMF §3.5(v); Golub and Meurant, *Matrices, Moments and
Quadrature*, 1993, §3).

With consistent exact moments, the optimal lower witness for a
general positive measure is the Gaussian polynomial. Set
\\(D=m_0m_2-m_1^2\\). For \\(D>0\\) let
\[
 q(y)=y^2-u y+v,\qquad
 u=(m_0m_3-m_1m_2)/D,\quad
 v=(m_1m_3-m_2^2)/D.
\]
It is orthogonal to 1 and y. Its roots are nonnegative. The degree
three remainder modulo q² is rational whenever the moments are
rational. The two-point Gaussian rule matches the four moments and
attains the bound for unrestricted positive measures. An exact
one-atom input uses a repeated node at \\(m_1/m_0\\). The optimal
upper witness at fixed M for general measures uses
\\(c=(M m_2-m_3)/(M m_1-m_2)\\) when the denominator is positive.
These extremizers need not have mass equal to location times an
integer. Keep the sharp rank-counting method of R458 as a separate
constraint using its two inputs.

With interval data use fixed choices of the witness polynomials
and interval endpoints according to coefficient signs. One can
choose either witness from approximate moments, provided its nodes
pass the exact algebraic sign checks. These checks give validity
even if the central moments do not describe a spectrum. Use a
rigorous upper M and independently clip to the trivial purity
interval. Refine block groupings and take the tightest valid bound.
At exact data, the Gaussian lower witness improves or preserves
the lower bound inferred from a coarser block decomposition, by
considering the smaller class of admissible measures.

The denominator is the square of the summed fourth-period moment
B. For a candidate lower purity g on \\(B\in[B^-,B^+]\\), use
\[
 B^2 \le (B^-+B^+)B-B^-B^+.
\]
Then a lower bound on
\\(\sum_e\int P_{-,e}d\nu_e - g[(B^-+B^+)B-B^-B^+]\\)
is directly linear in all moments and retains the common fourth
moment in numerator and denominator. For a candidate upper
purity use a tangent to B² at any nonnegative chosen center. Both
tests are rational for rational witnesses and interval inputs.
Compare them with separately bounded numerators and denominator.
They may be combined with R452 and R458 without introducing any
new measurements. Wilson use still requires verified interval
inputs along the target cutoff trajectory.
