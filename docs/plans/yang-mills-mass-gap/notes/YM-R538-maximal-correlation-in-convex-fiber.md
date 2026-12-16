# YM-R538. Area-independent maximal correlation on a convex fiber chart

Let \(\nu\) be a finite-dimensional Gibbs law on a product of
convex Euclidean link charts. Write its total potential, including
the Haar correction, as \(V\). Suppose \(\nabla^2 V\ge m\beta I\)
and its off-diagonal blocks satisfy
\[
       \|\nabla^2_{ij} V\|\le C\beta\,e^{-\alpha_0 d(i,j)}
                                                      \quad(i\ne j).
\]
The link metric has a uniform polynomial ball bound. Use the
product-wall implementation of the convex chart and weighted
covariance estimate in R501, with a uniform strongly convex
extension and the same off-diagonal bound where needed. These
conditions hold in the small product-ball chart of a
small-curvature straight Wilson fiber by R516/R501/R533 with
a fixed good exterior and the stated radius.

There are \(C_1,\alpha>0\), independent of all chart sizes, such
that for disjoint sets \(A,B\) and square integrable tests
\(f(y_A),g(y_B)\),
\[
 |\operatorname{Cov}_\nu(f,g)|
       \le C_1 e^{-\alpha d(A,B)}
              \sqrt{\operatorname{Var}_\nu f
                         \operatorname{Var}_\nu g}.              \tag{1}
\]
There is no factor depending on the number of links in \(A\)
or \(B\), even for complete transverse planes. The content is
an \(L^2\) conditional expectation norm, rather than a uniform
over boundary values TV comparison.

## 1. Smoothing an arbitrary square integrable mark

First take bounded \(f\) and let \(m_f=\mathbb E[f\mid A^c]\).
At a fixed exterior \(y_{A^c}\) and for an exterior direction
\(v\), differentiation gives
\[
     \partial_v m_f=-\operatorname{Cov}_{A\mid A^c}
                                     (f,\partial_v V).
\]
The support of the inside integral is fixed. The conditional
law on \(A\) has the same Hessian floor and hence Poincaré
constant at most \(1/(m\beta)\). In particular,
\[
 |\partial_v m_f|^2
   \le \operatorname{Var}(f\mid A^c)
            \frac{\mathbb E[\|\nabla_A\partial_v V\|^2\mid A^c]}
                 {m\beta}.                                    \tag{2}
\]
Set \(W_A(i)=e^{\alpha d(i,A)}\) on each coordinate block.
For \(i\in A,j\notin A\) we have \(d(j,A)\le d(i,j)\).
Thus the mixed Hessian with exterior columns multiplied by
\(W_A\) has operator norm at most \(C_2\beta\), from
uniform exponential row and column sums for \(\alpha<\alpha_0\).
In (2) take \(v=W_A u\), and take the supremum over unit \(u\)
at each exterior point. This gives the pointwise bound
\[
 \|W_A\nabla m_f\|^2
        \le C_3\beta\,\operatorname{Var}(f\mid A^c).
\]
Integrate and use total variance to obtain
\[
       \|W_A\nabla m_f\|_{L^2(\nu)}
                       \le C_4\sqrt\beta\,\sqrt{\operatorname{Var}f}.
                                                                    \tag{3}
\]
The dual direction estimate is what removes the naive sum
over all boundary sites. There is a corresponding bound for
\(W_B\nabla m_g\).

## 2. Two smoothed marks and the residual term

In the finite-wall proof of R501 the weighted gradient estimate
for the reversible semigroup reads, with \(\alpha\) small,
\[
   \|W_B\nabla P_t v\|_2
                           \le e^{-m\beta t/2}\|W_B\nabla v\|_2 .
\]
The same comparison of off-diagonal blocks works for exponential
range: \(|d(i,B)-d(j,B)|\le d(i,j)\), and the absolute row
and column sums of the commutator with \(W_B\) are
\(O(\alpha\beta)\). Diagonal convex wall and Haar terms are
kept in the spectral floor and contribute nothing to this
commutator. Time integration of the gradient covariance
identity, followed by the wall limit, gives
\[
 |\operatorname{Cov}(m_f,m_g)|
        \le \frac{2}{m\beta}
                   \|W_B^{-1}\nabla m_f\|_2\|W_B\nabla m_g\|_2 .
\]
The fixed chart version holds for functions of finite \(L^2\)
gradient norm by smooth approximation in the chart, or by
extending a smooth bounded chart function before the wall
limit and then approximating in the weighted Sobolev norm.
For bounded \(f,g\) the conditional means above are smooth
in their exterior chart variables under the differentiability
assumptions used here.

Since \(d(i,A)+d(i,B)\ge d(A,B)\), the first factor
is at most \(e^{-\alpha d(A,B)}\|W_A\nabla m_f\|_2\).
Use (3) twice. To account for the fact that exponentially
decaying interactions need not be strictly finite range,
write
\[
  \operatorname{Cov}(f,g)=\operatorname{Cov}(m_f,g)
      =\operatorname{Cov}(m_f,m_g)+\operatorname{Cov}(m_f,g-m_g).
\]
The first equality uses disjoint supports. In the last term
subtract \(\mathbb E[m_f\mid B^c]\) from \(m_f\), and use
conditional Poincaré on \(B\) and Cauchy–Schwarz:
\[
 |\operatorname{Cov}(m_f,g-m_g)|
    \le (m\beta)^{-1/2}\|\nabla_B m_f\|_2
                                  \sqrt{\operatorname{Var} g}.
\]
The gradient restriction to \(B\) costs
\(e^{-\alpha d(A,B)}\) in (3). This proves (1).
If there are no direct interactions between \(A,B\), the
last term already vanishes by support. Bounded approximation
of \(f,g\) extends the result to arbitrary \(L^2\) marks.

## 3. Meaning of the bound and limitation of removing the chart

By duality (1) bounds the centered conditional expectation from
\(A\)-measurable \(L^2\) to \(B\)-measurable \(L^2\). In a time
slab it controls all square-integrable tests of each distant
boundary at once. The proof also allows the finite-area
weighted covariance of R501 to be used without a test
Lipschitz norm or a boundary area prefactor, as long as the
law itself has the convexity and locality hypotheses.

This concerns the actual chart-restricted measure. A small
total-variation comparison alone does not transfer a maximal
correlation norm to an unrestricted measure. For example let
a stationary two-state chain give mass \(\eta\) to state 1,
and set the \(1\) to \(0\) probability to \(\epsilon\) and the
\(0\) to \(1\) probability to \(\eta\epsilon/(1-\eta)\).
The pair law differs from the constant-zero pair law in TV
by at most \(2\eta\), but the normalized centered indicator
has one-step correlation \(1-\epsilon/(1-\eta)\). It can be
near one even with arbitrarily small \(\eta\). A chart-removal
argument for (1) must also control tests concentrated on the
exceptional part.

The weighted covariance mechanism is the standard
Helffer–Sjöstrand method used in R501 and in the
[weighted covariance literature](https://doi.org/10.1007/BF02186817).
The derivation above gives the support-independent extension
from smooth tests to centered arbitrary \(L^2\) tests of whole
link sets for this product chart. Independent review is pending.
