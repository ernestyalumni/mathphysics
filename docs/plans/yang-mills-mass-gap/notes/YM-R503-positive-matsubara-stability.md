# YM-R503. Stable positive tests from a narrow Matsubara frequency band

Keep R500's exact folded measure \(\mu\) on \([0,1]\).
The same spectral variable applies to all the anchor readings
\(S(t)=\int(1+tz)^{-1}d\mu(z)\). A narrow band with
\(0<t\le1/8\) gives bounded-Lipschitz error of order
\(1/\log(1/\epsilon)\) when the absolute data error
is \(\epsilon\) and sufficiently many modes are available.
The estimate uses the complete padded time period to
form the \(S(t)\). It does not assume compact energy
support or exclude negative thermal differences beforehand.

## 1. Positive approximation on the folded variables

Suppose two positive measures \(\mu_1,\mu_2\) on \([0,1]\)
have mass at most \(M\). Use \(d+1\) readings at \(t_0=0\)
and separated nodes \(t_i\in[\eta/2,\eta]\), \(1\le i\le d\),
with spacing at least \(c\eta/d\) and \(0<\eta\le 1/8\).
Let every transform discrepancy be at most \(\epsilon\).
Then for each bounded Lipschitz \(f\),
\[
 \left|\int f\,d(\mu_1-\mu_2)\right|
 \le C M\left(
           \frac{\operatorname{Lip}(f)}{d}
            +e^{-c_1d}\|f\|_\infty\right)
       +\epsilon C_{\eta,c}^{d}\|f\|_\infty .           \tag{5}
\]
Constants \(C,c_1\) are absolute. The estimate holds for
real \(f\), with a positive approximate test whenever
\(f\ge 0\).

Let \(Q=\prod_{i=1}^{d}(1+t_i z)\) as in R500. Put
\(k=\lfloor d/2\rfloor\), and let \(Q_k\) be its
coefficient truncation through degree \(k\). For fixed
\(z\in[0,1]\), \(Q_k(z)/Q(z)\) is the probability of
at most \(k\) successes for independent Bernoulli
variables with probabilities \(t_i z/(1+t_i z)\le1/9\).
For their sum \(X\), Markov's inequality applied to
\(2^X\) gives
\[
 0\le 1-Q_k(z)/Q(z)\le (10/(9\sqrt2))^d .
\]
Apply the positive Jackson convolution of R499 to
\(f((1+\cos\theta)/2)\). The result is a polynomial
\(g\) in \(z\) of degree at most \(d-k\) with sup norm
at most \(\|f\|_\infty\) on \([0,1]\) and approximation
error at most \(C\operatorname{Lip}(f)/d\).
For \(d\le4\) the constant can be enlarged to cover the
constant approximation. If \(f\ge0\), then \(g\ge0\).
Consequently \(p/Q=gQ_k/Q\) is a rational test
with numerator degree at most \(d\) and uniform
approximation error given by the first term of (5)
up to \(2M\).

The cosine coefficients have magnitude at most
\(2\|f\|_\infty\). The coefficient norm of \(T_j(2z-1)\)
is at most \(7^j\) from its recurrence, so
\(\|gQ_k\|_{1,\mathrm{coef}}\le C^d\|f\|_\infty\).
Apply R500's partial fraction coefficient bound to
this numerator. It is valid for any polynomial of
degree at most \(d\), including degree below \(d\).
The data error in the \(d+1\) transform values gives
the last term of (5).

If all separations over a full padded period give
the certified Fourier errors, choose \(d\) comparable
to \(\log(1/\epsilon)\) with a sufficiently small
constant to balance the terms. The finite estimate
also requires the chosen nodes to be available at that
period. For fixed anchor and band width, R500 supplies
nodes as long as \(d\le c_{\eta,\kappa}U\) and the
cutoff is sufficiently fine at that \(U\).

## 2. Limitation of the scalar transform data

For positive probability measures on any fixed
subinterval of \([0,1]\), place even and odd binomial
weights as in R499 on \(n+1\) equally spaced points.
The first \(n-1\) polynomial moments of their
difference vanish, including the zeroth. For every
\(0\le t\le\eta\) the geometric series gives transform
discrepancy at most \(2\eta^n/(1-\eta)\).
A Lipschitz tent alternating between zero and the node
spacing witnesses a difference proportional to \(1/n\).
Given a tolerated error, take the smallest \(n\)
for which the geometric upper bound is below it.
This proves the lower order \(1/\log(1/\epsilon)\)
for uniform scalar transform data in this fixed band.
It leaves open improvement from wider frequency access
or from operator information specific to the mark.

## 3. A fixed nonzero energy interval

The inverse \(z\mapsto\omega\) and \(w_\kappa^{-1}\)
from R500 are smooth with bounded first derivatives
on any compact positive-energy shell and fixed
neighborhood, uniformly at fine cutoff for anchors
bounded above and below and large residual periods.
For a Lipschitz taper \(f_\omega\) supported there,
test \(f(z)=f_\omega(\omega(z))/w_\kappa(\omega(z))\)
extended by zero outside the neighborhood. For matched
folded measures using the same change of variables,
(5) controls their shell readings in the original
folded weights \(\rho\). A comparison between different
cutoffs also needs a bound on the convergent weights and
spectral coordinate on the shell, or an explicit common
spectral representation.

Under R486's hypotheses on the reference, length and
errors, one could apply its taper with
\(K_P=o(\min\{U,\log(1/\epsilon_P)\})\) and
a bounded mass in the folded readings. This conclusion
requires the same reference on the shell, the stated
period and cutoff order, and a controlled comparison of
all ordinary word readings entering the folded mark.
The spectral comparison alone supplies neither that
reference for ordinary four-dimensional Wilson fields nor
a vanishing upper bound on an actual physical shell.
