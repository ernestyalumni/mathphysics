# YM-R499. Sharp compact-band stability from ordinary separations

R486 controls bounded-Lipschitz readings from a real separation
window using a common exponential moment. At a certified
compact spectral cut there is a stronger rate from the same
separation window. The rate is optimal for general positive
measures supported in that cut. This supplies a comparison
option for the compact marked component of R471/R474.

## 1. Finite comparison

Let \(\mu,\nu\) be positive measures supported in
\([-\Lambda,\Lambda]\), each with mass at most \(M\), where
\(\Lambda>0\). Fix \(\delta>0\). For an integer \(n\ge4\),
take \(h=\delta/n\) and suppose the errors on the matched
data satisfy
\[
 \max_{0\le j\le n}
  \left|\int e^{-jh E}d(\mu-\nu)(E)\right|\le\epsilon .
\]
For a bounded Lipschitz function \(f\) on the cut,
\[
 \left|\int f\,d(\mu-\nu)\right|
 \le \frac{C M \Lambda e^{2\delta\Lambda}}{n}\,
               \operatorname{Lip}(f)
       + 4\|f\|_\infty\,\epsilon\,(C_{\Lambda,\delta}n)^n. \tag{1}
\]
Here \(C\) is absolute and \(C_{\Lambda,\delta}\) is finite.
For a uniform error bound on the separation window one
may choose \(n=\lfloor A/(4\log A)\rfloor\), with
\(A=\log(1/\epsilon)\) sufficiently large. The corresponding
bounded-Lipschitz error is \(O(\log A/A)\) with constants
depending on \(\Lambda,\delta,M\).

Put \(z=e^{-hE}\), \(z_\pm=e^{\pm h\Lambda}\), and
\(x=(2z-z_+-z_-)/(z_+-z_-)\). For \(-1\le x\le1\) the
map back to energy satisfies
\[
 |E'(x)|=\frac{z_+-z_-}{2hz}\le\Lambda e^{2h\Lambda}.
\]
The even periodic function \(g(\theta)=f(E(\cos\theta))\)
has Lipschitz constant at most
\(\Lambda e^{2\delta\Lambda}\operatorname{Lip}(f)\).
Convolve it with the normalized positive Jackson kernel
\[
 J_k(\theta)=\frac{1}{N_k}
     \left(\frac{\sin(k\theta/2)}{\sin(\theta/2)}\right)^4,
 \qquad k=\lfloor n/2\rfloor+1.
\]
The degree is \(2(k-1)\le n\), and \(N_k\asymp k^3\).
Indeed the integrand is bounded above by
\(C\min(k^4,|\theta|^{-4})\), and bounded below by \(c k^4\)
on \(|\theta|\le 1/k\). Splitting the first absolute
moment at \(1/k\) gives \(C/k\). Thus the convolution
is a cosine polynomial at most \(\|f\|_\infty\) in norm
and within \(C\Lambda e^{2\delta\Lambda}\operatorname{Lip}(f)/n\)
of \(g\). The Fourier cosine coefficients have absolute
value bounded by \(2\|f\|_\infty\). The Jackson kernel step
is classical. See Powell, *Approximation Theory and
Methods*, §15.2, and Wang et al., JMLR 17(2016),
[Definition 7 and Theorem 8](https://www.jmlr.org/papers/volume17/14-388/14-388.pdf#page=12).

Back in \(z\), the cosine functions are \(T_j(x(z))\).
For the coefficient absolute norm \(|\cdot|_1\), let
\(D=2|x(z)|_1+1\). From the three term recurrence and
submultiplicativity, \(|T_j(x(z))|_1\le D^j\).
Since \(z_+-z_-\ge2h\Lambda\) and \(z_\pm\) are uniformly
bounded, \(2\le D\le C_{\Lambda,\delta} n\) after increasing
the constant. Summing the geometric bound proves the
second term of (1). Positivity is used only for the total
variation bound \(2M\) on the approximation residual.

## 2. Sharpness for compact positive measures

Fix a compact interval \([a,b]\) of positive length in
the allowed cut, and let \(x_j=a+(b-a)j/n\).
Put binomial weights \(2^{1-n}\binom nj\) on the even
points for \(\mu_n\) and on the odd points for \(\nu_n\).
Each is a probability measure. For all real \(|t|\le\delta\),
\[
 \int e^{-tE}\,d(\mu_n-\nu_n)(E)
     = 2^{1-n}e^{-at}(1-e^{-(b-a)t/n})^n .
\]
Its largest absolute value on that window is between
\(c(d/n)^n\) and \(C(d/n)^n\), where \(d=\delta(b-a)/2\)
and the positive constants depend only on the interval
and \(\delta\). For the lower bound evaluate at \(t=\delta\)
and use \(e^{-u}u\le1-e^{-u}\). The corresponding upper
bound follows from \(|1-e^{-u}|\le e^{|u|}|u|\).
The piecewise linear tent with height \((b-a)/n\) at
the even points and value zero at the odd points has
Lipschitz constant one, and norm at most one for large
\(n\). Its expectations differ by \((b-a)/n\).
Consequently uniform real-window errors alone allow a
bounded-Lipschitz error of order \(\log A/A\).
Monotonicity in the tolerated error and the asymptotically
adjacent values of \(n\log n\) give the same lower order
between consecutive errors in the construction. This
obstruction is already supported in one positive interval.

## 3. Use with a marked Wilson spectral cut

On a fixed lattice use the positive joint marked measure in
R471. Restrict to \(E_i,E_j\le\Lambda\) in the same vacuum
energy convention. That part has \(|E_j-E_i|\le\Lambda\).
To use (1), take the nonnegative restricted measure, preserve
the word and reference delay, and retain the two level cut
in both compared readings. Direct short-window trace values
for the full mark include the terms with at least one
energy above \(\Lambda\). Valid compact inputs require
verified subtraction or a certified upper enclosure for
those terms at every chosen separation. A trace
certificate for high terms only on the target shell cannot
give this uniform moment comparison. It can still bound
their mass when adding back the targeted shell at the end.

At each fixed physical outer period apply the comparison
along its native cutoff return. When it is used against a
common compact reference in R486, let \(\xi_P\) be the bound
for tests with sup norm and Lipschitz constant at most one.
Then the R486 taper only requires \(K_P\xi_P\to0\) for
the number of selected intervals. For fixed \(\Lambda\)
and uniform \(\epsilon_P\to0\) on the admissible window it
suffices that
\[
 K_P=o\!\left(
 \frac{\log(1/\epsilon_P)}{\log\log(1/\epsilon_P)}
 \right)
\]
for the compact comparison, along with the hypotheses on
combined lengths, the same reference on the taper
neighborhood, and control of the discarded shell mass.
If \(\Lambda\) grows, retain both \(\Lambda\)-dependent
constants in (1). The finite shell bound, same-insertion
compact moments and the two native returns remain proof
inputs for ordinary Wilson theory.
