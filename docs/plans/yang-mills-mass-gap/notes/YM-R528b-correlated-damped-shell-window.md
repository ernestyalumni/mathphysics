# YM-R528b. A correlated damped shell bound with linear physical windows

## Result and labels

The derivation below is **conjectured** pending independent proof
review. A signed combination of R525 damped readings has a single
exact error kernel in the finite folded measure. A vanishing factor
at the zero-energy endpoint suppresses the backward part of this
kernel. At fixed physical anchor and with matching finite folded
readings, the window and remaining period can be chosen linear in
filter degree in physical time. The error then decays exponentially
in the degree, with constants uniform in sufficiently small lattice
spacing. The finite shell upper bound holds for an arbitrary positive
folded measure.

## 1. One combination of ordinary time samples

Fix a physical anchor \(\kappa_0>0\), let
\(q=e^{-a\kappa_0}\ge1/2\), and put \(\epsilon=1-q\). Let
\(x=e^{-a\omega}\) and \(z(x)=\epsilon x/(1-qx)\).
Keep the R525 time geometry \(U=Na,\ \delta=\ell a\), with
positive integer shift \(\ell\) and \(K=N-\ell\ge2M\).
The folded measure \(\rho\) is in the \(x\) variable below.
Take \(0<z_g<r<s<1\), \(0<\eta\le1/8\), and put
\[
 \theta=\operatorname{arcosh}(2r/z_g-1),\qquad
 \log(1+\eta)<\theta.
\]
For integers \(n\ge1,\ m\ge0\), let \(d=2(n+m)\).
Choose distinct nodes \(t_i\in[\eta/2,\eta]\),
\(1\le i\le d\), and an anchor \(t_0=0\). Define
\[
 Q(z)=\prod_{i=1}^d(1+t_i z),\qquad
 p(z)=\frac{(1+\eta)^d\,T_n(2z/z_g-1)^2}{T_n(2r/z_g-1)^2}
           \left(\frac{1-z}{1-s}\right)^{2m},
 \qquad g(z)=p(z)/Q(z).
\]
The numerator and denominator have degree \(d\). The filter is
nonnegative on \([0,1]\), and \(g\ge1\) on \([r,s]\).
The last factor is at least one on that shell.
The real dampings \(\gamma_i=q-\epsilon t_i\) lie in \((0,q]\)
because \(q\ge1/2\) and \(t_i\le1/8\). They correspond to
\(\kappa_i=-a^{-1}\log\gamma_i\ge\kappa_0\).
A larger unregistered node could make \(\gamma_i\) negative,
which would no longer describe real positive damping.
The range above supplies the admissible dampings throughout.

Take the unique partial fractions
\(g(z)=\sum_{i=0}^d c_i/(1+t_i z)\). Set
\[
 F(x)=\frac{g(z(x))}{1-qx}=\sum_{i=0}^d\frac{c_i}{1-\gamma_i x},
 \quad
 W_j=\sum_{i=0}^d c_i\gamma_i^j,\quad
 P_M(x)=\sum_{j=0}^{M-1}W_j x^j.
\]
The common finite reading is
\[
 \mathcal H_M=a\sum_{j=0}^{M-1}W_j
                  [C(ja)-C((j+\ell)a)] .
\]
R525's folded identity gives
\[
 \mathcal I-\mathcal H_M
   =\int \mathcal E_M(x)\,d\rho(x),\qquad
 \mathcal E_M(x)=a(1-x^\ell)
       [F(x)-P_M(x)+x^K P_M(1/x)],                    \tag{1}
\]
where \(\mathcal I=\int g\,d\mu_a\) is the combined infinite
forward reading. The product \(x^K P_M(1/x)\) is a polynomial,
with strictly positive lowest power because \(K\ge2M\).
At \(x=0\) both terms of the difference vanish. At \(x=1\)
the time difference vanishes. There is no division by
\(x-\gamma_i\), so exact and near resonance cause no singularity.
The common finite reading drops any additive constant in \(C\).

## 2. Bounds uniform at small lattice spacing

Put \(R_1=1+\epsilon/6\), \(R_2=1+\epsilon/3\),
\(D_0=1+6/z_g\), and define
\[
 B_{n,m}=
  \left(\frac{1+\eta}{1-3\eta}\right)^{2(n+m)}
  (2D_0+1)^{2n}\left(\frac{4}{1-s}\right)^{2m}.
\]
This bounds \(|g|\) on the complex disk \(|z|\le3\).
The Chebyshev recurrence gives \(|T_n(w)|\le(2D_0+1)^n\)
for \(|w|\le D_0\), and \(|1+t_i z|\ge1-3\eta\).
Also the reduced function \(g(z)/(1-z)^{2m}\) has supremum at
most \(B_{n,m}/4^{2m}\) there, with its value at \(z=1\)
defined by continuation. In particular \(g\) has a zero of
order \(2m\) at \(z=1\) when \(m>0\).

On \(|x|=R_2\) the bound \(1-qR_2\ge2\epsilon/3\) gives
\(|z(x)|\le7/4<2\). By Cauchy's derivative estimate,
\(\sup_{|z|\le2}|g'(z)|\le B_{n,m}\). Subtract the anchor
part in \(F\) and estimate the circle average of the residual,
\[
 F(x)=\frac{g(0)}{1-qx}
       +\frac{g(z(x))-g(0)}{1-qx},\qquad
 \left|\frac{g(z(x))-g(0)}{1-qx}\right|
      \le\frac{B_{n,m}\epsilon R_2}{|1-qx|^2}.
\]
The average of \(|1-qR_2 e^{i\vartheta}|^{-2}\) is
\((1-q^2R_2^2)^{-1}\), by the convergent geometric series.
Thus the average of the residual is at most \(7B_{n,m}/4\).
The anchor coefficient is \(g(0)q^j\). Cauchy's coefficient
formula gives
\[
                    |W_j|\le3 B_{n,m}R_2^{-j}.          \tag{2}
\]
Using an average of the residual is important here, since a
pointwise supremum of \(F\) can carry a factor \(1/\epsilon\).

For \(0\le x\le1\) the forward tail is at most
\(3B_{n,m}R_2^{-M}/(1-R_2^{-1})\).
For \(x\le1/R_1\), the backward polynomial is at most
\(3B_{n,m}R_1^{-K}/(1-R_1/R_2)\), by summing (2) termwise.
For \(x\ge1/R_1\), compare \(P_M(1/x)\) with \(F(1/x)\).
The Taylor tail at that argument is at most
\(3B_{n,m}(R_1/R_2)^M/(1-R_1/R_2)\).
Finally, for \(1\le y=1/x\le R_1\),
\[
 |1-z(y)|=\frac{|1-y|}{1-qy}
       \le\frac{13}{10}\frac{1-x}{\epsilon},\qquad
     1-qy\ge5\epsilon/6.
\]
The reduced bound on \(g\) therefore gives
\[
 |F(1/x)|\le \frac{6 B_{n,m}}{5\epsilon}
                  \left(\frac{1-x}{\epsilon}\right)^{2m}.
\]
Use \(1-x^\ell\le\ell(1-x)\) and maximize
\(e^{-K(1-x)}(1-x)^{2m+1}\). Since
\(\epsilon\le a\kappa_0\le2\epsilon\),
\(1-R_2^{-1}\ge2\epsilon/7\), and
\(1-R_1/R_2\ge\epsilon/7\), (1) yields
\[
\begin{split}
 \sup_{0\le x\le1}|\mathcal E_M(x)|
 \le B_{n,m}\bigg[&
     \frac{21}{\kappa_0}R_2^{-M}
   + \frac{42}{\kappa_0}
            \left((R_1/R_2)^M+R_1^{-K}\right)\\
   &+\frac65\,\delta
        \left(\frac{2m+1}{eK\epsilon}\right)^{2m+1}
             \bigg] =:\mathcal E^+ .                  \tag{3}
\end{split}
\]

## 3. Linear windows and a gapped control

Choose \(m=\lfloor\alpha n\rfloor\) for
\[
 0<\alpha< \frac{\theta-\log(1+\eta)}
                       {\log((1+\eta)/(1-s))}.
\]
On \(z\le z_g\), \(|T_n|\le1\) and \(Q\ge1\), so the ideal
gapped-control bound is
\[
 \sup_{[0,z_g]}g
 \le4\exp\left[-2n\{\theta-\log(1+\eta)
                   -\alpha\log((1+\eta)/(1-s))\}\right]. \tag{4}
\]
Thus the endpoint zero does not erase the exponential suppression
at the gapped control. In (3), \(B_{n,m}\le e^{b n}\) with
\[
 b=2(1+\alpha)\log\frac{1+\eta}{1-3\eta}
       +2\log(2D_0+1)+2\alpha\log\frac{4}{1-s}.
\]
All of \(\log R_2,\ \log(R_2/R_1),\ \log R_1\) are at least
\(\epsilon/7\). For any fixed \(\xi>0\), choose
\[
\begin{aligned}
 L_M&=\frac{14(b+\xi+1)}{\kappa_0},\\
 L_K&=\max\left\{L_M,\
       \frac{6\alpha}{e\kappa_0}
                     \exp\!\left(\frac{b+\xi+1}{\alpha}\right)\right\},\\
 M&=\lceil L_M n/a\rceil,\qquad
 K=\max\{\lceil L_K n/a\rceil,\,2M\},\qquad N=K+\ell .
\end{aligned}
\]
For \(n\ge1/\alpha\),
\(\alpha n\le2m+1\le3\alpha n\). The selected
\(K\epsilon\ge\kappa_0 L_K n/2\) bounds the last power in
(3) by \(e^{-(b+\xi+1)n}\). The first three factors satisfy
this bound using \(aM\ge L_M n\) and \(aK\ge L_K n\).
If \(\delta\) stays in a fixed compact positive interval,
(3) is \(O(e^{-\xi n})\) uniformly in \(a\). Both \(Ma\)
and \(Na\) grow at most linearly in \(n\), with constants
depending on the fixed shell and anchor. The explicit
constants can be large.

For a physical shell \(0<A<B\), the anchor variable
\(z(e^{-a\omega})\) converges uniformly on it to
\(\kappa_0/(\kappa_0+\omega)\).
A fixed outer interval \([r,s]\subset(0,1)\) contains
this image for sufficiently small \(a\). If
\(0<\delta_-\le\delta\) then the raw-shell anchor lower bound is
\[
  w_*=\frac{1-e^{-\delta_- A}}{\kappa_0+B}>0
\]
by \(1-e^{-a(\kappa_0+\omega)}\le a(\kappa_0+\omega)\).
It follows that
\[
 \rho([A,B]) \le
       \frac{\mathcal H_M+\mathcal E^+\|\rho\|}{w_*}.    \tag{5}
\]
Here the notation on the left uses the energy coordinate
of the same folded measure. The inequality is unconditional.
The known anchor total weight is at most
\((a/\epsilon)\|\rho\|\le(2/\kappa_0)\|\rho\|\).
Combining (3) and (4) therefore shows that (5) decays
exponentially on the gapped control with uniformly bounded
\(\|\rho\|\).

## Scope

Formula (5) uses actual finite folded readings of both orientations
with a common normalization. Their matching to native physical
words and their errors need separate control. If the measured
\(C(ja)\) have absolute errors \(\zeta_j\), the linear combination
has additional error at most
\(a\sum_j |W_j-W_{j-\ell}|\zeta_j\), with \(W_j=0\) outside
\(0\le j<M\). Estimate (2) can still lead to an exponentially
growing raw precision requirement. It avoids paying separately
for each scalar resolvent error in the time-window correction.
The stated physical time scale concerns window truncation. It
does not imply that the required correlations are available at
that accuracy or that a native physical shell is empty.
