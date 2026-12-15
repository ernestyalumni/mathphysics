# YM-R428c K8b. The logarithmic correction at fixed magnetic product

## Proposed result

Keep the spatial mesh fixed on even periodic cubes
with \(N=3L^3\). Consider the physical SU(2) Wilson
step with temporal coupling t and spatial coupling s.
Use the rotor \(K-uM\) in the normalization of K8a
at `d2a05af0`. Write \(\Delta_R(u)\) for the
infinite-side limit of its dimensionless **finite-box**
gap and \(\mathcal H_R(u)\) for the Hessian of its
lowest dispersion at momentum zero in the same energy
units. In particular
\[
          \Delta_R(u)=6-\frac{71}{840}u^2+O(u^4),\qquad
          \mathcal H_R(u)=\frac{u^2}{63}\mathbf1+O(u^4).
\]
The first meaning of this limit is spectral convergence
on the tori. Identifying the gap in an infinite-volume
reconstruction is a separate issue.

**Conditional on K7b at `336b846f` and K8a**, fix a
sufficiently small **nonzero** u and any \(c\in\mathbb R\).
Take integer \(p\to\infty\) with
\[
  L=2p,\qquad
  t=\frac{\Delta_R(u)\,p}
              {3\log p-\tfrac32\log\log p+c},\qquad
  s=u/t .                                                       \tag{1}
\]
The vacuum-normalized full trace and its purity cost
then satisfy
\[
 \boxed{\begin{aligned}
   \log Z_p&\longrightarrow
     \mu=8e^{-c}
       \frac{(\Delta_R(u)/(6\pi))^{3/2}}
                         {\sqrt{\det\mathcal H_R(u)}} ,\\
   Z_{2p}&\longrightarrow1,\qquad
   H_p=\log(Z_p^2/Z_{2p})\longrightarrow 2\mu .
 \end{aligned}}                                                 \tag{2}
\]
In contrast with the finite-\(\sigma\) regime of
K6, \(st=u\) is now fixed and \(q\xi^2\) diverges.
Both the true limiting gap in the numerator of (1)
and the negative log-log correction in the denominator
matter. Using a finite Taylor approximation with a
fixed nonzero error in the gap can change the limit.

For \(j\ge0,\ 0<\alpha<1\), the best retained
fraction of this trace at total rank
\(N^{j+\alpha+o(1)}\) tends to
\[
              e^{-\mu}\sum_{i=0}^{j}\frac{\mu^i}{i!}.           \tag{3}
\]
A fixed positive rank retains only the vacuum fraction
\(e^{-\mu}\). At rank \(1+N\) the limit is
\((1+\mu)e^{-\mu}\). These are best-subspace statements
for the complete spatial slice. A tensor approximation
must also represent the corresponding states accurately.

For comparison, keep the same fixed nonzero u and use
the scale \(t=2p/(\log p+b)\) of K5, with fixed b.
Then \(\log Z_p,H_p\to\infty\) for sufficiently small
\(|u|>0\). In particular the crossover of K5 cannot
be extended to fixed magnetic product by simply
substituting this u in the old time scaling.

## Labels

**Conjectured** pending review of this proof and inputs.
No spatial continuum statement is made. The claims
concern a strongly anisotropic family of physical
transfers. K7b includes an explicit coupling window
for the pressure estimate alone. Here the small
radius for analyticity and the unique minimum from
K8a is also required.

## Evidence

### 1. One band at long times

Use the K7b definitions \(q=p\kappa,\ Z_p,\ B_p\)
and the K8a first symbol \(W(k,\xi,t)\).
Let
\[
   z=q\xi^2,\qquad
   g=g(\xi,t),\qquad
   \mathcal M=\nabla_k^2 w_1(0,\xi,t),
\]
where \(4+\xi^2 w_i(k,\xi,t)\) are the limiting
normalized energies. The convention at \(t=\infty\)
is the rotor. On the common small disk and for
\(t\ge t_0>0\) the following more general form holds
as \(L\to\infty,\ z\to\infty,\ z=o(L^2)\),
\[
       B_p=
       \frac{L^3 e^{-qg}}{(2\pi z)^{3/2}\sqrt{\det\mathcal M}}
                        (1+o(1)).                              \tag{4}
\]
All estimates are uniform in this regime. Each
momentum is counted once per branch, so the numerator
uses \(L^3\), not the number \(3L^3\) of faces.

Indeed the error in (1) of K8a changes a Boltzmann
factor by at most a relative \(e^{O(ze^{-c_0L})}-1=o(1)\).
After factoring out \(e^{-qg}\), the two other
branches and the part of the lowest branch outside
a fixed neighborhood of zero cost \(O(L^3 e^{-c_1z})\)
by the uniform separation. On that neighborhood
\[
 w_1(k)-w_1(0)=\tfrac12 k^\top\mathcal M k+O(|k|^3),
 \qquad w_1(k)-w_1(0)\ge c_2 |k|^2
\]
with uniform constants. In \(y=\sqrt z\,k\) coordinates
the mesh is \(2\pi\sqrt z/L\to0\). On any fixed ball
the summands differ uniformly from
\(\exp(-y^\top\mathcal M y/2)\) by \(o(1)\).
The mesh-volume times the sum over the complement of
a large ball is bounded by a Gaussian tail uniformly
in the parameters. For instance surround each mesh
point by its cell and dominate the cell by
\(C e^{-c_2 |y|^2/2}\) once the mesh is smaller than
one. The Gaussian matrices have eigenvalues in a
common compact subinterval of the positive axis.
Using the integral \((2\pi)^{3/2}/\sqrt{\det\mathcal M}\)
gives (4). K7b (3) now yields \(\log Z_p\sim B_p\).
Also
\[
         B_{2p}\le e^{-289q/90}B_p,
              \qquad H_p\sim 2B_p,
\]
where the first estimate uses the spectral lower
in the proof of K7b. Thus finite, vanishing and
diverging limits of (4) decide the corresponding
limits of the cost, with the factor two.

### 2. Converting the temporal scale

Put
\[
 \xi_\infty=4u/3,\quad g_\infty=g(\xi_\infty,\infty),
 \quad \mathcal M_\infty=\mathcal M(\xi_\infty,\infty).
\]
Then
\[
       \Delta_R(u)=\tfrac32 g_\infty,\qquad
       \mathcal H_R(u)=\tfrac32\xi_\infty^2\mathcal M_\infty .
\]
The expansions in the statement follow from
K8a (3). On (1), \(t\) is of order \(p/\log p\),
\(\kappa=3/(2t)+O(t^{-2})\), and
\(\xi=8s/(1-e^{-4\kappa})=\xi_\infty+O(t^{-1})\).
K8a gives both continuity of \(\mathcal M\) through
the endpoint, by coefficientwise convergence on a
common complex momentum strip, and the rate
\(g(\xi,t)=g_\infty+O((1+\log t)^6/t)\), by its
auxiliary-volume comparison and local analytic
dependence on \(\xi\). The rate is needed for the
exponent. Continuity alone suffices for the Hessian.
It follows that
\[
 \begin{aligned}
 qg &= \Delta_R(u)\,p/t+O(p(1+\log t)^6/t^2)\\
    &=3\log p-\tfrac32\log\log p+c+o(1),\\
 z/\log p&\to 3\xi_\infty^2/g_\infty .
 \end{aligned}
\]
Substitution in (4) gives
\[
    B_p\longrightarrow 8e^{-c}
       \frac{(g_\infty/(6\pi\xi_\infty^2))^{3/2}}
                       {\sqrt{\det\mathcal M_\infty}}=\mu .
\]
This proves (2).

At the K5 choice \(t=2p/(\log p+b)\) the same
comparisons give \(qg=(\Delta_R(u)/2)(\log p+b)+o(1)\).
The leading power of p in (4) is now
\(p^{3-\Delta_R(u)/2}\) with the dividing factor
\((\log p)^{3/2}\). By the strictly negative
second coefficient, \(\Delta_R(u)<6\) for all
sufficiently small fixed nonzero \(|u|\), proving
the asserted divergence. With the correct
\(\Delta_R(u)\) but omitting just the log-log term
from (1), (4) would instead tend to zero.

### 3. Thermal energy and spectral rank

Use the thermal probabilities
\(\pi_i=e^{-p\Delta_i}/Z_p\). There is convergence
in distribution under this measure,
\[
       \Delta_i/\kappa\ \Longrightarrow\
                 g_\infty\operatorname{Pois}(\mu).
                                                                    \tag{5}
\]
To see it, fix \(y\ge0\) and take an integer
\(r=\lfloor y/\kappa\rfloor\). Increase p by r
**on the same spatial lattice at the same couplings**.
The new \(q'=q+\kappa r\) satisfies \(q'-q\to y\),
and \(z'/z\to1\). The more general (4) applies
even though \(L=2p\) is now twice the original
period only. It gives \(B_{p+r}\to\mu e^{-yg_\infty}\).
Therefore
\[
       \mathbb E_\pi e^{-\kappa r(\Delta_i/\kappa)}
                =Z_{p+r}/Z_p
                  \longrightarrow
                    \exp\{\mu(e^{-yg_\infty}-1)\}.
\]
For the exact argument y, bracket by the two
integer shifts r and \(r+1\), with the same limit
because \(\kappa\to0\). The Laplace transform on
nonnegative variables proves (5), or take integer
y and use polynomial density for \(e^{-\Delta_i/\kappa}\)
on the unit interval.

Now
\[
    \frac{-\log\pi_i}{\log N}
          = \frac{q}{\log N}\frac{\Delta_i}{\kappa}
                         +\frac{\log Z_p}{\log N}
          \ \Longrightarrow\ \operatorname{Pois}(\mu)
\]
by \(qg_\infty/\log N\to1\). For
\(R=N^{j+\alpha+o(1)}\) take numbers
\(j<b_-<j+\alpha<b_+<j+1\).
All states with \(-\log\pi_i\le b_-\log N\)
fit inside rank R since each costs at least
\(N^{-b_-}\) of the total probability. Conversely
the mass inside any such spectral rank above the
upper information threshold is at most
\(R N^{-b_+}=o(1)\). The two thresholds have
the same limiting cumulative probability, which
gives (3). The variational principle makes the
spectral ordering optimal also among all subspaces
and for compression before taking the thermal
power, with the true vacuum normalization. At
fixed rank and at rank \(1+N\) the special cases
follow from K7b.

The convergence (5) is a law of thermal **energies**
in the full physical Hilbert space. It does not
postulate an exact particle-number operator. The
window in (3) leaves the smaller logarithmic factors
at integer powers of N open. Those require finer
control of the thermal distribution inside an
energy neighborhood of width \(1/q\) in normalized
units.

## Context and limits

The low-temperature interpretation in terms of a
dilute gauge excitation gas is discussed in K6 and
K7, with the earlier strong-coupling literature.
A separate Sol paper check covered the limiting
symbol, resolvent comparison, Gaussian normalization
and thermal shifts. It emphasized the distinct
continuity needed for the Hessian, supplied by
K8a §1. Cross-family proof review is pending.

The large-t direction in (1) shrinks the time step
and increases the volume. It leaves the spatial
regulator in place. In particular choosing a desired
crossover cost by (2) does not produce the isotropic
Wilson purity input of the continuum program.
No full lattice at (1) was contracted here.
