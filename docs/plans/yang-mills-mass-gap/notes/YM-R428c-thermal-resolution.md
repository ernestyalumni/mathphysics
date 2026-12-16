# YM-R428c K8c. Resolving the thermal weights at the critical ranks

## Proposed theorem

Use the periodic SU(2) setting of K8a and K8b.
Fix the spatial mesh and take even sides \(L\to\infty\).
The underlying models are the continuous-time rotor
and the Wilson step with \(t\ge t_0>0\). Write
\(E_i=\Delta_i/\kappa\) for normalized excitation
energies, \(E_0=0\), and use
\[
 q=p\kappa,\quad z=q\xi^2,\quad
 Z_p=\sum_{i\ge0}e^{-qE_i},\quad
 B_p=\sum_{i=1}^{N}e^{-qE_i},\qquad N=3L^3 .
\]
The thermal probabilities are \(\pi_i=e^{-qE_i}/Z_p\).
Stay inside the common small coupling window of
K7b at `f98936dc` and K8a at `482104f7`.
Assume
\[
        z\to\infty,\qquad z=o(L^2),\qquad
        B_p\longrightarrow \mu\in(0,\infty).                  \tag{1}
\]
This includes the fixed-product Wilson scaling of
K8b at `463dd0d0`. Put \(g=g(\xi,t)\) for the
normalized bottom on the infinite spatial lattice
in the **limiting torus dispersion** sense of K8a.
Use its current value for every member of the
sequence. The cost of a shift in the center is
multiplied by q.

**Claim conditional on these inputs.** For every fixed
integer \(j\ge1\) and every real a,
\[
 \boxed{\displaystyle
 e^{-qjg}\#\{i:E_i\le jg+a/q\}
       \ \longrightarrow\
           \frac{\mu^j}{j!}\frac{(a_+)^{3j/2}}{\Gamma(1+3j/2)}.} \tag{2}
\]
The corresponding cumulative thermal probability
tends to
\[
 e^{-\mu}
 \left(\sum_{\ell=0}^{j-1}\frac{\mu^\ell}{\ell!}
             +\frac{\mu^j}{j!}\,G_{3j/2}(a)\right),             \tag{3}
\]
where \(G_h\) is the distribution function of a
Gamma law with shape h and unit **rate**, taken to
be zero for \(a\le0\).

Thus if \(R/e^{qjg}\to c\in(0,\infty)\), the
limiting **best retained fraction** at total rank R
is (3) with
\[
          a_c=\left(\frac{c\,j!\,\Gamma(1+3j/2)}{\mu^j}
                                                    \right)^{2/(3j)}.
                                                                    \tag{4}
\]
Indeed (2) is continuous and strictly increasing in a
at \(a_c\). Bracket the ordered first R eigenvalues
using thresholds just below and above it, then use
continuity of (3). This covers all ties. The maximum
over subspaces follows by the spectral variational
principle. Formula (4) concerns rank on a whole slice
and gives no upper on an individual bond dimension.

The scale follows from K8b (4),
\[
             e^{qg}\sim
           \frac{L^3}{\mu (2\pi z)^{3/2}\sqrt{\det\mathcal M}} . \tag{5}
\]
In particular on K8b (1) it is asymptotic to
\(e^{c_0}p^3/(\log p)^{3/2}\), where \(c_0\)
denotes the offset in that trajectory, distinct
from the rank factor c above. This resolves a
logarithmic factor left open by the rank thresholds
in K8b §3.

## Labels

**Conjectured** pending review. The proof uses only
the first-band dispersion and an exponentially
accurate comparison of full partition functions
with exponentiated first-band weights at the same
and **later** periods. No spectral isolation of all
higher groups, infinite-volume scattering theorem
or assumption of independent physical particles is
needed.

## Evidence

### 1. The fine distribution of the first band

Consider a random normalized energy chosen from
the first N excitations with weights \(e^{-qE_i}/B_p\).
Then
\[
          q(E_i-g)\ \Longrightarrow\ \operatorname{Gamma}(3/2,1).
                                                                    \tag{6}
\]
One way to see this is K8b's Gaussian sum with a
bounded continuous test of \(q(E_i-g)\). On scales
\(y=\sqrt z\, k\), the test argument differs from
\(y^\top\mathcal M y/2\) by \(o(1)\) on compact
balls. The tails are uniformly Gaussian and other
branches are negligible by the same estimates
as for (4) there. In the limiting integral, change
variables to \(\mathcal M^{1/2} y\). The tested
variable is half the squared norm of a standard
three-dimensional Gaussian, giving (6) regardless
of the varying positive Hessian.

We next pass from this one-band statement to the
**full** measure. We give the details because a
weak distributional limit on an order-one energy
scale cannot simply be magnified by q.

### 2. Exponential accuracy of all nonnegative integer moments

For the rotor set \(\tau=1\) and use later periods
\(p+n/\kappa\). For Wilson set \(r=\lceil1/\kappa\rceil\),
\(\tau=\kappa r\), and use integer periods \(p+nr\).
Here \(n=0,1,\ldots\). Thus \(1\le\tau\le C(t_0)\).
In both cases the new normalized time is \(q+n\tau\).
Keep **all couplings and the spatial lattice fixed**
in making these shifts.

Set \(x_i=e^{-\tau E_i}\) and introduce the finite
measures on \([0,1]\)
\[
       \nu=\sum_{i\ge0} e^{-qE_i}\delta_{x_i},\qquad
       \nu_1=\sum_{i=1}^{N} e^{-qE_i}\delta_{x_i},\qquad
       \widehat\nu=\sum_{l\ge0}\frac{\nu_1^{*l}}{l!}.            \tag{7}
\]
The convolution in (7) **multiplies** coordinates,
with zeroth power \(\delta_1\). It merely constructs
a comparison measure. Its nth moment is exactly
\(\exp(\sum_{i=1}^N e^{-(q+n\tau)E_i})\).

There is a fixed \(\delta_0>0\) with
\[
    \sup_{n\ge0}\left|\int x^n\,d(\nu-\widehat\nu)(x)\right|
                          \le C e^{-\delta_0 q}.                \tag{8}
\]
Indeed by K7b \(N e^{-(431/90)q}\le B_p=O(1)\).
The error of K7b (1) at every later time is bounded
by \(C(1+q)N e^{-(24/5)q}\) for sufficiently large
q. Use \(24/5-431/90=1/90\), and take for instance
\(\delta_0=1/180\). Both log traces under comparison
are bounded uniformly at later periods, so exponentiation
preserves the bound up to an absolute factor along
this sequence. Their values give the moments in (8).
In particular the masses are bounded and \(Z_p\to e^\mu\).
The small positive margin in the uniform pressure
comparison is essential here.

### 3. A local Fourier test at resolution \(1/q\)

Pass to a subsequence along which \(\tau\to\tau_*>0\)
and \(g\to g_*>0\). These are bounded away from zero
and infinity. The limiting atoms on the x scale are
\(x_l^*=\exp(-\tau_* l g_*)\). By (6)–(7),
\(\widehat\nu\) converges weakly to
\(\sum_{l\ge0}(\mu^l/l!)\delta_{x_l^*}\). The exponential
series tail is uniformly small because \(B_p\) is bounded.
Equation (8) and uniform polynomial approximation give
the same weak limit for \(\nu\).

Fix j and take a continuous nonnegative cutoff f of
norm at most one, identically one on a neighborhood
of \(x_j^*\) and supported strictly between its two
adjacent atoms. Set \(x_j(q)=\exp(-\tau jg)\).
For each real \(|s|<\delta_0\),
\[
    \int f(x)e^{isq(x-x_j(q))}
                     \,d(\nu-\widehat\nu)(x)\longrightarrow0.    \tag{9}
\]
For a fixed polynomial replacing f the sum of absolute
coefficients of its product with \(e^{is qx}\) is
at most its coefficient sum times \(e^{|s|q}\).
The power series converges absolutely on \([0,1]\).
Apply (8), then approximate f uniformly, using the
bounded masses and unit modulus of the phase on
the interval. No degree of approximation depending
on q is required for this cutoff.

Under the comparison measure, only the term \(l=j\)
contributes to the limit in this test. In that term
take j independent draws using \(\nu_1/B_p\). By
(6) the sum of their variables \(q(E_i-g)\)
converges to \(Y_j\sim\operatorname{Gamma}(3j/2,1)\).
The identity
\[
 q(x-x_j(q))=
 x_j(q)\,q\big(e^{-\tau\sum_{h=1}^j (E_{i_h}-g)}-1\big)
\]
then gives the limit \(-\tau_*x_j^*Y_j\).
The mass factor is \(\mu^j/j!\). Terms at other
fixed l have vanishing cutoff mass, and the series
tail is uniformly negligible. Thus (9) implies
convergence of the characteristic functions of
the localized actual measures to those of this
scaled Gamma measure on a neighborhood of zero.

### 4. Why a neighborhood of zero suffices here

Local agreement of characteristic functions alone
does not in general imply equality of measures.
We use the exponential moment of the target.
Normalize the localized measures by their masses,
which tend to \(\mu^j/j!>0\). Write v for the
scaled coordinate \(q(x-x_j(q))\). Average the
deficit \(1-\Re\varphi(s)\) of their characteristic
functions over \([-b,b]\), \(0<b<\delta_0\).
This integrates \(1-\sin(bv)/(bv)\), at least
\(1/2\) on \(|v|\ge2/b\). By bounded convergence
the limit average tends to zero as \(b\downarrow0\),
since the reference characteristic function is
continuous at zero. This proves tightness.

Any subsequential limit now has the reference
characteristic function on that real interval.
For each positive integer n, its integrals of
\[
                \frac{(2-2\cos(hv))^n}{h^{2n}}
\]
agree with the reference whenever \(n|h|<\delta_0\),
by the finite trigonometric expansion. Apply Fatou
as \(h\to0\) to obtain a finite moment of order
\(2n\), then dominated convergence using \(|v|^{2n}\)
to show equality of these even moments. The series
for \(\cosh(b'v)\) now gives a finite integral for
some \(b'>0\), since the reference is a scaled
Gamma law. Both characteristic functions extend
analytically to the resulting strip. Equality near
zero gives equality throughout the strip and hence
equality of the measures. This proves weak convergence
on the localized scale.

For example choose as a coarse window
\(|E-jg|<g/3\). Its x boundaries stay in the gaps
between atoms in the subsequence limit. Choose f
inside this limiting window. Replacing f by the
indicator of the moving window changes the integrals
of bounded tests by \(o(1)\), since the difference
is supported away from every limiting atom. On
the resulting tight scale,
\[
       q(E-jg)=-\frac{q}{\tau}
                \log\left(1+\frac{v}{q x_j(q)}\right)
              =-\frac{v}{\tau x_j(q)}+o(1)
\]
uniformly on compact v sets. Thus the actual
unnormalized thermal measure of \(q(E-jg)\) in
that window converges to
\((\mu^j/j!)\operatorname{Gamma}(3j/2,1)\).
This result no longer depends on the subsequential
values \(\tau_*,g_*\), so it holds along the entire
sequence. The coarser cumulative mass strictly
below the window tends to \(\sum_{l<j}\mu^l/l!\)
by §3. Dividing by \(Z_p\) proves (3).

### 5. Reweighting to count states

For \(y_i=q(E_i-jg)\) we have exactly
\[
      e^{-qjg}\#\{i:y_i\le a\}
                =\sum_{y_i\le a}e^{y_i}e^{-qE_i}.
\]
The part below the coarse window costs at most
\(e^{-qg/3}Z_p=o(1)\). On the window the test
\(e^y 1_{\{y\le a\}}\) is bounded on the real
line and is continuous off a single point, of
zero limiting measure. Hence with \(h=3j/2\)
the right side tends to
\[
             \frac{\mu^j}{j!}\int_0^{a_+}
                    \frac{y^{h-1}}{\Gamma(h)}\,dy
               =\frac{\mu^j}{j!}
                    \frac{(a_+)^h}{\Gamma(1+h)} .
\]
This proves (2). The vacuum at \(j=0\) is a
separate atom with exact energy zero, giving
limiting probability \(e^{-\mu}\). There is no
shape-zero Gamma variable in the argument.

### 6. A second route to the dispersed thermal law

The inversion in §§2–4 works for any one-band
fine limit with a finite two-sided exponential
moment. In particular return to K6 at `37670cf0`,
where \(q\xi^2\to\sigma<\infty\) and
\(N e^{-4q}\to\lambda\in(0,\infty)\).
Use center four in place of g and just the first
group of K6. Uniform analytic control of its
three by three symbol gives the one-band count law
\(\sigma X\) there, of bounded support. Indeed
the first group has no exceptional free rows,
and its matrix after division by \(\xi^2\) is
the second-order symbol up to \(O(\xi^2)\) by
evenness. The scalar determinant estimate of
K8a §2 suffices across degeneracies. The case
\(\xi=0\) is immediate. The Riemann sum gives
\(B_p\to\lambda F\), and the thermal one-band
law is the count law multiplied by \(e^{-\sigma X}/F\)
with the notation of K6.

The same moment proof then gives the j-fold
convolution of these tilted laws with thermal
mass \((\lambda F)^j/j!\) before normalization.
On reweighting by \(e^y\), the limit at continuity
points in (2) becomes
\[
    \frac{\lambda^j}{j!}
       \Pr\{\sigma(X_1+\cdots+X_j)\le a\}
\]
with center \(4j\) on its left. This supplies
a separate thermal and local count check using
K7b, under its period conventions. It does not
by itself count all exceptional high rows in
a complete isolated contour. K6 treats the
whole contour and also allows real spectral
powers for Wilson time.

## Limits and review

A Sol paper check covered the uniform moment error,
the local characteristic function argument including
moment determinacy, the change of coordinates,
the cutoff and the rank bracketing. This proof
awaits independent source review. The moment
comparison is an analytic estimate on exact traces.
It is poorly conditioned as a reconstruction
procedure on noisy data since the exponential test
uses coefficient sum up to \(e^{|s|q}\). No stable
numerical inversion is claimed.

The logarithmic improvement in (5) is a spectral
benchmark. It does not ensure that a computationally
tractable tensor basis achieves this rank or that
an error in a variational vacuum stays small after
propagation. The conclusion does not extend the
allowed magnetic interaction to a spatial continuum
limit.
