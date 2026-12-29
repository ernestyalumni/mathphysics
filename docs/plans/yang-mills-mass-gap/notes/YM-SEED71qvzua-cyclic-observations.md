# YM-SEED71qvzua. A cyclic observation bound for the Wilson excited count

## Result

Keep the fundamental SU(2) Wilson transfer on the spatial cube of side
\(2m\), with \(m\ge2\), \(N=(2m)^3\), and one fixed coupling \(\beta>0\).
As in SEED71qvzu (1), let \(T=T_{\mathcal G}\) denote the physical transfer,
optionally projected also onto the sector even under translation by m
in a prescribed spatial direction. Extend by zero on the orthogonal
complement. With probability Haar on the raw spatial links, put
\[
 C=T^m,\quad Z=\operatorname{Tr}C,\quad \mu(x)=C(x,x)/Z,\quad
 \lambda=\|T\|,\quad M_h=\operatorname{Tr}[(T/\lambda)^h]=1+S_h^{\mathcal G}.
\]
Write \(\mu\) also for the resulting probability measure. For \(1\le j<m\)
use the **period-m** two-cut density relative to independent marginals,
\[
             R_j(x,y)=\frac{T^j(x,y)T^{m-j}(y,x)}{Z\mu(x)\mu(y)}.       \tag{1}
\]
Choose any integer \(2\le r\le m\) and set \(l=\lfloor m/r\rfloor\).
Observe a slice X through \(W_b=bX+B_b\), where \(B_b\) is standard
Brownian motion in the \(12N\) real quaternion coordinates, independent
of X. The two copies use independent noises. For \(0\le a<b\) let
\(\Delta=E[\cdot\mid W_a,W_b]-E[\cdot\mid W_a]\) on the single-copy
reference. Define the positive operator \(\mathcal R_{a,b}\) by the kernel
\((\Delta\otimes\Delta)(R_l-1)\) on the enlarged reference with noises.
Then
\[
 \boxed{\displaystyle
       \log M_m\ \le\ \frac{144r\beta N}{b}+
       \log\!\left[1+
        \left\{(\operatorname{Tr}\mathcal R_{a,b}^r)^{1/r}
                         +\eta_a\right\}^{r}\right].}                \tag{2}
\]
One may always use \(\eta_a=\exp(3qa/2)-1\), \(q=3N\). For \(m\ge12\),
\(\beta\ge1\) and \(0\le a\le1\), an alternative with an absolute constant is
\[
                   \eta_a=\exp[C_*(Na^4/\beta^2+Na^{12})]-1.         \tag{3}
\]
At exact observation and \(a=0\) one has simply
\[
              S_m^{\mathcal G}\le\operatorname{Tr}[(R_l-1)^r],        \tag{4}
\]
where 1 in a kernel denotes the projection onto constants. All powers
of kernels here are operator powers. The integral in (4) is a cycle
of r centered kernels. At order two SEED71qvzu (A) gives a sharper
purity comparison. Higher orders in (2) allow the small eigenvalues
of the observed operator to enter to the rth power.

For fixed r and \(m\ge\beta\to\infty\) one may take
\(a=o((\beta^2/N)^{1/4})\) and \(b/(\beta N)\to\infty\).
Then \(\limsup\operatorname{Tr}\mathcal R_{a,b}^r\le .0328\)
in the full physical sector, or \(\le .0164\) in the even sector,
would suffice for the thermal test of SEED71qvzo by SEED71qvzn (2)
and \(K_m\le2\log(1+S_m)\). The observation estimate does not
establish either of these smallness conditions.

## Labels

**Conjectured** pending independent review. **Source-claims** for the
transfer conventions, parallel face estimate, sector comparison and
downstream thermal implication. This is a paper argument.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzu-two-cut-window SEED71qvzq-lower-count SEED41e-odds SEED71qvzn-diagonal-sectors SEED71qvzo-mixed-transverse-entropy SEED71qvzsa-uniform-vacuum
do
    git show 5c77968b3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

Use the same transfer as SEED71qvzu, with SEED71qvzq §1 for the raw
Gaussian factor and SEED41e (3) for the parallel face estimate. The
argument below includes the normalizations and the gauge calculation
for the observation channel.

### 1. Cutting the true ring

Write \(a_0(x)=\exp[-\beta M_{\rm sp}(x)/2]\), where \(M_{\rm sp}\)
is the sum of spatial face prices \(c_f=1-\operatorname{Re}U_f\)
in unit quaternion notation. With \(\Pi_{\mathcal G}\) averaging site
gauges and optionally the half translation, T is
\[
        T=D\Pi_{\mathcal G}=\Pi_{\mathcal G}D,\qquad
        D(x,y)=a_0(x)\exp[-\beta|x-y|^2/2]a_0(y).
\]
The kernel is symmetric, strictly positive and positive semidefinite.
The Perron function of D is invariant, so \(\lambda\) is unchanged by
projection. The kernel of each projected power averages the relative
gauge and optional translation at its seam. One can integrate those
group elements independently on distinct arcs, since the projection
commutes with D and is idempotent.

Choose positive integers \(l_i\in\{l,l+1\}\) summing to m. At the r cuts
in clockwise order the actual probability law is
\[
       dP=Z^{-1}\prod_{i=1}^r T^{l_i}(x_i,x_{i+1})\prod_i dx_i,
       \qquad x_{r+1}=x_1.                                         \tag{5}
\]
Each marginal is \(\mu\), and each ordered adjacent pair has density
\(R_{l_i}\) relative to \(\mu\otimes\mu\). The closing arc from the last
cut to the first uses its own positive length. At \(r=2\) the two
directed edges are counted separately even though the two pair
marginals agree after reversal.

For a cyclic law write \(I_i\) for each adjacent mutual information and
\(\mathscr D\) for the relative entropy of the full law against the
product of its marginals. Use natural logarithms. For (5) the identity
\[
 \mathscr D=\sum_i E_P\log
 \frac{T^{l_i}(X_i,X_{i+1})}
      {\lambda^{l_i}\sqrt{\mu(X_i)\mu(X_{i+1})}}-\log M_m
\]
follows by multiplying the arc densities. Each ratio in the expectation
has integral at most one against \(\mu\otimes\mu\), by
\(\langle\sqrt\mu,T^{l_i}\sqrt\mu\rangle\le\lambda^{l_i}\).
Relative entropy against the normalized ratio therefore gives
\[
                    \log M_m\le\sum_i I_i-\mathscr D.               \tag{6}
\]
The variational inequality uses the exact partition function in (5).

For any cyclic law with finite information quantities and pair ratios
\(K_i\) relative to the corresponding marginals \(\nu_i,\nu_{i+1}\), the same
entropy inequality applied with the full product of the ratios gives
\[
            \sum_i I_i-\mathscr D\le
            \log\int\prod_i K_i(y_i,y_{i+1})\prod_i d\nu_i(y_i).    \tag{7}
\]
We use (7) for the exact or independently observed cuts. At fixed
cutoff all full and pair ratios before observation are bounded above
and below by positive constants by compactness. The observed ratios
are their conditional expectations under the independent reference,
so the entropy formulas stay finite.

### 2. Loss of the cyclic entropy under observation

Replace the cuts one at a time by independent copies of the observation
channel. When replacing \(X_i\) by \(W_b\), let Y denote all the other
current variables. The decrease of \(\mathscr D\) is
\(I(X_i;Y\mid W_b)\) by the chain rule. Each of the two incident
information decreases is \(I(X_i;Y_j\mid W_b)\) for its own neighbor,
at most the decrease of \(\mathscr D\). Thus the loss in
\(\sum I_i-\mathscr D\) is at most the **smaller** incident decrease.
At \(r=2\) the two incident decreases are equal and the full decrease
equals either one, leaving exactly one copy. Independent degradation of
a neighbor can only reduce its conditional information with \(X_i\).

For a raw cut X and any other cut Y write \(\widehat X\) for the
linkwise normalization to the unit sphere of \(W_b/b=X+G/\sqrt b\)
with standard normal G. The mixture \(\mathcal L(Y\mid W_b)\)
minimizes expected conditional KL among kernels based on \(W_b\). Thus
\[
 I(X;Y\mid W_b)\le
 E\,D_{\rm KL}(\mathcal L(Y\mid X)\,\|\,\mathcal L(Y\mid\widehat X)),
                                                                    \tag{8}
\]
where the second law means the original kernel evaluated at the
rounded argument. This follows by adding the nonnegative conditional
divergence from the true mixture given \(W_b\) to that trial law.

Enlarge Y on the right to the complete remainder of the ring, including
the seam group variables in the projected representation. Each cut
link has conditional rounding mean \(\alpha X_e\) given X, with
\(1-\alpha\le8/b\), since the chord from \(X_e\) to the normalized
perturbation is at most \(2|G_e|/\sqrt b\). Rounding is independent
across links, and the rounding kernel is reversible for product Haar
by spherical symmetry. Hence
\(E[\log\mu(\widehat X)-\log\mu(X)]\le0\), the negative divergence from
the joint forward rounding law to its reversal. This is precisely the
marginal term in the averaged log ratio for the complete remainder.

The other terms are changes of Wilson action. Each of the \(6N\)
incident temporal faces uses one cut link and costs at most
\(\beta(1-\alpha)\) in expectation, conditionally on the original
field. Each of the \(3N\) spatial faces uses four distinct cut links
and costs at most \(\beta(1-\alpha^4)\), including both magnetic
halves together. The two temporal layers are separate also at \(m=2\).
Gauge rotations of a link are orthogonal, and a half translation
permutes all the spatial incidences of the shifted layer. Thus the
same calculation applies keeping any seam elements fixed throughout
the two evaluations. Since \(1-\alpha^4\le4(1-\alpha)\), the loss in
(8) is at most \(144\beta N/b\). Summing over the r replacements proves
the additive term in (2).

### 3. The order of the arc kernels and the window

The integral in (7) is the trace of the ordered operator product of
the observed pair ratios. To see positivity and the ordering needed
here, take real Haar-orthonormal eigenfunctions \(\psi_i\) of T for
its positive eigenvalues, and put
\[
 p_i=\lambda_i^m/Z,\quad V_i=\sqrt{p_i}\psi_i/\sqrt\mu,\qquad
 w_{ik}(\alpha)=p_i^{\alpha-1}p_k^{-\alpha}
                         +p_k^{\alpha-1}p_i^{-\alpha}.
\]
Expanding (1) gives
\[
 R_j=\sum_i V_i^2\otimes V_i^2/p_i+
       \sum_{i<k}w_{ik}(j/m)(V_iV_k)\otimes(V_iV_k).
\]
Each term is positive semidefinite. The trace series converges since
the sum on the diagonal is the bounded \(R_j(x,x)\) by the positive
continuous kernel expansions of the powers of T. Each coefficient
\(w_{ik}\) equals \(2(p_i p_k)^{-1/2}\) times the hyperbolic cosine of
\((\alpha-1/2)\log(p_i/p_k)\). Thus \(R_j=R_{m-j}\) and the kernels
decrease in positive operator order for \(j\le m/2\). In particular
\(R_{l_i}\preceq R_l\), including the two lengths straddling half
period when m is odd and \(r=2\).

All the observed operators are common compressions to the observed
sigma field on a single independent reference. They retain this order.
Each contains the constant once as a Markov eigenfunction. Denote by
\(Q_b\) conditional projection to the observed sigma field minus the
constant projection, on the reference enlarged by the independent
noise. Extend \(R_l-1\) to that space by its raw kernel, and call the
extension U. By trace Hölder and eigenvalue monotonicity the integral
in (7) is at most \(1+\operatorname{Tr}[(Q_b U Q_b)^r]\).
This argument does not presume operator order for products of
noncommuting positive kernels. It proves (4) on taking exact cuts.

For the two observation levels use both \(W_a,W_b\) as the high
observation. The Brownian bridge conditional on \(W_b\) has a law
independent of X, so this adds no information or nonzero spectrum.
Now \(Q_b=Q_a+\Delta\). Moving the square roots to the outside and
using the Schatten triangle inequality gives
\[
 \begin{split}
  \|Q_b U Q_b\|_{S^r}
   &=\|U^{1/2}Q_b U^{1/2}\|_{S^r}\\
   &\le\|\Delta U\Delta\|_{S^r}+\operatorname{Tr}(Q_a U Q_a).
 \end{split}                                                       \tag{9}
\]
Here \(\Delta U\Delta=\mathcal R_{a,b}\). It remains to bound the low trace.

### 4. Low observation and the gauge gain

On the raw reference \(R_l\) is a positive Markov contraction with
range in gauge invariants, since each arc kernel is separately gauge
invariant at its ends. Thus U is bounded above by the projection onto
centered functions of the spatial gauge orbit. The trace on the right
of (9) is bounded by the chi-square divergence between the orbit and
its observation against their independent marginals. Indeed the
Hilbert–Schmidt norm squared of the centered conditional-expectation
operator is the integral of the squared centered joint density ratio.
Using the full raw X instead gives the same upper argument. In this
case the observation density relative to the centered Gaussian
\(\phi_a\) of covariance \(aI\) is
\(e^{w\cdot X-qa/2}\) with \(q=3N\), and its average is at least
\(e^{-qa/2}\) by gauge centering and Jensen. Integrating the squared
conditional density divided by that lower bound gives
\(\exp(3qa/2)\) before subtracting one.

Here are details of the sharper estimate (3). In this section take
\(m\ge12,\ \beta\ge1,\ 0<a\le1\). Put
\[
 Z_x(w)=\int \exp(w\cdot gx)\,dg,\qquad f^x=\nabla_w\log Z_x ,
\]
using independent Haar site gauges g, without translations. Conditional
on the gauge orbit, the input is a Haar orbit draw by invariance.
For \(0<u\le1\) let
\[
        A_{xy}(u)=\int\phi_u(w)e^{-qu/2}\frac{Z_x(w)^2}{Z_y(w)}\,dw .
\]
By Jensen for a reciprocal, the low trace plus one is at most
\(E_{x,y\ {\rm iid}\ \mu} A_{xy}(a)\). The identity
\(\Delta_w Z_x=q Z_x\) and Gaussian differentiation give
\[
 \partial_u\log A_{xy}(u)
       = E_{xy,u}|f^x(w)-f^y(w)|^2,                                \tag{10}
\]
where the expectation uses the displayed positive integrand divided
by its integral. Indeed applying \((\Delta_w-q)/2\) to \(Z_x^2/Z_y\)
multiplies it by the squared score difference. Differentiation is
justified at finite volume by Gaussian tails, bounded log gradients
and bounded log second derivatives. Also \(A_{xy}(0)=1\) by continuity.

On any fixed-size neighborhood of a link, \(w\) in (10) has moments
of order k bounded by \(C_k u^{k/2}\) in absolute kth moment, uniformly
in x,y and the remaining coordinates. In fact the log tilt
\(2\log Z_x-\log Z_y\) has gradient norm at most three per link.
Condition on the other coordinates and compare its change from zero
on the neighborhood to plus and minus a constant times the local
Euclidean norm. Scaling by \(\sqrt u\) gives the assertion.

For each link e put \(E_e\) equal to the edges incident to sites of
graph distance at most 11 from either endpoint of e. There is a set
\(\mathcal P_e\) of spatial faces at bounded distance, of uniformly
bounded cardinality and overlap, such that with
\(d_e(x)=\sum_{f\in\mathcal P_e} c_f(x)\) and \(h_e=|w_{E_e}|\),
\[
 |f_e^x(w)-f_e^y(w)|
 \le C_*\left[(d_e(x)+d_e(y))\sum_{k=3}^{10} h_e^k+h_e^{11}\right]. \tag{11}
\]
To prove this, condition the tilted site gauges outside the indicated
sites, and expand the mean of \((gx)_e\) in the local fields about
zero through degree ten. Derivatives are joint cumulants of bounded
link entries. Taylor's integral remainder is bounded by \(C_*h_e^{11}\)
even for large fields because only a fixed number of entries occur.
At zero local field the inside gauges are independent Haar. A
coefficient of degree k vanishes unless the bonds in it together with
e are connected, since otherwise independent groups occur in the
cumulant. Thus through degree ten all contributing bonds lie strictly
inside, and the coefficients are independent of the conditioned
outside gauges. The estimate survives averaging those gauges under
their respective true tilted laws.

Each such coefficient is gauge invariant in x on its support.
On a tree it is independent of x, so the degrees below three cancel
since a spatial cycle has at least four edges. In the remaining cases
fix a spanning tree of the support. The coefficient is a smooth
function of at most eleven chord holonomies with bounded first and
second derivatives, by its finite Haar moment formula. Its first
derivative at all identities vanishes by simultaneous conjugation,
since the adjoint representation has no fixed vector. The difference
from its identity value is therefore at most a constant times the sum
of squared chord distances of the holonomies from one. Each fundamental
loop has length at most eleven and lifts to a closed lattice loop
since \(2m\ge24\). Sorting its steps by coordinate and canceling
opposite steps fills it by a bounded number of elementary squares.
The chord triangle inequality and Cauchy bound its squared chord by
a constant times the sum of those face prices. Taking the union of
the possible filling faces proves (11).

The local moment bound, (10), (11) and bounded overlap now give
\[
 A_{xy}(a)\le
 \exp\!\left\{C_*Na^{12}
    + C_*a^4\sum_f(c_f(x)^2+c_f(y)^2)\right\}.                       \tag{12}
\]
The face sum is over the spatial slice. For clarity, its exponential
moment uses the **true** one-cut law. For a nonempty set I of
distinct parallel faces in the ordinary ring, SEED41e (3) gives
\(E\exp[(\beta/2)\sum_{f\in I}c_f]\le2^{3|I|/2}\).
The parallel argument works on these periods by taking an axis of
the faces as transfer time. Softening normalized electric factors
decreases the affected positive steps, trace Hölder compares with
the homogeneous trace, and each restoration of the Wilson normalizer
costs at most \(2^{3/2}\). Apply Hölder across the three spatial
orientations to use exponent \(\beta/6\) for arbitrary I.
For the optional projection the slice density is at most twice the
ordinary one. Indeed the inserted half translation gives a nonnegative
twisted trace, and its cross diagonal is at most the ordinary diagonal
by positivity and translation symmetry. Hence in both sectors
\[
           E_\mu\prod_{f\in I}c_f^2\le(C_*/\beta^2)^{|I|}
\]
using \(x^2\le C_*\beta^{-2}e^{\beta x/6}\). Expand
\(\prod_f[1+(\exp(C_*a^4 c_f^2)-1)]\) using
\(\exp(C_*a^4 c_f^2)-1\le C'_*a^4 c_f^2\), since \(0\le c_f\le2\).
This proves (3) from (12), with an enlarged absolute constant. For
\(m\ge\beta\), the \(Na^{12}\) term is also negligible when
\(a=o((\beta^2/N)^{1/4})\), since \(\beta^6/N^2\) is bounded.

### 5. A signed gradient representation

Let \(\nu_u\) be the marginal of \(W_u\) and \(b_u(w)=E[X\mid W_u=w]\).
Define the operator on vector fields of \((u,w)\), with measure
\(du\,d\nu_u(w)\) on \(a<u<b\), by its matrix kernel
\[
 E\!\left[
 (X-b_u(w))\otimes(Y-b_v(w'))\,R_l(X,Y)
       \mid W_u=w,\ W'_v=w'\right].                               \tag{13}
\]
The expectation uses **independent** raw marginals and independent
noises. This operator has the same nonzero eigenvalues, including
multiplicities, as \(\mathcal R_{a,b}\). In particular the rth trace in
(2) is the cyclic integral of the matrix trace of the ordered product
of r copies of (13). The signed centerings occur before the product.

Indeed let \(A f(u,w)=\operatorname{Cov}(X,f(X)\mid W_u=w)\).
For bounded real f, Gaussian differentiation gives
\[
 \partial_u E\,|E[f(X)\mid W_u]|^2=\int |Af(u,w)|^2\,d\nu_u(w).
\]
For example use \(L(w)=E_\mu e^{w\cdot X}\) and
\(L_f(w)=E_\mu f(X)e^{w\cdot X}\). Apply \((\Delta_w-q)/2\) to
\(L_f^2/L\) as in (10), obtaining \(L|\nabla(L_f/L)|^2\).
Integration and polarization identify \(A^*A\) on raw inputs with
the squared projection increment form \(\langle\Delta f,\Delta g\rangle\).
The identity extends by density to square-integrable inputs. Thus
the operator (13), which is \(A(R_l-1)A^*\), and the two-sided
increment compression have equal nonzero spectrum by factoring
through \((R_l-1)^{1/2}\) on the raw space. Finiteness of the cyclic
integrals also follows directly from boundedness of the cut ratio and
of X at any fixed cutoff and finite b.

### 6. Discarding a small set of observations

Keep the low observation. Flag a measurable bad set of the joint
low and high reading of single-copy probability p. On that set replace
the high observation by an independent draw from its good conditional
law at the same low observation. If the good law has zero mass,
disclose just the low reading. The flag itself need not be delivered.
Apply the same rule independently at each vertex of (5). Equation (2)
holds for the new low and high readings with an extra cost
\[
                      r\,[h_{\rm bin}(p)+36\beta Np] .
\]
Here the trace uses the new observed kernel. To verify the loss, apply
the argument of §2 to the additional channel. In the incident
conditional information, inserting the bad flag costs at most its
entropy. Given the flag and the new reading, a good old reading
is determined. In the bad case any conditional neighbor law is a
mixture of laws given the raw central slice. Changing that slice
changes the incident action by at most \(18\beta N\), by the same
face counts as (8). After normalization this gives an upper density
ratio \(e^{36\beta N}\) between any two such neighbor laws, also
after their own observation channels. This costs at most
\(36\beta N\) nats conditional on the bad case. The low observation
operator is unchanged, and the high reading still contains the low one.

### 7. Passing the window through the short-cylinder approximation

Let \(b_*\) denote the time b of SEED71qvzsa, to distinguish it from
the observation precision. Use the asymptotic regime of that note
and assume \(l\ge3 b_*\). Replace every \(T^j\) in (1) and in its
normalization by \(A^{j/b_*}\) from that construction, for
\(j=l,m-l,m\). These are entrywise positive on this range and
compose exactly at the indicated powers. Thus the new pair kernel
has its own common marginal and defines a positive semidefinite
Markov operator by the argument of §3. Its rank is at most
\((2D)^2\) from the products of two feature functions, where D is
the bound parameter there. Its Hilbert–Schmidt norm is at most \(2D\).

Take identical observation channels for the two comparisons, including
identical fixed replacement kernels if §6 is used. For any of the four
pairs of observation levels, both marginal laws and the joint law
change in log ratio by at most \(C\epsilon\), with
\(\epsilon=e^{-190\beta N}\), by SEED71qvzsa (8) and positive
integration. The observed pair ratios therefore differ by at most
\(C'\epsilon\) times the approximating ratios. Each approximating
ratio has second norm at most \(2D\), by contraction from the raw
pair. This applies also on the space of the full high readings
by regarding lower readings as functions of them.

In particular, identifying the two high-reading spaces by the square
root of their marginal density ratio, the two window operators differ
by at most \(C\epsilon D\) in Hilbert–Schmidt norm. The four terms
are exactly the alternating sum of the pair ratios pulled to this
space, with the additional conjugation factors differing from one by
\(O(\epsilon)\). Both operators have operator norm at most one and
Hilbert–Schmidt norm \(O(D)\). Telescoping the rth trace powers and
using two Hilbert–Schmidt factors in each product bounds the absolute
trace error by \(Cr\epsilon D^2\), also for \(r=2\). This tends to zero
even when \(r\le m\) grows. This gives a finite-dimensional representation
of the signed statistic. It does not give its physical size.

## Not done

**GAP.** The signed gradient trace or its equivalent observed density
trace still requires an upper estimate on a physical family. Increasing
r shortens the spacing l of the tested cuts, which can increase their
correlations. The proof gives no monotonic improvement in r and does
not certify a continuum gap. Every cut here uses the original spatial
side \(2m\) and coupling. None of the shorter arcs changes the issued
family or invokes a shorter-period thermal budget.
