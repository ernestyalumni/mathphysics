# YM-R552cl. Angular prediction and loss of memory on the issued Wilson bridge

## Result

The original conditional information is an integral of
mean squares of one-coordinate prediction scores. A
sequence of one-sided Wilson bridges dissipates this
quantity exactly. A sufficient input is logarithmic
cumulative loss against a polynomial starting budget.
For bounded readings one may instead clip the accumulated
binary costs along each history. Both tests admit a paid
angular truncation. The physical loss estimate is open.

## Labels

**Conjectured** pending review. **Source-claims** for CK
`a1dbe901c` Sections 1–3, CJ Section 3 and the CI return
argument. The binary experiment specializes the idea of
R181 Section 1. Section 4 extends the stopped likelihood
calculation of R552aq (3). There is no assertion of
novelty for the information identities in isolation.

## Evidence

### 1. Conditional angular predictions of a short split

Work on the original periodic isotropic SU(2) Wilson
lattice of CK with every sector included. For a fixed
aligned \(D>0\), period \(P>2D\), set
\[
 C=X_0,\quad X=X_D,\quad Y=X_{P-D},\quad
 J_D=I(X:Y\mid C).
\]
All slices contain their full spatial links. Use the
deterministic list of CK, first the straight products
and then one child at each split, bijective to \(X\).
Let \(U_j\) be the next quaternion and \(R_j\) the
history consisting of \(C\) and all earlier coordinates.
For a slice \(Z\) strictly after \(X\) and no later
than \(Y\) on this arc, write the Haar densities
\[
 q_j(u)=p(u\mid R_j),\qquad
 p_{j,Z}(u)=p(u\mid R_j,Z),\qquad a_{j,Z}=p_{j,Z}/q_j .
\]
In formulas with these arguments \(p\) is the density
of \(U_j\). Integrate histories and cuts under the **actual**
law. In particular \(q_j\) averages \(p_{j,Z}\) with
\(Z\mid R_j\), which can change at every split.

For a split let \(W_j\) be the two-pivot Wilson field
in CK (6), including its parent product. Then
\[
  p_{j,Z}(u)=\mathbb E[k_{W_j}(u)\mid R_j,Z],
  \quad q_j(u)=\mathbb E[k_{W_j}(u)\mid R_j],
  \quad k_v(u)=e^{u\cdot v}/c(|v|),\quad |W_j|\le12\beta .        \tag{1}
\]
For an initial line use one pivot on the line and
condition on all other links. Multiplying the pivot
by the other factors just rotates its tilt, of radius
at most \(6\beta\). The previous lines are disjoint.
This proves (1) throughout. All densities lie between
\(e^{-24\beta}\) and \(e^{24\beta}\), with no such
bound needed for an entire pin. A change only between
rotation-invariant mixing distributions in (1) costs
zero. Integration over directions gives identically
one at every radius, even for distinct radii.

### 2. Exact propagation of the scores

Take aligned cuts \(Z_0,\ldots,Z_m=Y\) in increasing
time after \(X\). For times \(t_i<t_{i+1}\) the
transition given \(C=c\) is
\[
 B_i^c(z,dz')=
 \frac{K_{t_{i+1}-t_i}(z,z')K_{P-t_{i+1}}(z',c)}
      {K_{P-t_i}(z,c)}\,dz'.                                    \tag{2}
\]
Here \(K\) is the symmetric Wilson transfer kernel
with any consistent vacuum normalization and \(dz'\)
is slice Haar. This follows by integrating the remaining
arc to the fixed slice \(c\). Conditioning on
\(R_j,U_j\) adds data at or before \(X\) and leaves
(2) unchanged given \(Z_i,c\). In particular no
second independent arc or equilibrium reset occurs.

Fix \(R_j,u\), let \(\mu_i\) be the law of \(Z_i\)
given \(R_j\), and abbreviate \(a_i=a_{j,Z_i}(u)\)
as a function on that slice. By Bayes, \(a_i\mu_i\)
is its law given also \(U_j=u\). For \(0<\theta<1\)
define
\[
 d_i=1+\theta(a_i-1),\qquad
 \nu_i=d_i\mu_i,\qquad g_i=(a_i-1)/d_i.
\]
Both \(\nu_i\) and the signed measure \(g_i\nu_i\)
propagate by (2), by linearity from the two actual
predictions. Hence
\[
 g_{i+1}(Z_{i+1})=
 \mathbb E_{\nu_i B_i^c}[g_i(Z_i)\mid Z_{i+1}],
                 \qquad \nu_i g_i=0 .                            \tag{3}
\]
The mixture changes with the coordinate, history,
value and prior. The forward kernel does not.

Let brackets denote summation over \(j\), expectation
over \(R_j\), integration in \(q_j(u)\,du\) and then
integration in \((1-\theta)d\theta\) on \((0,1)\).
The starting energy and every later one satisfy
\[
 \begin{split}
 E_i&=\left\langle\int g_i^2\,d\nu_i\right\rangle
            =I(X:Z_i\mid C),\qquad E_m=J_D,\\
 E_i-E_{i+1}
    &=\left\langle\mathbb E_{\nu_i B_i^c}
          {\rm Var}(g_i(Z_i)\mid Z_{i+1})\right\rangle .          \tag{4}
 \end{split}
\]
Indeed the scalar identity by Taylor integration is
\[
 a\log a-a+1=\int_0^1(1-\theta)
                 \frac{(a-1)^2}{1+\theta(a-1)}\,d\theta .
\]
Integrate against \(\mu_i\), then \(q_j\,du\) and
the history. The terms linear in \(a-1\) cancel.
The entropy chain rule gives (4), with the second
line by (3). Thus no factor growing with the bare
coupling is charged in converting from mean squares
to KL. The endpoint \(\theta=0\) alone would instead
charge a chi-squared cost.

The same identities hold with a fixed subset of
coordinates in the sum, replacing information by
the sum of those chain terms. This is useful for
the remaining short splits. Omitted terms at the
last cut are paid directly. CK (2), (7) pay the
initial lines and long splits respectively under
their gates. CK (2) controls coarse lines alone.
The fine terms are essential for the full \(J_D\).

### 3. A sufficient one-sided Wilson estimate

Use either all coordinates or such a retained subset.
Write \(b_i^c\) for the density in (2) and
\(m_i(y)=\int b_i^c(z,y)d\nu_i(z)\). In the brackets
of (4) sample \(z,z'\) independently under \(\nu_i\)
and weight the pair by
\((g_i(z)-g_i(z'))^2/2\). The total mass is \(E_i\).
For \(E_i>0\) normalize to a probability \(\omega_i\)
on histories, probes, priors and pairs. Then
\[
 \begin{split}
 \frac{E_i-E_{i+1}}{E_i}
 &=\mathbb E_{\omega_i}
       \int \frac{b_i^c(z,y)b_i^c(z',y)}{m_i(y)}\,dy\\
 &\ge \mathbb E_{\omega_i}
       \left(\int\sqrt{b_i^c(z,y)b_i^c(z',y)}\,dy\right)^2
       =:\alpha_i .                                             \tag{5}
 \end{split}
\]
The equality follows by taking two independent draws
of the **posterior** at \(y\) in the conditional
variance and integrating \(m_i(y)dy\). Cauchy–Schwarz
against this probability gives the lower bound.
The first integrand after integration in \(y\)
can exceed one for an individual pair. Only the
weighted average is a fraction. The affinity bound
may be weak for whole slices. Equation (5) also
permits any valid lower bound on the first average.

For any pair
event \(A_i\), if the first integral is at least
\(r_i\ge0\) there, it pays \(r_i\omega_i(A_i)\).
A high unweighted frequency of \(A_i\) alone cannot
be substituted. If densities are to be projected
to a smaller observation of \(y\), conditional
variance increases upon forgetting data. A lower
bound on this increased loss need not survive for
the true slice.

Write \(\ell_i\) for any proved lower bound in
\([0,1]\) on the first average. If an energy vanishes
all later ones vanish. Otherwise
\[
        E_m\le E_0\prod_{i<m}(1-\ell_i)
                \le E_0\exp(-\textstyle\sum_{i<m}\ell_i).        \tag{6}
\]
For example choose \(Z_0\) a fixed positive physical
distance after \(X\), and take successive cuts at
fixed physical stride up to a possible final remainder.
If eventually \(E_0\le C_D P^a\), \(a\ge0\), a
sufficient estimate for the retained contribution is
\[
           \sum_{i<m}\ell_i\ge(a+\epsilon)\log P,\qquad
                                  \epsilon>0.                    \tag{7}
\]
This would cost \(3+\epsilon\) times \(\log P\)
for an initial spatial volume bound in a box of
side proportional to \(P\). The coefficient refers
to the **sum**, with no lower bound at every stride.
Eventual means for every sufficiently late period
and then every sufficiently late cutoff at that
period. Alternatively take an upper bound on \(E_0\)
and a lower bound on the sum in the corresponding
inner upper and lower limits. Both the physical
starting estimate and the cumulative overlap are
inputs. Simply measuring \(E_i-E_{i+1}\) as a
difference of the unknown informations restates
the problem. The last line of (5) uses just the
bridge and the indicated weighted pairs.

**A localized lower bound with no spectator penalty.**
Take any subcollection \(A\) of spatial links on
\(Z_i\), specified by the history and probe parameters
before sampling \(z\). Condition additionally on
\(F=z_{A^c}\) *at the input* in the variance of (4).
This lowers its expectation by total variance.
Repeat the pair argument conditionally, drawing two
inputs independently from \(\nu_i(\cdot\mid F)\)
with that same exterior. Write \(\mathbb E_F^{(2)}\)
for this sampling including \(F\sim\nu_i|_{A^c}\).
For \(d_A(z,z')=\sum_{e\in A}|z_e-z'_e|\) in
quaternion chord distance,
\[
 E_i-E_{i+1}\ \ge\
 \left\langle\mathbb E_F^{(2)}
 \frac{(g_i(z)-g_i(z'))^2}{2}\,
                 e^{-\beta d_A(z,z')}\right\rangle .             \tag{8}
\]
Indeed the full forward slab law from \(z\) to \(c\)
differs from that from \(z'\) only through the first
temporal plaquette on each changed spatial link,
apart from factors constant on the slab. This uses
unfixed temporal links and the original Wilson
weight. Each such half-trace changes by at most the
chord distance of that link. Thus the unnormalized
log ratio ranges over an interval of length at most
\(2\beta d_A\). For any two probability densities
with log ratio range of length \(r\), the affinity
is at least \(e^{-r/4}\). If the
log ratio lies in \([-a,b]\),
\(a,b\ge0\), integrating the square root against
the denominator gives at least \(e^{-a/2}\), and
interchanging the laws gives at least \(e^{-b/2}\).
Use the larger of these bounds. Projecting the slab
to the full output slice only increases affinity
by conditional Cauchy–Schwarz. Squaring proves (8).

**A sharper price using actual Wilson bridge means.**
Let \(V_e^+\) be the unit staple completing a spatial
input link into its first forward temporal plaquette,
oriented so its contribution to the slab log weight
is \(\beta z_e\cdot V_e^+\). Let \(m_e(z)\) be its
mean on the full forward slab pinned at \(z,c\).
Define
\[
 B(z,z')=\beta\sum_{e\in A}
     (z_e-z'_e)\cdot(m_e(z)-m_e(z')) .
\]
In (8) one can replace \(\beta d_A\) by \(B/2\).
Indeed \(B\) is exactly the sum of the two directed
KL divergences between the slab laws, by subtracting
the two expectations of the log likelihood ratio.
The normalizations cancel. By Jensen, squared
affinity is at least the exponential of minus either
divergence, hence at least \(e^{-B/2}\).
The new cost is nonnegative and at most \(\beta d_A\).
The means compare different input pins with the
**same** final slice. Equivalently \(B\) is the
integral from zero to one of the variance of
\(\beta\sum_e(z_e-z'_e)\cdot V_e^+\) under the
normalized geometric interpolation of the two slab
densities, by two log partition derivatives. The
intermediate linear sources need not be group elements.

For example put \(\epsilon_e(z)^2=2(1-z_e\cdot m_e(z))\),
the mean squared plaquette chord at that pin. With
\(d_e=|z_e-z'_e|\), Cauchy–Schwarz gives
\[
 B\le\beta\sum_{e\in A}d_e
           \big(d_e+\epsilon_e(z)+\epsilon_e(z')\big).
\]
Thus on pairs where all three quantities per link
are at most \(b/\sqrt{\beta}\), \(\beta>0\),
the price \(B/2\) is at most \(3|A|b^2/2\).
An unconditional plaquette estimate would not
ensure that these pairs carry the score variance.

For any \(L\ge0\), if pairs with \(B/2\le L\)
carry a fraction \(f_i\) of \(E_i\) in this conditional
squared-difference integral before the exponential,
one may take \(\ell_i=f_i e^{-L}\). Different choices
of \(A\) give alternative bounds or a convex average.
They cannot just be added. If \(g_i\) is measurable
on the frozen exterior this bound is zero. There
is no premise here that a physical region has small
bare chord sum.

For a check on localization let \(\nu_i\) be the law
of \(k+1\) fair independent signs, score the first
sign, and transmit each independently with correlation
\(0<r<1\). The retained variance is \(r^2\). In (5)
the score weighting forces the first signs to differ.
Each differing sign contributes squared affinity
\(1-r^2\), so the second line yields only
\((1-r^2)(1-r^2/2)^k\). Freezing the other inputs
restores \(1-r^2\) by the same affinity argument.
This is a channel control outside Wilson theory.

### 4. Bounded tests can use a clipped path cost

Let \(\mathbb P\) be the joint law of \(C,Y,X\)
and \(\mathbb Q\) its conditional product with the
same \(C\) and the two actual marginals given \(C\).
Set \(\Delta={\rm TV}(\mathbb P,\mathbb Q)\).
At a given history and \(Y\), abbreviate \(p=p_{j,Y}\),
\(q=q_j\) and form
\[
 t_j=\frac12\int\frac{(p-q)^2}{p+q}\,du,\qquad
 T=\mathbb E_{\mathbb P}\min(1,\textstyle\sum_j t_j).
\]
This is the equal-prior version of the score. The
average over \(Y\mid R_j\) of \(t_j\) is exactly
\(\int q_j(u)\int (g_m/2)^2\,d\nu_m\,du\) at
\(\theta=1/2\). Keep the realized \(Y\) in \(T\).
With \(h^2=1-\int\sqrt{pq}\), one has
\(h^2\le t_j\le2h^2\) by factoring \(p-q\).
Then
\[
             T\le12\Delta,\qquad
             \Delta\le\sqrt{8T}+33T .                            \tag{9}
\]

Indeed start with \(C,Y\) whose law is unchanged,
and write \(L_j\) for the prefix likelihood of
\(\mathbb Q\) against \(\mathbb P\). Stop at the
first exit from \([1/4,4]\) or the first accumulated
cost at least one or the end, whichever comes first.
Call the index \(\tau\). The two next kernels are
\(p,q\) at the **same** history. As in R552aq (3),
the stopped squared Hellinger distance is
\[
 H= \sum_j\mathbb E_{\mathbb P}
      [1_{\tau\ge j}\sqrt{L_{j-1}}\,h^2(p,q)] .
\]
This follows by telescoping the expected square
roots of the stopped likelihood. Thus \(H\) lies
between \(1/4\) and \(2\) times the expected stopped
sum. Each \(t_j\le1\), so the stopped sum is at
most twice the clipped full sum. On exit,
\(|\sqrt{L_\tau}-1|\ge1/2\), hence the exit
probability is at most \(8H\) since the expected
square is \(2H\). Off exit the clipped sum is
bounded by the stopped sum. This gives
\(T\le12H\le12\Delta\).

For the reverse inequality the stopped TV is at
most \(\sqrt{2H}\) by Cauchy–Schwarz. Extending
the stopped observations can lose at most the
\(\mathbb P\) probability of early stopping in
the integral of the common minimum. This costs
at most \(8H+T\) by the two stopping conditions.
Use \(H\le4T\) to finish (9). For example, if a
set of histories of probability \(\epsilon\)
accounts for arbitrarily many large terms and the
sum on the complement is at most \(\epsilon\),
then \(T\le2\epsilon\). No small mean of the
unclipped sum follows from this statement.

The average TV between the two paths bounding
time zero given \(C\) and their conditional product
is exactly \(\Delta\). Conditional on the three
end slices the two interiors are independent with
their respective Wilson bridge laws. Adding these
same kernels preserves TV since retaining just
the endpoints recovers the input. Hence for the
bounded complex readings of CJ (6),
\[
 \left|\mathbb E[(\Theta w)(\tau_d w)]-C_f(d)\right|
                            \le 4\Delta.                         \tag{10}
\]
Each of the same two replacements across zero and
\(d\) costs at most \(2\Delta\). Here \(D\ge L+d\)
for the future support width \(L\) including margins,
and \(f=\mathbb E[w\mid X_0]\) on the original ring.
The second replacement is exact at \(d=0\).
Equation (9) characterizes vanishing endpoint TV.
It does not assert that all bounded product tests
need this much control or that TV controls KL.

### 5. A finite angular price at the actual pins

In (1) replace each \(k_v\), \(s=|v|\), by
\[
 k_v^{[J]}(u)=
   \frac{e^{-s}}{c(s)}
      \sum_{l=0}^{J}\frac{(s+u\cdot v)^l}{l!}.
\]
For \(k=J+1\ge 48e\beta\) and \(\eta=2^{-k}\),
\[
      (1-\eta)k_v\le k_v^{[J]}\le k_v .
\]
The relative loss is a Poisson upper tail of mean
at most \(24\beta\), bounded by \((24\beta)^k/k!\)
via the falling factorial, then by \((24e\beta/k)^k\)
using the integral of \(\log x\). The same relative
bounds hold after either posterior mixture. Keep
the original mixing laws and do not renormalize the
approximating polynomials. Their angular degree is
at most \(J\), hence at most twice-spin \(J\) by
tensoring the fundamental coordinates.

Use these replacements \(p',q'\) in the formula for
\(t_j\) and in the nonnegative KL integrand
\(F(p,q)=p\log(p/q)-p+q\). Then for \(k\ge1\),
\[
 \begin{split}
 |t_j-t'_j|&\le3\eta,\\
 \left|\int [F(p,q)-F(p',q')]\,du\right|
                          &\le (48\beta+4)\eta .                 \tag{11}
 \end{split}
\]
The first integrand has both absolute partial
derivatives at most \(3/2\). For the second, along
the segment between the pairs the log ratio is
bounded in magnitude by \(48\beta+\log 2\).
The other derivative has magnitude at most
\(1+2p/q\). Multiply by \(\eta p,\eta q\)
respectively and integrate. These estimates
hold also for \(Z_i\) in place of \(Y\). With
\(M\) coordinates multiply the errors by \(M\)
for \(T\) or any one \(E_i\). For instance also
requiring \(k\ge2\log_2(2+M(48\beta+4))\)
makes the total errors vanish as \(M\to\infty\).
The nonlinear integrands and conditional mixing
measures still require evaluation. There is no
bound here on total tensor rank or quadrature error.

### 6. Returns and source checks

Take cutoff first at each fixed issued period \(P_p\),
then \(p\to\infty\) on the same return. For every
sufficiently large fixed \(D\), either (6) with paid
omissions tending to zero and vanishing retained
bound, or \(T=o(1)\) in (9), suffices for (10) to
vanish. For the KL route use \(2\Delta^2\le J_D\).
In CI Section 4 choose \(D\) fitting all three
delays \(0,2h,4h\) for one fixed translated word.
Increase the translation only after these limits.
Keep the signed CI premise and all native source
hypotheses. No conclusion about that sign follows
from the conditional memory test.

Displayed in the terminal using the notes directory
`N` and the indicated CK, CJ and CI paths.

```sh
git merge-base --is-ancestor a1dbe901c HEAD
sed -n '157,193p;259,274p' "$FCK"
sed -n '171,218p' "$FCJ"
sed -n '203,222p' "$FCI"
sed -n '65,89p' "$N/YM-R552aq-marked-influence.md"
sed -n '14,34p' "$N/YM-R181-binary-test.md"
```

## Not done / not checked

**GAP:** No polynomial initial entropy estimate,
required cumulative dissipation or small clipped
sum for running Wilson fields. No sign theorem,
new measurement or continuum gap inference.

## Resume here

For (8) compare conditioning on a small input
region with freeing a collar around that region.
Bound the score weight on pairs passing the
conditional first-plaquette test above. Retain the fraction of
score variance surviving the exterior freeze.
