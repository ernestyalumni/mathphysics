# YM-R552r. A stationary comparison and a cut test for reached excursions

## Result

On the ordinary periodic Wilson box a stationary pair made by resampling
one slice gives the translated form **minus** a positive conditional
variance at the opposite slice. For a self-adjoint band this variance
vanishes exactly only in the scalar case. Equations (4)–(6) keep the cost.
An alternative test uses an ordinary probe on the past side of the cut.
Its overlap with a reached vector must exceed its predictability from
earlier copies. Averaged exterior control can pay part of that prediction.
Equation (11) then bounds the reached block. The uniform overlap margin
and the retained upper sign remain open.

## Labels

**Conjectured** for these paper arguments. **Source-claims** for the
issued hierarchy and for the conditional annular estimate when invoked.
All controls below are algebraic. No measurement or kernel replay.

## Evidence

### 1. Which law is needed

Use the ordinary unselected SU(2) Wilson law at cutoff \(N\) and issued
period index \(m\), in all sectors. Write \(a\) for the mesh, \(2H\)
for the physical period, \(t=2s>0\) for the comparison time. All lengths
in finite formulas denote mesh-aligned values. Round common shifts
together, with \(s\) mesh aligned. Preserve the auxiliary coarse origin
when needed. Keep the stencil, label lift and reflection fixed. Take a
finite linear combination \(f\) of strictly future words supported in
\((0,w)\). Allow an empty slot list. Use a common \(w\), including all
stencils, with \(w+s<H\). Later tests using \(n\) copies will need
\(w+(n-1)t<H\) and room for the probes. Such requirements hold eventually
for each fixed test. Keep positive physical margins and separated points
also modulo the period. Never square a continuum point field.

Here \(X_r\) denotes the complete spatial slice at time \(r\). Use the
projected Wilson transfer with spatial half weights, and denote the
kernel for length \(l\) by \(K_l\). Divide all steps by the same largest
eigenvalue and all inserted bands by the same power for their width.
Then \(Z=\operatorname{Tr}K_{2H}\). Products of kernels integrate the
shared slice in product probability Haar. Integration of the joining
time links supplies the gauge projection at each boundary. The slice
process has density proportional to the cyclic product of those kernels.
Conditional on two separated slices the interiors of the two arcs,
including their temporal links, are independent. This follows directly
by separating the plaquette weights. The kernels are continuous, strictly
positive and symmetric. At positive coupling they have dense range on
the invariant slice space. Indeed, the electric convolution has positive
coefficients in every SU(2) representation by expanding the exponential
of the fundamental character in tensor powers. The spatial half weights
are strictly positive bounded invertible multipliers at the given cutoff.

This is the ordinary ring, as in R13 on opposite slices and the transfer convention of R215 Section 1.
R215 (2) also gives a stationary **ground-state** chain with endpoint
factors \(\psi_0\). Replacing a periodic exterior by those two factors
would require its own return argument. We keep the ring.

Use inner products conjugate linear on the left. Let \(A_f\) be the
width-\(w\) marked kernel, row at the near cut. Time reflection reverses
the band and conjugates the inserted functions. Write
\(B_f=A_f K_{H-w}\). With \(\pi(dx\,dz)=K_H(x,z)^2\,dx\,dz/Z\) put
\[
 h_f(x,z)=\mathbb E[f\mid X_0=x,X_H=z]=B_f(x,z)/K_H(x,z),
 \qquad g_f=h_{\tau_s f}.
\]
Here \(\tau_s\) delays all slots by \(s\) within the same half.
For the reflected reading \(C_{fe}(r)=\mathbb E[(\Theta f)(\tau_r e)]\),
\(\Theta\) includes conjugation. Conditional independence and a common
translation on the ring give
\[
 \langle h_f,h_e\rangle_\pi=C_{fe}(0),\qquad
 \langle g_f,g_e\rangle_\pi=C_{fe}(2s).                         \tag{1}
\]
For the second equality the left and right words move apart by \(2s\).
Only the translated bands have to fit in their two halves. In the kernel
calculation the numerator of \(g_f\) is \(K_s A_f K_{H-s-w}\).
The ordinary mean is the same for \(f,\tau_s f,h_f,g_f\).

### 2. Exact price of moving the cut

Use the two conditional expectations on the original probability space
\[
 N_0 h=\mathbb E[h(X_0,X_H)\mid X_{-s},X_H],\qquad
 R_0 h=\mathbb E[h(X_0,X_H)\mid X_0,X_{H+s}].
\]
The output pairs have the same law \(\nu(dm\,dz)=
K_{H+s}(m,z)K_{H-s}(z,m)\,dm\,dz/Z\). In particular the two
operators are contractions from \(L^2(\pi)\) to \(L^2(\nu)\).
Identifying their output coordinates gives
\[
 N_0h_f=R_0g_f
  =\frac{K_s A_f K_{H-w}}{K_{H+s}}.                            \tag{2}
\]
Ratios are pointwise after the indicated kernel compositions. For
\(N_0\) insert \(X_0=x\) with density
\(K_s(m,x)K_H(x,z)/K_{H+s}(m,z)\). For \(R_0\) append \(K_s\)
on the right of the marked half. Both give (2).

Draw \((m,z)\) from \(\nu\). Given it, independently draw \(x,y\)
from the displayed bridge density. Then \(U=(x,z),V=(y,z)\)
form a stationary exchangeable pair, each of law \(\pi\). This is
a conditional replica of the ordinary box, with one shared far
slice. It is distinct from two disjoint samples of a ground chain.
Its transfer \(S=N_0^*N_0\) is a positive Markov contraction.
With \(L_f=g_f(X_0,X_H)-\mathbb E[g_f(X_0,X_H)\mid X_0,X_{H+s}]\),
\[
 C_{fe}(t)=\mathbb E[\overline{h_f(U)}h_e(V)]
                      +\langle L_f,L_e\rangle,\qquad
 \chi_f=\|L_f\|^2\le C_{ff}(t).                                \tag{3}
\]
This follows by orthogonal projection in (2). All three terms use
the same coupling, volume, normalization and mesh. A useful upper
bound for \(\chi_f\) is the squared prediction error of **any** function
of \((X_0,X_{H+s})\) against \(g_f\), including a function of \(X_0\)
alone. The stationary comparison has the wrong direction for an
upper test unless the last term is paid. It fixes every function of
the shared \(z\), so there is no reason to bound its entire centered
norm strictly below one.

**Strict finite obstruction.** Suppose \(A_f=A_f^*\). At positive
coupling and \(s>0\), \(\chi_f=0\) if and only if \(A_f=c K_w\)
for real \(c\). In fact \(X_H\) has full conditional density given
\((X_0,X_{H+s})\), proportional to \(K_H(x,z)K_s(z,z')\).
Vanishing variance forces \(g_f(x,z)=m(x)\) almost everywhere.
This is a bounded gauge-invariant multiplier at fixed cutoff.
Cancel the dense-range right factor \(K_{H-s-w}\) to get
\(K_s A_f=M_m K_{w+s}\). Multiplying by \(K_s\) on the right
gives a self-adjoint operator with kernel \(m(x)K_{w+2s}(x,z)\).
Strict positivity implies \(m(x)=\overline{m(z)}\) almost everywhere.
Injectivity of \(K_s\) now gives the assertion. The reverse implication
is immediate. In particular this applies to a reflection-fixed
grade-four lift at the midpoint of the band whenever its reflected
reading has a nonzero delay difference. It does not give a positive
lower bound on the loss in the ordered limit.

### 3. Both costs of a coarse record

For a diagonal test write \(G=\|h_f\|^2>0\) and suppose \(f\) is
centered. In the replica law let \(\mathcal W\) be any matched record,
for example retained records of each endpoint plus common coarse
bridge data. Extra path variables must be drawn under the specified
conditional laws. With \(p_U=\mathbb E[h_f(U)\mid\mathcal W]\)
and \(p_V\) defined likewise, put
\(d^2=(\|p_U\|^2+\|p_V\|^2)/(2G)\). The exact real form is
\[
 C_{ff}(t)=\chi_f+\operatorname{Re}\langle p_U,p_V\rangle
   +\operatorname{Re}\mathbb E[(\overline{h_f(U)-p_U})(h_f(V)-p_V)] .
                                                                    \tag{4}
\]
It suffices for the final residual term to be at most
\(\eta(1-d^2)G\), \(0\le\eta\le1\), in the mean for this **same**
score. A conditional maximal correlation bound as in R552 implies
this by Cauchy–Schwarz and the arithmetic mean bound. For a record
contained in the shared \((m,z)\), this term is precisely
\(\|N_0 h_f-\mathbb E[N_0 h_f\mid\mathcal W]\|^2\).
In general there is no automatic zero. If \(d\le\delta\), then
\[
 C_{ff}(t)\le [\eta+(1-\eta)\delta^2]G+\chi_f.                 \tag{5}
\]
One can charge an additive \(\chi_f/G\le r\), or instead a
fraction \(\chi_f\le\gamma C_{ff}(t)\), \(\gamma<1\). In the latter
case the bound on the ratio becomes
\[
 b=\frac{\eta+(1-\eta)\delta^2}{1-\gamma}.                    \tag{6}
\]
The costs can also be bounded jointly by (4). Disclosing all of
\((m,z)\) makes the residual covariance zero and assigns the whole
stationary correlation to the predictions. Restricting \(\mathcal W\)
can change both terms. Neither the replica law nor a coarse record
identifies the Hilbert projection \(P\) in R552 with a conditional
expectation. Section 4 avoids this identification.

### 4. Testing the actual reached space

Let \(X=e^{-tH_{\rm OS}}\) on the returned positive-energy chamber.
For each fixed ordered prefix use the R552 filtered vectors
\(e^{-dH_{\rm OS}/2}(1-X)^{1/2}v_i\). Define \(P\) by their span
after quotienting the returned Gram matrix, \(Q=1-P\),
\(D=QXQ\), \(F=QXP\). A vector \(v\) in the algebraic span of
\(D^jFu\), \(u\in\operatorname{ran}P\), is a finite linear combination
of time translates of those filtered vectors. This follows by induction
since every intervening subtraction lies in \(\operatorname{ran}P\).
Use those **returned** coefficients at all regulators. No cutoff Gram
inverse is used.

Approximate \(\sqrt{1-x}\) uniformly on \([0,1]\) by real polynomials
vanishing at 1, by subtracting the endpoint value of a uniform
approximant. The resulting \(v_l\to v\) are represented by fixed
finite sums \(f_l\) of shifted native words. On every fitting torus
their means vanish exactly because translations preserve the mean
and each shift polynomial has coefficient sum zero. The physical
delay \(d/2\) is included in the right word. At each fixed \(l\)
and depth take the cutoff limit at fixed issued period first,
then the **same** outer refinement for all entries. Write
\(\operatorname{Lim}\) for these two limits. For each fixed \(i,j\)
the antipodal scores satisfy
\[
 \operatorname{Lim}\langle h_{\tau_{it} f_l},h_{\tau_{jt} f_l}\rangle
       =\langle X^i v_l,X^j v_l\rangle,\qquad
 \operatorname{Lim} C_{f_l f_l}(t)=\langle v_l,Xv_l\rangle .      \tag{7}
\]
Apply (1), reflection and the separated point returns to each pair.
For outer index sequence \(p\) the period indices are
\(p((\mathrm{run.refine}\ p\ hp).\mathrm{indices}\ k)\). Fixed
configurations fit strictly inside the period patch eventually.
Only the physical word points enter (7). There is no return assumption
for the opposite slice or for a varying boundary function.

Consequently a bound (5) or (6) passing in iterated limsup and then
\(l\to\infty\), for every fixed reached combination with a common
\(b<q\) on this prefix, gives \(D|_{\mathcal L}\preceq bI\)
by density. Additive errors tending to zero in these successive
limits suffice. There is no claim of a single cutoff working for all
depths. The replica expectation itself need not have an inner limit.
If \(\chi_f\) tends to zero on the tested span, (3) and polarization
give matching one-step matrix elements. Even then one cannot replace
\(X^j\) by powers of a compressed replica transition without a separate
invariance argument. Here all iterates in (7) are physical translates.

### 5. A probe test using only the ordinary ring

This alternative pays for the two-cut issue by using actual time
translations throughout. It needs no small-\(\chi_f\) premise.
Fix \(n\ge2\). In the finite box take a centered unit \(L^2\)
probe \(k_0\) supported in the past half up to and including slice
zero. All \(k_j=\tau_{-jt} k_0\), \(0\le j<n\), must stay there.
Write \(h=h_f\) and choose an overall probe phase if desired.
By conditional independence at the antipodes and ordinary translation,
\[
 \langle h,k_j\rangle
 =\mathbb E[\bar f k_j]
 =\mathbb E[\overline{\tau_{jt} f} k_0]
 =\langle h_{\tau_{jt} f},k_0\rangle .                         \tag{8}
\]
The middle ordinary moments involve separated supports. They may be
bounded directly even if the sequence of probes has no native limit.

Suppose the norm of the projection of \(k_j\) onto the linear span
of \(k_{j+1},\ldots,k_{n-1}\) is at most \(\epsilon\le1\), for
every \(j\). This is a multiple regression, stronger than bounding
individual pair correlations by \(\epsilon\). Write that projection
as \(p_j\), and \(r_j=k_j-p_j\). For \(j<i\), \(r_j\perp r_i\).
Thus with \(e^2=n^{-1}\sum_j\|p_j\|^2\),
\[
 \left\|\frac1n\sum_j k_j\right\|
 \le e+\sqrt{(1-e^2)/n}\le \epsilon+n^{-1/2}.
\]
This is also valid if the bound \(\epsilon\) is on \(e\) alone.
More generally let \(A_n\) be any upper bound for this average norm,
for instance the one computed from its exact Gram. From (8),
\[
 |\langle h,k_0\rangle|
 \le A_n\|h\|+\frac1n\sum_{j=0}^{n-1}\|h-h_{\tau_{jt}f}\|.        \tag{9}
\]
For \(f=f_l\), the last sum passes by (7). For \(0\le x\le1\),
\((1-x^j)^2\le j(1-x)\), including \(j=0\). Cauchy–Schwarz in
\(j\) gives the following sufficient hypothesis for \(v\ne0\).
In the same order, inner cutoff then outer then \(l\), require
\[
 \liminf_l\liminf_{\rm outer}\liminf_N
 \left(\frac{|\mathbb E[\bar f_l k_0]|}{\sqrt{C_{f_l f_l}(0)}}
                              - A_n\right)\ge \Delta>0 .        \tag{10}
\]
Work eventually where the denominator is positive. The probes can
vary, including with the direction. Then
\[
 \frac{\langle v,Dv\rangle}{\|v\|^2}
 =\frac{\langle v,Xv\rangle}{\|v\|^2}
 \le 1-\frac{2\Delta^2}{n-1}.                                  \tag{11}
\]
Indeed (9) bounds the margin times \(\|v\|\) by
\(\sqrt{(n-1)\langle v,(1-X)v\rangle/2}\). The argument uses
\(v\in Q\mathcal H\) only in the first equality of (11).
One can use any nonnegative weights summing to one in (9) and
replace \((n-1)/2\) by their mean index when positive.

In particular a uniform overlap \(c>\epsilon\) and such regression
bounds for sufficiently many copies give a strict contraction by
choosing \(n>(c-\epsilon)^{-2}\). To use the R552 tail at a specified
\(q\) one needs the right side of (11) **below that \(q\)** on every
reached direction, with a common bound on the prefix. Rates can
deteriorate when \(n\) grows. Constants on one generating vector
alone need not extend to its repeatedly projected translates.

### 6. Applying averaged exterior control to (9)

Here there is a use for averaged (X) with its original law and
cube geometry. It controls the predictability of a **coarse probe**.
It need not be applied to a residual of the physical transfer.

Take \(k=k_0\) gauge invariant and a function of straight coarse
paths. For each translated fine cube \(i\) write \(\mathcal F_i\)
for the fine exterior and \(\mathcal G_i\subset\mathcal F_i\)
for coarse paths avoiding the cube. Set \(u_i=k-\Pi_{\mathcal G_i}k\),
where \(\Pi\) denotes conditional expectation. Assume the averaged
inequality for this probe
\[
 \sum_i\|\Pi_{\mathcal F_i}u_i\|^2
 \le \bar\rho^2\sum_i\|u_i\|^2,\qquad 0\le\bar\rho\le1 .          \tag{12}
\]
This is the HEX7b Section E4 form, conditional here. Complex tests
follow by splitting into real and imaginary parts.

Let \(\mathcal I\) contain every cube meeting the declared fine
paths of \(k\). All omitted terms vanish exactly by measurability.
Require every earlier copy \(k_1,\ldots,k_{n-1}\) to be in
\(\mathcal F_i\) for **every** \(i\in\mathcal I\). One sufficient
geometry puts \(k\) in a thin time band ending at zero, with
\(t\) larger than its thickness plus the physical cube diameter
in time and link margins. Check no wrap and translate by coarse
grid multiples. For \(K=|\mathcal I|>0\) and unit \(k\), put
\[
 \alpha=K^{-1}\sum_{i\in\mathcal I}\|u_i\|^2 .
\]
The projection onto the earlier copies has squared norm bounded by
\[
 \epsilon^2 =1-(1-\bar\rho^2)\alpha .                          \tag{13}
\]
Indeed each fine exterior contains the past copies. Average their
upper bounds \(\|\Pi_{\mathcal F_i}k\|^2=
1-\|u_i\|^2+\|\Pi_{\mathcal F_i}u_i\|^2\), using orthogonality
to \(\mathcal G_i\). Apply (12) to the full sum. Translated copies
with fewer predecessors obey the same bound by stationarity.
No averaging over only favorable cubes is permitted. Extra zero
terms in \(\mathcal I\) dilute \(\alpha\). A local probe can avoid
a dilution by the whole spatial volume.

This pays both the coarse exterior prediction \(1-\alpha\) and
the extra fine information \(\bar\rho^2\alpha\). The resulting
explicit sufficient margin in (10) uses
\(A_n=\sqrt{1-(1-\bar\rho^2)\alpha}+n^{-1/2}\).
A possible refinement is to use the actual Gram in (9) if this
allowance is too large. A small averaged leakage alone provides
neither the coarse innovations \(\alpha\) nor the overlap with \(h\).
In fact, if every active cube misses both antipodal slices, \(h\)
is itself measurable in each exterior. The same projection proof
then gives \(|\langle h,k\rangle|/\|h\|\le\epsilon\). The sufficient
margin from (13) cannot work in that geometry. A probe reaching
the time-zero slice is the natural first test.

### 7. A concrete choice of probe and the role of R546

Choose a local list of coarse paths in a past collar ending at zero.
Write \(\mathcal C\) for their record. For each reached test use
\(u=\Pi_{\mathcal C} f\), and when \(u\ne0\) take
\(k_0=u/\|u\|\). The ordinary law and covariance of the path map
allow an invariant version by gauge averaging. Since the near and
far cuts separate \(f\) from this past collar,
\(u=\Pi_{\mathcal C}h_f\). Thus the normalized overlap in (10)
is \(\|u\|/\|h_f\|\). This is optimal over unit probes in that
record. A usable sufficient test at every fixed depth consists of
the two quadratic comparisons
\[
 \|\Pi_{\mathcal C} f\|^2\ \ge c^2 C_{ff}(0),\qquad
 \frac1K\sum_{i\in\mathcal I}\|(I-\Pi_{\mathcal G_i})u\|^2
                       \ \ge \alpha_0\|u\|^2 .                \tag{14}
\]
Use them on the **reached combinations**, with vanishing additive
allowances on each fixed combination in the order of (7). In
the second comparison include every cube meeting the chosen collar
paths. The projection \(\Pi_{\mathcal G_i}\Pi_{\mathcal C}f\)
cannot in general be replaced by \(\Pi_{\mathcal G_i}f\).
With (12), it suffices that
\[
 c-\sqrt{1-(1-\bar\rho^2)\alpha_0}-1/\sqrt n
                >\sqrt{(n-1)(1-q)/2}
\]
with strictly positive slack uniform over the reached directions.
This conservative version can be replaced by (10) with the measured
Gram rigorously enclosed. The record size, path length and cube side
must permit the time separations used in Section 6. A global record
can make the second inequality in (14) very weak. A small local
record may lose the first one.

**Conditional replacement at the level of the mean.** Under R546
(1) and its annular and curvature hypotheses, replace the slots of
\(f\) by the local predictors in disjoint enlarged boxes. Denote
their product by \(\tilde f\) for one word. For every bounded test
\(v\) of the antipodal slices, or of the chosen past collar, with
\(\|v\|_\infty\le1\), the ordinary telescope gives
\[
 |\mathbb E[\bar v(f-\tilde f)]|
 \le C\prod_i M_i\, e^{-g(R-C_0\beta)_+},\quad M_i=\|O_i\|_\infty .
\]
Here \(R\) is the coarse radius, \(C\) includes the number of
slots and \(g>0\) is the annular exponent. Indeed the spectators
are measurable in all coarse data and the free exterior of the
replaced box. In a tree gauge one may restrict to invariant tests
by averaging, since the words and the predictors are invariant.
All rooted supports, including those of the two separated cuts,
must miss that box when used as exterior tests. Duality gives the
same bound on the conditional \(L^1\) error for either record
\(\mathcal B\). The elementary sup bound then yields
\[
 \|\Pi_{\mathcal B}(f-\tilde f)\|_2^2
 \le 2 C (\prod_i M_i)^2 e^{-g(R-C_0\beta)_+}.                 \tag{15}
\]
For sums use the triangle inequality before squaring. Apply this
also to the shifted words. Subsequent conditional expectations
are contractions. The norm errors on the two sides of (14) can
therefore be paid separately. The output \(\Pi_{\mathcal C}\tilde f\)
still requires conditional integration with the actual coarse law.

Using R549's full-vector `back` estimate, \(\prod_i M_i\le
C_\xi a^{-G_*-\xi}\) for each \(\xi>0\), with \(G_*\) the total
grade **on one side**. At logarithmic tuning choose
\(R=\lceil A\beta+D_0\log(1/a)\rceil\), \(A\ge C_0\),
\(gD_0>2G_*\), then take \(\xi\) sufficiently small. The local
radius condition \(\log(1+R)\le\theta\beta\) holds eventually
and the physical enlargement shrinks. For a translated grade-four
singleton the threshold is \(gD_0>8\). Constants may depend on
the fixed list of translates. This argument transfers fixed tests
in (14). It yields no relative lower bound in (14), no operator
estimate uniform in depth, and no finite error without actual
constants and onset thresholds.

### 8. Controls and scope

**Finite seam check.** Consider a periodic binary transfer on
\(a,b=\pm1\), with \(K_j(a,b)=(1+2^{-j}ab)/2\) against counting
measure. Take \(2H=8,\ s=1,\ f=X_1\). Summing the two paths at
separation \(r\) gives \((2^{-r}+2^{-(8-r)})/(1+2^{-8})\).
Thus \(G=68/257\) and \(C_{ff}(2)=32/257\).
The shifted score is
\(g_f(a,b)=(a+b)/(4(1+ab/16))=4(a+b)/17\).
Given \(X_0=a,X_5=c\), the conditional mean of \(X_4\) is
\((2^{-4}a+2^{-1}c)/(1+2^{-5}ac)\). The joint weights of
\(a,c\) are
\((1+2^{-5}ac)(1+2^{-3}ac)/(4(1+2^{-8}))\).
Averaging the conditional variance gives
\[
 \chi_f=\frac{16}{289}
    \frac{(1-2^{-8})^2(1-2^{-2})}{(1+2^{-8})(1-2^{-10})}
       =\frac{3600}{257\cdot341}.
\]
Independently, (2) gives
\(N_0 h_f(a,c)=(a/4+c/8)/(1+ac/32)\).
Averaging its square gives \(7312/(257\cdot341)\).
The numerators sum to \(32\cdot341\). The stationary pair alone
passes a ratio cap \(2/5\) while the true finite ratio \(8/17\)
fails. This is a finite normalization check only.

**Reached test with a strict margin.** In the four-state chain of
R552 Section 3 the span retained is \(x\), the reached line is
\(y\), and the transfer there has discarded compression \(1/2\).
Use the stationary chain for this control. A future word with score
\(y\) is the function \(T^{-1}y\) at time one on the centered
two-dimensional block. Use \(k_0=y\) at zero and one earlier copy.
The overlap is 1 and their average has squared norm \(3/4\).
Equation (11) gives \(b=1-2(1-\sqrt3/2)^2=2\sqrt3-5/2<97/100\).
As an independent check the action \(Ty=x/5+y/2\) gives
\(\langle y,Ty\rangle=1/2\). A conservative \(b=97/100\)
therefore works at \(q=99/100\). To pay the retained charge in
R552 (1) and (3) use \(E_j=(1/25)2^{-j}\). Four terms give
\[
 3/5+\sum_{j=0}^{3}\frac{(1/2)^j}{25q^{j+1}}
       +\frac{1/400}{q^4(q-b)}
 < 3/5+ 4/49 + 1/7 < 99/100 .
\]
Here the infinite scalar series is \(1/[25(q-1/2)]=4/49\),
and \(q^4>7/8\) bounds the last term. The full two-dimensional
block has top eigenvalue \((11+\sqrt{17})/20\), in accord with
the loose bound. The test says nothing about an unobserved slow
factor adjoined independently.

**Conditional obstruction.** Even a perfect exterior estimate
can miss a slow mode. Take independent stationary binary factors
with centered eigenvalues \(r\) and zero. Record only the second
factor on each slice. For a probe equal to its centered spin,
earlier copies give zero prediction. The normalized overlap with
the first factor is zero as well, for every \(r<1\).
This checks why overlap must be proved on the specified directions.
One can force reachability in the abstract Hilbert version by
retaining the line \(p=\sin\theta\,x+\cos\theta\,y\), where \(x\)
is the slow factor and \(y\) the recorded one. For
\(0<\theta<\pi/2\), \(QXp=r\sin\theta\cos\theta\,
(\cos\theta\,x-\sin\theta\,y)\). The reached compression is
\(r\cos^2\theta\) and the best overlap with a single recorded
slice is \(\sin\theta\). The retained sign alone can look arbitrarily
good while the reached norm approaches one.

### 9. Evidence trail

R552 at `17b4d073` is the parent. Sections 1–3 supply the cyclic-space
definition, Schur test and tail. The preliminary probability inequality
is in Section 4. R105 and R106 on the base supply the returned chamber
and the scope of the character comparison. The source reads included

```sh
git show 17b4d073:$N/YM-R552-coarse-excursion-sign.md
git show 8b263c21:$N/YM-R215-entropy-trace.md
git show 8b263c21:$N/YM-R106-undecorated-phase-spectrum.md
git -C "$S" show "$V:lean/YangMills/FiniteVolume.lean" | cat -n
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean" | cat -n
```

Here `N=docs/plans/yang-mills-mass-gap/notes`, `S` denotes
`OpenAI-YM-20261104` and `V=c1bb5a5566b2bad9d593980d470439f815895317`.
See lines 33–42 and 22–29 respectively for (7). For the ordinary
cutoff convention see `lean/YangMills/WilsonLattice.lean:25–57`
and `lean/YangMills/WilsonProof/WilsonBridge.lean:24–36` at that pin.
The trial grade-four word is the unselected stress trace of R545 with
a declared reflection-fixed lift, including the actual terminal
inverse and threshold weights. Its symmetric placement gives
\(A_f=A_f^*\). No selected `traceTwo` or bare plaquette substitution
enters.

For (12) compare the original per-cube (X) and summation in
Bhattacharjee et al., *One Cube Estimate Implies the Yang–Mills Mass
Gap*, version 7, Theorem 114, `main.tex:8940–9018`. The weaker
averaged hypothesis is from HEX7b Section E4, also reviewed in HEX7br.
Working inputs on other branches (R545, R546, R549, R551-period,
HEX7b, HEX7br) are pinned on the local tracker with this submission.
Equations (1)–(15) and the controls are written out above.

## Not done / not checked

**GAP**. The first route needs (4) on the reached class with a paid
far-slice loss. The local annular theorem addresses a fixed-mark
replacement, and the point returns do not control an evolving
conditional projection. The second route needs (10). For the proposed
collar realization, (14) makes the missing lower bounds explicit.
Averaged (X) along the physical tuning is itself open. The auxiliary
replica is an exact finite comparison. Identification with an actual
limiting stationary cut process for the native fields remains open.

Even given \(b<q\), R552 still needs the retained block plus the
excursion sum including its certified tail to be at most \(qI\).
All determining prefixes must use the same \(q\). No certificate
of a physical gap, finite native sign, or quantitative native return
is claimed. No simulation, Lean check or independent proof review
was performed here.

## Resume here

Start with one filtered trace vector \(u\) and the first reached
direction \(Fu=Xu-PXu\), unless it is zero. Fix a time-zero collar.
Compare its conditional Gram \(\|\Pi_{\mathcal C} f\|^2\) with
\(C_{ff}(0)\) on that direction, and the Gram of its past translates
in (9). Using the latter avoids assuming any exterior estimate.
As a negative control move the collar far enough into the past that
all active cubes miss the cut and check the obstruction after (13).
Test the next depth and mixed directions separately. One successful
depth cannot establish (11) on the closed reached space.
