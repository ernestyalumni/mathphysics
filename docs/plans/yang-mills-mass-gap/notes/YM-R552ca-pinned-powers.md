# YM-R552ca. A signed power test with both Wilson pins retained

## Result

The weak three-step angle is equivalent to a second singular
value test after removing vanishing conditional marginal mass.
A signed difference of two trace contractions gives a finite
power version with an explicit Wilson error. Both previous
mixed-moment obstructions pass at power two after accounting
for exceptional pins. A separate reversible control shows
why deleting rare inner points matters. The actual Wilson
sign and the persistence input remain open.

## Labels

**Conjectured** for the reductions and controls pending review.
**Source-claims** for the original Wilson history and the
R552bs and R552bx implications as in R552by `bc592a2e2`
and R552bz `6b488a9c7`. This is a direct alternative to
bounding the middle approximation error. The two pins
are held fixed through the signed contraction.

## Evidence

### 1. A finite conditional operator

Use R552bs Section 1. Fix an issued period \(P\) with
three successive aligned spacings \(a,b,c\), tending
through cutoff to \(h_P=P/\lfloor P/h\rfloor\), and
\(d=P-a-b-c>0\). Use the original fine spatial fields,
common Wilson coupling, spatial half weights and full
powers of R552bp Section 3. Use probability Haar \(du,dv\)
on the two inner slices. At outer pins \(x,y\), put
\[
 A(u)=K_a(x,u),\quad B(u,v)=K_b(u,v),\quad C(v)=K_c(v,y),
 \qquad Z=K_{a+b+c}(x,y).
\]
The bridge probability is \(J=A B C\,du\,dv/Z\), and
the pin probability is \(Z K_d(y,x)\,dx\,dy/S(P)\)
with \(S(P)={\rm Tr}\,K_P\) in the same normalization.
Write \(\mu,\nu\) for the two true conditional marginals
of \(J\) in this note. Set
\[
 D(u)=K_{b+c}(u,y),\quad F(v)=K_{a+b}(x,v),\qquad
 d\mu=AD\,du/Z,\qquad d\nu=FC\,dv/Z .
\]
Thus \(T:L^2(\nu)\to L^2(\mu)\), conditional prediction,
has density \(k=BZ/(DF)\) relative to the product. It is
a contraction taking constants to constants in both
directions. Its representation on the two Haar spaces is
\[
               T(u,v)=\sqrt{A(u)/D(u)}\,B(u,v)\sqrt{C(v)/F(v)}. \tag{1}
\]
Use the corresponding unitary maps whenever changing
representations. These equations hold with the actual
return. No independent resampling of the two pins occurs.

For measurable sets \(U,V\) of inner fields, possibly
chosen separately at each pair of pins, set
\[
 S=1_U T 1_V,\qquad \ell=\mu(U^c)+\nu(V^c).
\]
The restriction keeps the **original** denominators in
(1). Write \(\sigma_i\) for its decreasing singular
values starting with \(i=1\), padding zeros. At every
regulator the kernels are bounded since the transfer is
continuous and strictly positive on compact slices. We
use real functions. For \(0<\rho<1/2\) let
\[
 \Psi_\infty=\inf_{U,V}\{\ell+(\sigma_1\sigma_2-\rho)_+\}.
\]
Taking \(U\) empty and \(V\) full costs one.
Also \(\sigma_1\ge\langle1,S1\rangle=J(U,V)\ge1-\ell\).
Replacing \(\sigma_1\sigma_2\) by \(\sigma_2\) therefore
changes each cost by at most \(\ell\), immaterial for
vanishing expected cost.
The defect \(e\) of R552bs (2) at these pins is
the supremum over \(|f|,|g|\le1\) of
\((|{\rm Cov}_J(f,g)|-\rho\,{\rm sd}_\mu(f){\rm sd}_\nu(g))_+\).

### 2. Quantitative equivalence for bounded tests

For every \(M\ge1\), with \(G\) a standard real normal
and \(\Delta_M^2=\mathbb E[G^2 1_{\{|G|>M\}}]\),
\[
   e\le6\Psi_\infty,\qquad
   \Psi_\infty\le
       2\sqrt{2M^2 e+4(1+\rho)\Delta_M}.                         \tag{2}
\]

**From sets to tests.** Compress \(S\) to the lines of the
constant and one centered unit vector on each side. Write
the two-by-two matrix as
\(\left(\begin{smallmatrix}\alpha&b'\\c'&z\end{smallmatrix}\right)\).
Then \(\alpha=J(U,V)\ge1-\ell\) and
\(|b'|,|c'|\le\sqrt{\ell}\) by Cauchy–Schwarz on the
deleted pairs, since the full cross entries vanish.
The absolute determinant is at most \(\sigma_1\sigma_2\)
by singular value contraction under compression. Hence
\[
 |z|\le|\alpha z-b'c'|+|b'c'|+(1-\alpha)|z|
                \le\sigma_1\sigma_2+2\ell .
\]
Center the original bounded tests. Their absolute values
are at most two and their standard deviations at most one.
Returning from \(S\) to \(T\) costs at most \(4\ell\)
in their pairing. Normalizing the nonzero centered tests
in the preceding inequality gives
\(e\le(\sigma_1\sigma_2-\rho)_++6\ell\).
Zero deviations contribute nothing.

**From tests to sets.** First take finite partitions
of both spaces. Omit null cells. On cell functions use
the real symmetric matrix \(H\) whose quadratic form is
\[
 {\cal Q}(f,g)=2{\rm Cov}_J(f,g)
                     -\rho(\|f\|_\mu^2+\|g\|_\nu^2).
\]
Its maximum on the coordinate unit box is at most \(2e\)
by the arithmetic-geometric mean inequality. Let
\(\Gamma\) be the maximum of
\(\sum_{ij}H_{ij}\langle w_i,w_j\rangle\) over vectors
of norms at most one, one per coordinate of both lists.
Finite dimension equal to the number of coordinates plus
one suffices by the Gram representation and gives a maximum.

Project a maximizing family onto one common standard
Gaussian vector, taking scalar products, and clip each
result to \([-M,M]\). Before clipping the expected
quadratic form equals \(\Gamma\). The root mean square
of the clipping change at each coordinate is at most
\(\Delta_M\), since its original variance is at most one.
Both lists have expected squared marginal norm at most
one before and after clipping. The covariance bilinear
form has norm at most one. Telescoping the two arguments
and using Cauchy–Schwarz also in the Gaussian gives cost
at most \(4\Delta_M\) for twice the covariance and
\(4\rho\Delta_M\) for the two penalties. Consequently
\[
              0\le\Gamma\le 2M^2e+4(1+\rho)\Delta_M .           \tag{3}
\]

Here is a direct diagonal majorant argument. Define
\(d_i=\sum_j H_{ij}\langle w_i,w_j\rangle\).
Scaling one vector inward shows \(d_i\ge0\) by the
first derivative, and \(\sum_i d_i=\Gamma\).
With a common unit vector \(w\) perpendicular to the
whole family, compare to the feasible vectors
\[
            \sqrt{1-t^2 h_i^2}\,w_i+t h_i w
\]
for an arbitrary real list \(h_i\) and small \(t\).
The second-order coefficient at the maximum gives
\(h^\top H h\le\sum_i d_i h_i^2\).

For a threshold \(\lambda>0\) delete each cell where
\(d_i\) exceeds \(\lambda\) times its own marginal mass.
The sum of lost marginal masses is at most
\(\Gamma/\lambda\). On the remaining cells the majorant
gives
\[
       2{\rm Cov}_J(f,g)\le
                (\rho+\lambda)(\|f\|_\mu^2+\|g\|_\nu^2)
\]
for tests supported there. Scaling and changing signs
give restricted covariance operator norm at most
\(\rho+\lambda\). The restricted prediction differs
from it by rank at most one, the restricted constant
pairing. Hence its second singular value on these cells
is at most \(\rho+\lambda\).

At fixed regulator, approximate the kernel \(k\) by
rectangular averages on successively finer partitions,
within any Hilbert–Schmidt error \(\eta>0\). This is
possible by continuity or \(L^2\) density. Their cell
forms use the exact marginal masses and joint probabilities.
Multiplication by the two selected cell unions keeps
the operator error at most \(\eta\). The second singular
value for the full restricted operator is thus at most
\(\rho+\lambda+\eta\), and the first is at most one.
Let \(\eta\downarrow0\) and minimize
\(\lambda+[2M^2e+4(1+\rho)\Delta_M]/\lambda\).
This proves (2), with no uniform partition size premise.
All sets can also be taken gauge invariant for the Wilson
kernel by using the invariant orbit coordinates, since
\(k\) is separately gauge invariant.

### 3. Signed powers with an actual Wilson error bound

For integer \(r\ge1\) use \(L=S^*S\) and put
\[
 X_r=\left(\frac{({\rm Tr}\,L^r)^2-{\rm Tr}\,L^{2r}}{2}
                      \right)^{1/(2r)},\qquad
 \Psi_r=\inf_{U,V}\{\ell+(X_r-\rho)_+\}.                         \tag{4}
\]
The subtraction occurs at identical pins and identical
sets. In (1) each trace of order \(r\) integrates a
cycle of \(r\) pairs in \(U\times V\) with integrand
\[
 \prod_{i=1}^r
 \frac{A(u_i)C(v_i)}{D(u_i)F(v_i)}
         B(u_i,v_i)B(u_{i+1},v_i),\qquad u_{r+1}=u_1 .
\]
The \(2r\) formula uses a single longer replica cycle.
No physical period is changed. The signed numerator
divided by two equals
\(\sum_{i<j}(\sigma_i\sigma_j)^{2r}\), the power sum
on the second exterior power. In particular its exact
value is nonnegative. Reliable subtraction of two large
terms would require absolute error control.

All infima here are measurable in the pins. Finite
unions from fixed countable generating algebras approximate
the sets in marginal measure at a fixed regulator.
Restricted kernels then converge in Hilbert–Schmidt norm
by boundedness of \(k\), so singular values and the power
expressions converge. For trace continuity one can
telescope the products with two Hilbert–Schmidt factors
and bound the rest in operator norm. One can choose a
measurable near minimizer by the first qualifying pair
in an enumeration.

For the literal Wilson action let \(M_s\) be the number
of spatial links per slice and \(\beta\ge0\) the coefficient
of the quaternion scalar plaquette. Then for \(r\ge2\),
\[
 0\le\Psi_r-\Psi_\infty
        \le e^{4\beta M_s/r}-1+1/r .                            \tag{5}
\]
To see the cost, use the **first** elementary temporal
crossing in the middle power \(B\), with its endpoints'
spatial factors retained as in R552bw Section 3. The
only nonseparable dependence on its initial field lies
in a factor between \(e^{-\beta M_s}\) and \(e^{\beta M_s}\)
up to a constant. The temporal transports are integrated
with positive weights. Bounding this factor before all
integrations gives
\[
 e^{-\beta M_s}a_0(u)b_0(v)\le B(u,v)
           \le e^{\beta M_s}a_0(u)b_0(v)
\]
for positive functions. For a single crossing use the
two spatial half weights directly. Thus the rectangle
ratio \(B(u,v)B(u',v')/[B(u,v')B(u',v)]\) is at most
\(e^{4\beta M_s}\). Integrating the cross-multiplied
inequality over \(u',v'\) against \(A(u')C(v')\)
gives the same upper bound on \(k=BZ/(DF)\).
Consequently
\[
 {\rm Tr}\,L\le\int k^2\,d\mu d\nu=\int k\,dJ\le e^{4\beta M_s}.
\]
Writing \(x=\sigma_1\sigma_2\), the exterior sum gives
\(x\le X_r\le x^{1-1/r}({\rm Tr}\,L)^{1/r}\).
For \(0\le x\le1\), \(x^{1-1/r}-x\le1/r\) by maximization.
Apply these uniform bounds before taking infima. No
extra control of a tiny singular spacing enters (5).

At each sufficiently late **fixed issued period**, each
of the finitely many positions and the same \(\rho\),
choose integers \(r_N\) with
\((1+\beta_N M_{s,N})/r_N\to0\). Equations (2) and (5)
give the equivalence
\[
   \lim_N\mathbb E_{\rm pins} e=0
    \quad\Longleftrightarrow\quad
   \lim_N\mathbb E_{\rm pins}\Psi_{r_N}=0 .                       \tag{6}
\]
In the forward direction apply Jensen in (2), taking
\(N\to\infty\) before \(M\to\infty\). For sufficiency
any chosen powers and sets giving vanishing expected
cost suffice. The stated schedule in (6) can be very
expensive. The first-crossing bound pays the power
approximation error only. It supplies no sign for (4).

A useful sufficient replacement for the growing schedule
is tightness through cutoff of \({\rm Tr}[(T^*T)^p]\)
under the actual pins for one fixed positive integer \(p\).
Then one can replace the right side of (6) by
\(\lim_{r\to\infty}\limsup_N\mathbb E_{\rm pins}\Psi_r=0\).
Indeed on trace at most \(H_0\ge1\), compression of
singular values gives
\(X_r\le x^{1-p/r}H_0^{1/r}\) for \(r>p\).
This converges uniformly to \(x\) on \([0,1]\) as
\(r\to\infty\). On the complementary pins use
\(\Psi_r\le1\). Take the cutoff upper limit, then \(r\)
large at fixed \(H_0\), then \(H_0\to\infty\).
This extra tightness concerns normalized conditional
predictions. It has not been deduced from a thermal cap.

### 4. Cancellation in both previous controls

Here use \(r=2\) and full sets except on exceptional
pins, where deletion of the entire first marginal
costs one. On ordinary pins the first singular value
is one. It suffices that \(\sum_{j\ge2}\sigma_j^4=o(1)\),
since \(X_2^4\) is at most that sum plus half its square.

**Uniform reset of R552by Section 5.** Use its notation
\(h_0,z,n,m,\tau_*\) with \(3h_0\le\tau_*<4h_0\).
Pins coincide with probability at most
\((1/n+z^3)(1+n z^{m-3})=o(1)\) by the two complementary
powers and the trace denominator at least one.
At \(x\ne y\) the equal-spacing kernel in (1) is rank
one plus a diagonal matrix with entries
\[
           d_i=z\sqrt{K_{h_0}(x,i)K_{h_0}(i,y)/
                     (K_{2h_0}(x,i)K_{2h_0}(i,y))}.
\]
Indeed the transition is \((1-z)\Pi+z I\). With
density \(K_{h_0}=1-z+nz\,1_{\rm equal}\), each of
the two special entries is \(O(\sqrt z)\) and the
rest are \(O(z)\). For example
\((1+(n-1)z)/(1+(n-1)z^2)\le1/z\).
Rank-one interlacing bounds \(\sum_{j\ge2}\sigma_j^4\)
by \(\sum_i d_i^4=O(z^2+n z^4)=o(1)\). This interlacing
also follows by approximating the diagonal by its first
\(j-2\) largest entries and retaining the rank-one term
when bounding singular value \(j\).

**Biased bits of R552bz Sections 3–4.** Use its range
\(7h_0/2\le\tau_*<4h_0\), \(p_1=1/(nz)\).
Exclude pins with a common one as there. Also exclude
either pin having more than \(2/z\) ones. In the actual
ring each pin has independent bits with one probability
\([p_1+(1-p_1)z^m]/(1+z^m)\), from the diagonal of
the full period transition. Their count has mean
\((1+o(1))/z\) and variance bounded by the mean.
Hence all excluded pins together have vanishing mass.
Use the true conditional marginals in (1), so the
nonconstant one-bit singular value is exactly the
correlation \(c_i=z d(x_i)d(y_i)\) of R552bz Section 3.
It is \(O(z)\) on zero-zero coordinates and
\(O(\sqrt z)\) on the at most \(4/z\) remaining coordinates.
Tensorization gives
\[
     \sum_{j\ge2}\sigma_j^4
         =\prod_i(1+c_i^4)-1
         \le\exp\big(O(nz^4+z)\big)-1=o(1).
\]
This keeps both true marginal factors before the signed
trace difference. In particular the obstruction to the
clipped mixed integral in R552bz (6) is absent from this
power test.

### 5. Why two simplifications fail

The following are abstract positive reversible controls,
with aligned stride \(h_0\), period \(m h_0\) for \(m\ge8\),
and mesh \(h_0/N\). Take the fair-bit transition at the
stride with probability matrix
\[
        \frac12\begin{pmatrix}1+z&1-z\\1-z&1+z\end{pmatrix},
                    \qquad 0<z<1 .
\]
At duration \(t\) replace \(z\) by \(z^{t/h_0}\). The
one-bit second singular value at **every** pair of pins
is \(z/(1+z^2)\). Indeed the determinant formula in
R552bz Section 3 gives
\(z(1-z^2)/(1-z^4)\) at either choice of each pin.

* Take \(z=z_N\uparrow1\). At fixed \(m\) the ring
  converges to a mixture of the two constant paths.
  This follows by multiplying the probabilities on the
  finite list of sampled states and dividing by \(1+z_N^m\).
  At equal pins the posterior concentrates on the same
  constant path, so all bounded conditional covariances
  tend uniformly to zero. Unequal pins have vanishing
  probability. The weak angle thus holds for every positive
  \(\rho\). Without inner deletion the second singular
  value approaches \(1/2\) even on the typical pins.
  No common \(\rho<1/2\) can suffice for that stronger test.
  The heat trace is bounded by two at every duration.
* Fix an integer \(r\) and take two independent fair bits
  with the same **fixed** \(z\) sufficiently close to one.
  The conditional second singular value
  \(\gamma=z/(1+z^2)<1/2\) has multiplicity two.
  The weak angle holds at \(\rho=\gamma\) on every pin,
  but full sets give \(X_r\ge2^{1/(2r)}\gamma>1/2\)
  by the choice of \(z\). Every nonempty deletion costs
  a strictly positive minimum mass across the finite
  list of pins and points, independent of mesh and period.
  Thus no sets give vanishing cost at that fixed power.
  This prevents treating success at a predetermined
  finite power as necessary. The heat trace is at most four.

### 6. Physical scope and source checks

One Wilson input to pursue is now the following explicit
signed inequality. At a common \(0<\rho<1/2\), for each
sufficiently late fixed \(P\) and position find inner
sets with vanishing expected \(\ell\), and powers such
that for every \(\epsilon>0\) the pin probability of
\[
    ({\rm Tr}\,L^{r})^2-{\rm Tr}\,L^{2r}
                         > 2(\rho+\epsilon)^{2r}                \tag{7}
\]
vanishes through cutoff. This suffices by deleting one
whole inner side on the exceptional pins for each chosen
tolerance and then sending the tolerance to zero.
Conversely (6) gives such choices on its schedule via
near minimizers. Thus (7) with deletion identifies the
missing weak-angle input exactly. With the other premises
this angle suffices for the exclusion. A gap alone need
not imply it, even after changing stride, as the reversible
product in R552ce Section 2 shows. A finite failed trial
does not disprove a returned rate.

For the rest of the implication retain the separate
R552bx Section 2 persistence hypothesis, for example
one eventual bound on the ground-normalized trace at
aligned duration tending to \(\tau_*<4h_P\), \(\tau_*>0\),
at each sufficiently late fixed \(P\). This bound may
depend on \(P\). Under that hypothesis, (7) with its
deletion cost and all remaining R552bs native premises,
the exclusion would be
\((0,\operatorname{arcosh}(1/(2\rho))/h)\).
Keep cutoff first, then the same outer return, then the
early pin and delay limits there. No vacuum simplicity
or actual Wilson infrared sign follows just from (6).

The local paper-session commands below displayed the
normalizations, angular input and previous controls in
the terminal. Use the program notes directory as `N`
and the relative paths of the BY and BZ notes as
`FBY` and `FBZ`.

```sh
sed -n '27,106p;157,193p' "$FBY"
sed -n '164,246p' "$FBZ"
sed -n '42,84p' "$N/YM-R552bs-short-angle.md"
sed -n '144,193p' "$N/YM-R552bw-certified-current.md"
sed -n '167,186p' "$N/YM-R552bx-thermal-overlap.md"
sed -n '113,140p' "$N/YM-R552bp-two-slice-angle.md"
```

## Not done / not checked

**GAP:** no Wilson estimate of (7) with paid deletions
or of the persistence trace cap. No numerical run,
feasible power cost or error budget for a specific
implementation. The two controls in Section 5 do not
violate a Wilson claim.

## Resume here

Audit the diagonal majorant and the restriction without
renormalization. For practical bounds compare a moderate
power with certified conditional trace tails and keep
the signed difference inside each pin pair.
