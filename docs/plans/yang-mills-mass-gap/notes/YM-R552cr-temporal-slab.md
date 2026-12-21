# YM-R552cr. Parallel updates through a growing Wilson time slab

## Result

The spatial buffer argument extends to \(h-1\)
consecutive interior slices for \(2\le h\le\beta^{1/20}\).
Keeping the end frames related by the actual temporal
products gives a mean TV estimate \(Cn^3e^{-cw/h}\).
This exposes a nested family of score variances with
eight parallel updates. Even an invariant reading
can see the endpoint transport after the ends are fixed.
A physical lower bound on the exposure remains open.

## Labels

**Conjectured** pending review. **Source-claims** for
CQ `59b1a6679`, especially its Neumann identity,
adaptive coupling and conditional variance proof,
and for the CL score experiment. This is a slab of the
original periodic SU(2) Wilson measure. R179 (1)
integrates interior temporal links in a column with
lateral walls. Here the temporal products are retained
and the spatial slice can be the entire torus.

## Evidence

### 1. Coordinates and temporal data

Take a proper arc of \(h\) elementary time intervals,
numbered locally from 0 to \(h\). Keep all fields
outside its interior and keep both bounding spatial
slices. Write \(T_{j,v}\) for the temporal link at
spatial site \(v\) from \(j\) to \(j+1\) and
\[
 P_{j,v}=T_{0,v}\cdots T_{j-1,v},\quad P_{0,v}=1,\quad
 \Omega_v=P_{h,v},\quad
 x_{j,e}=P_{j,v} X_{j,e} P_{j,v'}^{-1}
\]
for a spatial link \(e:v\to v'\). Here \(X_{j,e}\)
is the original spatial link. Use either all \(T\)
as additional data or just \(\Omega\). In the
transported coordinates the conditional action
up to constants, with weight \(e^{-\beta H}\),
is
\[
 H=\frac12\sum_{j=0}^{h-1}\sum_e|x_{j+1,e}-x_{j,e}|^2
     +\frac12\sum_{j=1}^{h-1}\sum_p|x_{j,p}-1|^2 .               \tag{1}
\]
The last endpoint is transported by \(\Omega\).
The spatial faces \(p\) use quaternion holonomy.
Each temporal face gives the first chord cost,
and spatial holonomies change by conjugation.
The map from the \(T\)'s to the successive products
preserves product Haar by triangular multiplication.
For fixed products the transformation of the
interior spatial links also preserves Haar. Hence
the intermediate frames \(P_{j,v}\), \(0<j<h\),
are independent Haar given the displayed data and
transported fields. Pinning additional **transported**
columns also preserves this property. The conditional
law of \(\Omega\) itself carries the slab partition
weight. No independent Haar draw of that product is
made here.

Group together all three positive links based at
one spatial site throughout the interior times
as a column. Allow a deterministic subset of columns
to be pinned at their actual values. All observations
used in the mean estimates are sampled from the
original law. The reference \(r_e=x_{0,e}\) is fixed
throughout the slab. The diagnostics will be
\[
 |r_p-1|,\qquad |x_{h,e}-r_e|,\qquad
                   \max_{1\le j<h}|x_{j,e}-r_e|.
\]
Under change of gauge all transported links transform
in the base slice frames. The diagnostics are invariant.

### 2. Parameters and local probability estimates

Write \(n\) for the largest spatial side. For sufficiently
large \(\beta\) use
\[
 2\le h\le\beta^{1/20},\qquad
 \ell=\lceil K h^2\log(2+\beta)\rceil,\qquad
              \epsilon=\epsilon_0 h^{-8}.                      \tag{2}
\]
Here \(K\) will be sufficiently large and
\(\epsilon_0>0\) sufficiently small, both numerical.
All spatial sides must exceed \(C\ell\) and be at
least four. Distances are spatial periodic supremum
distances. Constants \(c,C>0\) may change and do
not depend on \(h\).

If any diagnostic exceeds \(\epsilon\), at least
one original spatial base face or one temporal
face in its column has chord greater than
\(\epsilon/h\), by (1) and the triangle inequality.
Thus for \(k\) specified spatially disjoint
neighborhoods of side \(O(\ell)\), with disjoint
witness faces, the probability each has a violation
is at most
\[
  (C h\ell^3\beta^{3/2}
      \exp[-\epsilon_0^2\beta/(2h^{18})])^k
                         \le e^{-c k\ell/h}.                     \tag{3}
\]
This uses CQ (3) with the indicated varying
threshold, summing over at most \(C h\ell^3\)
choices per neighborhood. Uniformly in (2),
\(\beta/(h^{19}\log(2+\beta))\to\infty\).
This pays the polynomial counts and \(\ell/h\).
The argument applies to either completed marginal
in a coupling, one marginal at a time.

**Reset.** A small-chart target below will be
\(a=a_0 h^{-2}\) in chord, for a fixed sufficiently
small \(a_0>0\). Assume the first two diagnostics
and all already pinned column deviations in a
neighborhood of radius \(J+2\) are at most
\(\epsilon\), with
\[
                J=\lceil C_0 h^2\log(2+h)\rceil .
\]
Then a specified free central column exceeds
\(a\) with conditional probability at most
\(C e^{-c\beta/h^6}\), uniformly in any farther
column pins.

To see this put \(D_j\) equal to the sum of
\(|x_{t,e}-r_e|^2\) over free spatial links
of base distance at most \(j\) and times
\(1\le t<h\). If \(D_0>a^2\), some \(j<J\)
has
\[
           D_{j+1}-D_j\le\lambda h^{-2}D_j
\]
for any sufficiently small fixed \(\lambda>0\)
chosen before \(C_0\). Otherwise
\(D_J>a^2(1+\lambda/h^2)^J\), exceeding
\(12h(2J+1)^3\) for large enough \(C_0\)
uniformly for \(h\ge2\). The terms touching
the free columns inside radius \(j\) cost
at least \(D_j/(2h^2)\). In fact summing
squared telescoping differences from the base
bounds \(D_j\) by \(h^2\) times the sum of
the corresponding temporal chord squares.

Replace those free columns by arbitrary links
within \(\epsilon\) of their respective references.
The same terms now cost at most
\[
          C h(J+2)^3\epsilon^2+C(D_{j+1}-D_j).
\]
Only spatial faces meet other columns, so the
shell coefficient is independent of \(h\).
Pinned holes contribute at most the same small
reference errors. Choose \(\lambda\) so that the
second term costs at most \(D_j/(8h^2)\). Choose
\(\epsilon_0\) last so the first costs at most
\(a^2/(8h^2)\), possible since
\(h(J+2)^3h^{-16}=O(h^{-9}\log^3(2+h))\).
The decrease is at least \(a_0^2/(4h^6)\).
As in CQ Section 3 compare integrals at each fixed
exterior and sum over \(j\). The log price of
the reciprocal Haar ball mass and the union is
at most \(C h^7\log^4(2+h)\), absorbed by
\(\beta/h^6\) in (2). This proves the reset
without restricting the later pins outside
the test neighborhood.

### 3. Spatial propagation with a temporal Dirichlet cost

Use the CQ coordinates
\(x_{t,e}=(\sqrt{1-|z_{t,e}|^2},z_{t,e})r_e\)
with the same imaginary frame along each column,
and cube half-side \(b=b_0 h^{-2}\). Take \(b_0\)
small first, \(a_0\) small enough that chords at
most \(a\) lie inside, and \(\epsilon_0\) as in
Section 2 or smaller. Both ends are within
\(\epsilon\) of reference, with zero deviation
at the initial end. Include neighboring shell
variables in their cubes. The negative log
density \(V\) on the remaining free cube product
satisfies
\[
         c\beta h^{-2} I\le V''\le C\beta I.                    \tag{4}
\]
For the temporal terms take a variation
\(\zeta_t\) of the coordinates, zero at both
endpoints, and let \(\xi_t\) be its derivative
in the quaternion embedding. Then
\(|\xi_t|\ge|\zeta_t|\). The Gram part of the
temporal Hessian is
\(\sum_t|\xi_{t+1}-\xi_t|^2\ge
 h^{-2}\sum_t|\zeta_t|^2\) by telescoping.
All second-derivative remainders of the temporal
terms together cost \(C b\) times the squared
variation for \(H\), since temporal chords are
\(O(b)\). Spatial face Hessians contribute
nonnegative Gram terms and the same order of
remainder by the reference face bound. Each
coordinate has bounded incidence in spacetime,
including at a pinned column. Choose \(b_0\)
to absorb these errors. The bounded log Haar
Hessian costs \(O(1)\) in \(V\), also absorbed.
This proves (4). It uses two fixed transported
ends, with no free gauge zero mode introduced
by quotienting out their relative frames.

Use the weighted Neumann identity in CQ Section 4.
For support \(S\) of a potential variation's gradient,
assign weights \(m_j=\exp(\alpha\,{\rm dist}(j,S)/h)\)
to the scalar coordinates by spatial distance.
In the quadratic form on the weighted gradients
one may symmetrize. The Hessian entry is multiplied
by
\[
  \tfrac12(m_j/m_k+m_k/m_j)
      =\cosh(\log m_j-\log m_k).
\]
The change of the matrix therefore has norm at
most \(C\beta\alpha^2/h^2\) by absolute row sums
for \(0<\alpha\le1\). The number of scalar
neighbors per coordinate is bounded independently
of \(h\), even though the column dimension grows.
Take \(\alpha\) sufficiently small. The Neumann
argument now gives
\[
 |\operatorname{Cov}(f,D)|
 \le C h^2\beta^{-1} e^{-\alpha\,{\rm dist}(T,S)/h}
                  \|\nabla f\|_2\|\nabla D\|_2                   \tag{5}
\]
for smooth functions of the indicated spatial
supports, uniformly over holes. A first-order
estimate on the matrix change would lose an
extra factor \(h\) in the range.

For the local TV comparison take a block of sides
\(\ell\) through \(2\ell\), with the same windows
of radii \(\ell\) and \(3\ell\) around it as in CQ.
Within the larger window require identical end
data and identical earlier pins, all satisfying
the diagnostic thresholds of Section 2. Choose
\(K\) so the reset neighborhoods fit between
the windows. The probability of any chart failure
in the smaller window and its shell costs at most
\(C\ell^3 e^{-c\beta/h^6}\) by the column reset.
Condition on the exterior of the smaller window,
pay any bad shell, and restrict the free variables
inside to the cubes, with the failure probability
averaged over that exterior. Interpolate the
remaining free shell pins to reference. As in
CQ Section 4, conditional smoothing of a bounded
block test against the rest of the smaller window
bounds the gradient norm by
\(C\beta(h\ell^3)^{1/2}\). Each derivative touches
boundedly many terms, and there are at most
\(C h\ell^3\) relevant scalar neighbors. The
potential variation from moving the shell has
the same gradient bound and is separated by
at least \(\ell-O(1)\) from the smoothed test.
The two conditional laws thus compare via the
same reference, with TV at most
\[
 C\ell^3 e^{-c\beta/h^6}
          +C\beta h^3\ell^3 e^{-c\ell/h}
                         \le e^{-c'\ell/h}.                     \tag{6}
\]
The last inequality uses (2) with \(K\) large
enough for all polynomial factors. As in CQ the
rotated coordinate boxes are auxiliary comparisons.
The actual transition laws retain the group
variables.

### 4. A buffer through the slab

For disjoint sets \(L,R\) of unpinned columns at
spatial maximum distance at least \(w\ge C\ell\),
write \(H_0\) for the actual data of Section 1,
including any original deterministic column pins.
The result is
\[
 \eta_h=\mathbb E_{H_0}{\rm TV}\big(
       \mu_{LR\mid H_0},\mu_{L\mid H_0}\mu_{R\mid H_0}\big)
                   \le C n^3 e^{-c w/h}.                        \tag{7}
\]
Indeed repeat the block exploration of CQ Section 5
in the three spatial directions with columns as
cells. Compare two independent \(R\) pins given
\(H_0\) by sampling each next block from a coupling
of its two conditional marginals given the respective
earlier pins. Start with the thickened \(R\) region.
Outside each thickening, a newly queried frontier
block has the full local window free of earlier
bad blocks and of \(R\). If its reference tests or
original pin tests fail, expand by a fixed number
of block layers around it without sampling.
Otherwise use (6), expanding in the same way on
unequal draws or on values exceeding \(\epsilon\)
in either copy. The condition is on **every time**
in each column. On termination before reaching
\(L\), the common frontier separates the \(L\)
side for (1). Sampling identically on that side
is valid. The tower argument of CQ applies because
each update uses its own marginal conditional
on its own pins, even for an order determined
by the joint history.

For specified bad blocks with a fixed observed
or single-copy intrinsic violation type, keep a
constant fraction having disjoint enlarged windows
and apply (3). The completed marginal of each
copy is the actual law after integrating its pins.
The prescribed eligible unequal draws cost (6)
per query by the conditional product bound under
adaptive ordering in CQ. Hölder over the four
types, then a union over assignments, gives at
most \(e^{-c k\ell/h}\) for \(k\) specified bad
blocks. The number of assignments costs \(4^k\)
and \(\ell/h\to\infty\). Failure requires a chain
of length at least \(c w/\ell\), with at most
\(n^3 C_1^k\) chains of length \(k\). This proves
(7). No fourth spatial counting factor is needed,
since all the time coordinates are queried together.

The conditional redraw of the remaining columns,
after taking two independent interiors as in CQ
Section 6, has the same TV price. The sum of
directed KL costs is at most
\(8\beta N_R\eta_h\) on average, now with
\(N_R\le3(h-1)n^3\) spatial faces over all interior
times. Temporal faces never cross column sets.
The corrected two-copy exchange using the true
integrated weights has mean rejection at most
\(4\eta_h\). These statements keep the temporal
transport. They do not replace either input by
a new period or a vacuum-normalized family.

### 5. Nested exposures and what remains after conditioning

Use the elementary grid of CL cuts \(Z_i\), from the
first time after the probe slice to \(Z_m=Y\).
Fix \(p,q\ge1\) with \(p+q=h\), \(i-p\ge0\),
\(i+q\le m\). Put \(A=Z_{i-p}, B=Z_{i+q}\) and
take this slab in Section 1. Use all the exterior
links and all temporal links as data \({\cal O}\).
For \(S\) a spatial set of columns define
\[
 \begin{split}
 D_{i;p,q}(S)&=\left\langle\mathbb E_{\cal M}
       {\rm Var}_{\cal M}(g_i(Z_i)\mid{\cal O},x_{S^c})
                         \right\rangle ,\\
 U_{i;p,q}&=D_{i;p,q}({\rm all}).
 \end{split}
\]
The transported interior columns are denoted by
\(x\). The mixture \({\cal M}\) and brackets are
those of CM Section 1. In particular the probe
data are outside the slab. At fixed parameters
the CL score is invariant under independent gauge
rotations at the slice \(Z_i\). Indeed such rotations
transform the conditioning value \(Z_i\), preserve
the full Wilson law, and leave the earlier probe and
history untouched. The likelihood ratio defining
the score is unchanged, with an invariant version
obtained by compact averaging. Thus it can be
evaluated in the transported coordinates.

At fixed \(i\) and \(S\), enlarging the time
interval by moving either end outward can only
increase \(D_{i;p,q}(S)\). With all temporal links
given, the column observations outside \(S\)
are equivalent to the original link observations
there, and the conditioning fields are nested.
In particular \(U_{i;1,1}\) is the single-slice
quantity of CQ. Since the conditional slab law
is unchanged in the mixture, the prediction of
the score given \({\cal O}\) depends only on
\(A,B,\Omega\) by (1). Denote it by \(f_\Omega\)
and put \(f_0=\mathbb E_{\cal M}[g_i\mid A,B]\).
Repeated use of CL (3) and total variance yields
\[
 \begin{split}
 E_i-E_{i+q}
   ={}& U_{i;p,q}\\
     &+\left\langle\mathbb E_{\cal M}
                    {\rm Var}_{\cal M}(f_\Omega\mid A,B)\right\rangle\\
     &+\left\langle\mathbb E_{\cal M}
                    {\rm Var}_{\cal M}(f_0\mid B)\right\rangle .
                                                                    \tag{8}
 \end{split}
\]
All predictions in (8) retain the fixed probe
parameters. The extra terms quantify the losses
from observing the temporal product and from
observing the earlier end in addition to the
later end.

Take now the eight sets \(S_j\) of CQ Section 7
at width \(w\) with all spatial sides at least
\(32w\). Apply its projection proof to columns
instead of cells. The same score bound
\(\|g_i\|_\infty\le e^{48\beta}\) holds before
either return. The TV in each split depends only
on the original conditioning data, so the bracket
average costs \(M/2\) times the original estimate
for \(M\) retained coordinates by the same
conditional-mixture identity. Thus
\[
 \frac{U_{i;p,q}-C M n^3 e^{96\beta-c w/h}}8
   \ \le\ \max_j D_{i;p,q}(S_j)
   \ \le\ U_{i;p,q}\ \le\ E_i-E_{i+q}.                           \tag{9}
\]
Each update resamples a union of disjoint spatial
boxes through the entire interior time interval,
conditionally independently given the complement.
No sum over the energies of individual boxes is
taken.

### 6. Invariance alone does not erase the temporal product

Here is a finite Wilson check of the first extra
term in (8) for general invariant tests in place
of the score. Use \(h=2,\ \beta>0\), an even
spatial torus with sides at least four, and fix
both original bounding slices at identity.
For \(\Omega_v=1\) the single interior slice has
spatial Wilson law \(\sigma_0\) tilted by
\[
                F(x)=\exp(2\beta\sum_e {\rm ReTr}(x_e)/2).
\]
For \(\Omega_v=(-1)^{v_1+v_2+v_3}\) all transported
final links are minus identity, and the two end
fields cancel. The law is then \(\sigma_0\).
Take \(f\) the average of \(F\) over spatial
site gauge transformations. It is invariant and
bounded at this regulator, and may be divided
by its maximum to give a disk test.

The function \(f\) is nonconstant. Against product
Haar, a plaquette half-trace has mean zero whereas
its mean after tilting by \(f\) is
\(r_1(2\beta)^4>0\). Indeed gauge averaging can
be undone for this invariant test and the four
distinct links under the \(F\)-tilt are independent
with mean \(r_1(2\beta)\) times identity by CK
Section 1. Thus \(f\) has positive variance under
the strictly positive \(\sigma_0\). The mean of
\(f\) at the first product pin is
\(\sigma_0(f^2)/\sigma_0(f)\), using gauge
invariance of \(\sigma_0\), strictly larger than
\(\sigma_0(f)\) at the second pin.
Continuity and positivity of the finite densities
extend the distinction to open sets of end data
and of products of positive probability. This
example concerns invariant observables in general.
It gives no lower bound for the particular CL
scores, or uniform size for this extra term.

### 7. Time accounting and physical scales

At each fixed issued physical period take cutoff
first. For \(\beta\to\infty,\ \beta=O_p(\log n)\)
and comparable growing spatial sides, choose
\(w=\lceil h(\log n)^2\rceil\). The conditions
of (2), (7) and (9) hold eventually, including
when \(h\) grows as allowed in (2). For \(M\le3n^3\)
all errors in (7), (9) and the two KL costs are
smaller than every inverse power of \(n\), also
after polynomially many applications. Both the
time and spatial update diameters tend to zero
in physical units for mesh \(a_*\) comparable
to \(1/n\) at fixed period. This supplies no
estimate for \(h\) of order \(1/a_*\).

For clarity, a sufficient input with overlapping
time intervals would be
\[
       \max_j D_{i;p_i,q_i}(S_j)
             \ge c_D q_i a_* E_i (E_i/P^3)^{1/d},\qquad d>3,     \tag{10}
\]
on a deterministic collection with
\(\sum_i q_i a_*\ge\lambda_D P\) and forward
intervals \([i,i+q_i)\) of multiplicity at most
\(B_*\). The constants must be uniform for all
sufficiently late periods and then all sufficiently
late cutoffs, for each required fixed \(D\).
Only forward intervals are charged. The earlier
parts of the update windows may overlap arbitrarily.
Indeed for positive energies (9)–(10) and convexity
give
\[
 E_{i+q_i}^{-1/d}-E_i^{-1/d}
             \ge (c_D/d) q_i a_* P^{-3/d}.
\]
Summing uses each nonnegative elementary inverse
power increment at most \(B_*\) times. Hence with
all coordinates retained
\[
     J_D=E_m\le [d B_* /(c_D\lambda_D)]^d P^{3-d}.
\]
A vanishing intermediate energy implies the same
conclusion by monotonicity. For equally long
windows with unit spacing one may use the same
proof with \(\sum_i q_i a_*/B_*\ge\lambda_D P\)
instead, allowing growing multiplicity and dropping
\(B_*\) from the final constant. The power of
\(P\) then suffices for the original outer return,
with the support and delays fitted into fixed \(D\)
before both limits. Inequality (10) is an input,
not a consequence of the spatial estimate.

### Source checks

Displayed from the isolated worktree using the
indicated note variables and notes directory `N`.

```sh
git merge-base --is-ancestor 59b1a6679 HEAD
sed -n '25,73p;132,198p;242,278p' "$FCQ"
sed -n '362,434p;572,602p' "$FCQ"
sed -n '432,473p' "$FCQ"
sed -n '71,116p' "$FCL"
sed -n '53,70p' "$FCK"
sed -n '18,27p' "$N"/YM-R179-dirichlet-slab.md
```

## Not done / not checked

**GAP:** Neither the required exposure in (10) nor
uniform control of the two extra terms in (8) has
been proved. No approximation of a physical-depth
slab, proof of the mesh schedule, numerical experiment
or continuum spectral conclusion.

## Resume here

Bound the transport contribution to (8) on the
actual score using the bridge at the two given
ends. Compare it to the full posterior error,
retaining the exact product weights. The gauge
average in Section 6 is a test against any proposed
exact cancellation.
