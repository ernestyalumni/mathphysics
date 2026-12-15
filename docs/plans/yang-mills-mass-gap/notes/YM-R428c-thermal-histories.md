# YM-R428c K7b. A fixed coupling window from connected histories

## Proposed result

Use the periodic spatial graph, periods, couplings and
physical traces of K7 at `4fa8db0e`. In particular
\(N=3L^3\) on an even cube of side \(L\ge6\),
\(q=p\kappa\), and \(B_p\) is the vacuum-normalized
weight of the first N **excitations**. The period p
is real and positive for the rotor and a positive integer
for Wilson time. The estimate below uses no spatial
or spin truncation.

For either of the following parameter windows,
\[
\begin{array}{ll}
 \text{rotor}   & |u|\le 9/80,\\
 \text{Wilson}  & |s|\le 3(1-e^{-4\kappa})/160,\quad t>0 ,
\end{array}
\qquad\text{equivalently }|\xi|\le 3/20,
\]
there are finite constants C and \(q_0\), independent
of couplings and volume, such that for \(q\ge q_0\)
\[
 \boxed{\displaystyle
 |\log Z_p-B_p|\le
  N\left(\frac{284}{5}\,q\,e^{-24q/5}
              +C e^{-289q/60}\right).}                         \tag{1}
\]
Also
\[
      N e^{-431q/90}\le B_p\le N e^{-289q/90}.                  \tag{2}
\]
The upper exponent in the lower bound on \(B_p\)
is less than \(24/5\) by \(1/90\). Thus the relative
error in (1) tends to zero **uniformly**, even when
\(B_p\) tends to zero or grows. More explicitly
\[
   | (\log Z_p)/B_p-1 |
        \le (284/5)q\,e^{-q/90}+C e^{-q/36}.                   \tag{3}
\]
The constants C and \(q_0\) in this large-time
statement may be very inefficient at finite volume.
They are estimated by the convergent sums below.
The numerical coupling window alone does not give
a small error at any proposed simulation time.

In the rotor row \(K-uM\) has
\(k_i=i(i+2)/2\), \(M=\sum_P\chi_P/2\) and
\(\kappa=3/2\). In the Wilson row
\(\kappa=-\log(I_2(t)/I_1(t))\). In particular
\(|s|(t+6)\le9/80\) suffices by K3b, and any
fixed \(|st|<9/80\) is covered for all sufficiently
large t. These are statements at fixed spatial mesh.

## Labels and dependencies

**Conjectured** under the program's review convention.
Use K7 §1 on the full torus, the absolute history
bound of §3 and the vertex deletion argument in §5,
hence the product and drift estimates identified there.
The very small disk from K7's interpolation step
is **not** used. The present proof follows connected
histories from their electric labels and separates
a whole period by a stable and unstable splitting.
All estimates below are analytical.

## Evidence

### 1. Parameters and absolute history weights

Work in normalized time \(r=\kappa\tau\). Write
\(K_0=K/\kappa\) for the positive diagonal on the
constant-free physical Fourier space X of K4b.
The ground ratio solves
\[
       y'=-K_0 y+D_\xi(r)K_0 y .
\]
The drift is constant for the rotor and periodic in r
with period \(\kappa\) for Wilson. Let P denote just
the N elementary squares and \(Q=1-P\) on X. Costs
on P equal four and those on Q are at least six.
All projections here preserve whole physical blocks.

In K7 (3) take
\[
 w=3/20,\qquad v=w+1/3240,\qquad
 R=1/6,\qquad \delta=71/360 .
\]
For the common majorant of K7 §1,
\[
 F(R)=\frac{e^{2R}-1-2R}{8}+\frac{R^2}4+\frac{R^3}6,\qquad
 F'(R)=\frac{e^{2R}-1}{4}+\frac R2+\frac{R^2}2.
\]
Use \(e^{1/3}<7/5\), by bounding the tail starting at
degree two by \((1/18)/(1-1/9)\). Then
\(R-F(R)>3/20+1/1620\) and \(F'(R)<71/360\).
Thus the disk of radius v has the **absolute**
drift bound \(\delta<1/5\) with margin. In the
rest of the proof take \(|\xi|\le w<v\) unless
discussing analyticity.

The ordered comparison and spectral exclusion in
K7 §2 use here the open gap
\[
      4(1+\delta)=431/90
             < b=24/5 < 289/60=6(1-\delta).                   \tag{4}
\]
Indeed, at any intermediate real cost the diagonal
relative inverse times \(\delta\) has norm less
than one, or use the periodic inverse in Wilson time.
The first normalized energy is at least
\(4(1-\delta)=289/90\) by contraction. The level
count continues from the free point, giving (2).
The K7 proof of existence for small \(\delta\) only
requires these strict inequalities for the separation.

Use the ground-log lists of K7. At order n a history
has n ancestral faces, counted with repetitions. At
any cut its required links are the active links at
that cut together with the ancestral links. Outside
the latter links nothing changes. In particular
if the cut label \(\beta\) has degree
\(d=\sum_e\beta_e\), the support F has at most
\(d+4n\) edges. Each log term can be represented by
a **connected** set of ancestral faces, in the
sense of a connected union of edges. This follows
inductively because every input to a nonzero defect
uses its common link. A drift insertion has the
same property and attaches to a link active just
before the insertion. Consequently a closed history
with even one P label is connected. Start at the
square, traverse all insertions and include the
ancestral links as one goes. This reasoning is
valid even if some previously active links drop
out of the current Fourier label.

In K7 inclusion–exclusion, \(w_Z(F)\) on a nonempty
set equals the sum of the histories whose required
links are **exactly F**. Each history present on
several subgraphs has the same integrand on them.
This statement is coefficientwise and extends by
absolute convergence on the disk. In particular
one can bound these weights by a single sum over
the full graph, with a support restriction. There
is no factor for the number of edge subsets.

### 2. Counting possible roots of a connected history

Choose \(a>0\) so small that
\[
                       e^{12a}w/v<1 .
\]
Let \(d(x,y)\) denote the graph distance temporarily
in this paragraph. Uniformly on the periodic cubes
\[
 \sup_x\sum_y e^{-a d(x,y)}
           \le C_a=\left(\frac{1+e^{-a}}{1-e^{-a}}\right)^3.
\]
For a prescribed vertex x consider all possible
cut labels of degree d in a connected history of
order n through x. Here x belongs to the whole
support and need not be an endpoint of an active
link at this cut. A traversal of the doubled support
from x has length at most \(2(d+4n)\). Record the
tails of the k distinct active bonds in order of
first traversal and the directions in which they
are traversed. The total distance from x to the
first tail and between successive tails is at
most \(2(d+4n)\). This is true of some ordering,
which suffices for the upper bound.

For a given k the number of possible tail tuples
is therefore at most \(e^{2a(d+4n)} C_a^k\).
Pay \(6^k\) for directions, sum positive compositions
of d into k labels, and use the dimension upper
\(m_\beta\le4^d\) by \(i+1\le2^i\).
Since \(k\le d\), the count including multiplicities
is bounded by
\[
              (48 C_a)^d e^{2a(d+4n)}.                         \tag{5}
\]
This estimates only the **cut labels**. The histories
with one such root are summed by the input norm
estimate. Counting all connected completions of a
root as well would introduce an unnecessary
exponential factor in n.

The absolute cyclic bound of K7 §3 applies with
this root restriction after the cut, since (5)
holds at every cut. At fixed n, a chosen root
of degree d contributes at most
\(m_\beta e^{-(1-\delta)qd}\) charging v per
order and summing all paths from it back to it.
More precisely, the bound is made after the
convexity average over cuts, for the rotated
compensated paths at the indicated root.
The size weight \(e^{a|V(F)|}\) costs at most
\(e^{a(d+4n+1)}\). Thus the absolute connected
sum through x, with this weight, is bounded by
\[
    e^a\sum_{n\ge0}(e^{12a}w/v)^n
        \sum_{d\ge d_*}
           \left(48 C_a e^{3a} e^{-(1-\delta)q}\right)^d.        \tag{6}
\]
Use \(d_*=4\) for the whole sum and \(d_*=6\)
when **all** labels lie in Q. The sums converge
for sufficiently large q. They are
\(O(e^{-d_*(1-\delta)q})\).

The vertex deletion proof of K7 §5 now applies
with \(e^{a|V(F)|}\) in place of \(e^{|V(F)|}\).
Take q large enough that the \(d_*=4\) bound
\(\eta\) in (6) is below \(\min(1/8,a/4)\).
The reciprocal ratios then cost at most
\(e^{2\eta |V(F)|}\). For the linearization use
\(n e^{2\eta n}\le C'_a e^{an}\) on positive n.
Consequently the change in replacing \(\log Z_p\)
by the sum of connected histories is
\(O(N e^{-8(1-\delta)q})\). Dropping all connected
histories supported only on Q costs at most
\(O(N e^{-6(1-\delta)q})\) by summing the second
bound in (6) over vertices. Write \(\mathcal H_P\)
for the sum of **all** histories that visit P,
once per history with its original integration
weight. All of these are connected by §1. We get
\[
          \log Z_p=\mathcal H_P+O(N e^{-289q/60}).              \tag{7}
\]
No choice of a marked first visit inside a cyclic
trace enters this equality.

### 3. A whole-line estimate for the upper energies

Temporarily retain the nonconstant physical labels
of degree at most m, \(m\ge4\), projecting after
each drift insertion. The drift coefficients themselves
are still formed from the **full** logarithm. Allow
the complex disk \(|\xi|\le v\). For \(0\le h\le1\)
replace the projected drift by
\[
                 D_h(r)=D_\xi(r)(Q+hP),
\]
with the indicated input and output projections
onto the retained space implicit. Its norm is at
most \(\delta\). Write \(U_h(t,s)\) for evolution
by \(-K_0+D_h(r)K_0\), and
\(T_h(s)=U_h(s+q,s)\). The coefficients are periodic
with period q, including when q spans many identical
Wilson phases. No exponentially long-time operator
norm outside the separated subspace is needed.

The shifted monodromy \(e^{bq}T_h(s)\) has no
eigenvalue on the unit circle. Otherwise a shifted
solution would be periodic with a unit-modulus
multiplier. On each block invert
\(\partial_r+k-b\) on this boundary condition
by summing the past exponential for \(k>b\) or
negative future exponential for \(k<b\). The integrated
norm of this inverse followed by the cost k is at most
\(k/|k-b|\), also for the unit twist. Their maximum
is bounded by
\[
          M_0=\max\{4/(b-4),6/(6-b)\}=5,
                         \qquad M_0\delta<1.
\]
Sum over labels and use the drift bound as in
K4b to get a contradiction. There are exactly N
eigenvalues outside \(|z|=e^{-bq}\), by continuation
from zero interaction. Let \(R_h(s)\) be the spectral
projection onto those **inside** this circle, the
high-energy part.

For every finite m the following bound is uniform
in all the parameters just specified,
\[
          \|T_h(s)R_h(s)\|\le
              \frac{e^{-bq}}{1-M_0\delta}=72 e^{-bq}.           \tag{8}
\]
We include the norm argument since an eigenvalue bound
alone on the nonnormal matrices would not suffice.

Solve on the entire time axis
\[
 (\partial_r+K_0-b)x
       =D_h(r)K_0 x+\delta_s f
\]
for \(K_0 x\) integrable in the X norm. Here
\(\delta_s f\) is a unit point source at time s
with vector f. For the free inverse use a diagonal
convolution, causal with
\(e^{-(k-b)(r-s)}\) on \(k>b\) for \(r>s\), and
negative anticausal with
\(-e^{-(k-b)(r-s)}\) on \(k<b\) for \(r<s\),
zero on the other half-lines. After multiplying
by \(K_0\) its norm from integrable forcing to
integrable output is at most \(M_0\), by integrating
each scalar kernel first. The same holds for the
point source with input norm \(\|f\|\). Without
multiplying by \(K_0\), the supremum norm in time
is bounded by the total forcing norm. Thus a
Neumann series gives a unique integrable solution
with
\[
 \int\|K_0x\|\le M_0\|f\|/(1-M_0\delta),\qquad
 \sup_{r\ne s}\|x(r)\|\le\|f\|/(1-M_0\delta).
\]
Uniqueness for the free inverse follows blockwise
by excluding a growing homogeneous exponential on
one half-line. The perturbed solution has jump f.

After time s its value at \(s+\) lies in
\(\operatorname{ran}R_h(s)\), since the shifted
homogeneous evolution must be integrable forward.
Similarly its value at \(s-\) lies in the complementary
space. In finite dimension these statements follow
by sampling at periods. Evolution and its inverse
are bounded on each single period, with constants
allowed to depend on m and q for this identification.
Integrability forces the sampled vectors to decay
at the corresponding end of the line. The two
invariant subspaces are complementary by the
unit-circle exclusion. Hence \(x(s+)=R_h(s)f\).
Evaluate at \(s+q\) to obtain (8).

### 4. Visiting the square group and varying the input columns

Write \(C_h=\operatorname{Tr}(T_h(0)R_h(0))\) at
this finite cutoff. Differentiating the projection
does not contribute to the trace, because its
derivative is off diagonal between its range and
kernel and \(T_h(0)\) commutes with the projection.
Duhamel's formula and cyclicity give
\[
 \begin{aligned}
 \partial_h C_h
 &=\int_0^q \operatorname{Tr}\big[
      R_h(0)U_h(q,s)D_\xi(s)K_0P\, U_h(s,0)\big]\,ds\\
 &=\int_0^q \operatorname{Tr}\big[
      T_h(s)R_h(s)D_\xi(s)K_0P\big]\,ds .
 \end{aligned}
\]
For the second line the start time of the full
period shifts to s. Indeed \(U_h(s,0)\) conjugates
the monodromy and the projection at zero to those
at s by periodicity. Each integrand has rank at
most N and norm at most \(72 e^{-bq}\,4\delta\).
The trace bound by rank times induced norm is
valid also on the Fourier sum space. Therefore
\[
        |C_1-C_0|\le (284/5)Nq e^{-bq}.                        \tag{9}
\]

At \(h=0\) the P input evolves freely and never
leaves P. The system is triangular, with its N
low-energy eigenvalues equal to \(e^{-4q}\).
The Q diagonal block propagates with the drift
restricted to Q throughout the evolution. Its trace
is exactly the sum of histories **never** visiting
P, including those with no jumps in Q. It equals
\(C_0\). At \(h=1\) the total trace on the nonconstant
space is \(C_1\) plus the first-band trace at this
cutoff. Subtraction gives the finite-cutoff
P-visiting sum as that first-band trace plus
\(C_1-C_0\). Suppressing only the P input for
the derivative is important. Cutting the final
one-step matrix into P and Q blocks could retain
a hidden visit to P between its endpoints.

### 5. Removing the auxiliary degree cutoff

The absolute path bound in K7 §3 gives convergence
of the P-visiting sums as \(m\to\infty\) at each
fixed graph, coupling and time. Every finite
history is included eventually and its coefficient
has not been changed. It remains to identify the
limit of the low traces in §4.

At each cutoff the analytic projection onto the
N eigenvalues outside the circle follows from the
exclusion in §3 on the entire v disk. Its trace
of evolution is bounded there by
\(N e^{-4(1-\delta)q}\). Indeed the Dini derivative
of the sum norm bounds the full evolution by this
exponential without N, using the drift estimate on
the complex disk. For the full graph use the K7 §2
analytic low trace, with the separation at b given
by (4). More explicitly for the rotor take a
rectangle about four with real sides, for example,
\(3\) and b and horizontal sides at heights
\(\pm 16\). The diagonal relative inverse test
holds there since \(4/(4-3)=4<1/\delta\) and
the right side uses \(M_0\). For the Wilson
step the corresponding annulus is bounded by
\(e^{-3\kappa}\) and \(e^{-b\kappa}\). This defines
the analytic heat trace around the free squares.
On the real segment it is the actual physical \(B_p\).

The coefficient comparison below avoids an
operator norm convergence assertion about the
infinite-dimensional monodromy.
Near zero coupling compute the low trace with
the generator contour for the rotor and the
one-step contour for Wilson, also at finite degree.
For the rotor the monodromy is the exponential
of its finite constant generator. In Wilson time
the retained coefficients repeat each time step,
so the monodromy is the pth power of the retained
one-step evolution. Near zero these definitions
select exactly the same finite group as §3.

At order n the diagonal coefficient in the contour
expansion has at least one square pole or vanishes.
The proof is K7 §4, expanding matrix elements before
tracing and using analytic finite-rank factorization.
A contributing path thus never exceeds degree
\(4+4n\). At each n the coefficients of the
two low traces agree for all \(m\ge4+4n\).
The uniform analytic bound on the v disk and
Cauchy's formula now give convergence at
\(|\xi|\le w\). In this step only a bound uniform
in the auxiliary degree at fixed graph and time
is needed. Combining (9) with (7) proves (1).
Equation (3) follows because
\(289/60-431/90=1/36\).

## Interpretation and limits

On a sequence with \(q\to\infty\) and a finite
limiting first-band weight \(\mu\), we again have
\(Z_p\to e^\mu\) and \(Z_{2p}\to1\). The latter
uses \(B_{2p}\le e^{-4(1-\delta)q}B_p\) and (3).
The limiting best retained fraction at total
rank \(1+N\) is \((1+\mu)e^{-\mu}\). The proof
does not require \(q\xi^2\) bounded. Determining
\(\mu\) on a given trajectory still requires the
dispersion of the first band. A bound at one
momentum alone cannot supply it.

A separate Sol paper pass checked the root count,
whole-line splitting, finite high-trace derivative
and an alternative strong-convergence route. The
cutoff removal here uses Taylor coefficients instead.
K7b is independent of K7's large-D interpolation,
but relies on the earlier algebra, history weights
and quotient constructions. Its analytic estimates
are subject to source review. The proof leaves open
practical values of the temporal threshold at the
largest coupling, an efficient tensor representation
of the low space, and the removal of the spatial
lattice cutoff.
