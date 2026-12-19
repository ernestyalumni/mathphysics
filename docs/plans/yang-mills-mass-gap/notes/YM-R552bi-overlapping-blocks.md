# YM-R552bi. Overlapping physical blocks and a finite set of split estimates

## Result

The threshold of R552bg and the interior implication of
R552bh survive a half-stride overlap of neighboring physical
updates. This avoids requiring an update boundary to stay
fixed at every seam. A finite hierarchy of weak covariance
bounds between separated pieces suffices for the patch input.
Its constants may include nonvanishing correlations. This
does not prove the required estimates on the issued law.

## Labels

**Conjectured** for this conditional proof pending review.
**Source-claims** as in R552bf. The overlapping bisection
principle is shared with CMV6a Section 1. The angles here
concern the ordinary output inside a pinned patch. CMV7a
Sections 3–4 concern a different conditioning with hidden
variables and observations. No posterior bound from that
argument is being assumed on the output.

## Evidence

### 1. Geometry

Use R552bh `6427e0af8` with its unit physical stride,
\(n=1/a_k\) and \(h=\lfloor n/2\rfloor\). Index by
\(i\in\mathbb Z^4\) in a nonwrapping chart. Define
\[
        V_i=ni+[0,n+h)^4,\qquad
        D_I=\bigcup_{i\in I}V_i
\]
in lattice sites with their outgoing positive links.
For a rectangular index set \(I\) with side counts \(m_j\),
\(D_I\) is a rectangle with side lengths \(m_j n+h\).
The big box is \(D=D_{I_J}\) for a centered odd \(J^4\)
index cube. Interpret central subboxes likewise. A fixed
translation of the whole grid changes no estimates.

Use the symmetrized lower density of R552bb `e23ef2574`
with term diameter \(d_k=e^{o(s)}\) in sites. Eventually
\(d_k< n-h\) and \(d_k<h\). Use exterior collars of
thickness \(n\) throughout. At the free box and at every
fixed patch, the mean conditional TV cost of R552bg (2)
has the same bound with side count plus **three** in
place of plus two, by disjoint packing. The box and its
collar fit that enlargement. These costs concern the
actual pin distribution.

Let \(P_i\) resample all of \(V_i\) given its complement,
and \(Q_i=1-P_i\). For the pinned local law, \(P_i\)
reads only sites within distance \(d_k\) outside \(V_i\)
to redraw it. If \(\|i-j\|_\infty\ge2\), the site distance
is at least \(n-h+1>d_k\). Thus \(V_i,V_j\) are conditionally
independent given the remaining field. The two projections
commute and \(\langle Q_i u,Q_j u\rangle\ge0\).
This conclusion is needed only under the local law. For
adjacent indices the two updates can overlap on many bonds.
The Cauchy–Schwarz bound on those terms in R552bg needs
no disjointness.

Take a full \(r^4\) index patch \(I\) inside \(I_J\).
Conditional on the exterior of \(D_I\), the law on \(D_I\)
is exactly its pinned local distribution. Every \(V_i\)
for \(i\in I\) is contained there. Hence the conditional
single-update energies for \(i\in I\) integrate to the
same individual energies as in the larger box. Furthermore
\(Q_i u\) has zero conditional mean given that exterior.
These facts give the exact square completion in R552bg (3)
for a full patch with the new update sets, using the same
\(r^4\) multiplicity **per update index**. No multiplicity
factor per site is needed. The induced pin law still incurs
at most the whole-box TV cost by projection.

### 2. Transfer of the threshold

For a central test as in R552bh, truncated translates of the
index patch at the outside boundary have all updated sites
within \(r+1\) strides of a face. They miss the test for
large \(J\). Use R552bg `2e48ace1c` (3)–(5), omitting their
zero terms. With \(\theta=\pi/(r+1),\ c=\cos\theta\),
the same full-patch gate is
\[
 \begin{split}
  g\kappa>B_r,\qquad
  \kappa&=\left(\frac{2\cot^2(\theta/2)}{r(r+1)}\right)^4,\\
  B_r&=1-c^3+8(c-c^3)+24(c^2-c^3)+16(c^3-c^4),\\
  \lambda&=(g\kappa-B_r)/c^3 .                                  \tag{1}
 \end{split}
\]
Here \(g\) is a weak lower bound for the variance form on
\(D_I\) using just \(i\in I\), with a vanishing additive
oscillation defect averaged over its actual collar.

For completeness check the propagation estimates with the
overlapping updates. Let \(o_i\) vary only \(V_i\). For a
change on \(V_i\) and an update at \(j\), first keep both
redrawn \(V_j\) fields equal and change only the remaining
old coordinates. Then change the draw on \(V_j\). This gives
\[
 o_i(P_j u)\le o_i(u)+
          {\bf1}_{\{\|i-j\|_\infty\le1\}}o_j(u) .
\]
Outside the indicated neighborhood the laws of the draws
are identical. This proves the same column bound \(81e\).
The index sets meeting a fixed physical support have
bounded cardinality. Updates with indices in the central
region of radius \(J/4\) read at most one more layer of
stride cells apart from endpoint rounding. The union of
those reads and their two-unit translates lies in the
region of radius \(J/3\) for all large \(J\). Omitted indices
have distance at least \(J/5\) from any initial indices for
each fixed initial support. All projections that meet the
evolved test read only the interior.

Thus R552bh (2)–(9) hold with
\[
        \mathcal E_D(u)=\sum_{i\in I_J}
             \mathbb E_{\nu_D}{\rm Var}(u\mid D\setminus V_i).
\]
In particular the free input still allows \(\log^+ C_{J,b}=o(J)\)
at each positive tolerance. The persistence test resamples
a whole overlapping block each time. A disjoint seam
obstruction at arbitrarily small mesh cannot be assumed
to persist for this different form.

### 3. A sufficient finite hierarchy for the patch input

Bisect an index rectangle \(I\) into two **disjoint**
rectangles \(I_1,I_2\) across a coordinate, using adjacent
index intervals. Repeat to single indices. On fields the two
subdomains \(U=D_{I_1}\) and \(V=D_{I_2}\) cover \(D_I\)
with an overlap of \(h\) sites in that coordinate. Their
exclusive sets \(X=D_I\setminus U\), \(Y=D_I\setminus V\)
are separated by at least \(h+1\) sites. In these estimates
use the local pinned law on \(D_I\) conditional on its
exterior collar \(y\), denoted by \(q\). Assume at each
split \(I\) for \(0\le a(X),b(Y)\le1\)
\[
  \operatorname{Cov}_q(a,b)
     \le \frac{\rho_I}{2}({\rm Var}_q a+{\rm Var}_q b)
                            +\eta_I(y),\qquad 0\le\rho_I<1 .      \tag{2}
\]
Here \(\eta_I\in[0,1]\) is a measurable uniform cost with
vanishing mean under the **actual** collar law in the
ordered returns and opening limit. The angles are fixed
for a fixed tree and shape. The condition is on all such
tests, though the proof uses only the conditional predictors
below. It follows from a maximal correlation bound \(\rho_I\)
by the arithmetic-geometric mean inequality. Conversely it
does not require any control of standardized rare-event
probes beyond the indicated additive cost.

One may instead verify (2) on the actual law given that
collar. Comparing expectations of products and means for
\([0,1]\)-valued functions costs at most \(3\tau_y\) for
covariance and \(\tau_y\) for each variance by clipping
the constant predictor. Thus add \((3+\rho_I)\tau_y\)
and truncate the new defect at one. Another sufficient
condition for (2) at \(\rho_I=0\) is the conditional
joint-to-product TV cost for the two exclusive pieces, as
in CMV6a (1). The nonzero-angle version does not demand
vanishing dependence across a fixed physical separation.

For \(0\le f\le1\) on the patch let \(A=\mathbb E_q[f\mid X]\),
\(B=\mathbb E_q[f\mid Y]\),
\(W={\rm Var}_q f\), \(s={\rm Var}_q A+{\rm Var}_q B\).
Projection identities, Cauchy–Schwarz and (2) give
\[
  s^2=\operatorname{Cov}_q(f,A+B)^2
          \le W ((1+\rho_I)s+2\eta_I(y)).
\]
If \(s>(1+\rho_I)W\) divide the difference by \(s\).
In both cases \(s\le(1+\rho_I)W+2\eta_I(y)\).
Thus the sum of mean residual variances for the two
subdomain updates is \(2W-s\), giving
\[
 (1-\rho_I){\rm Var}_q f\le
       \mathbb E_q{\rm Var}(f\mid X)+
       \mathbb E_q{\rm Var}(f\mid Y)+2\eta_I(y)O_f^2 .             \tag{3}
\]
For the oscillation version first normalize by the actual
range. The same argument works for any bounded real \(f\).

For each child, conditioning on the corresponding complement
in the parent with parent pins fixed gives precisely the
child kernel at its induced pins. Indeed terms have diameter
less than \(n\), and every child collar lies inside the parent
plus its collar. At a leaf the full child variance is exactly
the one-block residual. Working up the tree, set \(g_I=1\)
at leaves and
\[
       g_I=(1-\rho_I)\min(g_{I_1},g_{I_2}).
\]
Then \(g_I{\rm Var}_q f\) is at most the sum of individual
update energies in \(I\) plus an error \(\epsilon_I(y) O_f^2\).
Use zero leaf defect. At an internal node one may take
\[
   \epsilon_I(y)=\min\{1,\ 2\eta_I(y)+
             \mathbb E_q[\epsilon_{I_1}(y_1)+\epsilon_{I_2}(y_2)]\}.
\]
The induction uses (3) times the smaller child coefficient,
bounded by one. Restricting a test to fixed complement can
only reduce its oscillation. For each child the pin-error
expectation averaged under actual parent pins costs at most
the actual child mean plus \(\bar\tau_I\) by the same
projection as in Section 1. The finite tree therefore has
vanishing averaged defect. The resulting root value
\[
           g=\min_{\text{root-leaf paths}}
                          \prod_{\text{splits on path}}(1-\rho_I)
                                                                    \tag{4}
\]
can be tested directly against (1). There is no double
charge of a leaf since **indices** were partitioned.

For example take \(r=2^m\) and exact halves along each
coordinate. A path has \(4m\) splits. A common angle
\(\rho\) gives \(g=(1-\rho)^{4m}\).
If \(\rho<1-2^{-1/2}\), then \(g r^2\to\infty\)
in this arithmetic comparison. Hence a sufficiently large
finite dyadic \(r\) passes (1) **if** its tree admits
these bounds. At \(\rho=0\) the coefficient is one, as
for independent coordinates with zero defect. This example
does not assert any uniform angular estimate on gauge fields.

### 4. A separate sufficient test for the free input

For each fixed \(J\), use a bisection tree on \(I_J\)
in the **actual free marginal**. At a node \(I\), now
condition on \(D\setminus D_I\) inside \(D\). Keep all
variables there in the conditioning for both exclusive
pieces. Suppose (2) holds for this conditional law with
angles \(\rho_{I,J}<1\) and defects of vanishing mean at
fixed \(J\). This is a separate hypothesis. In particular
at the root there is no conditioning at all. The actual
marginal can carry dependence through the unpinned exterior.

The projection proof of (3) applies verbatim under that
conditioning. Child pins are now the whole complementary
variables inside \(D\), so the tower property averages
their defects without a TV transfer. For each fixed tree
the finite error still tends to zero under \(\mathcal R\).
Thus R552bh (1) follows for both test classes if along
unbounded odd \(J\)
\[
       \max_{\text{paths}}\sum_{I\ {\rm split\ on\ path}}
                    \log(1/(1-\rho_{I,J}))=o(J).                 \tag{5}
\]
For example balanced index bisections with at most
\(4\lceil\log_2 J\rceil\) steps tolerate
\(1-\rho_{I,J}\ge J^{-C}\) for any fixed \(C\).
This is a sufficient all-test criterion. In a mixture
it may be much stronger than the difference-only
criterion, especially when both exclusive pieces
predict the same phase.

### 5. Checks

The commands below displayed the inputs in the session.
The CMV comparisons use the separate review pins on the
coordination thread. Variables are repository-relative
note paths.

```sh
git show 6427e0af8:$FBH |sed -n '22,55p;91,130p'
git show 6427e0af8:$FBH |sed -n '132,166p'
git show 2e48ace1c:$FBG |sed -n '102,129p;144,174p'
git show 2e48ace1c:$FBG |sed -n '174,218p'
git show e23ef2574:$FBB |sed -n '42,64p;120,137p'
```

## Not done / not checked

**GAP:** Neither the finite pinned angles with adequate
product nor the free-box condition has been established.
The local gates are sufficient estimates for a whole
conditional variance form, not observations of a few
correlations. No measurements or mass-gap claim.

## Resume here

Check the distinction between disjoint indices and
overlapping sites, the inherited collar cost, and
the boundary conditioning in (5). Seek a route from
weaker free estimates on differences alone.
