# YM-R552af. A Wilson fluctuation test for physical trace smears

## Result

For a genuine four-dimensional test sum of the native SU(2) trace,
I obtain a lower bound on absolute powers, including products on
two reflected halves. It uses a sparse set of independently resampled
links and accounts for cancellations among all overlapping stencils.
The price is explicit in **one scalar** of the terminal map modulo units.
A bounded reflected absolute moment requires (2) below, even for a
zero-integral time filter. The status of that scalar condition is open.

## Labels

**Conjectured** for the paper deductions pending review.
**Source-claims** for the November interfaces and the R83d face
estimate used in R552ae. No numerical or Lean run.

## Evidence

### 1. Statement and scalar coefficient

Use the ordinary periodic fundamental SU(2) Wilson measure and hypotheses
of R552ae Sections 1–3. Write \(a=a_N\), \(b=\max(1,\beta_{N,p})\)
and \(\theta=\vartheta_N>0\) for the section threshold. Use the
actual grade-four local section and terminal map \(T_{N,p}\). Write
\(H\) for the group of signed permutations of the four axes. On
the \(H\)-fixed reference labels modulo the unit the inverse terminal
map acts by a nonzero scalar \(\alpha=\alpha_{N,p}\), as proved below.

Let \(v\) be a fixed reference label whose signed average is nonzero
modulo constants. This includes any lift of the trace under the
nonconstant scalar assumptions of R552ae. Let \(f\ne0\) be a smooth
complex compactly supported function strictly in the future. Take
\[
  Y=a^4 \sum_x f(ax) O_{N,p}(v,x)
\]
in a nonwrapping chart. We also allow a fixed linear combination of
physical translations of the test, with translations rounded to the
mesh, provided the limiting combined function is nonzero and the
supports fit strictly in the future. This includes taking
\(1-\tau_t\) of the smear at fixed \(t>0\). Define \(Y_-\) by conjugate
reflection on the opposite half, or use another such smear supported
strictly in the past. The periods are large enough to hold both with
positive margins. Then for any constants \(c_+,c_-\), even varying
with regulator, and any fixed \(s,u>0\),
\[
 \begin{split}
 R &= \frac{|\alpha|}{a^2 b\,\theta^2},\\
 \Pr\{|Y-c_+|\ge cR,\ |Y_{-}-c_{-}|\ge cR\}&\ge c',\\
 \mathbb E[|Y-c_+|^s |Y_{-}-c_{-}|^u]&\ge c_{s,u}R^{s+u}.          \tag{1}
 \end{split}
\]
Positive constants depend on the fixed labels, tests, section and
face estimate. They work at all sufficiently small meshes and large
fitting periods. In particular for any common returned sequence \(p_k\)
a finite iterated upper limit of the mixed absolute moment requires
\[
  \limsup_{k\to\infty}\limsup_{N\to\infty}
    \frac{|\alpha_{N,p_k}|}{a_N^2\,b_{N,p_k}\,\vartheta_N^2}
     <\infty .                                                 \tag{2}
\]
The same necessity holds for both absolute powers restricted to values
above any fixed clipping threshold. The point scale of R552ae for the
averaged label is larger by \(a^{-2}\). Its divergence alone leaves
(2) open.

### 2. The labeled section

The degree cap counts a jet of order \(j\) with weight \(j+2\).
There is no invariant linear functional of a single jet. Its color
is the adjoint three-vector, which averages to zero under SU(2).
Besides constants the only possibilities at weight at most four are
therefore quadratic in the order-zero jet. That jet is
\(A_i(x)=\sum_j A_{ij}x_j\) with antisymmetric color coefficients
by the radial condition. Invariance of a bilinear color pairing forces
a multiple of the dot product by rotations about the coordinate axes.
Independent sign flips kill cross terms between distinct unordered
index pairs. Permutations equate the remaining coefficients. Hence
the \(H\)-fixed part has basis \(1,Q\), where
\[
    Q(A)=\sum_{i<j} A_{ij}\cdot A_{ij}.
\]
Use this real polynomial extended in the label space over the complex
numbers. Here a jet has three real color coordinates per pair. This
description follows directly from the weighted polynomial definition,
without an assumption on anomalous dimensions.

The terminal map commutes with \(H\) and preserves the unit line
with nonzero factor by `Based`. It therefore induces an isomorphism
on this one-dimensional quotient. The lattice scaling multiplies the
\(Q\) component by \(\theta^{-2}\) since its factor count is two.
Write \(P_H v=v_0 1+v_Q Q\) in reference coordinates. The projection
to the returned field quotient commutes with signed permutations by
`mirror_project` and the signed rotation law. Thus if \(v\) lifts the
scalar trace and \(v_Q=0\), its projection would be a multiple of the
unit, contrary to a strict drop. This also explains why the argument
works with the preferred representative even when it has components
outside the fixed subspace.

Let \(D_w\) be the local polynomial section with input
\(w=\operatorname{scaled}(\theta^{-1})T_{N,p}^{-1}v\). It is
\(a^4 O_{N,p}(v,0)\) exactly. In particular
\[
     D_{P_H w}=\text{constant}+v_Q\theta^{-2}\alpha D_Q.         \tag{3}
\]
No equality of \(D_Q\) with a bare plaquette is required.

### 3. The sum at constant test weight has a quadratic response

For link \(e=(0,i)\) replace its value by a second value with the
same endpoints. Define \(\delta_e\) as the difference between the
two evaluations. Form the fixed-box function
\[
    B_i(w)=\sum_z\delta_e D_w(z),                               \tag{4}
\]
where \(D_w(z)\) is the translate to \(z\) and the sum need include
only stencils containing \(e\). All terms use the **same** replacement.
Each difference is gauge invariant on the graph with the doubled
edge. Its constant and linear Taylor terms vanish at all identities,
the latter by simultaneous conjugation. For at least one \(i\) the
quadratic term of \(B_i(Q)\) is nonzero.

To prove this last assertion, let \(q\) be the quadratic term of
\(D_Q\) in link logarithms at identity. The constant vanishes by
projection at the flat connection. The linear term vanishes by color
invariance. Gauge invariance implies \(q(L+\nabla\phi)=q(L)\) for
vertex potentials \(\phi\), by making a gauge transformation of
order \(\epsilon\) on logs \(\epsilon L\) and comparing order two.
The sign convention of the gradient is immaterial. For an
antisymmetric linear potential \(A\) in one color direction, the
source radial transport has link logs \(h^2 A_i(x)\) on the link
from \(x\) in direction \(i\), since \(A_{ii}=0\). The `Projects`
condition through order four gives \(q(A)=Q(A)\).

Now choose one unit color \(X\), with only direction 2 populated,
\(L_2(x)=X x_1\). Its difference from the antisymmetric linear
potential with \(A_{21}=X/2\) is the gradient of
\(X x_1x_2/2\). Thus \(q(L)=1/4\). On an auxiliary large periodic
box of side \(M\) take the wave \(L_2(x)=X\sin(\kappa x_1)\),
\(\kappa=2\pi/M\), other directions zero. On the fixed stencil at
\(z\) the constant part is a local gradient, the linear term is
\(\kappa\cos(\kappa z_1)X x_1\) in relative coordinates and the
remainder is uniformly \(O(\kappa^2)\). The spatial and temporal
average of the translated quadratic forms is therefore
\(\kappa^2/8+O(\kappa^3)\), using the exact average of cosine squared.
If all quadratic differences in (4) vanished identically, the sum
of the translated quadratic forms would be independent of each link
and hence zero on every sufficiently large torus. This contradicts
the wave. The auxiliary calculation concerns a polynomial identity,
with no change to the issued periods or physical probability law.

### 4. A single-link conditional copy

Given every other link, take two independent samples of link \(e\)
from its Wilson conditional. Either choice restores the original
Wilson law. Write \(\|\cdot\|_{e,2}\) for the unconditional second
moment norm on this doubled graph. For a fixed box the two conclusions
of R552ae Section 1 continue to hold in tree gauge. Choose a tree
avoiding both copies, enlarging the fixed box to permit a detour.
Each individual chord loop uses at most one copy, so the face moment
bound applies under its original marginal. For the joint density,
first expose the original chord variables using R552ae and then the
additional copy. Conditional on the full original configuration its
Haar density is at most \(C b^{3/2}\). The tree transports are common.
Thus the scaled logarithms have uniformly bounded density and are
tight, with moments of all orders.

By R552ae (2), on the fixed span of the local differences, for every
\(\epsilon>0\) there is \(c_\epsilon>0\) with
\[
 \Pr\{|D|< c_\epsilon\|D\|_{e,2}\}\le\epsilon                  \tag{5}
\]
for every element \(D\), uniformly even when coefficients almost
cancel. Also \(\|B_i(Q)\|_{e,2}\ge c/b\) for some \(i\) by Section 3.
Indeed a nonzero quadratic term survives tree gauge, since undoing
tree gauge by analytic transports would otherwise also leave no term
through degree two. Apply the Taylor scale of R552ae at degree two.

The quantity \((\sum_i\|B_i(w)\|_{(0,i),2}^2)^{1/2}\) is an
\(H\)-invariant seminorm of \(w\). Signed transformations move links
and their copies together, reverse them when needed, and translate
the base point back to zero. Both the ordinary law and the conditional
copy rule are equivariant. Averaging cannot increase the seminorm.
By (3)–(4),
\[
    \sum_i\|B_i(w)\|_{(0,i),2}^2
           \ \ge\ c |v_Q|^2|\alpha|^2/(b^2\theta^4).           \tag{6}
\]
This projects only a seminorm estimate. No averaging of the observable
in the physical test is necessary.

### 5. Keeping the constant coefficient with a nonconstant test

Write \(f_a\) for the actual combined test including rounded shifts.
It converges smoothly on a common compact support to a nonzero
function \(f_*\). For fixed finite \(Z\subset\mathbb Z^4\) and
arbitrary vectors \(d_z\) in any common complex Hilbert space,
\[
  a^4\sum_x\left\|\sum_{z\in Z} f_a(ax+az)d_z\right\|^2
                   \ \ge\ c_f\left\|\sum_z d_z\right\|^2 .       \tag{7}
\]
Indeed write \(z=z_0+n\) in an enclosing integer rectangle with
\(n\ge0\) coordinatewise. Expand the translations exactly in the
forward differences \(\Delta_{a,j}h(y)=h(y+a e_j)-h(y)\) by the
binomial theorem. Use as scalar columns
\(a^{-|k|}\Delta_a^k f_a(ax+a z_0)\) through the rectangular
multi-index bounds. Their discrete Gram matrix with measure \(a^4\)
converges to the Gram of \(\partial^k f_*\) by smooth convergence,
the integral formula for differences and Riemann sums. The latter
matrix is positive definite. A linear dependence gives a polynomial
in Fourier variables vanishing wherever the continuous Fourier
transform of \(f_*\) is nonzero, hence on an open set, so the
polynomial vanishes identically. The Gram lower bound tensorizes
with the identity in the coefficient space. Keep only the zero-order
coefficient, which is exactly \(\sum_z d_z\). In particular no
assumption on the integral of the test is used.

For \(e=(x,i)\) put \(D_e=\delta_e Y\) and
\(\sigma_e=\|D_e\|_{e,2}\). In (7) use the vectors
\(\delta_{(0,i)}D_w(z)\) in the fixed-link copy space, identifying
all translated copy spaces by translation covariance. The possible
relative displacements \(z\) are fixed. Combining (6)–(7) gives
\[
                  \sum_e\sigma_e^2\ge c R^2.                    \tag{8}
\]
For the signed-average lift there is a matching upper bound **on
this sum**. Every local difference of \(D_Q\) starts at order at
least two, hence has norm at most \(C/b\). There are \(O(a^{-4})\)
links, bounded test weights and boundedly many summands per link.
This does not upper bound the variance of \(Y\).

### 6. From link changes to actual reflected absolute powers

Color relevant links by a bounded number of colors so no two of a
color share a plaquette or a translated stencil of the observable.
The conflict graph has uniformly bounded degree, so greedy coloring
suffices. Keep a color carrying at least the average in (8) and do
likewise on the past side. The two supports are separated by many
mesh units, so the selected sets have no cross conflicts.

Condition on every unselected link. Each selected link occurs in
its own Wilson factors and is independent of the other selected
links under that conditioning. Sample an independent pair for each,
and choose between them by independent fair signs. The resulting
configuration still has the ordinary law. A given difference
\(D_e\) is unaffected by choices on other selected links, and its
pair has exactly the marginal used in (5), since neither its
conditional law nor its contributing stencils see those links.

Before choosing signs, on either selected set with
\(S=\sum_{\rm kept}\sigma_e^2\), the expected weight \(\sigma_e^2\)
of links failing the lower threshold in (5), summed over failures,
is at most \(\epsilon S\). By Markov and a union bound, with
probability at least \(1-4\epsilon\), both sets retain at least
half their weight above threshold. Take \(\epsilon=1/8\). On this
event each set satisfies
\(\sum_{\rm kept}|D_e|^2\ge c R^2\), with no independence assumption
on the thresholds.

Given all pairs and the complement, the future variable minus any
constant is now \(A+\frac12\sum_{\rm kept}\varepsilon_e D_e\)
for independent fair signs \(\varepsilon_e\). Its second absolute
moment is \(M=|A|^2+\sum|D_e|^2/4\). Its fourth is at most
\(3M^2\), by adding an independent sign on the constant term
(which preserves the absolute law by simultaneous sign symmetry)
and bounding the three possible index pairings by absolute values.
Cauchy–Schwarz on the event of square at least \(M/2\) gives
probability at least \(1/12\). The other half has its own independent
signs. This proves (1), with joint probability at least \(1/288\)
after adjusting the amplitude constant. It also proves the same
lower estimate for offsets measurable on the unselected links.
The selected sets and coloring here are deterministic functions
of the regulator and test.

### 7. What the scalar test costs

To compute the forward scalar \(t_{N,p}=1/\alpha\), apply the terminal map to \(Q\) and read its \(Q\) coefficient after
discarding the constant. Bounded absolute powers require
\(a^2 b\theta^2 |t_{N,p}|\) bounded away from zero in the iterated
lower limit. If this product has iterated lower limit zero, the
absolute-power upper return is infinite. If it tends to zero in
iterated upper limit, the corresponding lower return is infinite.
No step takes the cutoff and volume together.

To see the distinction from existing column estimates, let \(r\)
denote the fixed reference level and \(K=\prod_{j=r}^{N-1}
\mathrm{columns}_{j+1}\). Iterating `Based.front` on the input \(Q\)
and `Based.back` on \(T^{-1}Q\), with `reads` and `bare_coord`, gives
\[
 |t_{N,p}|\le C K(a_r/a_N)^4,\qquad |\alpha|\le C K .
\]
Use the fixed coefficient norm of the functional reading \(Q\)
after signed averaging. The fourth power in the first bound goes
the wrong way for showing \(a^2 b\theta^2 |t_{N,p}|\to0\).
For instance an independent estimate
\(|t_{N,p}|\le C a^{-2+\delta}\) and
\(b\theta^2=o(a^{-\delta})\) at each fixed fitting period, for some
\(\delta>0\), would suffice to force divergence. The present proof
does not supply that estimate. The point result alone forces divergence
of \(|\alpha|/(a^4 b\theta^2)\) for the averaged lift by (3), R552ae
and the order-two Taylor term of \(D_Q\). This leaves a factor
\(a^{-2}\) between the two tests.

As a cancellation control, replacing \(D_Q\) by a discrete difference
of two translates would make (4) telescope. Such a difference of
gauge-invariant stencils has zero projected quadratic coefficient on
the one-color linear potential in Section 3. Translation of that
potential adds a constant gradient. Thus the wave check genuinely uses
the native section normalization. Also (7) would be false for some
periodic trigonometric tests on a whole torus, where distinct
derivatives may be dependent. Compact physical support is used.

### 8. Source readings

The section and positive-measure conventions are as in R552ae
(`948df640c`). These additional readings from `OpenAI-YM-20261104`
at the indicated pin supplied the definitions used above.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V:lean/YangMills/WilsonLattice.lean"|cat -n|sed -n '62,78p'
git -C "$S" show "$V:lean/YM/Labels/Polynomial.lean"|cat -n|sed -n '48,58p;97,109p'
git -C "$S" show "$V:lean/YM/Labels/Jet.lean"|cat -n|sed -n '20,26p;46,48p;58,62p;100,102p'
git -C "$S" show "$V:lean/YM/Labels/Action.lean"|cat -n|sed -n '78,98p'
git -C "$S" show "$V:lean/YM/Labels/Basis.lean"|cat -n|sed -n '50,57p'
git -C "$S" show "$V:lean/YM/Labels/Grading.lean"|cat -n|sed -n '14,19p'
git -C "$S" show "$V:lean/YM/Labels/Reference.lean"|cat -n|sed -n '58,64p;71,86p'
git -C "$S" show "$V:lean/YM/Euclid/Register.lean"|cat -n|sed -n '39,52p'
git -C "$S" show "$V:lean/YM/Euclid/Null.lean"|cat -n|sed -n '138,146p'
git -C "$S" show "$V:lean/YM/Euclid/Stress.lean"|cat -n|sed -n '31,37p'
git -C "$S" show "$V:lean/YM/TraceExtension/Centered.lean"|cat -n|sed -n '17,31p'
git -C "$S" show "$V:lean/YM/Source/Local.lean"|cat -n|sed -n '24,34p;76,83p;134,141p'
git -C "$S" show "$V:lean/YM/Source/Insertion.lean"|cat -n|sed -n '89,115p'
git -C "$S" show "$V:lean/YM/Source/Insertion.lean"|cat -n|sed -n '118,128p'
git -C "$S" show "$V:lean/YM/Lattice/Scale.lean"|cat -n|grep -E 'def a |a_step'
git -C "$S" show "$V:lean/YM/Extra/MULTISOURCE_TRAJECTORIES/BirthBounds.lean"|cat -n|sed -n '27,41p'
```

WilsonLattice lines 66–77 define the test normalization and the order
for signed readings. The Labels lines listed give the jet weights,
color and spacetime actions, basis and factor count. Register line 50,
Null line 146, Stress line 35 and Centered line 19 identify the signed
projection of the scalar. Local lines 79–83 and 134–141 require
actual Taylor matching and equivariance. Insertion lines 95–114
and 121–128 give the coefficient and unit relations. Scale line 96
gives the product of block lengths. BirthBounds lines 27–41 give
a related upper estimate for the raw inverse coordinates.

## Not done / not checked

**GAP:** No terminal scalar asymptotic or converse to (2). This handles
a single smeared token with its linear time filter. It does not price
general multi-insertion tests, a conditional prediction after integrating
fine links, or soft-band visibility. A large raw fluctuation can disappear
under that integration. No W5, spectral sign or continuum gap conclusion.

## Resume here

Audit the doubled-edge law, quadratic wave and vector difference Gram.
For the scalar, seek a forward estimate on the signed quotient using
the actual one-source evolution after subtracting the vacuum at
each scale. An upper bound on the full inverse coordinates alone
cannot decide (2).
