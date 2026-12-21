# YM-R552ch. Wilson face deletion and a spin bound for the averaged comparison

## Result

Deleting any set of Haar-normalized Wilson faces on a
periodic SU(2) lattice can only lower the full partition
function relative to the undeformed torus. A positive
finite-spin majorant then gives a total variation bound.
For the original averaged R552bp defect it also suffices,
up to (8), to test clipped spin polynomials on one slice.
No lower bound on a pin density or heat cap is used.
The retained signed inequality is open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for the Wilson transfer convention and the R552bo–bp
implication. This extends the single-face calculation
of R428c H–I and R431 using the directional repetition
idea of R473 Section 1. It applies the tangent argument
of R552cg `aee03fd01` (CG). All bounds concern the full
untwisted periodic trace. There is no sector restriction.

## Evidence

### 1. A comparison with the homogeneous reference

Use the four-dimensional rectangular torus, all lengths
at least three, and product probability Haar on positive
links. For each unoriented coordinate plane use a fixed
coupling \(\beta\ge0\), possibly different between planes
of different orientations but constant under translation.
The reference face density in that orientation is
\[
 f(U)=e^{\beta{\rm ReTr}(U)/2}/c(\beta)
     =\sum_{i\ge0} d_i a_i(\beta)\chi_i(U),\quad
 d_i=i+1,\quad a_i=I_{i+1}(\beta)/I_1(\beta).
\]
Here \(i\) is twice-spin, \(c\) the one-face Haar
integral, and \(a_i(0)=1_{i=0}\). Use R428c H Section 1
for the normalization and absolute uniform convergence.
Write \(Z(f)\) for the product integral. Allow a different
nonnegative central weight \(w_p\) on every face \(p\),
with real coefficients \(d_i b_{p,i}\) satisfying
\(|b_{p,i}|\le a_i\) in the corresponding orientation.
Then
\[
                  0\le Z(w)\le Z(f).                            \tag{1}
\]
In particular \(w_p=1\) implements deletion. The use
of normalized face weights is essential to this convention.

**Proof.** Choose an axis of length \(n\) as time.
On transverse plane \(j\) let \(V_j\) multiply by the
full product of its transverse face weights. This is
a nonnegative bounded multiplier. Assign each crossing
face to the one step it crosses. With the crossing links
set to identity the step kernel is the product of
central convolutions on transverse links. Integrating
the crossing links averages gauge transformations of
the next slice, giving the orthogonal gauge projection.
All individual central convolutions commute with the
left and right action on their link, hence with this
projection. Work on invariant states, where the
homogeneous crossing operator \(D\) has the product
of eigenvalues \(a_i\) in the electric labels. The
inhomogeneous operator on step \(j\) is
\[
                  D_j=D^{1/2} C_j D^{1/2},\qquad
                       \|C_j\|_{\rm op}\le1 .
\]
Use products of the ratios \(b_{p,i}/a_i\), taking zero
on zero eigenspaces. The domination hypothesis makes
these zero blocks harmless. This factorization does
not involve \(V_j\).

Set \(B_j=D^{1/2}V_jD^{1/2}\ge0\). The crossing product
is trace class by the finite number of links and
\(\sum d_i^2 a_i<\infty\) per link. Cyclicity gives
\[
 \begin{split}
 Z(w)&={\rm Tr}(V_0 D_0\cdots V_{n-1}D_{n-1})
       ={\rm Tr}(B_0 C_0\cdots B_{n-1} C_{n-1}),\\
 |Z(w)|&\le \prod_{j=0}^{n-1}
                    ({\rm Tr}\,B_j^n)^{1/n}.                    \tag{2}
 \end{split}
\]
This is Schatten Hölder with exponent \(n\) on each
\(B_j\) and infinity on each \(C_j\). There is no
commutation of the transverse weights through the
convolutions. Each factor before taking its root is
the partition integral with **all crossings restored**
to the reference and the transverse pattern on plane
\(j\) repeated unchanged on every transverse plane.
The trace identity follows by expanding \(B_j^n\)
and cycling the two outer square roots together.

Apply this operation successively in all four axes to
every factor on the right. Any face orientation already
restored stays at its reference weight, since repeating
a transverse pattern preserves constant weights in
that orientation. Every orientation crosses at least
one chosen axis. At the end every leaf is \(Z(f)\)
and the geometric exponents sum to one. This proves
(1). It compares with a translation-invariant reference.
It does not order arbitrary intermediate deletions
relative to each other.

### 2. A positive finite-spin law

On a set \(\mathcal S\) of faces take a cutoff \(J_p\)
and the partial series \(F_p\) through that label.
Put \(A_p=\sum_{i>J_p}d_i^2 a_i\), or use an upper
bound. Then \(|f_p-F_p|\le A_p\). One may also round
retained coefficients down within \([0,a_i]\), keeping
\(b_{p,0}=1\) and adding their weighted errors
\(\sum_{1\le i\le J_p}d_i^2(a_i-b_{p,i})\) to \(A_p\).
For such faces set \(w_p=(F_p+A_p)/(1+A_p)\), leaving
the rest unchanged. The numerator dominates \(f_p\)
pointwise and \(w_p\) satisfies (1). Write
\(D_{\mathcal S}=\prod_{p\in\mathcal S}(1+A_p)\).
The original probability law \(\mu\) and the new law
\(\mu_+\) therefore satisfy
\[
  1\le\frac{Z(F+A)}{Z(f)}\le D_{\mathcal S},\qquad
  \mu_+\ge D_{\mathcal S}^{-1}\mu,\qquad
  {\rm TV}(\mu,\mu_+)\le1-D_{\mathcal S}^{-1}.                   \tag{3}
\]
Total variation here is the supremum over events.
No factor \(e^\beta c(\beta)\) is charged to protect
the minimum of \(f\).

For the optimal unit-disk BP defect of R552cf (4),
\[
              |\epsilon-\epsilon_+|
            \le 4(2+q)(1-D_{\mathcal S}^{-1}).                   \tag{4}
\]
Indeed each signed loss lies in \([-4(1+q),4]\).
Apply (3) before its supremum and infimum, with
the same disk of predictors on both sides. This
handles the change of optimal predictors under the
new law. It holds also for any common restricted
terminal class. In particular one can use a finite
character network on **all** faces at this charge.
The optimization and integration of arbitrary bounded
observables still require separate work.

### 3. An unshifted signed estimate

Keep the plain character truncations \(F_p\) on
\(\mathcal S\). Use exact coefficients in this section.
For any complex mark \(|W|\le1\), let \(Z(f;W)\)
denote the unnormalized integral with that insertion.
Then
\[
 \frac{|Z(f;W)-Z(F;W)|}{Z(f)}
                      \le D_{\mathcal S}-1 .                    \tag{5}
\]
Expand the difference by nonempty subsets \(S\) of
\(\mathcal S\) on which \(F_p-f_p\) is inserted,
with **original** weights elsewhere. Bound those
insertions by their absolute tails. The remaining
positive integral is \(Z\) with \(S\) deleted, at
most \(Z(f)\) by (1). Sum the products of \(A_p\).
In particular (5) never treats a signed network
as a probability law.

Here is an optional improvement when the marks miss
some boundary links. Use isotropic \(\beta\), common
\(J,A\), \(m=|\mathcal S|\) and
\(B=a_{J+1}(5\beta)\). Say \(W\) uses only the links
in \(\mathcal O\), and put \(m_p=|\partial p\setminus
\mathcal O|\). Form the graph on \(\mathcal S\)
joining faces if their boundaries share a link or
some elementary face contains a boundary link of
each. An upper degree bound is \(D=456\). For each
of four links there are at most \(1+6\cdot3\) links
equal to it or on a face with it, each incident on
six faces. For \(4DA<1\) the right side of (5) may
be replaced by the smaller of itself and
\[
 \exp\left[
   \sum_{p\in\mathcal S} A B^{m_p}
       +m\,\frac{4D A^2}{1-4D A}\right]-1 .                     \tag{6}
\]
Use \(B^0=1\).

For an isolated vertex \(p\) of the induced subgraph
on \(S\), integrate its \(m_p\) unobserved boundary
links under the deleted measure, conditionally on
the other links. These selected links are jointly
independent over all isolated vertices. Indeed they
are distinct, and no remaining face uses two. Within
one vertex this is the elementary square argument
of R428c I Section 1 for sides at least three. Across
vertices it follows from the graph definition.
They occur in no other inserted character and in
no mark. Each conditional law is a unit-quaternion
tilt of radius at most \(5\beta\), by linearity of
each remaining incident half-trace. The matrix integral
in label \(i>J\) has norm at most \(a_i(5\beta)\le B\)
by central translation and monotonicity as in R428c H.
Taking these expectations inside the character
trace costs at most \(A B^{m_p}\) for that vertex.
Use \(A\) per vertex of all larger components and
then (1).

To sum the bounds, a connected set of size \(k\)
rooted at a prescribed vertex has at most
\((4D)^{k-1}\) possibilities. Encode an ordered
spanning tree by its depth-first up and down steps
and choose one of at most \(D\) neighbors per new
edge. Dropping all compatibility requirements on
distinct components gives an upper bound by the
product of one plus each connected-set weight.
Bound the product by the exponential of the sum,
then remove the empty configuration. The geometric
series over \(k\ge2\) gives (6).

### 4. Clipped spin tests in the exact original law

Use CG Sections 1–2, ground normalization in transfer
formulas and Haar normalization in face integrals.
Take \(\mathcal S\) to be the **last elementary**
temporal layer of the stride from \(u\) to \(y\).
There are \(m=3V_{\rm space}\) faces. Let \(W_J\)
be \(T_h\) with just these temporal faces truncated
through \(J\), without the constant shift. Use the
same scalar normalization as on the full step.
Then CG's weighted error satisfies
\[
                 \Gamma(W_J)\le \Lambda_J,                       \tag{7}
\]
where \(\Lambda_J=(1+A)^m-1\), optionally reduced
by (6). Indeed dualize the absolute value in CG (3)
by a phase of \(b,y\). The resulting difference of
integrals is exactly the one in (5) divided by the
original partition function, with mark \(v(b,u)\)
times that phase. This holds for every such bounded
choice despite dependence on \(b\). If \(h\) spans
at least two elementary steps, only the last spatial
edge of each selected face need be observed, so
\(m_p\ge3\) in (6). For just one step both spatial
edges can be observed and \(m_p\ge2\). Moving the
layer strictly inside the stride, with neither end
observed, permits four factors but changes the
terminal span below by further propagation.

Write \(H_{\rm sp}(y)>0\) for the final spatial
half weight. The range of \(W_J\) lies in
\(H_{\rm sp}\mathcal P_J\), where \(\mathcal P_J\)
is the invariant span of products of matrix entries
of link representations of twice-spin at most \(J\).
Use the real form and its complexification. Indeed,
the final product convolution is diagonal in these
labels, the time-link projection preserves each
label space and the only remaining factor on \(y\)
is the half weight. Its dimension before gauge
projection is at most \((\sum_{i=0}^J d_i^2)^m\).
There is no rank independent of spatial volume here.

Let \(\epsilon_J\) be the same optimal averaged BP
defect **under the exact law**, restricting the
terminal test to
\[
     y\longmapsto p(n_b(y),d_b(y)),\qquad
     n_b\in\mathcal P_J^{\mathbb C},\quad d_b\in\mathcal P_J,
\]
with the scalar maximizer of CG Section 1. Allow
measurable gauge-invariant coefficient choices at
\(b\), then average over \(b\), with the two actual
predictors. In particular zero is available. Then
\[
     0\le\epsilon-\epsilon_J\le (8+5q)\Lambda_J .                 \tag{8}
\]
For each \(f\), take in CG (2) the approximate
numerator \(W_J(A_b g_b)\) and denominator \(W_J A_b\).
Both lie in the stated range. Remove \(H_{\rm sp}\)
from the pair by positive homogeneity of the
maximizing rule. Coefficients are measurable by
integration. Since \(|g_b|\le2+q\), (7) costs
\(4(2+q)+q\) times the bound. This proves (8)
without division by a truncated density.
The two fields inside the maximizer have limited
spin. The clipped reading itself need not.

For an actual finite list instead use CG (3)
with the space \(H_{\rm sp}\mathcal P_J\).
The unshifted final step is below the full step
in positive operator order by the electric projection
between spatial half weights. It has operator norm
at most one after ground normalization, hence so
does \(W_J\) by composition. Thus one may take
\(D=1\) in the notation of CG (3). Its extra
net charge still involves the two outer traces.
Inequality (8) uses a finite-dimensional parameter
space without this discretization charge.

### 5. Explicit label scales

For \(\beta>0\) a convenient bound using only the
coupling and \(J\) is
\[
\begin{split}
 z&=\exp[-{\rm asinh}((J+5/2)/\beta)],\\
 A&\le
 \exp\left[-\frac{(J+1)(J+3)}{2(\beta+J+3/2)}\right]
 \left(\frac{(J+2)^2}{1-z}+
       \frac{2(J+2)z}{(1-z)^2}+
       \frac{z(1+z)}{(1-z)^3}\right).                            \tag{9}
\end{split}
\]
Here \(A\) denotes the exact common tail. To verify,
write \(r_j=I_{j+1}/I_j\), \(j\ge1\). The positive
Bessel series
\(I_j(\beta)=\sum_{k\ge0}(\beta/2)^{2k+j}/(k!(k+j)!)\)
gives \(I_j'=I_{j+1}+jI_j/\beta\) and
\(I_{j+1}'=I_j-(j+1)I_{j+1}/\beta\) by reindexing.
Thus \(r_j'=1-(2j+1)r_j/\beta-r_j^2\ge0\)
by the tilted-sphere variance identity of R428c H.
The positive root gives
\(r_j\le\exp[-{\rm asinh}((j+1/2)/\beta)]\).
Use \({\rm asinh}(t)\ge t/(1+t)\) for \(t\ge0\)
by differentiation. Summing for \(1\le j\le J+1\)
with the largest denominator bounds \(a_{J+1}\)
by the exponential in (9). Each further ratio is
at most \(z\). Sum the resulting quadratic times
geometric series. The case \(\beta=0\) has zero tail.

In particular, for \(m\ge1,\ 0<\xi<1\) put
\(L=\log(e m(1+\beta)/\xi)\).
A sufficiently large absolute constant \(C\) and
\[
                 J=\lceil C(\sqrt{\beta L}+L)\rceil
\]
ensure \((1+A)^m-1\le\xi\). Indeed
\((1-z)^{-1}=O(1+\beta)\) by the same lower bound
on the inverse hyperbolic sine and \(e^u\ge1+u\).
The bracket in (9) is bounded by a constant times
\((J+2)^2(1+\beta)^3\). The positive exponent cost
is at least an absolute constant times
\(\min(J^2/\beta,J)\), hence at least a constant
times \(CL\) for \(C\ge1\). The logarithm of the
bracket plus \(\log(2m/\xi)\) is \(O(L+\log C)\).
Thus one can force \(m A\le \xi/2\), as required.
At fixed physical geometry with mesh \(\delta\),
\(m=O(\delta^{-4})\) or smaller and
\(\beta=O(\log(1/\delta))\), logarithmic twice-spin
therefore pays any fixed power of the mesh.
This is a bound on a local representation cutoff.

### 6. Applying the reduction

In CG (6) one can use
\(\min(1,\epsilon_J+(8+5q)\Lambda_J)\), or an
enclosed upper bound. At every fixed offset and
issued period choose \(J\) through cutoff to make
the charge tend to zero before the same outer
return. This is equivalent at the level of BP's
bounded-test premise by (8). The early cut still
selects the test before averaging. The cost of
testing all those coefficients, and especially
the uniform sign for one common \(q<1\) on long
runs, are separate questions. No physical gap
is assumed in the regulator estimate.

As checks, at zero coupling in the temporal direction
all \(J\ge0\) give the unchanged temporal weight.
At \(J=0\) for general temporal coupling the terminal
space contains constants only, hence
\(\epsilon_0=0\) in the restricted sense of (8).
The resulting bound can be vacuous when \(mA\) is
large. For a single face the isolated term in (6)
can be used directly as \(A B^{m_p}\), since there
are no connected sets of size at least two.

Source checks in the worktree used the notes directory
`N` and paths `FCF` and `FCG` for the two precursor notes.

```sh
sed -n '39,84p' "$N/YM-R428c-wilson-network.md"
sed -n '44,67p' "$N/YM-R428c-wilson-spectrum.md"
sed -n '26,66p' "$N/YM-R473-wilson-joint-curvature-tails.md"
sed -n '14,42p' "$N/YM-R431-local-character-cutoff.md"
sed -n '133,153p' "$FCF"
sed -n '66,147p' "$FCG"
```

## Not done / not checked

**GAP:** the running Wilson comparison for the retained
tests. No uniform bound on total rank, thermal trace or
contraction cost. No measurement or continuum conclusion.

## Resume here

Red-team the all-axis argument with unequal neighboring
transverse multipliers. Check the one-layer terminal
support in (7) independently. For a stronger estimate
look for an energy bound on the retained signed form
that survives increasing spatial volume.
