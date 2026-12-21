# YM-R552cq. Interacting buffer repair on a Wilson slice with the temporal links retained

## Result

A buffer redrawn from its conditional Wilson law repairs
a spatial cut in mean TV at cost \(C n^3 e^{-cw}\) for
width \(w\ge C\log(2+\beta)\) at large coupling.
The result averages over the actual common pins.
It gives an exact corrected swap and exposes all but
a paid error of the CL conditional slice variance by
eight parallel updates on disjoint boxes. Their physical
diameters can tend to zero. The temporal estimate and
further comparison to individual links remain open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for the normalized face deletion CH (1), the CL–CN score
setup and the scope of CP `836b195f1`. The proof adapts the
outside-in exploration of LEM8z Sections 2–4 and convex
comparison of LEM8k Section 1 to the *original spatial
slice*, with no native tags or induced law. The variance
argument uses the overlapping projection idea of CMV6a (1).
We give the local estimates and the exploration here.

## Evidence

### 1. Law and claim

Use the periodic four-dimensional isotropic SU(2)
Wilson probability, all sectors, sides at least four,
coupling \(\beta\). On one time slice let \(X\) be the
spatial links, grouped by base site into cells of three
positive links. Fix **all** other links \(O\), including
both adjacent temporal layers. For each spatial link
\(e\) write \(r_e,s_e\) for the backward and forward
temporal staples oriented as that link. They are known
from \(O\). The conditional density relative to product
probability Haar is proportional to \(e^{-\beta H}\),
\[
 H(x)=\tfrac12\sum_e (|x_e-r_e|^2+|x_e-s_e|^2)
                  +\tfrac12\sum_{p\ {\rm spatial}} |x_p-1|^2 . \tag{1}
\]
Here \(x_p\) denotes plaquette holonomy and distances
are quaternion chords. This uses \(1-\operatorname{ReTr}(U)/2
=|U-1|^2/2\). The conditional law is also used with
any deterministic subset of the cells pinned at
their actual values. Write \(H_0\) for \(O\) and
those extra observations.

Let \(L,R\) be disjoint sets of remaining cells,
at periodic supremum distance at least \(w\).
All other free cells form the buffer \(B\).
There is no restriction to connected sets. Use
\(n\) for the largest spatial side. For numerical
constants \(C,c,\beta_0>0\), at \(\beta\ge\beta_0\)
and
\[
    \ell=\lceil K\log(2+\beta)\rceil,\qquad
    w\ge C\ell,\qquad \min_i n_i\ge C\ell ,
\]
with a sufficiently large fixed \(K\), the claim is
\[
 \eta=\mathbb E_{H_0}\,{\rm TV}
   \big(\mu_{LR\mid H_0},\mu_{L\mid H_0}\mu_{R\mid H_0}\big)
                     \le C n^3 e^{-cw}.                         \tag{2}
\]
All the constants below can change by fixed numerical
factors. The mean uses actual pins. Even very improbable
pin values are not removed from the final integral.

### 2. Reference and joint exceptional regions

The link \(r_e\) is obtained by parallel transport of
the preceding spatial link using temporal links at
its endpoints. Thus the reference holonomy \(r_p\)
is conjugate to the corresponding preceding spatial
plaquette. Under a change of gauge \(r_e,s_e,x_e\)
transform in the same two endpoint frames. In
particular the three diagnostics
\[
         |r_p-1|,\quad |r_e-s_e|,\quad |x_e-r_e|
\]
are invariant. Large values above any fixed positive
threshold imply a large original plaquette chord
in a fixed neighborhood. For the middle one at
least one adjacent temporal face has chord exceeding
half the threshold. For the last one use the
backward face directly.

For any \(k\) distinct specified original faces,
the probability that each chord exceeds \(a>0\)
is at most
\[
       \left[(e^\beta/c_4(\beta))e^{-\beta a^2/2}\right]^k .
                                                                    \tag{3}
\]
Here \(c_4\) is the Haar integral of the unnormalized
face weight \(e^{\beta{\rm ReTr}(U)/2}\).
Bound those normalized face weights on the event
and use CH (1) to delete them simultaneously.
The sphere cap of radius \(\beta^{-1/2}\) gives
\(e^\beta/c_4(\beta)\le C\beta^{3/2}\) for
\(\beta\ge1\). Thus for prescribed disjoint
neighborhoods of side \(O(\ell)\), a violation in
each of any one of the three diagnostics costs
at most \((C\ell^3 e^{-c\beta})^k\) after summing
witnesses, provided the enlarged neighborhoods
including their faces are disjoint. We will only
apply this to **one actual marginal at a time**.

### 3. Local reset, including holes left by earlier pins

Here and below a cell is small at threshold \(a\)
if all its \(|x_e-r_e|\le a\). For each fixed
\(a>0\) small, there are a finite radius \(J\)
and a threshold \(\epsilon>0\) such that the following
holds around a given free cell. Require
\(|r_p-1|,|r_e-s_e|\le\epsilon\) throughout
the radius \(J+2\) neighborhood and require all
already pinned cells there small at \(\epsilon\).
Then under (1), for any remaining conditions fixing
cells farther out, the probability that the given
cell is not small at \(a\) is at most
\(C_a e^{-c_a\beta}\). There is no requirement on
the pattern of pinned holes.

Indeed let \(D_j\) be the sum of squared deviations
from \(r\) over free links in the radius \(j\)
cube. In the event of interest \(D_0\ge a^2\).
For some \(0\le j<J\) one has
\(D_{j+1}-D_j\le \lambda D_j\), for any prescribed
small fixed \(\lambda>0\) if \(J\) is large enough.
Otherwise \(D_J\ge a^2(1+\lambda)^J\), contradicting
\(D_J\le12(2J+1)^3\).

Compare just the terms of \(H\) involving free
links in this radius \(j\) cube. Initially their
sum is at least \(D_j/2\). Replace all those links
by arbitrary points within chord \(\epsilon\)
of their references. The new sum is at most
\[
    C(J+2)^3\epsilon^2+C(D_{j+1}-D_j).
\]
For a spatial face use the reference chord plus
the four deviations and square. Each free exterior
link in those faces is in the next shell and has
bounded multiplicity. The temporal terms use the
forward mismatch bound. Choose \(\lambda\) first
so \(C\lambda\le1/8\), then \(J\), then \(\epsilon\)
so the first term is at most \(a^2/8\).
The decrease is at least \(a^2/4\).
At fixed outside of the replaced set the product
Haar mass of replacement balls has a positive
lower bound depending only on these constants.
Comparing the restricted integral to that mass
times its least Boltzmann weight proves the claim
after summing over \(j<J\). In particular the
argument uses no estimate conditional on the
success of a previous reset.

### 4. A massive chart and a local TV estimate

Take coordinates on the hemisphere about \(r_e\)
given by
\[
           x_e=(\sqrt{1-|z_e|^2},z_e)\,r_e .
\]
Use a closed product of small three-dimensional
cubes \([-b,b]^3\), in arbitrary orthonormal frames
of the imaginary quaternions. Require the neighboring
fixed links within the chart and the two reference
diagnostics small enough. Neighbors may also be
anywhere in cubes of the same sufficiently small size. The negative log density
\(V\) on any free product of these cubes satisfies
\[
                  c\beta I\le V''\le C\beta I                   \tag{4}
\]
for \(b\) small, thresholds sufficiently small and
\(\beta\) sufficiently large. Its Hessian has spatial
range one in cells.

In fact the backward term alone in these coordinates
is \(1-\sqrt{1-|z_e|^2}\), of Hessian at least identity.
The forward term has the same Hessian up to a uniformly
small change. For a spatial plaquette the Hessian
of \(|x_p-1|^2/2\) is the positive Gram of its first
derivatives plus terms of norm at most \(C|x_p-1|\)
from second derivatives. These are uniformly bounded
derivatives on a fixed smaller hemisphere, and the
reference face bound plus the link deviations make
the last factor small. The negative parts sum with
bounded incidence. The log Haar potential is
\(\tfrac12\log(1-|z_e|^2)\) up to a constant and
costs a bounded Hessian per link. This proves (4)
including principal submatrices after any pinning.
The boundary of the chart has flat coordinate faces.

The mass in (4) is in the conditional law with the
temporal links retained. No quotient direction is
removed from its proof. Under simultaneous gauge
changes the imaginary frames rotate at the base
vertices and may be transported with the pins.
All estimates are frame independent. We use the
cubes only as comparisons, and the final assertions
refer to the full group variables. Restricting tests
to gauge-invariant ones is permitted. We do not
assert a Hessian bound in coordinates on an orbit
space, or for a different posterior formed by
discarding relative frames of the exterior.

We detail the covariance estimate used on the cube.
For a smooth scalar function \(D\) whose gradient
is supported on a set of cells \(S\), let \(u\)
solve
\[
     (-\Delta+\nabla V\cdot\nabla)u=D-\mathbb E D
\]
with Neumann conditions and zero mean. At finite
dimension existence in the energy space follows by
minimizing the quadratic energy minus the centered
linear functional. The weight on the rectangle is
bounded above and below at this regulator, so ordinary
rectangle Poincaré gives coercivity. For completeness,
the weak equation also gives the unweighted Neumann
Laplacian with \(L^2\) right side
\(D-\mathbb E D-\nabla V\cdot\nabla u\), by testing
with the reciprocal weight times a test function.
The cosine expansion on the rectangle therefore
converges to \(u\) in \(H^2\), since squared frequencies
times the coefficients are square summable, including
mixed derivatives by the sine and cosine bases.

Put \(m_j=\exp(\alpha\,{\rm dist}(j,S))\) on scalar
coordinates using cell distance. Integration by
parts gives
\[
 \mathbb E\left[
     \sum_j m_j^2|\nabla\partial_j u|^2+
     \sum_{jk}m_j^2\partial_j u\,V''_{jk}\partial_k u
     \right]
      =\mathbb E\sum_j m_j^2\partial_j u\,\partial_j D .
\]
For cosine polynomials differentiate the generator
and integrate each derivative. The normal component
of the gradient vanishes at a face and tangential
components have zero normal derivative there. For
the passage to \(u\), integrate the derivative of
the generator back against \(m_j^2\partial_j u\)
first, with no boundary term in direction \(j\).
The generator converges in \(L^2\) and the other
factor in \(H^1\). Then use the equation and
integrate back. This avoids a boundary regularity
assumption at the corners.

In variables \(m_j\partial_j u\), the Hessian term
differs from the unweighted matrix by entries
\((m_j/m_k-1)V''_{jk}\). Both row and column sums
in absolute value of this difference are bounded
by \(C\beta(e^\alpha-1)\). Choose small fixed
\(\alpha>0\) and absorb using (4). Thus
\[
 |\operatorname{Cov}(f,D)|
   \le C\beta^{-1}e^{-\alpha\,{\rm dist}(T,S)}
         \|\nabla f\|_2\|\nabla D\|_2                           \tag{5}
\]
for smooth \(f\) supported on \(T\), using the energy
pairing with \(u\). Distances use the ambient graph,
also when holes are present.

**Local comparison with arbitrary distant data.**
Take a block \(T\) of sides \(\ell\) to \(2\ell\),
its \(\ell\)-neighborhood \(W'\), and its
\(3\ell\)-neighborhood \(W\). Suppose the reference
diagnostics throughout \(W\) are small, the two
versions have identical \(r_e,s_e\) there, and all
already pinned cells there are the same and small
in the two versions of (1). We can take the chart
frames identical in this window. Farther data can differ.
The marginal TV on the remaining variables of
\(T\) is at most
\[
 C\ell^3 e^{-c\beta}+ C\beta \ell^3 e^{-c\ell}
                                         \le e^{-c'\ell}.        \tag{6}
\]
Here and below take sufficiently large \(\beta\)
and fixed sufficiently large \(K\) in \(\ell\).
The thresholds are chosen in order. First fix
the chart size \(b\). Choose \(a>0\) so every
link of chord at most \(a\) about its reference
lies inside the cube and the good hemisphere.
Apply Section 3 at target \(a\), using its smaller
threshold for the already pinned cells and reference
diagnostics, reducing it further if needed in (4).
Denote this final threshold by \(\epsilon\).

The probability of any chart failure in \(W'\)
or its exterior one-cell shell is at most the first
term by Section 3. The reset neighborhoods fit in
\(W\). To compare, condition on the exterior of
\(W'\). Pay bad shells by their probability. For
a good shell restrict the free variables of \(W'\)
to their cubes, paying the conditional probability
of failure in \(W'\) which averages to at most
the same order. Move the unfixed shell coordinates
linearly in the chart to reference, retaining all
previously common pins. Along this interpolation the
derivative of the potential, ignoring constants, is
a smooth \(D\) supported on the inner boundary layer
with \(\|\nabla D\|_2\le C\beta\ell^{3/2}\) by
bounded incidence. For any bounded test of \(T\)
of modulus at most one the derivative of expectation
is minus its covariance with \(D\).
In this covariance replace the test by its conditional
expectation given the rest of \(W'\) at the current
parameter. This function depends only on the immediate
outer neighbors of \(T\). It is smooth there with
each derivative bounded by \(C\beta\), by differentiating
the conditional integral of a bounded function and
using the bounded number of incident terms per
neighbor. The gradient norm is at most
\(C\beta\ell^{3/2}\). The replacement preserves the
covariance because \(D\) is exterior to \(T\).
Apply (5) at distance at least \(\ell-O(1)\).
Both versions compare to the same reference law,
proving (6). No uniform estimate on chart failure
conditioned on a rare shell has been used.

### 5. Adaptive separation

Partition the torus along each axis into consecutive
intervals of length \(\ell\) to \(2\ell\), appending
remainders. Use periodic maximum grid distance
between the resulting blocks. Each action factor
meets blocks within distance one of each other.
Fix an integer \(r_0\), say 10, so that a block's
window \(W\) including all witness halos meets
only blocks at distance at most \(r_0\).

At fixed \(H_0\) sample two independent \(R\)
values from the true conditional marginal. Couple
the two completions conditioned on these respective
values. By convexity the expected disagreement
probability on \(L\) bounds (2), since the second
value gives the mixture over all \(R\). Both complete
marginals, after averaging, are the original Wilson
field including the given observations.

Initialize the explored region \(I\) as the full
\(r_0\)-neighborhood of blocks meeting \(R\). Its
interior need not be sampled. If either test set
is empty there is nothing to prove. Otherwise use these steps.

1. Stop with failure if \(I\) or its one-block
   outer band reaches a block meeting \(L\).
2. Pick the first unclassified block in that band
   in a fixed order. If there is none, stop with
   success. If its window \(W\) fails either
   reference test or contains a previously fixed
   original pin from \(H_0\) above threshold
   \(\epsilon\), declare an observed bad block,
   without sampling new cells.
3. Otherwise maximally couple the free block values
   from their two conditional marginals given the
   respective histories. Declare a bad block if
   unequal or if any new cell in either copy exceeds
   \(\epsilon\). Otherwise mark it common and small.
4. For any bad block add its entire
   \(r_0\)-neighborhood to \(I\). Repeat from step 1.

Every eligible query in step 3 satisfies (6).
A block outside \(I\) has a window avoiding the
initial \(R\) data and every earlier bad queried
block. All other revealed cells there are common
and small. The sets of revealed indices in the two
copies coincide. Conditional on a joint history
we use each law conditioned only on its own revealed
values. This adaptive operation preserves marginals:
at each move the expected conditional prediction
of any final bounded test in each copy is unchanged
by the tower property for that chosen index, even
if the choice uses the other copy's history.
One may always finish by sampling remaining conditional
laws, including on failure. On success the entire
outer band is equal in both fields, including all
fixed cells. Given that band the unexposed region
beyond it has identical conditional laws by the
range-one factorization. No unequal revealed pins
are outside \(I\). Sample this region identically.
This proves the claimed disagreement control.

For any \(k\) specified distinct blocks the probability
that all become bad is at most \(e^{-c\ell k}\).
For observed violations choose a separated subfamily
of at least a fixed fraction with disjoint enlarged
windows, by the bounded grid degree at fixed radius.
Use (3) for one witness per block after summing over
the \(O(\ell^3)\) choices and possible diagnostic
types. This gives \(e^{-c\beta k}\) for blocks
all required to have observed violations. For
excessive new values in a specified copy, the event
implies the corresponding witness occurs in that
copy's completed field. Its marginal is the original
Wilson law. Apply the same separated estimate.
Finally, for a set required to be eligible queries
with unequal draws, the bound is \(e^{-c'\ell k}\)
by (6). More explicitly, after each query multiply
the running indicator of no missed required failure
by \(e^{c'\ell}\) for each required block queried.
A required block queried ineligibly or without an
unequal draw kills the indicator. This is a
supermartingale and the event requires all \(k\)
queries. Blocks never queried do not count as
bad. For the union of causes assign each block
one of the four types, use Hölder with exponent
four for their intersection, and sum over at most
\(4^k\) assignments. Increase the lower gate on
\(\beta\) to absorb the exponential counting factor.

On failure there is a chain of distinct bad blocks
from the initial region to within fixed grid distance
of \(L\). Each new bad block was adjacent to the
initial region or at distance at most \(r_0+1\)
from an earlier bad block. Following predecessors
back gives the chain. For \(w\ge C\ell\) its length
is at least \(c w/\ell\), since each grid step
covers at most \(O(\ell)\) sites along each axis.
At length \(k\) at most \(n^3 C_0^k\) chains are
possible. Summing proves (2) with constants independent
of the number of original pins or the shape of
the pinned region.

### 6. Interacting repair and information cost

At the actual \(H_0\), write \(p=\mu_{LR\mid H_0}\),
\(q=\mu_{L\mid H_0}\mu_{R\mid H_0}\), and let
\(K(db\mid l,r)\) be the Wilson conditional law
in \(B\), including every face touching it. Draw the
two interiors independently and then draw the entire
buffer from \(K\). The proposal \(qK\) has TV from
\(pK\) exactly equal to \({\rm TV}(p,q)\). The
two directed KL divergences are likewise unchanged
by appending the same conditional kernel.

A direct bound on the information through the buffer
is
\[
 \mathbb E_{H_0}\big[{\rm KL}(p\Vert q)+
                         {\rm KL}(q\Vert p)\big]
                    \le 8\beta N_R\,\eta ,                       \tag{7}
\]
where \(N_R\) counts spatial faces using both \(R\)
and its complement, at most \(3n^3\). Indeed when
changing \(r\) only these factors can change the
conditional law of the other free variables.
The unnormalized log difference after dropping
constants has absolute value at most \(2\beta N_R\).
Normalization doubles the bound. Projection to
\(L\) and mixing the second \(r\) give
\(|\log(p/q)|\le4\beta N_R\). Integrate against
\(p-q\). This counts the information **remaining
between the interiors**. The buffer itself is
allowed to carry substantial information across
any sharp interface inside it.

For an exact two-copy update, use the involution
swapping the \(R\) interiors under \(p\otimes p\),
accept with probability the minimum of one and the
ratio of the swapped and original products of
\(p\)-densities, and redraw both buffers independently
from \(K\) given the resulting interiors. The common
minimum gives detailed balance on the interiors.
The output has exactly the two-copy conditional law
at stationarity. The mean rejection is at most
\(4\eta\), by comparison in TV with \(q\otimes q\)
which is invariant under the exchange. Both the
ratio and the conditional draws use integrated
Wilson weights. This is a mathematical kernel,
with no assertion about the cost of its evaluation.
CP's lower bound against independent sides of a
sharp cut still applies to the target. The new
outputs on either side of such a cut can share
the same interacting buffer variables.

### 7. A parallel score exposure estimate

Now take the actual CL scores on this slice, strictly
after the probe slice and one elementary step before
the next cut, as in CM and CN. In their notation
with \(M\) retained coordinates write
\[
 D_i(S)=\left\langle\mathbb E_{\cal M}
       {\rm Var}_{\cal M}(g_i(X)\mid O,X_{S^c})\right\rangle .
\]
Here \(S\) is a set of spatial cells. This is the
extension of CN's \(W_i\) with output links retained,
distinct from CN's paired quantity \(V_i(A)\). Then \(D_i({\rm all})=U_i\le E_i-E_{i+1}\).
It equals one half of the averaged squared change
in the score after an independent conditional redraw
of \(S\). The law given \(O\) is unchanged by the
CL mixture since the probe data are functions of
\(O\).

Suppose \(S=S_1\cup S_2\) with exclusive cell
sets separated by at least \(w\). If \(H_0\) fixes
\(O,X_{S^c}\), at each pin subtract the conditional
mean from a real bounded function \(f\) of the
slice to form \(f_0\). Let \(p_1,p_2\) be its
conditional projections onto the respective exclusive
sets. Then
\[
 \|p_1\|^2+\|p_2\|^2
        \le\|f_0\|^2+2\langle p_1,p_2\rangle
\]
by expanding \(\|f_0-p_1-p_2\|^2\). The product
expectation vanishes under independent exclusive
sets. Thus the last cross term including its factor
two is bounded by \(16\|f\|_\infty^2\) times the
conditional TV in (2). Subtracting the projection
norms from two copies of the variance yields
the overlapping variance inequality of CMV6a
in this geometry.

For \(f=g_i\) the uniform norm at fixed parameters
is at most \(e^{48\beta}\) by CL (1) and
\(g_i=(a_i-1)/(1+\theta(a_i-1))\), where
\(e^{-48\beta}\le a_i\le e^{48\beta}\).
Here parameters include the probe and history,
so they are held fixed when taking projections.
The TV to be paid is a function of \(H_0\)
alone, since the conditional Wilson specification
is common. For each coordinate, averaging the
mixture \({\cal M}\) first over the probe value
with density \(q_j\) and then over its history
restores the original full field. Integrating
\((1-\theta)d\theta\) costs \(1/2\). Consequently
\[
 D_i(S)\le D_i(S_1)+D_i(S_2)
               + C M n^3\exp(96\beta-cw).                       \tag{8}
\]
This estimate does not sample the pins from an
alternative Gibbs law or take a supremum over
the actual exterior.

For the full torus choose integer \(w\ge C\ell\)
and spatial sides at least \(32w\). Along each
axis divide the cycle into an even number of
consecutive intervals by taking the largest even
integer at most \(n_j/(4w)\) and making lengths
as equal as possible. They lie between \(4w\)
and \(8w\). Color intervals alternately and pad
each by \(w\) sites at both ends, periodically.
Take the union for each color. The two unions
cover the axis, their exclusive parts are at
least \(w\) apart, and distinct padded intervals
of one color are separated by at least \(2w\)
sites. Apply (8) first with the split by the
first axis, then on each child by the second
axis, and finally by the third axis. This yields
eight deterministic sets \(S_j\), each a union
of disjoint boxes of side at most \(10w\), and
\[
 \boxed{\displaystyle
  \frac{U_i-C M n^3\exp(96\beta-cw)}{8}
       \ \le\ \max_{1\le j\le8}D_i(S_j)
       \ \le\ U_i\ \le\ E_i-E_{i+1}.}                           \tag{9}
\]
Seven errors were absorbed into \(C\). No factor
touches two different boxes in the same set.
Their redraws are conditionally independent given
the common exterior. Equation (9) counts the joint
change of the score, avoiding any addition of
overlapping modes from different boxes. The maximum
is after averaging. No adaptive choice of a box
family from the current field is needed.

### 8. Physical scales and the remaining problem

Take the cutoff first at each fixed issued physical
period \(P_p\) with fixed positive spatial lengths,
then the same outer return. For example suppose
\(\beta\to\infty,\ \beta=O_p(\log n)\), and all
spatial sides are comparable at fixed \(p\). Use
\(w=\lceil(\log n)^2\rceil\). The mesh times \(w\)
tends to zero. Equation (2), both divergences
in (7) and the error in (9) vanish faster than
every inverse power of \(n\), since \(M\le3n^3\).
The same is true after summing over a polynomial
number of elementary steps. More generally the
error in (9) is controlled by its explicit exponent
if different mesh sequences are used. We have
not rederived a tuning from the native sources.

A sufficient input in place of CN (9) is the
following, still unproved. For fixed sufficiently
large \(D\), suppose \(d>3,\ c_D,\lambda_D>0\)
and, on steps of total physical duration at least
\(\lambda_D P\),
\[
       \max_j D_i(S_j)
         \ge c_D a_* E_i(E_i/P^3)^{1/d},
\]
where \(a_*\) is the elementary physical step,
\(P\) the issued period, and all coordinates are
retained. Require this for every sufficiently late
period and all sufficiently late cutoffs there.
By the right part of (9) and the inverse-power
argument in CN Section 6 this suffices for
\(J_D\le[d/(c_D\lambda_D)]^d P^{3-d}\).
The new left part ensures that on the stated
mesh regime parallel block exposure captures
a fraction of the fully conditioned **spatial**
variance up to negligible absolute error. It
does not lower bound that variance in terms of
the unconditioned score energy. The conditioning
on the other times can still explain much of the
score. For the reflected comparison fit the fixed
support and delays into \(D\) before the returns.
The signed CI input remains separate.

### Source checks

Displayed in the terminal from this worktree,
using the notes directory `N` and the indicated
note paths.

```sh
git merge-base --is-ancestor 836b195f1 HEAD
sed -n '27,51p' "$FCH"
sed -n '32,58p' "$N/YM-LEM8z-native-observed-collar.md"
sed -n '55,86p' "$N/YM-LEM8z-native-observed-collar.md" | cut -c1-200
head -36 "$N"/YM-LEM8k-*.md | cut -c1-260
sed -n '18,100p' "$N/YM-CMV6a-finite-window-bisection.md"
sed -n '23,64p' "$FCL"
sed -n '180,229p' "$FCN"
sed -n '30,80p' "$FCM"
sed -n '326,355p' "$FCN"
sed -n '350,391p' "$FCP"
```

## Not done / not checked

**GAP:** No lower bound of the displayed required
order for the actual score exposure. No comparison
to single-link updates inside the boxes, no claim
for temporal links integrated out of the pins,
no numerical sampler or continuum gap proof.

## Resume here

Audit Sections 3–5 first, particularly the common
small pins and the preservation of both full
marginals under the adaptive order. For a temporal
extension compare the input variance given just
the output to the variance after freezing the
remaining times. Keep the box width and mesh
error separate from that comparison.
