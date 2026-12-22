# YM-R552ck. What straight Wilson lines lose in the temporal memory test

## Result

A long straight product is close to Haar even given every
other link off the line. This controls the information cost
of a whole grid with an explicit volume factor. Under a
mesh gate the grid carries vanishing information about the
other slice, including in the test for conditional memory.
Refining the grid exactly leaves a sum of two-link transport
costs. The fine conditional law can be almost maximally far
from Haar on its fiber. The transport sum remains open.

## Labels

**Conjectured** pending review. **Source-claims** for the
return implication in CJ `4439c0b6d` Sections 2–3 and
the character convention in CH Section 1. This addresses
the conditional-law issue raised in YM-L1 E6, item 2,
for straight paths, with size restrictions for joint
closeness. It gives no uniform summability of influences
in arbitrarily large volumes at fixed path length.
All proofs below concern the ordinary untwisted SU(2)
Wilson measure with every sector included.

## Evidence

### 1. A uniform channel on a straight path

Use a four-dimensional periodic box with sides at least
three, nonnegative isotropic coupling \(\beta\), and
probability Haar on each positive link. Let \(H\) be the
ordered product of \(b\) consecutive, distinct links in a
coordinate direction. Allow the last endpoint to equal
the first. Put
\[
 x_b=e^{-b/(1+6\beta)},\qquad
 \delta_b=\frac{1+x_b}{(1-x_b)^3}-1 .
\]
Given **all** links outside this path, the density of
\(H\) relative to Haar satisfies
\[
                       |p_H-1|\le\delta_b.                      \tag{1}
\]
The same bound holds upon conditioning on any readings
of that exterior. In particular the other paths may be
adjacent, share vertices with this one or complete loops.

Indeed a plaquette contains no two path links. Conditional
on the exterior they are independent with quaternion
sphere densities \(k_v(u)=e^{u\cdot v}/c(|v|)\),
\(|v|\le6\beta\), by the six staples of CJ Section 4.
By the CH expansion, the Fourier matrix in twice-spin
\(i>0\) of such a link is unitary times
\(a_i(t)=I_{i+1}(t)/I_1(t)\), \(t=|v|\), zero for \(t=0\).
For \(t>0\) and integral \(j\ge1\), let
\(r_j=I_{j+1}(t)/I_j(t)\). By expanding the exponential
and integrating even powers by parts,
\[
 t^{-j}I_j(t)={\rm const}_j
 \int_{-1}^1 e^{tu}(1-u^2)^{j-1/2}\,du .
\]
Indeed consecutive even moments have ratio
\((2k+1)/(2k+2j+2)\) from order \(2k\) to \(2k+2\),
giving the Bessel series after division by factorials.
Log differentiation gives \(r_j\) by that same series.
Thus \(r_j\) is the tilted mean of \(u\) and \(r'_j>0\)
is its variance. Integrating the derivative of
\(e^{tu}(1-u^2)^{j+1/2}\) gives
\[
 1-r_j^2-(2j+1)r_j/t=r'_j>0,\qquad
 r_j< e^{-\operatorname{arsinh}((j+1/2)/t)}
       \le e^{-1/(1+t)} .
\]
Here \(\operatorname{arsinh} y\ge y/(1+y)\) for
\(y\ge0\) by differentiation. Multiply for \(j=1\)
through \(i\). Independence multiplies Fourier matrices
in order. Their operator norms for the path are at most
\(x_b^i\). Summing the absolute inversion bound
\(\sum_{i\ge1}(i+1)^2 x_b^i=\delta_b\) proves (1).
This also works if fixed quaternion factors are inserted
between the independent links.

### 2. What a whole physical grid pays

Let \(B\) be any list of \(M\) edge-disjoint such
products of lengths at least \(b\) in a slice \(X\).
The following applies equally to a spacetime list.
Let \(C,Y\) be readings of links outside the entire
list, with trivial \(C\) allowed. Write \(\lambda^M\)
for product Haar. For \(\delta_b<1\),
\[
 (1-\delta_b)^M\le
 \frac{d{\cal L}(B\mid C,Y)}{d\lambda^M}
 \le (1+\delta_b)^M,\qquad
              I(B:Y\mid C)\le M\delta_b^2.                       \tag{2}
\]
In fact reveal the paths successively. All preceding
observations are exterior readings at the current
path. The density chain proves the pointwise estimate
for conditional versions almost everywhere. For KL,
each conditional density has divergence from Haar
at most \(\int(p-1)^2\le\delta_b^2\) by
\(\log u\le u-1\). Sum by the chain rule. Subtracting
the mean divergence of \(B\mid C\) from the same Haar
reference gives exactly the information in (2).
This proof of the information bound also works without
\(\delta_b<1\). The mean conditional TV from product
Haar is at most \(\sqrt{M/2}\,\delta_b\).
A test of the grid after taking loop traces, gauge
quotients or randomized postprocessing independent
given \(B,C\) obeys the same information bound.

For CJ take either
\[
 (X,Y,C)=(X_D,X_{-D},X_0)
       \quad\text{or}\quad (X_0,X_s,\varnothing),               \tag{3}
\]
where \(P=P_p>2D\) is the issued physical period,
\(D>0\) is fixed and aligned and \(s\) is the aligned
floor of half the period. The two target informations
\(I(X:Y\mid C)\) are \(J_D\) and \(I_s\), respectively.
All logarithms are natural. At each fixed \(p\), take the
cutoff \(N\to\infty\) first, then \(p\to\infty\) along
the same return. Write \(o(1)\) for vanishing under
these ordered upper limits and \(o(P)\) for that
property after division by \(P\).

For example if \(n\) is the largest number of sites
on a side of the slice, \(M\le3n^3\). A sufficient
gate for the grid contribution to vanish already at
fixed \(p\) is
\[
           b/(1+6\beta)-(3/2)\log n\ \longrightarrow+\infty .
                                                                    \tag{4}
\]
For the uniform density ratio to tend to one, replace
\(3/2\) by \(3\). Both hold for fixed positive physical
line length, \(b\) proportional to \(n\) at fixed
physical box, if \(\beta=O_p(\log n)\). These are
explicit conditions on the mesh. For a bounded number
of products at each fixed \(p\) just
\(b/(1+6\beta)\to\infty\) suffices. No assertion of a
particular tuning follows from this argument.

A consequence of the chain rule is
\[
 0\le I(X:Y\mid C)- I(X:Y\mid B,C)\le M\delta_b^2 .               \tag{5}
\]
Thus the fine conditional problem can retain essentially
the *entire* cost. This remains true if all straight
rows are partitioned into long segments, much denser
than the usual coarse lattice. Keeping all their longer
concatenations adds nothing. The conclusion does not
extend to a general average over overlapping paths.

### 3. Exact refinement under a known product

Use a partition of all positive links of \(X\) into
straight segments as in (2). A sparse rectangular grid
with regular straight segments may be completed by
using the same cuts on the other parallel rows.
Alternatively partition each row of length \(m\ge b\)
into \(\lfloor m/b\rfloor\) nearly equal intervals,
all of length at least \(b\) and at most \(2b\).
Reveal \(B\), then recursively split one current
segment into two contiguous nonempty children until
the links are known. Choose the order and cuts
deterministically. A split reveals only the left
product \(U\). The parent \(H\) fixes the right
product \(U^{-1}H\). Denote all past readings including
\(C\) by \(R\). The past products carry exactly the
current partition products, since each ancestor is
their ordered concatenation.

Let \(a,d\) be the adjacent links at the split, and
write \(H=AadF\), \(U=Aa\) with \(A,F\) the remaining
products on the two sides. Given all other links and
\(H\), the density of \(U\) is \(k_W\), where \(W\)
is the coefficient of \(U\) in
\[
 \beta\big[(A^{-1}U)\cdot V_a+
                  (U^{-1}HF^{-1})\cdot V_d\big]= U\cdot W,
                     \qquad |W|\le12\beta .                     \tag{6}
\]
Here \(V\) is the unscaled six-staple vector. Neither
staple sum uses either pivot. Multiplication by fixed
unit quaternions and inversion act orthogonally, and
the Haar change \((a,d)\mapsto(U,H)\) has unit Jacobian.
No other prior reading constrains these pivots.
The two posterior laws of \(U\) given \(R,Y\) and
given \(R\) are therefore mixtures of this same tilt.
In particular the parent must enter \(W\). Freezing
just the right link instead would determine \(U\).

For a split \(j\) define
\[
 \begin{split}
  c(v,w)&=|v-w|^2\min\{1/2,4/\max(|v|,|w|)\},\\
  T_j&=\mathbb E\inf_{\pi}\int c(v,w)\,d\pi(v,w),
 \end{split}
\]
using \(c(0,0)=0\). Couple the posterior laws of
\(W\mid R,Y\) and \(W\mid R\) under the actual ring.
Conditional on the readings these are laws on a compact
ball, and the infimum is measurable, for example by
finite nets and uniform continuity of \(c\). This
cost is at most half the usual squared Euclidean
transport cost in the scaled variables.

To bound \({\rm KL}(k_v\Vert k_w)\), the log partition
function has gradient of norm at most one and Hessian
equal to the covariance of a unit quaternion, bounded
by identity. Its Hessian trace at radius \(t>0\) is
\(1-r_1(t)^2\). For a sharper operator estimate the
radial eigenvalue is \(r'_1(t)\) and each tangential
one is \(r_1(t)/t\). The ratio \(I_2(t)/(t I_1(t))\)
decreases because in the positive series in \(t^2\)
after canceling the common power, its coefficient ratios
are \(1/[2(k+2)]\) at order \(k\). Differentiation in
\(\log(t^2)\) gives their nonpositive covariance with
\(k\) under the normalized denominator weights.
Thus \(r'_1(t)\le r_1(t)/t\le1/t\).

Put \(m_*=\max(|v|,|w|)>0\). If
\(|v-w|\le m_*/2\), the segment has radii at least
\(m_*/2\). Taylor's integral remainder bounds divergence
by \(|v-w|^2/m_*\). Otherwise the Lipschitz bound on
the log partition function and its gradient norm
give \(2|v-w|\le4|v-w|^2/m_*\). The global Hessian
bound always gives \(|v-w|^2/2\). This proves the cost
bound in both directions. Coupling the mixtures as in
CJ (7), then forgetting the latent pair, gives
\(I(U:Y\mid R)\le T_j\).

Two further reductions are free.

* If the split vertex is absent as an endpoint of
  every current product, the split costs zero.
  An independent gauge rotation there leaves every
  conditioning variable fixed and rotates \(U\) on
  the right by arbitrary group elements. Both laws
  are Haar. Use full unquotiented slice links in (3).
* If each child length is at least \(l\) with
  \(\delta_l<1\), use
  \(B_j=\big[(1+\delta_l)^2/(1-\delta_l)-1\big]^2\)
  as another upper bound. Before conditioning on the
  parent, given all outside links the two products
  are independent with densities \(p_1,p_2\).
  After conditioning, the density of \(U\) is
  \(p_1(U)p_2(U^{-1}H)/(p_1*p_2)(H)\). All three
  densities lie in \(1\pm\delta_l\) by (1), also for
  the longer parent. The upper deviation used in
  \(B_j\) dominates the lower deviation by direct
  subtraction. Mix over the exterior and compare
  to Haar as in (2). Set \(B_j=+\infty\) if this
  estimate is unavailable.

Summing the entropy chain with the first kind of split
omitted gives the sufficient estimate
\[
         I(X:Y\mid C)\le M\delta_b^2+
                       \sum_{j}'\min(T_j,B_j).                   \tag{7}
\]
Only splits below a logarithmic length threshold need
transport if (4) holds also for that threshold, since
there are at most \(3n^3\) splits. For the first use
in (3) it suffices to pay \(o(1)\) in (7) for each
sufficiently large fixed \(D\). For the second use
\(o(P)\) suffices by CJ (3), since \(n_D/P\to1/D\)
and \(\log S(P)\ge0\). The first route can work
without a small antipodal information bound.
CJ (6) then pays the reflected reading error for
each fixed support and delay fitting inside \(D\).
The signed single-slice comparison in CI remains
a separate premise. No limit with \(D\) growing
simultaneously with the regulator is used.

### 4. A real Wilson obstruction to using the Haar fiber

Let \(\nu_B\) be the conditional law of the fine
slice under independent Haar links given its straight
partition products. Let \(\mu_{B,C}\) be the actual
conditional law of that slice in (3). Take all
segments of length at least two. On spatial sides
\(n_1,n_2,n_3\ge3\) set \(K=\prod_i\lfloor n_i/3\rfloor\).
Uniformly over these boxes and partitions, as
\(\beta\to\infty\),
\[
 \begin{split}
 \mathbb E\,{\rm TV}(\mu_{B,C},\nu_B)&\longrightarrow1,\\
 \mathbb E\,{\rm KL}(\mu_{B,C}\Vert\nu_B)
              &\ge K(3/4-o(1))\log\beta.                        \tag{8}
 \end{split}
\]
Here the average is over the actual pins. This statement
uses weak bare coupling alone. It can coexist with
uniform joint closeness of the coarse law to Haar.

First, at any elementary plaquette let
\(h=1-\operatorname{ReTr}(U_p)/2\). Then
\(\mathbb E h\le O((1+\log\beta)/\beta)\) for
\(\beta\ge2\), uniformly. To verify, use
\(Z=\int e^{-\beta\sum_p h_p}\) with normalized Haar.
Jensen under the Wilson law gives
\(\beta\mathbb E\sum h_p\le-\log Z\).
Restrict all links to chord distance \(\beta^{-1/2}\)
from identity. Each costs probability at least
\(c_0\beta^{-3/2}\) by sphere volume, and on this
event \(h_p\le8/\beta\) by the triangle inequality
and the chord square identity. There are four links
and six faces per spacetime site. Translation
invariance within each orientation and nonnegativity
give the asserted bound for every orientation,
without requiring equal temporal and spatial lengths.

Choose spatial \(12\)-plaquettes based at triples
of multiples of three with each coordinate
\(3j_i,\ 0\le j_i<\lfloor n_i/3\rfloor\).
They share no links and on any straight row the
used links are separated by at least three base
steps, also across the seam. Every segment thus
has a spare link. Under \(\nu_B\) all selected links
are jointly independent Haar, because integrating
one spare per segment solves its product constraint
with Haar Jacobian one. Consequently these \(K\)
plaquette products have independent Haar laws.

For one such face the event \(h\le\beta^{-1/2}\)
has actual probability \(1-O((1+\log\beta)/\sqrt\beta)\)
or larger by Markov, and Haar probability
\(q=O(\beta^{-3/4})\) by the sphere cap volume.
Averaging the difference of these probabilities
proves the TV limit. For KL project to all \(K\)
indicators and use the product Bernoulli reference.
The chain rule and convexity bound the cost below
by the sum of individual marginal divergences even
after averaging over pins. At marginal success
probability \(p\) each is at least
\(p\log(1/q)-\log2\). This proves (8).

The discrepancy in (8) measures local structure.
It gives **no lower bound** on the information
about \(Y\). Both posteriors could share the same
structure. In particular (8) rules out a small TV
replacement by this Haar fiber. It does not rule
out a variance bound, transport between the two
actual posteriors, or a different coarse map.

### Source checks

Displayed in the terminal from this worktree, using
`N` for the notes directory and `FCJ` and `FCH` for
the CJ and CH notes.

```sh
git merge-base --is-ancestor 4439c0b6d HEAD
sed -n '27,43p' "$FCH"
sed -n '126,130p' "$N/YM-L1-block-variable-laws.md"
sed -n '106,117p;206,216p;236,247p' "$FCJ"
```

## Not done / not checked

**GAP:** no required decay of the remaining sum in
(7) at running coupling. No proof that a specific
issued family meets (4), no signed comparison,
no measurement or continuum mass-gap conclusion.

## Resume here

Compare the two actual posterior mixtures at the
short splits after exact angular integration. Bound
the output entropy with a controlled spin tail so
that a change only in an isotropic radial mixture
costs zero. Check the cost summed over all split
locations before either return.
