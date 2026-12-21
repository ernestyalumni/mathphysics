# YM-R552cy. A local conditional variance test for Wilson shell agreement

## Result

If a bounded reading predicts a distant shell after a common
patch is pinned, there is a bounded reading inside the buffer
with provably small summed single-link energy and substantial
conditional variance. A polynomial of local heat-bath updates
gives inverse **squared** distance in this test. The estimate
has no shell area factor. It gives a sufficient local weak
variance condition for the dense patch comparison of CX.
There is a fixed strong-coupling check. The needed estimate
at running coupling is open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for CX `f4f09b4f3` and for the optional DS2 strong-coupling
extension in Section 6. The projection method uses the
detectability lemma idea for products of local projections
and Chebyshev acceleration. The estimates below are derived
directly. DS2b Section 2 already treats separated sets in
its hereditary strong-coupling range. Here the intended
input is local, can have an additive defect, and need only
hold on specified bounded tests. As in R552bh Section 2,
keeping the support of the evolved reading inside a larger
region matters.

## Evidence

### 1. The conditional geometry

Use the ordinary periodic isotropic four-dimensional Wilson
law with all sectors, even sides at least four, and the
fundamental SU(2) half-trace normalization. Pin the actual
spatial links \(Z=Z_a\) of one CX patch at time zero.
Write \(C=\mathbb E[\,\cdot\mid Z]\). Unless a particular
pin is specified, all norms include the original distribution
of \(Z\). For each remaining positive link \(i\), let \(P_i\)
be conditional expectation given **every other link**. Set
\[
 {\cal E}(F)=\sum_{i\notin Z}\|(I-P_i)F\|_2^2,\qquad
             v(F)=\|(I-C)F\|_2^2.                               \tag{1}
\]
This energy has rate one per free link. No division by
volume is used. Even links far outside the patch remain in
the law. Only terms in the variable support of \(F\) can
contribute to (1).

The distance graph has the unpinned links as vertices, with
edges for membership in a common plaquette. Each vertex has
at most 18 neighbors. This graph **includes** the unobserved
part of the time-zero slice. For spatially nested shells use
a gap in their spatial footprints, including wrap distances.
A graph step moves the link midpoint by at most one mesh unit
in spatial maximum distance. In particular a spatial separation
of more than \(d\) mesh units implies graph distance above
\(d\) even through the unobserved time-zero links. Deleting
the entire slice when computing this distance could give a
false separation.

The conditional replacement at \(i\) has density proportional
to the exponential of the sum of the six incident plaquette
terms with coefficient \(\beta\), integrated in probability
Haar. Its read set consists of the neighbors and the incident
pinned links. Conditional kernels transform equivariantly
when all fields and pins are gauge transformed together.
Every \(P_i\) fixes functions of the pins and
\(CP_i=P_iC=C\). Thus an invariant test stays invariant,
and the predictions below use the same pinned frame on both
sides. No conditional law from a second torus is needed.

### 2. A short polynomial with a small local energy

Color a positive link by its direction and the parity of
the sum of its three transverse base coordinates. Opposite
parallel edges on a face have different parities, also across
a periodic seam. Within a color the projections commute by
conditional independence given the other colors and the
pins. Their product is the exact simultaneous conditional
update of that color. It increases variable support by at
most one graph step, since no same-color variable is read
by the other updates. Pinned support may always include all
of \(Z\).

Let \(K\) apply all eight color updates in a fixed order
and \(Q=K^*K\). Then \(0\le Q\le I\). The two middle
updates of the same color collapse, giving at most 15
layers per \(Q\). For every \(F\),
\[
             {\cal E}(QF)\le18^2(\|KF\|^2-\|QF\|^2).            \tag{2}
\]
Indeed order the individual final-sweep projections in
\(K^*\) chronologically, starting at \(KF\). Write \(b_j\)
for the norm of the change at step \(j\), so the sum of
their squares is exactly the norm-square drop. Just after
updating \(i\) its projection residual is zero. A later
nonneighbor cannot increase it by commutation. A later
neighbor can increase it by at most the norm of that step's
change since \(I-P_i\) is contractive. Square the sum of
these changes using at most 18 terms and sum in \(i\).
Each change is counted at most 18 times. The argument
uses the uncollapsed two sweeps for energy bookkeeping.

For integer \(l\ge1\) use
\[
 p_l(t)=l^{-2} U_{l-1}(\sqrt t)^2,\qquad
                   F_l=Q p_l(Q) f,                              \tag{3}
\]
where \(U_{l-1}(\cos u)=\sin(lu)/\sin u\) by continuity
at zero. The recurrence \(U_{j+1}=2xU_j-U_{j-1}\) with
\(U_0=1,U_1=2x\) gives a polynomial \(p_l\) of degree
\(l-1\) by parity. On \([0,1]\) it satisfies
\[
 p_l(1)=1,\qquad 0\le p_l\le1,\qquad
                    (1-t)p_l(t)^2\le l^{-2}.
\]
Use \(|\sin(lu)|\le l|\sin u|\) and
\((1-t)p_l(t)\le l^{-2}\).
Consequently \(CF_l=Cf\), \(v(F_l)\le v(f)\), and
\[
            {\cal E}(F_l)\le\frac{324}{l^2}v(f).                \tag{4}
\]
Apply (2) to \(p_l(Q)(I-C)f\). The norm-square difference
has multiplier \(t(1-t)p_l(t)^2\). The terminal \(Q\) in
(3) is included in the support budget.

Let \(f\) read free links in \(A\) and let \(g\) read free
links in \(B\), both also allowed to read the pins. If
\({\rm dist}(A,B)>15l\), then
\[
          {\rm supp}_{\rm free} F_l\subseteq A^{+15l},
           \qquad \langle g,F_l\rangle=\langle g,f\rangle .     \tag{5}
\]
Here \(A^{+r}\) is the closed graph neighborhood. For the
pairing, at each layer in any \(Q^j f,\ j\le l\), updates
outside current support fix the reading. Within that layer
only the projections touching current support need be applied,
by commutation. They all fix \(g\). Moving them through the
pairing removes this layer. Thus every such power pairs
identically, and the polynomial coefficients sum to one.
This is an exact identity of the original finite measure.

### 3. Bounded tests and a weak variance estimate

Assume \(Cf=0,\ |f|\le b\) with \(b>0\), and write
\[
 g=\mathbb E[f\mid Z,B],\qquad x=\|g\|_2,\qquad s=\|f\|_2.
\]
In particular \(Cg=0\) and \(|g|\le b\). Under (5), clip
\(F_l\) by metric projection onto the complex disk of
radius \(Jb\), \(J>0\), obtaining \(u\). Projection is
1-Lipschitz. Conditional variance is half a squared
difference between two independent conditional draws, so
\({\cal E}(u)\le{\cal E}(F_l)\). Also
\[
 \|F_l-u\|_1\le\frac{\|F_l\|_2^2}{4Jb}\le\frac{s^2}{4Jb}
\]
by \((r-Jb)_+\le r^2/(4Jb)\). Thus unconditionally,
\[
 x^2\le x\sqrt{v(u)}+\frac{s^2}{4J},\qquad
     \|u\|_\infty\le Jb,\qquad {\cal E}(u)\le324s^2/l^2.         \tag{6}
\]
This constructs a bounded low-energy witness whenever the
distant prediction is large. It neither applies an \(L^\infty\)
contraction to a signed polynomial nor assumes that clipping
preserves conditional centering. The latter is unnecessary
because \(Cg=0\).

The additional local hypothesis to test is
\[
        v(u)\le A_*{\cal E}(u)+\delta\|u\|_\infty^2              \tag{7}
\]
for this clipped field with its displayed support. A common
bound on all bounded invariant complex readings there suffices.
The variance is around the mean given \(Z\) only. A bound
around a mean given the whole exterior of the neighborhood
would require payment of the additional conditional variance.
An estimate at each pin with common \(A_*\) and an integrable
defect can be averaged, taking \(\delta\) to be its actual
pin mean. One may instead establish (7) directly in the
joint law. Equations (6)–(7) imply
\[
 x\le \frac{18\sqrt{A_*}}{l}s+Jb\sqrt\delta+
                  \frac{s}{2\sqrt J}.
\]
In particular, with \(J=\delta^{-1/3}\) for \(\delta>0\),
\[
           x\le \frac{18\sqrt{A_*}}{l}s+
                                \tfrac32 b\,\delta^{1/6}.         \tag{8}
\]
For zero defect use (7) for arbitrarily large clips or
directly on \(F_l\) when available. No cardinality of a
shell occurs. Conversely, if \(x\ge c>0\), then choosing
\(J=b^2/(2c^2)\) in (6) gives \(v(u)\ge c^2/4\).
Thus even a fixed positive prediction forces bounded
witnesses of energy \(O(l^{-2})\) in the buffer.

### 4. Applying the estimate on the original shells

For CX (4) use \(Z=Z_a\), \(f=Y_a-CY_a\),
\(b=4,\ s\le2\). Take \(B\) to be the free links of
the entire collar there. Its conditional mean is exactly
\(H_I(Z,B)-CY_a\) by the Wilson conditional ratio of CX.
Use an interior whose spatial buffer gives (5), with
all wrap margins included. Then \(x^2\) bounds
\(\|d_a\|^2\) in CX (3). Alternatively \(B=X\setminus Z\)
gives \(x^2=\|d_a\|^2\) directly when separated.

For two nested spatial shells of CX (5), use
\(f=H_j-CY_a\), \(A=S_j,\ B=S_{j+1}\). The tower
property for the **full exteriors**, followed by conditioning
on \(Z,S_{j+1}\), gives \(g=H_{j+1}-CY_a\).
The inequality becomes
\[
       \sqrt{v_{j+1}}\le\rho_j\sqrt{v_j}+6\delta_j^{1/6},
       \qquad \rho_j=18\sqrt{A_{*,j}}/l_j,                     \tag{9}
\]
where \(15l_j\) is strictly below the actual separation.
It suffices to have \(\rho_j\le\rho<1\) for the selected
pairs and vanishing defects for each fixed finite chain.
For example \(\rho=1/2\) needs
\(A_{*,j}\le l_j^2/1296\). Iteration gives
\(2\rho^{n-1}+6\sum_{j<n}\rho^{n-1-j}\delta_j^{1/6}\)
as an upper bound on the last standard deviation for
\(n\) shells. This proves the required smallness with
the shell count taken last. Large coefficients for the
first few shells can be bypassed by starting farther out.

### 5. Physical units and the limits

Write \(a_N\) for the fine mesh. For a fixed positive spatial
gap \(R\) between the free supports, including a safety
margin, one may take \(l=\lfloor R/(16a_N)\rfloor\)
eventually. The margin absorbs rounding. In particular,
at a fixed regulator the coefficient in (8) is exactly
\(18\sqrt{A_*}/l\). A sufficient asymptotic condition for
a single growing buffer is
\[
 \lim_{R\to\infty}\limsup_p\limsup_N
       \left(\frac{a_N^2 A_*(R,N,p)}{R^2}
                       +\delta(R,N,p)\right)=0 .                \tag{10}
\]
Use nonnegative constants. The cutoff is taken first at
each fixed issued period \(P_p\), then \(p\) increases on
the same family. Fits are eventual in \(p\) at each fixed
geometry. In particular bounded \(a_N^2 A_*\) uniformly
over the larger regions and vanishing defects suffice.
The inverse squared length rather than inverse volume is
the relevant normalization for (1).

For each template and \(k,m\) of CX, choose nested dense
patches successively leaving these margins around the
translated free supports. Require (10) simultaneously for
that finite list of readings, which can depend on the
regulator. Their pin sets also grow with the buffer. By
(8) and CX (2) the ordered absolute comparison error tends
to zero. Alternatively apply (9) at arbitrarily long
fixed chains, taking cutoff and period before increasing
their length. A common bound on the defects suffices if
its ordered upper return tends to zero in this last limit.
Both routes give CX's comparison of suprema in (8) there.
Even then neither a positive lower fraction nor the CI
sign has been deduced.

### 6. Fixed-coupling calibration in the actual Wilson law

Here are two ways to supply the variance input at fixed
strong coupling. They also give a direct check on the
normalization of the link sum in (1).

**Elementary range.** For \(0\le\beta<1/18\), at every
pin the full conditional law satisfies (7) with
\(A_*=(1-18\beta)^{-1},\ \delta=0\).
At a single updated link, changing one other link affects
at most one incident face and only if they are partners.
The change of log weight has range of length at most
\(4\beta\), since both normalized traces lie in \([-1,1]\).
Interpolate in the changed exponent. The derivative of
each event probability is a covariance bounded by \(\beta\)
by Cauchy–Schwarz and the variance bounds \(1/4,4\beta^2\).
Thus TV changes by at most \(\beta\).

At a pin with \(n>0\) free links, the uniform random
single-link update contracts the Hamming Lipschitz seminorm
by at least the factor of improvement
\((1-18\beta)/n\). Indeed starting with one discrepancy,
updating it deletes it, while the at most 18 partner
updates retain it and each add at most \(\beta\) in
expected Hamming distance by maximal coupling. Other
updates retain only the original discrepancy. Telescope
over single-coordinate changes. The operator is an average
of orthogonal projections and has spectrum in \([0,1]\).
For centered bounded functions the sup norm after \(j\)
iterations is bounded by the finite diameter times the
initial seminorm times \((1-(1-18\beta)/n)^j\).
Any spectral mass strictly above that base would violate
the bound on the \(L^2\) norm at large \(j\).
Density gives the spectral bound on the centered space.
Multiplying its Dirichlet form by \(n\) proves the claim.
For zero free links it is immediate. The same argument
works inside any plaquette with its exterior fixed, with
18 replaced by three.

**Using DS2.** At \(0\le\beta\le6/25\) the universal
hereditary coefficient of DS2 Section 4 and DS2b (1) gives
a stronger range. Use unit weights in the sum chordal
metric and \(\alpha=.995\). Take the \(M\) original
plaquettes, resampling the active links of the chosen
plaquette jointly, allowing empty updates. Six choices
erase a changed free link. For the remaining choices
the total extra transport cost is at most \(6\alpha\)
times the changed chord. Thus the random plaquette
operator has Lipschitz factor at most
\(1-6(1-\alpha)/M\), at every common pin. Use the
same spectral argument with Lipschitz functions dense
in the compact finite product space. This gives
\[
  6(1-\alpha)v(F)\le
     \sum_{\rm faces}\mathbb E{\rm Var}
           (F\mid\text{all but the active links of that face}).
\]
Apply the elementary bound with three partners in each
conditional law on the right. Each free link is counted
six times. Hence
\[
  A_*=\frac{1}{(1-\alpha)(1-3\beta)}\le\frac{5000}{7},
                  \qquad \delta=0.                              \tag{11}
\]
No periodic forest pattern or frozen gauge choice enters.
The larger DS2f threshold for W4F uses different hypotheses.

In this second range put \(l=972\). Then
\(18\sqrt{5000/7}/972<1/2\). With the global conditional
bound (11), the map \(f\mapsto Qp_l(Q)f\) itself contracts
the centered \(L^2\) norm by at least a factor two by (4).
Iterate \(j\) times when the free supports are farther than
\(14580j\) graph steps. The polynomial of degree at most
\(972j\) still preserves the pairing. Thus the conditional
angle for the two sets is at most \(2^{-j}\), including
after averaging over the actual common pins. Concretely,
center both readings given \(Z\) and bound their absolute
pairing by \(2^{-j}\) times their centered norms' product.
This is a coarse calibration. DS2b already supplies
strong-coupling screening via a different comparison.
The interest of (6)–(10) is that a full conditional
spectral gap is unnecessary for those implications.

### 7. A scale obstruction for a local Gaussian law

The exponent two cannot simply be removed from a general
local variance comparison. Consider the real Gaussian
chain on sites \(0,\ldots,8r\), with common pin
\(X_0=X_{8r}=Z\). For each \(Z\) take independent
standard normal increments conditioned to sum to zero,
starting at \(Z\). One may give \(Z\) any probability
law. The interior density is proportional to
\(\exp[-\sum_i (X_{i+1}-X_i)^2/2]\). This has nearest
neighbor conditional updates, two colors and degree two.
The proof of (2)–(8) applies with 18 replaced by two
and 15 by three.

Let \(f=\sin((X_{2r}-Z)/\sqrt r)\) and
\(g_0=\sin((X_{4r}-Z)/\sqrt r)\). Both are centered
given \(Z\). The covariance of pinned coordinates at
\(i,j\) is \(\min(i,j)-ij/(8r)\) by projection off the
constant increment. The two rescaled arguments have
variances \(3/2,2\) and covariance one. Hence
\[
    x\ge|\mathbb E f g_0|=e^{-7/4}\sinh(1)=c>0
\]
for prediction on \(Z,X_{4r}\), by the Gaussian
characteristic function and \(\|g_0\|_2\le1\).
Choose \(l=\lfloor r/2\rfloor\) for \(r\ge2\).
The free support of the witness from (6) stays strictly
inside the gap to \(4r\) on its right. Its conditional
variance is at least \(c^2/4\), norm bound \(1/(2c^2)\)
in sup norm and energy at most \(4/l^2\).
Thus a vanishing defect forces \(A_*\ge c^2 l^2/32\)
eventually even for these interior witnesses. This is a
control on the variance method in a different model.
It does not decide which witnesses occur under Wilson.

### Source checks

Read in the paper worktree

```sh
git merge-base --is-ancestor f4f09b4f3 HEAD
N=docs/plans/yang-mills-mass-gap/notes
sed -n '69,192p' "$N/YM-R552cx-patch-loss.md"
sed -n '54,138p' "$N"/YM-R552bh-*.md
sed -n '65,88p' "$N/YM-DS2-hereditary-su2-plaquettes.md"
sed -n '14,32p;63,70p' "$N/YM-DS2b-averaged-wilson-extension.md"
sed -n '29,44p' "$N/YM-DS2f-tangential-response.md"
```

## Not done / not checked

**GAP:** No running Wilson bound (7) with (10) or with
the contraction thresholds of (9). The uniform range in
(11) is a fixed strong-coupling result conditional on
DS2. No continuum sign, positive visibility, uniqueness
of vacuum, numerical test or formal verification.

## Resume here

Try to bound the energy of the explicit witness (6) from
below when its conditional variance stays positive, using
a fixed physical patch comparison. Any such comparison
must retain the dense central pins and use the summed
update normalization of (1).
