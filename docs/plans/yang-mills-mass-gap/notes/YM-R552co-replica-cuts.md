# YM-R552co. Odd replica signs and spatial cuts on a pinned Wilson slice

## Result

A two-copy swap comparison improves the spatial
exponent of CN from \(36\beta n^2\) to
\(16\beta n^2+8\beta n\), with a separate option
using fewer steps. Exact cut prices use products of
chords across the cut. An alternative bound charges
only one active component per odd mode. It has no
volume price if the score has sufficient weight on
small components. That weight remains open.

## Labels

**Conjectured** pending review. **Source-claims** for
CN `66889ec30` Sections 4–6 and the score experiments
of CL and CM. Here we only improve the comparison
of \(W_i(A)\) to \(U_i\) in CN (7). We make no
change to the temporal exterior comparison.

## Evidence

### 1. Exact conditional signs

Fix a CL history, probe, prior and the entire
exterior \(O\) of one spatial slice as in CN.
The input law \(\sigma\) given \(O\) has density
with respect to product probability Haar proportional
to
\[
 \exp\left(\beta\sum_p h_p(x)+\sum_e b_e\cdot x_e\right)
\]
where \(p\) ranges over spatial plaquettes,
\(h_p\) is the real half-trace, and the single-link
fields include both adjacent temporal layers.
Use a deterministic partition into \(q\le13\)
colors as in CM, with no two links of a color in
one spatial plaquette. Let
\[
 U={\rm Var}_\sigma(g),\qquad
 W(A)=\mathbb E_\sigma{\rm Var}_\sigma(g\mid x_{A^c}).
\]
Here \(g\) is the original score on the slice, or
any square integrable function there. Averaging
these quantities as in CN gives \(U_i,W_i(A)\).

Draw \(x,x'\) independently from this **same**
conditional law. For each link sort its two values
measurably, say lexicographically in real coordinates,
and retain the unordered data \(B\). Ties have
probability zero. A sign vector \(s\) assigns one
value to \(x(s)\) and the other to \(x(-s)\).
Given \(B\), the sign law is
\[
 \lambda_B(s)\propto\prod_p e^{\Phi_p(s)},\qquad
 \Phi_p(s)=\beta[h_p(x(s))+h_p(x(-s))].                         \tag{1}
\]
Indeed before weighting, Haar exchange symmetry gives
independent uniform assignments, and the single-link
terms cancel from the conditional law. The law of
\(B\) still depends on every pin. Each face potential
is even in its four signs together. Set
\(G(s)=g(x(s))-g(x(-s))\). This is odd under the
full flip, hence centered. For a color \(A\) define
\(D_A(G)=\mathbb E_{\lambda_B}{\rm Var}_{\lambda_B}
(G\mid s_{A^c})\). Then
\[
        \mathbb E_B\|G\|_{\lambda_B}^2=2U,\qquad
        \mathbb E_B D_A(G)\le2W(A).                             \tag{2}
\]
For the inequality, \(B,s_{A^c}\) reveal the two
outside configurations. Conditioning just on those
leaves the copies independent and their variances
add. Further conditioning can only lower mean
variance. The same inequality holds if extra random
marks are revealed with \(B\), provided the original
joint law is recovered on forgetting them.

### 2. Signed cut price and odd paths

For a set of links \(T\), let \(s^T\) flip those
signs. For each face set
\[
 \begin{split}
 d_e&=|x_e-x'_e|,\\
 b_p(T)&=\beta\min\left(4,
     \sum_{e\in p\cap T,\ f\in p\setminus T}d_e d_f\right).
 \end{split}
\]
One has the exact log ratio and upper bound
\[
 \log\frac{\lambda_B(s^T)}{\lambda_B(s)}
  =\sum_p[\Phi_p(s^T)-\Phi_p(s)]
              \le\sum_p b_p(T).                                \tag{3}
\]
Indeed the difference at one face, up to sign and
coupling, is a rectangular mixed difference of
\(h_p\) between the two assignments on the flipped
and unflipped sets. Telescope one changed link
at a time in each set. Each mixed term is a real
part of a quaternion product with the two link
differences inserted and all other factors unit.
Inversion on the sphere is conjugation, a linear
isometry on the ambient space. The term thus costs
at most \(d_e d_f\). Four is also a bound by the
range of the four half-traces. The sign of the
mixed difference is unrestricted.

Use a path of flips from \(s\) to \(-s\), updating
one group contained in a color at each step.
The prefix sets \(T_0,\ldots,T_L\) and their
colors \(A_k\) may depend on \(B\), but are fixed
before the signs. Take \(Q_k\) bounding the density
of \(s^{T_k}\) relative to \(\lambda_B\), for
instance the exponential of the last sum in (3)
or the maximum of the exact ratio. Then
\[
 \|G\|_{\lambda_B}\le
   \sum_{k=1}^L \sqrt{(Q_{k-1}+Q_k)D_{A_k}(G)/2}.                \tag{4}
\]
The telescoping difference equals \(2G(s)\).
At each step subtract the same conditional mean
given the complement of its color at the two
endpoints, bound the squared difference by twice
the sum of squared residuals, and use the two
density bounds. Apply the triangle inequality in
\(L^2\) and divide by two. This proof also works
on a single sign component, with any fixed other
signs, for functions odd on that component.

### 3. Two explicit sweeps

Let \(n\) be the largest spatial side, \(m\) the
number of spatial links. For the periodic spatial
box of CN the following both hold.
\[
 \begin{split}
 U_i &\le (2qn)^2 e^{20\beta n^2}\max_A W_i(A),\\
 U_i &\le [q(2n^2+n)]^2 e^{16\beta n^2+8\beta n}
                                              \max_A W_i(A).
                                                                    \tag{5}
 \end{split}
\]
One can still use CN's \(2m^2e^{36\beta n^2}\)
if smaller. To pass from (4) to (5), for a
deterministic schedule take the norm also over
\(B\) and the CN averaging measure. Use (2)
and the worst prefix price. Thus \(L\) steps
and log price at most \(b\) cost \(L^2e^b\).

Process layers perpendicular to direction 1
in cyclic order starting at zero. Within each
layer first flip the tangential links (directions
2 and 3) color by color, then the outgoing normal
links color by color. At most \(2qn\) steps
are needed. In a partially processed interior
layer, for each tangential link the preceding
normal face that contains it crosses until the
link is flipped, and the following normal face
crosses thereafter. This description applies
during the tangential stage because all incoming
normal links have been processed and all outgoing
ones are pending. During the normal stage only
the following side need be counted. Thus at most
\(2n^2\) normal faces there, plus at most \(2n^2\)
at the periodic seam. In the first and last layer
one can just count both adjacent sides, also at
most \(4n^2\) in total. Only the current layer
can have crossed tangential faces, at most \(n^2\).
This proves the first bound by (3).

For the second sweep, inside the tangential stage
process rows perpendicular to direction 2 in
cyclic order. At each row flip direction 3 first,
then outgoing direction 2, each group by color.
The preceding count in two dimensions gives at
most \(n\) crossed in-layer faces at the working
row plus \(n\) at its seam, or just both adjacent
sides for the first and last row. The normal face
count is unchanged. There are at most \(q(2n^2+n)\)
steps including the normal stages. This proves
the second bound.

### 4. Localizing the price to one odd component

For each face compute
\(\omega_p=\max_s\Phi_p(s)-\min_s\Phi_p(s)\)
from its four signs. It is at most \(4\beta\),
and also at most \(\max_T b_p(T)\) by (3) applied
to the individual face. For \(\omega_p>0\) split
\[
 e^{\Phi_p(s)}=a_p+[e^{\Phi_p(s)}-a_p],\qquad
                a_p=e^{\min\Phi_p-\omega_p}.
\]
Call the second choice active. For constant faces
keep only the inactive term. Conditional on \(B,s\)
choose the marks independently in proportion to
the two terms, so
\[
 \mathbb P(p\text{ active}\mid B,s)\le1-e^{-2\omega_p}.
\]
Given \(B\) and all marks, the law on signs has
only active factors. They are strictly positive
and each has log oscillation
\[
 \log\frac{e^{\omega_p}-e^{-\omega_p}}
               {1-e^{-\omega_p}}=\log(1+e^{\omega_p}).
\]
The subtraction below the minimum prevents zeros.
The inactive factors are constants in the signs.

Join links belonging to a common active plaquette.
Include isolated links as components. The marks
leave independent sign components with each law
invariant under its own total flip. Define
\(\widehat D_A\) as in (2) with marks observed too.
Decompose \(G=\sum_S G_S\) orthogonally by parity,
where \(S\) is the set of components on which
the term is odd. Indeed the commuting component
flips are unitary involutions, and the product
of their even or odd projections gives this
decomposition. Only odd cardinalities \(|S|\)
occur. The conditional expectation given the
complement of a color commutes with every flip
because each preserves the law and this sigma-field.
Thus the color variance forms add over these terms.

For each component \(C\) fix a schedule of \(L_C\)
color groups flipping exactly that component,
depending only on \(B\) and the marks. Let \(b_C\)
bound all its log prices for the **marked** law.
One may sum \(\log(1+e^{\omega_p})\) over crossed
active faces, or maximize the exact signed ratio
using their new potentials. Define
\[
 \gamma_C=\min(1,L_C^{-2}e^{-b_C}),\qquad
 \sum_A\widehat D_A(G)
       \ge \sum_{S}\left(\max_{C\in S}\gamma_C\right)
                                      \|G_S\|^2 .                \tag{6}
\]
For the proof choose one \(C\in S\) and telescope
\(G_S\) under just that component flip. For a
step one may subtract the conditional mean given
all signs outside the *global* color, since none
of them change. Inequality (4) bounds the squared
norm by \(L_C^2e^{b_C}\sum_A\widehat D_A(G_S)\).
Maximize the reciprocal and sum over \(S\).
The norms here are under the conditional marked
sign law. No product of costs over components
appears. Integrate (6) by (2), using its marked
version only after the conditional argument.

### 5. A score test without a global good event

Call a component cheap when \(\gamma_C\ge\gamma\)
for some deterministic \(0<\gamma\le1\). Let \(F\)
flip **all** other components simultaneously, leaving
the cheap ones unchanged. This is an involution at
fixed unordered pairs and marks. Write \(\mathbb E_*\)
for the original two copies and the conditional marks,
integrated also over the CN exterior, probe and history
weights. In this notation
\[
 \begin{split}
 \mathbb E_*|G|^2&=2U_i,\\
 \max_A W_i(A)&\ge
  \frac{\gamma}{q}\left(U_i-\frac18
                       \mathbb E_*|G-G\circ F|^2\right).          \tag{7}
 \end{split}
\]
Indeed the parity terms with *no* cheap odd component
are all odd under \(F\), since their total parity
is odd. Their mass is at most
\(\|(G-G\circ F)/2\|^2\). Keep the other terms
in (6) and apply (2). The new error in (7) is a
single marked swap under the actual law. There
is no need to certify that every component is
cheap. A fraction \(\epsilon\) of
\(\mathbb E_*|G|^2\) in the squared half-difference
loses at most that fraction in (7).

Here is one explicit local sufficient test. Choose
\(r\ge1\) integral and \(\omega_0>0\). Use at most
\(q\) steps per component, one per nonempty color
in it. A component with fewer than \(r\) active
faces, all of oscillation at most \(\omega_0\)
before marking, can be declared cheap at
\[
 \gamma=q^{-2}(1+e^{\omega_0})^{-(r-1)} .
\]
For this test one may use only these components
as cheap. For a fixed set \(K\) of links and
given unordered pairs, let \({\cal B}\) be the
event that some face at face-graph distance
at most \(r-1\) from a face incident on \(K\)
has \(\omega_p>\omega_0\). Faces are neighbors
if they share a link. Put
\[
 p_0=1-e^{-2\omega_0},\qquad
     b_K=\min(1,4|K|48^{r-1}p_0^r).
\]
On \({\cal B}^c\), conditional on the copies,
the probability of an expensive component touching
\(K\) is at most \(b_K\). A connected set of at
least \(r\) active faces touching \(K\) contains
a rooted connected subset of exactly \(r\)
there, all within the inspected neighborhood.
A smaller component is cheap. There are at most
four incident roots per link and at most 12
neighbors per face. A rooted ordered spanning tree
can be recorded by \(2(r-1)\) up or down steps and
one neighbor choice per new vertex, giving at most
\(48^{r-1}\) subsets per root. Given the copies the
marks are independent, so each subset costs at most
\(p_0^r\). This argument never assumes independent
unordered pairs at different links.

If \(g\) reads only \(K\) on the input slice, the
error term in (7) satisfies
\[
 \frac18\mathbb E_*|G-G\circ F|^2
     \le \frac12\mathbb E_*[|G|^2 1_{\cal B}]+b_K U_i .          \tag{8}
\]
The difference vanishes unless an expensive component
touches \(K\). This event is invariant under \(F\),
as is the marked sign law. Thus the expected squared
difference costs at most four times the expected
square on that event. Condition back on the copies
for the probability bound. One may choose \(K\)
using the fixed probe data and exterior, before
drawing the copies, taking a uniform size bound
in \(b_K\).

For a general score take a trial \(g_0\) supported
on \(K\) at the same pins, and define \(G_0\) and
\(U_{i,0}\) accordingly. The square root of the
left side in (8) for \(G\) is at most
\[
 \sqrt{\tfrac12\mathbb E_*[|G_0|^2 1_{\cal B}]+b_K U_{i,0}}
   +\sqrt{\tfrac12\mathbb E_*|G-G_0|^2}.
\]
This follows from the triangle inequality and the
orthogonal projection \((I-F^*)/2\) on odd functions,
where \(F^*\) denotes composition. The second
squared cost equals the averaged conditional variance
of \(g-g_0\). No assumption that the true CL score
is spatially local follows from the locality of
the original probe.

**An alternative for spatially extended scores.**
Let \(l_e(B)\) be the maximum over signs of
\(|G(s)-G(s^{\{e\}})|/2\), keeping the common
pins and unordered pairs. If \(C_e\) denotes the
component of link \(e\), write \(|C_e|\) for its
number of links. Then
\[
 \frac18\mathbb E_*|G-G\circ F|^2
 \le \frac12\mathbb E_*
        \sum_e l_e(B)^2 |C_e|\,1_{C_e\ {\rm expensive}}.          \tag{9}
\]
In the parity expansion, being odd under \(F\)
requires being odd on at least one expensive
component. Bound by the sum of these odd masses.
On a given component the half-difference under
its flip has absolute value at most the sum of
\(l_e(B)\) there, by changing signs one by one.
Cauchy–Schwarz proves (9). In particular for an
additive \(g=\sum_e g_e(x_e)\) the local quantity
is exactly \(|g_e(x_e)-g_e(x'_e)|\). No trial
support is required.

A deterministic bound given \(B,s\) for the
conditional mean of the component factor in (9)
is the sum
\[
 \sum_{\mathcal T}(1+3|\mathcal T|)
                 \prod_{p\in\mathcal T}(1-e^{-2\omega_p})
\]
over connected nonempty face sets incident on
\(e\) with at least \(r\) faces or a face of
oscillation greater than \(\omega_0\). Use the
cheap classification of (8). Indeed an expensive
component is generated by one such set of active
faces. The first contributes four links and each
additional face adds at most three. Only an upper
bound on the probability that all those faces
activate is needed. With every oscillation at
most \(\omega_0\) and \(48p_0<1\), the sum is
at most \(\sum_{k\ge r}4(1+3k)48^{k-1}p_0^k\).
This bound decays in \(r\) independently of box
size under the stated gate. Its use requires a
bound on the sum of local squared oscillations
relative to \(U_i\). The gate is not automatic
at running coupling.

### 6. Return scope

For a fixed \(\gamma\), if the half-difference in
(7) has squared weight at most \(2(1-\eta)U_i\)
for some \(\eta>0\), then
\(\max_A W_i(A)\ge\gamma\eta U_i/q\).
To use CN (9) one still needs the corresponding
lower bound on \(U_i\) in terms of \(E_i\), including
its physical time-step factor. The comparison with
\(L_i\) alone cannot supply that lower bound.
For the memory criterion require the estimates at
each sufficiently late issued period and all
sufficiently late cutoffs there, taking cutoff first
and then the same outer return. Fix the support and
all three delays before these limits. The separate
signed comparison is unchanged.

### Source checks

Displayed from the isolated worktree in the terminal
with the CN and CM paths in the variables below.

```sh
git merge-base --is-ancestor 66889ec30 HEAD
sed -n '180,252p;285,325p' "$FCN"
sed -n '193,241p;326,346p' "$FCN"
sed -n '49,85p;164,202p' "$FCM"
```

## Not done / not checked

**GAP:** Neither (5) nor the exact sign law proves
a uniform score fraction in (7). At large coupling
many faces may activate. There is no smallness
result for (8) in the running family and no temporal
or native gap conclusion. No measurements.

## Resume here

Test the actual score-weighted size of the components
in (9). Compare the local oscillation bound with
the exact odd parity weight of the component.
Determine whether spatially sparse perturbations
of a CL probe can be priced at the original pins.
