# YM-R552cj. Thermal increments and the memory across an observed slice

## Result

A subexponential lower share in each low band characterizes
the half-period condition. Counts in every fixed band can
miss its failure. For the actual use in CI, a weaker
sufficient test is sublinear excess information of two
opposite slices. Even that cost may be bypassed by (6).
One Wilson input uses the transport of sums of six
staples under a sequential reveal. All these estimates
leave the single-slice sign open.

## Labels

**Conjectured** pending review. **Source-claims** for
CI `d191c48d4` Sections 4–5 and its native dependencies.
The entropy accounting builds on R296 (4), (5), (10)
and the lag entropies of R400. The new application
compares bounded reflected readings with the same
single-slice predictions on the issued ring. Examples
are transfer controls outside Wilson theory.

## Evidence

### 1. What is required for the actual thermal increment

Use positive transfer powers \(K_t\) after dividing by
the vacuum scalar as in CI. Write \(S(t)=\sum_i e^{-tE_i}\)
over nonzero transfer eigenvalues, \(E_i\ge0\), with
multiplicities. Use one issued period \(P\), spatial
torus, coupling and mesh. Changing the power in a
trace below does not define another physical family.
Take \(s=P/2\) when aligned, otherwise the aligned
floor, \(r=P-s\), and
\[
    D_s^{\rm th}=\log[S(s)/S(P)],\qquad
    \nu_s(i)=e^{-s E_i}/S(s).
\]
Here \(o(P)\) for a nonnegative quantity \(b\) means
\(\limsup_p\limsup_N b/P_p=0\) with cutoff \(N\)
first at each fixed issued period \(P_p\).
Use \(o(1)\) analogously. All fixed physical lengths
are set before these limits.

For every fixed \(e>0\), put \(w_s(e)=\nu_s\{E_i\le e\}\).
Then
\[
 \begin{split}
 D_s^{\rm th}=o(P)
 &\quad\Longleftrightarrow\quad
       -\log w_s(e)=o(P)\quad\text{for every fixed }e>0,\\
 e^{-re} w_s(e)&\le e^{-D_s^{\rm th}}
        =\mathbb E_{\nu_s}e^{-r E}\le w_s(e)+e^{-re}.             \tag{1}
 \end{split}
\]
For necessity, on sufficiently late periods and
subsequent sufficiently late cutoffs,
\(D_s^{\rm th}<re/2\), so \(w_s(e)\ge e^{-D_s^{\rm th}}/2\).
For sufficiency take the upper limit of
\((re-\log w_s(e))/P\) and then \(e\downarrow0\).
In particular a share tending to zero can suffice.
A small absolute count in the band does not pay this
relative estimate.

For an energy envelope, let \(N(v)\) count all levels
up to \(v\). One sufficient input is that for some
\(0<\theta<1\) and each fixed \(e>0\) one has
\[
 N(v)\le N(e)\exp[b_e+(1-\theta)s v]\quad(v\ge e),
                       \qquad b_e=o(P),\quad b_e\ge0 .           \tag{2}
\]
Indeed \(S(s)=\int_0^\infty s e^{-sv}N(v)\,dv\).
The part below \(e\) costs at most \(N(e)\) and the
rest at most \(N(e)e^{b_e-\theta s e}/\theta\).
Meanwhile \(S(P)\ge N(e)e^{-Pe}\). Divide and let
\(e\downarrow0\) after both returns. This uses a
bound on multiplicities **relative** to an infrared
packet that can itself grow exponentially. The
conclusion still holds with the critical slope
\(\theta=0\) if a nonnegative multiplier \(a_e(v)\)
on the right in (2) satisfies
\(\log(1+\int_e^\infty s a_e(v)\,dv)=o(P)\).
The same integral proves it directly.

The expression
\(2D_s^{\rm th}=H_{1/2}(\nu_P)-H_\infty(\nu_P)\)
at exact half period follows by summing square roots
and using the largest weight. It is the **difference**
of the two entropies. A small Shannon entropy at \(P\)
alone will fail in Section 5. R165 Section 4 and R167
bound costs per spatial lattice site in their stated
regimes. Their displayed physical tuning bounds allow
the total to diverge already at fixed physical size.
R471 explicitly needs a high-state comparison besides
a low count. None of these cited bounds gives (2)
at running coupling.

### 2. Information between two slices of the issued ring

Write \(X_t\) for the full spatial slice at time \(t\).
Use nats throughout. Define
\[
 I_s=I(X_0:X_s),\qquad
 J_D=I(X_{-D}:X_D\mid X_0),\qquad z=\log S(P).
\]
Here \(D>0\) is any fixed aligned physical duration
with \(2D<P\). For complementary \(s,r\) as above put
\(n_D=\lfloor s/D\rfloor+\lfloor r/D\rfloor-2\).
When both are at least \(D\),
\[
  n_D J_D\le I_s-z
       \le \log[S(s)/S(P)]+\log[S(r)/S(P)]
       \le 2D_s^{\rm th}.                                      \tag{3}
\]
This specializes the arc entropy accounts to
increments with fixed physical, possibly many-step,
lag. The left bound does not require an auxiliary
period.

For a self-contained verification, use the positive
unit vacuum \(\phi\) and the stationary transition
\(Q_d(x,y)=K_d(x,y)\phi(y)/\phi(x)\) relative to Haar.
Let \(L_t=\mathbb E\log K_t(X_0,X_t)\) on the original
ring, including \(X_P=X_0\).
Let \(A_l\) be the relative entropy of the ring arc
of slice variables from zero to \(l\), against the
Markov path with the **same actual initial law** and
the ground transition. Integrating the other arc
and telescoping the ground factors gives
\[
 A_l=L_{P-l}-L_P,\qquad
 I_s=z+A_s+A_r .                                                \tag{4}
\]
Indeed the likelihood of the arc is
\(K_{P-l}(X_l,X_0)\phi(X_0)/
(K_P(X_0,X_0)\phi(X_l))\). The logs of \(\phi\)
cancel by stationarity of the ring. The pair likelihood
is \(S(P)K_s K_r\) divided by the two \(K_P\)
diagonals. This proves (4) for all finite regulators.
The top eigenfunction is used only in the proof.
Compactness and strict positivity give finite logs
there. Separate orbit observations give the same
slice informations by independent gauge invariance.

By the kernel Gram inequality and stationarity,
\(L_{P-l}\le\mathbb E\log K_{P-l}(X_0,X_0)\).
Subtract \(L_P\) and apply Jensen using the actual
density \(K_P(x,x)/S(P)\) to bound \(A_l\) by
\(\log[S(P-l)/S(P)]\). This proves the upper bounds.

For the lower bound sample the arc at
\(0,D,\ldots,\lfloor l/D\rfloor D\). Dropping the
rest cannot increase relative entropy by conditional
Jensen. At each full step the entropy chain rule
charges the conditional divergence from \(Q_D\)
given the entire sampled history. By inserting the
actual one-step conditional law given just the last
slice in the log ratio, this equals a nonnegative
one-step divergence plus the information about the
next slice from the earlier history given the last
one. From the second step onward that information
is at least \(J_D\), by keeping only the immediately
preceding slice from the earlier history and translating
in the ring. Sum over both arcs. In particular,
\[
             I_s-z=o(P)\quad\text{or just}\quad I_s=o(P)
                  \quad\Longrightarrow\quad J_D=o(1)            \tag{5}
\]
for every fixed \(D\). The latter sufficient input
contains no vacuum term, entropy of a full heat
ensemble, or change of geometry.

### 3. Direct replacement in CI without its thermal premise

Use the exact \(w,f,d,L\) of CI Section 4. The future
word \(w\) has unit disk bound and support in \([0,L]\)
including all margins, and \(f(X_0)=\mathbb E[w\mid X_0]\).
For any fixed \(D\ge L+d\) and \(2D<P\),
\[
 \left|\mathbb E[(\Theta w)(\tau_d w)]-C_f(d)\right|
                    \le 2\sqrt{2J_D}.                           \tag{6}
\]
Given \(X_0\), the information between the two paths
\([-D,0]\) and \([0,D]\) equals \(J_D\).
Indeed given their three bounding slices the two
interiors factor by the ordinary Wilson action and
their laws depend only on their own endpoints.
Include temporal links in their crossing intervals.
The third arc runs from \(D\) to \(-D\), so its
integral weights the endpoints and no interior.
This also proves the assertion for arbitrary bounded
readings of both path interiors by data processing.

For two disk-valued readings of these paths, the
mean conditional covariance in absolute value is
at most \(\sqrt{2J_D}\) by the TV bound on a product
test, Pinsker and Jensen. For the constant in Pinsker,
collapse the conditional joint law and conditional
product to an event attaining TV. Conditional Jensen
bounds their divergence below by binary divergence,
whose second derivative in the first probability
is at least four. Hence twice squared TV is a
lower bound on divergence.

Apply this covariance estimate first across time zero
to replace \(\Theta w\) by \(\overline{f(X_0)}\).
Then use the same estimate across time \(d\), with
\(f(X_0)\) in the past, to replace \(\tau_d w\)
by \(f(X_d)\). This proves (6), including the
coincident case where the second error vanishes.
No change of measure is made in these two steps.

Thus for CI (8) one may replace CI (1) by
\(J_D=o(1)\) for each sufficiently large fixed
integer \(D\). For a fixed translated template
choose one \(D\) fitting all three delays, take
cutoff then the outer return, and only later
increase the translation. Retain CI (2), or its
two-layer spin restriction with paid error, and
all its native hypotheses. The same conditional
open exclusion \((0,-\log(q)/(2h))\) follows.
We do not infer CI's diagonal majorant condition
from small \(J_D\).

### 4. A sufficient Wilson estimate by revealing one plane

Here is a local input for (5) specific to ordinary
four-dimensional SU(2) Wilson weights. At fixed
regulator reveal the spatial links of \(X_0\)
in any deterministic order. At link \(e\), let
\(R_e\) be the already revealed links and let
\(Y=X_s\). With all sides at least three and
isotropic coupling \(\beta\), write \(V_e\) for
the sum of the six unit-quaternion staples, oriented
so the part of the log density involving the link
\(x_e\) is \(\beta x_e\cdot V_e\). A staple is the
product on the other three edges of an incident
plaquette, with the inversions needed for this
identity. In particular \(V_e\) does not read \(x_e\).
Use the actual equilibrium law for both conditional
distributions in
\[
 T_e=\mathbb E\,W_2^2\big(
     {\cal L}(V_e\mid R_e,Y),{\cal L}(V_e\mid R_e)\big).
\]
Here \({\cal L}\) in the arguments denotes probability
law and \(W_2\) uses Euclidean distance in the
four-dimensional staple ball. Then
\[
           I_s\le\frac{\beta^2}{2}\sum_{e\subset X_0}T_e.         \tag{7}
\]
It suffices that the right side be \(o(P)\).
There is no supremum over imposed spatial boundaries.
The observation \(R_e\) matters. Bare unconditional
one-link averages could vanish by gauge invariance.

Indeed conditional on all links except \(e\) its law
is the sphere density \(k_v(x)\propto e^{\beta x\cdot v}\)
at \(v=V_e\). Thus either conditional distribution
of \(x_e\) is a mixture of this same channel with
the corresponding staple law. These are posterior
staple laws under the original measure, including
the weight from integrating the link. The Hessian
of the log normalization in \(v\) is
\(\beta^2{\rm Cov}_{k_v}(x)\le\beta^2 I\).
Taylor's formula gives
\({\rm KL}(k_v\Vert k_{v'})\le\beta^2|v-v'|^2/2\).
Couple the two mixing measures and use the same
coupling as the latent law on both sides. Forgetting
the pair of latent vectors only decreases divergence.
Take the infimum over couplings, then the expectation.
The entropy chain rule over the reveal order proves
(7). The identical proof gives a direct bound for
\(J_D\) by revealing the links of \(X_D\) with
\(X_0\) always known and the extra observation
\(X_{-D}\). For that use the resulting sum must tend to
zero at each fixed \(D\).

**Strong-coupling normalization check.** In this
paragraph let \(m\) be the number of elementary
steps along the shorter arc to \(Y\), and
\(\gamma=18\beta<1\). Couple the conditional field
with \(R_e\) and \(Y\) fixed to the field with just
\(R_e\) fixed. Minimize the expected sum of chord
distances of all corresponding links, possible by
compactness at this regulator. At any link free
in both copies, optimal recoupling conditional on
the two exteriors bounds its mean chord distance
by the cost of any specified one-link coupling. To justify
recoupling one may use maximal coupling of the
two continuous densities via their common minimum,
followed by independent residual draws. The cost
is at most twice TV, hence at most \(\beta|v-v'|\)
by the divergence estimate. This change preserves
both marginals, so optimality gives the stated
distance bound without choosing a measurable
family of optimizers at the one-link step.

Quaternion multiplication and inversion preserve
chord distance in each argument. The difference
of staples is bounded by the sum of 18 partner
distances with multiplicity. Distance is zero at
the common fixed links, at most two at the extra
pins. Iterating the inequality through \(k\) neighbor
steps gives at most \(2\gamma^k\) at distance at
least \(k\) from the extra pins in the co-plaquette
link graph. Each step changes the base time by at
most one lattice unit. All partners of \(e\) have
distance at least \(m-1\). Since the staple difference
is also bounded by 12, this proves
\[
       T_e\le 432\,\gamma^{m-1}.
\]
This elementary check is deliberately loose. It
gives no bound at the running large coupling.
The conditional and unconditional channels in
(7) remain defined there.

### 5. Separating the requirements

All examples below are positive reversible semigroups
on finite spaces with uniform stationary law. For each
outer \(P\) their powers at fixed times are unchanged
by subdividing the mesh. Use aligned even periods for
these controls. The dimensions can vary with \(P\).

**Every fixed band can miss the problem.** Let
\(n=\lceil \exp(P^2/2+cP)\rceil\), \(c>0\), and
take \(K_t=\Pi+e^{-Pt}(I-\Pi)\) on \(n\) states,
with uniform redraw \(\Pi\). Every fixed energy
band from zero eventually contains just the vacuum.
The gap is \(P\), and
\[
 S(P)-1=(n-1)e^{-P^2}\to0,\qquad
 \log[S(P/2)/S(P)]=cP+o(1).
\]
Even the Shannon entropy of \(\nu_P\) tends to zero
by \(H(\nu_P)=\log S(P)+P^2(1-1/S(P))\).
This failure depends on the missing high-state
estimate. There is no soft excitation here. It shows that
the increment and a gap are logically separate
in general transfer families.

On this same example \(I_{P/2}\to0\). Put
\(v=e^{-P^2/2}\). The opposite pair is a mixture
of independent uniform states and identical uniform
states, with weight on equality
\[
         \alpha=\frac{2v(1-v)+nv^2}{1+(n-1)v^2}
\]
for the second component, by squaring the
half-period transition entries. Convexity gives
\(I_{P/2}\le\alpha\log n\to0\). Thus the direct
information criterion escapes a genuine obstruction
to the half-trace bound.

**A closing gap need not cost the increment.**
On \(n=\lceil e^{P^2}\rceil\) states take the
redraw semigroup with rate \(1/P^2\) instead.
The ratio in (1) costs at most \(1/(2P)\)
in log since all energies are at most \(1/P^2\).
Here \(\log S(P)\sim P^2\). In particular
sublinear absolute spectral entropy is excessive.

**Even linear opposite information can be harmless.**
Take \(\lfloor P\rfloor\) independent fair bits with
nonconstant eigenvalue \(e^{-t/P}\) at time \(t\).
The gap closes. The half increment is
\(\lfloor P\rfloor\log[(1+e^{-1/2})/(1+e^{-1})]\).
The antipodal information is linear in \(P\)
because each pair has a fixed nonzero correlation.
Nevertheless \(J_D=O_D(P^{-1})\). To check this,
condition at zero on one bit. The two endpoint
flip indicators at distances \(D\) in the two
directions have joint weights
\[
        u_i u_j\,K_{P-2D}(i,j),\qquad
        u_1=(1-e^{-D/P})/2,\quad u_0=1-u_1 ,
\]
up to normalization, using transition probabilities
on the two states. All four entries of the long
transition stay between fixed positive constants.
Each marginal flip probability is comparable to
\(u_1\). The double flip costs \(O(u_1^2)\).
The four differences from the product of the
marginals all have the same absolute value by
zero row and column sums, hence are \(O(u_1^2)\).
Dividing their squares by the corresponding
product masses and summing gives chi-squared
divergence \(O(u_1^2)\), which bounds KL by
\(\log x\le x-1\). Conditional information adds
over the bits. This proves the asserted estimate
at each fixed \(D\). There is no claim that these
abstract models implement a Wilson action.

### Source checks

The paper checks displayed the indicated sources
in the terminal using the program notes directory
`N` and the CI path `FCI`.

```sh
sed -n '75,100p;165,196p' "$FCI"
sed -n '49,86p;126,145p' "$N/YM-R296-pinned-tail.md"
sed -n '13,34p' "$N/YM-R400-cycle-slope.md"
sed -n '11,32p' "$N/YM-R471-bounded-infrared-rank.md"
sed -n '1,22p' "$N/YM-R167-spectral-count.md"
sed -n '76,98p' "$N"/YM-R165-*.md
sed -n '260,274p' "$N/YM-R552v-seam-response.md"
```

## Not done / not checked

**GAP:** no estimate of the required order in (2),
(5), (6) or (7) on the running Wilson family. No
proof of the signed CI input. No measurement, native
source rederivation or mass-gap claim.

## Resume here

Check conditional information on the two fixed paths
versus endpoint observations in (6). For (7), seek
a gauge-covariant reveal order or block transport
estimate controlling the sum after the cutoff return.
