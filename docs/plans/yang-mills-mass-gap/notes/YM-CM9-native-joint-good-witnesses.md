# YM-CM9. Joint fine-curvature and observed-noise witnesses for a native good window

## Source identity and status

Use the literal public issued Run of R552al, CAL2
at 97d969b3f and R552ba at 2de472b3f for its paid
stage coefficients. The source pin is
c1bb5a5566b2bad9d593980d470439f815895317.
Assume the ordinary-law joint fine-curvature tail
of R552aw on this Run. CM3, CM4 and CM7 supply
the deterministic good-chart geometry. This note
adds joint control of the actual native stochastic
output noise and the fine curvature, with no
conditioning independence assumed for the posterior.

For any collection of fixed disjoint witness boxes
at one native step, the probability that every box
has some bad witness obeys an exponential bound in
the number of boxes provided their log volume
is small relative to the monitor. The good witness
event implies the actual relative product-chart
bounds throughout its specified read buffer,
including coarse curvature control. The probability
statement concerns the true forward law and its
averaged regular conditional replicas. It does
not supply a pointwise probability bound given
arbitrary revealed values, or a global all-good
macroscopic chart.

No model run, measurement or Lean replay. Pending
independent review, including the R552aw input.

## 1. Actual joint forward law with noise variables

Let \(U=Y_{k+1}\) be the preceding native field,
\(V=Y_k\) the coarse output,
\(L=a_k/a_{k+1}\), \(J=J(k+1)\), and
\(r=L(J+3)\). CM6/CAL2 use the same fixed physical
kernel penalty \(\varepsilon>0\). Put
\(\rho=\beta\varepsilon\), where \(\beta\)
is the actual preceding fitted scalar.

RG/Block.lean:31--48 gives the prediction
\(Q=Q(U,t)\) for the complete site and bond tags
\(t\), and their state-dependent likelihood
\(\ell_U(t)\). Its masses sum to one by lines
118--131. Lines 63--74,141--150,192--203 give the
normalized kernel and ordinary push. In the joint
history define
\[
                       \eta_e=V_eQ_e(U,t)^{-1}.
\]
Right invariance of probability Haar changes variables
from \(V\) to \(\eta\), for each \(U,t\), without a
Jacobian. Thus the joint law in \((U,t,\eta)\)
has exact product factorization
\[
    d\nu_{k+1}(U)\,\ell_U(t)
           \prod_{e\text{ coarse}}
          Z(\rho)^{-1}e^{-\rho|\eta_e-1|^2/2}\,dH(\eta_e).
                                                               \tag{1}
\]
Here SU(2) price is half the squared quaternion
chord, and \(dH\) is probability Haar. The observed
coarse field is reconstructed by \(V_e=\eta_eQ_e\).
The noise variables are therefore independent of
the entire preceding field and the selected tags,
and independent over coarse bonds, in the forward
law. In particular this argument applies even to
fallback tags and outside the good chart. Observing
\(V\) generally destroys this independence.

## 2. Quantitative noise tail and combination with fine curl

For a unit quaternion write its chord \(q=2\sin(\phi/2)\)
with \(\phi\in[0,\pi]\). Its Haar chord density is
\((2/\pi)q^2\sqrt{1-q^2/4}\) on \([0,2]\).
For \(0<y\le1\), the ball has volume at least
\(\sqrt3\,y^3/(3\pi)>y^3/6\).
When \(\rho\ge1\), integrate the density weight on
the ball of radius \(1/\sqrt\rho\) to get
\(Z(\rho)\ge e^{-1/2}\rho^{-3/2}/6\).
The unnormalized weight outside chord \(z\) is at
most \(e^{-\rho z^2/2}\). Thus
\[
 {\mathbb P}(|\eta_e-1|>z)
       \le q_\eta:=\min(1,6e^{1/2}\rho^{3/2}
                                            e^{-\rho z^2/2}).
                                                               \tag{2}
\]

Use \(b_i=\widehat\beta_i\),
\(P_i=\exp[(\log\log b_i)^2]\) and
\[
 z=\tfrac12\min_{i=k,k+1}\sqrt{P_i/b_i}.
\]
Since \(b_{k+1}/b_k\to1\) and \(P_{k+1}/P_k\to1\),
the threshold satisfies \(z\asymp\sqrt{P_k/b_k}\).
In particular \(z\) is strictly below both source
mask thresholds \(P_i/\sqrt{b_i}\). By the actual
coupling band, \(\rho z^2\ge c P_k\) eventually with
a fixed \(c>0\) depending on the kernel penalty.
The paid scalars satisfy \(\log\rho=O(\log b_k)\),
and \(\log b_k=o(P_k)\); hence \(q_\eta\le e^{-c' P_k}\).

For a fine site \(x\) write \(B_x\) for the event
that at least one incident plaquette has chord above
\(z\). R552aw (1)--(7) at level \(k+1\) gives, for
every deterministic finite set \(A\),
\[
                     \nu_{k+1}(B_A)\le e^{-\xi|A|},
 \qquad B_A=\bigcap_{x\in A}B_x,\qquad
                         \xi\ge P_k^{1-o(1)} .
\]
Its formula applies also at the displayed constant
fraction of its preferred threshold: only the
direct-term cost has a fixed multiplier change.
CAL2 supplies the paid inverse linear clipping
coefficient and stage growth required there. Use
fitting tori satisfying the R552aw reflection
margin at the fine level. Small tori outside that
condition are not covered by this consequence.

For a deterministic set \(E\) of distinct
coarse bonds let \(N_E=\bigcap_{e\in E}
\{|\eta_e-1|>z\}\). Equation (1) immediately gives
the mixed joint estimate
\[
   {\mathbb P}(B_A\cap N_E)
     \le e^{-\xi|A|}q_\eta^{|E|}
     \le e^{-\zeta(|A|+|E|)},\qquad
   \zeta=\min\{\xi,-\log q_\eta\}\ge P_k^{1-o(1)} .
                                                               \tag{3}
\]
The noise retained in a witness is the actual
random noise of the augmented history. The
event depends on the selected tag even when
\(V,U\) alone are observed; no new artificial
noise law is inserted. If all fine patches are
good the deterministic Min/Best prediction makes
the noise a function of \(U,V\) alone.

For the raised repair threshold
\(z_R=P_k^{3/4}/\sqrt{b_k}\) at a single actual
level, the same R552aw direct cost gives
\(\xi_R\ge P_k^{3/2-o(1)}\), since
\(z_R/(P_k/\sqrt{b_k})=P_k^{-1/4}<1\).
This strengthens the tail used in the finite-range
repair construction. Increasing a threshold
shrinks its bad-event set, and its chart-read
margin becomes larger than that resulting from
the smaller \(z\)-witness threshold.

## 3. Deterministic geometry of a good witness window

Specify a set of fine link blocks and every fine
plaquette that occurs in its spanning-tree comparison,
straight coarse root loops, and all local frame and
connector patches. Include also the entire retained
read sets required in CM7 and the local coarse axial
gauge boxes used in its Hessian comparison. Let
\(W_f\) be a set of fine sites including all these
plaquettes and \(W_e\) contain every corresponding
observed coarse bond. The witness event is
\[
  \mathcal G(W_f,W_e)
         =\bigcap_{x\in W_f}B_x^c
             \ \cap\ \bigcap_{e\in W_e}\{|\eta_e-1|\le z\}.
                                                               \tag{4}
\]
A deterministic enlargement is harmless for (3).
On (4), all the relevant fine plaquette chords
are at most \(z\), for any frame or predictor tag
selected by the source. Apply the canonical
within-block tree gauge with root gauge left
unchanged, so the observed coarse variables are
unchanged. The tree paths are monotone in every
coordinate by RG08/Line/Pine.lean and CM4.
Comparing an internal non-tree link to identity,
or a crossing link to its straight coarse root
path, uses a filling by at most \(13L^2\)
fine plaquettes. The CM3 (7) predictor estimate
valid for **every** tag gives
\(|Q_e-P^0_e|\le2568r^2 z\).
Since \(|V_e-Q_e|\le z\) on (4), the crossing
link deviates from its replica \(R(V)_e\) by at
most \((13L^2+2568r^2+1)z\). Thus the
logarithms satisfy \(|B_e|\le 5200r^2 z\), using
the small-chord conversion from CM7.

For a coarse elementary plaquette, the product
of its four straight coarse root paths is the
fine \(L\times L\) square. Its chord is at most
\(L^2z\) by telescoping a filling. Replacing
each root path by the observed coarse link loses
at most \((2568r^2+1)z\). Hence all specified
coarse plaquettes have chord bounded by
\[
                  \delta=(L^2+10272r^2+4)z
                                         \le10300 r^2 z .      \tag{5}
\]
This verifies the relative replica geometry
needed in CM7 on the chosen window, rather than
assuming separately the observed coarse
curvature. Additional reference-gauge boxes
can be enlarged in \(W_f,W_e\) before (4).
Since \(r=O((\log b_k)^2)\), the chart
radius and coarse bound are both
\(P_k^{1/2}(\log b_k)^{O(1)}/\sqrt{b_k}\).

When turning (4) into a product-chart
restriction, choose chart radius strictly
larger than the bound on the witnesses so that
the whole closed product ball remains below
the source masks and the raised repair threshold.
In that product chart the fine curvature bound
is \(\delta+4u\), not the original witness
threshold \(z\). The resulting strict margin
follows from the ratios of powers of \(P_k\);
it also holds for the CM7 polylogarithmic
local interpolation. The product chart contains
(4), but need not be a subset of (4). Here is
where the distinction between the witness
event and the convex integration domain is
necessary.

## 4. Local witness-box and cluster probability

For any deterministic witness pair \((W_f,W_e)\)
put \(n_w=|W_f|+|W_e|\). The actual augmented-law
probability of a bad witness box is at most
\(n_w e^{-\zeta}\) by (3). More generally, for
\(m\) deterministic boxes whose witness sets
are disjoint **separately** for fine sites and
coarse bonds, select one failing literal from
each box, sum over at most \(\prod_i n_{w,i}\)
choices, and apply (3) to the distinct selected
literals. This proves
\[
 \mathbb P\left(\bigcap_{i=1}^m\mathcal G_i^c\right)
            \le\prod_i n_{w,i}\,e^{-\zeta m}.                  \tag{6}
\]
No statistical independence between the box
events is used.

A useful overlapping version follows by forming
a graph of boxes with overlapping witness
regions and maximum vertex degree \(D_0\).
Every set of \(m\) bad boxes contains an
independent subfamily with at least
\(m/(D_0+1)\) members (greedy selection).
For a *specified* set of \(m\) boxes one can
choose a deterministic such subfamily before
checking the events. If \(n_w\le n_*\) and
\(p_*=n_*e^{-\zeta}<1\), then
\[
 \mathbb P(\text{all }m\text{ specified boxes bad})
                 \le p_*^{\lceil m/(D_0+1)\rceil}.             \tag{7}
\]
In particular, for tiles of side \(\ell\) with
fixed-order enlargements of that side and
centers at mutual distance comparable to
\(\ell\), \(D_0\) is a fixed geometric constant.
The read and witness margins must fit such an
enlargement. Taking
\(\log\ell=O(P_k^{1/3})\) gives
\(\log n_*=O(P_k^{1/3}+\log L)=o(\zeta)\).
For a bounded-degree tile adjacency graph,
the number of connected specified \(m\)-sets
through one tile is at most \(D_1^{2(m-1)}\)
for a fixed degree bound \(D_1\ge2\),
by a depth-first walk of a spanning tree.
Consequently their joint bad event has
probability at most \(e^{-c\zeta m}\)
for large \(k\), with \(c>0\) depending on
the fixed overlap degree. Neither the tile
count nor the actual box-event joint law
needs a product assumption. This is local
sparse-defect control at the native scale.

The finite-range trial repair's actual read
radius must be less than the chosen tile
enlargement. A physical box contains
exponentially many sites on the order of
\(e^{4s}\) with \(s=\log(1/a_k)\) of order
\(b_k\). In contrast \(\zeta=b_k^{o(1)}\).
Consequently a union bound using (3) cannot
make an entire fixed-physical-size region
all good. A sparse-defect or adaptive
local reveal construction is required
to use the local chart estimates at that
scale.

## 5. Conditioning and adaptive reveal

The previous statements hold for the
actual augmented forward law. Let
\(\mathcal H\) be any sigma-field obtained
by observing functions of that true augmented
state (possibly an adaptive finite reveal rule
with its observed transcript recorded). If
\(\widetilde X\) is an exact conditional
replica of the augmented state \(X\) given
\(\mathcal H\), then its unconditional law
is the original one, by the tower property.
For a deterministic witness event this gives
\[
 \mathbb E\,\mathbb P(B_A\cap N_E\mid\mathcal H)
     =\mathbb P(B_A\cap N_E)
     \le e^{-\zeta(|A|+|E|)}.                                  \tag{8}
\]
The same applies to a finite sequence of
replicas made by first revealing the actual
transcript and then sampling exact regular
conditionals. It remains valid if an
independent random schedule is adjoined to
the reveal transcript. Thus averaged escape
probabilities on a specified good window
can be paid directly under such a coupling;
a new posterior independence statement is
unnecessary.

There is an important restriction for
adaptive windows. If the candidate window
or a selected set of witnesses depends on
the transcript, (8) for each fixed event
does not by itself bound the probability
of its adaptive selection failing. A union
bound over a predetermined candidate
family or a controlled counting argument
is required. For example a reveal rule that
selects a failing tile whenever it can
find one would bias the selected tile's
law. Nor is (8) a statement of a uniform
bound conditional on every observed
transcript. Exact conditional replication
is essential. A comparison law obtained
by conditioning on a good event or
resampling from a different trial density
does not inherit (8) without an additional
controlled probability or relative entropy
comparison.

This supplies the joint curvature and output
noise inputs to a good-event reveal scheme
on the actual history. The transfer of (3)
or (6) to the repaired comparison law, and
control of adaptive failures on the full
physical window, remain separate. It does
not establish the physical averaged Wilson
estimate or mass gap.

## Review targets

Check the common Run and noise factorization
(1), including the exact normalized kernel
and state-dependent tag probabilities; the
Haar ball estimate and threshold direction
in (2)--(3); all-tag root and coarse
plaquette comparisons (4)--(5); the
overlap coloring and deterministic set
hypotheses in (6)--(7); and the law of
adaptive replicas in (8). No new experiment
is involved.
