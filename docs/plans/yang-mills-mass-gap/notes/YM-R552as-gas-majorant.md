# YM-R552as. A positive finite-range comparison for the signed forced gas

## Result

The November forced gas admits a local positive upper comparison
with a matching lower comparison when no flag component is too
large or has too small a short signed sum. The logarithmic error
per site in these comparisons is smaller than every mesh power.
Thus one remaining cost for R552ar is the pressure of forbidding
two explicit local events under the trial law. No uniform
lower bound on a signed activity is used.

## Labels

**Conjectured** for the paper bounds and reduction below.
**Source-claims** for the actual ordinary November history and
its budgets. The event cost, variance estimate and physical
conclusion are open.

## Evidence

### 1. Normalize the flag cost

Use the actual output density of R552ar at `2a5cb228d` with
the corrected ancestry R552apr. Write \(M\) for the torus site
count, \(s=\log(1/a_k)\), and \(q=\exp(E)G\) for the unnormalized
`Rep.eval` with exponent \(E\) and forced gas \(G\). Work at
\(k<N\). This gas is positive by the actual strictly positive
push. Individual activities may have either sign.

For fixed field let \(F\) be the flag sites, \(X_i\) the forced
supports, \(I_i\) their nonempty inventories, \(K_i\) their
values and \(c_i\) the cover number of \(X_i\) by radius \(B\)
balls with connected union. Use max-distance on the torus.
Discard zero values, so \(I_i=X_i\cap F\). Sum over disjoint
supports with inventories covering \(F\) exactly. From
`Conv.good`, `Valid.boundK` and `mass` there are bounds
\[
 |K_i|\le b_i,\qquad
 \sup_x\sum_{i:X_i\ni x} b_i e^{\kappa c_i}\le w_0\le1,          \tag{1}
\]
where \(w_0\) is `forcedAllowance` and \(\kappa\) is
`supportExponent`. By `deepExp` take a fixed
\(0<\kappa_0\le\min(1,\kappa)\) throughout. By the schedule,
\(B=\lceil(\log\widehat\beta_k)^2\rceil=O((1+\log(1+s))^2)\).
All estimates below hold for sufficiently large \(k\),
uniformly in the later cutoff and fitting tori.

Let \(h=2B+1\). A minimum cover gives
\(|X_i|\le h^4 c_i\) and \({\rm diam}(X_i)\le h c_i\).
Indeed centers with distance at most \(h\) form a connected
graph by connectedness of the union. Join the end points to
their covering centers and use a simple path.
For \(x\in F\) and \(I\subseteq F\) set
\[
 d_x=\frac{\kappa_0}{4|F\cap{\rm Ball}_{2B}(x)|},\qquad
 d(I)=\sum_{x\in I}d_x,\qquad k_i=e^{d(I_i)}K_i .
\]
Within each radius \(B\) ball the sum of \(d_x\) over flags
is at most \(\kappa_0/4\), so \(d(I_i)\le\kappa_0 c_i/4\).
The original gas equals \(e^{-d(F)}\) times the gas of the
\(k_i\)'s. For any prescribed remaining inventory and any
allowed sublist, the absolute sum of its exact covers in
these new weights is at most one. Induct on inventory size,
selecting a label covering the first remaining flag and
deleting incompatible labels. Its total weight is at most
one by (1), and the empty remainder contributes one. This
also justifies the absolute regroupings below on each finite
torus. The weights after extracting \(d\) can have extra
local reads. The field is held fixed throughout the regrouping.

### 2. The comparison and its two exceptions

Choose
\[
 L=\lceil(1+s)^3\rceil,\quad r=hL,\quad D=rL,\qquad
                       a=\exp(-\kappa_0 L/16).
\]
Here \(a\) is a floor, distinct from the mesh \(a_k\).
Call labels short for \(c_i\le L\) and long otherwise.
Join flags of separation at most \(4r\) into components \(C\).
Every short label belongs to one such component by its
nonempty inventory and diameter. Its support lies within
distance \(r\) of that component. Short labels belonging to
different components cannot conflict.

For each \(C\) of diameter at most \(D\), let \(g_C\) be its
signed exact cover sum with **only short** labels in weights
\(k_i\). The sum includes disjointness of all selected supports.
Define
\[
 m_C=
 \begin{cases}
 \max(a,|g_C|),&{\rm diam}(C)\le D,\\
 1,&{\rm diam}(C)>D ,
 \end{cases}
 \qquad
            G_* = e^{-d(F)}\prod_C m_C.                          \tag{2}
\]
Write \(\mathcal G\) for the event of no component of diameter
above \(D\) and no small component with \(|g_C|<a\).
The claimed bounds are
\[
 \begin{array}{ll}
          G\le e^{2Ma}G_* &\text{on every field},\\
          G\ge e^{-2Ma}G_* &\text{on }\mathcal G .
 \end{array}                                                     \tag{3}
\]

The logarithm of \(G_*\) is a sum of local real functions.
For each flag inspect its component out to distance \(D\)
from that flag, also inspecting neighbors an additional \(4r\)
away to detect an escaping path. If the component stays inside,
test its actual diameter, since two members of the inspected
ball can be farther than \(D\) apart. For a small component
assign each of its members \(\log(m_C)/|C|\), and for a
large one assign zero. Include \(-d_x\) at each flag.
The short labels read their supports and incident plaquette
flags by `UsesFinal.allReads`, with the additional radius
\(2B\) for the new weights. Thus a radius
\(D+4r+2B+4\) suffices per site, also for detecting membership
in either exceptional type. In particular the interaction
diameter is eventually below \(Hn\) of R552ar since \(n\)
is of order \(e^s\). The pointwise series are measurable by
absolute convergence. There is no smoothness assumption here.

### 3. Long labels touching many components

For a long label let \(T_i\) consist of all components within
distance \(r\) of \(X_i\), including every component meeting
its inventory. Then
\[
                      |T_i|\le 3 c_i/L .                         \tag{4}
\]
Choose one witnessing flag in each touched component, then
one point of \(X_i\) within \(r\) and a covering center within
\(B\) of that point. Distinct chosen flags have separation
greater than \(4r\). Hence distinct designated centers are
separated by more than \(2r-2B\ge r\). A doubled spanning
tree walk on the \(c_i\) centers has total length at most
\(2h(c_i-1)\). Visit the designated centers in first-visit
order to get \(|T_i|\le1+2c_i/L\le3c_i/L\).

For the upper bound regard only small components as resources.
For the lower bound we work on \(\mathcal G\), where they are
all small. Put \(S_i=X_i\sqcup\{C\in T_i:{\rm diam}(C)\le D\}\)
in the disjoint union of sites and small component names. Use
\[
 z_i=b_i e^{\kappa_0 c_i/4}a^{-|T_i|},\quad
              |S_i|\le(h^4+3)c_i .
\]
For every resource \(u\),
\[
             \sum_{i\ {\rm long}:u\in S_i}
                      z_i e^{2a|S_i|}\le a/4 .                  \tag{5}
\]
Indeed by (4) the inverse floor costs at most \(3\kappa_0 c_i/16\)
in the exponent. Eventually \(2a(h^4+3)\le\kappa_0/4\).
Thus (1) leaves at least \(\kappa_0 c_i/4\) in reserve.
For a site the sum is at most \(w_0 a^4\). For a component
sum that bound over the sites within \(r\) of it, at most
\((2D+2r+1)^4\) sites. This proves (5) by the polynomial
growth of \(D,r\) in \(1+s\), up to logarithms.

Fix a disjoint selection of long labels. In each component
sum over the short covers of the remaining flags avoiding
the selected supports. Only labels with \(C\in T_i\) can
affect this short sum. Its absolute value is at most one
by Section 1. For an untouched small component its value
is \(g_C\). Thus after division by \(\prod_C m_C\), the
absolute contribution of this long selection, including
its own weights, is at most \(\prod_i z_i\) over the selection.
For a large component the denominator is one regardless of
contacts. Summing over all long selections costs at most
\(\exp(\sum_i z_i)\le\exp(Ma/4)\) by (5) on sites, using
\(X_i\ne\varnothing\). This proves the upper half of (3).
It does not require the volume times the tail to be small.

### 4. Lower comparison despite cancellations

On \(\mathcal G\) divide the rescaled gas by \(\prod_C g_C\)
with its **sign**. This is well defined there. The result
is a sum over finite long-label subsets \(A\) of real weights
\(W(A)\). Use zero for intersecting long supports. Otherwise
use the product of selected long weights times, for each
touched component, the ratio of its remaining short sum to
\(g_C\). Then
\[
 W(\varnothing)=1,\qquad |W(A)|\le\prod_{i\in A} z_i.
\]
Moreover weights multiply across subfamilies with disjoint
resource unions. Indeed such subfamilies have disjoint supports
and cannot change the same short sum. This uses smallness of
all component diameters on \(\mathcal G\).

Here is a deletion proof of a lower bound with these precise
hypotheses. For each subset \(P\) of resources, let \(Z(P)\)
sum \(W(A)\) with \(S(A)=\bigcup_{i\in A} S_i\subseteq P\).
Call \(A\) connected if its graph of intersections of the
\(S_i\)'s is connected. For \(u\in P\) separate the unique
connected part covering \(u\), when present. Then
\[
 Z(P)=Z(P\setminus\{u\})+
 \sum_{\substack{A\ {\rm connected}\\ u\in S(A)\subseteq P}}
                       W(A) Z(P\setminus S(A)).                  \tag{6}
\]
The resources can be finite even with countably many labels.
All regroupings are dominated by the exponential bound above.

Inductively the ratio \(Z(P)/Z(P\setminus\{u\})\) lies in
\([1-a/4,1+a/4]\). The empty partition is one. Supposing
the assertion on smaller sets, telescoping the deletion of
the other resources of \(S(A)\) bounds the absolute quotient
of the last factor in (6) by \(e^{a|S(A)|}\), since
\(-\log(1-a/4)\le a\) for \(0<a\le1\). It suffices to bound
the sum over connected sets touching \(u\) with weights
\(\prod_{i\in A} z_i e^{a|S_i|}\) by \(a/4\).

For clarity define \(R_i^{(0)}=0\) and
\[
 R_i^{(j+1)}=z_i e^{a|S_i|}
       \exp\left(\sum_{l:S_l\cap S_i\ne\varnothing}R_l^{(j)}\right).
\]
By induction \(R_i^{(j)}\le z_i e^{2a|S_i|}\), since (5)
bounds the sum in the exponent by \(a|S_i|/4\).
The iterates count rooted trees to bounded depth with possible
repeated labels. In the exponential series every collection
of distinct child labels occurs in all orders, canceling the
factorial. Thus every spanning tree on a set of distinct labels
rooted at \(i\) is included at full weight once the depth fits.
Choose a root containing \(u\) and a spanning tree for each
connected set. Nonnegativity and (5) bound their total by
\(\sum_{i:u\in S_i}\lim_j R_i^{(j)}\le a/4\).
This completes the induction, including positivity of \(Z(P)\).

Delete all resources, at most \(2M\), to obtain
\(Z(P_{\rm all})\ge e^{-2Ma}\). Taking absolute values in
the original identity and using positivity of the actual gas
gives the lower half of (3). No assertion is made about the
sign of each separate short sum.

### 5. Include the regular exponent

For completeness truncate \(E\) itself to \(E_*\). Denote
the path width by \(\sigma\), row and higher budget by \(C_0\),
loop budget by \(\Lambda_0\), gate relaxation by \(b\),
regular allowance by \(\delta_0\), and the number of plaquette
axes per site by \(P\). Retain the vacuum scalar, direct term
and exact gates. Keep regular addresses with cover number
at most \(L\). Truncate row slots **before** squaring and atoms
by total length, both at
\(t=\lceil L(1+\sigma^{-1}+b)\rceil\).
Average the resulting path terms over the same signed channels.
Then
\[
 M^{-1}\|E-E_*\|_\infty\le
 \Delta=\delta_0 e^{-\kappa_0 L}
 +\left[|\beta|(4P C_0^2+24 C_0)+4\Lambda_0\right]e^{-L}.         \tag{7}
\]
Indeed the regular tail uses the empty derivative list in
`supBounds` on healthy supports, zero elsewhere, and `EBound`
per anchor. The row norms before and after truncation are
at most \(2C_0\), the discarded norm at most
\(2C_0 e^{-\sigma t}\). Take the difference of half squares.
Atom tails use \(2^j\) for \(j=2,3,4\) by `placed_bound`.
Only the cubic and quartic atom sums carry the scalar \(\beta\).

By `Fits.logCost` at \(k-1\), `deep` and `scale_succ`,
\(1+C_0+\sigma^{-1}+b\le e^{o(s)}\).
The fitted scalar is \(O(1+s)\) by `band`.
`loopCap` is at most \(e^{o(s)}\) by the monitor formula
and `thetaRange`. Hence \(\Delta=o(a_k^j)\) for all fixed
\(j>0\). The gate `kept` is automatic beyond radius
\(b\log(2/{\rm threshold})\) by the chord bound, and the
threshold is at least \(\widehat\beta_k^{-1/2}\).
Each retained path reads its walk and plaquette within the
length bound, plus any flag inspection layer. Each retained
regular address reads within radius \(hL\) of its anchor plus
the same layer. Signed channels preserve distances with at
most a fixed link orientation margin. The resulting interaction
diameter is \(e^{o(s)}\) or smaller, eventually below \(Hn\).

### 6. What remains in the pressure

Let \(\gamma\) be the probability law proportional to
\(q_*=\exp(E_*)G_*\). This is a strictly positive finite-range
trial density even on the exceptional fields. Put
\(b_*=\Delta+2a\). By (3) and (7),
\[
 q\le e^{Mb_*} q_* \text{ everywhere},\qquad
 q\ge e^{-Mb_*} q_* \text{ on }\mathcal G .
\]
The first inequality bounds the actual mean log ratio, the
second bounds the partition from below. Thus
\[
 M^{-1}{\rm KL}(\nu\Vert\gamma)
      \le 2b_* - M^{-1}\log\gamma(\mathcal G).                   \tag{8}
\]
If the last cost has ordered upper return \(o(a_k^j)\) for
each fixed \(j>0\), R552ar (5) pays its influence condition.
There is no requirement that \(\gamma(\mathcal G)\) approach
one as the period grows. The trial and actual laws are kept
distinct.

For one sufficient local condition, list the \(M\) events
\(A_x\) that a site is a flag in an exceptional component of
either kind. If for a fixed order
\(\gamma(A_x\mid\text{no previous event})\le u<1/2\)
at every site, the last cost in (8) is at most \(2u\) by
the chain rule. An unconditional one-site probability alone
does not give this calculation. A local sufficient version
is as follows. Give each event a neighborhood of at most
\(d_0\) other events. Assume conditioning on avoidance of
**any** subset outside the neighborhood and excluding the event
itself gives probability at most \(v<1/4\), with \(4d_0v\le1\).
Induct on the size of a conditioning set of other events.
First condition on the distant ones, then require the neighboring
ones to be absent. When neighbors occur in the set, the induction
hypothesis and a union bound give conditional probability at least
\(1-2d_0 v\) of their simultaneous absence. Hence the desired
probability is at most \(v/(1-2d_0v)\le2v\). When none occur,
use the assumption directly. Avoidance has positive probability
by the same induction. This gives cost at most \(4v\).
Finite interaction range by itself does not imply the required
bound after distant conditioning.

### 7. Source checks

`FAR` is the path to `YM-R552ar-window-entropy.md` in the
notes directory. These commands displayed the relevant lines.
`S` is the local November source, `V` its pin
`c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 2a5cb228d:$FAR |sed -n '136,152p'
git show 2a5cb228d:$FAR |sed -n '202,219p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Lattice/Support '46,76p'
so YM/Lattice/Scale '115,119p'
so YM/RG/Activities '26,56p'
so YM/RG/Activities '68,76p'
so YM/RG/Activities '77,85p'
so YM/RG/Activities '98,132p'
so YM/RG/Masks '33,43p'
so YM/RG/Masks '82,113p;141,151p'
so YM/RG/Masks '113,140p'
so YM/RG/Masks '151,164p'
so YM/RG/Masks '161,169p'
so YM/RG/History '70,77p;91,100p;164,174p;204,210p'
so YM/RG/History '122,146p'
so YM/RG/History '70,78p;102,110p'
so YM/RG/PathActions '19,49p;70,123p'
so YM/RG/PathActions '155,178p;193,232p'
```

## Not done / not checked

**GAP:** The native budgets alone have not supplied the trial
avoidance pressure or a variance estimate on the ordinary output
windows. Long-label control on the specified good fields does
not settle those costs. No measurements or continuum gap claim.

## Resume here

Audit (4)–(6), including the case of a long support conflicting
with a short label without sharing inventory. Check both signs
in (8). Try to bound the exceptional pressure by comparing the
trial integral locally with and without permitted flag components.
