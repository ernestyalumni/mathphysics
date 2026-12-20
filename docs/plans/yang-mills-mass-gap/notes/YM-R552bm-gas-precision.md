# YM-R552bm. Precision supplement for the signed-gas locality chain

## Result

This supplies the reflection alignment, complete local reads,
interface filling threshold and row-gate details requested
in R552azr. It fixes which parts of R552as are used by
R552ay–az. The pressure condition on the earlier trial law
is superseded. The fold and filling gates below
cover both repair thresholds. The posterior chart estimates
remain separate.

## Labels

**Conjectured** for the paper argument with the revisions here.
**Source-claims** for the issued history, positivity, path
budgets, signed inventory and exact representation as in
the cited notes. The independent review is R552azr, with
its conditional scope. This is a response by the author.

## Evidence

### 1. R552aw fold conditions

In R552aw `854927089` Section 2 require an **even** output
side \(L\ge64D\), \(D=\lceil4(J(k+1)+10)\rceil\), \(k<N\).
The issued side is a multiple of four by `Lattice/Scale`
`side_four` at line 69. Do not identify this \(L\) with the
label cutoff in R552ay. The embedding of site offsets
multiplies them by the step ratio modulo the next side
by `Lattice/Subdivision` 25–28. For the signed reversal
\(s\) in axis \(i\) start with \(v_k=(2b-1)e_i\).
Use \(v_{j+1}={\rm embed}_j(v_j)\) through **every** step.
The identity in `RG/History.BlockControl.symmetric` 111–116
holds with the input transformed by \((s,v_{j+1})\) and
the output by \((s,v_j)\). Haar is preserved by the
permutation and link inversions. Changing integration
variables at each level proves the reflected pullback
identity for bounded measurable tests. The gauge identity
117–119 works with the restricted gauge on embedded sites.
An incident plaquette event uses all incident orientations,
so reversal, conjugation and reanchoring preserve its rule.

With \(m=\prod_{j=k}^{N-1}L_j\) the ratio of fine to
output sides, \(m\) is odd. The fine offset
\(m(2b-1)=2[mb-(m-1)/2]-1\) is the link cut of
`Cells/Cut` 40–63, with opposite cut half a fine side
away. Their locations as half-integers are the embedded
coarse seams. For strict interior tests use
`Cells/Certificate` 21–22 and `Cells/Polar` 70–74.
The first requires \(0\le\beta_N\). By `RG/History`
227–228 the selected history starts at the bare fine law
and supplies `Conv` there. Its `band` (209) and
`Fits.delayed` (98) give
\(\beta_N\ge\widehat\beta_N/2>1/2\).
The shifted baseline matters even when the physical
width of the buffer tends to zero.

Here are details of R552ac `af787b0d0` (7) used in that
interior test. Include endpoints of every link, including
reversed positive bases. One output event starts within
two output units of its marked site. In the step from
\(j+1\) to \(j\) include both endpoint frame tags, their
probability reads and actual frames, the bond predictor
tag, its mass and prediction, and the final group noise.
Include all possible connector points, without fixing
a preferred frame or an observed branch.

* `RG/History` 79–82 and `RG/Patch` 44–49 give radius
  \((J(j+1)+3)L_j\) about each embedded endpoint. In
  `RG/Patch` 93–149 axial and via paths stay in this patch
  by the ordered coordinate legs of `Lattice/Box` 33–44.
  The minimum branch is determined by these reads, since
  the score for **every** candidate is determined and
  the minimizing frame is unique there by `Branches`
  175–179. Thus the choice function cannot carry information
  from an unused part of the cover. The other branch uses
  internal faces and links, eligibility and axial paths.
* `RG/Block` 27–46 adds straight segments of length \(L_j\)
  starting inside the first patch. In `RG/Patch` 151–173
  the entire connector determines all bond tests and
  choices, with uniqueness on the minimizing branch.
  Allowing the endpoint shift and positive-link convention,
  \((J(j+1)+6)a_j\) bounds the extra physical radius.
* `RG/Block` 42–67, 117–158 and `RG/History` 149–150
  give the normalized conditional construction. Integrate
  unused bond noise first and sum the corresponding
  predictor tags, then the unused site tags. Conditional
  on the input, site choices are independent, and given
  those choices bond choices and then noises use independent
  seeds. Repeat with fresh seeds. Within each half use the
  **joint** indicator. Its conditional average depends
  only on the included fine reads. Measurability also
  follows by integrating the measurable kernel. A function
  constant on omitted coordinates can be restricted by
  setting those coordinates to identity.

By `stepSlow`, `block_large` and the geometric series the
complete radius in output units is at most
\[
    2+\sum_{j\ge0}(J(k+1)+6+j)3^{-j}
             =2+\tfrac32(J(k+1)+6)+\tfrac34 < D .
\]
The first and last \(D\) layers discarded on each half
therefore separate reads and seeds strictly at both seams,
including for the reflected copies. This is the accounting
needed in (3) there. It imposes no disjointness of marks
in the same half.

### 2. The interface form of R552ax

For R552ax `920f4c2d9` Section 5 use the following statement
first. Mark any closed subdivision four-boxes for rebuilding.
Freeze every link belonging to any retained closed box.
Require chord at most \(z\) on **every elementary plaquette
in a shared subdivision face of a retained and a rebuilt
box**, including lower-dimensional shared faces. There
is no curvature assumption on other parts of retained
boxes. One can leave all frozen links unchanged and achieve
chord \(\le C z\) on every elementary plaquette in every
rebuilt box for \(0<z\le z_0\) below. Side lengths are
in \([q,2q]\) with \(q=\lceil z^{-1/2}\rceil\) and at
least three intervals in each periodic direction.

Indeed use only the subdivision faces incident to rebuilt
boxes. The faces already frozen form a subcomplex there.
A previously unassigned face has all prior assignments
on its boundary, since intersections are common faces.
On a one-face with unfixed interior links use identity.
In dimensions two through four the boundary plaquette
bound follows from the interface assumption or the preceding
fills. If a plaquette lies in a shared face it is included
even when that face is only two-dimensional. Thus the
argument in R552ax Sections 3–4 applies in order with no
additional layer of loss for neighboring boxes. For the
component application any shared plaquette violating the
interface bound would have all its vertices in the bad set.
Since the rebuilt box contains a selected bad site and
its diameter is at most \(2q\), those vertices belong to
the selected component at joining radius \(>10q\).
The retained box would then also have been selected.
This argument does not assume that all other bad components
can be dropped from the original field.

Here is one quantitative smallness convention. Use any
finite dimension-uniform \(M(K)\ge1\) from Section 3
there for the boundary link chord bound \(M(K)/q\)
when boundary plaquette chords are at most \(K/q^2\).
This constant needs no preliminary smallness of \(z\).
For instance, let \(E(B)\ge1\) be the maximum extension
constant of Section 2 there in dimensions one through
three at edge bound \(B/q\). Starting at \(B=1\), replace
\(B\) three times by
\(\max(B,6K+E(B+6K))\) for \(M(K)\).
The \(6K\) covers the ordered-path bound \(2jK\)
for \(j\le3\). The omitted point construction has such
finite \(E\) because the boundary dimension is at most
two and the unit quaternion target has dimension three.

Set \(K_1=4\). For \(d=2,3,4\) define successively
\[
 \begin{split}
 A_d&=2M(K_{d-1}),\\
 K_d&=K_{d-1}+15(K_{d-1}+8e A_d^2+2A_d)+8e(15 A_d)^2,\\
 q_0&=\left\lceil\max_{2\le d\le4}60 A_d\right\rceil,
               \qquad z_0=\min(1,q_0^{-2}),\qquad C=K_4 .
 \end{split}
\]
Here \(e=\exp(1)\). For \(z\le z_0\) we have
\(q\ge q_0\), \(q^{-2}\le z\le4q^{-2}\).
Principal boundary logs have norm at most \(A_d/q\)
by the chord-angle formula. Four exponentials give
remainder at most \(8e A_d^2/q^2\) since the sum of
the log norms is at most one. Thus boundary curls
cost \(K_{d-1}+8e A_d^2\) in units \(q^{-2}\).
Each interpolant in R552ax (2) has this same curl
bound or at most \(2A_d\) by the mixed-direction
difference. There are at most fifteen terms. Apply
the exponential remainder bound again with \(15 A_d\)
to obtain \(K_d/q^2\). This gives an explicit gate
in terms of the fixed extension constants, including
the final \(Cz<t\) requirement for use in R552ay,
which holds eventually since \(t/z=\sqrt P\).

Explicitly, in R552ay Section 2 require \(4hL>10q\)
with \(h=2B+1\ge1\) and label cutoff
\(L=\lceil\exp(P^{1/3})\rceil\). Put
\(b_0=\widehat\beta_k,\ P=\exp[(\log\log b_0)^2]\)
and \(t=P/\sqrt{b_0}\). At the original
\(z=\sqrt{P/b_0}\) a sufficient condition is
\[
 e^{P^{1/3}}>\tfrac52\big((b_0/P)^{1/4}+1\big).
\]
This is eventual since \(P^{1/3}/\log b_0\to\infty\).
For the raised repair threshold of R552ayr2 Section 1
and CMV7a use instead
\[
 z_R=P^{3/4}/\sqrt{b_0},\qquad
 q_R=\lceil b_0^{1/4}P^{-3/8}\rceil\le q .
\]
Require \(z_R\le z_0,\ Cz_R<t,\ 4hL>10q_R\), and
recompute the subdivision with \(q_R\). These hold
eventually under the same fitting conditions, since
\(P=b_0^{o(1)}\) and \(t/z_R=P^{1/4}\).
The complete fold geometry is independent of this
replacement. R552aw (1) has nondecreasing positive
term with the same subtractions when \(z\) increases
to \(z_R<t\). This change is for repair only. The
lower curvature threshold for failure witnesses and
the separate good-chart assumptions stay in force.

At dimension four the last controlled **frame** extension
is on a three-face. The interior interpolation extends
connection logs tangentially from the boundary. To undo
the boundary gauge one extends vertex values arbitrarily
inside and uses exact gauge invariance. There is no
continuous filling of an arbitrary \(S^3\)-valued frame
on the three-dimensional boundary and no assertion that
its class in \(\pi_3(S^3)\) vanishes.

### 3. R552ay and the earlier pressure proposal

For R552ay `0e861bb51` (1) the row switch uses exactly
`RG/PathActions.kept` 197–198. At anchor \(x\) the condition
on a face based at \(y\) is
\[
       {\rm chord}\le t\,\exp({\rm separation}(x,y)/b)
\]
with \(b>0\) the relaxation. The test is automatic at
separation at least \(b\log(2/t)\), since chord is at
most two. A changed bond affects only incident faces.
This gives the stated radius with the base offset, even
at a discontinuity of the switch. It supplies no estimate
on the row tail by itself. The remaining costs still
require the path and regular bounds used there.

R552as `4310c59b0` Section 6 is **superseded** in this
chain. Retain its inventory and resource deletion estimates
in Sections 3–4 with the regrouping and adjustments of
R552ay Section 3. In particular after repair retain the
original groups. For R552az `fb35168ba` use the lower
density \(Q_-=\exp(\Phi-B)\) and the actual-law mean
of \(B\), or the local recombination proof. Neither uses
a small pressure loss for the earlier trial-law event.
The pointwise signed-sum floor still requires the actual
last noise and the two repair comparisons. Magnitude
bounds on an abstract signed gas would not supply it.

### Checks

The local session used program note paths `F...`, source
checkout `S` and the following source pin. The review was
read separately by note ID R552azr.

```sh
git show 854927089:$FAW | sed -n '72,130p;184,255p'
git show 920f4c2d9:$FAX | sed -n '21,120p;150,221p'
git show 920f4c2d9:$FAX | sed -n '120,153p'
git show af787b0d0:$FAC | sed -n '224,257p'
git show 0e861bb51:$FAY | sed -n '49,92p'
git show 0e861bb51:$FAY | sed -n '90,122p;159,189p'
git show 4310c59b0:$FAS | sed -n '283,305p'
git show fb35168ba:$FAZ | sed -n '59,92p'
V=c1bb5a5566b2bad9d593980d470439f815895317
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/History '106,122p'
so YM/RG/History '87,95p;140,157p'
so YM/RG/History '71,83p'
so YM/RG/Patch '30,177p'
so YM/RG/Patch '175,195p'
so YM/RG/Block '27,75p'
so YM/RG/Block '117,160p'
so YM/Lattice/Box '24,53p'
so YM/Lattice/Scale '21,27p;48,51p;60p;69p'
so YM/RG/History '98p;209p;227,228p'
so YM/Lattice/Subdivision '7,9p;24,28p'
so YM/Cells/Cut '40,63p'
so YM/Cells/Certificate '18,26p'
so YM/Cells/Polar '66,74p'
so YM/RG/PathActions '184,205p'
```

## Not done / not checked

**GAP:** no physical variance conclusion. No new check of
all derivative bounds, complete source construction or
the separate raised-threshold chart estimates. No Lean
execution or measurement.

## Resume here

Read these conditions with R552aw–az and R552ba at their
existing pins. For a raised repair threshold, check the
chart upper radius and the distinct R552ayr2 corrections
before inferring that the entire regular window is below
that threshold.
