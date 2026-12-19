# YM-R552aj. Bounded local predictions from the copied insertion estimate

## Result

Under the November producer hypotheses, the actual Wilson history
gives a uniform bound on local conditional expectations of separated
native words at each fixed sufficiently fine observation level.
The bound includes complex products at distinct aligned sites, arbitrary
bounded tests of the joint output and the full inverse terminal factors.
It proves finiteness of the first cost in R552ai (5) for the layouts below.
It leaves a signed reflected approximation error to control as the
observation level increases.

## Labels

**Conjectured** for the new paper deductions, pending review.
**Source-claims** for the producer data and Wilson realization, the
separated returns and the conditional W5 argument in R552ac.
No run of Lean, measurement or independent review.

## Evidence

### 1. Data and order

Use the ordinary unselected SU(2) law of R552ac. Write \(F=Y_N\)
for the Wilson field at cutoff \(N\) and period index \(p\), and
\(Y_i\) for its native stochastic history down to level \(i\).
Write \(n_i\) for the side in sites and \(a_i\) for the mesh.
Use the actual family \(C\) and the inputs of `Dusk/Tackle.tentF`,
including `C.Makes`, `Stock.Tabs`, `Ponds` with `fly`, and
\(1\le r(i)\). These are assumptions on the construction. In
`FullVolume/Dusk/Cargo.lean` lines 21–48 and 70 the proof of
`ridgeT` takes the Run, Campaign, Pillars, Cantata and Album data,
sets \(\zeta=\) `fly` and obtains `hx.tabs`, `S.makes` and
`Mauve` for that same family. `Mauve.costs` and `back` give the
needed inputs for \(k\ge1\). `Court.pinnacle` line 44 uses this
package. A bound on separated moments alone would not give the
intermediate absolute estimate used below.

Take a fixed finite set of distinct physical sites on a common
level grid and at most one native insertion per site in any one
monomial. Include the reflected sites when needed. Choose \(m\)
at least the grid level, 1 and all the reference indices for
the degrees. The sites are distinct centers of cells of side
\(a_m\) for all sufficiently large periods. Use the centered
link tiling at zero. For future marks insist on a fixed positive
margin to the reflection plane, increasing \(m\) so the cells
fit in the future. For a site \(x\) write
\[
             O_x=C.O\,N\,p\,v_x\,x
\]
with the embedding in the cutoff understood. This includes the
source's scaling and terminal inverse. Choose \(A_x>0\) bounding
the coefficient size of the label of degree \(d_x\) and all its
axis reversals, with or without complex conjugation. There are
finitely many choices by `Construction.reality` and `rotated`.

Choose an observation level \(k\ge m\) with
\[
 B_k^2\le a_m/a_k,\quad B_k=\lceil(\log\widehat\beta_k)^2\rceil,
 \qquad a_k+R_k<a_m/8,\quad
 R_k=\sum_{j\ge k}(J(j+1)+6)a_j.                                  \tag{1}
\]
`Tabs.mayOpen` and `open_later` give the opening condition for
all sufficiently large levels, and R552ac (7) gives the halo
condition. Use a patch \(U_x\) of positive output bonds of \(Y_k\)
with both endpoints within sup distance \(a_m/4\) of \(x\).
Patches can be empty. Additional centers without marks are allowed.
Use \(N>k+1\) sufficiently large that the full native stencils fit
strictly inside their cells, by `Supplier.clear_interior`. Constants
below are independent of \(N,p\) for fitting layouts. First take
the cutoff return at fixed issued period and then the common outer
return. Any limit in \(k\) is last.

### 2. The absolute estimate before removing the stop field

For one template \(O_0\) at zero of degree \(d\) with coefficient
bound \(A\), let \(K=n_m^4\), and let \(O^c\) be its prescribed
chessboard copies, including the conjugations. For a stop \(l=k\)
or \(k+1\), let \(Q_l\) be the density against probability Haar
\(\mu_l\) obtained by pushing the bare **unnormalized** Wilson
density times \(\prod_c O^c\) to level \(l\). With partition function
\(Z\) and \(w=\mathrm{plumR}(C,d,A,l)>0\), the proof gives
\[
      \frac{w^K}{Z}\int |Q_l|\,d\mu_l
       \le \exp\{n_l^4\,\mathrm{Vac.treasury}(l)+6K\}.              \tag{2}
\]
Here and below the levels argument of the treasury is \(C\)'s.
This is a strengthening at the proof level. The statement of
`tentF` itself only uses the absolute value after integration.

* In `Tackle` lines 23–39 use exactly its centers, orientations,
  migrating paths, spacing, occupancy, full mode and price per
  copy. The opening persists to \(l\). `Traps` lines 19–24 give
  \(w=a_l^d\,\mathrm{Mix.width}(C,A,2\,\mathrm{winter}(G,d),l)\)
  and the price test. The full toll is \(w^K\).
* In `Placed.occursT` lines 21–33, the top field is `Accent.birth`
  and the successive polynomial fields are obtained by kernel
  push at the actual couplings. Taking the full coefficient
  commutes with push, as in `Arbol.vista` lines 56–65. At the
  top it is the bare density times the product, by the expansion
  at line 60. The stopped coefficient is therefore exactly \(Q_l\).
  This joint push has no extra \(a_N^d\) or \(a_l^{-d}\) multiplier.
  Those factors in R552ac concern a differently encoded single mark.
* `Placed` lines 28–33 give the `Served` and `Vault` inputs of
  `vista`. In `Arbol.sail` lines 19–24 retain the integral of
  the norm in line 22. Line 23 bounds it by the same constant
  divided by the toll, pointwise by `Poly.member` and `hove`.
  Lines 25–26 use the unmarked denominator. The remaining
  `Vac.suffices_bill` comparison in `vista` line 55 and partition
  identity at line 66 apply unchanged. Use the unmarked partition
  identity only, omitting the final replacement of the integral
  of the marked coefficient by its moment. This yields (2).

Thus any measurable factor of modulus at most one on the **whole**
stop field can multiply \(Q_l\) inside its integral. The \(K\)-th
root of the resulting bound on the normalized reading is
\[
      D_x(l)=\exp\big((a_m/a_l)^4\,\mathrm{Vac.treasury}(l)
                                      +6-\log w\big),             \tag{3}
\]
using \(n_l^4/K=(a_m/a_l)^4\), exactly the expense in `Balloon`.
Use the parameters of site \(x\) when the template is taken from
that site. Set \(D_x(l)=1\) in a cell without a mark.

### 3. Include tests inside the chessboard

Let \(h_x(Y_l)\) be a bounded measurable test in one cell whose
complete dependence cone, including all random seeds, is strictly
inside that cell, as in (1). Write
\(b_x(F)=\mathbb E[h_x(Y_l)\mid F]\).
For tests of norm at most one, and \(O_x=1\) at unmarked centers,
\[
      \left|\mathbb E\prod_x O_x(F) h_x(Y_l)\right|
                                  \le\prod_x D_x(l).               \tag{4}
\]
Here the product means one factor of each kind per selected cell.
The tests need not be gauge invariant. Indeed, the joint law is
invariant under fine gauge transformations acting also on every
embedded grid, by `History.BlockControl.gauge`. Prescribe arbitrary
gauge values independently at the distinct level-\(l\) endpoint
sets and lift to the fine sites. Since each \(O_x\) is invariant,
independent Haar averaging replaces every test by its gauge average
with no increase in norm or support. Apply this to the **reading**,
before taking absolute values.

For invariant tests the \(b_x\) are invariant and local. Conditional
on \(F\) generate the history by independent site frame seeds,
bond predictor seeds and bond noise seeds at each level, as in
R552ai Section 1. The dependence cones are disjoint. Consequently
the left side of (4) equals \(|\mathbb E\prod_x O_x b_x|\).
The finite-law functions \(O_x b_x\) satisfy `Cells.Interior`
after transport back to the zero cell. They are measurable, gauge
invariant, local and bounded at this regulator. No uniform ordinary
bound on \(O_x\) is required.

Use `Cells.Seam.inequality` with these inverse copies as templates,
filling other cells by one. To bound a single root test we must
repeat **one** template in **all** cells. The centered side
\(a_m/a_N\) is odd. In the copy formula the bias on a flipped axis
is the side minus one, canceling twice the integer half side.
Hence the map from the zero template is a diagonal sign change
followed by translation by the center. It conjugates values when
the number of flipped axes is odd. All the translations embed
from the \(m\)-grid at every intervening level, as in `Tackle`
lines 26–31. By `BlockControl.symmetric` and Haar invariance,
copying a pullback is the same as pulling back the corresponding
copy of the test, including the conjugation. Inverse transport of
the mark uses the label transformations of Section 1.

The copies of this single test again have disjoint seed sets
given \(F\). Thus the product of their pullbacks equals the
conditional expectation of the product of tests on **one shared
stop field**. This product has modulus at most one. Pairing it
with the repeated marks is precisely the use of (2) allowed by
Section 2. This bounds the root by (3). A test alone costs at
most one. Multiplication of the root bounds proves (4). There
is no unconditional independence assumption on the cells.

### 4. Joint observation and posterior

Let \(U\) be the union of the patches at level \(k\), let \(s\)
be its total number of bonds, and write \(M=\prod_x O_x\).
For one patch at a single center (4) at \(l=k\) and complex
duality already give \(\mathbb E|\mathbb E[O_x\mid U_x]|\le D_x(k)\).
For **arbitrary joint** tests, use the final step once more. With
\(\rho=\beta(N,p,k+1)\,\mathrm{kernel.penalty}\le\rho_k^*\)
as in R552ai (1), we get
\[
   \|\mathbb E[M\mid U]\|_\infty
          \le e^{2\rho_k^*s}\prod_x D_x(k+1).                    \tag{5}
\]

Indeed fix output values \(u\), and let \(L_x(Y_{k+1},u_x)\)
be the density of patch \(x\) against product probability Haar
given the previous field. Integrate out unused tags and noises.
The joint density given \(Y_{k+1}\) is the product of the \(L_x\),
since even the endpoint frame sets are disjoint. Each \(L_x\)
is a local function of the preceding field, with the full last
step included in the margin (1). For the single-bond normalized
density let \(b_-,b_+\) be its minimum and maximum over relative
group elements. They are positive, with \(b_+/b_-=e^{2\rho}\)
for the fundamental SU(2) noise \(e^{\rho\tau}/\int e^{\rho\tau}\),
where \(\tau=\operatorname{ReTr}/2\). Tag averaging preserves
the bounds \(b_-^{s_x}\le L_x\le b_+^{s_x}\) for \(s_x\) bonds.

At each fixed \(u\), apply (4) to \(h_x=L_x/b_+^{s_x}\) at
\(l=k+1\). Gauge averaging is legitimate even though \(u\) is
held fixed. This bounds the complex numerator density by
\(b_+^s\prod_x D_x(k+1)\). The ordinary denominator density is
at least \(b_-^s\). Division proves (5) pointwise in the density
version. `Conv.band` bounds \(\rho\) at this fixed level.
Multiplying the resulting signed measure by any joint unit test
costs at most the same bound. The exponential involves the observed
patches only. Neither a product of posterior means nor a bound on
the inverse density of a full coarse volume enters.

### 5. Consequence for a soft component

Take a finite complex combination \(g\) of the filtered words
of R552ai, with all shifted points on the common grid. Use the
union of their future patches and take the exact reflected union
on the other side. Shared sites between summands cause no problem.
For each summand use the other centers as unmarked cells in (5),
then sum with absolute coefficients. This also applies to
\((\Theta g)g\), since the two halves are strictly separated.
In particular the same-side \(K_k\) of R552ai (5) is finite at
each such opening. The fine pullback of the conditional prediction
is itself bounded by the sum from (5). Its fine support stays
inside the fixed future cells. Measurable versions suffice by
R552ac Section 1.

Under W5 and the stated returns, for \(v\) the vector of \(g\)
and \(X=e^{-tH_{\rm OS}}\), R552ai (2), (7)–(9) now give
\[
 \|{\bf1}_{(q,1)}(X)v\|^2
 \le \inf_k\,\mathcal L
    \mathbb E\!\left[
       (\Theta g-\mathbb E[\Theta g\mid V])
       (g-\mathbb E[g\mid U])\right],                            \tag{6}
\]
where \(V\) denotes the reflected patch, \(\mathcal L\) the
ordered upper return and the infimum is over admissible fixed
openings. Each right-hand reading is real nonnegative by the
fine reflection argument. Explicitly, for fixed \(k\) the bounded
pullback pairs to zero in the continuous soft multiplier limit
by R552ac (4). Reflection Cauchy–Schwarz bounds the remaining
pairing by the square root of the returned residual times the
norm of the projected vector. Only then take the infimum. No
uniformity of (5) as \(k\to\infty\) is used. A positive soft mass
would force a nonvanishing signed residual at **every** opening.
Conversely a small residual relative to such a mass yields the
bounded witness of R552ai (8) without assuming W5.

### 6. Source record

Here `S` is `OpenAI-YM-20261104`. All Lean paths above refer
to the following pin under `lean/YM`. The commands gave the
source excerpts used above, including `MergeProof/Bungalow`
line 52 and `Accent` line 30 for the top encoding. Local inputs
are R552ac Sections 1–4 and R552ai Sections 1–4 on this branch,
with `FAC` and `FAI` their respective repository-relative note
paths. The off-branch W5 dependency is as recorded on item 13.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git show 1eca52d0a:$FAC|sed -n '50,105p;227,250p'
git show 1eca52d0a:$FAI|sed -n '180,234p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Tackle.lean"|cat -n|sed -n '19,46p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Placed.lean"|cat -n|sed -n '17,36p'
git -C "$S" show "$V:lean/YM/MergeProof/Arbol.lean"|cat -n|sed -n '13,66p'
git -C "$S" show "$V:lean/YM/MergeProof/Traps.lean"|cat -n|sed -n '16,24p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Mauve.lean"|cat -n|sed -n '22,35p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Cargo.lean"|cat -n|sed -n '36,45p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Court.lean"|cat -n|sed -n '39,50p'
git -C "$S" show "$V:lean/YM/Source/Construction.lean"|cat -n|sed -n '73,98p'
git -C "$S" show "$V:lean/YM/Cells/Cut.lean"|cat -n|sed -n '104,114p'
git -C "$S" show "$V:lean/YM/Cells/Certificate.lean"|cat -n|sed -n '14,25p'
git -C "$S" show "$V:lean/YM/Cells/Tiling.lean"|cat -n|sed -n '58,69p;220,227p'
git -C "$S" show "$V:lean/YM/Cells/Packing.lean"|cat -n|sed -n '27,41p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '69,76p;110,120p'
git -C "$S" show "$V:lean/YM/Overlay/Prior.lean"|cat -n|sed -n '23,36p'
git -C "$S" show "$V:lean/YM/Overlay/Supplier.lean"|cat -n|sed -n '63,77p'
git -C "$S" show "$V:lean/YM/MergeProof/Accent.lean"|cat -n|sed -n '28,44p'
git -C "$S" show "$V:lean/YM/RG/Block.lean"|cat -n|sed -n '36,48p;63,75p;118,132p'
git -C "$S" show "$V:lean/YM/MergeProof/Balloon.lean"|cat -n|sed -n '18,22p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Cargo.lean"|cat -n|sed -n '21,36p;46,49p;69,71p'
git -C "$S" show "$V:lean/YM/RG/History.lean"|cat -n|sed -n '204,210p'
git -C "$S" show "$V:lean/YM/FullVolume/Dusk/Tackle.lean"|cat -n|sed -n '10,18p'
git -C "$S" show "$V:lean/YM/MergeProof/Bungalow.lean"|cat -n|sed -n '49,54p'
git -C "$S" show "$V:lean/YM/Cells/Tiling.lean"|cat -n|sed -n '28,36p'
```

## Not done / not checked

**GAP:** No decay of (6) in \(k\) is established. The local
prediction bound can grow very rapidly. Neither an ordinary
point variance bound nor W5 follows. No identification of an
arbitrary extraction with the particular producer data is
asserted. No claim that any one point family is determining,
that the underlying Lean construction is verified here, or
that a continuum gap has been obtained.

## Resume here

Review the absolute step of (2), alignment and seed independence
in (4), then the last-step gauge averaging in (5). Seek an estimate
for (6) using a transported insertion with the same reference
coefficient as the original. Controlling an error with zero
reference part could be cheaper than bounding the two terms
separately. Test both connected insertion terms and exterior
dependence of the one-mark density.
