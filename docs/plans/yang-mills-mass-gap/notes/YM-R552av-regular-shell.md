# YM-R552av. Clearing a tile next to a nearly flat shell

## Result

For the truncated November regular action, a sufficiently flat
exterior shell gives a conditional SU(2) tile clearing probability
approaching one, under an explicit growth condition on the
coefficients. This works with the additional clean constraints
of R552at. It suffices to find such a shell with a much smaller
probability under specified weighted ensembles. Neither that
occurrence estimate nor the growth condition for a given
issued family is assumed to follow from locality.

## Labels

**Conjectured** for the paper comparison and implication.
**Source-claims** for the November contracts, the calendar
and the preceding pressure reduction. No unconditional gap.

## Evidence

### 1. Parameters and shell

Use R552as `4310c59b0` Sections 1 and 5 and R552at
`d0e572879`. We use the truncated \(E_*\) there without any
forced gas, with the original discontinuous masks and gates.
Write
\[
 s=\log(1/a_k),\quad b_0=\widehat\beta_k,\quad
 P=\exp[(\log\log b_0)^2],\quad
 t=P/\sqrt{b_0},\qquad t_0=\sqrt{P/b_0}.
\]
Here \(P\) denotes the monitor, and the number of plaquette
directions is fixed. The fitted scalar satisfies
\(b_0/2\le\beta\le2b_0\). Use the R552as path budget \(C_0\),
width \(\sigma\), relaxation \(b\) and direct and linear clip
coefficients \(c_{\rm dir},c_{\rm lin}>0\). Assume along
the openings used that
\[
 1+C_0+\sigma^{-1}+b+c_{\rm dir}+c_{\rm lin}^{-1}=P^{o(1)}.      \tag{1}
\]
This holds for bounded fixed-stage parameters as \(b_0\)
increases. It is stronger than the quoted `Fits.logCost`
control on several parameters, and that control also omits
the two clip costs. We make no substitution of a new calendar
for a fixed one. As usual all assertions involving (1) are
uniform in later cutoffs and fitting volumes.

Let \(h=2B+1\) as in R552as. Choose the integer
\[
 d=\left\lceil(1+h+\sigma^{-1}+b)
                             \log^2(2+b_0)\right\rceil .
\]
Then \(d=P^{o(1)}\), since \(h=O(\log^2 b_0)\). So is the
maximum tile side \(2p_0\). The R552at buffer \(r=hL\) is
much larger. For a tile \(T\), let \(J_T\) be all positive
bonds with at least one endpoint in \(T\). Use the exterior
event \(\mathcal S_T\) that every plaquette contained in
\(N_{4d+20}(T)\) and using no bond of \(J_T\) has chord
at most \(t_0\). This event uses only bonds outside \(J_T\).

Condition on all those exterior bonds in \(\exp(E_*)\),
allowing also any requirement \(\mathcal H_A\) of R552at
on sites in other tiles. Whenever the conditioning is feasible
with positive mass and \(\mathcal S_T\) holds, for all large
openings the following bound holds
\[
            {\mathbb P}(\mathcal H_T^c\mid
                     J_T^c,\mathcal H_A)
                  \le \exp[-P^{3/2}].                            \tag{2}
\]
All comparisons below are at a finite regulator. In particular
a statement about this conditioned regular density cannot be
read as a bound on the conditional density of the signed gas.

### 2. A frame on the shell

Treat \(T\) as the interior lattice sites of the closed rectangular
box with one additional site on each side. The boundary is
the union of its eight three-dimensional faces. Let \(l\)
be the maximum closed side length in edges. We show that the
boundary links in one site frame have chord from the identity
at most \(C l^2 t_0\) for an absolute constant \(C\).
Use the normalized matrix chord distance on SU(2), invariant
under unitary multiplication on either side and satisfying
the triangle inequality.

On each face choose the frame by ordered coordinate paths from
one corner. A face link in that frame has chord at most
\(3l t_0\). Indeed compare the corner paths to its two endpoints
by commuting the last step past at most \(3l\) steps, with
immediate cancellations allowed. Each interchange costs one
plaquette chord. All these plaquettes are exterior.
On the intersection of two nonopposite distinct faces the
relative frame varies by at most \(6l t_0\) per edge by the
two transformed link bounds. The intersection has paths of
length at most \(2l\) between any two vertices. Thus alignment
of the frames at one point by constant left multiplication
leaves discrepancy at most \(12l^2t_0\) throughout the intersection.

Align every face meeting \(1+\) to it, and align \(1-\)
to \(2+\). The notation \(i\pm\) labels the faces normal
to axis \(i\). For any two aligned neighbors of \(1+\) meeting
each other, compare them at their triple intersection with
\(1+\), then use the variation bound. For \(1-\) and a
neighbor other than \(2\pm\), compare via \(2+\) in the
same way. For \(1-\) and \(2-\), compare via \(3+\).
This gives a fixed multiple of \(l^2t_0\) on all nonempty
intersections. Choose any one available frame at each boundary
vertex. Every boundary edge lies on a common face for both
endpoints since all side lengths exceed one. Changing either
endpoint frame adds at most the bounded discrepancy, proving
the assertion.

Extend frames arbitrarily to interior vertices. Require every
bond in \(J_T\) to be within chord \(b_0^{-1/2}\) of the identity
in these frames. Call this product set \(\mathcal R\). Every
changed plaquette lies in the closed box and each of its
unchanged edges lies on the boundary. Its chord is at most
\[
                    C' l^2 t_0=b_0^{-1/2}P^{1/2+o(1)}=o(t).
\]
Thus \(\mathcal R\) satisfies \(\mathcal H_T\) and preserves
every feasible \(\mathcal H_A\). This is a comparison to a
set of assignments at fixed exterior. No gauge change of
the exterior density is needed. Haar invariance and the
unit quaternion ball volume give
\[
             -\log{\rm Haar}_{J_T}(\mathcal R)
                 =O(|J_T|\log b_0)=P^{o(1)}.                    \tag{3}
\]
Indeed the radial volume up to angle \(b_0^{-1/2}\) is a
constant times the integral of \(\sin^2\theta\), bounded
below by a fixed multiple of \(b_0^{-3/2}\).

### 3. Price including switched terms

Write \(S_*=-E_*\). Compare **any** dirty assignment in \(T\)
to **any** reset assignment at that same exterior. For the
comparison only, shorten row slots and all atoms to length
at most \(d\) and regular addresses to cover number at most
\(\lfloor d/h\rfloor\), always within the original truncation.
Keep the exact gates.

Here the additional error in an **action difference** is \(o(1)\).
To check this, the original truncation has maximum path length
\(\lceil L(1+\sigma^{-1}+b)\rceil\), regular diameter at most
\(hL\), and gate radius at most
\(b\log(2/t)+2\) including plaquette reads. All are bounded by
a polynomial in \(b_0\) under (1) since \(s=O(b_0)\).
Only polynomially many anchors have any original read meeting
\(J_T\), independent of the torus. For each such anchor use
the difference between the full and shortened sums at each
of the two fields, including in the square of the row. The
tail calculation in R552as (7) gives, up to a fixed factor,
\[
 \delta_0 e^{-\kappa_0\lfloor d/h\rfloor}
 +\big[\beta(C_0^2+C_0)+\Lambda_0\big]e^{-\sigma d}.
\]
Here \(\delta_0=b_0^{-11/10}\), \(\Lambda_0=2P^{\theta}\)
and eventually \(\theta\le1\). Each exponential beats every
fixed inverse power of \(b_0\) by the choice of \(d\).
This argument does not discard a torus volume times a tail.

In the shortened action only \(P^{o(1)}\) anchors can change,
including in each signed channel. The gate radius is below
\(d+2\) for large \(k\). Every slot in every possibly changed
row reads its curvature in \(N_{4d+20}(T)\), since that row
has one read meeting \(J_T\) and all reads within \(d+O(1)\)
of the transformed anchor. Orientation shifts of edge bases
cost only a fixed margin. The following estimates therefore
include the effect of gate and mask changes.

* Direct clipped terms are nonnegative. In the dirty assignment
  one plaquette touching \(T\) has chord above \(t\). Already
  the identity channel contributes at least
  \(\beta c_{\rm lin}t^2/|\mathrm{Signed}|\) on the affected
  plaquettes after averaging. On reset the affected direct
  terms use the quadratic branch and together cost at most
  \(P^{1+o(1)}\), by (1) and the reset chord bound.
* Gated half squares are nonnegative even at the dirty field.
  Every changed row has reset norm at most
  \(C_0 b_0^{-1/2}P^{1/2+o(1)}\), by the slot curvature norm
  bound and the exterior shell event. Including all rows that
  could turn on costs at most \(P^{1+o(1)}\) with the scalar.
* For any placed atom with nonzero mask all its leg plaquettes
  are clean, because the footprint contains their vertices.
  Hence each coordinate is at most \(t\) in modulus by the
  curvature and adjoint bounds. On both fields the total
  absolute estimate per anchor for these signed terms is
  \(\beta C_0(t^3+t^4)+\Lambda_0 t^2=b_0^{-1/2+o(1)}\)
  or smaller. The masked regular sum per anchor costs at
  most \(\delta_0\) by the empty derivative bound. This pays
  the change even if an entire sum turns on.

All unaffected direct and row values cancel. Uniformly for
the indicated assignments this gives
\[
 S_*({\rm dirty})-S_*({\rm reset})
 \ \ge\ \frac{c_{\rm lin}}{2|\mathrm{Signed}|}P^2
              -P^{1+o(1)}-o(1) \ \ge\ 2P^{3/2}                 \tag{4}
\]
eventually by (1). Bound the dirty Haar mass by one, compare
with the whole set in (3), and normalize. This proves (2).
The proof handles equality at the threshold with the source
quadratic and healthy conventions.

### 4. A weaker occurrence hypothesis for the pressure proof

Fix one family of typed tile sets in R552at Section 3.
Use its \(S,A,W\) and choose any ordering \(T_1,\ldots,T_m\)
of the tiles of \(S\). At step \(j\) let \(\pi_j\) have density
proportional to
\[
      W e^{E_*}{\bf1}_{\mathcal H_{A\cup T_1\cup\cdots\cup T_{j-1}}}.
\]
Skip a family with zero initial integral. At every positive
step \(W\) is outside \(J_{T_j}\), by the distance proved in
R552at. Thus (2) pays
\[
     \pi_j(\mathcal H_{T_j})\ge
     (1-e^{-P^{3/2}})\,\pi_j(\mathcal S_{T_j}).                   \tag{5}
\]
For example it suffices that for each family there exists an
order with
\[
                \prod_{j=1}^m\pi_j(\mathcal S_{T_j})
                                \ge e^{-um/3},                   \tag{6}
\]
where \(u\) is the growing charge in R552at. Require all
normalizations along such an order positive, or take the
left side zero upon an impossible step. Then multiplying (5)
gives the required factor at least \(e^{-um/2}\) for large
\(k\). This is exactly the integrated comparison in R552at
(6). It dispenses with the requirement to clear a tile at
every far exterior assignment. The costs are averaged under
the specified successive measures, which still include the
other components through \(W\). The shell event can also be
replaced by its union with the event that the tile is already
clean, since (2) only loses the dirty part of the shell event.

This identifies a local test, but it does not show that
\(\pi_j\) sees enough nearly flat shells. A shell probability
in an unconditioned ordinary Wilson ensemble cannot be
substituted for (6).

### 5. Source checks

The following commands displayed the inputs. `FAS` and `FAT`
are the relative paths to the corresponding notes. `S` is
the local November source and `V` its pin
`c1bb5a5566b2bad9d593980d470439f815895317`. The comparison with
a fixed-stage request uses the distinction in CAL1 Section 1.

```sh
git show 4310c59b0:$FAS |sed -n '242,281p'
git show d0e572879:$FAT |sed -n '84,118p;135,162p'
git show d0e572879:$FAT |sed -n '119,143p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/PathActions '32,49p;88,98p;159,167p'
so YM/RG/PathActions '125,134p;197,211p;222,229p'
so YM/RG/PathActions '100,123p'
so YM/RG/History '70,77p;102,109p;204,210p'
```

## Not done / not checked

**GAP:** The near-flat event need not hold for general pins.
Neither (1) on an arbitrary issued sequence nor (6) has been
proved here. The R552ar window variance input is independent.
No measurements or continuum sign claim.

## Resume here

Check the use of the shell frame, tail volume and changed gates.
Look for a bound on the probability of a dirty tile surrounded
by a shell with large exterior curvature under the successive
weighted measures, or a pressure comparison charging such
configurations without a uniform pin hypothesis.
