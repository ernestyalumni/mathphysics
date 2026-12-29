# YM-SEED71qvzd. A deterministic area bound on the number of pinned contractions

## Result

For the eight continuous comparisons of SEED71qvw (4), fix \(s\ge8\), \(B=1+\beta\ge1\) and \(0<\epsilon\le1/2\). A deterministic reduction to **positive** Wilson sums gives absolute error at most \(\epsilon\) simultaneously. Its number of calls for exact sums, including the common partition function, is at most
\[
                     e^{C s^3}(B/\epsilon)^C .                     \tag{1}
\]
A call fixes wall arguments and sums over all other links, or sums the whole field. It uses a local positive alphabet of size \(O([B\log(2s/\epsilon)]^3)\) on each summed link. No sample, conditional probability oracle or determination of a typical set from data is required.

The rate in (1) counts expensive **boundary queries**. This is a different resource from the number of operations in a tensor contraction. The final outer sum can still use \([C B\log(2s/\epsilon)]^{C s^3}\) points. The procedure does not certify that the eight values are small.

## Labels

**Conjectured** pending independent review. **Source-claims** for earlier geometry, softening and positive quadrature bounds. The PI proposed total-degree positive moment cubature for the local recovery. Here a signed interpolation formula specifies the query points explicitly. Every queried contraction has positive weights. Three author-side readers checked the full draft. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71qvw-reciprocal-tensors SEED71qvz-interface-transport SEED71qvzc-wall-information
do
    git show 8c97b849e:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Common alphabet and the gauge issue

Put \(\delta=\epsilon/1000\). Use the positive antipodal alphabet of SEED71qvw §4 with tolerance \(\delta\). Let \(\lambda\) denote its product measure on any set of links. As in SEED71qvzc §1 retain the walls U,V,Y and use the four normalized densities a,b,c,d. Write \(f_g\) for any such density in the full grid Wilson law relative to the corresponding \(\lambda\), with the obvious notation \(a_g,b_g,c_g,d_g\). Use the value one on an empty array. Extend these functions to **arbitrary** pins by using their Wilson weights at those pins, summing all other links against the same grid, and dividing by the full grid partition function.

The comparison \(u_g\) of the grid laws has
\[
        u_g=1-2\int a_g\,T_g\,d\lambda,\qquad
                   T_g=\frac{b_gc_g}{a_gd_g+b_gc_g},\qquad
                        |u-u_g|\le\delta .                          \tag{2}
\]
Indeed the enlargement to the walls holds also on a product base by SEED71qvz §1 and SEED71qvzc §1. The estimate follows from SEED71qvw (9).

For every choice of the pins, let \(f_*\) denote the corresponding continuous marginal relative to product Haar. The one-link estimate of SEED71qvw (8) over all integrated links, including the normalization, gives
\[
                      e^{-\delta} f_*\le f_g\le e^\delta f_* .     \tag{3}
\]
Transform the pins by the forest gauges of SEED71qvzc §2 for this marginal, and write \(y^\circ\) for the input with forest identity and the n remaining chords. The continuous function is invariant. Thus substituting \(f_g(y^\circ)\) for \(f_g(y)\) incurs a pointwise relative error at most \(e^{2\delta}-1\). The grid itself need not preserve any continuous gauge action. In particular no change of the outer measure is made.

### 2. A finite list for each marginal

Use the slabs, l pivots, seam chords and rooted forest loops of SEED71qvzc §§2–3. Take its gnomonic charts with
\(m=\lceil 10^4\sqrt B\rceil\)
subdivisions per coordinate. The larger absolute multiple allows a larger analytic domain. Fix \(N_f\) equal to the number of plaquettes of the torus. Set
\[
 T_1=2l+2[(3l/2)\log 2+\log(4/\delta)],\qquad
 T_2=2+2[(3/2)\log 2+\log(4N_f/\delta)] .
\]
In the full grid Wilson law, except for probability at most \(\delta\),
\[
      B\sum_{f\in\mathcal F}c_f\le T_1,\qquad B\max_f c_f\le T_2 .
                                                                    \tag{4}
\]
Here \(\mathcal F\) is the pivot set. To see this, the exponential moment of \(\beta/2\) times the sum of any k distinct face costs is at most \(e^\delta 2^{3k/2}\) by the continuous SEED41e (3) and relative comparison of the two full partitions. Reducing any of the face coefficients to \(\beta/2\) only decreases the tilt bound for that comparison. Use Markov, a union for the maximum and \(c_f\le2\).

The following finite selection suffices. Enumerate original grid assignments y of the exposed links for this marginal only. Keep the cell of the corresponding chords whenever both tests pass.

* The first inequality of (4) holds on the pins.
* Let \(L_0\) bound the forest-loop lengths, for instance twice the number of exposed wall edges plus one. Fix a \(B^{-1/2}\)-net on the group as in SEED71qvzc §3. For some common choice of four net elements per forest component, every seam chord lies within
\[
                   (L_0^2\sqrt{2T_2}+L_0)/\sqrt B
\]
of its prescribed ordered winding word in these elements.

The words depend only on the rooted loops. Sorting the loops in any full completion satisfying (4) proves the second test. Hence omitted cells have total \(f_g\,d\lambda\) probability at most \(\delta\). Deduplicate the selected cells. The count K satisfies
\[
                 K\le e^{C s^3}(B/\delta)^C                         \tag{5}
\]
by the volume argument of SEED71qvzc §3. More explicitly, the pivot threshold remains bounded by \(C(s^3+\log(1/\delta))\) throughout the selected cells after enlarging its constant. The volume comparison in the pivot coordinates uses ordinary Haar, independently of how the list was obtained. The seam ball radii enlarge by at most one chart-cell diameter and their logarithmic cost, apart from the bounded number of net choices of four holonomies per root, is at most \(C s^2[\log s+\log(1+\log(1/\delta))]\). This is absorbed in (5). Only a polynomial in B is needed for all root choices. These volume bounds count chart cells and make no assertion that the raw grid has constant cell masses.

### 3. Analytic extension of the actual query function

On each selected cell use \(x_i=x_{i,0}+z_i/m\), \(z_i\in[-1,1]^3\), and write
\[
            J(z)=\prod_{i=1}^n\frac{8}{2\pi^2 m^3}
                       (1+\textstyle\sum_j x_{i,j}^2)^{-2},
             \qquad g(z)=J(z) f_g(y^\circ(z)).
\]
Use the cell's own chart formula through its closed faces. It has an analytic extension to \(|z_{ij}|\le64\) with \(|g|\le A_n=e^{300n}\) for \(n\ge1\). Indeed, move along \(\operatorname{Re}z+w\operatorname{Im}z\) with \(|w|\le m/512\). Imaginary chart displacements are at most \(1/8\) per coordinate and the absolute real coordinates are at most \(1+64/m+1/8\). As in SEED71qvzc §4, the complex normalized vectors have norm below three, and the real parts of the normalization denominators before taking their square roots are at least \(1-3/64\). The continued face traces are bounded by \(6^4\). Their Taylor coefficients in w are real. At \(w=i\) the real change per varied face costs at most
\[
                6^4(512/m)^2/(1-512/m)
\]
by Cauchy, since the linear term is imaginary. The cost times \(\beta\) is below four. At most \(6n\) faces vary. The modulus under the **fixed positive sum** is therefore bounded by \(e^{24n}\) times the real query at the displaced real pins. Apply (3), the continuous peak \((300 B^{3/2})^n\) of SEED71qvzc §4, and \(|J|\le (2/m^3)^n\). This proves the stated bound. In particular the relative alphabet error of (3) will never be multiplied by an interpolation norm. Interpolation is performed on a single analytic function with the same hidden alphabet at every node.

### 4. Explicit total-degree recovery

In one scalar coordinate take \(L_k\) to be degree-k interpolation at \(k+1\) equispaced points including the endpoints for \(k\ge1\), and \(L_0\) here to be interpolation at zero. Set \(L_{-1}=0\), \(\Delta_k=L_k-L_{k-1}\). On \(p=3n\) scalar coordinates use
\[
               S_d=\sum_{|\gamma|_1\le d}
                           \bigotimes_{j=1}^p\Delta_{\gamma_j}.
\]
It recovers every polynomial of total degree at most d. On a monomial the factors vanish above the corresponding degrees and all remaining terms telescope. For \(k\ge1\) the sum of absolute Lagrange weights is at most \(2^k k^k/k!\le(2\mathrm e)^k\), using the spacing \(2/k\) and bounding each numerator factor by two. Hence \(\|\Delta_k\|_{\infty\to\infty}\le12^k\), also at zero, with at most \(3^k\) node uses since \(2k+1\le3^k\) for \(k\ge1\). There are at most \(2^{p+d}\) multi-indices. Thus
\[
                 \|S_d\|\le 2^p24^d,\qquad
               \#\text{node uses}\le 2^p6^d .                       \tag{6}
\]

For each real z, expand \(t\mapsto g(tz)\) at zero through degree d. This gives a total-degree polynomial in z with uniform error at most \(A_n64^{-d}\) by §3. Consequently even allowing absolute node errors at most \(A_n64^{-d}\) **after multiplication by J**, the recovered \(\widetilde g\) satisfies
\[
       \|\widetilde g-g\|_\infty\le
                \rho_d=A_n64^{-d}(1+2\cdot 2^p24^d).                \tag{7}
\]
In exact real arithmetic the nodes need only the positive pinned sums and their common positive normalizer. For enclosed arithmetic the node tolerance in (7) is a separate precision requirement because the interpolation weights are signed.

### 5. Summing over the original alphabet

On retained cells evaluate \(f'(y)=\max(0,\widetilde g(z))/J(z)\) after putting y in the chosen forest gauge. On all other cells set it to zero. For \(n=0\) simply use the constant one. At a retained input the absolute error is at most
\[
          (e^{2\delta}-1)f_g(y)+\rho_d/J(z).
\]
To integrate the last term one must still use the original grid.

Under the product grid reference, **conditional on the raw forest**, the chord variables are independent fixed left and right rotations of the one-link alphabet. The mass of any one chord cell is at most \((60/m)^3\), uniformly in the rotations. Indeed the angular quadrature of SEED71qvw is positive, supported in angular cells of chord diameter at most \(1/(192 B)\), and gives the exact Haar mass of each such angular cell before antipodal averaging. A rotated chord cell has diameter at most \(2\sqrt3/m\) by the normalization chart. All angular cells meeting it lie in a chord ball of radius at most \(2\sqrt3/m+1/(192B)\le60/m\). A chord ball of radius h has probability at most \(h^3\) by the polar area formula and the bound \(2\arcsin(h/2)\le\pi h/2\) for \(0\le h\le2\). Apply the same estimate to each half in the antipodal average.

Since \(J\ge(1/(40m^3))^n\) on real cells, integration of \(1/J\) on any one such product cell costs at most \((10^7)^n\). Thus
\[
           \int |f'-f_g|\,d\lambda
              \le \delta+(e^{2\delta}-1)+K(10^7)^n\rho_d .          \tag{8}
\]
Choose the least nonnegative d making the last term at most \(\delta\). It is at most \(C(n+\log(1+K)+\log(1/\delta))\) by \(24/64<1\). Every one of the four errors in (8) is at most \(5\delta\). The number of pinned queries is bounded by \(K 2^{3n}6^d\) per marginal, which proves (1) by (5), including the constant number of masks and the common partition function.

Use \(T'=b'c'/(a'd'+b'c')\), with \(0/0=0\), and output
\[
                  u'=1-2\int a'T'\,d\lambda                         \tag{9}
\]
on the exposed grid. This uses table evaluations only. By SEED71qvzc (3) on the grid,
\[
       |u'-u_g|\le2\|a'-a_g\|_1+2\sum_f\|f'-f_g\|_1
                                \le50\delta .
\]
Together with (2) this suffices. If a strictly positive denominator is desired, add \(\delta\) to each fitted density everywhere, including outside the retained cells. This increases each error by at most \(\delta\) and the last bound becomes \(60\delta\). In that version there is no near-zero denominator issue for enclosing (9), although large dynamic range remains.

### 6. Accounting

The outer cell selection and final sum use at most \([C B\log(2s/\epsilon)]^{C s^3}\) raw assignments. Net enumeration has polynomial cost in B because the number of components is bounded. Charts, rooted words and the finite interpolation sums can be evaluated at each assignment using at most \(e^{C s^3}(B/\epsilon)^C\) additional ideal operations, by (5)–(7). Multiplying these bounds does not give (1). In particular a general implementation may do more elementary work than the number of pinned calls.

For a simple upper bound per call, fix the pins and contract along time. A step carries at most a constant times \(s^3\) link indices, and all factors use at most two adjacent steps. Hold the first step fixed to close the period and sum successively, then sum over the first step. This also costs at most \([C B\log(2s/\epsilon)]^{C s^3}\) ideal operations per call. The result of interest in (1) is that one need not repeat a hidden contraction for **every** external assignment. It does not reduce the general transfer width. Counting ideal evaluations assumes the indicated positive quadrature and exact comparisons, including the conventions on cell seams. No finite-bit complexity bound is asserted.

## Not done / not checked

**GAP:** This gives no actual upper estimate below the physical threshold. In particular the query count allows exponential dependence on cell surface area. No choice of finite coupling or cell size has been evaluated. The ideal arithmetic estimates do not assert directed error control for an implementation.

## Resume here

An upper value of (9) with its error allowance below \(1/150000\) in each mask would give the corresponding finite thermal premise via SEED71qvw §1. Its physical use still requires the matched family and quantifiers of SEED71qvy. Before any large contraction, seek cancellation or compression of the common hidden transfer. The counts above describe a worst-case alternative for the exposed queries only.
