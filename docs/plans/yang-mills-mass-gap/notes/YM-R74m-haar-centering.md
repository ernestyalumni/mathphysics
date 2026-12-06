# YM-R74m. Scalar normalization of the marks on a periodic time doubling

## Result

On the \(S_3\) commutator control of R71 and R73, dividing every fine spatial weight by its Haar mean \(3/2\) preserves the exact physical purity and restores convergence of the marked log defect at \(z=1\). In the original five-slab schedule, the nearest zero of the doubled polynomial moves from radius \(0.387389\ldots\) to between \(50733/32768\) and \(3171/2048\). For each of three schedules both normalized polynomials are zero-free on the closed unit disk, while both have zeros inside radius two. These are finite-volume statements about the auxiliary polynomials.

The closed \(2\times2\) Z₂ torus gives a different answer. Local root-mean-square normalization and symmetric exact slice-Haar normalization both leave the log defect singular inside the unit disk. In all three tested normalizations a disk of radius \(33/64\) centered at \(1/2\) still covers the physical segment without meeting a zero.

## Labels

- **Reproduced.** The disk counts, rational brackets, and native purities below were computed in exact arithmetic. An independent Cayley transform and Routh count agrees with the published R73 Schur–Cohn count in the original control.
- **Conjectured** under the program's truth standard. The general normalization identity and its scope are derived on paper below.
- **Reproduced.** On the periodic four-plaquette Z₂ torus, the single-plaquette mean, local root-mean-square and exact slice-mean choices all retain noncancelling roots inside the unit disk. The exact arithmetic includes the quadratic field needed for symmetric slice-mean normalization.

## Evidence

Let \(W_{p,s}>0\) be the spatial plaquette factor on fine slice \(s\). For positive deterministic scalars \(c_p\), use the R71 square mark in slab \(b\) of width \(w_b\),
\[
 f_{bp}^{(c)}=c_p^{-w_b}\prod_{s\in b} W_{p,s}-1.
\]
The polynomial uses the product of the individual factors \(1+z f_{bp}^{(c)}\), with the same electric marks, boundary gauges, and conditional bridge law as before. Its value at zero is one, and the rank-one cut persists when all the marks on a slab vanish. At \(z=1\) the entire short partition is multiplied by \((\prod_p c_p)^{-t}\). The repeated double acquires its square, so the native ratio is unchanged. The scalars may depend on the transverse box provided the paired short and doubled geometries use the same transverse box and scalars. A scalar applied after forming an auxiliary polynomial does not implement this change of marking.

Take one vertex with two \(S_3\) holonomies, one commutator plaquette, and weight \(1+\mathbf1_{ab\ne ba}\). Independent uniform holonomies commute with probability \(3/6=1/2\), since the sum of their centralizer sizes is \(|S_3|\) times the number of conjugacy classes. Thus the fine mean is \(3/2\). Each link step keeps its value with probability \(1/2\) and otherwise redraws Haar. In each schedule the fine time equals twelve before doubling. Computing on the eleven simultaneous-conjugacy orbits gives identical physical purity in all six cases,
\[
 P=\frac{30843828394152184147366808771704515841}
         {30965414351039868146809270179275038083}.
\]

| Short slab widths | Original double nearest radius | Haar-normalized double nearest radius | Original counts in unit disk, short/double | Normalized counts in unit disk, short/double |
|---|---:|---:|---:|---:|
| \(2,3,2,3,2\) | \(0.3874\) | \(1.548\) | 5/10 | 0/0 |
| \(2,2,2,2,2,2\) | \(0.7152\) | \(1.508\) | 6/12 | 0/0 |
| \(3,3,3,3\) | \(0.3468\) | \(1.585\) | 4/8 | 0/0 |

Numbers in the radius columns summarize rational brackets in `ledger/evidence/YM-R74m/s3.tsv`. The original five-slab radii were also checked against the tighter R73 brackets. In all twelve polynomials the disk centered at \(1/2\) with radius \(3/4\) has zero roots, which gives a neighborhood of the entire physical segment in these controls.

For the counts, if \(p\) has degree \(d\) and \(r>0\), form \((1+s)^d p(r(1-s)/(1+s))\). Its right-half-plane roots correspond to the roots of \(p\) in \(|z|<r\). Integer Routh rows give the number of these roots by sign changes of the first column. The routine rejects zero pivots and zeros at the Cayley endpoints. A centered disk uses \(p(z+1/2)\). A bracket records a root-free lower radius and a positive count at the upper radius. Direct transfer, spatial weights, and gauge projection agree with the R71 `replica_check.py` control. Run `python3 ledger/evidence/YM-R74m/s3_routh.py` from this plan directory.

### A periodic four-plaquette torus

Use the closed \(2\times2\) spatial \(\mathbb Z_2\) lattice of R73 with eight links, two independent winding holonomies and 32 gauge classes. Set \(u=1/2\), \(v=2/3\), and take two slabs of width two. For \(W_p=1+v\phi_p\), three positive per-plaquette scalar choices are

| Choice | \(c\) per fine plaquette | Total per fine slice with F faces |
|---|---|---|
| Single-plaquette Haar mean | \(1\) | \(1\) |
| Local root-mean-square | \(\sqrt{1+v^2}\) | \((1+v^2)^{F/2}\) |
| Exact slice Haar mean, divided symmetrically | \((1+v^F)^{1/F}\) | \(1+v^F\) |

For a connected closed planar torus with two distinct faces incident to each link, the integral of \(\prod_p(1+v\phi_p)\) over independent links is \(1+v^F\). The face expansion survives only when each link occurs an even number of times, forcing the selected faces to be empty or the entire torus. Thus the whole-slice correction per plaquette tends to one at fixed \(0<v<1\) as area grows. For an exponential Wilson factor, the corresponding full mean is \((\cosh g)^F(1+\tanh(g)^F)\). The local root-mean-square is independent of area and minimizes the maximum absolute width-two square mark, since \(c^2\) is the midpoint of \((1-v)^2,(1+v)^2\).

All three prescriptions leave two roots in the open unit disk for each of \(Z_{\rm s}\) and \(Z_{\rm d}\). Their pairs are coprime. The nearest root for the doubled member stays inside the unit circle:

| \(c\) | Certified doubled nearest modulus | Roots inside radius 2, short/double |
|---|---|---:|
| \(1\) | \([1871/2048,3745/4096]\) | 10/16 |
| \(\sqrt{13}/3\) | \([3943/4096,1973/2048]\) | 6/10 |
| \((97/81)^{1/4}\) | \([1901/2048,3805/4096]\) | 8/16 |

For every choice the disk centered at \(1/2\) with radius \(33/64\) contains no zeros and its boundary passes the Routh test. Increasing that radius to \(3/4\) includes two short and four doubled zeros. These are finite neighborhoods of the physical segment. The common physical purity, also checked with the direct fine-step transfer of length four and eight, is
\[
       \frac{856937444144951774219397797772802817}
            {1133919866684730292245738069688075009}.
\]

**Independent transfer.** At width two the middle link \(h_e\) has conditional mean \((4/5)x_e\) when the endpoint signs \(x_e,y_e\) agree and zero otherwise. The middle links are conditionally independent. For a subset S of the four spatial faces, let \(G_S\) be the conditional moment of \(\prod_{p\in S} W_p(x)W_p(h)\). It is given by
\[
 \prod_{p\in S}(1+v\phi_p(x))
 \sum_{L\subseteq S}v^{|L|}(4/5)^{|\partial L|}
      \chi_{\partial L}(x)\,
      \mathbf1_{\forall e\in\partial L:\,x_e=y_e}.
\]
The contribution of all four **separate** square marks is exactly
\(\sum_{S}(zc^{-2})^{|S|}(1-z)^{4-|S|}G_S\).
Multiplying by the eight electric marks and summing over the eight native target states of each orbit gives the transfer. Representatives are identified by three plaquette parities and two cycle parities. For the exact slice mean \(c^{-2}=9\sqrt{97}/97\); calculations use the integer basis \(1,\sqrt{97}\). Balanced integer polynomial encoding is bounded before multiplication using coefficient \(\ell^1\) norms. The quadratic Routh routine forms the fraction-free rows of Hurwitz minors, checks every division in that basis, and determines signs by comparison of integer squares. The specialization \(\sqrt{97}\mapsto20\bmod101\) gives relatively prime polynomials with both degrees preserved for each case. Their resultant therefore cannot vanish in characteristic zero.

For each scalar the checker also evaluates two marked transfer entries by summing all 256 middle slices and all eight native target states, at signed parameters \(2/3\) and \(-1/3\). These entries agree with the character calculation, including the radical component for the finite-volume mean. Run `python3 ledger/evidence/YM-R74m/torus.py` from this plan directory. The rational brackets, sign-tested disk counts and direct masses are in `ledger/evidence/YM-R74m/torus.txt`.

## Not done / not checked

These disks have no uniform transverse-volume or running-coupling estimate. Finite-group Haar centering does not itself bound the cluster activities or the continued logarithm. A uniform continuation bound on a neighborhood of the physical segment remains open. The tested scalar families do not exhaust positive normalizations.

## Resume here

The finite tests are complete. A volume-uniform extension requires lower bounds on the distance from the physical segment to roots as the spatial torus grows, together with an upper bound for the continued logarithm.
