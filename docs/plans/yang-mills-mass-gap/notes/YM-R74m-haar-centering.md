# YM-R74m. Scalar normalization of the marks on a periodic time doubling

## Result

On the \(S_3\) commutator control of R71 and R73, dividing every fine spatial weight by its Haar mean \(3/2\) preserves the exact physical purity and restores convergence of the marked log defect at \(z=1\). In the original five-slab schedule, the nearest zero of the doubled polynomial moves from radius \(0.387389\ldots\) to between \(50733/32768\) and \(3171/2048\). For each of three schedules both normalized polynomials are zero-free on the closed unit disk, while both have zeros inside radius two. These are finite-volume statements about the auxiliary polynomials.

## Labels

- **Reproduced.** The disk counts, rational brackets, and native purities below were computed in exact arithmetic. An independent Cayley transform and Routh count agrees with the published R73 Schur–Cohn count in the original control.
- **Conjectured** under the program's truth standard. The general normalization identity and its scope are derived on paper below.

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

## Not done / not checked

These disks have no uniform transverse-volume or running-coupling estimate. Finite-group Haar centering does not itself bound the cluster activities or the continued logarithm. The torus test below is registered for a separate calculation.

## Resume here

On the \(2\times2\) periodic \(\mathbb Z_2\) torus take \(u=1/2,v=2/3\) and two slabs of width two. Compare the R73 plaquette normalization, the local root-mean-square plaquette normalization, and the exact spatial Haar mean distributed symmetrically over the four square marks. Preserve shared bridges, both global holonomies and the exact physical ratio.
