# YM-R477. A massless Maxwell control for marked concentration

The marked spectral concentration criterion of R471a must fail for
free Maxwell theory on the positive-energy band of any fixed
physical width. Here the negative control can be computed exactly
up to a one-dimensional shell reduction. It exercises the marked
weight, rather than the unmarked vacuum fraction.

## The explicit word measure

Use a spatial continuum torus of side \(\ell=2\pi R\), transverse
photons with \(k=n/R\), \(n\in\mathbb Z^3\setminus\{0\}\),
and \(\omega=|k|\). Work in the sector with the constant modes
removed. They make no contribution to the magnetic field. A
finite radial cutoff can be removed at each \(R\). For the
magnetic components at a fixed spatial point the Euclidean
two-point kernel at positive time \(t\) is
\[
 G_{ij}(t)=\frac1{2\ell^3}\sum_{k\ne0}
       \omega e^{-t\omega}\left(\delta_{ij}-\frac{k_i k_j}{|k|^2}\right).
\]
Cubic symmetry at each radius makes the matrix scalar,
with diagonal \((3\ell^3)^{-1}\sum_{k\ne0}\omega e^{-t\omega}\).
For the normal-ordered magnetic action
\(O=\sum_i :B_i^2:\), Wick gives
\[
       \langle O(t)O(0)\rangle
           =\frac2{3\ell^6}\left(\sum_{k\ne0}\omega e^{-t\omega}\right)^2 .
\]
At delay \(d>0\), the pure vacuum-directed positive measure
therefore puts weight
\[
     \frac2{3\ell^6}\,\omega_k\omega_l e^{-d(\omega_k+\omega_l)}
\]
on \(E=\omega_k+\omega_l\) for every ordered pair of nonzero
modes after grouping the transverse polarizations by radii.

For thermal period \(P=\kappa R\) with \(\kappa>0\),
the full partition normalized by its vacuum is
\(\prod_{n\ne0}(1-e^{-\kappa|n|})^{-2}\), bounded
independently of \(R\) and of the radial cutoff. The thermal
positive reflected measure includes the vacuum-directed
submeasure above divided by this partition. Other positive
thermal terms cannot cancel it. For this control the fixed
physical band uses only finitely many modes at each \(R\).

## Failure of fixed-rank concentration

The infinite-volume vacuum correlation is
\(6/(\pi^4t^8)\). To see this, the momentum integral of
\(|k|e^{-t|k|}\) with measure \(d^3k/(2\pi)^3\) is
\(3/(\pi^2 t^4)\). Therefore the vacuum marked measure at
delay \(d\) converges locally to a measure of density
\[
                       \frac{E^7 e^{-dE}}{840\pi^4},\qquad E>0.
\]
This density is positive throughout every interior energy
interval. Equivalently, use the two radial Riemann sums
for the ordered pair. A finite interval indicator is a
Riemann-integrable cut since its energy boundary has zero
six-dimensional volume.

For an interval of length \(w\) in a fixed bounded band,
the finite vacuum weight is at most \(C(w+1/R)\) uniformly
in its position. Indeed, there are \(O(R^3)\) possible
first momenta in the bounded ball. For each first momentum,
the second lies in a spherical shell of thickness \(w\).
Surround each grid point in that shell by its disjoint
momentum cube. The combined volume is bounded by a larger
shell of thickness \(w+C/R\), giving
\(O(R^3(w+1/R))\) second momenta. The weights on the
bounded band are \(O(R^{-6})\). A fixed number of shrinking
intervals thus captures a vanishing fraction of this
submeasure, while the full weight on the band stays
bounded below. Positivity of the remaining temperature
terms proves failure of R471a (3) on this massless control.

A finite paired-spectrum list at one volume can capture
all of the weights there. The requirement that its length
stay bounded as the intervals shrink is what excludes the
massless continuum example.

**Status.** Analytic soluble control. The magnetic word is
the free Maxwell Wick square, not a substitute for an
interacting Wilson insertion. The numerical shell check
below is an arithmetic control of this example.

## Exact shell calibration

The two RTX programs and the independent Kimi recurrence on the Mac
agreed byte for byte on 262,145 shell counts and 480 ordered pair
counts, canonical SHA-256
`100c872236d92c43f9604aac9b76a948defb612d4d1a54eff982d1da5383c0d6`.
The independent shell computation uses Jacobi's two-square formula
as stated in NIST DLMF section 27.13. The directed weight rows have
SHA-256
`99143da6302a36f5f3a291c04b2b576b2bfc6e72db01de7febdcec4f7055e55c`.
The two prescribed R64 gates passed.

At R64 the vacuum mass on [4,8) is enclosed by
[.03054574690, .03054574834]. The infinite-volume integral
is approximately .03054574698046. Any interval of width at most
1/R meets the interiors of at most two adjacent bins. Summing the
largest directed two-bin bound seven times gives a relative band
mass at most .065728. At R8, 16, 32 and 64 the single-interval
relative upper bounds are respectively .075095, .037555,
.018779 and .009390. This checks that the fixed number of
shrinking intervals loses the marked weight in the massless
model. The computed directed rows are archived under R477a.
