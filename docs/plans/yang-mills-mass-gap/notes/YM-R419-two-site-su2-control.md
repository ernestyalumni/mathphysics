# YM-R419. Two-site periodic SU(2) transfer controls

## Result

The \((1,1,2)\) spatial torus has six positive links, including two distinct intersite bonds. Keeping \(j=0,1/2\) on each link gives 125 gauge-invariant states. In the order \(e_x+2e_y+4e_z\), the eight center-sector dimensions are \(7,6,6,6,34,24,24,18\). At zero spatial coupling the retained trace is given exactly by a short polynomial in the first electric weight to the \(n\)-th power. This provides a gauge-specific benchmark for a transfer assembled using the Haar projectors of YM-R415. Section 3 gives a way to bound magnetic leakage without requiring the compressed matrix to stay diagonal.

## Labels

The rank and trace formulas are paper derivations using the SU(2) tensor product rule. The numerical test design awaits an independent source review. There is no device run or interacting two-site trace enclosure in this packet.

## Evidence

### 1. Graph, gauge projection, and parities

At each of the two sites there are two self-loops, one along \(x\) and one along \(y\). The positive z bond based at site 0 and the positive z bond based at site 1 are different links. A selected \(j=1/2\) loop gives two spin factors at its site, while a selected z bond gives one at each site. A trivalent or higher-valence projector includes incoming duals, which are identified with the defining representation by the invariant epsilon. This is the orientation tested separately in YM-R415.

Let \(b\) be the number of selected z bonds, \(b\in\{0,1,2\}\). If \(b=1\), both vertices have an odd number of fundamental factors and the physical block vanishes. If \(b\) is even and there are \(a_i\) selected loops at vertex \(i\), the spin-zero dimension at that vertex is
\[
 C_{a_i+b/2}=\binom{2a_i+b}{a_i+b/2}-\binom{2a_i+b}{a_i+b/2-1}.
\]
This counts zero-weight vectors minus weight-one vectors. Every integer-spin irreducible summand except the trivial one contributes to both weights. The multiplicities on the two vertices multiply, since after grouping the left and right endpoint indices the vertex gauge groups act on separate tensor factors. For \(b=0\) the summed local dimension is \(1+2+2=5\). For \(b=2\) it is \(1+4+5=10\). Thus the total is \(5^2+10^2=125\).

The x and y center parities are the two bitwise XORs of the corresponding loop selections at the two sites. The z center acts on just the bonds crossing one seam, which here means one of the two z bonds. The viable values \(b=0,2\) correspond to \(e_z=0,1\). A test which flips both z bonds would hide the four \(e_z=1\) sectors.

### 2. Exact electric-only trace polynomials

At zero spatial coupling let \(u=[I_2(t)/I_1(t)]^n\). Normalize the electric constant eigenvalue to one. A selected link contributes one factor of \(u\). For local x-y bit order \(00,10,01,11\), define the row weights
\[
 f_0=(1,u,u,2u^2),\qquad f_1=(1,2u,2u,5u^2).
\]
Each includes the corresponding vertex invariant dimension. For the sector with x-y parity \(e\) and z parity \(h\), the exact retained period trace is
\[
 Z_{n,\mathrm{lo}}(e,h)=u^{2h}\sum_{a\in\{0,1\}^2} f_h(a)f_h(a\mathbin{\oplus}e).
\]
The prefactor supplies both selected intersite bonds when \(h=1\). Evaluating gives:

| \(e_x,e_y\) | \(h=0\) | \(h=1\), after factoring \(u^2\) |
|---|---|---|
| 00 | \(1+2u^2+4u^4\) | \(1+8u^2+25u^4\) |
| 10 or 01 | \(2u+4u^3\) | \(4u+20u^3\) |
| 11 | \(6u^2\) | \(18u^2\) |

Put \(u=1\) for the rank controls. At positive electric coupling and zero spatial coupling these sector traces are exact for the **retained** block. The total is
\[
 (1+2u+2u^2)^2+u^2(1+4u+5u^2)^2.
\]
In particular it gives a period-2 and period-4 matrix-free reference for the next implementation. Removing either distinct positive z bond would remove all \(h=1\) retained states and reduce the rank to 25; this is a sharp negative control for the lattice assembly.

### 3. Activating the magnetic plaquettes

For the two sites \(i\), the spatial plaquettes include the two x-y commutators and the four x-z or y-z plaquettes. For \(a=x,y\) and \(j\) the other site, the latter use
\[
 U_{a,i} U_{z,i} U_{a,j}^{-1} U_{z,i}^{-1}.
\]
The two z bonds appear in different indexed plaquettes. Use \(W=\exp[-s\sum_p(1-\operatorname{ReTr}U_p/2)]\), and represent the transfer by \(D^{1/2} W D^{1/2}\). Use the same retained orthogonal projection \(P\) on both time faces. The compressed transfer is positive. There is no one-site diagonal simplification available without a separate symmetry argument.

The complete retained magnetic matrices \(PWP\) and \(PW^2P\) give the following complement estimate, with \(Q=1-P\), \(D_{\rm lo}=PDP\), \(D_{\rm hi}=QDQ\) and \(\|D_{\rm hi}\|\le\eta\):
\[
 \big\|Q D^{1/2} W D^{1/2} P\big\|_{\rm HS}^2
 \le \eta\,\operatorname{Tr}\big[D_{\rm lo}\{PW^2P-(PWP)^2\}\big].
\]
Indeed the left is bounded by \(\eta\|QWP D_{\rm lo}^{1/2}\|_{\rm HS}^2\), and the expression in braces is \(PWQWP\). Relative to a statewise variance bound this uses all retained matrix elements. To enclose it numerically, work in an orthonormal electric basis and subtract lower bounds on the weighted squared absolute entries of \(PWP\) from an upper bound on \(\operatorname{Tr}(D_{\rm lo}PW^2P)\). Squaring a lower matrix bound in the operator order would need a separate argument and is avoided here.

An exact polynomial enclosure for the magnetic weights can use \(W=e^{-12s}e^z\) with \(0\le z=s(6+\sum_p \operatorname{ReTr}U_p/2)\le12s\). This is the positive Taylor approach of YM-R124. Use a consistent shift for every moment; in particular \(W^2\) has twice the shift in the exponent. The high-high block still satisfies \(QAQ\le D_{\rm hi}\). For the finite part of its trace upper bound at any electric cutoff, use the product of the two vertex invariant multiplicities. Compute each multiplicity by iterated SU(2) addition over the incident spins, counting self-loops twice at the same vertex and each intersite endpoint once. For the infinite remainder the unprojected product of squared link dimensions supplies an upper bound; use the single-link factorial tail as in YM-R418. This last bound is a local test design. Its effectiveness on larger physical slices is open.

## Not done / not checked

GAP: No compressed magnetic transfer matrix has been contracted on this graph. The next experiment should freeze the eight sector polynomials, the missing-bond and wrong-seam controls, and upper budgets for both leakage and the omitted trace before judging a nonzero spatial coupling. The small collapsed geometry still cannot supply the physical scale or volume uniformity needed for the mass gap.
