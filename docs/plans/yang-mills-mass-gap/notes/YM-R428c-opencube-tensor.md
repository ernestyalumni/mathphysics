# YM-R428c K5c1. An exact SU(2) transfer calculation on the six faces of one cube

## Result and scope

For an open spatial cube take all 12 oriented links with
independent probability Haar measure and impose gauge
invariance at all eight vertices. Use the rotor normalization
of K1 and R100, with a dimensionless Hamiltonian
\[
 H=K-\frac{u}{2}S,\qquad
 2K=\sum_e i_e(i_e+2),\qquad S=\sum_{f=0}^5\chi_f .
\]
Here \(i_e\) is twice the spin on link \(e\) and \(\chi_f\)
is the real fundamental trace around an elementary square.
This geometry also appears in R80a. It has no periodic
windings. It is a fixed-mesh, open-boundary control for
later basis and spectral estimates.

All 687,912 directed transition records and 30,388 labels
match between a polynomial calculation on an ARM CPU and
two runs of the same frozen CUDA kernel on
the RTX 3060 and RTX 3070. Of the transitions, 215,328
are negative. A separate surface integral agrees on all
946 upper-triangular entries of both the ordinary and the
kinetic Gram matrices. These 1,892 scalars are exact for
the original uncut rotor functions in the stated geometry.
The finite matrix alone gives no such guarantee for
arbitrary spectral or thermal observables.

In particular,
\[
 \langle 1,S^6 1\rangle=2775=2730+45.
\]
The last term is the first correction from the closed
surface. Replacing the six faces by independent SU(2)
variables misses it.

## Derivation of the rational tensor

Use the axes, cyclic order and even-to-odd orientations
in the registration. Write \([AB]=A_+B_- - A_-B_+\).
At each trivalent vertex with ordered labels \(A,B,C\),
let \(h=(A+B+C)/2\) and \(x=h-C,y=h-A,z=h-B\).
The invariant is the normalized spinor polynomial
\[
 P=[AB]^x[BC]^y[CA]^z,\qquad
 N=\|P\|^2=(h+1)!\,x!\,y!\,z!.
\]
The monomial norm squared is the product of factorials of
the six exponents. For example, the adjoint of multiplication
by \([AB]\) is the alternating second derivative.
On \(P\) it extracts \(x(h+1)\) times the polynomial with
one fewer \([AB]\), by differentiating the brackets. Iteration
and cyclic permutation give the stated norm. The triangle
and parity conditions are exactly \(x,y,z\) nonnegative
integers. Each allowed vertex has a one-dimensional invariant.

Use \(\sqrt{i+1}\) times a matrix coefficient on each
edge, contract the normalized invariant on even vertices
and its dual on odd vertices, and call the resulting
orthonormal basis \(\Phi_I\). All local coefficients here
are real. An elementary square of unit labels and no
other spins gives \(+\chi_f\). The normalized bivalent
brackets cancel the edge normalizations and contraction
with the alternating form inverts the two reversed
fundamental links. Equivalently, the unique normalized
invariant with those labels has sign fixed at the identity,
where the four cyclic brackets contract to \(+2\).

Tensoring degree \(A\) with one fundamental has an upward
component given by multiplication by \(A_+,A_-\) and a
downward component by \(-\partial_{A_-},\partial_{A_+}\),
in both cases divided by \(\sqrt{A+1}\). These are the
two coisometries, as follows from the multiplication and
derivative adjunction, Euler degree and the vanishing
of the mixed alternating product. Write their numerators
as \(O_A^+,O_A^-\) with the move understood. For the
two moving labels at a corner, the normalized contraction
with the inserted invariant is
\[
 \frac{(O_A^+ O_B^- - O_A^- O_B^+)P}{\sqrt{2(A+1)(B+1)N}} .
\]
The numerator is \(k P'\) with
\[
\begin{array}{c|rrrr}
  \text{move}&++&--&+-&-+\\ \hline
  k&1&x(h+1)&-y&z\\
  kN'/N&(x+1)(h+2)&1&-(z+1)&y+1 .
\end{array}
\]
A forbidden target gives zero. The mixed signs follow,
for example, by replacing one occurrence of \(B\) by
\(A\) in \([BC]\) to get \(-[CA]\).

Each moving edge contributes the matrix coefficient
normalization \(\sqrt{2d/d'}\), with \(d=i+1\).
Combining the four corner overlaps and these factors gives
\(\prod_v k_v\sqrt{N'_v/N_v}/\prod_e\sqrt{d_e d'_e}\)
on the affected corners and edges. Now set
\[
 R_I=\prod_e d_e/\prod_v N_v,\qquad b_I=\sqrt{R_I}\Phi_I.
\]
The matrix in the \(b_I\) basis has rational coordinates
\[
 (\chi_f)_{I'I}=\frac{\prod_{v\in f}(k_vN'_v/N_v)}
                        {\prod_{e\in f} d'_e},\qquad
 R_{I'}(\chi_f)_{I'I}=R_I(\chi_f)_{II'} .
\]
The last identity follows also by corner adjunction. Each
mixed corner reverses with a minus sign and the number
of mixed corners on a cycle is even. The CPU reader
computes the entire polynomial for each move and checks
its proportionality, norm and adjoint, with no table
of preassigned factors. The final reducer checks the
weighted adjoint on every stored row.

## Completeness of the scalar test

Each allowed word with \(\sum i_e\le24\) has labels
at most six. Pair its strands at each vertex between
distinct incident edges using \(x,y,z\). The result is
a union of closed nonbacktracking walks. Consecutive
traversals of the same unoriented edge, cyclically along
one walk, are at least four steps apart. This follows
from bipartiteness, simplicity and no backtracking,
including when that edge is visited just once. Thus
\(4i_e\le\sum i_e\). Degree counts give the following
additional checks.

| Total degree | 0 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rank | 1 | 6 | 16 | 27 | 108 | 210 | 480 | 1074 | 2112 | 4134 | 7944 | 14276 |

Let \(v_0=1,\ v_a=\chi_{a-1}\) for \(1\le a\le6\).
Columns \(7l+a\) are \(S^lv_a\) for \(0\le l\le5\).
The last is \(S^6\). Every intermediate vector stays
in this set of labels because one move raises total
degree by at most four. Inserting \(2K\) preserves support.

The CUDA contraction works modulo 17 consecutive primes
starting with 1000000007, using a sparse incoming-row
matrix and the metric \(R\). With \(D=420^4\), multiplication
by \(DS\) has integer entries. In each tested form the
left powers can be transferred onto the right argument
by weighted adjunction. The remaining starting row has
metric one. Hence \(D^{l+r}\) clears the scalar denominator.
The absolute bound \(192(12D)^{12}\) follows from
\(\|S\|\le12,\ 2K\le 8\sum i_e\le192\) on this span and
unit starting vectors. Twice this bound has 470 bits,
below the 509-bit CRT modulus. The two devices agree on
16,082 residue pairs before centered reconstruction.

## Independent integration on the sphere

Orient the faces consistently. Expand each class function
in SU(2) characters, with coefficients \(c_{f,i}\).
A common link integrates the two traces by Haar orthogonality
with factor \(1/(i+1)\). Equivalently, expand all edge
matrix indices. The twelve edge integrations require equal
labels across neighbors, and the eight vertex sums each
return a factor \(i+1\). This yields
\[
 \int\prod_f F_f=\sum_i\frac{\prod_f c_{f,i}}{(i+1)^4}.
\]
For \(\chi^n\) the coefficients follow from the nearest
neighbor fusion recurrence with \(i=-1\) excluded.
At order six the additional equal-label term uses one
fundamental on each face, with \(6!/2^4=45\).

For the kinetic matrix the second reader differentiates
the powers before integration. The gradient pairing
\(\Gamma_{ff}\) is \(4(4-\chi_f^2)\). Opposite faces give
zero, and a common link of adjacent faces gives
\(\Gamma_{fg}=2\chi_{\partial(f\cup g)}-\chi_f\chi_g\)
by the Pauli completeness identity on \(AU,U^{-1}B\).
Convolve those faces first, multiply by the perimeter
character, then integrate the remaining five class
functions with exponent three. This reader uses no spin
network graph or CRT residues.

The vacuum even moments at orders 0 through 12 are
\(1,6,102,2775,101724,4599252,242878812\). All odd
moments tested vanish. The vacuum kinetic form with
powers 2 and 2 is \(1632=16\cdot102\). At powers 1 and
3, distinct adjacent and opposite marks give respectively
\(4725/4\) and \(1179\). Omitting the metric changes
333 pairs in the first field. Making every coefficient
positive changes 231. Single-rule invalid label fixtures,
a vacuum-to-square test for the dimension convention,
the kinetic insertion and the closed-surface term reject
the other registered defects. All five predictions pass.

## Reproduction

Use the K5c1 evidence directory `ledger/evidence/YM-R428c/opencube`.
The design is pinned at `8c9fa7af`, independent spinor code at
`05a1e00b`, graph and surface code at `5c4b13cf` and the
contraction and comparison at `3860335c`. Build the C++17
reader and the two CUDA C++17 sources separately, with
`-arch=sm_86` for the two cards here. Use fresh output
filenames. On each GPU host run `graph LABEL.bin CARD >LABEL.txt`
then `moments LABEL.bin CARD LABEL.ctrl >LABEL.mod` with a
unique device name substring. The CPU command is
`independent mac.bin >mac.txt`. Use labels `desktop` and
`laptop` for the cards and `mac` for the independent graph.
Save only the first field of each SHA-256 of a binary as
`LABEL.digest` on its own line. Gather the three text files
and digests, both modular and control streams and the desktop
binary. Run `python3 surface.py >surface.txt` then
`python3 reduce.py >verify.log` in that output directory.
Compare the manifest and the small exact table `moments.txt`.
The table is a convenient test fixture for other methods.

A physical mass claim still needs control of geometry,
the full spectral complement, spatial refinements and
the scaling of observables in physical units. None of the
finite moment identities supplies those steps.
