# YM-R428c L6e. A shared spin budget that preserves the full heat trace

## Result

The rectangular cutoff in [L6d](YM-R428c-wilson-thermal-cutoff.md)
charges every link for the largest spin it might need.
One can instead let the links of a **block** share an
integer budget. No spin multiplet is split. A configuration
using a large spin on one member of a block then has less
room on its other members.

Use the same ordinary isotropic periodic SU(2) Wilson
transfer, even spatial \(L\ge4\), \(E=3L^3\), \(\beta\ge1\),
integer \(p\ge2\). Fix \(0<\epsilon<1\) and \(b\ge0\).
The construction gives a projector P preserving gauges
and electric flux. For \(2\le t\le p\) integer,
\[
 1-\frac{\operatorname{Tr}(PTP)^t}{\operatorname{Tr}T^t}
 \le t\epsilon/p\quad (2\le t\le p),                           \tag{1}
\]
and for every ordered eigenvalue \(\lambda_i\ge e^{-b}\lambda_0\)
in the full or a sector list, with full vacuum threshold,
\[
 1\ge\mu_i/\lambda_i\ge1-\epsilon/p.                           \tag{2}
\]
Here \(\mu_i\) is its ordered compressed counterpart.
The uniterated vacuum loses at most \(\epsilon/p\) in
squared fidelity. Thus \((\mu_i/\lambda_i)^p\ge1-\epsilon\).

For blocks of m links with \(m\ge \log(Ep/\epsilon)+2b\),
the number of allowed product basis states **before Gauss
projection** is at most \((C\beta^{3/2})^m\).
For fixed nonzero target vacuum fidelity every such block
needs at least \((c\beta^{3/2})^m\) states, even permitting
an arbitrary basis on the block. This follows from L6a.
The same upper order holds for the geometric mean of
the block dimensions per link over the full slice when
the blocks have these sizes. In particular at
\(\beta\asymp\log L,\ p=L/2\) the rectangular scheme
requires order \(\beta^3\) states per link, while the
shared scheme has effective size of order \(\beta^{3/2}\)
per link in this precise sense.

These are statements about the dimensions of the
retained spaces. A single allowed link index can still
be large. The bond dimensions of a subsequent numerical
contraction need a separate analysis.

## 1. Blocks and a joint moment

Partition spatial links by their direction and the three
parities of their base coordinates, into 24 classes.
In one class the links have no common endpoints and no
common elementary spatial plaquette. Even L ensures the
same properties across the seam. Partition each class
into arbitrary nonempty blocks. Let M be the total
number of blocks. Groups of nearby links may be used.
Each block satisfies the forest and missing-link
conditions in [L6a](YM-R428c-wilson-schmidt.md).

For a block S of m links and \(\tau>0\), define
\[
 a_n(\tau)=\frac{1}{n+1}
             \sum_{j=-n,-n+2,\ldots,n}e^{2\tau j},
 \qquad A=6\beta(\cosh\tau-1).
\]
Write \(n_e\) for the simultaneous twice-spin labels.
Then
\[
 \mathbb E\prod_{e\in S} a_{n_e}(\tau)\le
 \begin{cases}
 e^{mA}&\rho_t=T^t/\operatorname{Tr}T^t,\quad t\ge2,\\
 e^{mA+2b}&\text{any unit physical vector in the window of (2)} .
 \end{cases}                                                    \tag{3}
\]
For the vacuum alone one can set \(b=0\).

To prove (3) use the shifts of L6d simultaneously.
Because each plaquette meets at most one marked link
on a given end face and distinct temporal weights
belong to the two ends, the modulus estimate factors
into the same bounds as for one shift. For the window
write \(v=Tw\), with \(\|w\|\le e^b/\lambda_0\).
This factor is paid **once** for the whole block.
The Fourier arguments on m independent circles use
the same compact contours as in L6d. After tracing
the complement, independent gauge transformations at
the distinct endpoints act by independent left and
right translations on every marked link. The reduced
density is scalar on each product of Peter–Weyl blocks,
which occur with multiplicity one on those link spaces.
Conditionally on the joint spin labels the magnetic
weights are therefore uniform on the product. We did
not assume that the spin labels themselves are independent.

## 2. A computable choice

Choose \(d=\lceil\sqrt\beta\rceil\),
\(z=1+1/d=e^\tau\) and an integer resolution \(s\ge1\),
for example \(s=8\). Then \(A=3\beta/[d(d+1)]\le3\).
Define the nonnegative integer cost
\[
 c_n=\lfloor\log_2(a_n(\tau)^s)\rfloor,\qquad
 K_m=\left\lceil\frac{s}{\log2}
             [mA+\log(Mp/\epsilon)+2b]\right\rceil .
\]
Because z is rational, the costs use only integer
comparisons of rational numbers to powers of two.
A directed upper integer for the ceiling is safe.
Keep the block precisely when \(\sum_{e\in S}c_{n_e}\le K_m\).
On any discarded configuration the product in (3)
is at least \(2^{(K_m+1)/s}\). Thus the loss is at
most \(\epsilon/(Mp)\) in each block for the indicated
states. The commuting union bound, the trace tangent
and the projected min–max argument of L6d give (1)
and (2). There is no need to infer state retention
from a few correlation functions.

The test permits any \(z>1\) and K with the same
moment inequality. One can intersect it with a
rectangular cutoff from L6d by splitting the error
between the two bounds. This may reduce the maximum
individual spin. A block counter taking the values
\(0,\ldots,K_m\) increments by \(c_n\) at each link.
Forbid overflow and sum over the final allowed value.
This is an exact tensor description of the mask
using \(K_m+1\) counter states. Center labels and
complete spin multiplets remain available.

## 3. Size of a block

The exact size is
\[
 D_m=\sum_{k=0}^{K_m}[u^k]
             \left(\sum_{n\ge0}(n+1)^2u^{c_n}\right)^m .
\]
At least a quarter of the magnetic weights have
\(j\ge n/2\), so \(a_n\ge e^{\tau n}/4\).
Also \(\tau\ge1/(d+1)\ge1/(3\sqrt\beta)\).
Consequently
\[
 \begin{split}
 D_m &\le 2^{K_m/s}
     \left(\sum_{n\ge0}(n+1)^2 2^{-c_n/s}\right)^m\\
 &\le 2^{K_m/s}
     \left(8\sum_{n\ge0}(n+1)^2 e^{-\tau n}\right)^m\\
 &\le (C\beta^{3/2})^m\,(Mp/\epsilon)e^{2b}.
 \end{split}
\]
The last series is \((1+e^{-\tau})/(1-e^{-\tau})^3\).
This proves the claimed size, with a universal
enlargement of C under the stated lower bound on m.
It also proves that only finitely many spins fit.
When each class contains at least
\(m_0=\lceil\log(Ep/\epsilon)+2b\rceil\) links one can
split it into blocks with \(m_0\le m<2m_0\) by merging
a final short remainder. These conditions hold eventually
at any polynomial time and inverse-polynomial tolerance
with bounded b. For smaller systems the displayed
bound with its explicit prefactor still applies.

For the converse, a normalized vector in the retained
product of block spaces lies in a space of dimension
\(D_m\) on any one block tensored with its complement.
Taking the normalized projected vacuum and applying
(1) of L6a shows \(D_m\ge f(\beta^{3/2}/C')^m\)
whenever squared fidelity at least f is required.
The upper proof and trace control are independent of
that lower-bound argument.

## 4. Interpreting the approximation

For a cost \(2\log Z_q-\log Z_{2q}\) use \(p=2q\)
and the same P at both times. By (1), if \(q\ge2\)
the signed change lies in
\([2\log(1-\epsilon/2),-\log(1-\epsilon)]\).
No sign is assigned to the change in the ratio.
This controls the part of the error from discarded
electric states alone. The magnetic factors, finite
arithmetic and any contraction of the resulting
network still need individual error budgets.
