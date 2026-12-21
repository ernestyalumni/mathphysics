# N41 E1/E2 prospective cap-two and cap-three physical common-frame contraction

The completed D0c cap-one fixture result and C0 rim-error
certificate establish useful controls. The next obstruction
is computational: the total Casimir spin tensor of degree
8K in a shared-frame two-replica moment becomes enormous
at cap two. The new E0 SU(2) rational recoupling primitive
uses only local irreducible matrix coefficients and their
highest-vector product channels. This design specifies
a bounded transition to real code, without authorizing a
measurement or promising the size of the final proof.

## 1. Exact local open-corner representation

For physical rim cutoff K the expansion is

    p_K(U)=sum_(n<=K) d_n alpha_n^2 chi_n(U).

For each triple (a,b,c) of rim twice-spins on 12,13,23,
fix their representations V_a,V_b,V_c. Evaluate the
input quaternion matrices D^n(x) exactly once per
fixture. The three rim trace factors form a contraction
with open matrix indices on Y12,Y13,Y23, and g factors:

    12: D^a(x12) D^a(Y12^-1) D^a(g^-1) D^a(n2^-1)
    13: D^b(x13) D^b(Y13^-1) D^b(g^-1) D^b(n3^-1)
    23: D^c(x23) D^c(n2) D^c(g) D^c(Y23^-1)
                                          D^c(g^-1) D^c(n3^-1).

Use the E0 inverse-entry orientation and exact
central pair tensor to integrate the two occurrences
of n2 on rims 12,23, and n3 on rims 13,23. Their
degrees are at most 2K; every allowed channel is
retained. Keep the resulting local tensor open on
the four g representation factors and the three
Y matrix-entry indices. The four g factors can
be recoupled by first joining the inverse entries
from 12 and 13, and joining the two entries from
23 (using the inverse map), then joining these two
intermediate channels. All pair output channels
and their weights are explicit from E0. The final
g spin can be as large as a+b+2c <=4K. Sum all
ways yielding an identical final g matrix coefficient.
This avoids forming Cartesian polynomial terms of
total degree 4K across the whole three-rim word.

Each label block of H_g can therefore be stored as
coefficients in

    D^a_(i,j)(Y12) D^b_(k,l)(Y13) D^c_(s,t)(Y23)
                                D^r_(u,v)(g),

with the three fixed rim labels and all r<=4K.
Convert the inverse Y entries via the same exact
orientation map. Multiply each block's electric
factor d_a d_b d_c alpha_a^2 alpha_b^2 alpha_c^2.
Do not impose one common local spin cap on r or
any of the intermediate g and vertex channels.
A zero electric label reduces to the constant
matrix and supplies the cap-one and two-face
regression controls.

## 2. Memory and factored two-replica bilinears

Let B(K)=sum_(n=0)^K (n+1)^2, the one-chord Fourier
matrix basis size. Even before any coefficient sparsity,
the dimensions are:

| K | B(K)^3 output basis | B(4K) shared basis | Dense H entries |
|---:|---:|---:|---:|
| 1 | 125 | 55 | 6875 |
| 2 | 2744 | 285 | 782040 |
| 3 | 27000 | 819 | 22113000 |
| 5 | 753571 | 3311 | 2495073581 |

A dense H at cap five would already consume about
20 GB with two uint32 modular lanes per complex
coefficient—before workspaces and multiple primes.
Do not allocate this table. At cap three the analogous
dense complex array is about 177 MB per prime; at
cap two about 6.3 MB, before workspaces. Exact
Python rational objects are much larger. Label-block
storage is essential: a single worst cap-three block
has at most 4096*819=3354624 complex coefficients,
about 27 MB per prime. At cap five one worst block
still has at most 46656*3311=154478016 coefficients,
about 1.24 GB per prime, and should be further tiled
over g spins or output weights. These are upper
bounds for potential dense arrays, not observed
occupancies.

The one-chord magnetic bilinear Gram W maps matrix
coefficients of all retained n,m by the E0 central
pair tensor. The full W_y is a tensor product of
three such local Gram matrices. Likewise the shared
g-law Gram G_g uses E0 pair coefficients for spins
up to 4K each, with central output channel up to 8K.
For H represented as a matrix of Y coefficients
by g coefficients, U and V of D0b are respectively

    U=(H m_g)^T W_y (H m_g),
    V=sum_(a,b,r,s) H_(a,r) H_(b,s) (W_y)_(a,b) (G_g)_(r,s),

where m_g is the central mean vector.
Apply W_y as three consecutive one-chord contractions,
and G_g as the fourth axis contraction, then take
the bilinear sum. Do not create a dense W_y: the full
cap-three output Gram would have 729 million entries.
Use the constant-feature Gram column for m_y and
M,Z as already derived. These are algebraic bilateral
moments; no conjugation is inserted since the real
kernel itself enters both replicas. Gaussian-rational
coefficients occur only in the fixed spin basis.

For U0,V0 transform each chord matrix-entry function
under conjugation. The representation
End(V_n) is V_n tensor dual(V_n), with color spins
r_i=0,2,...,2n, each once. The dual can be identified
with V_n by the oriented alternating tensor.
Use the same E0 intertwiner and dual map for the
local color-channel basis. Under the magnetic
central law the local Gram pairs only matching
color spins and dual weights, by Schur's lemma.
Consequently a color-basis implementation can
contract label mixtures at fixed color channels
without forming dense local weight tables.
The common Haar rotation selects the single
trivalent singlet in the product color spaces
whenever their three labels are triangle admissible.
Do not separately project each chord.
For each rim-label triple the invariant color
basis has at most (a+1)(b+1)(c+1) entries;
across all rim labels its dimension is at most
[sum_(n<=K)(n+1)]^3, i.e. 216 at K=2,
1000 at K=3, and 9261 at K=5.
Thus the projected H representation for U0,V0
can be much smaller than the open H. The central
magnetic W commutes with this common projection.
The exact label/color contraction, including
its invariant pairing normalization, must be
separately validated before use.

### Explicit rational conjugation basis

Let t_i=(-1)^i binom(n,i). In the E0 normalization
the orientation identity is
D^n(r^-1)_bj=(t_b/t_j)D^n(r)_(n-j,n-b).
For the CG embeddings/duals C_R,B_R of V_n tensor V_n,
define the local color functions

    f^n_(R,B)(Y)=sum_(a,b) B_R[B,(a,n-b)] t_b D^n_ab(Y).

Then the conjugation action and exact inverse basis
transform are

    f^n_(R,A)(r Y r^-1)
                      = sum_B D^R_AB(r) f^n_(R,B)(Y);
    D^n_ij(Y) = t_j^-1 sum_(R,A)
                      C_R[(i,n-j),A] f^n_(R,A)(Y).

To establish these, expand
D^n(rYr^-1)_ij and substitute the orientation formula
for the last spin matrix. Recouple the two forward r
matrices by E0. The factor t_b/t_j separates between
the dual and forward channel. The two basis maps
are inverse because the mixed product resolution is
sum C_R B_R=I. The first line also follows by
contracting B_R with C_S, which vanishes unless R=S.
Every color spin R is even, since n tensor n gives
0,2,...,2n. This transform validates explicitly which
basis metric enters the modular ABI.

For the three color spaces V_(R1),V_(R2),V_(R3),
if their triples are admissible, one nonzero singlet
vector is

    I_(A1,A2,A3) =
       sum_p C^(R1,R2)_(R3)[(A1,A2),p]
                        C^(R3,R3)_0[(p,A3),0].

It spans the singlet since both coupling spaces
are multiplicity one. Its dual J is the transpose
times the product basis metric, divided by
<I,I> in that metric. The Haar projector acting
on the triple D^Ri is I J. Thus for any H color
coefficient array h_A(g) at fixed rim-label and
color triple, the common projected H has the
form

    projected function =
         [sum_A h_A(g) I_A] sum_B J_B product_i f^ni_(Ri,Bi).

Only the scalar in brackets, with its shared
g matrix labels, is needed in the compact
projected tensor. The (P\)-projected magnetic Gram
is determined by the same E0 central pair
coefficients and these local basis transforms.
Because the actual magnetic law is invariant
under common conjugation, the projection is
self-adjoint with respect to its bilinear form;
U0,V0 can equivalently contract two projected
H tensors. This retains the one shared rotation
and all mixed color-singlet contributions.

A first cap-one regression can expand the projected
color tensor back to the unprojected Y basis and
compare to the existing D0b Haar rotation.
For larger caps the compressed invariant coefficient
and projected Gram constitute a smaller host/device
ABI. All local CG and dual factors remain rational;
a dedicated exact comparison of the basis maps and
common projector must precede production use.

## 3. Bounded implementation packets

E0 (separate frozen source): rational product
recoupling, intermediate channel validation, and
central-moment independent comparison.

E1a: build H blocks for cap one using E0 instead
of the D0b Casimir polynomial engine. Start with
formal coefficients and all ten D0b fixtures.
Output the same six raw moments and require
independent exact agreement with the sealed 180
D0b fields. Then reproduce the physical D0c 60
rational fields with its unchanged coefficient
grid; this is a separately registered regression.
Record actual nonzero coefficient counts, peak
label-block sizes, wall time and memory. These
measurements determine which cap-two work is
practical. No new run before independent freeze.

E1b: cap two CPU modular or exact rational H
assembly. First use one/two-rim subsets (where
the nonshared frames separately integrate), and
test the complete theta formula with shared
intermediate spin up to four. Select at most
three full-three-rim fixtures initially (flat,
orthogonal, rational). Use independent Cartesian
or recoupled direct local tensor validation
on the same fixed keys. Record signed moment
coefficients and the six raw moments; preserve
time or memory stops. Only after this prototype
passes should a full physical cap-two fixture
table be considered.

E2: use the separately verified modular GPU
axis-contraction primitive when available.
Generate E0 rational sparse products and dual
maps once, convert exact numerator/denominator
to each registered 31-bit modular prime, and
evaluate the tensor label blocks and factored
bilinears on device. A thread block can own
one fixture, one moment type, one source/target
label block and one prime. Use deterministic
partial reductions to produce scalar residues
without retaining a dense full magnetic Gram.
The exact local product weights and magnetic
selection rules stay identical to the CPU
validated E1 data. Stream across prime and
label-block axes; apply the common rotation
in the color-channel basis. Independently
verify every small pilot output, including
the missing J=2 and relative-frame controls,
before a larger cap-three acquisition.

For reconstruction choose a common cleared
denominator for each scalar moment, including
all recoupling, orientation, fixed input and
rounded coefficient denominators. Register an
a priori absolute numerator upper B from sums
of absolute local tensor products over its
entire contraction, not from observed residues.
Each modular prime must avoid the denominator;
the product of moduli must exceed 2B for unique
signed reconstruction. Preserve all primes and
the exact signed CRT result. Do not set a prime
count from a floating estimate of cancellation.
If this bound makes cap-three modular work
too costly, retain the exact CPU cap-two
result and redesign the contraction or
rounding before extending.

## 4. Directed physical coefficient rounding for K>=2

For a cap-K physical diagnostic use central
Fourier coefficients through N=8K, with
independently regenerated positive Bessel
intervals and lower 20-decimal rational grid
as in D0c. The degree bound follows from
the four g factors in one replica and the
two-replica same-frame moment. Nonshared
frame channels and Y output pairing require
at most 2K, and the common rotation is exact
Haar. This leaves all higher true central
coefficients unchanged in the signed law
comparison.

The D0c error bound extends economically:
at beta=11949/5000, the bounds from N41
section 2 imply

    sum_(n>=0) d_n^2 alpha_n^2 < 3,
    sum_(n>=1) d_n^2 alpha_n < 6.

Indeed the first series through n=3 is at most
1+1+.2916+.04; the factorial tail from n=4
starts at 25*.01728^2 with consecutive ratio
<=.0576, and is below .008.
For the second series the first three
nonconstant contributions are <=2+1.62+.8;
the factorial tail from n=4 starts at
25*.01728=.432 with consecutive ratio <=.288,
and is below .607. Both stated coarse bounds
hold. Lower-grid rounded coefficients obey
0<=ctilde_n<=alpha_n, and their error is
delta<=2e-20 by the same coefficient
enclosure procedure, independently checked
through N. Consequently |p_K|,|ptilde_K|<3
and |p_K-ptilde_K|<=12 delta.

Let D_N=sum_(n=1)^N (n+1)^2. Perturb each
central law as in D0c by the finite character
correction for the first N coefficients;
its L1 change is <=D_N delta. For each raw
moment the same bound of six rim factors
and eleven central laws gives

    epsilon_K = 6*12*delta*3^5
                  +3^6*((1+D_N delta)^11-1).

For K=2,3, this yields a useful tiny absolute
coefficient error compared with the C0
omitted-rim bounds. The rational error formula
must be checked after source freeze. Charge
the omitted rim error separately: C0 provides
full-row and same-replica moment bounds of
.797456 at K=2, .051205 at K=3,
.002262 at K=4, and .000072745 at K=5.
Cap-two or cap-three physical diagnostics
measure sensitivity to the regulator,
not enough by themselves for a uniform sign.
The mean denominator must be enclosed
directly before forming any ratios; do not
reuse the cap-one positivity estimate without
proving it at the new cap.

Each E1/E2 execution requires its own finite source,
input keys, control predictions, resource caps, and
independent reader freeze before acquisition. This
design does not authorize GPU work or a new numerical
measurement.
