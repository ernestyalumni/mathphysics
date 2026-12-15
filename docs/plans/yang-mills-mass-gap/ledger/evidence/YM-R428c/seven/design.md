# K5c4a registration. Seven physical columns for a propagating open-cube basis

Use the single open spatial SU(2) cube and signed trivalent
basis K5c1 8745f2a9, M=S/2, H=K-uM. This is a fixed-rank
comparison of possible input tensors. The complete spectrum
through its first seven states was enclosed in K5c3. Neither
the eigenvalues nor fitted eigenvectors from K5c3 are inputs
to these four constructions. Thermal, adaptation and spectral
decision rules will have a separate preregistration.

## Families

Let w_s be the vacuum G (1 in word zero), then face
combinations A=(1,1,1,1,1,1), E=(1,1,-1,-1,0,0),
T=(1,-1,0,0,0,0) in order. N_s=1,6,4,2 are the respective
squared norms. Include the entire doublet E and triplet T.
Use one representative of each in the arithmetic. The full
cubic symmetry commutes with every cap, K and S and permutes
the six seed faces. Maps from the seeds are equivariant.
Hence a single unnormalized copy of each nontrivial irrep
and a 2 by 2 scalar block suffice. All vectors are real.

For each family compute the order coefficients X_(n,s),
0<=n<=5, starting X_(0,s)=w_s. The eventual columns will
be sums over n up to a chosen order, with coefficient u^n.

- **B**, invariant graph. P is the seven-dimensional low
  space. Q=1-P projects onto K>=9. Let E_G=0, all other
  E_s=6. Recursively set
  A_(k,t,s)=<w_t,M X_(k,s)>/N_t and
  X_(n,s)=(K_Q-E_s)^(-1)[Q M X_(n-1,s)
    -sum_{j=1}^{n-1} sum_t X_(j,t) A_(n-1-j,t,s)].
  The sum uses t in {G,A} for s in {G,A}, and just t=s
  for E or T. This is the formal invariant graph equation
  for the whole low block.
- **V**, vacuum times an uncorrected mark. Use the same B
  recurrence with P only the vacuum and Q all K>0, t=s=G,
  for a column v_n. Set X_(n,G)=v_n, X_(n,s)=w_s v_n
  otherwise. The product means multiplication of functions.
- **U**, second-order log with uncorrected marks. Let
  g1=S/12, g2=(12-K)/(288 K) times the nonconstant part
  of S² applied to the vacuum. Take the Taylor coefficients
  of exp(u g1+u² g2) times each w_s. Equivalently start
  as above and set n X_n=g1 X_(n-1)+2g2 X_(n-2), omitting
  negative orders. Use multiplication of functions.
- **C**, touch-reversed marks. Keep the same vacuum as
  U. For each marked face f start with its character and
  reverse the sign of every Fourier component of g1 and
  g2 that has a nonzero spin on a link of f. Use the
  resulting exponential Taylor coefficients in the
  same recursion and combine the marked columns with
  the indicated weights. This finite open-graph test
  uses the rule in K5b 20003d0b, with only the two
  leading log terms and a global order cutoff.

For U write X_f for multiplication by one fundamental
face character. In operator form

 g2 = -sum_f (X_f²-1)/1152
       +sum_{unordered adjacent f,g}
        [P_fg/432-(X_f X_g-P_fg)/1872],
 P_fg = (X_f X_g + [X_f,[K,X_g]])/4.

P_fg is half the perimeter character by the K5c1 gradient
identity. The same-face adjoint has K=16, the adjacent
pair splits into K=9 and 13, and the opposite pair at
K=12 contributes zero. For C with mark f and its
opposite h, use g1_f=(2 X_h-S)/12 and
g2_f=-g2-2(X_h²-1)/1152. Every adjacent pair touches f
in both components, even when the shared link cancels.
Only the opposite repeated face term is disjoint.
The operations on U or C never require intermediates of
degree above 4n+4. Likewise for B and V. Exact finite
products through order 5 stay within the K5c1 graph.

## Exact data

Apply the link-label projection L_J to the *final* coefficients,
J=1,2,3,4,5,6. The local Peter-Weyl dimensions including both
magnetic indices are 5,14,30,55,91,140. These are different
from the rank seven of the full trial space and from the bond
dimension of an internal tensor renormalization.

Index columns i=4n+s with s=0,1,2,3 for G,A,E,T. Take all
i<=j within a common block, blocks {G,A}, {E}, {T}. Each
pair contributes the three forms with identity, K and S
between the two projected columns. There are 120 triples
per family and cap, 2,880 triples total. Use the same
ordering throughout. For the S insertion only, transitions
out of the cap or out of the finite label set have zero
overlap with the left projected column.

On GPU reduce raw unscaled rational forms modulo each of
the first 84 primes at or above 1000000007, ascending.
Require trial-division verification. Output one row of
space-separated fields per triple,
 prime family J i j Gram K S
with family in B,V,U,C order and all other loops ascending,
prime outermost. For a pilot the first prime suffices. Require
agreement between both RTX devices. Obtain all corresponding
exact integers by independent CPU computation. CPU may be
split by family or run sequentially. Validate each code
before execution and freeze it on a separate commit.

For the CPU integers and centered CRT, set
 D=420^4, L=24 D lcm(1,...,96), R0=(10! (6!)³)^8.
For order n, D L^n X_n is integral in the K5c1 rational basis.
Indeed D clears all face entries and 12 clears all orbit
normalizations. The electric inverse for each new order
and each order divisor divide the lcm. For V the additional
D allows an extra face product after solving the vacuum.
For U,C check that L/(12nD) and
L²/(n D² q) are integers for n=1..5 and q in
{1152,8*432,8*1872}. R0 clears every metric denominator
since h+1<=10 and x,y,z<=6 in the vertex norms.
For a pair of orders n,m the CPU emits the three forms
multiplied by R0 D² L^(n+m) and one additional factor D
for S only. Its schema omits prime but is otherwise the
same. Undo these factors when using the table.

Use |form|<=96*144*8^(n+m) on all three raw forms.
For the graph recurrence the Sylvester inverse from P
to Q has operator norm at most 1/3 by its integral with
left and right free exponentials. Thus the recursion
is bounded by Catalan coefficients times 2^n, at most
8^n in operator norm. The one-column vacuum recurrence
uses the larger free gap six. The mark multiplier costs
at most 12. Each log variant has both multipliers bounded
by one from its explicit local expression, so its
coefficient recursion also fits the stated bound.
Projecting the final vectors only reduces norms.
Require twice the corresponding maximum scaled bound
less than the product of primes.

## Controls and predictions before either full run

- Require both GPU streams identical and centered CRT
  matching the independent CPU integers entry by entry.
  Include the full first prime as a pilot and compare
  it to the exact CPU values before expanding to all
  primes. A failed pilot blocks its expansion. Keep the
  error and freeze each correction before replay.
- Check the seed Gram norms, K values and vacuum to A
  S entry six, vanishing cross orders of incompatible
  center parity and exact zero initial projections of
  positive-order B columns onto P. Check equality between
  adjacent caps once both coefficient supports fit and
  detect at least one nonzero change from J=5 to J=6.
- Check that U and C have identical vacuum coefficients
  in forms on G, and that V shares the vacuum through
  order one. The order-two vacuum differs in its
  normalization. Require that the leading vacuum to
  marked overlap cancels for C and fails to cancel for U,
  that B removes it at leading order by projection, and
  that the signed and unsigned log prescriptions differ.
  Include a normalization mutant and a missing-metric
  mutant in the arithmetic checks.
- Expect nonzero leakage from small J, all listed
  identities to pass and all three exact implementations
  to agree. Do not infer thermal or gap success from
  matching the coefficients. Exact arithmetic certifies
  these finite columns and insertions in the open cube
  only. No extrapolation in spatial mesh or volume.

Use fresh resource snapshots and short claims on the RTX
3060 and RTX 3070, and one niced CPU for each independent
calculation. Keep the Mac mini available as an independent
CPU option. Preserve trial and control outputs separately.
