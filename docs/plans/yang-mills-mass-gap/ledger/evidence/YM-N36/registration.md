# YM-N36. CUDA modular positive SU(2) feature Gram validation

Dependency N35D and final N35 tip af93d6773. This is a deterministic
implementation validation against the already known cross-family exact
N35D oracle, not a blind new physics measurement.

Use the same 24-point degree-four exact quaternion cubature, with integer
coordinate vectors Q=2q: eight signed coordinate axes (±2,0,0,0 and
permutations), and sixteen sign vectors (±1,±1,±1,±1). Each has weight
1/24. Enumerate the 24^3 triples. For mask 0 let F0=4; for masks
1,2,4, F=4 Re(Q1,Q2,Q3); for masks
3,5,6 take twice the real part of the products Q1 Q2*, Q1* Q3*,
Q2* Q3, respectively; for mask 7 take Re(Q1* Q3* Q2).
These are exactly four times the normalized character features of N35D.

For beta=n/d in 0,1/10,1/2,1,11949/5000 define
W(Q)=(4d+2n+n Q0)^2, a nonnegative integer. For each Gram
entry i,j, compute the signed integer
N_ij=sum_{Q1,Q2,Q3} F_i F_j W(Q1)W(Q2)W(Q3).
The denominator is D=16*24^3*(4d)^6, so N_ij/D is precisely
the positive-factor Gram entry of N35D. The absolute bound
is 64*24^3*(4*(d+n))^6 by |F_i|<=8 and |Q0|<=2.
Use four distinct primes p=2147483647,2147483629,2147483587,2147483579;
CPU verify primality and that their product is more than twice the
bound for every registered beta. GPU computes one modulus per
entry using 64-bit products below 2^62, signed feature handling,
and shared modular reduction. CPU reconstructs the unique signed
integer in range by CRT and independently checks all 1280 residue
rows, including exact equality of all 320 recovered fractions
to the frozen N35D independent Opus 24-point cubature data.
No new reader is needed for that known independent oracle; its
source and outputs are pinned at 36f0ea0d7/af93d6773.

Output beta,i,j,prime,residue, one CSV with canonical rational beta
labels. All Haar S=identity, symmetry, and exact oracle comparisons
must pass. A mismatch or CRT range failure stays unresolved.
Test on a released RTX after fresh ym-mon and STATUS claim.
If a second GPU is available, replay the same executable, comparing
bytewise. Small CPU/GPU resources only.

This kernel is a building block for the complete positive-factor
normalized prediction Gram in N35C. It does not compute the
conditional angle, and a degree-one polynomial truncation does
not supply an ordinary Wilson or continuum lower mass estimate.
