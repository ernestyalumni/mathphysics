# YM-R428c A. Held rank and growing propagation time

Before acquisition. Reuse the degree-one ring of R428b. Fix L=4.
Use r=1/10,1/4,1/3,1/2, with r=i_1(beta)/i_0(beta), and times
p=2,4,8,16,32,64. The model has link kernel 1+3r x, signed for r=1/2.
No continuation from that signed case to the exponential action is assumed.

Let T be the periodic 256 by 256 row in a real four-letter basis.
Contract a cycle of four local tensors over the horizontal letters. A zero
letter is scalar and 1,2,3 are the vector colors. An entry with zero vector
legs is 1, two vector legs give r times their delta, four give 3r^2/5
times the sum over three delta pairings. Odd moments vanish. Decompose by
the parity of the count of each color.

Use rank 13, the empty row plus the one-insertion words of R428b. The
candidate basis at depth j is T^j applied to this entire basis. Test
j=0,1,2,4,8,16. This trades work for adaptation at constant rank.
In each vector color take Fourier profiles (1,1,1,1), (1,-1,1,-1),
(1,0,-1,0), (0,1,0,-1). Translation, reflection and color symmetry
give scalar Ritz quotients of multiplicities 1,3,3,6. Use the first
three profiles with just one color, the last profile sharing a quotient.
Check all seed norms stay positive. Report separately a vacuum-only update
which changes only the first quotient at the same j. With one transfer
application per profile per step, compare j=4 on all four representative
profiles to j=16 on the vacuum alone. The profiles' actual symmetry block
sizes differ, so this matches the number of applications only.

For each initial vector v, take b_j = <T^j v,T^(j+1) v> / ||T^j v||^2.
Bound the magnitude of every eigenvalue by U=max_i (T^33 1)_i/(T^32 1)_i
on all 256 coordinates. Check strict positivity of the denominator.
This uses entrywise nonnegativity in the letter basis even for the signed
kernel. The vacuum label always denotes the empty-row start. Require
0<b_j<=U for this start. For each r,p choose the least tested depth
meeting 1-(b_j/U)^p <= 1/1000000, or mark unresolved. Use no data fitting.

Use exact S_p=Tr(T^p) through p=128, A_p=sum d_i b_i^p over the four
representatives with their multiplicities, B=A_(2p), X=max b_i^p.
The omitted fraction is (S_p-A_p)/S_p. Test that the exact purity
S_(2p)/S_p^2 lies in [B/S_p^2,(B+2X eta+eta^2)/S_p^2] where eta=S_p-A_p.
At every depth include both profiles of adaptation. Disallow any negative
eta. Verify equality of the j=0 full update A_p and S_p with the sealed
R428b L4 file at p=2,4 after rescaling, using its registered SHA256.
Reject missing records and a changed vector multiplicity or quotient.

Predictions before data. A1 on r<=1/3 the omitted fraction at fixed p
never increases with j under full updates. A2 at r=1/4 p=64 the fully
updated j=4 missing fraction is below one tenth of the j=0 fraction.
A3 the depth selector succeeds by 16 in all 18 positive-kernel cases.
A4 at r=1/4 p=2 the full j=4 update retains more than the vacuum-only
j=16 update. Record every failure. Include r=1/2 as a separate stress
test. No inference about an untruncated model from this experiment.

Data interface for an independent reduction. CSV fields are
q,depth,U,vac,k0,kpi,khalf,S2,S4,S8,S16,S32,S64,S128
with 24 records. q is the reciprocal of r, depth is j. All other fields
are reduced fractions or integers. Computations use exact rational arithmetic.
Check the input grid, reproduce U and all moments and quotients, then
return a row per q,p,j,mode (mode all or vac) with missing fraction,
purity endpoints and vacuum deficit bound. Keep long fractions internal.
For comparisons emit floor(10^14 times each quantity) as integers.
Report the chosen depths and predictions separately.
