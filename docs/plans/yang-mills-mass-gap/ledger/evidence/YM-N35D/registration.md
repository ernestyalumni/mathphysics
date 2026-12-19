# YM-N35D. Exact SU(2) fundamental feature Gram controls

Dependency N35D paper and N35C. Graph and loop orientation from N35B.
Use temporal and spatial polynomial degrees 1, with equal temporal
and spatial beta = 0, 1/10, 1/2, 1, 11949/5000. Common electric
scalar removed as in N35D. The eight feature functions and length
list are exactly as in the paper. Construct S_{ST}=integral h^2 f_S f_T.

Primary: expand each loop character from the quaternion multiplication
table using absent-variable symbol -1 and coordinate indices 0..3,
contract with the explicit weighted single-chord moments of Section 1.
Independent source: positive 24-point exact degree-four quaternion
cubature on each chord, enumerate 24^3 tuples using exact rational
arithmetic and evaluate the eight actual loop products, not the
primary coefficient expansion. Both compute 8x8 S and C diag.
For p=1,2,4,6 compute trace((CS)^p) by exact rational matrix powers.
Output CSV beta,i,j,S where i,j=0..7 in mask order, 320 unique entries.
Second CSV beta,p,trace, 20 entries. Compare exact canonical Fraction
values by keys. Primary Gram PSD (strict positive by independent
loop basis and h>0; confirm rational Schur positivity), symmetry,
rank at beta0 is one of the transfer and S=I exactly. At beta0 all
trace values are 1. At positive beta all eight C diagonal entries
are positive; independently verify trace positive and gram exact.
No predicted numerical value away from Haar beyond these gates.
No new ordinary Wilson gap, no normalized prediction pencil or
continuum lower bound. Both sources frozen before acquisition.
Bounded CPU only; no GPU necessary for this very short exact pilot.
The weekend continuation is CUDA modular/mixed-precision Gram
contraction and the reciprocal normalized pencil with explicit
degree-one error, then a larger d_t after exact local rank budgets.
