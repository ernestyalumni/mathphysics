# K5c4b registration. Certified heat retention and basis choice at fixed rank

Inputs are the exact coefficient triples of K5c4a e7c5e27b,
the seven all-spin energy enclosures of K5c3 05e2d48e, the
K5c2 floor table a40214d5 and the K5c1 graph 8745f2a9.
Use the full open cube with probability Haar and H=K-uM,
c=|u|, at all 19 registered c values. Time p is in the
dimensionless continuous-time rotor normalization. This is
a deployment test on a small fixed graph, with no extrapolation
in spatial size or lattice spacing.

## 1. Energy reduction

For every c, family B,V,U,C, cap J=1..6 and order d=0..5,
evaluate the four projected columns sum_{n=0}^d c^n X_(n,s).
Use exact fractions in the Gram matrix G and the energy
matrix H=K-cS/2 of their forms. A stored off-diagonal pair
of distinct orders in the same seed counts twice. For two
different seeds it counts once in each symmetric entry.
Require a positive Gram matrix on the scalar block and
positive norms on E and T. On singularity, record the case,
withhold its thermal conclusions, and preregister any rank
change. No pivot regularization. Require exact agreement on
all results between two independent arithmetic programs.

Compute the two ordered generalized eigenvalues in the
scalar G,A block via its quadratic determinant and the axial
doublet and odd triplet by their Rayleigh ratios. Round every
energy outward to neighboring grid integers in units U=10^18
using exact integer square roots. Record 2,736 rows, each
 c family J d Glo Ghi Alo Ahi Elo Ehi Tlo Thi
where c uses reduced fraction text. Check the scalar ground
is first before using this convention. Take the first gap
as the minimum of *all* three excited entries minus the
ground. Require ordered min-max consistency with K5c3.
At d=0 require family and cap independence and the exact
unprojected two-level formula. Require equality for J>=d+1.

## 2. Full and omitted thermal weight

For p in {1,2,4,8,16,64,256}, take reference b equal to the
lower endpoint of the exact ground interval. Use the same
shift b for all full and compressed traces. Define
 A=sum of seven exact exp[-p(E_i-b)] including multiplicities,
 T=sum over all other physical energies,
 V=corresponding sum of the seven compressed exponentials.
The trace applies the heat function to the compressed Hamiltonian.
Do not normalize the compressed ground independently.

Bound T from below by summing exp[-p(K_i+6c-b)] for the free
words with K>=9, n<=24. For the upper bound on those words
replace each K_i+6c by the maximum of K_i-6c and all
registered gamma(c,E) with E<=K_i. This is an ordered
comparison by min-max. For n>24 use even degree starting
at 26, at most binomial(n+11,11) physical words and
K>=(5n-24)/2. Add to the upper bound only
 (50/49) binomial(37,11) exp[-p(53-6c-b)].
Indeed the ratio at degree n to n+2 is at most
39*38/(28*27)*exp(-5) < 1/50 for p>=1.

Record separate certified intervals for

- W0=exp[-p(G_trial-G_true)], the vacuum weight retained,
- W7=A/(A+T), the best possible rank-seven fraction,
- WB=V/A, the fraction of the seven-level benchmark attained,
- W=V/(A+T), the fraction of the uncut trace retained,
- WX, the trial sum on the other six states divided by
  the true sum on those six, each shifted by the true
  first-excited lower endpoint to avoid numerical loss.

Use min-max to intersect all fractions with [0,1].
For W7 combine A_lo with T_hi and A_hi with T_lo.
Compute a separate interval for p times the absolute
first-gap error. Evaluate exponentials at rational endpoints
with exact outward rounding to 10^-24 (zero gives the
singleton one). For t>=60 use 0<=exp(-t)<=10^-24.
Otherwise certify the rounding by integer Taylor bounds
on t/64 and six squarings. Use exactly the neighboring
grid endpoints, stopping on indeterminacy. Sum the upper
degree tail with one additional upward rounding to that
same scale. Round fractions outward in units U. Use
independent reduction of the thermal comparison, including
the counts, first-gap formula and relative errors.

Report W7 and WB separately. A case where the upper W7
is below the requested W is beyond this rank even with
perfect columns. The lower W can fail also from a loose
complement bound. An upper bound on W below a target
shows failure of this particular trial at the stated p.

## 3. Adaptive decision at fixed total rank

Use all 19,152 time-dependent rows and report both tests.

- Primary. Require W0>=0.9999, W>=0.999, WX>=0.99
  and p times the absolute gap error <=0.01.
- Strict. Require W0>=0.999999, W>=0.999999, WX>=0.999
  and p times the absolute gap error <=0.001.

Only certified passes count. Separately retain definite
failures and undecided cases. For each c,p and tier choose
the smallest polynomial order first, then smallest link
cap, then highest lower W, then highest lower WX, then
family order B,V,U,C. These tie rules are a deterministic
resource proxy. They do not estimate wall-clock costs.
Record the best eligible row for each family as well.
Include the unconditional best-rank obstruction if it
applies. Do not infer success just because the ground
dominates at large p.

## 4. Predictions

1. Predict all Gram tests pass, the G root is the lowest,
   and all energy and thermal rows match. A wrong
   multiplicity, wrong vacuum normalization and a
   dropped scalar off-diagonal factor must be detected.
2. Predict rank seven cannot attain the primary W at
   p=1,c=1/64 even if optimally chosen. Expect a primary
   pass at c=1/4 for every tested p>=2, using some d<=5
   and J<=5. Expect a pass at c=1,p=4 and no strict
   pass at c=2,p=256.
3. Forecast B at d=5,J=6 gives smaller certified
   absolute gap error than V,U,C at that same order and
   cap through c=1/2 (compare separated intervals,
   retaining any unresolved comparison). C controls the
   leading Gram overlap but may harm the gap. Expect at
   least one case at J=5,d>=2 where C has definitely
   larger gap error than U.
4. At c=1/2 forecast the least primary-passing order
   at p=256 exceeds that at p=4. Expect the bare d=0
   vacuum fraction to deteriorate with p at this c.
   Higher local J at a fixed low order must eventually
   stop changing results. Do not require monotonic
   improvement before saturation.

Freeze the two reductions and decision code before
measurement. Use a single niced CPU at a time, with fresh
monitor and coordination entries. Retain failures and
correct implementation errors before replay. This
comparison is in a small open geometry with no claim
about a continuum mass scale.
