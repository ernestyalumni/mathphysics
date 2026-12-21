# N41 E1b cap-two one-rim/two-rim exact moment pilot

The E0 rational recoupling and E1a complete cap-one
moment regression passed. Test their next higher-spin
path on the restricted one- and two-rim subgraphs,
retaining the actual shared edge, and full common
output conjugation. No rim 23 or full three-rim
cap-two contraction, no physical Bessel specialization,
no cap change or GPU. Independent one-rim higher-spin
reference is already sealed at c47e21bb8. The separate
two-rim cap-two Cartesian reader must be frozen before
this acquisition. No execution yet.

Primary recoupled_cap2_one_two_rim.py imports validated
common_frame_recoupled.py (E1a source ef7a2696d) and
unchanged E0 rational product coefficients. The same
irreducible trace expansion, weighted nonshared frame
integrations, complete g channel recoupling, factored
magnetic bilinear Gram, and common color projection
are used at K=2. Treat the inactive rim 23 as one.
For this restricted graph, integrating each nonshared
frame independently gives the simplified identity

    H_g(x,Y)=prod_(active rims i) sum_(n<=2)
                    (n+1) alpha_n^3 chi_n(g^-1 X_i Y_i^-1),

so the independent Cartesian reader can integrate
the low-degree quaternion moments directly, without
using the primary E0 product terms. The two-rim graph
is the theta model of N41 with both detour spins a,b
through two and all shared spins J through a+b<=4.
The same Haar rotation acts on all active Y chords in
the rotated moments. Do not close the two rim
conjugation algebras separately.

## Exact fixtures and schema

Output CSV header
K,regime,subset,fixture,moment,numerator,denominator.
K=2 throughout. Regime order haar,formal-haar,
formal-formal, as D0b: c0=1; nonzero temporal
coefficients alpha_n=1/(n+1)^2 in formal regimes,
nonzero spatial beta_n=0 in Haar magnetic or
beta_n=1/(2n+1) for formal-formal. In haar all
nonzero central coefficients vanish. These formal
coefficient laws are algebraic controls only.

Use exact fixture table in order per regime:

| subset | fixture | active inputs |
|---|---|---|
| 12 | flat | 1 |
| 12 | collinear | i |
| 12 | rational | q |
| 12-13 | flat | 1,1 |
| 12-13 | crossed | i,j |
| 12-13 | rational | q,p |

Here q=(1,2,2,4)/5 and p=(2,1,-4,2)/5.
All moment names M,Z,U,V,U0,V0 in order, reduced
exact rational fields. Expect 108 raw keys overall.
The first three fixture cases of each regime make
54 exact cap-two one-rim fields, which must agree
with the corresponding already sealed c47e21bb8
reference keys. All 54 two-rim fields must agree with
a new separately frozen independent Cartesian reader.
No D0c physical data used in this pilot.

Second STATS_CSV header
K,regime,subset,fixture,H_nonzeros,PH_compact_nonzeros,PH_expanded_nonzeros.
Record all 18 support rows, wall time and peak RSS.
No prediction of exact occupancy or further cutoff
feasibility.

## Registered controls

- Every integrated value is real.
- Haar temporal: all moments exactly one.
- Haar magnetic: M=Z=1.
- In Haar magnetic for the two-rim flat ancestor,
  the common-conjugation U0 equals the complete
  physical theta spectral sum

      sum_(a,b<=2; J=|a-b|,...,a+b step2)
        (a+1)(b+1)(J+1) alpha_a^6 alpha_b^6 alpha_J^2.

  This follows from the Haar-orthonormal complete
  theta features of N41 and their flat values
  |phi|^2=(a+1)(b+1)(J+1). In formal-haar
  removing the shared J=4 channel at a=b=2
  would omit 45 alpha_2^12 alpha_4^2>0. The
  primary exact U0 must exceed this mutated sum.
- All 54 one-rim reference keys and all 54 new
  two-rim fields match exactly in independent
  comparisons after output seals.

Command:
python3 -B recoupled_cap2_one_two_rim.py RAW_CSV STATS_CSV

One niced CPU, 300 s wall cap and 512 MiB virtual
address cap, fresh sample and claim/release.
Independent reader same caps. Preserve all failures
and partial data. No retry without separately
registered correction. The next physical cap-two
host export or full-three-rim contraction needs
its own registration after this exact control passes.
