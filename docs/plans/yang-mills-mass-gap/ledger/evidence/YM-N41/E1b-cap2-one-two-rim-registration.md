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

## Primary result

The restricted K2 primary 8a8115300 and independent
two-rim Cartesian reader 20a62b83a froze before the
single registered run. Exit zero and 22/22 internal
controls, wall 57.02 s, peak RSS 166832 KiB. The
complete exact output E1b-primary.csv has 108 rows,
5199 bytes, SHA-256

    f1e28056843191fbc1348188f4dc68bb27f97f517a8c42993ef9e567e17f4cd5

and the 18 occupancy rows E1b-stats.csv have 675
bytes, SHA-256

    461fd0926427f0a3ac25febcacd4b720319a32476856ab0f2a2a43ee9715e46d

All 54 K2 one-rim keys match the sealed c47e21bb8
character-only reference exactly. The complete theta
flat mixed-channel and deletion controls pass. Max
sparse counts on the restricted fixture set were
H1105, PHcompact232, PHexpanded1105. These are
observed counts at the two-rim cap-two algebraic
regulator, not a full-three-rim size prediction.
The primary CPU resource was released. The separate
54-key two-rim reference comparison remains pending
at this checkpoint. No physical coupling, third-rim
cap-two contraction or GPU acquisition.

## Independent result

Receipt 785e78eda records exact agreement of all 54 new
cap-two two-rim keys, giving 108/108 total matched
primary fields together with the one-rim reference.
The independent reader's first output had all correct
54 values but its extra inherited cap-one separate-rotation
assertion predicted zero contrast incorrectly. That
failure was preserved. The auxiliary-control-only
correction 86f04868d reproduced the original raw
Cartesian table bit-for-bit (SHA-256
a9a273dfa5c23ed3df4285a15cb8c016aaedd9223ae27fb416baeff91c6b002b),
with unchanged moment formulas and passing controls.
This is independent same-family algebraic verification
of the restricted formal higher-spin contraction only.
No full-three-rim cap-two or physical moment claim.
