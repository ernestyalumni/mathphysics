# YM-R437. A thermal-density-fitted local gauge patch

## Result

On the full periodic \(2^3\) spatial \(\mathbb Z_2\) gauge fixture from YM-R435, a fitted rank-eight projection of a four-link plaquette patch retains \(0.929505041793\) of the interacting period-two trace. The rank-eight plaquette-even projection retains \(0.651307790154\). The empty-patch projector used in YM-R435 retains \(0.216878890113\). The first two choices have the same patch rank and preserve the eight electric flux sectors.

The fit improves the one-time thermal rejection objective by construction. The repeated period-two improvement is an exact observed result. The repeated fourth-period trace of the fitted transfer was not computed in this packet.

## Labels

**Reproduced** for the exact finite comparison. The two readers were written before the results and differ in their gauge chart, magnetic kernel construction and pairing of compressed powers. The lower bound on the thermal gain is a paper derivation in the registration.

## Evidence

| Coupling | One-time plain | One-time fitted | Repeated empty | Repeated plain | Repeated fitted |
|---|---:|---:|---:|---:|---:|
| Free spatial coupling | 0.50000000 | 0.94355663 | 0.64031755 | 0.32137613 | 0.94230388 |
| Interacting | 0.77799277 | 0.95614068 | 0.21687889 | 0.65130779 | 0.92950504 |

Every entry is an exact rational trace fraction rounded for display. The denominator is the complete original period-two trace at that coupling. The two one-time entries are \(\operatorname{Tr}(P A^2)/\operatorname{Tr}A^2\). The repeated entries are \(\operatorname{Tr}(PAP)^2/\operatorname{Tr}A^2\). In particular, the one-time objective and the repeated trace measure different quantities.

The thermal tilts in increasing even pattern order were \(15,14,14,0,14,0,0,-14\) and \(15,11,11,0,11,0,0,-11\). As registered, the free second trace improves in every sector. The same statement is observed for the interacting sectors. The fitted one-time gain exceeds the registered lower bound \(1/6912\) for both couplings. Off-diagonals of the thermal patch blocks reproduce the marked trace in R435. Wrong patch bits and removed off-diagonals were rejected by both readers.

Design 5f165a3b, schema 0829f89c, primary 4e0661d4, blinded reader 6b058bd7 and initial comparison d2f3efa1 preceded the data. The two complete files of 34 rows match byte for byte. The original comparison required a partition equality with the once-rejected R435 quantity. The equality applies in the commuting free control. The interacting case requires the one-sided comparison \(\operatorname{Tr}(PAP)^2\le\operatorname{Tr}(P A^2)\), corrected in 9a3343fb. The original reader files were preserved and only the verifier was corrected. Hashes of the exact files are in the evidence manifest.

## Not done / not checked

GAP: A fitted second trace gives no fitted fourth trace or full purity certificate. Verify fourth-period losses at the same coupling and geometry. A patch of this fixed finite group and this volume does not control Wilson \(SU(2)\) or any continuum limit.

## Resume here

Use an exact modular fourth trace to compare the plain and fitted blocks against the full R435 reference. Keep individual rejection, repeated trace and purity separate. Then test whether the same density objective can be evaluated in a gauge-invariant \(SU(2)\) patch multiplicity space with a support-sensitive regulator error.
