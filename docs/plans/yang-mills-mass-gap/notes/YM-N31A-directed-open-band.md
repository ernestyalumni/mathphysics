# YM-N31A — Directed finite-time open-band coefficient results

Primary exact rational reader committed at 24f941084 following registration 096f45d81. The nine temporal points, Bessel positive series tail, graph-radius bisection and decisions all completed on one niced CPU. All preregistered sign and rotor-approach predictions passed. This is candidate primary arithmetic awaiting independent family review of the paper and reducer.

| temporal t | one-cube full coefficient | two-cube full coefficient | both fundamental-only transfers |
|---:|---:|---:|:---|
| .25 | +.12307130 | +.12231570 | positive |
| 1 | +.09915620 | +.08848468 | positive |
| 2 | +.05983517 | +.02817091 | positive |
| 2.3898 | +.04985374 | +.00999618 | positive |
| 2.5 | +.04769338 | +.00557897 | positive |
| 3 | +.04115832 | -.01086503 | positive |
| 4 | +.03971170 | -.03095576 | positive |
| 8 | +.07703569 | -.06565703 | positive |
| 64 | +.67994667 | -.50087154 | positive |

The values in the table are rounded for readability; the directed 18-decimal intervals are in ledger/evidence/YM-N31A/primary.txt. The sign change on the two-cube full transfer occurs at least once between 2.5 and 3 by continuity. This calculation does not establish global uniqueness of that threshold. The result at t=2.3898 is positive, in contrast with its full periodic-band analog and the eventual rotor sign; the open geometry matters. At t=4 both truncations are strictly positive at the same full negative coefficient. At t=64 the difference between the two-cube coefficient divided by t and its rotor value is in [0.000049510893728507,0.000049510893728508], well within the registered tolerance.

From the conservative all-spin error (4) of N31, using the exact positive or negative margin and requiring the error no larger than half that margin times s^2, the full two-cube gap shift is positive throughout 0<|s|<=2^-27 at t=2.3898, and negative throughout 0<|s|<=2^-23 at t=4. The enclosures are intentionally conservative. These fixed finite open-graph results do not give a value at isotropic spatial coupling, a physical periodic seed, or a spatial continuum limit.

The exact scalar controls are useful for sparse GPU implementations of the different electric and magnetic truncations in task N31A. Reproducing the signed weak-spatial-coupling response is an acceptance condition before considering larger s.
