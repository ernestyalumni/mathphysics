# YM-R138d | Diagonal entropy calibration by a third method

## Result

All eleven design margins are strictly positive. Every enclosure lies inside both displays from YM-R138b. The slack in the jump inequality after subtracting \(1/4000\) is at least \(788358888619/10^{16}\) using the upper tangent for \(u^{1/5}\). All 91 checks, including the tests of the two fixed multipliers, passed. This verifies the scalar arithmetic. The mathematical reasoning for the jump and its role in the recurrence is reviewed separately.

## Evidence

The separate implementation was written by Opus 5.5 from the public design and manuscript. The paper included the predicted slack. No prior computation source or output file was supplied. The response digest is `c19de5f888b4da14b635785afdba4fb12ea398234f3dd028e718b670f463c772`. The coordinator reviewed the code, adjusted labels and added a final printout of the eleven margins in design order from the independently evaluated quantities. The resulting program was committed as 1b5f3e2c before its execution on one CPU.

Inside `ledger/evidence/YM-R138d`, the file `third.py` uses 120 positive Taylor terms for \(-\log(1-y)\), \(0\le y\le1/2\), with the geometric remainder from YM-R138c. The fifth-root comparison uses the exact fifth power. The derivative comparison is uniform on the entire interval and uses the endpoint bounds, independently of the additional finite grid. For the two length multipliers the program checks the binomial lower bounds and the reciprocal powers by exact rational arithmetic. A finite collection of ceiling examples does not replace the bound on all integers.

The raw output had digest `2995da19331c2be05a1451ae3db15b155f83a2607fd61226a4cf68d19fc5ffc4`. The public transcript removes only trailing spaces and has digest `346b9647230165237a820125f0e487c9e9670f39af414079f5d0f42d34d174ef`. Run `python3 -I -B ledger/evidence/YM-R138d/compare.py` from the plan directory for a read-only comparison. The first two reports use \(10^{-9}\) and the independent one uses \(10^{-16}\).

## Not done / not checked

No statement here determines the physical seed, a trajectory of couplings or a continuum gap. The interval calculation uses no sampled Wilson configurations.
