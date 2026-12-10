# YM-R111g: evidence

- `hessian_check.py`: the script written by the Grok 4.7 session whose report is `notes/YM-R111g-grok-pinned-layer.md` (unchanged; integer arithmetic only, no imports). It recomputes the rotations of the quaternion units, the holonomies of the period-two field of that report, the characteristic polynomials of the transverse quadratic form on a frustrated cycle and on the period cell, and it enumerates the 4,096 fields on a block of 2 × 2 sites that are extended by reflections through bond midpoints with trivial crossing bonds, counting those with a pair of non-commuting plaquette holonomies.
- `hessian_check.txt`: the output of a replay by the coordinating session on December 10, 2026.

Command of the replay, in a directory that holds the script:

```
python3 hessian_check.py > hessian_check.txt
```

Result: the two characteristic polynomials have the roots stated in the report (4, 4, 4 ± 2√2 and 2, 2, 6, 6); last line `RP block search: 4096 fields, 0 with a noncommuting holonomy pair`.

The report does not prove long-range order. YM-R111 proves it for a different field, of period four, with reflections through sites, for which the obstruction found here does not arise.
