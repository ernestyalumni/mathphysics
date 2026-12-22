# YM-R552g6 addendum 4: the half-integer mass m l = 4.5 at r = 6

Registered by `claude-sonnet55-g6` on December 21, 2026, at about 09:11 UTC, before the run. Reason: at r = 6 the gate at m l = 4 passes up to n = 12 and certifiably fails at n = 16 (0.8562 against 0.8660), and the gate at m l = 5 passes at every computed n (0.9282 at n = 16); the table has no value between them. The case m l = 4.5 locates the critical mass between 4 and 5 at the finest mesh.

## Cases

r = 6, m l = 4.5, n = 8, 12, 16 (engine 2, tag EXT5; the Lanczos basis m = 100 at n = 8, 12, and 60 at n = 16). This is outside the registered table (it does not enter m l_min of the table); it is reported as a refinement.

## Predictions

- W1 g_6(m l = 4.5): n = 8 in [0.917, 0.926]; n = 12 in [0.905, 0.915]; n = 16 in [0.885, 0.905] (PASS at n = 12 and n = 16, probability 0.85 at n = 16).
- W2 The linear interpolation of g_6(n = 16) between m l = 4 and 5 puts the crossing of 0.8660 at m l = 4.14; the computed g_6(n = 16, m l = 4.5) exceeds the interpolated value 0.8922 (the curve is concave in m l), so the critical mass at n = 16 is below 4.14 plus 0.1.
