# YM-R480a independent analytic Fourier reader

The local Qwen-family Qwythos 9B Q5_K_M model provided the Fourier
arrays and projections from the public formulas at `ca3496a6`.
Codex Astra supplied the corrected field and row driver before any
run. The two fields are paired on each line and the ordered B
norm includes column zero. The frozen Python file preserves that
reviewed source byte for byte. Its SHA-256 is
`a8145d849c921a65ad16d32eda41b6a45f60bb368e2c57698d94aff351611435`.

The plaquette curl carries the common phase `z_a z_b` times the
antisymmetric amplitude `F_ab`. The inverse-root copy cancels the
common phase in the norm. Expanding the sign phases gives the A,
B, and C arrays before projection. Their norms use unordered
indices for A and C and all ordered off-diagonal indices for B.
For the gradient input, the inverse-root evaluation also negates
the link amplitudes. Both curvature arrays vanish. The ordinary
Wilson fraction and center coefficient norm give
`(33*total0 + 2*totalA + 3*totalB + 5*totalC)/4` in either field.

After the registered source and binary seal, run
`python3 -B analytic.py` with no arguments or input. It emits
26,112 `FOURIER` rows with both fields reduced on each line.
The comparison also checks the registered pure-gauge zeros,
zero momenta, and transverse fixture. The audit parsed the
source without importing or executing it.
