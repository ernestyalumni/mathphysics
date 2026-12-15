# YM-R456. Independent exact control of the planar vacuum coefficient

A desktop x86-64 reader using XOR bond incidences and an independent
Kimi K3.1 reader on ARM64 using bond adjacency agreed on all twelve
registered reduced rational coefficients for \\(L=2,3,4\\). The normalized
SHA-256 is
`48990641a55b8410efe5938a3300e13dcca18f2ddc768ca434be4c516e1bb5fe`.
Both readers include the Haar factor \\(4^{-L^2}\\). The Wilson
coefficients increase strictly across \\(r=1/8,1/2,3/4\\) at every size.
The even-area rotor lower bounds passed. Each reader independently
checked the two-by-two rotor value \\(5/13824\\) and the Wilson
ordered-partition decomposition on the same plane.

The first primary pilot stopped without a result at a missing
standard-library import in its separate small-fixture check.
The single-line import correction was committed at `93ab3b8d` before
rerunning. The independent source remained frozen at `37a05067`.
The pilot and full comparison then passed with both readers exiting zero.

The exact coefficient stream is in `ledger/evidence/YM-R456/`. This
arithmetic verifies the finite formulas on the registered planar
geometries. The magnetic sign argument, the transfer-to-rotor matching
and any uniform radius for a leading-term domination require separate
analytic checks.
