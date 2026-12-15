# YM-R497a. Exact zero-mean control replay on completed Wilson fields

Use R497 at bfa40f3c. Replay the sealed R491 fields from
cells 1, 2, 4, 5 and 6, using all four replicas and their
unchanged order. These are previously acquired fields.
Register control coefficients, diagnostic selection and
predictions before opening the fields for this replay.
There is no fitting. In particular use the exact
preconditioner \(G=D_0^{-1}\) in (30)–(32).

Use native plus-Pauli quaternions. The coarse source is
the same direction-1 alternating \(q=\pi\) source in R491.
Use the R483 plaquette matrices with the native color
orientation, accounting for the sign of transverse
rotation when converting the Hermitian block to real
coordinates. Check the Gaussian constant against
\(-13/8\) at \(d=2\) and \(-1.82654204592126\) at \(d=4\)
within \(2\cdot10^{-9}\). A check of that constant alone
does not verify the sign of the sampled first derivative.
Use symmetric force/derivative identity or a synthetic
small logarithm path to audit that sign before inference.

Define the cutoff product
\(\chi(y)=\prod_e \chi_1(|y_e|)\), where \(\chi_1=1\)
for radii at most 1.5, zero for radii at least 2.5,
and between them \(\chi_1=1-10u^3+15u^4-6u^5\) at
\(u=|y_e|-1.5\). Use smooth cutoff derivatives with
the \(\beta^{-1/2}\) chain factor in scaled coordinates.
If any radius is at least 2.5, the Stein term is
exactly zero. In the common region \(\chi=1\) use
the full Wilson gradient and Haar derivative, both
evaluated at the sampled logarithms.

For every frame emit
`STEIN CELL REPLICA FRAME BASE STEIN CONTROLLED`
where BASE is the R491 estimator \(B_\beta\).
Require BASE agreement with the R491 primary file
within \(2\cdot10^{-8}\).
Recheck the Gaussian identity at zero field and
on fixed synthetic scaled logarithms before reading
each chain. For an independent audit save the input
direction \(G\nabla f\), energy force term, Haar term
and divergence/cutoff terms for frame IDs
0,1,15,31,63,127,255,511 in each replica. Recompute
the directional full-plaquette derivative and Haar
term using a distinct model-family or model-derived
matrix/directional reader. Require absolute \(2\cdot10^{-8}\)
on audited derivative terms, with finite-difference
checks at a separately stated truncation tolerance
if used to verify the analytic differentiation.

Report empirical single-draw variances, block variance
at lengths 16,32,64,128, and all-chain half differences
for both raw and controlled estimators. At \(d=4,\beta=128\)
predict the controlled single-draw variance is at most
one quarter of the baseline and the halves differ
by at most .30. Preserve the controlled means and failed
stability predictions. This does not furnish an
equilibrium estimate or an uncertainty interval.

Use one low-priority desktop core for the primary, up to
30 minutes on a fresh claim, and the independent
diagnostic reader on a second CPU if helpful.
Freeze sources, builds and comparison before replay.
