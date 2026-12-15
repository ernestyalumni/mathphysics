# YM-R467a. Exact full and truncated one-square spectra

The desktop integer continuant and independent Kimi directed
LDL reader on ARM64 matched all 126 interval rows. Each reader
used the registered tail Schur comparison to bracket the three
lowest energies of the untruncated one-plaquette model.
The canonical stream SHA-256 is
`59fd25bd74e30dfc7025c0a64aa1ab9cd68c4e29de8b7f0bdd31a8a6f01adc34`.
Both source pins were frozen at `e27f04d6` before the runs.
All registered oscillator proximity, b-cap rise and 6b-cap
accuracy predictions at b=16,32,64 passed.

For u=b^4 at b=64 the first three full energies divided by b²
are approximately 2.9993591224, 6.9987486945 and 10.9976498287,
with the registered grid uncertainty at most 1e-10. The
twice-spin cap b raises the first two normalized energies to
5.2294941050 and 19.2314207427. Cap 3b already gives a good
ground energy, about 2.9993625189, but places the third energy
near 11.0169146124. Cap 6b meets the full square enclosures
at the displayed grid for this fixture. Thus an apparently
well-converged vacuum energy at a local cap can coexist with
a worse excited-state approximation.

The source, exact intervals and prediction tests are in
`ledger/evidence/YM-R467/`. This is an open one-plaquette
control. Neither its useful constant 6 nor its gap value is
transported to a many-plaquette periodic rotor or to the
spatial continuum.
