# Independent physical modular preflight and residue audit

Use the independently checked exact bundle b79df20e5/244d67b1
and the preflight frozen 5b135c42. The separate audit
recomputes every individual component denominator LCM,
all six scalar clearing integers, component norm bounds,
their common clearing D and ceil(D times maximum bound).
It separately trial-divides descending odd candidates,
excluding all primes dividing either the input LCM or D,
and recomputes the first product greater than 2B. It verifies
the manifest/coefficient digests, each source hash and support
count and explicit allocation under the 512 MiB budget.
This arithmetic check is an independent implementation of
the public preflight scheme, not a blind oracle; no GPU
output existed at this freeze. The GPU arithmetic checker
subsequently verifies every raw prime/moment residue from
the independently sealed exact CPU rational values, and all
six signed CRT fractions (imaginary zero). It does not rely
on a floating tolerance or on the primary CRT code.

One niced CPU / 60 seconds / 128 MiB for each local audit.
The GPU invocation remains the separately registered
single bounded cap-one regression in 9b0d185b, gated by
successful preflight audit. Retain failures and prohibit
unregistered prime changes. No full-spin or continuum sign.
