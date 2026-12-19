# N28 supplement — synthetic stream parser control

This supplement tests the frozen reducer at a827b1d85 without access to
archived amplitudes. It makes no change to the N28 measurement or
conditional decision rule.

Produce two artificial TSV streams at L=12,T=24 using all original
G, P and E class headers and GB rows. There are 10 and 17 complete
100-measurement bins, respectively. The requested measurement counts
equal the generated counts. For each normalized scalar field the
bin mean has the arithmetic-progression form

\[
 a_{j,b,f}=(A_j+b+f)/1000,\qquad A_1=10,\ A_2=20
\]

where b starts at zero and f is a deterministic class/pair/delay
offset. Use a separate GB offset. The raw file prints the sum of
100 measurements. Build and independently hash both streams.
No archived paths or amplitudes are used.

The largest group sizes are 4 and 8, respectively. The retained
bin counts are 8 and 16, so one stream has two discarded bins
and the other has one. For a retained arithmetic progression
of length N and slope 1/1000, the stream mean is exactly
\((A_j+f+(N-1)/2)/1000\). For groups of size B the variance
of the group-average estimator is
\(B^2(N/B+1)/(12\cdot10^6)\), maximized at the registered
largest B. Verify every retained statistic against the
analytic mean and variance to absolute tolerance 1e-13.
The retained measurement weights are 1/3 and 2/3.
Check the pooled mean, within, between and maximum standard
error from these formulas. Execute the full frozen reader on the
synthetic manifest to verify its integrity path (the artificial
correlation values are not a positive physical transfer fixture,
so its spectral decision is not evidence).

Independently test rejected input cases. Keep the wrong original
hash for the seal mutation and recompute the seal for the other
deliberately malformed synthetic copies. Cases are a duplicate
class row, a missing class at a complete bin boundary, an illegal
orbit multiplicity, unequal per-bin counts, a nonfinite unused
delay, a wrong bin index, a partial final bin with complete rows
and no GB, and a file ending halfway through a row. Every case
must fail the corresponding integrity check.

For a production stream the frozen reader requires the digest
and bytes of the official sealed complete-bin archive. GB
terminates each complete bin. It rejects a partial bin or
truncated final row in those exact bytes. A separately certified
complete-prefix seal may supply only those complete registered
bins, but this reader does not create a new seal or truncate a
raw stream itself. The custody record and exact prefix digest
would have to be independently verified before use. The number
of statistically discarded *complete* trailing bins remains
determined exclusively by the registered largest group size.
A header with requested measurements larger than acquired
complete measurements is valid if the sealed bytes end on a
complete bin.

Predictions are exact except the stated floating tolerance.
A failed check is retained as a failure and any correction is
frozen at a new pin before archived access. This uses a single
low-priority CPU and small scratch files only.
