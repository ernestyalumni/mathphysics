# K5c2 replay after a stopped scalar check

The search at 51a5a7b9 produced all 114 witnesses. The primary
verification replayed the rows and wrote the floor summary,
then stopped before any band table on the check of the first
resolvent term. In the T sector the K=12 free mass is absent.
Filling this entry with the Python integer zero gives a
floating zero when divided by the integer K-6. The sum in
the comparison was therefore no longer a Fraction, while
the other side remained exact. Fill absent masses with the
Fraction zero and require all four free masses to be rational.
The original raw weights remain fixed. Compare both pre-stop
summary files byte for byte and require the complete independent
readers to agree on the floor and band tables.

A SciPy future warning on the floating witness search concerns
the default integer conversion in diagonal sparse construction.
Declare the already used double precision explicitly for future
searches. The published witnesses and their exact evaluation are
independent of this search routine.
