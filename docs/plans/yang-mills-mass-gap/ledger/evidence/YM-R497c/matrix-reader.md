# Matrix and cutoff audit

Use the R497a `matrix_reader.py` and
`frechet_projectors.py` from the same parent commit.
Put both support modules next to `matrix_linkwise.py`
when staging a private reader. The R497a independent
projector derivative and exact source conventions carry over.

The linkwise audit reads the primary directions, recomputes
each cutoff and cutoff derivative from raw logarithms,
and independently applies the complex matrix Wilson and
Haar derivatives. It sums supplied local divergences
with the separately computed weights. The final comparator
covers all baseline, product and replay records and
recomposes the selected Stein terms from these audit outputs.
