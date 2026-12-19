# N28 parser synthetic control result

The registered control at 810d58088, implemented at be265827d, passed on one low-priority CPU with a fresh resource sample and hardware claim. Wall time was 4.04 seconds and maximum resident memory was 44,776 KiB.

The two synthetic streams retain 8 of 10 and 16 of 17 complete bins, using largest group sizes 4 and 8. All 5,654 statistics per stream agree with the analytical arithmetic-progression formulas. The largest absolute mean and variance errors are 1.12e-16 and 1.94e-19, respectively. The pooled standard-error discrepancy is at most 2.78e-17. The full frozen reader completed the artificial stream integrity path. A complete sealed stream with fewer acquired bins than requested was accepted.

All nine malformed inputs were rejected at the expected integrity checks, including a bad seal, duplicate and missing class rows, a wrong class multiplicity, unequal per-bin counts, a nonfinite unused delay, a wrong bin index, an incomplete final bin, and a truncated final row. The archived-data custody rule remains as registered. No archived amplitudes were read. The fixture bytes were created from the committed generator and their checksums are recorded in the attached synthetic result.
