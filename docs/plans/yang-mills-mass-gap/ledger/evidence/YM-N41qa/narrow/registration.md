# Separate signed CRT adapter

The two original combined answers failed. No further inference.
This candidate is Qwen-assisted with a Codex repair. Only
`centered_crt(residues, moduli)` in `centered.py` is proposed.
The inner function retains the positive tie behavior. Lines 5–27
are lines 1–23 of the preserved 9B answer byte for byte. Codex
supplied the missing math import and an explicit tie adapter.

Inputs are equal-length nonempty integer lists with pairwise coprime
moduli greater than one. Residues can be signed and unreduced. Each
factored summand has the requested residue at its modulus and is
zero at every other modulus. An unavailable modular inverse raises
ValueError even for a nonadjacent shared factor. The initial reduction
leaves only the positive even midpoint to be changed to its negative.
The target range for product M is -M <= 2*x < M. Recovering a particular
signed integer additionally needs a justified range for that integer.

Freeze this source and the narrow harness together. Check source
identity first, then repeat the original CRT controls and test
uniqueness via the interval and every congruence across permuted
composite, odd and large moduli. Expect 2,030 known representatives,
eight invalid-input rejections and 162 additional uniqueness checks.
Any discrepancy or limit fails the adapter. One nice-19 CPU,
256 MiB and 30 seconds. Run python3 -I -B check.py in this directory.
This excludes all sparse-product code and physical inputs.
