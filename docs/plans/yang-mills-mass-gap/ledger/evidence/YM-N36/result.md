# N36 — Exact CUDA positive-factor Gram result

The registered deterministic implementation validation passed. The desktop
RTX 3060 and laptop RTX 3070 produced byte-identical CSVs containing all
1280 modular residues. The independent oracle is the Opus exact 24-point
cubature from N35D (source freeze 36f0ea0d7, gathered data pin af93d6773).
All 320 reconstructed Gram entries agree exactly with that oracle,
with no rounding or tolerance. All four moduli were checked prime and
the smallest CRT product-to-twice-bound integer margin was 123.

- Registration af7f53dee; CUDA source/comparator freeze 7ba48869e.
- Executable SHA-256 a3e5a6ad5ef78f4c525c1a0150ae3a77d06b0181bff0e5f6c7ee81bdde6f12e5.
- Both CSV SHA-256 503cb2000d0502e948771f657eaf9dd439941723faf736662a8d8fcbdc29abf6.
- Comparator SHA-256 3a7f81ebab5ec00028536c810934c8bc5bee42ceeea3cd2d247cbb56dd74a0a7.
- One identical CSV is stored together with its exact comparison.
  Independent raw laptop output is archived with the same hash.
- Both resource claims were released immediately.

Compile with nvcc -std=c++17 -O3 -arch=sm_86 gram.cu -o gram (outside the repository);
run with the desired CUDA device selected; compare the CSV using compare.py
and the pinned N35D opus-gram.csv. The kernel uses direct integer quaternion
features and modular block reductions, not approximate floating matrix
elements. This validates a small full-rank polynomial temporal factor,
with the continuous SU(2) integral computed exactly by the degree-four
cubature. It is not a numerical prediction of a continuum mass gap.
