# Independent structural capacity audit of full cap-two export

Capacity-only scope 1311e0512 and exporter eda77cf60 are frozen.
This reader checks the manifest, physical grid and labels, every
final SHA-256, the 27 per-label block counts and all 54 sorted
chunk files. It independently decodes every row-major tensor
index into (a,b,c) and shared g labels, checks degree<=a+b+2c,
and streams a disjoint k-way merge of exact reduced Gaussian
rationals against the complete H/PH arrays. Memory use for H/PH
does not grow with their number of entries. It separately checks
all map supports/rational normalizations, exact bilinear Gram
symmetry and the weight-conservation condition i+k=j+l on
central forward Grams, constant rows and exact mean columns,
and matching color triples in the compact projected Gram.

Reference the 20-digit physical grid through 16 from the
independently compared high-degree table f224e218e/560db0081.
No primary exporter code or data used in the reader design.
This checks actual capacity, exported structure, and several
necessary mathematical invariants, not all H or PH coefficients.
No reliance on a full cap-two physical moment or sign follows.
The full separate mathematical check remains open.

Run the primary capacity scope once under its own 300s/512MiB
limits, then this exact structural reader once, one nice19 CPU
180s/512MiB, fresh resource claims. Preserve partial or failing
outputs and leave the corresponding capacity or integrity claim
unresolved. No GPU, no full-spin claim.
