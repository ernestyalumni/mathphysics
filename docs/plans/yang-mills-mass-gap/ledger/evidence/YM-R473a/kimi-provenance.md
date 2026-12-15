# YM-R473a Kimi plane-transfer reader

Kimi K3.1 supplied the standalone standard-library reader for design
`92a5040f`. The response SHA-256 is
`84e4efd165e0aa5304080fdae1b8dc7b596a136faabac2ebe71589f19ec979c4`.
The extracted Python SHA-256 is
`3101e0d06ee8d90138afc54c4f759454a633a9499b5b26690af64250d4dc646d`.
Extraction removed only the Markdown fence and its line breaks. The
arithmetic and output code are unchanged.

Each plane has eight indexed positive links, including the two
distinct links across every side-two pair. Three links form a
spanning tree, so 32 plane representatives have equal Haar weight.
The two crossing sign masks from a field and its global sign reversal
coincide. Averaging the first slabs with one sign fixed and the closing
slab with all signs free therefore yields the full crossing-sign
average. Every slab energy counts six faces per cube, including the
two transverse faces in its adjacent planes. Common integer
denominators restore the uniform plane and crossing Haar weights.
The transfer contraction does not use the direct GF(2) curvature
image.

Run `python3 -B plane_transfer_kimi.py` from this directory after the
registered freeze. The stdout stream contains 368 partition rows,
96 slab comparisons, and 32 cube comparisons in design order.
The source audit included syntax parsing without importing the
module. No partition function was evaluated before the freeze.
